"""
Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 10/11/2026

What this does
    COP vs ambient (-30..50 C) for the SINGLE-STAGE cycle, R134a, R1234yf
    and R515B. One case per run:
        21C      head pressure control, condensing never below 21 C
        nolimit  condensing = ambient + 9 C at every ambient

What it reuses
    Cycle classes, setpoints and unit-op report all come from
    run_plr_benchmark_r1234yf_vs_r134a.py (imported as b). Same -29 C evap,
    ambient + 9 C condenser, SH/SC 3..8 K, PLR 0.75, CD 0.13, eta 0.80,
    ratio cap 20. Only the ambient range, the case, and the fallbacks are new.

What is different from the 10..45 C benchmark
    - Condenser outlet temperature bound widened to (-40, 70) C. The old
      (15, 60) C bound blocks no-limit points below ~6 C ambient. It is a
      variable bound, not physics.
    - High-side pressure floor lowered from 100 to 40 kPa (relax_high_side_floor).
      R515B condensing at -21 C is ~90 kPa. Also a bound, not physics.
    - Carnot uses the condensing temperature the model actually sees.

Per point (sweep order: 20 -> 50 C, then 15 -> -30 C)
    1. Warm start from the previous converged point (b's proven method).
    2. If that fails: restore the last good solution and walk the ambient
       there in 1 K steps (continuation).
    3. If that fails: fresh build, seeded at this point's own condensing T.
    4. Physics checks (Cascade/physics_checks.py). A point counts only if
       it converged AND passes every check.

Outputs (this folder)
    sweep_single_<fluid>_<case>.csv

Run
    python run_single_stage_sweep.py 21C          (all 3 fluids)
    python run_single_stage_sweep.py nolimit R515B
"""

import csv
import os
import sys
import time

from pyomo.environ import Var, value

_THIS = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _THIS)
sys.path.append(os.path.join(os.path.dirname(_THIS), "Cascade"))   # after R1234yf/, so R1234yf's own modules win
import run_plr_benchmark_r1234yf_vs_r134a as b
from physics_checks import single_checks
from heat_balance import single_balance

K = 273.15
SWEEP_ORDER_C = [20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0,
                 15.0, 10.0, 5.0, 0.0, -5.0, -10.0, -15.0, -20.0, -25.0, -30.0]
FLUIDS = ["R134a", "R1234yf", "R515B"]

CASE = sys.argv[1] if len(sys.argv) > 1 else "21C"
assert CASE in ("21C", "nolimit"), "case must be 21C or nolimit"
# 21 C = Copeland's lowest condenser temperature
# (https://copeland.custhelp.com/app/answers/detail/a_id/3278/)
T_COND_MIN_C = 21.0 if CASE == "21C" else None
if len(sys.argv) > 2:
    FLUIDS = sys.argv[2:]


def effective_ambient(ambient_c):
    """Ambient the model sees (head pressure control); nolimit = real ambient."""
    if T_COND_MIN_C is None:
        return ambient_c
    return max(ambient_c, T_COND_MIN_C - b.COND_APPROACH_C)


def specs(amb_model):
    """b's spec set at one ambient, with the widened condenser T bound."""
    return dict(low_side_pressure=(60.0, 200.0), high_side_pressure=(500.0, 4000.0),
                evaporator_temperature=(-55.0, 0.0), condenser_temperature=(-40.0, 70.0),
                evap_sat_temperature=b.EVAP_SAT_TARGET_C, condenser_approach=b.COND_APPROACH_C,
                superheating=b.SUPERHEAT_C, subcooling=b.SUBCOOL_C,
                superheating_max=b.SUPERHEAT_MAX_C, subcooling_max=b.SUBCOOL_MAX_C,
                max_pressure_ratio=b.MAX_PRESSURE_RATIO, plr=b.PLR_VALUE, cd=b.CD_VALUE,
                ambient_temperature=amb_model)


def snapshot(cycle):
    return [(v, v.value) for v in cycle.model.component_data_objects(Var)]


def restore(snap):
    for v, val in snap:
        v.set_value(val, skip_validation=True)


def relax_high_side_floor(cycle, p_min_pa=40e3):
    """The cycle classes put a 100 kPa floor on the high side. R515B
    condensing at -21 C (no-limit, -30 C ambient) sits at ~90 kPa, so the
    floor makes that point infeasible. It is a safety bound, not physics
    (condensing T already sets the pressure), so lower it to 40 kPa."""
    fs = cycle.model.fs
    for port in (fs.compressor.outlet, fs.condenser.inlet, fs.condenser.outlet,
                 fs.expansion_valve.inlet):
        port.pressure[0].setlb(p_min_pa)


def solve_at(cycle, amb_model, initialize):
    cycle.set_specifications(**specs(amb_model))
    relax_high_side_floor(cycle)
    try:
        return cycle.optimize_COP(verbose=False, initialize=initialize, optimize=True)
    except Exception:
        return float("nan"), False


def fresh(fluid, amb_model):
    """New cycle seeded at this point's condensing temperature."""
    cycle, _ = b._build_cycle(fluid)
    high = max(amb_model + b.COND_APPROACH_C, -15.0)
    if fluid == "R515B":
        high = max(high, 45.0)        # b's tested R515B seed; lower seeds fail initialize()
    cycle.specify_initial_conditions(low_side_temperature=-20, high_side_temperature=high)
    cycle.initialize(verbose=False)
    return cycle


def run_fluid(fluid):
    rows = {}
    cycle, last_snap, last_amb = None, None, None
    for a in SWEEP_ORDER_C:
        amb_model = effective_ambient(a)
        t0 = time.time()
        ok, how = False, ""
        # 1. warm start from the previous converged point (or first-point cold start)
        if cycle is None:
            try:
                cycle = fresh(fluid, 20.0 if a == 20.0 else amb_model)
                cop, ok = solve_at(cycle, amb_model, True)
                how = "cold"
            except Exception as exc:
                cop, ok, how = float("nan"), False, f"cold ERROR {type(exc).__name__}"
        else:
            cop, ok = solve_at(cycle, amb_model, False)
            how = "warm"
        # 2. continuation in 1 K steps from the last good point
        if not ok and last_snap is not None:
            restore(last_snap)
            step = 1.0 if amb_model > last_amb else -1.0
            t = last_amb
            ok_step = True
            while abs(t - amb_model) > 1e-9 and ok_step:
                t = t + step if abs(amb_model - t) > 1.0 else amb_model
                _, ok_step = solve_at(cycle, t, False)
            if ok_step:
                cop, ok = solve_at(cycle, amb_model, False)
                how = f"continuation from {last_amb:.0f} C"
        # 3. fresh build at this point
        if not ok:
            try:
                c2 = fresh(fluid, amb_model)
                cop, ok = solve_at(c2, amb_model, True)
                if ok:
                    cycle, how = c2, "fresh"
            except Exception:
                pass
            if not ok and last_snap is not None:
                restore(last_snap)        # keep marching from the last good state

        row = dict(ambient_C=a, ambient_model_C=amb_model, solver_ok=ok, how=how)
        if ok:
            row["cop_full"] = cop
            row["cop_part"] = cycle.get_part_load_cop()
            info, failed = single_checks(cycle, amb_model, ratio_cap=b.MAX_PRESSURE_RATIO)
            row.update(info)
            row["checks_failed"] = " ".join(failed)
            row.update(b._report_unit_ops(cycle))
            row.update(single_balance(cycle))           # mass flow, h of every stream, heat balance
            last_snap, last_amb = snapshot(cycle), amb_model
        else:
            row["checks_failed"] = "not converged"
        row["counts"] = bool(ok and not row["checks_failed"])
        row["seconds"] = round(time.time() - t0)
        rows[a] = row
        if row["counts"]:
            print(f"ROW {fluid:8s} {CASE:7s} {a:6.1f} C ({how}) | COP {cop:.4f} | "
                  f"ratio {row['ratio']:.2f} | t_dis {row['t_dis_C']:.1f} C | checks ok", flush=True)
        else:
            print(f"ROW {fluid:8s} {CASE:7s} {a:6.1f} C ({how}) | DOES NOT COUNT | {row['checks_failed']}",
                  flush=True)

    out = os.path.join(_THIS, f"sweep_single_{fluid}_{CASE}.csv")
    keys = []
    for r in rows.values():
        keys += [k for k in r if k not in keys]
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for a in sorted(rows):
            w.writerow(rows[a])
    n = sum(r["counts"] for r in rows.values())
    print(f"SUMMARY {fluid} {CASE}: {n}/{len(rows)} points count -> {os.path.basename(out)}", flush=True)


if __name__ == "__main__":
    for fl in FLUIDS:
        run_fluid(fl)
