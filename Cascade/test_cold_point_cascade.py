"""
test_cold_point_cascade.py -- ONE optimization (not a sweep) of the three
cascades at a cold ambient, default -42 C. Diagnostic only.

Two attempts per fluid:
  cold start : build and seed directly at the test ambient
  warm start : solve at -30 C first (known to work), then move the
               ambient to the test value and re-solve
Does NOT touch the sweep CSVs. Writes cold_point_test_cascade_<ambient>C.csv.

Third attempt, "relaxed approach" (always run):
  start from a temperature that solves (-35 C; R515B: -20 C then walk to
  -30 C in 1 K steps, with wide pressure bounds), move the
  ambient to the test value, and replace the condenser rule
      T_cond,sat == T_amb + 9 K      (equality, the paper's model)
  by  T_cond,sat >= T_amb + 9 K      (inequality = head-pressure control:
                                      condensing may sit ABOVE ambient + 9 K)
  This shows which limit takes over when the equality is impossible.

Run (from Cascade/, in myidaesenv):
    python test_cold_point_cascade.py          # -42 C
    python test_cold_point_cascade.py -35      # any other ambient
"""
import csv
import sys

from pyomo.environ import Constraint, value

AMBIENT_C = float(sys.argv[1]) if len(sys.argv) > 1 else -42.0
WARM_FROM_C = -30.0
K = 273.15
sys.argv = [sys.argv[0], "nolimit"]   # the sweep modules read the case from argv when imported

import run_cascade_sweep_hpc as h      # R134a and R1234yf cascades
import run_cascade_sweep_r515b as r    # R515B cascade
from vapor_compression_cascade import CascadeCycle as MainCascade


def solve(cycle, initialize):
    """optimize_COP; if it does not certify, pin-and-verify (same as retry_r515b_points.py)."""
    cop, ok = cycle.optimize_COP(verbose=False, initialize=initialize, optimize=True)
    if not ok:
        ok, _, _ = MainCascade._pin_and_verify(cycle)
        if ok:
            cop = value(cycle.model.fs.cop)
    return cop, ok


WIDE_BOUNDS = dict(low_side_pressure=(30.0, 600.0), high_side_pressure=(50.0, 3000.0))


def specify_r515b(cycle, amb, wide):
    """Set the R515B cascade specifications at amb. wide=True passes explicit wide
    pressure bounds (as retry_r515b_points.py does), because the engine's own R515B
    bound derivation fails below about -25 C."""
    hot = dict(ambient_temperature=amb, condenser_approach=r.COND_APPROACH_C,
               superheating=r.SUPERHEAT_C, superheating_max=r.SUPERHEAT_MAX_C,
               subcooling=r.SUBCOOL_C, subcooling_max=r.SUBCOOL_MAX_C,
               max_pressure_ratio=r.MAX_PRESSURE_RATIO)
    if wide:
        hot.update(WIDE_BOUNDS)
    cold = dict(evap_sat_temperature=r.EVAP_SAT_TARGET_C, superheating=r.SUPERHEAT_C,
                superheating_max=r.SUPERHEAT_MAX_C, subcooling=r.SUBCOOL_COLD_C,
                subcooling_max=r.SUBCOOL_MAX_C, max_pressure_ratio=r.MAX_PRESSURE_RATIO)
    cycle.set_specifications(hot=hot, cold=cold, cascade_approach_dT=r.CASCADE_APPROACH_DT_C,
                             cascade_cold_end_dT=r.CASCADE_COLD_END_DT_C,
                             plr=r.PLR_VALUE, cd=r.CD_VALUE)


def build_r515b(amb, wide=None):
    if wide is None:
        wide = amb <= -20.0         # derived bounds where they work, wide bounds where they fail
    cycle, _ = r._build_cycle("R515B")
    cycle.specify_initial_conditions(hot_ambient_C=amb, cold_evap_C=r.EVAP_SAT_TARGET_C,
                                     cond_approach_C=r.COND_APPROACH_C)
    cycle.initialize(verbose=False)
    specify_r515b(cycle, amb, wide)
    return cycle


def build(fluid, amb):
    return build_r515b(amb) if fluid == "R515B" else h.build(fluid, amb)


RELAX_START_C = {"R134a": -35.0, "R1234yf": -35.0, "R515B": -20.0}
RELAX_WALK_TO_C = {"R134a": -35.0, "R1234yf": -35.0, "R515B": -30.0}   # R515B: walk -20 -> -30 C in 1 K steps (sweep route)


def relax_approach(cond):
    """Swap T_sat == T_amb + approach for T_sat >= T_amb + approach."""
    cond.approach_constraint.deactivate()
    if not hasattr(cond, "approach_floor"):
        cond.approach_floor = Constraint(
            expr=cond.control_volume.properties_out[0].temperature_sat >= cond.ambient_T + cond.approach_T)
    cond.approach_floor.activate()


def attempt_relaxed(fluid):
    """Returns (converged, COP, message with condensing T and pressure ratios)."""
    try:
        start = RELAX_START_C[fluid]
        cycle = build(fluid, start)
        cop, ok = solve(cycle, initialize=True)
        if not ok:
            return False, float("nan"), f"could not solve the {start:.0f} C start"
        fs = cycle.model.fs
        if fluid == "R515B":                                # re-specify with wide bounds, re-solve warm
            specify_r515b(cycle, start, wide=True)
            cop, ok = solve(cycle, initialize=False)
            if not ok:
                return False, float("nan"), "could not re-solve the start with wide bounds"
        amb = start
        while amb > RELAX_WALK_TO_C[fluid]:                 # continuation, as in retry_r515b_points.py
            amb -= 1.0
            fs.hot_condenser.ambient_T.set_value(amb + K)
            cop, ok = solve(cycle, initialize=False)
            if not ok:
                return False, float("nan"), f"walk-down failed at {amb:.0f} C"
        fs.hot_condenser.ambient_T.set_value(AMBIENT_C + K)
        relax_approach(fs.hot_condenser)
        cop, ok = solve(cycle, initialize=False)
        if not ok:
            return False, float("nan"), "relaxed problem did not converge"
        t_cond = value(fs.hot_condenser.control_volume.properties_out[0].temperature_sat) - K
        pr_hot = value(fs.hot_compressor.ratioP[0])
        pr_cold = value(fs.cold_compressor.ratioP[0])
        return True, cop, (f"T_cond,sat = {t_cond:.1f} C (ambient + 9 = {AMBIENT_C + 9:.1f} C), "
                           f"PR hot = {pr_hot:.2f}, PR CO2 = {pr_cold:.2f}")
    except Exception as exc:
        return False, float("nan"), f"ERROR {type(exc).__name__}: {str(exc)[:80]}"


def attempt(fluid, how):
    """Returns (converged, COP, message)."""
    try:
        if how == "cold start":
            cycle = build(fluid, AMBIENT_C)
            cop, ok = solve(cycle, initialize=True)
        else:
            cycle = build(fluid, WARM_FROM_C)
            cop, ok = solve(cycle, initialize=True)
            if not ok:
                return False, float("nan"), f"could not even solve the {WARM_FROM_C:.0f} C start"
            cycle.model.fs.hot_condenser.ambient_T.set_value(AMBIENT_C + K)
            cop, ok = solve(cycle, initialize=False)
        return bool(ok), cop if ok else float("nan"), "converged" if ok else "solver did not converge"
    except Exception as exc:
        return False, float("nan"), f"ERROR {type(exc).__name__}: {str(exc)[:80]}"


rows = []
for fluid in ["R134a", "R1234yf", "R515B"]:
    for how in ["cold start", "warm start", "relaxed approach"]:
        ok, cop, msg = attempt_relaxed(fluid) if how == "relaxed approach" else attempt(fluid, how)
        print(f"CASCADE {fluid:8s} at {AMBIENT_C:6.1f} C | {how:16s} | ok={ok} | COP={cop:.3f} | {msg}",
              flush=True)
        rows.append(dict(cycle="cascade", fluid=fluid, ambient_C=AMBIENT_C, attempt=how,
                         converged=ok, cop_full=cop, message=msg))

out = f"cold_point_test_cascade_{AMBIENT_C:+.0f}C.csv"
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("Saved", out)
