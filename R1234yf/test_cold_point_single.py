"""
test_cold_point_single.py -- ONE optimization (not a sweep) of the three
single-stage cycles at a cold ambient, default -42 C. Diagnostic only.

Two attempts per fluid:
  cold start : fresh cycle seeded at the test ambient
  warm start : solve at 20 C, walk down in 5 K steps (same route as the
               sweep), then move to the test ambient and re-solve
Does NOT touch the sweep CSVs. Writes cold_point_test_single_<ambient>C.csv.

Third attempt, "relaxed approach" (always run): walk down to -35 C as
above, move the ambient to the test value, and replace the condenser rule
    T_cond,sat == T_amb + 9 K   by   T_cond,sat >= T_amb + 9 K
(head-pressure control). Shows which limit takes over.

Run (from R1234yf/, in myidaesenv):
    python test_cold_point_single.py          # -42 C
    python test_cold_point_single.py -35
"""
import csv
import sys

from pyomo.environ import Constraint, value

AMBIENT_C = float(sys.argv[1]) if len(sys.argv) > 1 else -42.0
sys.argv = [sys.argv[0], "nolimit"]   # the sweep module reads the case from argv when imported

import run_single_stage_sweep as s


K = 273.15
RELAX_START_C = -35.0


def relax_approach(cond):
    """Swap T_sat == T_amb + approach for T_sat >= T_amb + approach."""
    cond.approach_constraint.deactivate()
    if not hasattr(cond, "approach_floor"):
        cond.approach_floor = Constraint(
            expr=cond.control_volume.properties_out[0].temperature_sat >= cond.ambient_T + cond.approach_T)
    cond.approach_floor.activate()


def attempt_relaxed(fluid):
    try:
        cycle = s.fresh(fluid, 20.0)
        cop, ok = s.solve_at(cycle, 20.0, initialize=True)
        amb = 20.0
        while ok and amb - 5.0 >= RELAX_START_C:
            amb -= 5.0
            cop, ok = s.solve_at(cycle, amb, initialize=False)
        if not ok:
            return False, float("nan"), f"walk-down failed at {amb:.0f} C"
        fs = cycle.model.fs
        fs.condenser.ambient_T.set_value(AMBIENT_C + K)     # not solve_at: it would re-activate the equality
        relax_approach(fs.condenser)
        cop, ok = cycle.optimize_COP(verbose=False, initialize=False, optimize=True)
        if not ok:
            return False, float("nan"), "relaxed problem did not converge"
        t_cond = value(fs.condenser.control_volume.properties_out[0].temperature_sat) - K
        pr = value(fs.compressor.ratioP[0])
        return True, cop, f"T_cond,sat = {t_cond:.1f} C (ambient + 9 = {AMBIENT_C + 9:.1f} C), PR = {pr:.2f}"
    except Exception as exc:
        return False, float("nan"), f"ERROR {type(exc).__name__}: {str(exc)[:80]}"


def attempt(fluid, how):
    """Returns (converged, COP, message)."""
    try:
        if how == "cold start":
            cycle = s.fresh(fluid, AMBIENT_C)
            cop, ok = s.solve_at(cycle, AMBIENT_C, initialize=True)
        else:
            # same route as the sweep: solve at 20 C, then walk down in 5 K steps
            cycle = s.fresh(fluid, 20.0)
            cop, ok = s.solve_at(cycle, 20.0, initialize=True)
            if not ok:
                return False, float("nan"), "could not solve the 20 C start"
            amb = 20.0
            while amb - 5.0 > AMBIENT_C:
                amb -= 5.0
                cop, ok = s.solve_at(cycle, amb, initialize=False)
                if not ok:
                    return False, float("nan"), f"walk-down failed at {amb:.0f} C"
            cop, ok = s.solve_at(cycle, AMBIENT_C, initialize=False)
        return bool(ok), cop if ok else float("nan"), "converged" if ok else "solver did not converge"
    except Exception as exc:
        return False, float("nan"), f"ERROR {type(exc).__name__}: {str(exc)[:80]}"


rows = []
for fluid in ["R134a", "R1234yf", "R515B"]:
    for how in ["cold start", "warm start", "relaxed approach"]:
        ok, cop, msg = attempt_relaxed(fluid) if how == "relaxed approach" else attempt(fluid, how)
        print(f"SINGLE  {fluid:8s} at {AMBIENT_C:6.1f} C | {how:16s} | ok={ok} | COP={cop:.3f} | {msg}",
              flush=True)
        rows.append(dict(cycle="single", fluid=fluid, ambient_C=AMBIENT_C, attempt=how,
                         converged=ok, cop_full=cop, message=msg))

out = f"cold_point_test_single_{AMBIENT_C:+.0f}C.csv"
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("Saved", out)
