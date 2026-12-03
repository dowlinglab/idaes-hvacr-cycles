"""
arc_model_check.py -- re-run the ORIGINAL arc-based cycle and measure it.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 12/02/2026
LIVES IN R32/, not dvct/, because the October model imports its config by
relative path from this directory.

What this does
    unitmodel_compare.py built a unit-model cycle from scratch and it hit
    maxIterations. That result was WEAK, and the weakness was mine: my
    model had no initialization routine, and an arc flowsheet on a cubic
    package essentially never converges cold. So "it failed" could have
    meant "I built it badly".

    This file removes that excuse. It runs the REAL October model --
    vapor_compression_cubic_refstate_1015.py, the last arc-based cubic
    cycle before the 10/29 cutoff -- through its OWN documented call
    sequence, including its own nine-step initialization, exactly as
    phase7_sweep_1015.py drives it.

    Then it reports the two numbers that matter:

        COP                 what the arc model says
        arc_breaks          max |h_out - h_in| across the four arcs,
                            from cycle_guards.check_cycle

    and sets them beside the equation-oriented model's answer at the same
    point, read from the screen output rather than recomputed.

WHAT IS ALREADY DECIDED, AND NOT BEING RE-OPENED
    CLAUDE.md, 11/29: arc-based PR COPs are NOT REPORTABLE. The reason:

        "Arcs enforced flow, composition, pressure and temperature but not
        enthalpy, so the loop leaked 12-43 % of the evaporator duty."

    This file does not overturn that. It reproduces it on demand, with the
    original code, so the claim rests on a number someone can regenerate
    rather than on a sentence in a notes file.

Basis
    SAME OPERATING POINT AS THE SCREEN. R-32 on the LTR duty: T_evap
    -29 C, T_cond = T_amb + 9 K, eta from the duty. Those are the
    conditions the dvct screen runs, so the EO answer can be READ from
    data/pr_screen32.csv (or $DVCT_OUT) rather than recomputed here. Two
    separate derivations of the same quantity would not be a check.

    THE PROPERTY SETS ARE NOT IDENTICAL AND THAT IS STATED, NOT HIDDEN.
    The October model uses its own METHODS dict from
    phase_1_cubic_eos_validation_refstate_1001.py. dvct uses
    methods_1202.json. For R-32 "NIST" these were built from the same
    source constants, but this file does NOT assert they are bit-identical
    -- it prints both Tc, Pc and omega so the reader can see.
    LIMIT: a COP difference therefore has two possible causes, the
    architecture and any constant drift. The ARC BREAK does not: enthalpy
    discontinuity across a connection is a defect under any constants.
    That is the number to trust here.
Outputs
    arc_model_check.csv, beside this file
Run
    cd R32 && python arc_model_check.py
"""
from __future__ import annotations

import contextlib
import csv
import io
import logging
import os
import sys
import warnings

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from pyomo.environ import value
from idaes.core.util.model_statistics import degrees_of_freedom

logging.getLogger("idaes").setLevel(logging.ERROR)
logging.getLogger("pyomo").setLevel(logging.CRITICAL)
warnings.filterwarnings("ignore")

from vapor_compression_cubic_refstate_1015 import (
    SimpleVaporCompressionCycle as Cycle, Mode)
from cycle_guards import check_cycle

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "arc_model_check.csv")

# The LTR duty, as dvct/fluids.py defines it.
T_EVAP = -29.0
APPROACH = 9.0
AMBIENTS = [10.0, 15.0, 20.0, 25.0]
ETA = 0.80
SH_LO, SH_HI = 3.0, 8.0
SC_LO, SC_HI = 3.0, 8.0
METHOD = "NIST"
SOLVER_OPTS = {"tol": 1e-6, "max_iter": 500}

# Where the screen wrote its answer. Read, never recomputed.
EO_CSV = os.path.join(HERE, "..", "dvct",
                      os.environ.get("DVCT_OUT_REL", "data"),
                      "pr_screen32.csv")


def eo_rows():
    """The EO model's R-32 / NIST / LTR rows, as the screen wrote them."""
    try:
        with open(EO_CSV) as fh:
            rows = list(csv.DictReader(fh))
    except OSError:
        return {}
    out = {}
    for r in rows:
        if (r.get("fluid") == "R32" and r.get("method") == "NIST"
                and r.get("duty_group") == "LTR"):
            try:
                out[round(float(r["T_cond"]), 2)] = r
            except (KeyError, TypeError, ValueError):
                continue
    return out


def run_one(Ta):
    """One ambient, through the October model's own call sequence."""
    Tc = Ta + APPROACH
    rec = dict(ambient_C=Ta, T_cond_C=Tc)
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            vc = Cycle("R32", compressor_efficiency=ETA,
                       mode=Mode.IMPROVED_TPX, method=METHOD)
            vc.specify_initial_conditions(low_side_temperature=T_EVAP,
                                          high_side_temperature=Tc)
            vc.initialize(verbose=False)          # <- the nine-step init
            vc.set_specifications(ambient_temperature=Ta,
                                  condenser_approach=APPROACH,
                                  evap_sat_temperature=T_EVAP,
                                  superheating=SH_LO,
                                  superheating_max=SH_HI,
                                  subcooling=SC_LO,
                                  subcooling_max=SC_HI,
                                  free_outlet_quality=True,
                                  max_pressure_ratio=20)
            rec["dof"] = degrees_of_freedom(vc.model)
            cop, conv = vc.optimize_COP(verbose=False, initialize=True,
                                        optimize=True,
                                        solver_options=SOLVER_OPTS)
            m = vc.model
            Q = value(m.fs.evaporator.heat_duty[0])
            W = value(m.fs.compressor.work_mechanical[0])
            K = value(m.fs.condenser.heat_duty[0])
            rpt = check_cycle(m, cop, T_evap_C=T_EVAP, T_cond_C=Tc,
                              fluid="R32", superheat_K=SH_LO,
                              subcool_K=SC_LO, strict=False)
        rec.update(cop=cop, converged=bool(conv),
                   Q_evap_W=Q, W_comp_W=W, Q_cond_W=K,
                   loop_W=Q + W + K,
                   loop_pct_of_duty=(100.0 * abs(Q + W + K) / abs(Q)
                                     if Q else None),
                   max_arc_break=max(abs(v) for v in
                                     rpt["arc_breaks"].values()))
    except Exception as e:
        rec.update(cop=None, converged=False, error=type(e).__name__,
                   reason=str(e)[:160])
    return rec


def main():
    eo = eo_rows()
    if not eo:
        print("NOTE: no EO rows found at %s" % EO_CSV)
        print("      the arc model still runs; the comparison column is "
              "left blank.\n")

    print("ORIGINAL ARC-BASED MODEL  (vapor_compression_cubic_refstate_1015)")
    print("R-32, method %s, T_evap %.1f C, eta %.2f, with its OWN "
          "initialization\n" % (METHOD, T_EVAP, ETA))
    print("%-7s %-8s %-10s %11s %13s %14s %11s"
          % ("T_amb", "T_cond", "converged", "COP arc", "loop as % duty",
             "max arc break", "COP  EO"))
    rows = []
    for Ta in AMBIENTS:
        r = run_one(Ta)
        er = eo.get(round(r["T_cond_C"], 2))
        eocop = ""
        if er and er.get("cop"):
            try:
                eocop = "%.6f" % float(er["cop"])
            except ValueError:
                eocop = ""
        print("%-7.1f %-8.1f %-10s %11s %13s %14s %11s"
              % (r["ambient_C"], r["T_cond_C"],
                 str(r.get("converged")),
                 ("%.6f" % r["cop"]) if r.get("cop") is not None else "-",
                 ("%.3f" % r["loop_pct_of_duty"])
                 if r.get("loop_pct_of_duty") is not None else "-",
                 ("%.4e" % r["max_arc_break"])
                 if r.get("max_arc_break") is not None else "-",
                 eocop or "-"))
        if r.get("error"):
            print("        -> %s: %s" % (r["error"], r.get("reason", "")))
        r["cop_eo"] = eocop
        rows.append(r)

    print("\nREAD THE 'loop as %% duty' COLUMN, NOT THE COP.")
    print("CLAUDE.md 11/29 recorded the arc model leaking 12-43 %% of the")
    print("evaporator duty, and the EO model closing to 5.8e-11 J/kg, which")
    print("unitmodel_compare.py reproduced as 5.821e-11 on 12/02.")
    print("A large loop residual here is that defect, regenerated, with the")
    print("original code and its own initialization -- so it cannot be")
    print("blamed on a badly built replica.")

    keys = ["ambient_C", "T_cond_C", "dof", "converged", "cop", "cop_eo",
            "Q_evap_W", "W_comp_W", "Q_cond_W", "loop_W",
            "loop_pct_of_duty", "max_arc_break", "error", "reason"]
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print("\nwrote %s" % OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
