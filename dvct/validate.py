"""
validate.py -- regression of the pipeline against the three fluids already
run with the per-fluid scripts.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/20/2026

What this does
    The pipeline is only trustworthy on the other fluids if it reproduces
    numbers already committed for these three. Targets are quoted here from
    the project's own CSVs so the test is self-contained and a later edit to
    those files cannot move the goalposts.

        R134a       sweep_eq_PR_R134a_1105.csv        square,   SH 3 SC 8
        R32         cop_vs_ambient_1026_1029.csv      optimize, PR / NIST
        R1234zeZ    cop_vs_tcond_R1234zeZ_ORNL_1105   optimize, PR / REFPROP

    The R-32 file has four rows, not five; there is no T_amb 30 entry.

Basis
    R-1234ze(Z) is not one of the 32 -- the screen carries R-1234ze(E), the
    trans isomer. It is built here as a fixture with Tc, Pc, omega and
    Shomate A-E taken from
    phase_1_cubic_eos_validation_refstate_R1234zeZ_1008.py, so the
    comparison is like-for-like rather than against CoolProp's values. It is
    included because it is the hardest case in the project: a wet fluid with
    an SC window whose lower bound is zero.

    PASS is 0.1 % on COP. Residual below that is the SH/SC grid and the
    solver tolerance, not a difference in the model.
    LIMIT: this gates the CYCLE only. Property-level agreement is gated by
    pr_standalone.py against the same three fluids.
Outputs
    prints a table per fluid; exit status 0 on PASS, 1 on FAIL.
Run
    python validate.py
"""
from __future__ import annotations

import logging
import warnings

from CoolProp.CoolProp import PropsSI as CP

import fluids
import cycle

logging.getLogger("idaes").setLevel(logging.ERROR)
warnings.filterwarnings("ignore")

TOL_PCT = 0.1

# --------------------------------------------------------------- targets --
# R-134a, cold duty, square mode at SH 3 / SC 8, PR with the NIST row.
R134A = {19.0: 3.53001, 24.0: 3.11023, 29.0: 2.75789,
         34.0: 2.45660, 39.0: 2.19475}

# R-32, cold duty, optimize mode. "PR / NIST" column. Four rows only --
# the file has no T_amb 30 entry.
R32 = {19.0: 3.3540, 24.0: 2.9515, 29.0: 2.6149, 34.0: 2.3282}

# R-1234ze(Z), ORNL duty, optimize mode. "PR / REFPROP" column.
R1234ZEZ = {70.0: 4.4465, 80.0: 3.4183, 85.0: 3.0214,
            90.0: 2.6782, 100.0: 2.1082}

# Parameters verbatim from the 1008 file. Tc, Pc, omega are REFPROP's
# R1234ZEZ.FLD (NIST SRD 23 v10.0, Lemmon). Shomate A-E are refitted in that
# file to the Akasaka & Lemmon (2019) ideal-gas Cp -- this work, not a
# citation.
ZEZ_CRIT = (423.27, 3.5306e6, 0.327)
ZEZ_SHOMATE = (-25.715129, 424.511818, -116.375285, -256.761855, 0.895699)
ZEZ_ANTOINE = (4.33220, 1106.78020, -27.20229)
ZEZ_MW = 1.140416e-01


def zez_fixture() -> fluids.Fluid:
    """R-1234ze(Z) as a Fluid, with the 1008 file's own parameters."""
    cpn = "R1234ze(Z)"
    return fluids.Fluid(
        name="R1234zeZ", coolprop_name=cpn, pure=True,
        duty_group="HTHP",
        Tc_K=ZEZ_CRIT[0], Pc_Pa=ZEZ_CRIT[1], omega=ZEZ_CRIT[2],
        MW_kg_mol=ZEZ_MW,
        Ttriple_K=CP("Ttriple", cpn), Tmin_K=CP("Tmin", cpn),
        NBP_C=CP("T", "P", 101325.0, "Q", 0, cpn) - 273.15,
        A=ZEZ_SHOMATE[0], B=ZEZ_SHOMATE[1], C=ZEZ_SHOMATE[2],
        D=ZEZ_SHOMATE[3], E=ZEZ_SHOMATE[4], fit_max_err_pct=0.0047,
        antoine_A=ZEZ_ANTOINE[0], antoine_B=ZEZ_ANTOINE[1],
        antoine_C=ZEZ_ANTOINE[2],
        eos_reference="Akasaka & Lemmon (2019)", cas="29118-25-0")


def _run(label, f, T_evap_C, targets, mode, **kw):
    print("\n=== %s (%s, %s) ===" % (label, f.duty_group, mode))
    print("%8s %11s %11s %9s %6s %6s %8s  %s"
          % ("T_cond", "pipeline", "committed", "diff %", "SH", "SC",
             "T2 [C]", "checks"))
    worst, bad = 0.0, []
    for tc, want in targets.items():
        r = cycle.solve_point(f, T_evap_C, tc, mode=mode, **kw)
        if not r["ok"]:
            print("%8.1f   FAILED  %s  %s"
                  % (tc, r["term"], r.get("reason", "")[:50]))
            bad.append((tc, "solve failed"))
            continue
        d = 100 * (r["cop"] - want) / want
        worst = max(worst, abs(d))
        ok = abs(d) <= TOL_PCT and r["checks_ok"]
        if not ok:
            bad.append((tc, "%.3f %%" % d if abs(d) > TOL_PCT else "checks"))
        print("%8.1f %11.5f %11.5f %9.4f %6.2f %6.2f %8.1f  %s"
              % (tc, r["cop"], want, d, r["SH"], r["SC"], r["T2_C"],
                 "ok" if r["checks_ok"] else "CHECK FAIL"))
    print("   worst |diff| = %.4f %%   -> %s"
          % (worst, "PASS" if not bad else "FAIL %s" % bad))
    return not bad


def main():
    fl = fluids.load()
    results = []
    results.append(("R134a", _run(
        "R134a vs sweep_eq_PR_R134a_1105.csv", fl["R134a"], -29.0, R134A,
        "square", SH=3.0, SC=8.0, eta=0.80)))
    results.append(("R32", _run(
        "R32 vs cop_vs_ambient_1026_1029.csv", fl["R32"], -29.0, R32,
        "optimize", eta=0.80)))
    results.append(("R1234zeZ", _run(
        "R1234zeZ vs cop_vs_tcond_R1234zeZ_ORNL_1105.csv", zez_fixture(),
        24.5, R1234ZEZ, "optimize", eta=0.80)))

    print("\n" + "=" * 58)
    for name, ok in results:
        print("  %-12s %s" % (name, "PASS" if ok else "FAIL"))
    allok = all(ok for _, ok in results)
    print("  %-12s %s" % ("OVERALL", "PASS" if allok else "FAIL"))
    return 0 if allok else 1


if __name__ == "__main__":
    raise SystemExit(main())
