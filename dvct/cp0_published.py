"""
cp0_published.py -- published cp0 equations scored against CoolProp.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 12/02/2026

Seven validation numbers were computed inline on 12/02 and the scripts
were not kept, so they could not be reviewed or reproduced. This file
regenerates every one of them from the published coefficients.

It covers the fluids whose validation is a COMPARISON WE PERFORM. The
fluids whose validation is a number QUOTED FROM A PAPER'S OWN TABLE are
not here and need no code:

    R-125    Lemmon and Jacobsen, JPCRD 34(1) 69 (2005), Table 5 p.88
    R-143a   Lemmon and Jacobsen, JPCRD 29(4) 521 (2000), Table 4 p.527
    R-227ea  Lemmon and Span, JCED 60(12) 3745 (2015), Table 3 p.37
    R-113    Badr et al., Applied Energy 19 1 (1985)  -> cp0_badr.py
    R-114    the same                                 -> cp0_badr.py

Sources used here
    R-134a   DuPont Technical Information T-134a-ENG, "Thermodynamic
             Properties of HFC-134a", Equations section.
                 cp0 [J/mol.K] = 1.94006E+01 + 2.58531E-01 T
                                 - 1.29665E-04 T^2
             Their tables come from a Modified Benedict-Webb-Rubin
             equation of state fitted at NIST under M. O. McLinden, a
             different formulation from CoolProp's Tillner-Roth and Baehr
             (1994), so the two cp0 equations are independently derived.
             THIS IS ALSO R-134a's SOURCE in the pipeline, not only its
             validator, so the number below is a cross-check of the
             source against CoolProp rather than a validation of a fit.

    six      Mulero, A., Cachadina, I. and Tian, J. (2013), "Ideal gas
             contribution to the isobaric heat capacity of refrigerants:
             Poling et al.'s polynomial correlation vs DIPPR data",
             J. Chem. Thermodynamics 61, 90-99.
                 cp0/R = a0 + a1 T + a2 T^2 + a3 T^3 + a4 T^4
             Coefficients are their TABLE 6, p.93, fitted to the accepted
             DIPPR-801 (2011) data. DIPPR is the AIChE Design Institute
             for Physical Properties database: critically evaluated, 26
             quality-control checks, an error code on every data set, and
             independent of CoolProp.

Basis
    DIPPR ERROR CODES. Paper p.91: "Every data set has an error code that
    indicates the reliability of the data source. For most of the fluids
    selected here the Cp data have an error below 1%. In tables 1-5 we
    have indicated the estimated errors for the rest." A BLANK "DIPPR
    errors" column therefore means the assigned error is below 1 %. Five
    of our six are blank; R-218 is marked <10 % in their Table 3.

    DIPPR RANGE vs DUTY WINDOW. Four of the six sit entirely inside the
    range DIPPR covers. R-115 reaches 50 K below it and R-218 64 K below.
    Both are reported, neither is corrected.
    LIMIT: these are comparisons against a CRITICALLY EVALUATED
    COMPILATION, not against raw measurements. Say so in any write-up; do
    not call them experimental. The quoted-table fluids above are the ones
    with genuine held-out experimental comparisons.
Outputs
    data/cp0_published.csv
Run
    python cp0_published.py       (needs the conda python, for CoolProp)
"""
from __future__ import annotations

import csv
import json
import os

import numpy as np
import CoolProp.CoolProp as CP

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "cp0_published.csv")

NPTS = 20
R = 8.3144598

# DuPont T-134a-ENG, Equations section. cp0 = c0 + c1 T + c2 T^2 [J/mol.K].
DUPONT_R134A = (1.94006e1, 2.58531e-1, -1.29665e-4)

# Mulero et al. (2013) Table 6, p.93: a0, a1*1e3, a2*1e5, a3*1e8, a4*1e11.
# The DIPPR range, point count and assigned error come from their Tables
# 1 (RC318), 3 (R218) and 4 (the rest).
MULERO = {
    "RC318": (3.36696, 64.6027, -4.20038, -0.728821,  1.22897,
              200.00, 1500, 16, "<1%",  1),
    "R152a": (3.30506, 13.2811,  1.70918, -2.61293,   0.899698,
               50.00, 1500, 26, "<1%",  4),
    "R124":  (2.60206, 40.8092, -3.59685,  1.33565,  -0.148035,
              100.00, 1500, 18, "<1%",  4),
    "R142b": (2.59976, 28.2355, -1.08651, -0.619484,  0.393571,
               50.00, 1500, 19, "<1%",  4),
    "R115":  (1.2596,  55.5698, -6.35426,  3.39763,  -0.697366,
              273.15, 1500, 15, "<1%",  4),
    "R218":  (1.92027, 70.0933, -6.94481,  3.00019,  -0.452235,
              298.15, 1500, 13, "<10%", 3),
}


def dupont_cp0(T):
    """DuPont's R-134a equation. J/mol.K."""
    T = np.asarray(T, dtype=float)
    c0, c1, c2 = DUPONT_R134A
    return c0 + c1 * T + c2 * T ** 2


def mulero_cp0(c, T):
    """Mulero Table 6 polynomial. J/mol.K. Coefficients as printed."""
    T = np.asarray(T, dtype=float)
    return R * (c[0] + c[1] * 1e-3 * T + c[2] * 1e-5 * T ** 2
                + c[3] * 1e-8 * T ** 3 + c[4] * 1e-11 * T ** 4)


def cp0_coolprop(fluid, T):
    """J/mol.K. Low-level call, so it is not refused below Tmin."""
    st = CP.AbstractState("HEOS", fluid)
    out = []
    for t in np.atleast_1d(T):
        st.update(CP.DmolarT_INPUTS, 1e-10, float(t))
        out.append(st.cp0molar())
    return np.array(out)


def grid(lo, hi, n=NPTS):
    """Cell centres of the window, so no point sits on an endpoint."""
    return lo + (np.arange(n) + 0.5) * (hi - lo) / n


def main():
    tab = {r["refrigerant"]: r
           for r in json.load(open(os.path.join(DATA, "fluids_1120.json")))}
    rows = []

    print("%-8s %-17s %-15s %4s %6s %9s %9s %9s"
          % ("fluid", "duty window K", "source range K", "N", "err",
             "AAD %", "max %", "outside"))

    # --- R-134a, DuPont ---------------------------------------------------
    r = tab["R134a"]
    lo, hi = r["fit_lo_K"], r["fit_hi_K"]
    T = grid(lo, hi)
    cp = cp0_coolprop(r["coolprop_name"], T)
    y = dupont_cp0(T)
    d = 100.0 * (y - cp) / cp
    print("%-8s %6.1f-%-10.1f %-15s %4s %6s %9.3f %9.3f %9s"
          % ("R134a", lo, hi, "not stated", "-", "-",
             np.mean(np.abs(d)), np.max(np.abs(d)), "unknown"))
    for i, t in enumerate(T):
        rows.append(["R134a", "DuPont T-134a-ENG", round(float(t), 4),
                     round(float(y[i]), 6), round(float(cp[i]), 6),
                     round(float(d[i]), 6), "", ""])

    # --- the six, Mulero / DIPPR -----------------------------------------
    for name, c in MULERO.items():
        r = tab[name]
        lo, hi = r["fit_lo_K"], r["fit_hi_K"]
        T = grid(lo, hi)
        cp = cp0_coolprop(r["coolprop_name"], T)
        y = mulero_cp0(c, T)
        d = 100.0 * (y - cp) / cp
        gap = c[5] - lo
        print("%-8s %6.1f-%-10.1f %6.2f-%-8.0f %4d %6s %9.3f %9.3f %9s"
              % (name, lo, hi, c[5], c[6], c[7], c[8],
                 np.mean(np.abs(d)), np.max(np.abs(d)),
                 ("%.0f K low" % gap) if gap > 0 else "inside"))
        for i, t in enumerate(T):
            rows.append([name, "Mulero 2013 Table 6 (DIPPR)",
                         round(float(t), 4), round(float(y[i]), 6),
                         round(float(cp[i]), 6), round(float(d[i]), 6),
                         c[8], "table %d" % c[9]])

    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["fluid", "source", "T_K", "cp0_published",
                    "cp0_coolprop", "diff_pct", "dippr_assigned_error",
                    "mulero_table"])
        w.writerows(rows)
    print("\nwrote %s" % OUT)
    print("R-115 and R-218 extend below their DIPPR range; R-218 also "
          "carries a <10 % error code.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
