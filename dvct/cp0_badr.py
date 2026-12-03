"""
cp0_badr.py -- R-113 and R-114 cp0 checked against a source that is not
CoolProp.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 12/02/2026

Neither fluid has a NIST Shomate set, so cp0.py fits both to CoolProp and
every check against CoolProp is circular. Badr et al. publish an ideal-gas
heat capacity for them that shares no lineage with it.

    Badr, O., O'Callaghan, P. W., Probert, S. D. (1985), Applied Energy
    19, 1-40. Eqn (6) p.8, constants Table 1 pp.6-7.
        cv0 = a + bT + dT^2 + fT^3 + k/T^2   [J/kg.K]

    A compilation (Downing, ASHRAE), not a measurement. No validity range
    stated. R-113's form is linear in T, so it must not be extrapolated.

NOTHING IS FITTED HERE. The coefficients come from fluids_1120.json,
written by cp0.py. Those are the ones the cycle actually uses, so they are
the ones worth checking. An independent score needs no held-out set when
the fit was not made in this file.

WINDOW: each fluid's own fit window, fit_lo_K to fit_hi_K, which cp0.py
sets from duty_window() -- the cycle span plus compressor headroom. It
contains the cycle span and the fit is valid across all of it, so no point
is extrapolated. Scoring over CoolProp's wider range instead would measure
our own extrapolation: 12 of 20 points fall outside the fit window for
R-11 there, and the fit's error against CoolProp rises to 1.67 %.

cp0 = cv0 + R is exact for an ideal gas, so the conversion adds no error.

Outputs  data/cp0_badr.csv
Run      python cp0_badr.py      (needs the conda python, for CoolProp)
"""
from __future__ import annotations

import csv
import json
import os

import numpy as np
import CoolProp.CoolProp as CP
from CoolProp.CoolProp import PropsSI

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

# WRITES GO TO $DVCT_OUT WHEN IT IS SET; READS ALWAYS COME FROM data/.
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "cp0_badr.csv")

NPTS = 20
R_4 = 4.0 * 8.3144598      # equipartition floor, from neither source

# Table 1, R-113 and R-114 columns. R_mass is Badr's own tabulated value,
# so the conversion stays internally consistent with the paper.
BADR = {
    "R113": dict(a=333.39488, b=0.87345021, d=0.0, f=0.0, k=0.0,
                 R_mass=44.378649),
    "R114": dict(a=73.269, b=2.6301477, d=-2.2653937e-3, f=0.0, k=0.0,
                 R_mass=48.640487),
}


def badr_cp0(c, M, T):
    """Badr eqn (6) as cp0 in J/mol.K."""
    T = np.asarray(T, dtype=float)
    cv0 = c["a"] + c["b"] * T + c["d"] * T ** 2 + c["f"] * T ** 3
    if c["k"]:
        cv0 = cv0 + c["k"] / T ** 2
    return M * (cv0 + c["R_mass"])


def shomate(coef, T):
    t = np.asarray(T, dtype=float) / 1000.0
    A, B, C, D, E = coef
    return A + B * t + C * t ** 2 + D * t ** 3 + E / t ** 2


def cp0_coolprop(fluid, T):
    """J/mol.K. The low-level call, so it is not refused below Tmin."""
    st = CP.AbstractState("HEOS", fluid)
    out = []
    for t in np.atleast_1d(T):
        st.update(CP.DmolarT_INPUTS, 1e-10, float(t))
        out.append(st.cp0molar())
    return np.array(out)


def load_fit(name):
    """Stored Shomate and its window, as cp0.py left them."""
    for r in json.load(open(os.path.join(DATA, "fluids_1120.json"))):
        if r["refrigerant"] == name:
            return ((r["shomate_A"], r["shomate_B"], r["shomate_C"],
                     r["shomate_D"], r["shomate_E"]),
                    r["fit_lo_K"], r["fit_hi_K"], r["coolprop_name"])
    raise KeyError(name)


def main():
    rows = []
    for name, c in BADR.items():
        coef, lo, hi, cpn = load_fit(name)
        M = PropsSI("M", cpn)
        T = lo + (np.arange(NPTS) + 0.5) * (hi - lo) / NPTS

        y_fit = shomate(coef, T)
        y_badr = badr_cp0(c, M, T)
        y_cp = cp0_coolprop(cpn, T)
        d_bf = 100.0 * (y_badr - y_fit) / y_fit
        d_fc = 100.0 * (y_fit - y_cp) / y_cp

        print("%s   %d points, %.2f-%.2f K   (cp0.py fit window)"
              % (name, NPTS, lo, hi))
        print("%-8s %10s %10s %10s %9s" % ("T/K", "Badr", "fit", "CoolProp",
                                           "diff %"))
        for i, t in enumerate(T):
            print("%-8.1f %10.3f %10.3f %10.3f %9.3f"
                  % (t, y_badr[i], y_fit[i], y_cp[i], d_bf[i]))
        print("  Badr vs fit      %7.3f %% AAD   max %7.3f %%"
              % (np.mean(np.abs(d_bf)), np.max(np.abs(d_bf))))
        print("  fit vs CoolProp  %7.4f %% AAD   max %7.4f %%   (residual)"
              % (np.mean(np.abs(d_fc)), np.max(np.abs(d_fc))))
        print("  4R floor %.3f    min %.1f   %s\n"
              % (R_4, min(y_badr.min(), y_fit.min()),
                 "ok" if min(y_badr.min(), y_fit.min()) >= R_4 else "BELOW"))

        for i, t in enumerate(T):
            rows.append([name, round(float(t), 4), round(float(y_badr[i]), 6),
                         round(float(y_fit[i]), 6), round(float(y_cp[i]), 6),
                         round(float(d_bf[i]), 6), round(float(d_fc[i]), 6)])

    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["fluid", "T_K", "cp0_badr", "cp0_fit", "cp0_coolprop",
                    "d_badr_fit_pct", "d_fit_cp_pct"])
        w.writerows(rows)
    print("wrote %s" % OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
