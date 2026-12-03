"""
blend_cp0.py -- blend cp0 built from its components, not fitted to the blend.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 12/02/2026

Nobody measures a blend's ideal-gas heat capacity. cp0.py fits each blend
to CoolProp's pseudo-pure cp0, which is itself unvalidated, so checking
that fit against CoolProp is circular. The components are not: R-32 has a
NIST Shomate set, and R-125 and R-143a have CoolProp fits validated
against experiment in their own equation-of-state papers.

    cp0_mix(T) = sum_i x_i cp0_i(T)

is EXACT for an ideal gas -- the molecules do not interact, so heat
capacity is additive. Shomate is linear in A-E, so the mixture's
coefficients are the mole-weighted component coefficients. No refit.

Component sources, per Shilpa 12/02, option (a):
    R-32            NIST WebBook (webbook_shomate.json)
    R-125, R-143a   fluids_1120.json, validated via their EoS papers
        R-125   Lemmon and Jacobsen, JPCRD 34(1), 69 (2005), Table 5
        R-143a  Lemmon and Jacobsen, JPCRD 29(4), 521 (2000), Table 4
        Both fitted their cp0 equation to Yokozeki et al. (1998), which is
        CALCULATED, leaving the experimental sets as a held-out check.

FOR THE COLON GROUP, 12/03. Option (a) means R-410A's R-32 component uses
the NIST set, which is stated valid from 298 K. R-410A's window runs down
to 234.15 K, so 36 % of it is below that floor. This is the sub-298 K
extrapolation Shilpa is raising with them, now carried inside a blend's
coefficients. R-32's own row in fluids_1120.json is still a CoolProp fit,
so R-410A is at present the ONLY place in the pipeline where NIST is used.

Outputs  data/blend_cp0.csv, and updates shomate_A..E in fluids_1120.json
Run      python blend_cp0.py            report only
         python blend_cp0.py --write    report and update the table
"""
from __future__ import annotations

import csv
import json
import os
import shutil
import sys

import numpy as np
import CoolProp.CoolProp as CP
from CoolProp.CoolProp import PropsSI

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
TABLE = os.path.join(OUTDIR, "fluids_1120.json")
OUT = os.path.join(OUTDIR, "blend_cp0.csv")

NPTS = 20

# MASS fractions, from data/deliveries/refrigerant_predictions.xlsx.
# They are converted to mole fractions below -- 50/50 by mass is NOT
# 50/50 by mole, and for R-410A it is 69.8/30.2.
BLENDS = {
    "R507A": {"R125": 50.0, "R143a": 50.0},
    "R410A": {"R32": 50.0, "R125": 50.0},
    "R404A": {"R125": 44.0, "R143a": 52.0, "R134a": 4.0},
    "R407C": {"R32": 23.0, "R125": 25.0, "R134a": 52.0},
}

# Components taken from NIST rather than from the fitted table.
NIST_FIRST = ("R32",)

# Published cp0 equations used AS THE SOURCE, not as a validator.
# Shilpa, 12/02: "For R-134a, because we found a Shomate from the
# manufacturer, it was likely the true one."
#
# DuPont Technical Information T-134a-ENG, "Thermodynamic Properties of
# HFC-134a", Equations section:
#     cp0 [J/mol.K] = cp1 + cp2 T + cp3 T^2
#     cp1 = 1.94006E+01, cp2 = 2.58531E-01, cp3 = -1.29665E-04
# Their tables come from a Modified Benedict-Webb-Rubin equation of state
# fitted at NIST under M. O. McLinden -- a DIFFERENT formulation from
# CoolProp's Tillner-Roth and Baehr (1994), so independently derived.
# To Shomate with t = T/1000:  A = cp1, B = cp2*1e3, C = cp3*1e6, D = E = 0.
#
# NOT applied to R-113 or R-114. Shilpa, same message: "Don't change
# validation rules for R-113 and R-114. Badr is an older document. We take
# it as external experimental validation." Badr's R-113 correlation is
# linear in T and sits 1.5-2.2 % from CoolProp; DuPont's is 0.24 %.
DIRECT = {
    "R134a": (np.array([19.4006, 258.5310, -129.6650, 0.0, 0.0]),
              "DuPont Suva T-134a-ENG"),
}


def load_tables():
    rows = json.load(open(TABLE))
    nist = json.load(open(os.path.join(DATA, "webbook_shomate.json")))
    return rows, {r["refrigerant"]: r for r in rows}, nist


def component_coef(name, by, nist):
    """Shomate A-E for one component, and where it came from."""
    if name in NIST_FIRST and name in nist:
        c = nist[name]
        return (np.array([c["A"], c["B"], c["C"], c["D"], c["E"]]),
                "NIST %g-%g K" % (c["T_lo"], c["T_hi"]))
    if name in DIRECT:
        return DIRECT[name][0], DIRECT[name][1]
    r = by[name]
    return (np.array([r["shomate_A"], r["shomate_B"], r["shomate_C"],
                      r["shomate_D"], r["shomate_E"]]),
            "CoolProp fit %g-%g K" % (r["fit_lo_K"], r["fit_hi_K"]))


def shomate(c, T):
    t = np.asarray(T, dtype=float) / 1000.0
    return c[0] + c[1] * t + c[2] * t ** 2 + c[3] * t ** 3 + c[4] / t ** 2


def cp0_coolprop(fluid, T):
    st = CP.AbstractState("HEOS", fluid)
    out = []
    for t in np.atleast_1d(T):
        st.update(CP.DmolarT_INPUTS, 1e-10, float(t))
        out.append(st.cp0molar())
    return np.array(out)


def main():
    write = "--write" in sys.argv
    rows, by, nist = load_tables()
    recs, updates = [], {}

    # pure fluids whose cp0 comes from a published equation, not a fit
    for name, (coef, src) in DIRECT.items():
        r = by[name]
        lo, hi = r["fit_lo_K"], r["fit_hi_K"]
        T = lo + (np.arange(NPTS) + 0.5) * (hi - lo) / NPTS
        cp = cp0_coolprop(r["coolprop_name"], T)
        y = shomate(coef, T)
        d = 100.0 * (y - cp) / cp
        print("%s   %.2f-%.2f K   source: %s" % (name, lo, hi, src))
        print("   A %.4f  B %.4f  C %.4f  D %.4f  E %.4f" % tuple(coef))
        print("   vs CoolProp   AAD %.4f %%   max %.4f %%"
              % (np.mean(np.abs(d)), np.max(np.abs(d))))
        for i, t in enumerate(T):
            recs.append([name, round(float(t), 4), round(float(y[i]), 6),
                         "", round(float(cp[i]), 6), round(float(d[i]), 6), ""])
        updates[name] = (coef, src)

    for blend, comp in BLENDS.items():
        r = by[blend]
        lo, hi = r["fit_lo_K"], r["fit_hi_K"]

        # BUILD ONLY WHERE EVERY COMPONENT IS VALID. Shilpa approved
        # extrapolating NIST BELOW its 298 K floor and nothing else; a
        # component fit evaluated ABOVE its own window is a second
        # extrapolation she never saw. R-407C's window reaches 428.15 K
        # while R-125's fit stops at 413.15 K, so the build is clipped
        # there. The blend's stored fit_lo_K / fit_hi_K are NOT changed --
        # only the span this construction is carried out over.
        for k in comp:
            if k in NIST_FIRST or k in DIRECT:
                continue          # NIST floor is the approved exception
            hi = min(hi, by[k]["fit_hi_K"])
        if hi < r["fit_hi_K"]:
            print("   clipped top %.2f -> %.2f K, component fit window"
                  % (r["fit_hi_K"], hi))

        n = {k: (w / 100.0) / PropsSI("M", k) for k, w in comp.items()}
        tot = sum(n.values())
        x = {k: v / tot for k, v in n.items()}

        built = np.zeros(5)
        print("\n%s   %.2f-%.2f K" % (blend, lo, hi))
        for k in sorted(x):
            c, src = component_coef(k, by, nist)
            built += x[k] * c
            print("   %-7s mass %5.1f %%   mole %.6f   %s"
                  % (k, comp[k], x[k], src))

        old = np.array([r["shomate_A"], r["shomate_B"], r["shomate_C"],
                        r["shomate_D"], r["shomate_E"]])
        T = lo + (np.arange(NPTS) + 0.5) * (hi - lo) / NPTS
        cp = cp0_coolprop(r["coolprop_name"], T)
        yb, yo = shomate(built, T), shomate(old, T)
        db, do = 100.0 * (yb - cp) / cp, 100.0 * (yo - cp) / cp

        print("   %-8s %12s %12s" % ("coef", "built", "old fit"))
        for nm, a, b in zip("ABCDE", built, old):
            print("   %-8s %12.6f %12.6f" % (nm, a, b))
        print("   built   vs CoolProp   AAD %.5f %%   max %.5f %%"
              % (np.mean(np.abs(db)), np.max(np.abs(db))))
        print("   old fit vs CoolProp   AAD %.5f %%   max %.5f %%"
              % (np.mean(np.abs(do)), np.max(np.abs(do))))

        # how much of the window sits below 298 K, for the Colon group
        below = float(100.0 * np.mean(T < 298.0))
        if any(k in NIST_FIRST for k in x):
            print("   %.0f %% of the window is below the NIST 298 K floor"
                  % below)

        for i, t in enumerate(T):
            recs.append([blend, round(float(t), 4), round(float(yb[i]), 6),
                         round(float(yo[i]), 6), round(float(cp[i]), 6),
                         round(float(db[i]), 6), round(float(do[i]), 6)])
        updates[blend] = (built, "built from components")

    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["blend", "T_K", "cp0_built", "cp0_oldfit",
                    "cp0_coolprop", "d_built_pct", "d_oldfit_pct"])
        w.writerows(recs)
    print("\nwrote %s" % OUT)

    if not write:
        print("REPORT ONLY. Re-run with --write to update fluids_1120.json.")
        return 0

    if not os.path.exists(TABLE + ".before_blend_cp0"):
        shutil.copy(TABLE, TABLE + ".before_blend_cp0")
    for row in rows:
        b = row["refrigerant"]
        if b in updates:
            coef, src = updates[b]
            A, B, C, D, E = (float(v) for v in coef)
            row.update(shomate_A=A, shomate_B=B, shomate_C=C,
                       shomate_D=D, shomate_E=E, cp0_source=src)
    json.dump(rows, open(TABLE, "w"), indent=1)
    print("updated %s  (original kept as .before_blend_cp0)" % TABLE)
    print("RE-RUN CYCLES FOR %s" % ", ".join(sorted(updates)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
