"""
cp0_experimental.py -- experimental cp0 from speed of sound, vs CoolProp.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 12/02/2026

Three fluids whose only usable cp0 validation is a table of experimental
points, transcribed here and scored against CoolProp directly. These are
the ones where no paper published a deviation we could quote, so the
comparison had to be made rather than cited.

Sources, both from the same group, both acoustic resonator work in which
cp0 is extrapolated to zero pressure from gaseous speed-of-sound data:

    Peng, X., Liu, H., Xu, L., Yang, Z. and Duan, Y. (2022), "Experimental
    speed of sound for trans-1-Chloro-3,3,3-trifluoroprop-1-ene
    (R1233zd(E)) and trans-1,1,1,4,4,4-Hexafluorobut-2-ene (R1336mzz(E))
    in gaseous phase", J. Chem. Thermodynamics 171, 106808.
    DOI 10.1016/j.jct.2022.106808.      -> their TABLE 10, p.8

    Peng, X., Xu, L., Yang, Z. and Duan, Y. (2023), "Gaseous speed of
    sound, ideal-gas heat capacity, and virial coefficients for
    cis-1,1,1,4,4,4-hexafluoro-2-butene (R1336mzz(Z)) and
    cis-1,2,3,3,3-pentafluoroprop-1-ene (R1225ye(Z))", J. Chem.
    Thermodynamics 184, 107083.         -> their TABLE 5, p.8

Basis
    EXPERIMENTAL, AND NOT FITTED BY THE EoS. For R-1233zd(E), Akasaka and
    Lemmon (2022) fitted "Y. Kano, unpublished data (2020)", not Peng.
    For R-1336mzz(Z), McLinden et al. (2020) fitted their own
    speed-of-sound data and published no cp0 comparison at all; Peng's
    2023 measurements came after.
    So both are genuine held-out tests, which is what makes this file
    worth having.

    R-1336mzz(E) IS CARRIED AS A CONTROL, not because it needs it. Its
    validation already comes from Akasaka's Table 5 (Kano 2022, 2.71 %).
    Peng's points let us check our own arithmetic against a number someone
    else computed: Peng's 2023 paper reports its deviations from
    McLinden and Akasaka in its own Table 5, and ours should agree.
    LIMIT: cp0/R values are transcribed BY HAND from printed tables, to
    the two decimal places the papers give. At cp0/R near 13 to 19 that
    is a quantisation of roughly 0.05 % to 0.08 %, which sets the floor on
    anything computed here. Deviations smaller than that are not
    meaningful.
Outputs
    data/cp0_experimental.csv
Run
    python cp0_experimental.py     (needs the conda python, for CoolProp)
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
OUT = os.path.join(OUTDIR, "cp0_experimental.csv")

# Peng's own gas constant, so the transcribed cp0/R converts back exactly
# as they intended.
R = 8.314462618

# (T/K, cp0/R) exactly as printed. U_rel is the combined expanded
# relative uncertainty (k = 2) the papers state for cp0.
PENG = {
    # Peng et al. 2022, Table 10, p.8. U_r(cp0) = 0.012.
    "R1233zdE": dict(
        source="Peng et al. 2022, JCT 171, 106808, Table 10",
        U_rel=0.012,
        data=[(313.15, 12.82), (318.15, 12.89), (323.15, 13.06),
              (328.15, 13.23), (333.15, 13.33), (338.15, 13.43),
              (343.15, 13.49), (348.15, 13.62), (353.15, 13.70),
              (358.15, 13.76), (363.15, 13.92)]),
    # Peng et al. 2022, Table 10, p.8. U_r(cp0) = 0.014. CONTROL.
    "R1336mzzE": dict(
        source="Peng et al. 2022, JCT 171, 106808, Table 10",
        U_rel=0.014,
        data=[(303.15, 17.15), (308.15, 17.30), (313.15, 17.50),
              (318.15, 17.66), (323.15, 17.86), (328.15, 18.05),
              (333.15, 18.19), (338.15, 18.31), (343.15, 18.45),
              (348.15, 18.59), (353.15, 18.69), (358.15, 18.86),
              (363.15, 18.99)]),
    # Peng et al. 2023, Table 5, p.8. Per-point U(cp0/R) is printed; the
    # relative value varies, so it is carried per point below.
    "R1336mzzZ": dict(
        source="Peng et al. 2023, JCT 184, 107083, Table 5",
        U_abs=[0.19, 0.20, 0.21, 0.24, 0.26, 0.28, 0.30],
        data=[(333.15, 18.08), (338.15, 18.19), (343.15, 18.31),
              (348.15, 18.44), (353.15, 18.62), (358.15, 18.79),
              (363.15, 18.88)]),
}


def cp0_coolprop(fluid, T):
    """J/mol.K. Low-level call, so it is not refused below Tmin."""
    st = CP.AbstractState("HEOS", fluid)
    out = []
    for t in np.atleast_1d(T):
        st.update(CP.DmolarT_INPUTS, 1e-10, float(t))
        out.append(st.cp0molar())
    return np.array(out)


def main():
    tab = {r["refrigerant"]: r
           for r in json.load(open(os.path.join(DATA, "fluids_1120.json")))}
    rows = []

    for name, blk in PENG.items():
        cpn = tab[name]["coolprop_name"]
        lo, hi = tab[name]["fit_lo_K"], tab[name]["fit_hi_K"]
        T = np.array([p[0] for p in blk["data"]])
        y = R * np.array([p[1] for p in blk["data"]])      # -> J/mol.K
        cp = cp0_coolprop(cpn, T)
        d = 100.0 * (y - cp) / cp

        # the stated experimental uncertainty, as a percentage, per point
        if "U_abs" in blk:
            u = 100.0 * np.array(blk["U_abs"]) / np.array(
                [p[1] for p in blk["data"]])
        else:
            u = np.full_like(T, 100.0 * blk["U_rel"])

        inside = int(np.sum(np.abs(d) <= u))
        print("\n%s   %s" % (name, blk["source"]))
        print("   duty window %.2f-%.2f K;  data %.2f-%.2f K"
              % (lo, hi, T[0], T[-1]))
        print("   %-9s %10s %10s %9s %9s" % ("T/K", "Peng", "CoolProp",
                                             "diff %", "U(k=2) %"))
        for i, t in enumerate(T):
            print("   %-9.2f %10.3f %10.3f %9.3f %9.2f"
                  % (t, y[i], cp[i], d[i], u[i]))
            rows.append([name, blk["source"], round(float(t), 2),
                         round(float(y[i]), 6), round(float(cp[i]), 6),
                         round(float(d[i]), 6), round(float(u[i]), 4)])
        print("   AAD %.3f %%   max %.3f %%   %d of %d points inside the "
              "stated uncertainty"
              % (np.mean(np.abs(d)), np.max(np.abs(d)), inside, len(T)))
        if T[0] > lo or T[-1] < hi:
            print("   NOTE: the data cover %.0f %% of the duty window"
                  % (100.0 * (T[-1] - T[0]) / (hi - lo)))

    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["fluid", "source", "T_K", "cp0_experimental_JmolK",
                    "cp0_coolprop_JmolK", "diff_pct", "U_k2_pct"])
        w.writerows(rows)
    print("\nwrote %s" % OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
