"""
gate_pr.py -- does pr_standalone reproduce the committed R-32 comparison?

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/29/2026

What this does
    Stage 3's gate. pr_standalone.py generalises compare_cp_methods_1001.py
    from one fluid to all of them; this checks the generalisation did not
    change the answer, by rebuilding the AAD table of

        R32/compare_cp_methods_R32_best_1119.csv

    from methods.py's legacy rows and comparing cell by cell. Seven cells per
    method: saturation pressure against the Linde table over the whole range
    and over the operating range, saturation pressure against Helmholtz, and
    hf, hg, sf, sg against Helmholtz, all at the same 20 Linde temperatures.

Basis
    The committed script used R = 8.314 and MW = 52.023 g/mol.
    pr_standalone uses CODATA R = 8.3144598 and the table's MW, so the h and
    s cells move in the fourth figure. The pressure cells carry no R or MW at
    all and must match exactly. PASS is 0.5 % relative on each cell -- a
    looser band than a physics gate because what is being tested is that a
    port did not change a number, and 0.5 % is well inside the smallest gap
    between any two methods in the table.
Outputs
    prints a cell-by-cell table; exit status 0 on PASS, 1 on FAIL.
Run
    python gate_pr.py
"""
from __future__ import annotations

import warnings

import numpy as np
from CoolProp.CoolProp import PropsSI as CP

import methods as M
from pr_standalone import PRMethod

warnings.filterwarnings("ignore")

TOL_PCT = 0.5

# Linde R-32 saturation table, verbatim from compare_cp_methods_1001.py.
# T [C], Psat [bar], hf, hg [kJ/kg], sf, sg [kJ/kg/K]
LINDE_SAT = [
    (-130, 0.001312,  -8.26, 448.77, -0.028, 3.165),
    (-110, 0.014525,  23.20, 461.86,  0.178, 2.867),
    (-90,  0.07556,   54.42, 474.61,  0.359, 2.653),
    (-70,  0.36067,   85.66, 486.57,  0.520, 2.494),
    (-50,  1.014,    117.22, 497.27,  0.668, 2.371),
    (-30,  2.7344,   149.45, 506.27,  0.806, 2.274),
    (-10,  5.8263,   182.76, 513.02,  0.937, 2.192),
    (0,    8.131,    200.00, 515.30,  1.000, 2.154),
    (10,   11.069,   217.74, 516.66,  1.063, 2.119),
    (20,   14.746,   236.12, 516.90,  1.125, 2.083),
    (30,   19.275,   255.32, 515.72,  1.188, 2.047),
    (40,   24.783,   275.61, 512.71,  1.252, 2.009),
    (50,   31.412,   297.49, 507.10,  1.318, 1.967),
    (58,   37.635,   316.75, 499.82,  1.375, 1.928),
    (62,   41.089,   327.30, 494.76,  1.405, 1.905),
    (66,   44.793,   338.78, 488.26,  1.438, 1.879),
    (70,   48.768,   351.73, 479.52,  1.474, 1.846),
    (74,   53.046,   367.53, 466.41,  1.518, 1.803),
    (76,   55.315,   378.03, 455.86,  1.547, 1.770),
    (78,   57.697,   400.38, 428.90,  1.610, 1.691),
]
L_TC = np.array([r[0] for r in LINDE_SAT])
L_T = L_TC + 273.15
L_P = np.array([r[1] for r in LINDE_SAT])
OPER = (L_TC >= -40.0) & (L_TC <= 40.0)

MW_R32 = 52.024              # g/mol, the table's value
CELLS = ["P_vs_Linde", "P_oper_40C", "P_vs_Helmholtz", "hf", "hg", "sf", "sg"]

# Committed row -> methods.py key. Quoted from
# compare_cp_methods_R32_best_1119.csv so an edit to that file cannot move
# the goalposts.
TARGETS = {
    "legacy_NIST": dict(
        label="NIST", n=20,
        P_vs_Linde=2.7928822186218816, P_oper_40C=0.5099054214706064,
        P_vs_Helmholtz=2.395728938678452,
        hf=5.4387359744602515, hg=3.228457766673356,
        sf=3.4627505335230557, sg=2.765946446442497),
    "legacy_fp_single_0919": dict(
        label="SPGP (09/19)", n=13,
        P_vs_Linde=66.8034347302451, P_oper_40C=60.301991827946054,
        P_vs_Helmholtz=63.38968701235733,
        hf=114.27084645151056, hg=8.485302120484086,
        sf=121.35441455358212, sg=6.540524891932928),
}


def helmholtz_table():
    h = {q: np.array([CP(k_, "T", T, "Q", q_, "R32") / 1e3 for T in L_T])
         for q, (k_, q_) in {"hf": ("H", 0), "hg": ("H", 1),
                             "sf": ("S", 0), "sg": ("S", 1)}.items()}
    h["P"] = np.array([CP("P", "T", T, "Q", 0, "R32") / 1e5 for T in L_T])
    return h


def aad_row(m, H):
    """The seven AAD cells for one method, on the points below its own Tc.

    A row whose predicted Tc falls inside the table has no saturation state
    above it, so those points drop out and n falls. A row scored on fewer
    points is not comparable to one scored on all 20 -- which is itself part
    of the finding, so n is reported, not hidden.
    """
    k = L_T < m.Tc - 0.01
    ko = k & OPER
    T = L_T[k]
    Pm = np.array([m.saturation_pressure(t) / 1e5 for t in T])
    Po = np.array([m.saturation_pressure(t) / 1e5 for t in L_T[ko]])
    out = {
        "P_vs_Linde": np.abs(100 * (Pm - L_P[k]) / L_P[k]).mean(),
        "P_oper_40C": (np.abs(100 * (Po - L_P[ko]) / L_P[ko]).mean()
                       if ko.any() else float("nan")),
        "P_vs_Helmholtz": np.abs(100 * (Pm - H["P"][k]) / H["P"][k]).mean(),
    }
    for q, fn in (("hf", m.hf), ("hg", m.hg), ("sf", m.sf), ("sg", m.sg)):
        v = np.array([fn(t) for t in T])
        out[q] = np.abs(100 * (v - H[q][k]) / H[q][k]).mean()
    out["n"] = int(k.sum())
    return out


def main():
    H = helmholtz_table()
    rows = M.load()["R32"]
    bad = []
    for key, want in TARGETS.items():
        p = rows[key]
        m = PRMethod("R32", p.Tc_K, p.Pc_Pa, p.omega, p.shomate(), MW_R32)
        m.set_anchor("IIR")      # what the committed script used
        got = aad_row(m, H)
        print("\n=== %s  (methods.py row %s) ===" % (want["label"], key))
        print("%-16s %14s %14s %10s" % ("cell", "pipeline", "committed",
                                        "diff %"))
        for c in CELLS:
            d = 100.0 * (got[c] - want[c]) / want[c]
            if abs(d) > TOL_PCT:
                bad.append("%s/%s %.3f %%" % (want["label"], c, d))
            print("%-16s %14.6f %14.6f %10.4f" % (c, got[c], want[c], d))
        tag = "ok" if got["n"] == want["n"] else "MISMATCH"
        if got["n"] != want["n"]:
            bad.append("%s/n %d vs %d" % (want["label"], got["n"], want["n"]))
        print("%-16s %14d %14d %10s" % ("n", got["n"], want["n"], tag))

    print("\n" + "=" * 58)
    print("  %-12s %s" % ("STAGE 3 GATE",
                          "PASS" if not bad else "FAIL  " + "; ".join(bad)))
    return 0 if not bad else 1


if __name__ == "__main__":
    raise SystemExit(main())
