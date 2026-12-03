"""
compare_cp_methods_R32_all_1029.py -- R-32 p-h and T-s domes for every
method currently in play, against Helmholtz and the Linde datasheet.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 10/29/2026

SERIES (10)
    Linde datasheet     20 points, the reference markers
    Helmholtz           Tillner-Roth & Yokozeki via CoolProp
    NIST                NIST Shomate + NIST Pc/Tc
    GCGP                GCGP_scaled ONLY. The unscaled row is not plotted:
                        Fathya confirmed the original reports used T in K,
                        so the scaled Shomate is the correct reading and
                        the unscaled one is known wrong.
    SPGP 09/19          fp_single_0919
    SPGP 09/25          fp_single, gcn_single, fp_agentic, gcn_agentic
    SPGP 10/26          fp_direct, fp_recon

WHERE THE PARAMETERS COME FROM
    phase_1_cubic_eos_validation_refstate_1001.py, the single place
    parameters are entered -- not retyped here. That file already holds
    each row's Shomate A-E in the t = T/1000 convention and each row's
    omega, either supplied (10/26) or derived from pvap at Tr = 0.7
    (09/19, 09/25).

    NOTE a small inconsistency this surfaces: compare_cp_methods_1001.py
    carries NIST Pc = 57.85 bar while phase_1 carries 57.82 bar. This file
    uses phase_1's value, because that is what the cycle solves with.

WHY THE IMPORT IS SANDBOXED
    compare_cp_methods_1001.py runs its report and writes its figures at
    module level -- it has no __main__ guard. Importing it to reuse the
    verified PRMethod class and the Linde table would therefore overwrite
    ph_diagram_1001.png and ts_diagram_1001.png. The import below happens
    inside a scratch directory so those side-effect files land there and
    the 10/01 originals are left alone.

Outputs
    ph_diagram_R32_best_1119.png / .pdf
    ts_diagram_R32_best_1119.png / .pdf
    compare_cp_methods_R32_best_1119.csv   AAD table
Run
    python compare_cp_methods_R32_all_1029.py
"""
import os
import sys
import tempfile
import contextlib
import io
import csv

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import CoolProp.CoolProp as CP

sys.path.insert(0, "/mnt/user-data/outputs")

_HERE = os.getcwd()
_SCRATCH = tempfile.mkdtemp(prefix="cmp1001_sideeffects_")
try:
    os.chdir(_SCRATCH)
    with contextlib.redirect_stdout(io.StringIO()):
        import compare_cp_methods_1001 as B
finally:
    os.chdir(_HERE)

PRMethod = B.PRMethod
L_TC, L_HF, L_HG, L_SF, L_SG = B.L_TC, B.L_HF, B.L_HG, B.L_SF, B.L_SG
L_T, L_P = B.L_T, B.L_P
T_MIN = B.T_MIN

from phase_1_cubic_eos_validation_refstate_1001 import METHODS

# label, key in phase_1 METHODS, colour, linestyle
# Colours follow the R-32 COP figures so a method keeps its colour across
# every figure in this project.
SERIES = [
    ("NIST",            "NIST",           "#2a78d6", "-"),
    ("SPGP (09/19)",    "fp_single_0919", "#1baf7a", "-"),
]
# Restricted 11/19 to Linde + Helmholtz + NIST + the BEST SPGP row.
# "Best" was measured, not assumed: every SPGP row was scored on saturation
# pressure against the Linde table over -40..40 C (the duty's range) and on
# saturated-vapour h and s against Helmholtz. fp_single_0919 wins both:
#
#   row                P AAD%   hg AAD%  sg AAD%   Tc [C]
#   fp_single_0919      60.30     4.82     4.06     52.24
#   fp_recon_1026       65.33    10.83     9.36     64.03
#   gcn_single_0925     71.38     9.41     8.13     68.67
#   fp_direct_1026      73.71    16.69    14.33    140.96
#   gcn_agentic_0925    79.66     8.47     7.29     63.66
#   fp_agentic_0925     85.11    22.57    19.49     72.42
#   fp_single_0925      94.08    21.64    18.69     66.47
#   (NIST 0.51 / 2.91 / 2.50 at Tc 78.15; real R-32 Tc is 78.11 C)
#
# GCGP is dropped here only to keep the figure to four series; it is the
# second-best row overall (P 7.92 %).
# Restricted (Shilpa, 10/29) to exactly the methods that have COP curves --
# the same five PR rows as cop_vs_ambient_1026_paper_1029.png, in the same
# colours, so a method looks the same on every figure in the project.
#
# The four 09/25 rows are NOT plotted here. They are still in the parameter
# file and in sweep_eq_PR_0925_1029.csv; they were dropped from this figure
# because none of them carries a COP curve in the current set (gcn_single
# never solved at 20 and 25 C), and nine cubic domes forced two of them
# onto near-identical reds.

def safe_dome(m, n=160):
    """build_dome() point by point, dropping points the cubic cannot solve.

    PRMethod.build_dome() sweeps from T_MIN = -130 C, which is Tr = 0.35-0.44
    for these rows. Ambrose-Walton and the PR root solve are not reliable
    that far down for every fit -- some return a non-finite Psat and numpy
    raises on the cubic. Rather than silently trimming every dome to the
    worst method's range, each is evaluated independently and the range it
    actually covers is reported.
    """
    grid = np.linspace(T_MIN, 0.999 * m.Tc, n)
    keep = {k: [] for k in ("T_C", "Pd", "hf", "hg", "sf", "sg")}
    for T in grid:
        try:
            vals = (m.saturation_pressure(T) / 1e5, m.hf(T), m.hg(T),
                    m.sf(T), m.sg(T))
            if not all(np.isfinite(v) for v in vals):
                continue
        except Exception:
            continue
        keep["T_C"].append(T - 273.15)
        for k, v in zip(("Pd", "hf", "hg", "sf", "sg"), vals):
            keep[k].append(v)
    return {k: np.asarray(v) for k, v in keep.items()}


built, ranges = [], []
for lab, key, col, ls in SERIES:
    p = METHODS[key]
    m = PRMethod(name=lab, Pc_bar=p["Pc"] / 1e5, Tc=p["Tc"],
                 A=p["A"], B=p["B"], C=p["C"], D=p["D"], E=p["E"],
                 omega=p["omega"])
    d = safe_dome(m)
    built.append((lab, m, d, col, ls))
    ranges.append((lab, d["T_C"].min(), d["T_C"].max(), len(d["T_C"])))

TC_REAL = 351.255          # real R-32 Tc (K), CoolProp. Same 0.999*Tc rule.
Th = np.linspace(T_MIN, 0.999 * TC_REAL, 120)
helm = {
    "T_C": Th - 273.15,
    "Pd": np.array([CP.PropsSI("P", "T", T, "Q", 0, "R32") / 1e5 for T in Th]),
    "hf": np.array([CP.PropsSI("H", "T", T, "Q", 0, "R32") / 1e3 for T in Th]),
    "hg": np.array([CP.PropsSI("H", "T", T, "Q", 1, "R32") / 1e3 for T in Th]),
    "sf": np.array([CP.PropsSI("S", "T", T, "Q", 0, "R32") / 1e3 for T in Th]),
    "sg": np.array([CP.PropsSI("S", "T", T, "Q", 1, "R32") / 1e3 for T in Th]),
}

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "font.size": 10,
    "axes.linewidth": 1.0,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 5, "ytick.major.size": 5,
    "xtick.minor.size": 3, "ytick.minor.size": 3,
})


def dome(ax, d, xk, yk, **kw):
    ax.plot(np.r_[d[xk[0]], d[xk[1]][::-1]],
            np.r_[d[yk[0]], d[yk[1]][::-1]], **kw)


# ---- p-h ------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7.6, 5.4))
ax.plot(np.r_[L_HF, L_HG[::-1]], np.r_[L_P, L_P[::-1]], "o", ms=5,
        mfc="none", mec="0.25", mew=1.1, ls="none", label="Linde datasheet")
for lab, _, d, col, ls in built:
    dome(ax, d, ("hf", "hg"), ("Pd", "Pd"), color=col, lw=1.4, ls=ls, label=lab)
dome(ax, helm, ("hf", "hg"), ("Pd", "Pd"), color="k", lw=2.4,
     label="Helmholtz (CoolProp)")
ax.set_yscale("log")
ax.set_xlabel("$h$ [kJ/kg]")
ax.set_ylabel("$P$ [bar]")
ax.grid(True, which="both", ls=":", alpha=0.45)
ax.legend(fontsize=8, loc="lower right", frameon=True, framealpha=1.0,
          edgecolor="0.3", fancybox=False)
fig.tight_layout()
fig.savefig("ph_diagram_R32_best_1119.png", dpi=300)
fig.savefig("ph_diagram_R32_best_1119.pdf")
plt.close(fig)

# ---- T-s ------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7.6, 5.4))
ax.plot(np.r_[L_SF, L_SG[::-1]], np.r_[L_TC, L_TC[::-1]], "o", ms=5,
        mfc="none", mec="0.25", mew=1.1, ls="none", label="Linde datasheet")
for lab, _, d, col, ls in built:
    dome(ax, d, ("sf", "sg"), ("T_C", "T_C"), color=col, lw=1.4, ls=ls, label=lab)
dome(ax, helm, ("sf", "sg"), ("T_C", "T_C"), color="k", lw=2.4,
     label="Helmholtz (CoolProp)")
ax.set_xlabel("$s$ [kJ/kg/K]")
ax.set_ylabel("$T$ [$^\\circ$C]")
ax.grid(True, which="both", ls=":", alpha=0.45)
ax.legend(fontsize=8, loc="lower left", frameon=True, framealpha=1.0,
          edgecolor="0.3", fancybox=False)
fig.tight_layout()
fig.savefig("ts_diagram_R32_best_1119.png", dpi=300)
fig.savefig("ts_diagram_R32_best_1119.pdf")
plt.close(fig)

# ---- AAD table ------------------------------------------------------------
# P against the Linde pressure column; hf/hg/sf/sg against Helmholtz at the
# same 20 temperatures. h and s are IIR-anchored (sat. liquid at 0 C:
# h = 200 kJ/kg, s = 1.00 kJ/kg/K), so their percentages depend on that
# anchor -- they rank the methods, they are not an error bar.
hH = {q: np.array([CP.PropsSI(k_, "T", T, "Q", q_, "R32") / 1e3 for T in L_T])
      for q, (k_, q_) in {"hf": ("H", 0), "hg": ("H", 1),
                          "sf": ("S", 0), "sg": ("S", 1)}.items()}
P_H = np.array([CP.PropsSI("P", "T", T, "Q", 0, "R32") / 1e5 for T in L_T])

print(f"\n{'series':<20}{'dome T range, C':>22}{'pts':>6}")
for lab, lo, hi, n in ranges:
    print(f"{lab:<20}{lo:>10.1f} to {hi:>7.1f}{n:>6d}")
print(f"{'Helmholtz':<20}{helm['T_C'].min():>10.1f} to "
      f"{helm['T_C'].max():>7.1f}{len(helm['T_C']):>6d}")
print("   A short range means the cubic could not be solved below that T for")
print("   that row -- the dome is drawn only where the method is evaluable.\n")

# Several SPGP rows have a critical temperature BELOW the top of the Linde
# table -- fp_single_0919 puts Tc at 52.2 C, and the table runs past that.
# Above its own Tc a row has no saturation state at all (Ambrose-Walton's
# tau**1.5 goes complex), so those points are excluded per row and the
# surviving count is printed. A row scored on fewer points is not
# comparable to one scored on all 20, which is itself the finding.
# TWO pressure columns, and the difference between them matters.
# The Linde table starts at -130 C, where Psat is 0.0013 bar. A fit that is
# 0.05 bar out there scores a 4000 % relative error on a pressure nothing
# operates at, so the full-table AAD is dominated by the cold tail. The
# OPERATING column restricts to -40..+40 C, which brackets the single-stage
# duty actually solved (T_evap -29 C, T_cond up to 34 C). Quote the second
# one for anything cycle-related and the first for fit quality overall.
OPER = (L_TC >= -40.0) & (L_TC <= 40.0)

rows = []
print(f"{'series':<20}{'P vs Linde':>12}{'P -40..40C':>12}{'P vs Helm':>12}"
      f"{'hf':>9}{'hg':>9}{'sf':>9}{'sg':>9}{'n':>5}   (AAD %)")
for lab, m, _, _, _ in built:
    k = L_T < m.Tc - 0.01
    if not k.any():
        print(f"{lab:<20}  no Linde point below its Tc")
        continue
    ko = k & OPER
    T = L_T[k]
    Pm = np.array([m.saturation_pressure(t) / 1e5 for t in T])
    vals = {"hf": np.array([m.hf(t) for t in T]),
            "hg": np.array([m.hg(t) for t in T]),
            "sf": np.array([m.sf(t) for t in T]),
            "sg": np.array([m.sg(t) for t in T])}
    Po = np.array([m.saturation_pressure(t) / 1e5 for t in L_T[ko]])
    cells = [np.abs(100 * (Pm - L_P[k]) / L_P[k]).mean(),
             (np.abs(100 * (Po - L_P[ko]) / L_P[ko]).mean()
              if ko.any() else float("nan")),
             np.abs(100 * (Pm - P_H[k]) / P_H[k]).mean()]
    cells += [np.abs(100 * (vals[q] - hH[q][k]) / hH[q][k]).mean()
              for q in ("hf", "hg", "sf", "sg")]
    rows.append(dict(zip(["series", "P_vs_Linde", "P_oper_40C",
                          "P_vs_Helmholtz", "hf", "hg", "sf", "sg", "n"],
                         [lab] + cells + [int(k.sum())])))
    print(f"{lab:<20}" + "".join(f"{c:>12.3f}" for c in cells[:3])
          + "".join(f"{c:>9.3f}" for c in cells[3:])
          + f"{int(k.sum()):>5d}")

Pm = np.array([CP.PropsSI("P", "T", T, "Q", 0, "R32") / 1e5 for T in L_T])
helm_row = dict(series="Helmholtz",
                P_vs_Linde=np.abs(100 * (Pm - L_P) / L_P).mean(),
                P_oper_40C=np.abs(100 * (Pm[OPER] - L_P[OPER])
                                  / L_P[OPER]).mean(),
                P_vs_Helmholtz=0.0, hf=0.0, hg=0.0, sf=0.0, sg=0.0,
                n=len(L_T))
rows.append(helm_row)
print(f"{'Helmholtz':<20}{helm_row['P_vs_Linde']:>12.3f}"
      f"{helm_row['P_oper_40C']:>12.3f}"
      f"{0.0:>12.3f}{0.0:>9.3f}{0.0:>9.3f}{0.0:>9.3f}{0.0:>9.3f}"
      f"{len(L_T):>5d}")

with open("compare_cp_methods_R32_best_1119.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["series", "P_vs_Linde",
                                       "P_oper_40C",
                                       "P_vs_Helmholtz", "hf", "hg", "sf",
                                       "sg", "n"])
    w.writeheader(); w.writerows(rows)

print("\n   h and s percentages are against Helmholtz and are IIR-anchored;")
print("   they rank the methods, they are not an error bar.")
print("\nwrote ph_diagram_R32_best_1119.png/.pdf, ts_diagram_R32_best_1119.png/.pdf")
print("      compare_cp_methods_R32_best_1119.csv")
