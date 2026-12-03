"""
plot_cop_R32_best_1119.py -- COP vs ambient for exactly the series on the
p-h / T-s benchmark figure.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/19/2026

Why these four
    Same series as ph_diagram_R32_best_1119 / ts_diagram_R32_best_1119:
    Helmholtz, PR/NIST and the best-scoring SPGP row (fp_single_0919),
    plus Carnot as the ceiling. Keeping the two figures on the same series
    and the same colours is the point -- one shows the property fit, the
    other shows what that fit does to the cycle.

    "Best SPGP" was measured, not assumed: every SPGP row was scored on
    saturation pressure against Linde over -40..40 C and on saturated-
    vapour h and s against Helmholtz. fp_single_0919 wins both.

Basis
    R-32, T_evap -29 C, T_cond = T_amb + 9 K, SH/SC optimised 3-8 K,
    eta 0.80. Numbers from cop_vs_ambient_1026_1029.csv.
Outputs
    cop_vs_ambient_R32_best_1119.png (300 dpi) and .pdf
Run
    python plot_cop_R32_best_1119.py
"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = list(csv.DictReader(open("cop_vs_ambient_1026_1029.csv")))
AMB = [float(r["T_amb_C"]) for r in rows]
col = lambda k: [float(r[k]) for r in rows]

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "font.size": 11,
    "axes.linewidth": 1.0,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 5, "ytick.major.size": 5,
    "xtick.minor.size": 3, "ytick.minor.size": 3,
})

# label, csv column, colour, marker, linestyle -- colours match the p-h/T-s
# benchmark figure so a method looks the same on both.
SERIES = [
    ("Carnot",          "Carnot",           "0.35",    None, (0, (5, 3))),
    ("Helmholtz",       "Helmholtz",        "k",       "o",  "-"),
    ("PR / NIST",       "PR / NIST",        "#2a78d6", "s",  "-"),
    ("SPGP",            "PR / SPGP 09/19",  "#1baf7a", "D",  "-"),
]

fig, ax = plt.subplots(figsize=(6.2, 4.6))
for lab, key, c, mk, ls in SERIES:
    ax.plot(AMB, col(key), color=c, lw=1.6, ls=ls, marker=mk, ms=6,
            markerfacecolor=("none" if lab == "Helmholtz" else c),
            markeredgecolor=c, markeredgewidth=1.2, label=lab,
            zorder=5 if lab == "Helmholtz" else 3)

ax.set_xlabel(r"$T_{\mathrm{amb}}$ ($^\circ$C)")
ax.set_ylabel(r"$\mathrm{COP}$")
ax.set_xticks(AMB)
ax.set_xlim(8.5, 26.5)
ax.set_ylim(1.8, 5.5)
ax.minorticks_on()
ax.tick_params(which="minor", top=True, right=True)
ax.legend(loc="upper right", frameon=True, framealpha=1.0, edgecolor="0.3",
          fancybox=False, fontsize=9.5, handlelength=2.4, borderpad=0.6)

fig.tight_layout()
fig.savefig("cop_vs_ambient_R32_best_1119.png", dpi=300)
fig.savefig("cop_vs_ambient_R32_best_1119.pdf")

print(f"{'T_amb':>7}" + "".join(f"{l:>18s}" for l, *_ in SERIES))
for i, a in enumerate(AMB):
    print(f"{a:7.0f}" + "".join(f"{col(k)[i]:18.4f}" for _, k, *_ in SERIES))
h = col("Helmholtz")
print("\n   deviation from Helmholtz, %")
for lab, key, *_ in SERIES[2:]:
    print(f"   {lab:<18}" + "".join(
        f"{100*(col(key)[i]-h[i])/h[i]:>9.2f}" for i in range(len(AMB))))
print("\nwrote cop_vs_ambient_R32_best_1119.png and .pdf")
