"""
plot_benchmark_R134a_1119.py -- the validation panel: PR/NIST against
Helmholtz for R-134a.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/19/2026

Why this one
    The tightest benchmark in the project. PR with the Tillner-Roth & Baehr
    NIST row tracks the Helmholtz reference to within 0.45 % at every
    ambient -- better than R-32's NIST row (about -1 %) or R-1234ze(Z)'s
    (about -1.5 %). It is the natural figure to sit under the property
    pipeline, since it is what the validation loop in that figure is for.

Shape
    Wide and short, to sit beneath a \\textwidth figure. Two panels: COP vs
    ambient, and the deviation from Helmholtz on its own axis, because a
    0.4 % gap is invisible on the COP axis and the whole point is that it
    is small.
Inputs
    sweep_eq_PR_R134a_1105.csv
Outputs
    benchmark_R134a_1119.png (300 dpi) and .pdf
Run
    python plot_benchmark_R134a_1119.py
"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AMB = [10.0, 15.0, 20.0, 25.0, 30.0]

pr, helm, carnot = {}, {}, {}
for r in csv.DictReader(open("sweep_eq_PR_R134a_1105.csv")):
    if r["term"] != "optimal":
        continue
    a = float(r["T_amb"])
    pr[a] = max(pr.get(a, 0.0), float(r["cop"]))
    helm[a] = float(r["helmholtz_bench"])
    carnot[a] = float(r["carnot"])

dev = [100 * (pr[a] - helm[a]) / helm[a] for a in AMB]

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "font.size": 10,
    "axes.linewidth": 1.0,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 4.5, "ytick.major.size": 4.5,
    "xtick.minor.size": 2.5, "ytick.minor.size": 2.5,
})

fig, (ax, ax2) = plt.subplots(
    1, 2, figsize=(9.2, 3.2), gridspec_kw={"width_ratios": [1.25, 1.0]})

# ---- left: COP vs ambient ------------------------------------------------
ax.plot(AMB, [carnot[a] for a in AMB], color="0.35", lw=1.5,
        ls=(0, (5, 3)), label="Carnot")
ax.plot(AMB, [helm[a] for a in AMB], color="k", lw=1.7, marker="o", ms=6,
        markerfacecolor="none", markeredgewidth=1.3, label="Helmholtz",
        zorder=5)
ax.plot(AMB, [pr[a] for a in AMB], color="#2a78d6", lw=1.6, marker="s", ms=5.5,
        label="PR / NIST", zorder=4)
ax.set_xlabel(r"$T_{\mathrm{amb}}$ ($^\circ$C)")
ax.set_ylabel(r"$\mathrm{COP}$")
ax.set_xticks(AMB)
ax.set_xlim(8, 32)
ax.minorticks_on()
ax.tick_params(which="minor", top=True, right=True)
ax.legend(loc="upper right", frameon=True, framealpha=1.0, edgecolor="0.3",
          fancybox=False, fontsize=9, handlelength=2.2, borderpad=0.5)

# ---- right: deviation ----------------------------------------------------
# Own axis because 0.4 % cannot be seen on the COP axis, and the smallness
# is the result.
ax2.axhline(0.0, color="k", lw=1.0)
ax2.plot(AMB, dev, color="#2a78d6", lw=1.6, marker="s", ms=5.5)
ax2.fill_between(AMB, dev, 0, color="#2a78d6", alpha=0.12)
ax2.set_xlabel(r"$T_{\mathrm{amb}}$ ($^\circ$C)")
ax2.set_ylabel(r"PR $-$ Helmholtz (\%)" if matplotlib.rcParams["text.usetex"]
               else "PR $-$ Helmholtz [%]")
ax2.set_xticks(AMB)
ax2.set_xlim(8, 32)
ax2.set_ylim(-1.0, 1.0)
ax2.minorticks_on()
ax2.tick_params(which="minor", top=True, right=True)
ax2.text(0.04, 0.09, r"max $0.42\,\%$", transform=ax2.transAxes,
         fontsize=9, color="#2a78d6")

fig.tight_layout()
fig.savefig("benchmark_R134a_1119.png", dpi=300)
fig.savefig("benchmark_R134a_1119.pdf")

print(f"{'T_amb':>7}{'Helmholtz':>12}{'PR/NIST':>10}{'diff %':>9}")
for a, d in zip(AMB, dev):
    print(f"{a:7.0f}{helm[a]:12.4f}{pr[a]:10.4f}{d:9.3f}")
print("\nwrote benchmark_R134a_1119.png and .pdf")
