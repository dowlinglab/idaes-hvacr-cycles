"""
plot_cop_R1234zeZ_paper_1029.py -- R-1234ze(Z) COP vs condensing
temperature, paper style.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 10/29/2026

What this does
    The same publication style as plot_cop_1026_paper_1029.py (R-32) -- no
    title, legend top right, full box, LaTeX axis labels, ticks inward on
    all four sides -- and the same palette, so a method keeps its colour
    across both fluids:

        Helmholtz            black, open circles
        PR / REFPROP         #2a78d6  blue      (the NIST slot)
        SPGP direct 10/26    #8e44ad  purple
        SPGP recon  10/26    #c0392b  red
        Carnot               grey, dashed

    Only points IPOPT returned as 'optimal' are plotted, and a method
    missing any condensing temperature is dropped and named in the report.
Why
    Shilpa, 10/29.
Basis
    T_evap 30 C, SH/SC optimised in 3..8 K, eta 0.80.
    THE WINDOW IS NOT FROM A PAPER -- chosen 10/08, pending sign-off with
    Tina. See sweep_eq_PR_R1234zeZ_1029.py.
Inputs
    sweep_eq_PR_R1234zeZ_1029.csv   PR, equation-oriented cycle
    helmholtz_R1234zeZ_1029.csv     Helmholtz reference + Carnot
Outputs
    cop_vs_tcond_R1234zeZ_paper_1029.png / .pdf
    cop_vs_tcond_R1234zeZ_1029.csv  the plotted table
Run
    python plot_cop_R1234zeZ_paper_1029.py
"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TCOND = [70.0, 80.0, 90.0, 100.0]

# Best COP over the square run and both optimiser starts.
pr, seen = {}, {}
for r in csv.DictReader(open("sweep_eq_PR_R1234zeZ_1029.csv")):
    seen.setdefault(r["method"], set())
    if r["term"] != "optimal" or r["wet_discharge"] == "True":
        continue
    k = (r["method"], float(r["T_cond"]))
    pr[k] = max(pr.get(k, 0.0), float(r["cop"]))
    seen[r["method"]].add(float(r["T_cond"]))

helm, carnot = {}, {}
for r in csv.DictReader(open("helmholtz_R1234zeZ_1029.csv")):
    if not r["cop"]:
        continue
    t = float(r["T_cond_C"])
    helm[t] = float(r["cop"])
    carnot[t] = float(r["carnot"])

# Same colours as the R-32 figures.
WANTED = [
    ("PR / REFPROP",         "PR",          "#2a78d6", "s", "-"),
    ("PR / SPGP direct 10/26", "SPGP_direct", "#8e44ad", "v", "-"),
    ("PR / SPGP recon 10/26",  "SPGP_recon",  "#c0392b", "P", "-"),
]

plotted, dropped = [], []
for lab, meth, col, mk, ls in WANTED:
    if all((meth, t) in pr for t in TCOND):
        plotted.append((lab, {t: pr[(meth, t)] for t in TCOND}, col, mk, ls))
    else:
        dropped.append((lab, meth, sorted(seen.get(meth, set()))))

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "font.size": 11,
    "axes.linewidth": 1.0,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 5,
    "ytick.major.size": 5,
    "xtick.minor.size": 3,
    "ytick.minor.size": 3,
})

series = [(r"Carnot",    carnot, "0.35", None, (0, (5, 3))),
          (r"Helmholtz", helm,   "k",    "o",  "-")] + plotted

fig, ax = plt.subplots(figsize=(6.2, 4.7))

for lab, vals, col, mk, ls in series:
    ax.plot(TCOND, [vals[t] for t in TCOND], color=col, lw=1.6, ls=ls,
            marker=mk, ms=6,
            markerfacecolor=("none" if lab == "Helmholtz" else col),
            markeredgecolor=col, markeredgewidth=1.2, label=lab,
            zorder=5 if lab == "Helmholtz" else 3)

ax.set_xlabel(r"$T_{\mathrm{cond}}$ ($^\circ$C)")
ax.set_ylabel(r"$\mathrm{COP}$")
ax.set_xticks(TCOND)
ax.set_xlim(67, 103)

ymax = max(max(v.values()) for _, v, _, _, _ in series)
ymin = min(min(v.values()) for _, v, _, _, _ in series)
pad = 0.10 * (ymax - ymin)
ax.set_ylim(ymin - pad, ymax + 1.7 * pad)
ax.minorticks_on()
ax.tick_params(which="minor", top=True, right=True)

for sp in ax.spines.values():
    sp.set_visible(True)

ax.legend(loc="upper right", frameon=True, framealpha=1.0, edgecolor="0.3",
          fancybox=False, fontsize=8.5, handlelength=2.4, borderpad=0.5,
          labelspacing=0.35)

fig.tight_layout()
fig.savefig("cop_vs_tcond_R1234zeZ_paper_1029.png", dpi=300)
fig.savefig("cop_vs_tcond_R1234zeZ_paper_1029.pdf")

cols = [lab for lab, *_ in series]
with open("cop_vs_tcond_R1234zeZ_1029.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["T_cond_C"] + cols)
    for t in TCOND:
        w.writerow([t] + [f"{v[t]:.4f}" for _, v, _, _, _ in series])

print("".join(f"{c:>24s}" for c in ["T_cond"] + cols))
for t in TCOND:
    print(f"{t:24.0f}" + "".join(f"{v[t]:24.4f}" for _, v, _, _, _ in series))

print("\n   deviation from Helmholtz, %")
for lab, vals, *_ in plotted:
    print(f"   {lab:<26}" +
          "".join(f"{100 * (vals[t] - helm[t]) / helm[t]:>10.2f}" for t in TCOND))

if dropped:
    print("\nDROPPED -- not every condensing temperature returned 'optimal':")
    for lab, meth, got in dropped:
        g = ", ".join(f"{t:.0f}" for t in got) if got else "none"
        print(f"  {lab:26s} ({meth})  optimal at: {g}")
print("\nwrote cop_vs_tcond_R1234zeZ_paper_1029.png, .pdf and "
      "cop_vs_tcond_R1234zeZ_1029.csv")
