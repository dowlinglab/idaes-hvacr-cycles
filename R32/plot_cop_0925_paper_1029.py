"""
plot_cop_0925_paper_1029.py -- R-32 COP vs ambient, 09/25 SPGP delivery,
paper style.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 10/29/2026

What this does
    The same publication style as plot_cop_fullload_paper_1015.py -- no
    title, legend top right, full box, LaTeX axis labels, ticks inward on
    all four sides -- with the four 09/25 SPGP rows plotted against the
    references: Carnot, Helmholtz, PR/NIST, PR/GCGP and the 09/19 SPGP row
    they replace.

    Only points IPOPT returned as 'optimal' are plotted. A method missing
    any of the four ambients is DROPPED from the figure and named in the
    stdout report, so a partial curve is never drawn as if it were whole.
Why
    Shilpa, 10/29: COP vs ambient for the SPGP data received after 09/19.
Basis
    T_evap -29 C, T_cond = T_amb + 9 K, SH/SC optimised in 3..8 K, eta 0.80.
Inputs
    sweep_eq_PR_0925_1029.csv           PR, equation-oriented cycle
    sweep_helmholtz_maximized_1015.csv  Helmholtz, IDAES, maximised
Outputs
    cop_vs_ambient_0925_paper_1029.png / .pdf
Run
    python plot_cop_0925_paper_1029.py
"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AMB = [10.0, 15.0, 20.0, 25.0]

# Best COP over the square run and both optimiser starts. SPGP's optimum is
# not always at SH = 3 K, so taking the max is what makes the comparison fair.
pr, seen = {}, {}
for r in csv.DictReader(open("sweep_eq_PR_0925_1029.csv")):
    seen.setdefault(r["method"], set())
    if r["term"] != "optimal":
        continue
    k = (r["method"], float(r["T_amb"]))
    pr[k] = max(pr.get(k, 0.0), float(r["cop"]))
    seen[r["method"]].add(float(r["T_amb"]))

helm, carnot = {}, {}
for r in csv.DictReader(open("sweep_helmholtz_maximized_1015.csv")):
    a = float(r["ambient_C"])
    helm[a] = float(r["cop"])
    carnot[a] = float(r["carnot"])

# label, csv method name, colour, marker, linestyle
WANTED = [
    ("PR / NIST",              "NIST",             "#2a78d6", "s", "-"),
    ("PR / GCGP",              "GCGP",             "#eb6834", "^", "-"),
    ("PR / SPGP 09/19",        "SPGP_0919",        "#1baf7a", "D", (0, (6, 2))),
    ("PR / FP single 09/25",   "FP_single_0925",   "#8e44ad", "v", "-"),
    ("PR / GCN single 09/25",  "GCN_single_0925",  "#c0392b", "<", "-"),
    ("PR / FP agentic 09/25",  "FP_agentic_0925",  "#16a085", ">", "-"),
    ("PR / GCN agentic 09/25", "GCN_agentic_0925", "#7f8c8d", "P", "-"),
]

plotted, dropped = [], []
for lab, meth, col, mk, ls in WANTED:
    if all((meth, a) in pr for a in AMB):
        plotted.append((lab, {a: pr[(meth, a)] for a in AMB}, col, mk, ls))
    else:
        got = sorted(seen.get(meth, set()))
        dropped.append((lab, meth, got))

# mathtext rather than usetex: renders the same labels without needing a
# LaTeX installation. Set text.usetex=True if a full TeX toolchain is present.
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

fig, ax = plt.subplots(figsize=(6.4, 4.8))

for lab, vals, col, mk, ls in series:
    ax.plot(AMB, [vals[a] for a in AMB], color=col, lw=1.6, ls=ls, marker=mk,
            ms=6, markerfacecolor=("none" if lab == "Helmholtz" else col),
            markeredgecolor=col, markeredgewidth=1.2, label=lab,
            zorder=5 if lab == "Helmholtz" else 3)

ax.set_xlabel(r"$T_{\mathrm{amb}}$ ($^\circ$C)")
ax.set_ylabel(r"$\mathrm{COP}$")
ax.set_xticks(AMB)
ax.set_xlim(8.5, 26.5)

ymax = max(max(v.values()) for _, v, _, _, _ in series)
ymin = min(min(v.values()) for _, v, _, _, _ in series)
pad = 0.12 * (ymax - ymin)
ax.set_ylim(ymin - pad, ymax + 2.2 * pad)   # headroom for the legend
ax.minorticks_on()
ax.tick_params(which="minor", top=True, right=True)

for sp in ax.spines.values():
    sp.set_visible(True)

ax.legend(loc="upper right", frameon=True, framealpha=1.0, edgecolor="0.3",
          fancybox=False, fontsize=8.5, handlelength=2.4, borderpad=0.5,
          labelspacing=0.35)

fig.tight_layout()
fig.savefig("cop_vs_ambient_0925_paper_1029.png", dpi=300)
fig.savefig("cop_vs_ambient_0925_paper_1029.pdf")

cols = [lab for lab, *_ in series]
print("".join(f"{c:>24s}" for c in ["T_amb"] + cols))
for a in AMB:
    print(f"{a:24.0f}" + "".join(f"{v[a]:24.4f}" for _, v, _, _, _ in series))

if dropped:
    print("\nDROPPED -- not every ambient returned 'optimal':")
    for lab, meth, got in dropped:
        g = ", ".join(f"{a:.0f}" for a in got) if got else "none"
        print(f"  {lab:26s} ({meth})  optimal at: {g}")
print("\nwrote cop_vs_ambient_0925_paper_1029.png and .pdf")
