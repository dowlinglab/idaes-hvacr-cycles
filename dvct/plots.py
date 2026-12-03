"""
plots.py -- every figure, from the spreadsheets only.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/20/2026  (rewritten 11/29/2026 for the six-stage pipeline)

What this does
    Six figures. Reads CSV, draws, writes PDF and PNG. Nothing else.

        1  p-T    saturation pressure, three tiers          sat_curves.csv
        2  p-h    dome, three tiers                         sat_curves.csv
        3  T-s    dome, three tiers                         sat_curves.csv
        4  AAD    saturation pressure error by method       pr_error.csv
        5  COP    vs condenser temperature, three tiers     pr_screen32.csv
        6  COST   IPOPT time against total wall time        pr_screen32.csv

Basis
    NO RECOMPUTATION. CoolProp, IDAES and Pyomo are not imported here. If a
    number is on a figure it came out of a CSV that a gated stage wrote.
    That is the design: a figure cannot disagree with the table it is
    supposed to be showing, and redrawing takes seconds rather than hours.
    LIMIT: a stale CSV makes a stale figure, silently. Every file is listed
    with its row count and modification time as it is read, so the figures
    can be dated.
Outputs
    figures/*.pdf and figures/*.png
Run
    python plots.py              everything
    python plots.py R32 R134a    only these fluids
"""
from __future__ import annotations

import csv
import os
import sys
import time
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
# WRITES GO TO $DVCT_OUT WHEN IT IS SET; READS ALWAYS COME FROM data/.
# A verification run can therefore see the real inputs and cannot touch
# them. Unset, everything behaves exactly as before. (Shilpa, 12/02.)
#     DVCT_OUT=verify_out python <this file>
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
FIGS = os.path.join(OUTDIR if OUTDIR != DATA else HERE, "figures")

# LaTeX-style axes and ticks with no LaTeX install needed: mathtext "cm" is
# Computer Modern, which is what LaTeX sets by default. Ticks inward on all
# four sides, the usual journal convention.
plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "legend.fontsize": 8,
    "legend.frameon": True,
    "legend.framealpha": 1.0,
    "legend.edgecolor": "0.3",
    "legend.fancybox": False,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

# One colour per method, held across every figure, so a method looks the
# same everywhere. Same convention as the committed R-32 figures.
TIER = {
    "Helmholtz": ("k", "-", 2.4),
    "NIST": ("#2a78d6", "-", 1.6),
    "legacy_NIST": ("#2a78d6", "--", 1.4),
    "SPGP_recon": ("#1baf7a", "-", 1.6),
    "SPGP_recon_v2": ("#d96c2a", "-", 1.4),
    "SPGP_direct": ("#b03060", "-", 1.4),
}
DEFAULT = ("0.6", ":", 1.0)

LBL = {"Helmholtz": "Helmholtz (CoolProp)", "NIST": "PR / NIST",
       "legacy_NIST": "PR / NIST (legacy)", "SPGP_recon": "PR / SPGP",
       "SPGP_recon_v2": "PR / SPGP (recon.)",
       "SPGP_direct": "PR / SPGP (direct)"}


def style(m):
    return TIER.get(m, DEFAULT)


def read(name):
    path = os.path.join(DATA, name)
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    stamp = time.strftime("%Y-%m-%d %H:%M",
                          time.localtime(os.path.getmtime(path)))
    print("   %-20s %6d rows   %s" % (name, len(rows), stamp))
    return rows


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def save(fig, stem):
    os.makedirs(FIGS, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIGS, "%s.%s" % (stem, ext)))
    plt.close(fig)


# --------------------------------------------------- 1, 2, 3  domes -----
def curves(rows, fluid):
    """{method: {quantity: [values]}} for one fluid, ordered by temperature."""
    out = defaultdict(lambda: defaultdict(list))
    sel = sorted((r for r in rows if r["fluid"] == fluid),
                 key=lambda r: (r["method"], float(r["T_K"])))
    for r in sel:
        d = out[r["method"]]
        d["T"].append(float(r["T_K"]) - 273.15)
        for q in ("Psat_bar", "hf", "hg", "sf", "sg"):
            d[q].append(num(r.get(q)))
    return out


def dome_xy(d, pair, yk):
    """The two branches joined into one line: liquid up, vapour back down."""
    f, g = pair
    xs = [v for v in d[f] if v is not None]
    xs += [v for v in reversed(d[g]) if v is not None]
    ys = [y for y, v in zip(d[yk], d[f]) if v is not None]
    ys += [y for y, v in zip(reversed(d[yk]), reversed(d[g]))
           if v is not None]
    return xs, ys


def fig_pT(rows, fluid):
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    for m, d in sorted(curves(rows, fluid).items()):
        c, ls, lw = style(m)
        ax.semilogy(d["T"], d["Psat_bar"], color=c, ls=ls, lw=lw,
                    label=LBL.get(m, m))
    ax.set_xlabel(r"$T$ [$^\circ$C]")
    ax.set_ylabel(r"$P_\mathrm{sat}$ [bar]")
    ax.set_title("%s   saturation pressure" % fluid)
    ax.grid(True, which="both", ls=":", alpha=0.45)
    ax.legend(loc="lower right")
    save(fig, "pT_%s" % fluid)


def fig_ph(rows, fluid):
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    drawn = 0
    for m, d in sorted(curves(rows, fluid).items()):
        if not any(v is not None for v in d["hf"]):
            continue
        c, ls, lw = style(m)
        xs, ys = dome_xy(d, ("hf", "hg"), "Psat_bar")
        ax.semilogy(xs, ys, color=c, ls=ls, lw=lw, label=LBL.get(m, m))
        drawn += 1
    if not drawn:
        plt.close(fig)
        return
    ax.set_xlabel(r"$h$ [kJ/kg]")
    ax.set_ylabel(r"$P$ [bar]")
    ax.set_title(r"%s   $p$--$h$ dome" % fluid)
    ax.grid(True, which="both", ls=":", alpha=0.45)
    ax.legend(loc="lower left")
    save(fig, "ph_%s" % fluid)


def fig_Ts(rows, fluid):
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    drawn = 0
    for m, d in sorted(curves(rows, fluid).items()):
        if not any(v is not None for v in d["sf"]):
            continue
        c, ls, lw = style(m)
        xs, ys = dome_xy(d, ("sf", "sg"), "T")
        ax.plot(xs, ys, color=c, ls=ls, lw=lw, label=LBL.get(m, m))
        drawn += 1
    if not drawn:
        plt.close(fig)
        return
    ax.set_xlabel(r"$s$ [kJ/kg/K]")
    ax.set_ylabel(r"$T$ [$^\circ$C]")
    ax.set_title(r"%s   $T$--$s$ dome" % fluid)
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(loc="lower left")
    save(fig, "Ts_%s" % fluid)


# ------------------------------------------------------ 4  AAD bars -----
def median(v):
    s = sorted(v)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def fig_aad(rows):
    """Median saturation-pressure AAD per method. GAP 1 against GAP 2.

    Log axis because the two gaps are two orders of magnitude apart, which
    is the finding and would be invisible on a linear one.
    """
    acc = defaultdict(list)
    for r in rows:
        if r["range"] != "oper":
            continue
        v = num(r["Psat_bar"])
        if v is not None:
            acc[r["method"]].append(v)
    keep = {k: v for k, v in acc.items() if len(v) >= 3}
    order = sorted(keep, key=lambda k: median(keep[k]))
    med = [median(keep[k]) for k in order]

    fig, ax = plt.subplots(figsize=(5.6, 3.2))
    ax.barh(range(len(order)), med, color=[style(k)[0] for k in order],
            edgecolor="0.25", height=0.6)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([LBL.get(k, k) for k in order])
    ax.set_xscale("log")
    ax.set_xlabel(r"median AAD in $P_\mathrm{sat}$ [%]")
    ax.set_title("Saturation pressure error, operating range")
    for i, (k, v) in enumerate(zip(order, med)):
        ax.text(v * 1.3, i, "%.2f %%  ($n$=%d)" % (v, len(keep[k])),
                va="center", fontsize=8)
    ax.set_xlim(right=max(med) * 25)
    ax.grid(True, axis="x", which="both", ls=":", alpha=0.45)
    save(fig, "aad_psat")


# ---------------------------------------------------------- 5  COP -----
def fig_cop(rows, fluid, duty):
    """COP against condenser temperature. Helmholtz, PR/NIST, PR/SPGP."""
    sel = [r for r in rows
           if r["fluid"] == fluid and r["duty_group"] == duty
           and r["mode"] == "optimize" and r["ok"] == "True"
           and r["checks_ok"] == "True"]
    if len(sel) < 2:
        return False
    fig, ax = plt.subplots(figsize=(5.0, 3.6))

    ref = sorted({(float(r["T_cond"]), num(r["cop_helm"])) for r in sel
                  if num(r["cop_helm"]) is not None})
    if len(ref) >= 2:
        c, ls, lw = style("Helmholtz")
        ax.plot([x for x, _ in ref], [y for _, y in ref], color=c, ls=ls,
                lw=lw, marker="o", ms=3.5, label=LBL["Helmholtz"])

    by = defaultdict(list)
    for r in sel:
        by[r["method"]].append((float(r["T_cond"]), float(r["cop"])))
    for m in sorted(by):
        c, ls, lw = style(m)
        pts = sorted(by[m])
        ax.plot([x for x, _ in pts], [y for _, y in pts], color=c, ls=ls,
                lw=lw, marker="s", ms=3.0, label=LBL.get(m, m))

    ax.set_xlabel(r"$T_\mathrm{cond}$ [$^\circ$C]")
    ax.set_ylabel("COP")
    ax.set_title("%s   %s" % (fluid, duty))
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(loc="best")
    save(fig, "cop_%s_%s" % (fluid, duty))
    return True


# --------------------------------------------------------- 6  cost -----
def fig_cost(rows):
    """Where the time goes. IPOPT against the Pyomo file round trip."""
    pair = []
    for r in rows:
        w = num(r.get("ipopt_wall_s"))
        c = (num(r.get("ipopt_cpu_s")) or 0.0) + (num(r.get("ipopt_nlp_s")) or 0.0)
        if w:
            pair.append((w, c))
    if not pair:
        return
    tot_w = sum(a for a, _ in pair)
    tot_c = sum(b for _, b in pair)

    fig, ax = plt.subplots(figsize=(5.2, 2.6))
    ax.barh([0], [tot_c], color="#2a78d6", edgecolor="0.25", height=0.5,
            label="IPOPT")
    ax.barh([0], [tot_w - tot_c], left=[tot_c], color="0.78",
            edgecolor="0.25", height=0.5, label="Pyomo file round trip")
    ax.set_yticks([])
    ax.set_xlabel("total time over the whole screen [s]")
    ax.set_title("%d solver calls: IPOPT is %.1f %% of wall time"
                 % (len(pair), 100.0 * tot_c / tot_w))
    ax.legend(loc="lower right")
    ax.grid(True, axis="x", ls=":", alpha=0.45)
    save(fig, "cost_ipopt")


# ---------------------------------------------------------- main -------
def main(only=None):
    print("reading:")
    sat = read("sat_curves.csv")
    err = read("pr_error.csv")
    try:
        cop = read("pr_screen32.csv")
    except OSError:
        cop = []
        print("   pr_screen32.csv missing -- COP figures skipped")

    fluids = sorted({r["fluid"] for r in sat})
    if only:
        fluids = [f for f in fluids if f in only]

    for f in fluids:
        fig_pT(sat, f)
        fig_ph(sat, f)
        fig_Ts(sat, f)
    print("\n   %d fluids x 3 property figures" % len(fluids))

    fig_aad(err)
    print("   aad_psat")

    if cop:
        combos = sorted({(r["fluid"], r["duty_group"]) for r in cop
                         if not only or r["fluid"] in only})
        n = sum(1 for f, d in combos if fig_cop(cop, f, d))
        print("   %d of %d fluid/duty COP figures" % (n, len(combos)))
        fig_cost(cop)
        print("   cost_ipopt")
    print("\nwritten to %s" % FIGS)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:] or None))
