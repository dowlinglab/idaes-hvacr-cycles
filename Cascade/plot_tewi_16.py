"""
plot_tewi_16.py -- TEWI bar charts for the 16 DOE reference cities.
Reads tewi_outputs/tewi_16cities_results.csv.
One figure per cycle (one panel per PNG, no side-by-side panels).
Vertical stacked bars, cities on x in climate-zone order (the layout she chose, "template A").
Both figures share the same y axis so they compare directly.
Fluid = color (same colors and font sizes as the COP figures). Component = fill style:
  electricity = solid, leaks = hatched, end of life = light tint.
Outputs: tewi_outputs/tewi16_single_stage.png/.pdf, tewi16_cascade.png/.pdf
"""
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(HERE, "tewi_outputs")
PREVIEW_NOTE = ""   # constant load 81.9 kW (ORNL) is a stated assumption (no hourly load profile)

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 14, "axes.labelsize": 18,
    "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": False, "ytick.right": True, "legend.frameon": False, "hatch.linewidth": 0.6,
})
FIGSIZE = (11, 6.2)                                # in; fonts match the COP figures (ticks 14, labels 18, legend 13)
LEGEND_FS = 13
FLUIDS = ["R134a", "R515B", "R1234yf"]
LABEL = {"R134a": "R-134a", "R515B": "R-515B", "R1234yf": "R-1234yf"}
COLOR = {"R134a": "#000000", "R515B": "#E69F00", "R1234yf": "#AA3377"}   # R-515B orange (Okabe-Ito): blue was too close to black on projectors
CYCLES = ["Single stage", "Cascade (with CO2)"]
LABEL_TAIL = {"Single stage": "", "Cascade (with CO2)": r"/R-744 (CO$_2$)"}   # same naming as the COP figures (no titles)
OUT_NAME = {"Single stage": "tewi16_single_stage", "Cascade (with CO2)": "tewi16_cascade"}
YLABEL = r"TEWI over $n = 15$ yr [t CO$_2$e]"


def tint(color, f=0.65):
    r, g, b = to_rgb(color)
    return (r + (1 - r) * f, g + (1 - g) * f, b + (1 - b) * f)


def load():
    d = pd.read_csv(os.path.join(OUT_DIR, "tewi_16cities_results.csv"))
    d["key"] = d["zone"] + "|" + d["City"]
    order = list(dict.fromkeys(d["zone"] + "|" + d["City"]))      # file order = climate-zone order
    return d, order


def legend_handles(cyc):
    fl = [Patch(facecolor=COLOR[f], label=LABEL[f] + LABEL_TAIL[cyc]) for f in FLUIDS]
    comp = [Patch(facecolor="0.3", label="Electricity, $E\\beta n$"),
            Patch(facecolor="white", edgecolor="0.3", hatch="////", label="Leaks, GWP$\\,mLn$"),
            Patch(facecolor="0.8", label="End of life, GWP$\\,m(1-\\alpha)$")]
    return fl + comp


def one_cycle(d, order, cyc, y_max):
    fig, ax = plt.subplots(figsize=FIGSIZE)
    n = len(order)
    w = 0.26
    x = np.arange(n)
    for j, f in enumerate(FLUIDS):
        s = d[(d.Cycle == cyc) & (d.Refrigerant == f)].set_index("key").loc[order]
        xx = x + (j - 1) * w
        ax.bar(xx, s.electricity_t, w, color=COLOR[f], edgecolor="white", linewidth=0.3)
        ax.bar(xx, s.leaks_t, w, bottom=s.electricity_t, color="white", edgecolor=COLOR[f],
               hatch="////", linewidth=0.5)
        ax.bar(xx, s.end_of_life_t, w, bottom=s.electricity_t + s.leaks_t, color=tint(COLOR[f]),
               edgecolor="white", linewidth=0.3)
    ax.set_ylabel(YLABEL)
    ax.grid(axis="y", color="0.88", linewidth=0.5)
    ax.set_axisbelow(True)
    ax.set_xlim(-0.6, n - 0.4)
    ax.set_ylim(0, y_max)
    ax.set_xticks(x, [o.replace("|", " ") for o in order], rotation=40, ha="right",
                  rotation_mode="anchor")
    # legend above the axes, 3 columns: fluids in row 1, components in row 2
    ax.legend(handles=legend_handles(cyc), ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.02),
              fontsize=LEGEND_FS)
    if PREVIEW_NOTE:
        fig.text(0.995, 0.005, PREVIEW_NOTE, ha="right", va="bottom", fontsize=10, color="0.4", style="italic")
    fig.tight_layout()
    return fig


def main():
    d, order = load()
    y_max = 1.05 * d["TEWI_t"].max()          # same y axis for both cycles
    for cyc in CYCLES:
        fig = one_cycle(d, order, cyc, y_max)
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(OUT_DIR, OUT_NAME[cyc] + "." + ext), dpi=300, bbox_inches="tight")
        plt.close(fig)
        print("Saved tewi_outputs/" + OUT_NAME[cyc] + ".png/.pdf")


if __name__ == "__main__":
    main()
