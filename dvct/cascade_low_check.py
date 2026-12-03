"""
cascade_low_check.py -- who qualifies for the CASCADE_LOW duty, and why.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 12/02/2026

What this does
    Regenerates every number quoted when the CASCADE_LOW duty was proposed
    and approved on 12/02, so none of them rests on a throwaway script.

    The duty was added to fluids.py for R-23 and R-13. R-116 was NOT
    admitted; it fails criterion 3 by one percent and is getting a cycle of
    its own instead. That one-percent claim is the reason this file exists:
    it is a close call, so it has to be reproducible.

Source of the duty
    Gimenez-Prades, P., Udroiu, C.-M., Navarro-Esbri, J. and
    Mota-Babiloni, A. (2025), "Thermodynamic Evaluation of Low-GWP A1
    Refrigerants for Ultra-Low Temperature Refrigeration Applications",
    Energies 18(16) 4428.  DOI 10.3390/en18164428.  Section 2.3.

    THEIRS:  T_evap -70 C (coldest of their three LTS evaporation
             temperatures, -70/-60/-50 C); SH 7 K; SC 2 K; the 5 K
             LTS-condensation to HTS-evaporation approach; mark = R-23,
             which is their named pure low-temperature-stage baseline.
    OURS:    THE CONDENSER SWEEP, -40 to -20 C in 5 K steps. Their own
             LTS condensation temperature IS swept (their Figure 3), but
             the values live only in an image axis and in Table 2; the
             HTML tables are images and the PDF and XML both refused, so
             they could not be read. We chose the range. eta = 0.70 is
             ours too -- they use a compression-ratio correlation.

Basis
    The six criteria and their thresholds are NOT redefined here. This
    file imports criteria.evaluate and calls it, so if a threshold moves
    in criteria.py these numbers move with it. The sweep is done by
    swapping T_cond_C in the duty dict and restoring it afterwards, which
    is the only way to ask evaluate() about a point other than the design
    point -- evaluate() judges the design point by construction.

    LIMIT: the qualification recorded in the screen is the DESIGN POINT
    row, -30 C. The sweep columns here are diagnostic: they show the
    verdict does not hinge on where in the sweep you stand.
Outputs
    data/cascade_low_check.csv
Run
    python cascade_low_check.py     (needs the conda python, for CoolProp)
"""
from __future__ import annotations

import csv
import os

from CoolProp.CoolProp import PropsSI as CP

import criteria as C
import fluids as F

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "cascade_low_check.csv")

DUTY = "CASCADE_LOW"
WATCH = ["R23", "R13", "R116", "R14"]
KEYS = ["c1_boils", "c2_subcritical", "c3_hvap", "c4_cpl",
        "c5_suction", "c6_pcond"]


def hvap(cpn, T_K):
    """Latent heat [J/mol]."""
    return (CP("H", "T", T_K, "Q", 1, cpn)
            - CP("H", "T", T_K, "Q", 0, cpn))


def verdict(r):
    bad = [k for k in KEYS if r[k] is False]
    unk = [k for k in KEYS if r[k] is None]
    if bad:
        return "FAIL " + ",".join(k.split("_")[0] for k in bad)
    return "ALL PASS" if not unk else "pass, %d unknown" % len(unk)


def main():
    d = F.DUTY[DUTY]
    fl = F.load()
    have = [n for n in WATCH if n in fl]
    missing = [n for n in WATCH if n not in fl]
    if missing:
        print("not in the fluid table, skipped: %s" % ", ".join(missing))

    Te_C = d["T_evap_C"]
    design = d["T_cond_C"]
    sweep = list(d["sweep_cond"])

    print("%s   T_evap %.1f C   mark %s   design T_cond %.1f C"
          % (DUTY, Te_C, d["mark"], design))
    print("sweep %s C  (ours)\n"
          % ", ".join("%.0f" % t for t in sweep))

    # --- the design point, through the project's own machinery ----------
    print("DESIGN POINT  T_cond = %.1f C   <- this is the screen row" % design)
    print("  %-6s %-9s %s" % ("fluid", "verdict", "  ".join(
        "%-4s" % k.split("_")[0] for k in KEYS)))
    rows = []
    for n in have:
        r = C.evaluate(fl[n], DUTY)
        cells = "  ".join("%-4s" % {True: "P", False: "F", None: "-"}[r[k]]
                          for k in KEYS)
        print("  %-6s %-9s %s" % (n, verdict(r), cells))
        rows.append([n, design, verdict(r)]
                    + [r[k] for k in KEYS]
                    + [r["Tb_K"], r["Tc_K"], r["Pvap_evap_bar"],
                       r["Hvap_evap_Jmol"], r["Cpl_avg_JmolK"],
                       r["Pvap_cond_bar"], "design"])

    # --- the sweep, diagnostic ------------------------------------------
    # evaluate() judges d["T_cond_C"], so the only way to ask it about
    # another point is to move that value and put it back.
    print("\nACROSS THE SWEEP (diagnostic; the screen uses the design row)")
    print("  %-6s %s" % ("fluid", "  ".join("%9.0f C" % t for t in sweep)))
    try:
        for n in have:
            cells = []
            for t in sweep:
                d["T_cond_C"] = t
                r = C.evaluate(fl[n], DUTY)
                cells.append("%11s" % verdict(r))
                rows.append([n, t, verdict(r)]
                            + [r[k] for k in KEYS]
                            + [r["Tb_K"], r["Tc_K"], r["Pvap_evap_bar"],
                               r["Hvap_evap_Jmol"], r["Cpl_avg_JmolK"],
                               r["Pvap_cond_bar"], "sweep"])
            print("  %-6s %s" % (n, "".join(cells)))
    finally:
        d["T_cond_C"] = design

    # --- the one-percent claim, stated as a number ----------------------
    mark = d["mark"]
    if mark in fl:
        Te_K = Te_C + 273.15
        hm = hvap(fl[mark].coolprop_name, Te_K)
        print("\nCRITERION 3 AT T_evap = %.1f C   (mark %s = %.0f J/mol)"
              % (Te_C, mark, hm))
        print("  %-6s %10s %9s %9s" % ("fluid", "Hvap J/mol", "ratio",
                                       "needs"))
        for n in have:
            h = hvap(fl[n].coolprop_name, Te_K)
            print("  %-6s %10.0f %9.3f %9.3f  %s"
                  % (n, h, h / hm, C.HVAP_FRAC,
                     "PASS" if h / hm > C.HVAP_FRAC else "FAIL"))
        print("  R-116 is the close call the duty comment records.")

    # --- reduced temperature over the sweep -----------------------------
    print("\nCONDENSER REDUCED TEMPERATURE OVER THE SWEEP")
    print("  the sweep bound is this band, not taste -- the same argument")
    print("  that moved the ULT sweep off Tr 0.97")
    print("  %-6s %s" % ("fluid", "  ".join("%7.0f C" % t for t in sweep)))
    for n in have:
        Tcrit = fl[n].Tc_K
        print("  %-6s %s" % (n, "  ".join("%9.3f" % ((t + 273.15) / Tcrit)
                                          for t in sweep)))

    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["fluid", "T_cond_C", "verdict"] + KEYS
                   + ["Tb_K", "Tc_K", "Pvap_evap_bar", "Hvap_evap_Jmol",
                      "Cpl_avg_JmolK", "Pvap_cond_bar", "point"])
        w.writerows(rows)
    print("\nwrote %s" % OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
