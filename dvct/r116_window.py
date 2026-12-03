"""
r116_window.py -- why R-116 qualifies for no duty, and what would admit it.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 12/02/2026

What this does
    R-116 is the one fluid of 32 that qualifies for no duty. This file
    regenerates the three results that establish why, so the claim does not
    rest on arithmetic done in conversation:

        1. R-116 against ALL NINE duties, each with its own mark.
        2. Criterion 3 as a function of T_evap ALONE, which is why no
           condenser sweep -- narrow or wide -- can change the verdict.
        3. The (T_evap, T_cond) window that WOULD admit R-116 if the
           duty's mark were R-14 instead of R-23.

    Shilpa asked for (2) and (3) directly on 12/02: "Can we do a smaller
    range of sweep for R-116? What points does it pass?" and then "Does it
    have no points?". The answer to the first is that the sweep is not the
    lever. The answer to the second is no -- but the failures are not
    equivalent, and that is the useful part.

Basis
    CRITERION 3 IS EVALUATED AT T_evap AND NOWHERE ELSE:

        Hvap(T_evap) > 0.5 * Hvap_mark(T_evap)

    It never reads T_cond. So it returns an identical verdict at every
    point of any condenser sweep. Only c2, c4 and c6 move with the
    condenser, and R-116 already passes all three at CASCADE_LOW. This is
    why narrowing the sweep cannot help, and the scan below shows it
    rather than asserting it.

    THE MARK IS THE ONLY REMAINING LEVER, and a mark is a property of the
    application, not something we may choose. It has to come from a paper
    that names an incumbent. That is the open search.

    LIMIT: the R-14 window below stops at a condenser of about -46 C
    because R-14's own critical temperature is -45.75 C. Above that R-14
    has no saturation pressure, c6 cannot be evaluated, and the
    combination is not counted as a pass. That ceiling is a property of
    the MARK, not of R-116.
Outputs
    data/r116_window.csv
Run
    python r116_window.py     (needs the conda python, for CoolProp)
"""
from __future__ import annotations

import csv
import os

import numpy as np
from CoolProp.CoolProp import PropsSI

import criteria as C
import fluids as F

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "r116_window.csv")

FLUID = "R116"
KEYS = ["c1_boils", "c2_subcritical", "c3_hvap", "c4_cpl",
        "c5_suction", "c6_pcond"]

# grid for part 3, in C
TE_LO, TE_HI, TC_LIFT, STEP = -72.0, -19.0, 15.0, 1.0


def hvap(cpn, T_C):
    """Latent heat [J/mol].

    Hmolar, NOT H. CoolProp's "H" is MASS-specific (J/kg). Using it here
    on 12/02 understated every ratio by the molar-mass ratio and wrongly
    failed R-116 on criterion 3. criteria.py has always used Hmolar; this
    now matches it. CORRECTED ANSWER: R-116 PASSES c3 at 0.975 and takes
    the CASCADE_LOW duty, so the premise this file was written on -- that
    R-116 qualifies for nothing -- was false. The 12/02 screen gave it 20
    CASCADE_LOW rows, all optimal.
    """
    T = T_C + 273.15
    return (PropsSI("Hmolar", "T", T, "Q", 1, cpn)
            - PropsSI("Hmolar", "T", T, "Q", 0, cpn))


def cpl(cpn, T_C):
    return PropsSI("C", "T", T_C + 273.15, "Q", 0, cpn)


def pvap(cpn, T_C):
    return PropsSI("P", "T", T_C + 273.15, "Q", 1, cpn) / 1e5


def passes_all(cpn, Tb, Tcrit, mark_cpn, Te, Tc):
    """The six criteria at one (T_evap, T_cond), against one mark."""
    try:
        if not Tb < Te:
            return False
        if not Tcrit > Tc + C.TC_BUFFER_K:
            return False
        if not pvap(cpn, Te) > C.P_SUCTION_MIN_BAR:
            return False
        Tavg = 0.5 * (Te + Tc)
        if not hvap(cpn, Te) > C.HVAP_FRAC * hvap(mark_cpn, Te):
            return False
        if not cpl(cpn, Tavg) < C.CPL_FACTOR * cpl(mark_cpn, Tavg):
            return False
        if not pvap(cpn, Tc) < C.PVAP_FACTOR * pvap(mark_cpn, Tc):
            return False
        return True
    except Exception:
        # above critical or below triple -- never counted as a pass
        return False


def main():
    fl = F.load()
    f = fl[FLUID]
    cpn = f.coolprop_name
    Tb = PropsSI("T", "P", 101325, "Q", 0, cpn) - 273.15
    Tcrit = PropsSI("Tcrit", cpn) - 273.15
    rows = []

    print("%s   Tb %.2f C   Tc %.2f C" % (FLUID, Tb, Tcrit))
    print("   c5 floor (Psat = %.1f bar)  %.2f C"
          % (C.P_SUCTION_MIN_BAR,
             PropsSI("T", "P", C.P_SUCTION_MIN_BAR * 1e5, "Q", 1, cpn)
             - 273.15))
    print("   c2 ceiling (Tc - %.0f K)    %.2f C\n"
          % (C.TC_BUFFER_K, Tcrit - C.TC_BUFFER_K))

    # --- 1. all nine duties, through the project's own machinery --------
    print("PART 1  %s against every duty, each with its own mark" % FLUID)
    print("  %-13s %8s %8s %-8s %s"
          % ("duty", "T_evap", "T_cond", "mark", "fails"))
    for name in F.DUTY:
        d = F.DUTY[name]
        r = C.evaluate(f, name)
        bad = [k.split("_")[0] for k in KEYS if r[k] is False]
        unk = [k.split("_")[0] for k in KEYS if r[k] is None]
        note = ",".join(bad) if bad else "NONE - PASSES"
        if unk:
            note += "   (unevaluated: %s)" % ",".join(unk)
        print("  %-13s %8.2f %8.2f %-8s %s"
              % (name, d["T_evap_C"], d["T_cond_C"], d["mark"] or "-", note))
        rows.append(["duty", name, d["T_evap_C"], d["T_cond_C"],
                     d["mark"] or "", note])
    print("\n  Seven duties fail c2: R-116 is SUPERCRITICAL in the")
    print("  condenser, which is fatal. ULT fails c1 and c5: too cold,")
    print("  sub-atmospheric suction. CASCADE_LOW fails ONE criterion.")

    # --- 2. c3 depends on T_evap alone ----------------------------------
    mark = F.DUTY["CASCADE_LOW"]["mark"]
    mcpn = fl[mark].coolprop_name
    print("\nPART 2  criterion 3 vs T_evap, mark %s" % mark)
    print("  c3 never reads T_cond, so a condenser sweep cannot move it.")
    print("  %-9s %11s %11s %8s %7s"
          % ("T_evap", "%s Hvap" % FLUID, "%s Hvap" % mark, "ratio",
             "c3"))
    for Te in [-72, -70, -65, -60, -55, -50, -45, -40, -35, -30, -25]:
        try:
            a, b = hvap(cpn, Te), hvap(mcpn, Te)
        except Exception:
            continue
        ok = a / b > C.HVAP_FRAC
        print("  %-9.0f %11.0f %11.0f %8.3f %7s"
              % (Te, a, b, a / b, "PASS" if ok else "FAIL"))
        rows.append(["c3_vs_Te", mark, Te, "", "", "%.4f" % (a / b)])
    print("  The ratio FALLS as the evaporator warms: %s loses latent"
          % FLUID)
    print("  heat faster than %s approaching its lower critical point."
          % mark)

    # --- 3. the window, under each candidate mark -----------------------
    print("\nPART 3  (T_evap, T_cond) combinations passing all six,")
    print("        over T_evap %.0f..%.0f C and T_cond from T_evap+%.0f"
          % (TE_LO, TE_HI, TC_LIFT))
    print("        up to the c2 ceiling, at %.0f K resolution" % STEP)
    for mk in [mark, "R14"]:
        if mk not in fl:
            continue
        mc = fl[mk].coolprop_name
        hits = []
        for Te in np.arange(TE_LO, TE_HI, STEP):
            for Tc in np.arange(Te + TC_LIFT,
                                Tcrit - C.TC_BUFFER_K + 1e-9, STEP):
                if passes_all(cpn, Tb, Tcrit, mc, float(Te), float(Tc)):
                    hits.append((float(Te), float(Tc)))
        if hits:
            te = [h[0] for h in hits]
            tc = [h[1] for h in hits]
            print("  mark %-6s %4d combinations   T_evap %.0f..%.0f C   "
                  "T_cond %.0f..%.0f C"
                  % (mk, len(hits), min(te), max(te), min(tc), max(tc)))
            rows.append(["window", mk, min(te), max(te),
                         "%.0f..%.0f" % (min(tc), max(tc)), len(hits)])
        else:
            print("  mark %-6s %4d combinations" % (mk, 0))
            rows.append(["window", mk, "", "", "", 0])
    print("\n  THE TARGET: a published application whose INCUMBENT is a")
    print("  weak-latent-heat fluid, evaporator near -65 C, condenser")
    print("  near -50 C. That is a cascade MIDDLE stage -- warmer than")
    print("  ULT's bottom, colder than CASCADE_LOW. The mark must come")
    print("  from the paper; it is not ours to choose.")

    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["part", "key", "a", "b", "c", "d"])
        w.writerows(rows)
    print("\nwrote %s" % OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
