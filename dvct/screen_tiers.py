"""
screen_tiers.py -- would the predicted numbers have picked the same fluids?

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/29/2026

What this does
    Runs the six screening criteria three times over the same 32 fluids and
    the same 8 applications, changing only where the properties come from:

        Helmholtz     each fluid's own published equation, via CoolProp
        NIST cubic    Peng-Robinson on the NIST constants
        SPGP cubic    Peng-Robinson on the predicted constants

    Then lines the three shortlists up and reports where they disagree.

Basis
    THIS IS A REPORT, NOT A GATE. Helmholtz alone decides which cycles run
    -- see the comment in run_screen.jobs(). Whether a fluid really suits
    an application is ground truth, and a method does not get a vote on it.
    If a method's screening decided what ran, a fluid it wrongly rejected
    would vanish from the study instead of showing up as a prediction
    error, which is the opposite of what this project is for.

    Criteria 3, 4 and 6 are ratios against an incumbent refrigerant, so the
    incumbent is evaluated on the SAME tier. Mixing tiers inside a ratio
    would make the number meaningless.
    LIMIT: a tier can only be built where the method supplies that fluid.
    Where it does not, the row is absent rather than counted as a failure,
    and the per-tier totals say how many fluids each one covered.
Outputs
    data/screen_tiers.csv, one row per fluid x duty x tier.
Run
    python screen_tiers.py
"""
from __future__ import annotations

import csv
import json
import os
import warnings
from collections import defaultdict

import criteria
import fluids as F
import methods as M
from pr_standalone import PRMethod, DATA

warnings.filterwarnings("ignore")

# WRITES GO TO $DVCT_OUT WHEN IT IS SET; READS ALWAYS COME FROM data/.
# A verification run can therefore see the real inputs and cannot touch
# them. Unset, everything behaves exactly as before. (Shilpa, 12/02.)
#     DVCT_OUT=verify_out python <this file>
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "screen_tiers.csv")

# One representative row per tier. The legacy_* rows are per-fluid
# experiments, not a method with coverage across the table, so they are
# left out of this comparison.
TIERS = [("NIST cubic", "NIST"), ("SPGP cubic", "SPGP_recon")]

KEYS = ["c1_boils", "c2_subcritical", "c3_hvap", "c4_cpl", "c5_suction",
        "c6_pcond"]


def cubic_source(name, mname, label, tab, meth):
    """A Cubic source for one fluid on one method row, or None."""
    p = meth.get(name, {}).get(mname)
    rec = tab.get(name)
    if p is None or rec is None:
        return None
    m = PRMethod(name, p.Tc_K, p.Pc_Pa, p.omega, p.shomate(),
                 rec["MW_g_mol"], label=mname)
    return criteria.Cubic(m, rec["MW_g_mol"], label)


def main():
    tab = {r["refrigerant"]: r for r in
           json.load(open(os.path.join(DATA, "fluids_1120.json")))}
    meth = M.load()
    fl = F.load()
    by_name = {f.name: f for f in fl.values()}
    # the incumbent refrigerants the criteria compare against
    marks = {d["mark"] for d in F.DUTY.values() if d["mark"]}

    rows = []
    for f in fl.values():
        for d in F.DUTY:
            rows.append(criteria.evaluate(f, d))          # Helmholtz
            for label, mname in TIERS:
                src = cubic_source(f.name, mname, label, tab, meth)
                if src is None:
                    continue
                mark = F.DUTY[d]["mark"]
                msrc = None
                if mark and mark in by_name:
                    msrc = cubic_source(mark, mname, label, tab, meth)
                    if msrc is None:
                        continue      # cannot compare like for like
                elif mark:
                    continue
                try:
                    rows.append(criteria.evaluate(f, d, source=src,
                                                  mark_source=msrc))
                except Exception:
                    continue

    keys = ["fluid", "duty", "tier", "mark", "candidate", "n_pass",
            "n_fail", "n_unknown", "fails", "Tb_K", "Tc_K",
            "Pvap_evap_bar", "Pvap_cond_bar", "Hvap_evap_Jmol",
            "Cpl_avg_JmolK", "T_evap_C", "T_cond_C", "mark_available"]
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    # ---------------------------------------------------------- report --
    seen = defaultdict(dict)
    for r in rows:
        seen[r["tier"]][(r["fluid"], r["duty"])] = r

    base = seen["Helmholtz"]
    truth = {k for k, r in base.items() if r["candidate"]}
    print("%-14s %8s %10s %9s %9s" % ("tier", "pairs", "candidates",
                                      "dropped", "admitted"))
    print("%-14s %8d %10d %9s %9s"
          % ("Helmholtz", len(base), len(truth), "-", "-"))

    for label, _ in TIERS:
        t = seen.get(label, {})
        if not t:
            print("%-14s  no rows" % label)
            continue
        cand = {k for k, r in t.items() if r["candidate"]}
        shared = set(t)
        dropped = sorted((truth & shared) - cand)
        admitted = sorted(cand - truth)
        print("%-14s %8d %10d %9d %9d"
              % (label, len(t), len(cand), len(dropped), len(admitted)))

        for tag, lst in (("DROPPED a real one", dropped),
                         ("ADMITTED a bad one", admitted)):
            if not lst:
                continue
            print("    %s (%d):" % (tag, len(lst)))
            for fluid, duty in lst[:12]:
                r = t[(fluid, duty)]
                b = base[(fluid, duty)]
                why = r["fails"] or b["fails"] or "-"
                print("       %-11s %-7s  %-24s Tc %6.1f vs %6.1f K"
                      % (fluid, duty, why, r["Tc_K"], b["Tc_K"]))
            if len(lst) > 12:
                print("       ... and %d more" % (len(lst) - 12))

    print("\n%d rows -> %s" % (len(rows), OUT))
    print("REPORT ONLY. Helmholtz alone gates what runs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
