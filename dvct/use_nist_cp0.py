"""
use_nist_cp0.py -- the nine fluids with a NIST WebBook Shomate set use it.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 12/02/2026

cp0.py fits every fluid to CoolProp. Where NIST publishes a Shomate set
there is no reason to prefer a fit to CoolProp over the published values,
so this replaces shomate_A..E for those nine.

    R11  R12  R13  R13I1  R14  R22  R23  R32  R116

NO SPLICE. Shilpa, 12/02: "We don't splice. We just report the validity
range, and the cycle temperatures." Every NIST set is stated from 298 K
and eight of the nine duty windows start below that, some by 130 K. The
sets are used across the whole window regardless; run_screen records
cp0_lo_K, cp0_hi_K, T_min_K, T_max_K, below_K, above_K and in_range on
every row so the gap is visible in the results rather than hidden in a
decision. PROVISIONAL pending the Colon group.

    R-14 is the extreme: its duty window is 170-300 K and only 2 % of it
    lies inside NIST's range. R-116 reaches 25.7 % deviation at the bottom
    of its window. Both are reported, neither is corrected.

fit_lo_K and fit_hi_K are NOT touched. They come from duty_window() and
say where the cycle runs, not where the data is valid.

Outputs  updates fluids_1120.json in place, backup alongside
Run      python use_nist_cp0.py            report only
         python use_nist_cp0.py --write    report and update
"""
from __future__ import annotations

import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
TABLE = os.path.join(OUTDIR, "fluids_1120.json")
SOURCE = "NIST WebBook (Chase 1998)"


def main():
    write = "--write" in sys.argv
    # webbook_shomate.json carries metadata keys alongside the fluids --
    # _form, _note, _reference, _source. Drop them, or they are reported
    # as fluids needing a re-run.
    nist = {k: v for k, v in
            json.load(open(os.path.join(DATA, "webbook_shomate.json"))).items()
            if not k.startswith("_")}
    rows = json.load(open(TABLE))

    print("%-8s %-11s %9s %9s %9s  %s"
          % ("fluid", "NIST range", "duty_lo", "duty_hi", "% below", "A old -> new"))
    n = 0
    for r in rows:
        name = r["refrigerant"]
        c = nist.get(name)
        if not c:
            continue
        lo, hi = r["fit_lo_K"], r["fit_hi_K"]
        below = 100.0 * max(0.0, min(hi, c["T_lo"]) - lo) / (hi - lo)
        print("%-8s %4g-%-6g %9.2f %9.2f %8.0f %%  %10.4f -> %.4f"
              % (name, c["T_lo"], c["T_hi"], lo, hi, below,
                 r["shomate_A"], c["A"]))
        if write:
            r.update(shomate_A=c["A"], shomate_B=c["B"], shomate_C=c["C"],
                     shomate_D=c["D"], shomate_E=c["E"], cp0_source=SOURCE)
        n += 1

    if not write:
        print("\n%d fluids. REPORT ONLY. Re-run with --write." % n)
        return 0
    bak = TABLE + ".before_nist"
    if not os.path.exists(bak):
        shutil.copy(TABLE, bak)
    json.dump(rows, open(TABLE, "w"), indent=1)
    print("\nupdated %d fluids in %s  (backup %s)" % (n, TABLE, bak))
    print("RE-RUN CYCLES FOR: " + " ".join(sorted(nist)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
