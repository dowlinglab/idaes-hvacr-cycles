"""
drop_for_rerun.py -- remove one or more fluids' rows so they re-screen.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 12/03/2026

What this does
    run_screen.py resumes by reading the (fluid, method, duty) keys
    already present in pr_screen32.csv and skipping them. A job that
    finished as `no_cycle` counts as finished, so re-running those fluids
    does nothing until their rows are gone. This removes exactly the rows
    for the fluids named on the command line, keeps every other row byte
    for byte, and backs the file up first.

Why it is needed right now
    The near-critical psat fallback added to props.py on 12/02 changed the
    answer for eight fluids. Their saturation pressures at Tr > 0.97 were
    reported as "no PR Psat bracket" when a bracket exists; 22 of the 32
    `no_cycle` rows in the 12/02 screen are wrong because of it. Those
    eight have to be screened again:

        R32 R114 R115 R125 R142b R143a R236fa RC318

    Every other fluid is unaffected. The fallback only runs where the
    coarse scan already raised, so no row that solved can move -- which is
    why this drops eight fluids and not the whole file.

Basis
    THE HEADER IS NOT TOUCHED, so run_screen's stale_header() check still
    sees a matching column set and appends rather than moving the file
    aside. Dropping rows does not change the schema.

    WHOLE FLUIDS, NOT INDIVIDUAL POINTS. Only some (fluid, method, duty)
    jobs for these eight actually changed, but a job is the unit
    run_screen resumes on, and a fluid's jobs are cheap next to the risk
    of leaving half of one behind. Re-screening a whole fluid also means
    its rows all come from one code version, which matters when someone
    later asks which rows were computed when.
    LIMIT: this trusts the backup. It does not verify that the re-run
    produced the same number of rows it removed -- run_screen prints that
    itself, and the counts below are there to compare against.
Outputs
    rewrites pr_screen32.csv in place; writes pr_screen32.csv.bak_<stamp>
Run
    python drop_for_rerun.py R32 R114 R115 R125 R142b R143a R236fa RC318
    DVCT_OUT=verify_out python drop_for_rerun.py R32 ...
"""
from __future__ import annotations

import csv
import collections
import os
import shutil
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if not os.path.isabs(OUTDIR):
    OUTDIR = os.path.join(HERE, OUTDIR)
TARGET = os.path.join(OUTDIR, "pr_screen32.csv")


def main(names):
    if not names:
        print(__doc__.strip().splitlines()[0])
        print("\nname at least one fluid. nothing was changed.")
        return 2
    if not os.path.exists(TARGET):
        print("not found: %s" % TARGET)
        print("(set DVCT_OUT if the screen wrote somewhere else)")
        return 1

    with open(TARGET, newline="") as fh:
        rd = csv.DictReader(fh)
        cols = rd.fieldnames
        rows = list(rd)

    want = set(names)
    missing = sorted(want - {r["fluid"] for r in rows})
    keep = [r for r in rows if r["fluid"] not in want]
    drop = [r for r in rows if r["fluid"] in want]

    print("file   %s" % TARGET)
    print("before %d rows" % len(rows))
    if missing:
        print("NOT PRESENT in the file, nothing dropped for: %s"
              % ", ".join(missing))
    if not drop:
        print("nothing matched. file unchanged.")
        return 1

    print("\ndropping:")
    per = collections.Counter(r["fluid"] for r in drop)
    for n in sorted(per):
        jobs = {(r["method"], r["duty_group"]) for r in drop
                if r["fluid"] == n}
        print("   %-10s %3d rows   %2d jobs" % (n, per[n], len(jobs)))
    print("   %-10s %3d rows" % ("TOTAL", len(drop)))

    stamp = time.strftime("%Y%m%d_%H%M%S")
    bak = "%s.bak_%s" % (TARGET, stamp)
    shutil.copy2(TARGET, bak)
    print("\nbackup %s" % os.path.basename(bak))

    tmp = TARGET + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(keep)
    os.replace(tmp, TARGET)

    with open(TARGET, newline="") as fh:
        back = list(csv.DictReader(fh))
    ok = len(back) == len(keep) and not (want & {r["fluid"] for r in back})
    print("after  %d rows   verified: %s" % (len(back), "yes" if ok else "NO"))
    if not ok:
        print("   THE REWRITE DID NOT MATCH. restore from the backup.")
        return 1
    print("\nnow run:")
    print("   python run_screen.py %s" % " ".join(sorted(want)))
    if OUTDIR != DATA:
        print("   (with DVCT_OUT set the same way as this command)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
