#!/bin/bash
# run_all.sh -- the whole screen, start to finish, unattended.
#
# Author: Shilpa Narasimhan
# Support: Claude AI
# Date Created: 11/29/2026
#
# What this does
#     1  runs the 179-job screen to completion, restarting itself if a
#        chunk dies
#     2  runs validate.py, the regression gate, and refuses to go on if
#        it fails
#     3  draws every figure
#
# Basis
#     run_screen.py is resumable: it flushes rows per job and reads back
#     the (fluid, method, duty) triples it already has. So this loop simply
#     calls it again until it says there is nothing left. A crash costs the
#     one job that was in flight, never the table.
#     The gate runs AFTER the screen and BEFORE the figures, so a figure is
#     never drawn from a table that failed its regression.
# Outputs
#     data/pr_screen32.csv, figures/, and run_all.log
# Run
#     cd dvct && bash run_all.sh            everything
#     cd dvct && bash run_all.sh R14 R32    only these fluids, for a
#                                           quick check that it works
#
# Expect several hours. Safe to interrupt with Ctrl-C and restart -- it
# picks up where it stopped.

set -u
cd "$(dirname "$0")"

FLUIDS="$*"          # empty means every fluid

LOG="run_all.log"
MAX_RESTARTS=40          # a hard stop, so a repeating crash cannot spin
FAIL_LIMIT=3             # consecutive failures that mean something is wrong

echo "=== started $(date) ===" | tee -a "$LOG"

fails=0
for i in $(seq 1 $MAX_RESTARTS); do
    echo "--- pass $i  $(date +%H:%M:%S) ---" | tee -a "$LOG"

    out=$(python run_screen.py $FLUIDS 2>&1 | tee -a "$LOG")
    status=$?

    if echo "$out" | grep -q "nothing left to run"; then
        echo "screen complete after $i passes" | tee -a "$LOG"
        break
    fi

    if [ $status -ne 0 ]; then
        fails=$((fails + 1))
        echo "pass $i exited $status  (consecutive failures: $fails)" \
            | tee -a "$LOG"
        if [ $fails -ge $FAIL_LIMIT ]; then
            echo "STOPPING: $FAIL_LIMIT passes in a row failed. Read $LOG." \
                | tee -a "$LOG"
            exit 1
        fi
    else
        fails=0
    fi

    # progress, so an overnight log is readable in the morning
    python - <<'PY' | tee -a "$LOG"
import csv, os
p = "data/pr_screen32.csv"
if os.path.exists(p):
    r = list(csv.DictReader(open(p)))
    jobs = {(x["fluid"], x["method"], x["duty_group"]) for x in r}
    clean = sum(1 for x in r if x["ok"] == "True" and x["checks_ok"] == "True")
    print("   %d rows | %d of 179 jobs | %d clean | %d duties"
          % (len(r), len(jobs), clean, len({x["duty_group"] for x in r})))
PY
done

echo | tee -a "$LOG"
echo "=== regression gate ===" | tee -a "$LOG"
if python validate.py 2>&1 | tee -a "$LOG" | grep -q "OVERALL      PASS"; then
    echo "gate PASS" | tee -a "$LOG"
else
    echo "GATE FAILED -- figures NOT drawn. Read $LOG." | tee -a "$LOG"
    exit 1
fi

echo | tee -a "$LOG"
echo "=== figures ===" | tee -a "$LOG"
python plots.py 2>&1 | tee -a "$LOG"

echo | tee -a "$LOG"
echo "=== finished $(date) ===" | tee -a "$LOG"
python - <<'PY' | tee -a "$LOG"
import csv, collections
r = list(csv.DictReader(open("data/pr_screen32.csv")))
jobs = {(x["fluid"], x["method"], x["duty_group"]) for x in r}
ok = [x for x in r if x["ok"] == "True"]
clean = [x for x in ok if x["checks_ok"] == "True"]
print("rows      %d" % len(r))
print("jobs      %d of 179" % len(jobs))
print("solved    %d" % len(ok))
print("clean     %d" % len(clean))
print("duties    %s" % dict(collections.Counter(x["duty_group"] for x in r)))
print("methods   %s" % dict(collections.Counter(x["method"] for x in r)))
PY
