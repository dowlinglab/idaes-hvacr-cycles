"""
sweep_eq_PR_1026_1029.py -- R-32 COP vs ambient, equation-oriented PR cycle
(cycle_eq_PR_1015.py), extended to the 10/26 SPGP delivery.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 10/29/2026

What this does
    Same cycle, same checks and same CSV columns as sweep_eq_PR_1015.py.
    The only change is the METHODS list: the two rows from the 10/26
    delivery (sheet r32, red band at D50) are added next to the references.

        NIST            NIST
        GCGP            GCGP_scaled        (Fathya: T in K, scaled)
        SPGP_0919       fp_single_0919     the carried-over baseline
        FP_direct_1026  fp_direct_1026     first-principle, direct
        FP_recon_1026   fp_recon_1026      first-principle, reconciled

    x T_amb 10/15/20/25, each in three runs:
        square    SH 3 K, SC 8 K fixed (DOF 0)
        optimize  SH, SC free in 3..8 K, maximise COP (DOF 2), started at
                  SH 8 / SC 3 and at SH 3 / SC 8. Two starts because for
                  the SPGP fits COP vs SH has a MINIMUM inside the window,
                  so both ends are local maxima.
Why
    Shilpa, 10/29: curves and COP data for the two new R-32 data sets.
Checks carried per point
    IPOPT termination, COP vs closed form, phase of every state against PR's
    own saturation line, valve outlet 0 < x < 1, below Carnot, compressor
    s2 >= s1. Rows that are not 'optimal' are written to the CSV and must be
    excluded from any figure, not plotted silently.
Note on omega
    Both 10/26 rows use the omega the sheet supplies (0.156, 0.145), not one
    derived from pvap -- fp_direct has no pvap ("direct prediction is
    disabled") and the sheet gives omega outright. See the comment block in
    phase_1_cubic_eos_validation_refstate_1001.py for the fp_recon
    discrepancy (supplied 0.145 vs pvap-derived 0.2024).
Basis
    T_evap -29 C, T_cond = T_amb + 9 K, eta 0.80.
Outputs
    sweep_eq_PR_1026_1029.csv
Run
    python sweep_eq_PR_1026_1029.py 2>&1 | tee sweep_eq_PR_1026_1029.log
"""
import csv, logging, warnings
logging.disable(logging.WARNING); warnings.filterwarnings("ignore")
import cycle_eq_PR_1015 as C

METHODS = [
    ("NIST",           "NIST"),
    ("GCGP",           "GCGP_scaled"),
    ("SPGP_0919",      "fp_single_0919"),
    ("FP_direct_1026", "fp_direct_1026"),
    ("FP_recon_1026",  "fp_recon_1026"),
]
AMB = [10.0, 15.0, 20.0, 25.0]

rows = []
print(f"{'method':16s}{'start':>6s}{'mode':>9s}{'Tamb':>5s}{'DOF':>4s}{'IPOPT':>11s}"
      f"{'COP':>9s}{'closed':>9s}{'diff%':>9s}{'SH':>6s}{'SC':>6s}{'x4':>7s}"
      f"{'T2 C':>7s}  checks", flush=True)

for mode, start in (("square", (3.0, 8.0)),
                    ("optimize", (8.0, 3.0)),
                    ("optimize", (3.0, 8.0))):
    for label, key in METHODS:
        for a in AMB:
            try:
                r = C.solve_point(key, a, mode, SH=start[0], SC=start[1])
                r["method"] = label
                r["key"] = key
                r["start"] = f"{start[0]:.0f}/{start[1]:.0f}"
                ok = r["phases_ok"] and r["below_carnot"] and r["second_law_ok"]
                print(f"{label:16s}{r['start']:>6s}{mode:>9s}{a:5.0f}{r['dof']:4d}"
                      f"{r['term']:>11s}{r['cop']:9.4f}{r['closed_form']:9.4f}"
                      f"{r['diff_pct']:9.4f}{r['SH']:6.2f}{r['SC']:6.2f}"
                      f"{r['x4']:7.3f}{r['T2_C']:7.1f}  {'ok' if ok else 'FAIL'}",
                      flush=True)
            except Exception as e:
                r = dict(method=label, key=key, T_amb=a, mode=mode,
                         start=f"{start[0]:.0f}/{start[1]:.0f}",
                         term="EXC " + str(e)[:60])
                print(f"{label:16s}{r['start']:>6s}{mode:>9s}{a:5.0f}  "
                      f"FAILED {r['term']}", flush=True)
            rows.append(r)

keys = ["method", "key", "mode", "start", "T_amb", "dof", "term", "cop",
        "closed_form", "diff_pct", "carnot", "SH", "SC", "x4", "T2_C",
        "Pe_kPa", "Pc_kPa", "phases_ok", "below_carnot", "second_law_ok"]
with open("sweep_eq_PR_1026_1029.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
    w.writeheader(); w.writerows(rows)

n_ok = sum(1 for r in rows if r.get("term") == "optimal")
print(f"\nwrote sweep_eq_PR_1026_1029.csv  --  {n_ok}/{len(rows)} optimal",
      flush=True)
