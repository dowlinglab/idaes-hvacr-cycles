"""
sweep_eq_PR_0925_1029.py -- R-32 COP vs ambient, equation-oriented PR cycle
(cycle_eq_PR_1015.py), extended to the 09/25 SPGP delivery.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 10/29/2026

What this does
    Same cycle, same checks and same CSV columns as sweep_eq_PR_1015.py.
    The only change is the METHODS list: the four rows from the 09/25
    delivery are added next to the 09/19 row they replace.

        NIST              NIST
        GCGP              GCGP_scaled        (Fathya: T in K, scaled)
        SPGP_0919         fp_single_0919     carried over, the baseline
        FP_single_0925    fp_single_0925
        GCN_single_0925   gcn_single_0925
        FP_agentic_0925   fp_agentic_0925
        GCN_agentic_0925  gcn_agentic_0925

    x T_amb 10/15/20/25, each in three runs:
        square    SH 3 K, SC 8 K fixed (DOF 0)
        optimize  SH, SC free in 3..8 K, maximise COP (DOF 2), started at
                  SH 8 / SC 3 and at SH 3 / SC 8. Two starts because for
                  SPGP COP vs SH has a MINIMUM near 6 K, so both ends of
                  the window are local maxima.
Why
    Shilpa, 10/29: COP vs ambient for the SPGP data received after 09/19.
Checks carried per point
    IPOPT termination, COP vs closed form, phase of every state against PR's
    own saturation line, valve outlet 0 < x < 1, below Carnot, compressor
    s2 >= s1. Rows that are not 'optimal' are written to the CSV and must be
    excluded from any figure, not plotted silently.
Known screen result for the 09/25 rows (algebraic, pre-solver)
    All four discharge BELOW the condensing temperature; fp_single_0925 and
    fp_agentic_0925 have a NEGATIVE acentric factor. Both are the same
    signature as the 09/19 fits that failed in IDAES, so failures here are
    expected and are reported, not worked around.
Basis
    T_evap -29 C, T_cond = T_amb + 9 K, eta 0.80.
Outputs
    sweep_eq_PR_0925_1029.csv
Run
    python sweep_eq_PR_0925_1029.py 2>&1 | tee sweep_eq_PR_0925_1029.log
"""
import csv, logging, warnings
logging.disable(logging.WARNING); warnings.filterwarnings("ignore")
import cycle_eq_PR_1015 as C

METHODS = [
    ("NIST",             "NIST"),
    ("GCGP",             "GCGP_scaled"),
    ("SPGP_0919",        "fp_single_0919"),
    ("FP_single_0925",   "fp_single_0925"),
    ("GCN_single_0925",  "gcn_single_0925"),
    ("FP_agentic_0925",  "fp_agentic_0925"),
    ("GCN_agentic_0925", "gcn_agentic_0925"),
]
AMB = [10.0, 15.0, 20.0, 25.0]

rows = []
print(f"{'method':18s}{'start':>6s}{'mode':>9s}{'Tamb':>5s}{'DOF':>4s}{'IPOPT':>11s}"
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
                print(f"{label:18s}{r['start']:>6s}{mode:>9s}{a:5.0f}{r['dof']:4d}"
                      f"{r['term']:>11s}{r['cop']:9.4f}{r['closed_form']:9.4f}"
                      f"{r['diff_pct']:9.4f}{r['SH']:6.2f}{r['SC']:6.2f}"
                      f"{r['x4']:7.3f}{r['T2_C']:7.1f}  {'ok' if ok else 'FAIL'}",
                      flush=True)
            except Exception as e:
                r = dict(method=label, key=key, T_amb=a, mode=mode,
                         start=f"{start[0]:.0f}/{start[1]:.0f}",
                         term="EXC " + str(e)[:60])
                print(f"{label:18s}{r['start']:>6s}{mode:>9s}{a:5.0f}  "
                      f"FAILED {r['term']}", flush=True)
            rows.append(r)

keys = ["method", "key", "mode", "start", "T_amb", "dof", "term", "cop",
        "closed_form", "diff_pct", "carnot", "SH", "SC", "x4", "T2_C",
        "Pe_kPa", "Pc_kPa", "phases_ok", "below_carnot", "second_law_ok"]
with open("sweep_eq_PR_0925_1029.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
    w.writeheader(); w.writerows(rows)

n_ok = sum(1 for r in rows if r.get("term") == "optimal")
print(f"\nwrote sweep_eq_PR_0925_1029.csv  --  {n_ok}/{len(rows)} optimal",
      flush=True)
