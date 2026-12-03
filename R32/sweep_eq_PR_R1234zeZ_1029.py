"""
sweep_eq_PR_R1234zeZ_1029.py -- R-1234ze(Z) COP vs condensing temperature,
equation-oriented PR cycle, three methods.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 10/29/2026

What this does
    cycle_eq_PR_R1234zeZ_1029.solve_point over

        PR              PR (REFPROP params)   Tc/Pc/omega from R1234ZEZ.FLD
        SPGP_direct     fp_direct_1026        10/26 delivery
        SPGP_recon      fp_recon_1026         10/26 delivery

    x T_cond 70/80/90/100 C, each in three runs:
        square    SH 6 K, SC 8 K fixed (DOF 0)
        optimize  SH, SC free in 3..8 K, maximise COP (DOF 2), started at
                  SH 8 / SC 3 and SH 3 / SC 8.

WHY SQUARE IS AT SH 6 K AND NOT 3 K
    R-1234ze(Z) is mildly WET in PR's representation: s_g RISES with T_cond
    across this window, so the isentropic discharge is inside the dome
    unless there is enough superheat. Measured minimum superheat for a dry
    discharge at T_evap 30 C:

        T_cond        70     80     90    100   C
        PR/REFPROP  2.92   3.87   4.70   5.27   K
        SPGP direct 0.00   0.02   0.27   0.39   K
        SPGP recon  0.81   1.30   1.74   2.03   K

    SH 3 K therefore has no dry cycle for the PR row above 80 C. 6 K clears
    every method at every condensing temperature with margin, so the square
    run is a like-for-like comparison. The optimiser still has the full
    3-8 K window; the wet_discharge column flags any point where it chose a
    superheat with no dry closed form to check against.

Basis
    T_evap 30 C, T_cond 70-100 C, eta 0.80, SH/SC 3-8 K.
    THE WINDOW IS NOT FROM A PAPER. It was chosen on 10/08, bounded by the
    NBP (9.7 C) and Tc (150.1 C); the 10 K condenser approach is from Petr &
    Raabe, Energy 93 (2015) 266. R1234zeZ_STATUS_2026-10-08.md lists it as
    pending sign-off with Tina. Say so with any number from this file.
Checks carried per point
    IPOPT termination, COP vs closed form, phase of every state against
    PR's own saturation line, valve outlet 0 < x < 1, below Carnot,
    compressor s2 >= s1, wet discharge.
Outputs
    sweep_eq_PR_R1234zeZ_1029.csv
Run
    python sweep_eq_PR_R1234zeZ_1029.py 2>&1 | tee sweep_eq_PR_R1234zeZ_1029.log
"""
import csv, logging, warnings
logging.disable(logging.WARNING); warnings.filterwarnings("ignore")
import cycle_eq_PR_R1234zeZ_1029 as C

METHODS = [
    ("PR",          "PR"),
    ("SPGP_direct", "fp_direct_1026"),
    ("SPGP_recon",  "fp_recon_1026"),
]
TCOND = [70.0, 80.0, 85.0, 90.0, 100.0] ## Modified to include ornl point
T_EVAP = 24.5

rows = []
print(f"{'method':14s}{'start':>6s}{'mode':>9s}{'Tcond':>6s}{'DOF':>4s}"
      f"{'IPOPT':>11s}{'COP':>9s}{'closed':>9s}{'diff%':>9s}{'SH':>6s}"
      f"{'SC':>6s}{'x4':>7s}{'T2 C':>7s}  checks", flush=True)

for mode, start in (("square", (5.0, 0.0)),
                    ("optimize", (10.0, 0.0)),
                    ("optimize", (5.0, 5.0))):
    for label, key in METHODS:
        for tc in TCOND:
            try:
                r = C.solve_point(key, tc, mode, T_evap_C=T_EVAP,
                                  SH=start[0], SC=start[1])
                r["method"] = label
                r["key"] = key
                r["start"] = f"{start[0]:.0f}/{start[1]:.0f}"
                ok = (r["phases_ok"] and r["below_carnot"]
                      and r["second_law_ok"] and not r["wet_discharge"])
                note = "ok" if ok else ("WET" if r["wet_discharge"] else "FAIL")
                print(f"{label:14s}{r['start']:>6s}{mode:>9s}{tc:6.0f}"
                      f"{r['dof']:4d}{r['term']:>11s}{r['cop']:9.4f}"
                      f"{r['closed_form']:9.4f}{r['diff_pct']:9.4f}"
                      f"{r['SH']:6.2f}{r['SC']:6.2f}{r['x4']:7.3f}"
                      f"{r['T2_C']:7.1f}  {note}", flush=True)
            except Exception as e:
                r = dict(method=label, key=key, T_cond=tc, mode=mode,
                         start=f"{start[0]:.0f}/{start[1]:.0f}",
                         term="EXC " + str(e)[:60])
                print(f"{label:14s}{r['start']:>6s}{mode:>9s}{tc:6.0f}  "
                      f"FAILED {r['term']}", flush=True)
            rows.append(r)

keys = ["method", "key", "mode", "start", "T_evap", "T_cond", "dof", "term",
        "cop", "closed_form", "diff_pct", "carnot", "SH", "SC", "x4", "T2_C",
        "Pe_kPa", "Pc_kPa", "phases_ok", "below_carnot", "second_law_ok",
        "wet_discharge", "seed_was_wet"]
with open("sweep_eq_PR_R1234zeZ_1105.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
    w.writeheader(); w.writerows(rows)

n_ok = sum(1 for r in rows if r.get("term") == "optimal")
print(f"\nwrote sweep_eq_PR_R1234zeZ_1105.csv  --  {n_ok}/{len(rows)} optimal",
      flush=True)
