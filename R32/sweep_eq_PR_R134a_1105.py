"""
sweep_eq_PR_R134a_1105.py -- R-134a COP vs ambient, equation-oriented PR
cycle, on the SAME duty as the R-32 work.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/05/2026

What this does
    cycle_eq_PR_R134a_1105.solve_point over the NIST row (Tillner-Roth &
    Baehr 1994) at T_amb 10/15/20/25/30 C, T_cond = T_amb + 9 K.

WHY THE R-32 DUTY, UNLIKE R-1234ze(Z)
    R-134a boils at -26.1 C, close to R-32's -51.7 C and nothing like
    R-1234ze(Z)'s +9.7 C. At T_evap -29 C its suction pressure is 88.5 kPa
    -- sub-atmospheric but workable, not the 0.17 bar vacuum that made the
    R-32 duty impossible for R-1234ze(Z). So this runs the R-32 duty
    directly and the numbers are comparable to the R-32 table.

    It is also the duty the OTHER repo already ran R-134a on, with
    Helmholtz:
        ~/idaes-hvacr-cycles/R1234yf/run_single_stage_sweep.py
        cop_vs_ambient_plr_benchmark_r134a.csv
    T_evap -29 C, condenser = ambient + 9 K, SH/SC 3-8 K, eta 0.80, ratio
    cap 20. Those Helmholtz COPs are the benchmark this sweep is checked
    against:  10 C 3.5155 | 15 C 3.0993 | 20 C 2.7519 | 25 C 2.4555
              30 C 2.1987

    R-134a is DRY at this duty -- minimum superheat for a dry isentropic
    discharge is 0.00 K at every condensing temperature, so the 3-8 K
    window needs no adjustment and there is no wet-discharge edge.
Basis
    T_evap -29 C, T_cond = T_amb + 9 K, eta 0.80, SH/SC 3-8 K.
Outputs
    sweep_eq_PR_R134a_1105.csv
Run
    python sweep_eq_PR_R134a_1105.py 2>&1 | tee sweep_eq_PR_R134a_1105.log
"""
import csv, logging, warnings
logging.disable(logging.WARNING); warnings.filterwarnings("ignore")
import cycle_eq_PR_R134a_1105 as C
from CoolProp.CoolProp import PropsSI as CP

METHODS = [("NIST", "NIST")]
AMB = [10.0, 15.0, 20.0, 25.0, 30.0]
T_EVAP, APPROACH, ETA = -29.0, 9.0, 0.80
# Helmholtz, from the other repo's cop_vs_ambient_plr_benchmark_r134a.csv
BENCH = {10.0: 3.5154675, 15.0: 3.0993392, 20.0: 2.7518682,
         25.0: 2.4555113, 30.0: 2.1987427}

rows = []
print(f"{'method':8s}{'start':>6s}{'mode':>9s}{'Tamb':>5s}{'Tcond':>6s}{'DOF':>4s}"
      f"{'IPOPT':>11s}{'COP':>9s}{'closed':>9s}{'diff%':>8s}{'Helm':>8s}"
      f"{'vsHelm%':>9s}{'SH':>6s}{'SC':>6s}{'x4':>7s}{'T2 C':>7s}  checks",
      flush=True)

for mode, start in (("square", (3.0, 8.0)),
                    ("optimize", (8.0, 3.0)),
                    ("optimize", (3.0, 8.0))):
    for label, key in METHODS:
        for a in AMB:
            tc = a + APPROACH
            try:
                r = C.solve_point(key, tc, mode, T_evap_C=T_EVAP,
                                  SH=start[0], SC=start[1], eta=ETA)
                r["method"] = label; r["key"] = key; r["T_amb"] = a
                r["start"] = f"{start[0]:.0f}/{start[1]:.0f}"
                r["helmholtz_bench"] = BENCH[a]
                r["vs_helm_pct"] = 100 * (r["cop"] - BENCH[a]) / BENCH[a]
                ok = (r["phases_ok"] and r["below_carnot"]
                      and r["second_law_ok"] and not r["wet_discharge"])
                note = "ok" if ok else ("WET" if r["wet_discharge"] else "FAIL")
                print(f"{label:8s}{r['start']:>6s}{mode:>9s}{a:5.0f}{tc:6.0f}"
                      f"{r['dof']:4d}{r['term']:>11s}{r['cop']:9.4f}"
                      f"{r['closed_form']:9.4f}{r['diff_pct']:8.3f}"
                      f"{BENCH[a]:8.4f}{r['vs_helm_pct']:9.3f}"
                      f"{r['SH']:6.2f}{r['SC']:6.2f}{r['x4']:7.3f}"
                      f"{r['T2_C']:7.1f}  {note}", flush=True)
            except Exception as e:
                r = dict(method=label, key=key, T_amb=a, T_cond=tc, mode=mode,
                         start=f"{start[0]:.0f}/{start[1]:.0f}",
                         term="EXC " + str(e)[:60])
                print(f"{label:8s}{r['start']:>6s}{mode:>9s}{a:5.0f}  "
                      f"FAILED {r['term']}", flush=True)
            rows.append(r)

keys = ["method", "key", "mode", "start", "T_evap", "T_amb", "T_cond", "dof",
        "term", "cop", "closed_form", "diff_pct", "helmholtz_bench",
        "vs_helm_pct", "carnot", "SH", "SC", "x4", "T2_C", "Pe_kPa", "Pc_kPa",
        "phases_ok", "below_carnot", "second_law_ok", "wet_discharge"]
with open("sweep_eq_PR_R134a_1105.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
    w.writeheader(); w.writerows(rows)

n_ok = sum(1 for r in rows if r.get("term") == "optimal")
print(f"\nwrote sweep_eq_PR_R134a_1105.csv  --  {n_ok}/{len(rows)} optimal",
      flush=True)
