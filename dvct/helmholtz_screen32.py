"""Helmholtz (CoolProp) COP baseline for all 32 screened refrigerants.

Duty conditions match the existing project sweeps exactly:
  cold group            T_evap -29 C, T_cond = T_amb + 9 K, T_amb 10..30 C
                        SH/SC window 3-8 K, eta 0.80
  high-temperature grp  ORNL duty (Wang et al. 2024), T_evap 24.5 C,
                        T_cond 70..100 C, SH 5-10 K, SC 0-5 K, eta 0.80

COP reported is COOLING (Q_evap / W). COP_heat = COP_cool + 1.
"""
import json, itertools, warnings
import numpy as np
from CoolProp.CoolProp import PropsSI as CP

warnings.filterwarnings("ignore")
ETA = 0.80
COLD = dict(T_evap=-29.0, approach=9.0, T_amb=[10., 15., 20., 25., 30.],
            SH_win=(3., 8.), SC_win=(3., 8.))
HOT  = dict(T_evap=24.5, T_cond=[70., 80., 85., 90., 100.],
            SH_win=(5., 10.), SC_win=(0., 5.))


def cycle(fluid, T_evap_C, T_cond_C, SH, SC, eta=ETA):
    """One single-stage cycle point. Returns dict or None if infeasible."""
    Te, Tc = T_evap_C + 273.15, T_cond_C + 273.15
    try:
        Pe = CP("P", "T", Te, "Q", 1, fluid)
        Pc = CP("P", "T", Tc, "Q", 1, fluid)
        # 1: compressor suction, superheated
        h1 = CP("H", "T", Te + SH, "P", Pe, fluid)
        s1 = CP("S", "T", Te + SH, "P", Pe, fluid)
        # 2s: isentropic discharge -> 2: actual
        h2s = CP("H", "P", Pc, "S", s1, fluid)
        h2 = h1 + (h2s - h1) / eta
        T2 = CP("T", "P", Pc, "H", h2, fluid)
        # 3: condenser outlet, subcooled (SC=0 is on the saturation line)
        h3 = (CP("H", "T", Tc, "Q", 0, fluid) if SC < 1e-9
              else CP("H", "T", Tc - SC, "P", Pc, fluid))
        # 4: isenthalpic expansion
        h4 = h3
        x4 = CP("Q", "P", Pe, "H", h4, fluid)
    except Exception:
        return None
    w, q = h2 - h1, h1 - h4
    if w <= 0 or q <= 0:
        return None
    return dict(COP=q / w, T2_C=T2 - 273.15, x4=x4, SH=SH, SC=SC,
                Pe_kPa=Pe / 1e3, Pc_kPa=Pc / 1e3, ratio=Pc / Pe,
                w_J=w, q_J=q)


def best(fluid, T_evap_C, T_cond_C, SH_win, SC_win, n=9):
    """Maximise COP over the SH/SC window on a grid, then report the best."""
    out = None
    for SH, SC in itertools.product(np.linspace(*SH_win, n),
                                    np.linspace(*SC_win, n)):
        r = cycle(fluid, T_evap_C, T_cond_C, float(SH), float(SC))
        if r is None or r["x4"] >= 1.0:          # reject vapour at valve exit
            continue
        if out is None or r["COP"] > out["COP"]:
            out = r
    return out


def carnot(T_evap_C, T_cond_C):
    Te, Tc = T_evap_C + 273.15, T_cond_C + 273.15
    return Te / (Tc - Te)


def run(path="../screen_all32_1120.json"):
    fluids = json.load(open(path))
    rows, fails = [], []
    for f in fluids:
        name, cpn, grp = f["refrigerant"], f["coolprop_name"], f["duty_group"]
        if grp == "cold":
            pts = [(COLD["T_evap"], a + COLD["approach"], a) for a in COLD["T_amb"]]
            SHw, SCw = COLD["SH_win"], COLD["SC_win"]
        else:
            pts = [(HOT["T_evap"], tc, None) for tc in HOT["T_cond"]]
            SHw, SCw = HOT["SH_win"], HOT["SC_win"]
        ok = 0
        for Te, Tc, amb in pts:
            r = best(cpn, Te, Tc, SHw, SCw)
            if r is None:
                fails.append((name, Te, Tc)); continue
            ok += 1
            rows.append(dict(refrigerant=name, coolprop_name=cpn, duty_group=grp,
                             T_evap_C=Te, T_cond_C=Tc, T_amb_C=amb,
                             carnot=carnot(Te, Tc), **r))
        print("%-11s %-16s %d/%d" % (name, grp, ok, len(pts)), flush=True)
    return rows, fails


if __name__ == "__main__":
    import csv
    rows, fails = run()
    cols = ["refrigerant", "coolprop_name", "duty_group", "T_evap_C", "T_cond_C",
            "T_amb_C", "carnot", "COP", "T2_C", "x4", "SH", "SC",
            "Pe_kPa", "Pc_kPa", "ratio", "w_J", "q_J"]
    with open("helmholtz_screen32.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)
    print("\n%d rows written | %d failed points" % (len(rows), len(fails)))
    if fails:
        print("failed:", fails[:20])
