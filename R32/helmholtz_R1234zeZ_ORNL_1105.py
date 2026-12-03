"""
helmholtz_R1234zeZ_ORNL_1105.py -- Helmholtz reference COP for R-1234ze(Z).

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 10/29/2026

What this does
    The reference curve the PR methods are judged against, built the same
    way the PR cycle is built: four states, phase stated explicitly, no
    flash. Properties come from CoolProp (Akasaka & Lemmon), so this is the
    analogue of the Helmholtz curve on the R-32 figures.

        1  evaporator outlet   Vap   T1 = T_e + SH
        2s isentropic outlet   Vap   s(T2s, Pc) = s(T1, Pe)
        2  compressor outlet   Vap   h(T2, Pc) = h1 + (h2s - h1)/eta
        3  condenser outlet    Liq   T3 = T_cond - SC

    COP is MAXIMISED over SH, SC in 3..8 K on a grid plus refinement, to
    match the PR optimiser. Carnot is reported alongside.

WET DISCHARGE IS CHECKED, NOT ASSUMED
    R-1234ze(Z) is mildly wet over this window: the isentropic end point
    falls inside the dome unless there is enough superheat. Any (SH, SC)
    whose isentropic end point has quality < 1 is rejected rather than
    evaluated, so the reported optimum is a dry cycle.
Basis
    T_evap 24.5 C, T_cond 70-100 C, eta 0.80, SH 5-10 K, SC 0-5 K.
    Same window as
    sweep_eq_PR_R1234zeZ_1029.py -- see that file on the window's
    provenance (chosen 10/08, pending sign-off).
Outputs
    helmholtz_R1234zeZ_ORNL_1105.csv
Run
    python helmholtz_R1234zeZ_ORNL_1105.py
"""
import csv
import numpy as np
from CoolProp.CoolProp import PropsSI as CP

FLUID = "R1234ze(Z)"
T_EVAP, ETA = 24.5, 0.80
TCOND = [70.0, 80.0, 85.0, 90.0, 100.0]
SH_WIN, SC_WIN = (5.0, 10.0), (0.0, 5.0)


def cycle(T_cond_C, SH, SC):
    """COP for one (SH, SC). Returns None if the discharge would be wet."""
    Te, Tc = T_EVAP + 273.15, T_cond_C + 273.15
    Pe = CP("P", "T", Te, "Q", 1, FLUID)
    Pc = CP("P", "T", Tc, "Q", 0, FLUID)
    h1 = CP("H", "T", Te + SH, "P", Pe, FLUID)
    s1 = CP("S", "T", Te + SH, "P", Pe, FLUID)
    # the isentropic end point must be dry: s1 >= s_g at the condensing
    # pressure, otherwise (s1, Pc) is inside the dome
    if s1 < CP("S", "T", Tc, "Q", 1, FLUID):
        return None
    h2s = CP("H", "P", Pc, "S", s1, FLUID)
    h2 = h1 + (h2s - h1) / ETA
    # At SC = 0 the condenser outlet sits exactly on the saturation line,
    # where (T, P) is ambiguous and CoolProp raises rather than guess a
    # phase. Ask for saturated liquid by quality instead. 1e-9 guards the
    # float comparison; the optimiser's grid lands on 0.0 exactly.
    h3 = (CP("H", "T", Tc, "Q", 0, FLUID) if SC < 1e-9
          else CP("H", "T", Tc - SC, "P", Pc, FLUID))
    T2 = CP("T", "P", Pc, "H", h2, FLUID)
    return dict(cop=(h1 - h3) / (h2 - h1), SH=SH, SC=SC,
                T2_C=T2 - 273.15, Pe_kPa=Pe / 1e3, Pc_kPa=Pc / 1e3)


rows = []
print(f"{'Tcond':>6}{'COP':>9}{'Carnot':>9}{'/Carn':>8}{'SH':>6}{'SC':>6}"
      f"{'T2 C':>8}{'Pe kPa':>9}{'Pc kPa':>9}{'dry pts':>9}")
for tc in TCOND:
    best, n_dry = None, 0
    # coarse grid, then refine around the winner
    for SH in np.linspace(*SH_WIN, 51):
        for SC in np.linspace(*SC_WIN, 51):
            r = cycle(tc, float(SH), float(SC))
            if r is None:
                continue
            n_dry += 1
            if best is None or r["cop"] > best["cop"]:
                best = r
    if best is None:
        print(f"{tc:6.0f}   no dry cycle anywhere in the SH/SC window")
        rows.append(dict(T_cond_C=tc, cop=None, note="no dry cycle"))
        continue
    for _ in range(3):   # refine
        sh0, sc0 = best["SH"], best["SC"]
        d = 0.25
        for SH in np.linspace(max(SH_WIN[0], sh0 - d), min(SH_WIN[1], sh0 + d), 21):
            for SC in np.linspace(max(SC_WIN[0], sc0 - d), min(SC_WIN[1], sc0 + d), 21):
                r = cycle(tc, float(SH), float(SC))
                if r and r["cop"] > best["cop"]:
                    best = r
    carnot = (T_EVAP + 273.15) / (tc - T_EVAP)
    best.update(T_cond_C=tc, carnot=carnot, cop_over_carnot=best["cop"] / carnot,
                n_dry_grid_points=n_dry)
    rows.append(best)
    print(f"{tc:6.0f}{best['cop']:9.4f}{carnot:9.4f}"
          f"{best['cop'] / carnot:8.3f}{best['SH']:6.2f}{best['SC']:6.2f}"
          f"{best['T2_C']:8.1f}{best['Pe_kPa']:9.1f}{best['Pc_kPa']:9.1f}"
          f"{n_dry:9d}")

keys = sorted({k for r in rows for k in r})
with open("helmholtz_R1234zeZ_ORNL_1105.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=keys)
    w.writeheader(); w.writerows(rows)
print("\nwrote helmholtz_R1234zeZ_ORNL_1105.csv")
