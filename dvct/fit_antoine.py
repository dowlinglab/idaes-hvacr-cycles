"""Fit NIST-form Antoine coefficients for every screened fluid.

IDAES's NIST pressure_sat_comp uses   log10(P[bar]) = A - B/(T[K] + C)
It is only an INITIALISATION guess here: the cycle fixes Pe and Pc from
PR's own fugacity-equality Psat, not from Antoine. But GenericParameterBlock
requires the coefficients to exist, so they are fitted rather than invented.

Fit window is each fluid's duty range, padded, and clipped to the fluid's
triple point and 0.995*Tc.
"""
import json
import numpy as np
from scipy.optimize import least_squares
from CoolProp.CoolProp import PropsSI as CP

COLD_T = [-29.0] + [a + 9.0 for a in (10., 15., 20., 25., 30.)]   # evap + cond
HOT_T  = [24.5, 70., 80., 85., 90., 100.]


def fit_one(cpn, Tlo, Thi, n=60):
    T = np.linspace(Tlo, Thi, n)
    P = np.array([CP("P", "T", t, "Q", 1, cpn) for t in T]) / 1e5   # bar
    y = np.log10(P)

    def resid(p):
        A, B, C = p
        return A - B / (T + C) - y

    # Antoine C is near -40 for most refrigerants; B scales with Tb
    best, bestcost = None, np.inf
    for C0 in (-60., -40., -20., 0.):
        try:
            r = least_squares(resid, [4.0, 1000.0, C0], method="lm", max_nfev=20000)
        except Exception:
            continue
        if r.cost < bestcost:
            best, bestcost = r.x, r.cost
    A, B, C = best
    err = 100 * np.abs(10 ** (A - B / (T + C)) - P) / P
    return float(A), float(B), float(C), float(err.max())


def main():
    fl = json.load(open("../screen_all32_1120.json"))
    print("%-11s %9s %10s %9s %9s" % ("fluid", "A", "B", "C", "max err %"))
    for f in fl:
        cpn, grp = f["coolprop_name"], f["duty_group"]
        Ts = (COLD_T if grp == "cold" else HOT_T)
        Tlo, Thi = min(Ts) + 273.15 - 15.0, max(Ts) + 273.15 + 15.0
        Tlo = max(Tlo, f["Ttriple_K"] + 0.5, f["Tmin_K"] + 0.5)
        Thi = min(Thi, 0.995 * f["Tc_K"])
        if Thi <= Tlo:                       # fluid cannot span its own duty
            f.update(antoine_A=None, antoine_B=None, antoine_C=None,
                     antoine_err_pct=None, antoine_lo_K=None, antoine_hi_K=None)
            print("%-11s %s" % (f["refrigerant"], "SKIPPED - Tc below duty"))
            continue
        A, B, C, e = fit_one(cpn, Tlo, Thi)
        f.update(antoine_A=A, antoine_B=B, antoine_C=C, antoine_err_pct=e,
                 antoine_lo_K=Tlo, antoine_hi_K=Thi)
        print("%-11s %9.5f %10.3f %9.3f %9.4f" % (f["refrigerant"], A, B, C, e))
    json.dump(fl, open("data/fluids_1120.json", "w"), indent=1)
    print("\nwrote data/fluids_1120.json")


if __name__ == "__main__":
    main()
