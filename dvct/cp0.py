"""
cp0.py -- ideal-gas heat capacity: fitting, and verifying the fit.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/29/2026

What this does
    Fits Shomate coefficients to a fluid's ideal-gas Cp, and runs seven
    checks on any Shomate set -- ours or a delivered one.

        Cp = A + B*t + C*t^2 + D*t^3 + E/t^2,    t = T/1000

    The fit window follows each fluid's DUTY SPAN rather than a fixed
    fraction of Tc. The original 0.55-1.25 Tc window judged the fit on
    temperatures the cycle never visits: R115's ran to 441 K against a
    hottest discharge near 400 K, and that alone was why it and R227ea
    failed the 0.05 % gate. Narrowing to the duty span took them to
    0.0091 % and 0.0021 %.

Basis
    The reference is the fluid's own published equation of state through
    CoolProp. No published Shomate is usable here: the NIST WebBook has one
    for nine of these fluids and every one is Chase (1998), valid from 298 K
    up, which is above most of the evaporator range. A-E are THIS WORK.

    CHECKS 6 AND 7 ARE THE ONES THAT MATTER. The cycle never uses Cp
    directly -- it uses the enthalpy and entropy integrals. A fit can be
    excellent in Cp and drift in the integral, because error accumulates
    instead of cancelling.
    LIMIT: full chain-of-custody verification (paper -> CoolProp -> our Cp0
    -> our Shomate) exists only for R-1234ze(Z), via
    verify_akasaka_lemmon_SI.py, because it is the only fluid here whose
    authors published runnable reference code. The other fluids get checks
    1-7 and rest on CoolProp's own validation above that.
Outputs
    fit(...) -> (A..E, diagnostics);  check(...) -> dict of seven results.
    python cp0.py rewrites data/fluids_1120.json's Shomate block and writes
    data/cp0_checks.csv.
Run
    python cp0.py
"""
from __future__ import annotations

import json
import os
import warnings

import numpy as np
from CoolProp.CoolProp import PropsSI

warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
TABLE_IN = os.path.join(DATA, "fluids_1120.json")
# WRITES GO TO $DVCT_OUT WHEN IT IS SET; READS ALWAYS COME FROM data/.
# A verification run can therefore see the real inputs and cannot touch
# them. Unset, everything behaves exactly as before. (Shilpa, 12/02.)
#     DVCT_OUT=verify_out python <this file>
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
TABLE = os.path.join(OUTDIR, "fluids_1120.json")
CHECKS = os.path.join(OUTDIR, "cp0_checks.csv")

R_GAS = 8.31446261815324
FOUR_R = 4.0 * R_GAS          # 33.258 J/mol/K, the non-linear polyatomic floor
GATE_PCT = 0.05               # ours, not physics -- see the breadcrumb
DISCHARGE_HEADROOM_K = 90.0   # above the hottest condenser, for T2


def cp0_ref(cpn, T):
    """Reference ideal-gas Cp [J/mol/K].

    Pseudo-pure blends reject a (T, P) ideal-gas call, so fall back to a
    vanishing-density state where the gas is ideal by definition.
    """
    try:
        return PropsSI("Cp0molar", "T", T, "P", 101325.0, cpn)
    except Exception:
        return PropsSI("Cp0molar", "T", T, "D", 1e-6, cpn)


def shomate(coeff, T):
    A, B, C, D, E = coeff
    t = np.asarray(T) / 1000.0
    return A + B * t + C * t ** 2 + D * t ** 3 + E / t ** 2


def shomate_int_h(coeff, T):
    """Analytic integral cp dT from 0 reference, J/mol (Shomate H form)."""
    A, B, C, D, E = coeff
    t = np.asarray(T) / 1000.0
    return 1000.0 * (A * t + B * t ** 2 / 2 + C * t ** 3 / 3
                     + D * t ** 4 / 4 - E / t)


def shomate_int_s(coeff, T):
    """Analytic integral cp/T dT, J/mol/K (Shomate S form)."""
    A, B, C, D, E = coeff
    t = np.asarray(T) / 1000.0
    return (A * np.log(t) + B * t + C * t ** 2 / 2 + D * t ** 3 / 3
            - E / (2 * t ** 2))


# ------------------------------------------------------------------ fit --
def duty_window(f, duties):
    """The temperature span a fluid actually sees across its duties.

    Lowest evaporator to hottest condenser plus headroom for the compressor
    discharge, clipped to the fluid's own validity range.
    """
    lo_T, hi_T = [], []
    for d in duties:
        lo_T.append(d["T_evap_C"] + 273.15)
        if d["sweep"] == "cond":
            hi_T.append(max(d["sweep_amb"]) + d["dT_K"] + 273.15)
        elif d["sweep"] == "evap":
            lo_T.append(min(d["sweep_amb"]) - d["dT_K"] + 273.15)
            hi_T.append(d["T_cond_C"] + 273.15)
        else:
            hi_T.append(max(d["sweep_cond"]) + 273.15)
    lo = min(lo_T) - 10.0
    hi = max(hi_T) + DISCHARGE_HEADROOM_K
    lo = max(lo, f["Tmin_K"] + 1.0, f["Ttriple_K"] + 1.0)
    return lo, max(hi, lo + 50.0)


def fit(cpn, T_lo, T_hi, n=240):
    """Least-squares Shomate A-E over [T_lo, T_hi]."""
    T = np.linspace(T_lo, T_hi, n)
    t = T / 1000.0
    y = np.array([cp0_ref(cpn, x) for x in T])
    M = np.column_stack([np.ones_like(t), t, t ** 2, t ** 3, 1.0 / t ** 2])
    coeff, *_ = np.linalg.lstsq(M, y, rcond=None)
    return tuple(float(c) for c in coeff)


# --------------------------------------------------------------- checks --
def check(coeff, cpn, T_lo, T_hi, source_poly=None, n=240):
    """Seven checks on one Shomate set. Returns a dict, never raises."""
    T = np.linspace(T_lo, T_hi, n)
    ref = np.array([cp0_ref(cpn, x) for x in T])
    sho = shomate(coeff, T)
    out = {}

    # 1 round-trip against the source polynomial, when there is one
    if source_poly is not None:
        a, b, c, d, e = source_poly
        raw = a + b * T + c * T ** 2 + d * T ** 3 + e / T ** 2
        out["c1_roundtrip"] = float(np.abs(sho - raw).max() / np.abs(raw).max())
    else:
        out["c1_roundtrip"] = None

    # 2 fit quality against the reference equation
    err = 100.0 * (sho - ref) / ref
    out["c2_max_err_pct"] = float(np.abs(err).max())
    out["c2_aad_pct"] = float(np.abs(err).mean())

    # 3 the 4R floor -- no non-linear polyatomic can sit under it
    out["c3_min_cp0"] = float(sho.min())
    out["c3_above_4R"] = bool(sho.min() > FOUR_R)

    # 4 low-temperature limit: cp0/R -> 4 as the Planck-Einstein terms die
    out["c4_cp0_over_R_at_Tlo"] = float(sho[0] / R_GAS)

    # 5 monotonic -- Cp of a polyatomic rises with temperature
    out["c5_monotonic"] = bool(np.all(np.diff(sho) > 0))

    # 6 ENTHALPY INTEGRAL. The cycle uses this, not Cp.
    hs = shomate_int_h(coeff, T) - shomate_int_h(coeff, T[0])
    hn = np.concatenate([[0.0], np.cumsum(np.diff(T) * 0.5 * (ref[1:] + ref[:-1]))])
    span = max(abs(hn[-1]), 1.0)
    out["c6_h_int_err_pct"] = float(100.0 * np.abs(hs - hn).max() / span)

    # 7 ENTROPY INTEGRAL.
    ss = shomate_int_s(coeff, T) - shomate_int_s(coeff, T[0])
    sn = np.concatenate([[0.0], np.cumsum(np.diff(T) * 0.5
                                          * (ref[1:] / T[1:] + ref[:-1] / T[:-1]))])
    span = max(abs(sn[-1]), 1e-6)
    out["c7_s_int_err_pct"] = float(100.0 * np.abs(ss - sn).max() / span)

    out["passes"] = bool(out["c2_max_err_pct"] <= GATE_PCT
                         and out["c3_above_4R"]
                         and out["c6_h_int_err_pct"] <= GATE_PCT
                         and out["c7_s_int_err_pct"] <= GATE_PCT)
    return out


# ----------------------------------------------------------------- main --
def main():
    import csv
    import fluids as F

    tab = json.load(open(TABLE_IN))
    by = {r["refrigerant"]: r for r in tab}
    fl = F.load()

    rows = []
    print("%-11s %13s %10s %10s %9s %9s %7s"
          % ("fluid", "window [K]", "old max%", "new max%", "int h%",
             "int s%", "gate"))
    for name, f in fl.items():
        rec = by[name]
        duties = [F.DUTY[d] for d in F.DUTY
                  if _qualifies(name, d)]
        if not duties:
            # No duty qualifies this fluid, so there is no duty span to fit
            # over. Spanning all nine instead makes the window WIDER than the
            # original and the fit worse -- R13, R23 and R116 went from
            # 0.004-0.006 % to 0.063-0.068 %. Fall back to the fluid's own
            # reduced-temperature window, which is what the original used.
            # These fluids never run a cycle, so this Shomate is only ever a
            # reference curve.
            lo = max(0.55 * rec["Tc_K"], rec["Tmin_K"] + 1.0,
                     rec["Ttriple_K"] + 1.0)
            hi = min(1.25 * rec["Tc_K"], 480.0)
            coeff = fit(f.coolprop_name, lo, hi)
            res = check(coeff, f.coolprop_name, lo, hi)
            _store(rec, coeff, lo, hi, res)
            rows.append(dict(fluid=name, T_lo_K=round(lo, 2),
                             T_hi_K=round(hi, 2),
                             old_max_err_pct=rec.get("fit_max_err_pct"),
                             **res))
            print("%-11s %6.1f-%6.1f %10s %10.4f %9.4f %9.4f %7s  (no duty)"
                  % (name, lo, hi, "--", res["c2_max_err_pct"],
                     res["c6_h_int_err_pct"], res["c7_s_int_err_pct"],
                     "ok" if res["passes"] else "FAIL"))
            continue
        lo, hi = duty_window(rec, duties)
        coeff = fit(f.coolprop_name, lo, hi)
        res = check(coeff, f.coolprop_name, lo, hi)
        old = rec.get("fit_max_err_pct")

        _store(rec, coeff, lo, hi, res)
        rows.append(dict(fluid=name, T_lo_K=round(lo, 2), T_hi_K=round(hi, 2),
                         old_max_err_pct=old, **{k: v for k, v in res.items()}))
        print("%-11s %6.1f-%6.1f %10.4f %10.4f %9.4f %9.4f %7s"
              % (name, lo, hi, old if old is not None else float("nan"),
                 res["c2_max_err_pct"], res["c6_h_int_err_pct"],
                 res["c7_s_int_err_pct"], "ok" if res["passes"] else "FAIL"))

    json.dump(tab, open(TABLE, "w"), indent=1)
    with open(CHECKS, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    bad = [r["fluid"] for r in rows if not r["passes"]]
    print("\n%d of %d pass all gates%s"
          % (len(rows) - len(bad), len(rows),
             "" if not bad else ";  FAIL: " + " ".join(bad)))
    print("wrote %s and updated %s" % (CHECKS, TABLE))


def _store(rec, coeff, lo, hi, res):
    """Write one fluid's fit and its diagnostics back into the table."""
    rec.update(shomate_A=coeff[0], shomate_B=coeff[1], shomate_C=coeff[2],
               shomate_D=coeff[3], shomate_E=coeff[4],
               fit_lo_K=lo, fit_hi_K=hi,
               fit_max_err_pct=res["c2_max_err_pct"],
               fit_rms_err_pct=res["c2_aad_pct"],
               fit_h_int_err_pct=res["c6_h_int_err_pct"],
               fit_s_int_err_pct=res["c7_s_int_err_pct"],
               cp0_min_JmolK=res["c3_min_cp0"],
               passes_fit_gate=res["passes"])


def _qualifies(name, duty):
    """True if `name` is a criteria candidate for `duty`."""
    try:
        import criteria
        import fluids as F
        return criteria.evaluate(F.load()[name], duty)["candidate"]
    except Exception:
        return False


if __name__ == "__main__":
    main()
