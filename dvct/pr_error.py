"""
pr_error.py -- Stage 4. How wrong is the cubic, and how much of that is the
prediction?

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/29/2026

What this does
    Twenty points on each fluid's Helmholtz saturation curve, and the
    average absolute deviation of every method from it, in

        Psat        hf      hg      sf      sg

    Three tiers per fluid, and the gap between the first two is the point:

        CoolProp Helmholtz     the reference, each fluid's own published EoS
              |  GAP 1   the cost of using a cubic AT ALL
        PR / NIST constants    best case: a cubic given the right numbers
              |  GAP 2   the cost of PREDICTING those numbers
        PR / SPGP constants    the method under test

    Without the middle tier an SPGP error is unattributable -- it could be
    the equation of state or it could be the prediction.

Basis
    TWO RANGES, and they answer different questions. "oper" is the fluid's
    own duty span, evaporator to condenser; "full" is 0.55 to 0.95 Tc. The
    committed R-32 script learned this the hard way: its table started at
    -130 C where Psat is 0.0013 bar, so a 0.05 bar miss scored 4000 % on a
    pressure nothing operates at and the full-range average was swamped by a
    cold tail. Quote "oper" for anything cycle-related and "full" for fit
    quality overall.

    AAD% = mean |100 (X_method - X_Helmholtz) / X_Helmholtz|, the same
    definition the committed scripts used.

    h and s are IIR-anchored where the fluid has an IIR state and NBP where
    it does not, with both sides on the same anchor -- so their percentages
    depend on that anchor. They rank methods; they are not an error bar.
    LIMIT: a method whose predicted Tc falls inside the range has no
    saturation state above it. Those points drop out, so n falls and the
    averages are not comparable across rows with different n. n is in every
    row for that reason.
Outputs
    data/pr_error.csv, one row per fluid x method x range.
Run
    python pr_error.py           full table and the gates
    python pr_error.py --gate    gates only
"""
from __future__ import annotations

import csv
import json
import os
import sys
import warnings

import numpy as np
from CoolProp.CoolProp import PropsSI

import methods as M
from pr_standalone import (PRMethod, DATA, reference_state, helmholtz_sat,
                           curve_window)

warnings.filterwarnings("ignore")

# WRITES GO TO $DVCT_OUT WHEN IT IS SET; READS ALWAYS COME FROM data/.
# A verification run can therefore see the real inputs and cannot touch
# them. Unset, everything behaves exactly as before. (Shilpa, 12/02.)
#     DVCT_OUT=verify_out python <this file>
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "pr_error.csv")
NPTS = 20
QTY = ("Psat_bar", "hf", "hg", "sf", "sg")


# ----------------------------------------------------------- the points --
def duty_span(name, rec):
    """Evaporator to condenser across every duty the fluid qualifies for.

    Returns None when no duty qualifies -- "no duty" is not "all duties",
    the lesson from the Stage 2 orphan window.
    """
    try:
        import criteria
        import fluids as F
        fl = F.load()
        duties = [F.DUTY[d] for d in F.DUTY
                  if criteria.evaluate(fl[name], d)["candidate"]]
    except Exception:
        return None
    if not duties:
        return None
    lo, hi = [], []
    for d in duties:
        lo.append(d["T_evap_C"] + 273.15)
        if d["sweep"] == "cond":
            hi.append(max(d["sweep_amb"]) + d["dT_K"] + 273.15)
        elif d["sweep"] == "evap":
            lo.append(min(d["sweep_amb"]) - d["dT_K"] + 273.15)
            hi.append(d["T_cond_C"] + 273.15)
        else:
            hi.append(max(d["sweep_cond"]) + 273.15)
    lo = max(min(lo), rec["Tmin_K"] + 1.0, rec["Ttriple_K"] + 1.0)
    hi = min(max(hi), 0.95 * rec["Tc_K"])
    return (lo, hi) if hi > lo + 5.0 else None


def grid(name, rec, which):
    if which == "oper":
        sp = duty_span(name, rec)
        if sp is None:
            return None
        return np.linspace(sp[0], sp[1], NPTS)
    lo, hi = curve_window(rec, hi_frac=0.95)
    return np.linspace(lo, hi, NPTS)


# ----------------------------------------------------------- the errors --
def errors(m, cpn, T):
    """AAD % per quantity for one method against Helmholtz on T.

    Points above the method's own critical temperature are dropped, not
    clamped: there is no saturation state there to be wrong about.
    """
    acc = {q: [] for q in QTY}
    for t in T:
        if t >= m.Tc - 0.01:
            continue
        try:
            ref = helmholtz_sat(cpn, float(t))
            got = dict(Psat_bar=float(m.saturation_pressure(t)) / 1e5,
                       hf=m.hf(t), hg=m.hg(t), sf=m.sf(t), sg=m.sg(t))
        except (ValueError, ArithmeticError):
            continue
        if not all(np.isfinite(v) for v in got.values()):
            continue
        for q in QTY:
            if ref[q] != 0.0:
                acc[q].append(abs(100.0 * (got[q] - ref[q]) / ref[q]))
    out = {q: (float(np.mean(acc[q])) if acc[q] else float("nan"))
           for q in QTY}
    out["n"] = len(acc["Psat_bar"])
    return out


def sweep():
    fl = {r["refrigerant"]: r for r in
          json.load(open(os.path.join(DATA, "fluids_1120.json")))}
    meth = M.load()
    EXTRA = {"R1234zeZ": ("R1234ze(Z)", 114.0416)}

    rows = []
    for name, byname in sorted(meth.items()):
        rec = fl.get(name)
        if rec:
            cpn, mw = rec["coolprop_name"], rec["MW_g_mol"]
        elif name in EXTRA:
            cpn, mw = EXTRA[name]
            rec = {"Tc_K": PropsSI("Tcrit", cpn),
                   "Tmin_K": PropsSI("Tmin", cpn),
                   "Ttriple_K": PropsSI("Ttriple", cpn)}
        else:
            continue
        anchor = reference_state(cpn)
        for which in ("oper", "full"):
            T = grid(name, rec, which)
            if T is None:
                continue
            for mname, p in sorted(byname.items()):
                m = PRMethod(name, p.Tc_K, p.Pc_Pa, p.omega, p.shomate(), mw,
                             label=mname)
                try:
                    m.set_anchor(anchor)
                except ValueError:
                    continue
                rows.append(dict(fluid=name, method=mname, range=which,
                                 anchor=anchor, T_lo_K=round(float(T[0]), 2),
                                 T_hi_K=round(float(T[-1]), 2),
                                 **{k: (round(v, 6) if isinstance(v, float)
                                        else v)
                                    for k, v in errors(m, cpn, T).items()}))
    return rows


# ------------------------------------------------------------- the gate --
# Printed by the committed compare_cp_methods_R1234zeZ_1029.py, run
# 2026-11-29 from the repository copy. That script writes no CSV, so these
# are transcribed from its output and the provenance is this comment --
# NOT a committed file. AAD % over its 64 experimental temperatures.
ZEZ_1029 = {
    "PR (REFPROP params)": dict(Psat_bar=0.497, hf=0.307, hg=1.160,
                                sf=0.209, sg=0.914),
    "SPGP direct 10/26":   dict(Psat_bar=12.608, hf=1.222, hg=2.881,
                                sf=0.879, sg=2.251),
    "SPGP recon 10/26":    dict(Psat_bar=3.113, hf=1.285, hg=1.367,
                                sf=0.930, sg=1.034),
}
GATE_TOL_PCT = 2.0      # relative, on a number printed to three decimals


def gate_zez():
    """Reproduce the committed R-1234ze(Z) AAD table on its own points."""
    sys.path.insert(0, "/mnt/user-data/outputs")
    import importlib
    B = importlib.import_module("compare_cp_methods_R1234zeZ_1008")
    T = np.asarray(B.E_T)
    import validate as V
    rows = M.load().get("R1234zeZ", {})
    # "SPGP recon 10/26" is SPGP_recon_v2, NOT SPGP_recon. Both carry the
    # same Tc and Pc; they differ only in omega -- 0.288 in the 10/26
    # delivery and in spgp_1.xlsx's reconciliation sheet, 0.274 in
    # refrigerant_predictions.xlsx. Mapping it to SPGP_recon failed the gate
    # by 93 %, in the direction of our pipeline looking BETTER, which is how
    # it was caught. See the breadcrumb: a 5 % move in omega swings the
    # saturation-pressure AAD from 3.113 % to 0.208 %.
    pairs = [("PR (REFPROP params)", None),
             ("SPGP direct 10/26", "SPGP_direct"),
             ("SPGP recon 10/26", "SPGP_recon_v2")]
    ok = True
    print("\n=== R-1234ze(Z) vs compare_cp_methods_R1234zeZ_1029.py ===")
    print("%-22s %-9s %9s %9s %9s" % ("series", "qty", "pipeline",
                                      "committed", "diff %"))
    for lab, key in pairs:
        if key is None:
            m = PRMethod("R1234zeZ", *V.ZEZ_CRIT, V.ZEZ_SHOMATE,
                         V.ZEZ_MW * 1e3)
        elif key in rows:
            p = rows[key]
            m = PRMethod("R1234zeZ", p.Tc_K, p.Pc_Pa, p.omega, p.shomate(),
                         V.ZEZ_MW * 1e3)
        else:
            print("  %-22s not in methods.py, skipped" % lab)
            continue
        m.set_anchor("IIR")
        got = errors(m, "R1234ze(Z)", T)
        for q, want in ZEZ_1029[lab].items():
            d = 100.0 * (got[q] - want) / want
            if abs(d) > GATE_TOL_PCT:
                ok = False
            print("%-22s %-9s %9.3f %9.3f %9.2f" % (lab, q, got[q], want, d))
    return ok


def main():
    gate_only = "--gate" in sys.argv
    if not gate_only:
        rows = sweep()
        keys = ["fluid", "method", "range", "anchor", "T_lo_K", "T_hi_K",
                "n"] + list(QTY)
        with open(OUT, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        print("%-11s %-22s %5s %4s %9s %8s %8s %8s %8s"
              % ("fluid", "method", "range", "n", "Psat %", "hf %", "hg %",
                 "sf %", "sg %"))
        for r in rows:
            if r["range"] != "oper":
                continue
            print("%-11s %-22s %5s %4d %9.3f %8.3f %8.3f %8.3f %8.3f"
                  % (r["fluid"], r["method"], r["range"], r["n"],
                     r["Psat_bar"], r["hf"], r["hg"], r["sf"], r["sg"]))
        print("\n%d rows -> %s" % (len(rows), OUT))
        summary(rows)

    print("\n" + "=" * 58)
    print("  %-22s %s" % ("GATE R-1234ze(Z)", "PASS" if gate_zez() else "FAIL"))
    return 0


def summary(rows):
    """Median Psat error per method on the operating range. GAP 1 vs GAP 2."""
    by = {}
    for r in rows:
        if r["range"] == "oper" and np.isfinite(r["Psat_bar"]):
            by.setdefault(r["method"], []).append(r["Psat_bar"])
    print("\n--- median AAD %% on Psat, operating range ---")
    for k in sorted(by, key=lambda k: np.median(by[k])):
        print("    %-24s %8.3f %%   over %d fluids"
              % (k, float(np.median(by[k])), len(by[k])))


if __name__ == "__main__":
    raise SystemExit(main())
