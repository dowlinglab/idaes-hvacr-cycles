"""
checks_pr.py -- invariants, magnitudes and a fault-injection pass over
pr_standalone.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/29/2026

What this does
    Three bugs in one day got through a run that finished cleanly and
    printed "85 curves built, 0 skipped". This is what should have caught
    them without a reference table to compare against.

        A  INVARIANTS   things true by construction, so they need no data
        B  MAGNITUDES   is the number the right SIZE -- catches unit errors
        C  GIBBS        hfg - T*(sg - sf), which is not a test but a result
        D  INJECTION    break an input on purpose, confirm the checks FAIL

    D is the one that keeps the rest honest. A check that passes a broken
    input is not checking anything, which is exactly what happened when a
    bare except turned a NameError into "this fluid has no reference state"
    and the run reported success.

Basis
    CHECK C IS THE ONE THAT MATTERS, and it is a measurement, not a pass or
    fail. At a true saturation point the two phases have equal Gibbs energy,
    so h_g - h_f = T (s_g - s_f) exactly. Here h and s come from the PR
    departure functions while the pressure comes from Ambrose-Walton, which
    is a DIFFERENT saturation line. The identity therefore does not close,
    and the residual measures -- in kJ/kg -- how far apart those two lines
    are. That gap is a documented limitation of this module; this turns it
    into a number per fluid and per method.
    LIMIT: none of this can tell whether Ambrose-Walton is the right choice.
    Tests catch the code disagreeing with the physics, never the physics
    being the wrong physics.
Outputs
    prints a table per section; writes data/checks_pr.csv.
    exit status 0 when every invariant passes and injection fails as it
    should, 1 otherwise.
Run
    python checks_pr.py
"""
from __future__ import annotations

import csv
import os
import warnings

import numpy as np

import methods as M
from pr_standalone import (PRMethod, REF_STATES, DATA, reference_state,
                           curve_window, helmholtz_sat)

warnings.filterwarnings("ignore")

# WRITES GO TO $DVCT_OUT WHEN IT IS SET; READS ALWAYS COME FROM data/.
# A verification run can therefore see the real inputs and cannot touch
# them. Unset, everything behaves exactly as before. (Shilpa, 12/02.)
#     DVCT_OUT=verify_out python <this file>
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "checks_pr.csv")

HFG_LO, HFG_HI = 20.0, 700.0      # kJ/kg, any refrigerant below ~0.98 Tc
SFG_LO, SFG_HI = 0.02, 3.5        # kJ/kg/K


# ----------------------------------------------------------- A, B and C --
TR_MAX = 0.95       # see the note in invariants()


def invariants(m, T):
    """Every check for one method, on ITS OWN reduced-temperature domain.

    The grid comes from the REAL fluid, but the cut is at 0.95 of the
    METHOD'S OWN Tc. That distinction is the whole point. A method with a
    depressed critical point -- and the SPGP_recon rows put Tc 20 to 30 K
    low -- has its surviving points running right up to its own critical
    point, where hfg really does go to zero and the two Z roots really do
    merge. Cutting on the real fluid's scale instead failed 14 curves and
    produced a NaN, and every one of those was the test looking in the
    wrong place, not the physics being wrong.

    Returns a dict. Never raises: a method that cannot be evaluated at all
    is itself a finding, reported as n_eval = 0.
    """
    T_in = [t for t in T if t < TR_MAX * m.Tc]
    T_ok, P, hf, hg, sf, sg = [], [], [], [], [], []
    for t in T_in:
        try:
            vals = (m.saturation_pressure(t), m.hf(t), m.hg(t),
                    m.sf(t), m.sg(t))
            if not all(np.isfinite(v) for v in vals):
                continue
        except (ValueError, ArithmeticError):
            continue
        T_ok.append(float(t))
        for lst, v in zip((P, hf, hg, sf, sg), vals):
            lst.append(float(v))
    T = np.array(T_ok)
    P, hf, hg = np.array(P), np.array(hf), np.array(hg)
    sf, sg = np.array(sf), np.array(sg)
    out = {"n_eval": len(P)}
    if len(P) < 3:
        return out

    hfg, sfg = hg - hf, sg - sf

    # A1 the anchor is exact by construction: hf at the anchor IS the anchor
    T0 = m.T_nbp() if m.anchor == "NBP" else dict(
        (n, t) for n, t, _, _ in REF_STATES)[m.anchor]
    h0, s0 = [(h, s) for n, _, h, s in REF_STATES if n == m.anchor][0]
    out["A1_anchor_h_err"] = abs(m.hf(T0) - h0)
    out["A1_anchor_s_err"] = abs(m.sf(T0) - s0)

    # A2 saturation pressure rises with temperature, everywhere
    out["A2_psat_monotone"] = bool(np.all(np.diff(P) > 0))

    # A3 the dome closes: hfg and sfg are positive and shrink toward Tc
    out["A3_hfg_positive"] = bool(np.all(hfg > 0))
    out["A3_sfg_positive"] = bool(np.all(sfg > 0))
    out["A3_hfg_shrinks"] = bool(hfg[-1] < hfg[0])

    # A4 the vapour root is the larger one and both clear the covolume
    bad = 0
    for t, p in zip(T, P):
        r, _, B = m.z_roots(t, p)
        if r[-1] <= r[0] or r[0] <= B:
            bad += 1
    out["A4_root_order_bad"] = bad

    # A5 the departure vanishes in the ideal-gas limit
    dh, ds = m._departure(T[len(T) // 2], 1.0, "vapor")
    out["A5_dep_at_1Pa_J_mol"] = float(abs(dh))

    # B1/B2 MAGNITUDE. This is the class that catches a unit error: the
    # first run of pr_standalone divided by kg/mol instead of g/mol and
    # every h was 1000x too large, which no self-consistency check sees
    # because both sides scale together.
    out["B1_hfg_min"], out["B1_hfg_max"] = float(hfg.min()), float(hfg.max())
    out["B1_hfg_in_range"] = bool(HFG_LO < hfg.min() and hfg.max() < HFG_HI)
    out["B2_sfg_in_range"] = bool(SFG_LO < sfg.min() and sfg.max() < SFG_HI)

    # C GIBBS RESIDUAL. Not pass/fail -- a measurement of how far
    # Ambrose-Walton's saturation line sits from PR's own.
    res = hfg - T * sfg
    out["C_gibbs_max_kJ_kg"] = float(np.abs(res).max())
    out["C_gibbs_rel_pct"] = float(100.0 * np.abs(res / hfg).max())
    return out


PASS_KEYS = ("A2_psat_monotone", "A3_hfg_positive", "A3_sfg_positive",
             "A3_hfg_shrinks", "B1_hfg_in_range", "B2_sfg_in_range")


def verdict(r):
    """True when every invariant holds. The Gibbs residual is NOT in here."""
    if r.get("n_eval", 0) < 3:
        return False
    return (all(r.get(k) for k in PASS_KEYS)
            and r.get("A1_anchor_h_err", 9) < 1e-8
            and r.get("A1_anchor_s_err", 9) < 1e-10
            and r.get("A4_root_order_bad", 9) == 0
            and r.get("A5_dep_at_1Pa_J_mol", 9) < 1.0)


# ------------------------------------------------------------------ run --
def sweep():
    import json
    from CoolProp.CoolProp import PropsSI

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
            rec = {"Tc_K": PropsSI("Tcrit", cpn), "Tmin_K": PropsSI("Tmin", cpn),
                   "Ttriple_K": PropsSI("Ttriple", cpn)}
        else:
            continue
        anchor = reference_state(cpn)
        lo, hi = curve_window(rec)
        T = np.linspace(lo, hi, 40)
        for mname, p in sorted(byname.items()):
            m = PRMethod(name, p.Tc_K, p.Pc_Pa, p.omega, p.shomate(), mw,
                         label=mname)
            try:
                m.set_anchor(anchor)
            except ValueError:
                rows.append(dict(fluid=name, method=mname, anchor="(none)",
                                 n_eval=0, passes=False))
                continue
            r = invariants(m, T)
            rows.append(dict(fluid=name, method=mname, anchor=anchor,
                             passes=verdict(r), **r))
    return rows


def injection():
    """Break an input on purpose and see whether the checks notice.

    A check suite is only worth its runtime if it fails when it should.
    Returns (label, result, expect_caught, why). ONE case is expected NOT to
    be caught, and that is the useful part -- see the Shomate entry.
    """
    p = M.load()["R32"]["legacy_NIST"]
    T = np.linspace(200.0, 340.0, 40)
    out = []

    def run(label, Tc, Pc, om, sho, mw, expect, why=""):
        m = PRMethod("R32", Tc, Pc, om, sho, mw)
        try:
            m.set_anchor("IIR")
            r = invariants(m, T)
        except ValueError:
            r = {"n_eval": 0}
        out.append((label, r, expect, why))

    # 1  the units bug of 11/29: molar mass in kg/mol instead of g/mol
    run("MW in kg/mol (bug 1, 11/29)", p.Tc_K, p.Pc_Pa, p.omega,
        p.shomate(), 0.052024, True)

    # 2  acentric factor an order of magnitude out
    run("omega x10", p.Tc_K, p.Pc_Pa, p.omega * 10.0, p.shomate(), 52.024,
        True)

    # 3  critical pressure out by a factor of ten. EXPECTED TO PASS, and
    #    this one is provable rather than merely observed.
    #
    #      b  = Wb R Tc / Pc           a(T) = Wa R^2 Tc^2 alpha / Pc
    #      B  = b P /(R T)  = Wb (Tc/T) (P/Pc)
    #      A  = a P /(R T)^2 = Wa (Tc/T)^2 alpha (P/Pc)
    #
    #    Ambrose-Walton gives P = Pc f(Tr), so P/Pc is a function of reduced
    #    temperature alone and Pc cancels out of BOTH A and B. Z therefore
    #    does not move, and in the departures a/b and (da/dT)/b are also
    #    free of Pc. Verified numerically: A, B, Zl and Zv agree to twelve
    #    decimals for Pc, 10 Pc and Pc/10.
    #
    #    So h and s on the saturation line carry NO information about Pc.
    #    Pc moves the pressure axis and nothing else.
    #
    #    This must NOT be caught here. A wrong-but-consistent parameter set
    #    is exactly what a predicted method delivers, and it is what this
    #    project exists to MEASURE. A check that rejected it would be
    #    rejecting SPGP's data instead of scoring it. Pc is scored against
    #    reference pressures in Stage 4, where it belongs.
    run("Pc x10", p.Tc_K, p.Pc_Pa * 10.0, p.omega, p.shomate(), 52.024,
        False, "A and B depend on P/Pc only; scored on Psat in Stage 4")

    # 4  a sign flipped in the Shomate set. EXPECTED TO PASS, and that is
    #    the finding: NOTHING in this file can see a Shomate error.
    #    hf and hg share one ideal-gas term at the same T, so it cancels
    #    exactly out of hfg and sfg; the anchor removes what is left of the
    #    absolute level. Every invariant here is built on those differences,
    #    so A-E are invisible to all of them. Shomate is gated in cp0.py
    #    instead, by checks 2, 6 and 7 against the reference equation --
    #    which is the only place it can be gated, because it takes
    #    independent data to see it.
    sho = list(p.shomate())
    sho[1] = -sho[1]
    run("Shomate B sign flipped", p.Tc_K, p.Pc_Pa, p.omega, sho, 52.024,
        False, "ideal-gas term cancels in hfg; gated by cp0.py")
    return out


def main():
    rows = sweep()
    bad = [r for r in rows if not r["passes"]]

    print("%-11s %-22s %7s %9s %9s %9s %7s"
          % ("fluid", "method", "anchor", "hfg lo", "hfg hi",
             "Gibbs %", "verdict"))
    for r in rows:
        print("%-11s %-22s %7s %9.2f %9.2f %9.4f %7s"
              % (r["fluid"], r["method"], r.get("anchor", "-"),
                 r.get("B1_hfg_min", float("nan")),
                 r.get("B1_hfg_max", float("nan")),
                 r.get("C_gibbs_rel_pct", float("nan")),
                 "ok" if r["passes"] else "FAIL"))

    g = [r["C_gibbs_rel_pct"] for r in rows if "C_gibbs_rel_pct" in r]
    print("\n--- C  GIBBS RESIDUAL,  hfg - T(sg - sf)  ---")
    print("    Zero only on PR's OWN saturation line. Ambrose-Walton is a")
    print("    different line, so this is the distance between them.")
    print("    median %.4f %%   worst %.4f %%   over %d curves"
          % (float(np.median(g)), float(np.max(g)), len(g)))
    worst = sorted(rows, key=lambda r: -r.get("C_gibbs_rel_pct", -1))[:5]
    for r in worst:
        print("      %-10s %-22s %8.4f %%  (%.3f kJ/kg)"
              % (r["fluid"], r["method"], r["C_gibbs_rel_pct"],
                 r["C_gibbs_max_kJ_kg"]))

    print("\n--- D  FAULT INJECTION ---")
    leaked = []
    for label, r, expect, why in injection():
        caught = not verdict(r)
        if caught != expect:
            leaked.append(label)
        if expect:
            tag = "caught" if caught else "*** LEAKED ***"
        else:
            tag = ("out of scope, as expected" if not caught
                   else "*** caught, update the note ***")
        print("    %-30s %s" % (label, tag))
        if why:
            print("    %-30s   %s" % ("", why))

    keys = sorted({k for r in rows for k in r})
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)

    print("\n" + "=" * 58)
    print("  %-22s %d of %d curves" % ("INVARIANTS", len(rows) - len(bad),
                                       len(rows)))
    if bad:
        for r in bad[:8]:
            print("      FAIL %-10s %s" % (r["fluid"], r["method"]))
    print("  %-22s %s" % ("INJECTION",
                          "all caught" if not leaked else "LEAKED: %s" % leaked))
    print("  wrote %s" % OUT)
    return 0 if not bad and not leaked else 1


if __name__ == "__main__":
    raise SystemExit(main())
