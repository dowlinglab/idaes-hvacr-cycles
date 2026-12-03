"""
idaes_check.py -- do IDAES's Peng-Robinson and our standalone one agree?

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/29/2026

What this does
    Stages 3 and 4 score properties with the STANDALONE PR in
    pr_standalone.py. Stage 5 computes COP with IDAES'S PR. If those two
    disagree, a property error and a COP error are not the same kind of
    number and cannot be quoted side by side.

    At the same 20 points Stage 4 uses, with the same constants, this
    compares the two implementations.

        gate         h and s DIFFERENCES         must agree, tight
        measurement  the two saturation lines    expected to differ

Basis
    DIFFERENCES, NOT ABSOLUTE VALUES. The standalone is anchored to IIR or
    NBP; IDAES carries F = G = H = 0 and its own reference state. The two
    absolute levels are offset by a constant that cancels out of everything
    the cycle computes, so comparing them directly would measure the
    reference states and not the equation of state. What is compared is
    hg - hf and sg - sf, which is what COP is built from.

    BOTH SIDES AT THE SAME PRESSURE. The standalone takes its pressure from
    Ambrose-Walton; IDAES takes its own from PR's fugacity equality. Those
    are different saturation lines on purpose. To isolate the IMPLEMENTATION
    from that choice, both are evaluated at the Ambrose-Walton pressure, so
    any gap left is the implementation alone.

    The gap between the two saturation lines is then reported separately,
    because it is a real property of this pipeline and Stage 4's pressure
    errors are quoted against one of them.
    LIMIT: this compares two implementations of the same equation. Both
    agreeing says nothing about whether PR is right -- that is GAP 1, and
    pr_error.py measures it.
Outputs
    data/idaes_check.csv; exit status 0 on PASS.
Run
    python idaes_check.py
"""
from __future__ import annotations

import csv
import logging
import os
import warnings

import numpy as np

import fluids as F
import methods as M
import pr_error as PE
from props import PRProbe, NoBracket
from pr_standalone import PRMethod, DATA, reference_state

logging.getLogger("idaes").setLevel(logging.ERROR)
warnings.filterwarnings("ignore")

# WRITES GO TO $DVCT_OUT WHEN IT IS SET; READS ALWAYS COME FROM data/.
# A verification run can therefore see the real inputs and cannot touch
# them. Unset, everything behaves exactly as before. (Shilpa, 12/02.)
#     DVCT_OUT=verify_out python <this file>
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "idaes_check.csv")

# Tight because this is two codes evaluating one closed-form equation. The
# only legitimate sources of disagreement are the gas constant (IDAES uses
# CODATA, the standalone now does too) and floating-point root finding.
PSAT_EVERY = 4        # see compare()
GATE_PCT = 0.05

# The three fluids with committed results. R-1234ze(Z) is built from the
# 1008 file's own constants, as in validate.py.
TARGETS = ("R32", "R134a", "R1234zeZ")


def rows_for(name):
    """(label, crit, shomate) per method, for one fluid."""
    out = []
    for mname, p in sorted(M.load().get(name, {}).items()):
        out.append((mname, (p.Tc_K, p.Pc_Pa, p.omega), p.shomate()))
    return out


def compare(f, mw_g_mol, label, crit, shomate, T, anchor):
    """One method, both implementations, on the same points and pressures."""
    std = PRMethod(f.name, crit[0], crit[1], crit[2], shomate, mw_g_mol,
                   label=label)
    std.set_anchor(anchor)
    probe = PRProbe(f, shomate=shomate, crit=crit)

    rec = []
    for t in T:
        if t >= std.Tc - 0.01:
            continue
        try:
            P = float(std.saturation_pressure(t))
            # standalone, kJ/kg and kJ/kg/K
            s_hf, s_hg = std._h_mass(t, P, "liquid"), std._h_mass(t, P, "vapor")
            s_sf, s_sg = std._s_mass(t, P, "liquid"), std._s_mass(t, P, "vapor")
            # IDAES, J/mol -> kJ/kg on the same molar mass
            i_hf, i_sf, _ = probe.state(t, P, "Liq")
            i_hg, i_sg, _ = probe.state(t, P, "Vap")
            i_hf, i_hg = i_hf / mw_g_mol, i_hg / mw_g_mol
            i_sf, i_sg = i_sf / mw_g_mol, i_sg / mw_g_mol
            # The PR saturation line, for the measurement half. Every
            # PSAT_EVERY-th point only: probe.psat scans 220 pressures and
            # then bisects 60 times, so it costs about 280 block
            # evaluations per call and dominates the runtime. The gate does
            # not use it -- it is the separate measurement of how far the
            # two saturation lines sit apart, and five points per curve
            # resolve that perfectly well.
            if len(rec) % PSAT_EVERY == 0:
                try:
                    P_pr = probe.psat(t)
                except (NoBracket, ValueError):
                    P_pr = float("nan")
            else:
                P_pr = float("nan")
        except (ValueError, ArithmeticError, NoBracket):
            continue
        s_hfg, i_hfg = s_hg - s_hf, i_hg - i_hf
        s_sfg, i_sfg = s_sg - s_sf, i_sg - i_sf
        if not all(np.isfinite(v) for v in (s_hfg, i_hfg, s_sfg, i_sfg)):
            continue
        rec.append(dict(T_K=float(t),
                        hfg_std=s_hfg, hfg_idaes=i_hfg,
                        sfg_std=s_sfg, sfg_idaes=i_sfg,
                        d_hfg_pct=100.0 * (i_hfg - s_hfg) / s_hfg,
                        d_sfg_pct=100.0 * (i_sfg - s_sfg) / s_sfg,
                        P_aw_bar=P / 1e5, P_pr_bar=P_pr / 1e5,
                        d_psat_pct=100.0 * (P_pr - P) / P))
    if not rec:
        return None
    g = lambda k: float(np.nanmax(np.abs([r[k] for r in rec])))
    m = lambda k: float(np.nanmean(np.abs([r[k] for r in rec])))
    return dict(fluid=f.name, method=label, anchor=anchor, n=len(rec),
                max_d_hfg_pct=g("d_hfg_pct"), max_d_sfg_pct=g("d_sfg_pct"),
                aad_psat_line_pct=m("d_psat_pct"),
                max_psat_line_pct=g("d_psat_pct"),
                passes=bool(g("d_hfg_pct") <= GATE_PCT
                            and g("d_sfg_pct") <= GATE_PCT))


def main():
    import json
    import validate as V
    from CoolProp.CoolProp import PropsSI

    tab = {r["refrigerant"]: r for r in
           json.load(open(os.path.join(DATA, "fluids_1120.json")))}
    fl = F.load()

    out = []
    for name in TARGETS:
        if name == "R1234zeZ":
            f = V.zez_fixture()
            mw = V.ZEZ_MW * 1e3
            rec = {"Tc_K": f.Tc_K, "Tmin_K": f.Tmin_K,
                   "Ttriple_K": f.Ttriple_K}
            cpn = "R1234ze(Z)"
        else:
            f, rec = fl[name], tab[name]
            mw, cpn = rec["MW_g_mol"], rec["coolprop_name"]
        anchor = reference_state(cpn)
        T = PE.grid(name, rec, "oper")
        if T is None:
            T = PE.grid(name, rec, "full")
        print("\n=== %s   %d points, %.1f to %.1f K ==="
              % (name, len(T), T[0], T[-1]))
        print("%-22s %4s %12s %12s %14s"
              % ("method", "n", "max d hfg %", "max d sfg %",
                 "Psat line AAD %"))
        for label, crit, sho in rows_for(name):
            try:
                r = compare(f, mw, label, crit, sho, T, anchor)
            except Exception as e:
                print("%-22s  build failed: %s" % (label, str(e)[:44]))
                continue
            if r is None:
                print("%-22s  no evaluable point" % label)
                continue
            out.append(r)
            print("%-22s %4d %12.5f %12.5f %14.3f   %s"
                  % (label, r["n"], r["max_d_hfg_pct"], r["max_d_sfg_pct"],
                     r["aad_psat_line_pct"], "ok" if r["passes"] else "FAIL"))

    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    bad = [r for r in out if not r["passes"]]
    lines = [r["aad_psat_line_pct"] for r in out]
    print("\n--- THE TWO SATURATION LINES ---")
    print("    Ambrose-Walton (Stage 3 and 4) against PR's own fugacity")
    print("    equality (the cycle). Not a fault: they are different")
    print("    correlations and Stage 4's pressure errors are quoted")
    print("    against the first.")
    print("    median %.3f %%   worst %.3f %%"
          % (float(np.median(lines)), float(np.max(lines))))

    print("\n" + "=" * 58)
    print("  %-22s %d of %d rows agree to %.2f %%"
          % ("IDAES vs STANDALONE", len(out) - len(bad), len(out), GATE_PCT))
    for r in bad:
        print("      FAIL %-10s %-22s hfg %.4f %% sfg %.4f %%"
              % (r["fluid"], r["method"], r["max_d_hfg_pct"],
                 r["max_d_sfg_pct"]))
    print("  wrote %s" % OUT)
    return 0 if not bad else 1


if __name__ == "__main__":
    raise SystemExit(main())
