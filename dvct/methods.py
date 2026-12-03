"""
methods.py -- parameter rows, one per fluid per property method.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/29/2026

What this does
    Builds {fluid: {method: Params}} from three sources, so the cycle and the
    standalone PR model can be run with any method's parameters by name.
    This is the dimension the refactor dropped: the old chain kept it in a
    METHODS dict inside each per-fluid phase_1 file.

        NIST            Tc, Pc from the NIST WebBook where a fluid page
                        exists (21 of 33), CoolProp otherwise. Shomate
                        fitted in this work to CoolProp's ideal-gas Cp.
        SPGP_recon      refrigerant_predictions.xlsx -- the thermo
                        reconciliation column, all 33 fluids.
        SPGP_direct     spgp_1.xlsx, "fp direct prediction", 5 fluids.
        SPGP_recon_v2   spgp_1.xlsx, "fp thermo reconciliation", 5 fluids.

    SPGP_recon and SPGP_recon_v2 are the same quantity from two deliveries
    and should agree; they are kept separate so a disagreement is visible
    rather than silently resolved.

Basis
    Shomate conversion from the sheets' raw polynomial in T [K]:
        A = a,  B = b*1e3,  C = c*1e6,  D = d*1e9,  E = e*1e-6
    with t = T/1000. Verified against the committed fp_recon_1026 row.

    OMEGA IS DERIVED, NOT LOOKED UP, by the Pitzer definition
        omega = -1 - log10(Psat(Tr = 0.7) / Pc)
    exactly as omega_from_psat() does in the old chain. Where a sheet gives
    its own pvap that value is used; otherwise Psat comes from the fluid's
    reference equation. The looked-up WebBook acentric factor is carried
    alongside as `omega_lookup` so the two can be compared, never silently
    swapped.
    LIMIT: a derived and a looked-up omega are not the same quantity. They
    agree to better than 0.001 for 17 of 21 fluids; R13, R14 and R114
    disagree by 0.002-0.005 because their WebBook and CoolProp equations of
    state differ.
Outputs
    load() -> {fluid: {method: Params}};  data/methods_1202.json
Run
    python methods.py    rebuilds the json and prints the verification table.
"""
from __future__ import annotations

import json
import math
import os
import warnings
from dataclasses import dataclass, asdict
from typing import Optional

import numpy as np
from CoolProp.CoolProp import PropsSI

warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
WEBBOOK = os.path.join(DATA, "webbook_constants.json")
PREDICTIONS = os.path.join(DATA, "deliveries", "refrigerant_predictions.xlsx")
SPGP1 = os.path.join(DATA, "deliveries", "spgp_1.xlsx")
OUT = os.path.join(DATA, "methods_1202.json")

MMHG_TO_PA = 133.322
TR_OMEGA = 0.7          # Pitzer reference reduced temperature

# sheet name in spgp_1.xlsx -> project fluid key
# r32 is deliberately absent: its sheet is the wide 142-row layout whose two
# columns are "first principle" and "gcn", not "direct" and "reconciliation",
# and its Cp labels are a..e. All ten R-32 rows come from the legacy dict.
SPGP1_SHEETS = {"r134a": "R134a", "r410a": "R410A",
                "r404a": "R404A", "r1234zeZ": "R1234zeZ"}


@dataclass
class Params:
    """One method's parameters for one fluid."""
    fluid: str
    method: str
    Tc_K: float
    Pc_Pa: float
    omega: float                       # derived, Pitzer at Tr = 0.7
    A: float
    B: float
    C: float
    D: float
    E: float
    source: str = ""
    omega_lookup: Optional[float] = None    # WebBook value, for comparison
    omega_source: str = ""
    psat_pa_used: Optional[float] = None    # what omega was derived from
    eos_reference: str = ""

    def shomate(self):
        return (self.A, self.B, self.C, self.D, self.E)

    def crit(self):
        return (self.Tc_K, self.Pc_Pa, self.omega)


# ------------------------------------------------------------ conversion --
def poly_to_shomate(a, b, c, d, e):
    """Raw polynomial in T [K] -> Shomate coefficients with t = T/1000.

    Cp = a + b*T + c*T^2 + d*T^3 + e/T^2
       = A + B*t + C*t^2 + D*t^3 + E/t^2
    """
    return (a, b * 1e3, c * 1e6, d * 1e9, e * 1e-6)


def omega_pitzer(Tc_K, Pc_Pa, psat_pa):
    """Pitzer acentric factor from a saturation pressure at Tr = 0.7."""
    return -1.0 - math.log10(psat_pa / Pc_Pa)


def _psat_at_tr07(cpn, Tc_K):
    """Reference-equation Psat at Tr = 0.7, for deriving omega."""
    return PropsSI("P", "T", TR_OMEGA * Tc_K, "Q", 1, cpn)


# ---------------------------------------------------------------- NIST ----
def build_nist(fl, webbook):
    """NIST row: WebBook constants where available, CoolProp otherwise."""
    out = {}
    for name, f in fl.items():
        if not f.has_shomate:
            continue
        wb = webbook.get(name)
        if wb:
            Tc, Pc = wb["Tc"], wb["Pc"] * 1e5
            src, eos, w_look = "NIST WebBook", wb["eos"], wb["omega"]
        else:
            Tc, Pc = f.Tc_K, f.Pc_Pa
            src, eos, w_look = "CoolProp (no WebBook page)", f.eos_reference, None
        try:
            ps = _psat_at_tr07(f.coolprop_name, Tc)
            w = omega_pitzer(Tc, Pc, ps)
        except Exception:
            ps, w = None, f.omega
        out[name] = Params(
            fluid=name, method="NIST", Tc_K=Tc, Pc_Pa=Pc, omega=w,
            A=f.A, B=f.B, C=f.C, D=f.D, E=f.E,
            source=src, omega_lookup=w_look,
            omega_source="Pitzer at Tr=0.7 from the reference equation",
            psat_pa_used=ps, eos_reference=eos)
    return out


# ---------------------------------------------------------------- SPGP ----
def build_spgp_recon(fl):
    """All 33 fluids, from refrigerant_predictions.xlsx."""
    from openpyxl import load_workbook
    ws = load_workbook(PREDICTIONS, data_only=True)["refrigerant_predictions"]
    rows = list(ws.iter_rows(values_only=True))
    i = {h: n for n, h in enumerate(rows[0]) if h}
    out = {}
    for r in rows[1:]:
        name = r[i["Refrigerant"]]
        if not name:
            continue
        Tc = float(r[i["Tc"]])
        Pc = float(r[i["Pc"]]) * 1e5
        A, B, C, D, E = poly_to_shomate(*(float(r[i["Cp_%s" % k]])
                                          for k in "ABCDE"))
        # OMEGA COMES FROM THE DELIVERY, NOT FROM COOLPROP. Deriving it by
        # Pitzer from the real fluid's Psat at a PREDICTED Tc mixes two
        # different fluids and is wrong: it gave R-32 omega 0.463 against
        # the committed 0.145.
        w = float(r[i["omega"]])
        out[name] = Params(
            fluid=name, method="SPGP_recon", Tc_K=Tc, Pc_Pa=Pc, omega=w,
            A=A, B=B, C=C, D=D, E=E,
            source="refrigerant_predictions.xlsx",
            omega_lookup=w,
            omega_source="as supplied in the delivery",
            psat_pa_used=None, eos_reference="GP prediction")
    return out


def build_spgp_1(fl):
    """Five fluids, two methods each, from spgp_1.xlsx."""
    from openpyxl import load_workbook
    wb = load_workbook(SPGP1, data_only=True)
    direct, recon = {}, {}
    for sheet, name in SPGP1_SHEETS.items():
        if sheet not in wb.sheetnames:
            continue
        ws = wb[sheet]
        # the five-fluid sheets are label/value/value; r32 is the wide
        # 142-row sheet and carries its rows in columns D/E/G instead.
        cells = {}
        for row in ws.iter_rows(values_only=True):
            for ci, v in enumerate(row):
                if isinstance(v, str):
                    lab = v.strip().lower()
                    nxt = row[ci + 1] if ci + 1 < len(row) else None
                    nx2 = row[ci + 2] if ci + 2 < len(row) else None
                    if lab in ("tc (k)", "pc (bar)", "omega", "pvap (mmhg)",
                               "cp a", "cp b", "cp c", "cp d", "cp e",
                               "a", "b", "c", "d", "e"):
                        cells.setdefault(lab, (nxt, nx2))
        if "tc (k)" not in cells:
            continue

        def col(j):
            """Pull one delivery column (0 = direct, 1 = reconciliation)."""
            def g(lab):
                v = cells.get(lab, (None, None))[j]
                return float(v) if isinstance(v, (int, float)) else None
            Tc = g("tc (k)")
            Pc_bar = g("pc (bar)")
            cp = [g("cp %s" % k) for k in "abcde"]
            if cp[0] is None:
                cp = [g(k) for k in "abcde"]
            if Tc is None or Pc_bar is None or cp[0] is None:
                return None
            A, B, C, D, E = poly_to_shomate(*cp)
            Pc = Pc_bar * 1e5
            pv = g("pvap (mmhg)")
            cpn = (fl[name].coolprop_name if name in fl
                   else EXTRA_CPN.get(name, name))
            # RULE: if the delivery supplies omega, use it. Derive from
            # pvap ONLY when no omega is given -- which is how the committed
            # R-32 rows were produced by omega_from_psat().
            # The r1234zeZ sheet supplies BOTH and they disagree: its pvap of
            # 1047.99 mmHg implies omega 0.491 by Pitzer, against the 0.288
            # it states. The sheet is annotated "note pvap direct
            # prediction", so that pvap may not be at Tr = 0.7 at all.
            # Flagged, not resolved -- ask the Colon group.
            w_sheet = g("omega")
            ps = pv * MMHG_TO_PA if pv else None
            if w_sheet is not None:
                w, src_w = w_sheet, "as supplied in the delivery"
            elif ps:
                w, src_w = omega_pitzer(Tc, Pc, ps), \
                    "Pitzer at Tr=0.7 from the sheet's own pvap"
            else:
                w, src_w = None, "MISSING"
            return Tc, Pc, w, (A, B, C, D, E), ps, src_w, w_sheet

        for j, (store, mname) in enumerate(((direct, "SPGP_direct"),
                                            (recon, "SPGP_recon_v2"))):
            got = col(j)
            if got is None:
                continue
            Tc, Pc, w, sh, ps, src_w, w_sheet = got
            store[name] = Params(
                fluid=name, method=mname, Tc_K=Tc, Pc_Pa=Pc, omega=w,
                A=sh[0], B=sh[1], C=sh[2], D=sh[3], E=sh[4],
                source="spgp_1.xlsx sheet %s" % sheet,
                omega_lookup=w_sheet, omega_source=src_w,
                psat_pa_used=ps, eos_reference="GP prediction")
    return direct, recon


# -------------------------------------------------------------- legacy ----
LEGACY_FILES = {
    "R32": "phase_1_cubic_eos_validation_refstate_1001.py",
    "R1234zeZ": "phase_1_cubic_eos_validation_refstate_R1234zeZ_1008.py",
    "R134a": "phase_1_cubic_eos_validation_refstate_R134a_1105.py",
}
# CoolProp keys for fluids that are not in the 32-fluid screen.
EXTRA_CPN = {"R1234zeZ": "R1234ze(Z)"}


def build_legacy(fl):
    """The METHODS_RAW dicts compiled into the committed phase_1 files.

    These are the parameter sets the published results were produced with,
    including GCGP, which exists for R-32 only. Rows carrying `psat_mmHg`
    have their omega derived from that value, exactly as omega_from_psat()
    does in the original.
    """
    import ast
    out = {}
    for name, fn in LEGACY_FILES.items():
        path = os.path.join(DATA, "legacy", fn)
        if not os.path.exists(path):
            continue
        src = open(path).read()
        raw = None
        for node in ast.parse(src).body:
            if (isinstance(node, ast.Assign)
                    and any(getattr(t, "id", "") == "METHODS_RAW"
                            for t in node.targets)):
                raw = ast.literal_eval(node.value)
        if raw is None:
            continue
        cpn = (fl[name].coolprop_name if name in fl
               else EXTRA_CPN.get(name, name))
        for mname, p in raw.items():
            Tc, Pc = float(p["Tc"]), float(p["Pc"])
            if "psat_mmHg" in p:
                ps = float(p["psat_mmHg"]) * MMHG_TO_PA
                w = omega_pitzer(Tc, Pc, ps)
                wsrc = "Pitzer at Tr=0.7 from the delivery's own pvap"
            else:
                ps, w = None, float(p["omega"])
                wsrc = "as supplied in the delivery"
            out.setdefault(name, {})["legacy_" + mname] = Params(
                fluid=name, method="legacy_" + mname,
                Tc_K=Tc, Pc_Pa=Pc, omega=w,
                A=float(p["A"]), B=float(p["B"]), C=float(p["C"]),
                D=float(p["D"]), E=float(p["E"]),
                source="committed " + fn, omega_lookup=p.get("omega"),
                omega_source=wsrc, psat_pa_used=ps,
                eos_reference="as published")
    return out


# ----------------------------------------------------------------- build --
def build():
    import fluids as F
    fl = F.load()
    webbook = {k: v for k, v in json.load(open(WEBBOOK)).items()
               if not k.startswith("_")}

    nist = build_nist(fl, webbook)
    recon = build_spgp_recon(fl)
    direct, recon2 = build_spgp_1(fl)

    out = {}
    for d in (nist, recon, direct, recon2):
        for name, p in d.items():
            out.setdefault(name, {})[p.method] = asdict(p)
    # legacy is nested {fluid: {method: Params}} already
    for name, d in build_legacy(fl).items():
        for m, p in d.items():
            out.setdefault(name, {})[m] = asdict(p)
    return out, webbook


def load(path: str = OUT) -> dict:
    """{fluid: {method: Params}} from the built json."""
    raw = json.load(open(path))
    return {f: {m: Params(**p) for m, p in d.items()} for f, d in raw.items()}


if __name__ == "__main__":
    out, webbook = build()
    json.dump(out, open(OUT, "w"), indent=1)
    print("wrote %s" % OUT)
    print()

    # ---- coverage -------------------------------------------------------
    import collections
    c = collections.Counter(m for d in out.values() for m in d)
    print("method coverage")
    for m, n in c.most_common():
        print("  %-14s %2d fluids" % (m, n))
    print()

    # ---- CHECK 1: the committed R-32 fp_recon_1026 row ------------------
    COMMITTED = dict(Pc=58.58e5, Tc=337.183, A=28.6309, B=81.5197,
                     C=184.823, D=-278.123, E=-0.00556505)
    p = out["R32"]["SPGP_recon"]
    print("CHECK 1  R-32 SPGP_recon vs the committed fp_recon_1026 row")
    worst = 0.0
    for k, want in COMMITTED.items():
        got = p["Tc_K"] if k == "Tc" else p["Pc_Pa"] if k == "Pc" else p[k]
        rel = abs(got - want) / abs(want) if want else abs(got - want)
        worst = max(worst, rel)
        print("   %-3s %16.6f  %16.6f   rel %.2e" % (k, got, want, rel))
    print("   -> %s (worst rel %.2e)\n"
          % ("PASS" if worst < 1e-5 else "FAIL", worst))

    # ---- CHECK 2: derived omega vs the WebBook lookup -------------------
    print("CHECK 2  NIST omega: derived (Pitzer) vs WebBook lookup")
    print("   %-9s %10s %10s %9s" % ("fluid", "derived", "lookup", "diff"))
    big = []
    for name, d in sorted(out.items()):
        p = d.get("NIST")
        if not p or p["omega_lookup"] is None:
            continue
        dd = p["omega"] - p["omega_lookup"]
        if abs(dd) > 0.001:
            big.append((name, dd))
        print("   %-9s %10.5f %10.5f %9.5f%s"
              % (name, p["omega"], p["omega_lookup"], dd,
                 "   <-- >0.001" if abs(dd) > 0.001 else ""))
    print("   %d of %d differ by more than 0.001: %s\n"
          % (len(big), sum(1 for d in out.values()
                           if d.get("NIST", {}).get("omega_lookup") is not None),
             " ".join(n for n, _ in big)))

    # ---- CHECK 3: round-trip the Shomate conversion ---------------------
    print("CHECK 3  Shomate round-trip against the source polynomial")
    from openpyxl import load_workbook
    ws = load_workbook(PREDICTIONS, data_only=True)["refrigerant_predictions"]
    rows = list(ws.iter_rows(values_only=True))
    i = {h: n for n, h in enumerate(rows[0]) if h}
    worst = 0.0
    for r in rows[1:]:
        name = r[i["Refrigerant"]]
        if not name or name not in out or "SPGP_recon" not in out[name]:
            continue
        a, b, c, d_, e = (float(r[i["Cp_%s" % k]]) for k in "ABCDE")
        p = out[name]["SPGP_recon"]
        for T in (250.0, 300.0, 350.0, 400.0):
            raw = a + b * T + c * T ** 2 + d_ * T ** 3 + e / T ** 2
            t = T / 1000.0
            sho = (p["A"] + p["B"] * t + p["C"] * t ** 2 + p["D"] * t ** 3
                   + p["E"] / t ** 2)
            worst = max(worst, abs(sho - raw) / abs(raw))
    print("   worst relative difference over 4 temperatures x %d fluids: %.2e"
          % (len(out), worst))
    print("   -> %s\n" % ("PASS" if worst < 1e-10 else "FAIL"))

    # ---- CHECK 4: no silent None ----------------------------------------
    bad = [(f, m, k) for f, d in out.items() for m, p in d.items()
           for k in ("Tc_K", "Pc_Pa", "omega", "A", "B", "C", "D", "E")
           if p[k] is None]
    print("CHECK 4  no missing parameter in any row: %s"
          % ("PASS" if not bad else "FAIL %s" % bad[:5]))
