"""
criteria.py -- the six thermophysical screening criteria, per fluid per duty.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/21/2026

What this does
    Decides which duties a fluid is a candidate for. Replaces the
    normal-boiling-point split, which was a rule of thumb and put eight
    fluids on a duty where their suction is sub-atmospheric.

    Sec. 6.3.2.2, p. 151-152 of the group's screening chapter. _mark is the
    incumbent refrigerant for that application.

        1   Tb           <  T_evap                      absolute
        2   Tc           >  T_cond + 20 K               absolute
        3   Hvap(T_evap) >  0.5 * Hvap_mark(T_evap)     mark-relative
        4   Cp,l(T_avg)  <  2.0 * Cp,l_mark(T_avg)      mark-relative
        5   Pvap(T_evap) >  1.4 bar                     absolute
        6   Pvap(T_cond) <  2.0 * Pvap_mark(T_cond)     mark-relative

    T_avg is the arithmetic mean of T_evap and T_cond.

Basis
    Properties come from each fluid's reference equation in CoolProp, not
    from the GCGP estimates the chapter screened 15 million molecules with.
    These are 32 known fluids, so the reference values exist.
    LIMIT: criteria 3, 4 and 6 are relative to a mark refrigerant. A duty
    with no published incumbent can only be judged on 1, 2 and 5; the rest
    report None, which is never counted as a pass.
Outputs
    evaluate(fluid, duty) -> dict;  matrix() -> every fluid x every duty.
    Nothing written.
Run
    python criteria.py    prints the candidate matrix and the failure counts.
"""
from __future__ import annotations

import warnings

from CoolProp.CoolProp import PropsSI as CP

import fluids as F

warnings.filterwarnings("ignore")

P_SUCTION_MIN_BAR = 1.4        # criterion 5
TC_BUFFER_K = 20.0             # criterion 2
HVAP_FRAC = 0.5                # criterion 3
CPL_FACTOR = 2.0               # criterion 4
PVAP_FACTOR = 2.0              # criterion 6


def _hvap(cpn, T):
    """Latent heat [J/mol] at T."""
    return (CP("Hmolar", "T", T, "Q", 1, cpn)
            - CP("Hmolar", "T", T, "Q", 0, cpn))


def _cpl(cpn, T):
    """Saturated-liquid heat capacity [J/mol/K] at T."""
    return CP("Cpmolar", "T", T, "Q", 0, cpn)


def _pvap(cpn, T):
    """Saturation pressure [Pa] at T."""
    return CP("P", "T", T, "Q", 1, cpn)


def _nbp(cpn):
    """Normal boiling point [K]."""
    return CP("T", "P", 101325.0, "Q", 0, cpn)


# ---------------------------------------------------------- the tiers --
class Helmholtz:
    """The reference: each fluid's own published equation, via CoolProp."""

    name = "Helmholtz"

    def __init__(self, cpn, Tc_K=None):
        self.cpn = cpn
        self.Tc = Tc_K if Tc_K is not None else CP("Tcrit", cpn)

    def nbp(self):
        return _nbp(self.cpn)

    def pvap(self, T):
        return _pvap(self.cpn, T)

    def hvap(self, T):
        return _hvap(self.cpn, T)

    def cpl(self, T):
        return _cpl(self.cpn, T)


class Cubic:
    """Peng-Robinson on one method's constants, via pr_standalone.

    SCREENING A FLUID ON THE NUMBERS A METHOD PREDICTS IS A DIFFERENT
    QUESTION from scoring the cycle it ends up running. The cycle asks what
    a prediction costs in COP; this asks whether the prediction would have
    SELECTED the fluid in the first place. For a screening tool that is
    arguably the first question.

    dT for the heat capacity is a central difference in T at FIXED
    pressure, which is what CoolProp's Cpmolar at Q=0 reports -- not
    dh_sat/dT along the saturation line, which is a different quantity.
    """

    def __init__(self, method, mw_g_mol, label):
        self.m = method
        self.mw = mw_g_mol
        self.name = label
        self.Tc = method.Tc

    def nbp(self):
        return self.m.T_nbp()

    def pvap(self, T):
        return float(self.m.saturation_pressure(T))

    def hvap(self, T):
        P = self.pvap(T)
        return (self.m._h_mass(T, P, "vapor")
                - self.m._h_mass(T, P, "liquid")) * self.mw

    def cpl(self, T, dT=0.5):
        P = self.pvap(T)
        hi = self.m._h_mass(T + dT, P, "liquid")
        lo = self.m._h_mass(T - dT, P, "liquid")
        return (hi - lo) / (2.0 * dT) * self.mw


def evaluate(f: F.Fluid, duty_name: str, source=None, mark_source=None)-> dict:
    """The six criteria for one fluid at one application.

    Every criterion returns True, False or None. None means the property
    could not be evaluated there -- the fluid is above its critical point,
    below its triple point, or the duty has no mark refrigerant. None is
    never counted as a pass.
    """
    d = F.DUTY[duty_name]
    cpn = f.coolprop_name
    # Default is the reference equation, so the committed matrix does not
    # move. A Cubic source screens on a METHOD'S predicted numbers instead.
    src = source or Helmholtz(cpn, f.Tc_K)
    Te = d["T_evap_C"] + 273.15
    Tc = d["T_cond_C"] + 273.15
    Tavg = 0.5 * (Te + Tc)
    mark = d["mark"]

    out = dict(fluid=f.name, duty=duty_name, mark=mark, tier=src.name,
               T_evap_C=d["T_evap_C"], T_cond_C=d["T_cond_C"])

    def safe(fn, *a):
        try:
            return fn(*a)
        except Exception:
            return None

    # --- absolute criteria ------------------------------------------------
    Tb = safe(src.nbp)
    out["Tb_K"] = Tb
    out["c1_boils"] = None if Tb is None else bool(Tb < Te)

    # The CRITICAL TEMPERATURE is the method's own, not the real one. A
    # method that puts Tc below the condenser has predicted the fluid out
    # of the application, and that is the finding.
    out["Tc_K"] = src.Tc
    out["c2_subcritical"] = bool(src.Tc > Tc + TC_BUFFER_K)

    pe = safe(src.pvap, Te) if Te < src.Tc else None
    out["Pvap_evap_bar"] = None if pe is None else pe / 1e5
    out["c5_suction"] = (None if pe is None
                         else bool(pe / 1e5 > P_SUCTION_MIN_BAR))

    # --- mark-relative criteria -------------------------------------------
    pc = safe(src.pvap, Tc) if Tc < src.Tc else None
    out["Pvap_cond_bar"] = None if pc is None else pc / 1e5
    hv = safe(src.hvap, Te) if Te < src.Tc else None
    out["Hvap_evap_Jmol"] = hv
    cl = safe(src.cpl, Tavg) if Tavg < src.Tc else None
    out["Cpl_avg_JmolK"] = cl

    if mark is None:
        out["c3_hvap"] = out["c4_cpl"] = out["c6_pcond"] = None
        out["mark_available"] = False
    else:
        # LIKE FOR LIKE. Criteria 3, 4 and 6 are ratios against an
        # incumbent, so the incumbent is evaluated on the SAME tier. A
        # method's fluid measured against the real R-410A would be half one
        # tier and half another, and the ratio would mean nothing.
        msrc = mark_source or Helmholtz(mark)
        out["mark_available"] = True
        hv_m = safe(msrc.hvap, Te)
        cl_m = safe(msrc.cpl, Tavg)
        pc_m = safe(msrc.pvap, Tc)
        out["c3_hvap"] = (None if (hv is None or hv_m is None)
                          else bool(hv > HVAP_FRAC * hv_m))
        out["c4_cpl"] = (None if (cl is None or cl_m is None)
                         else bool(cl < CPL_FACTOR * cl_m))
        out["c6_pcond"] = (None if (pc is None or pc_m is None)
                           else bool(pc < PVAP_FACTOR * pc_m))

    keys = ["c1_boils", "c2_subcritical", "c3_hvap", "c4_cpl",
            "c5_suction", "c6_pcond"]
    out["n_pass"] = sum(1 for k in keys if out[k] is True)
    out["n_fail"] = sum(1 for k in keys if out[k] is False)
    out["n_unknown"] = sum(1 for k in keys if out[k] is None)
    # A candidate must FAIL nothing. An unevaluated criterion is not a pass,
    # so `candidate` is reported alongside how many were evaluated.
    out["candidate"] = out["n_fail"] == 0
    out["fails"] = ",".join(k for k in keys if out[k] is False)
    return out


def matrix(fl=None):
    """Every fluid against every duty."""
    fl = fl or F.load()
    return [evaluate(f, d) for f in fl.values() for d in F.DUTY]


if __name__ == "__main__":
    import collections

    rows = matrix()
    duties = list(F.DUTY)

    by = collections.defaultdict(dict)
    for r in rows:
        by[r["fluid"]][r["duty"]] = r

    print("CANDIDATE MATRIX  (* = passes all evaluated criteria)")
    print("%-11s %s" % ("fluid", "  ".join("%-6s" % d for d in duties)))
    print("-" * (12 + 8 * len(duties)))
    for fluid, per in by.items():
        cells = []
        for d in duties:
            r = per[d]
            if r["candidate"]:
                cells.append("%-6s" % ("*%d/%d" % (r["n_pass"],
                                                   6 - r["n_unknown"])))
            else:
                cells.append("%-6s" % ("-%d" % r["n_fail"]))
        print("%-11s %s" % (fluid, "  ".join(cells)))

    print()
    for d in duties:
        c = [f for f in by if by[f][d]["candidate"]]
        print("%-6s %2d candidates: %s" % (d, len(c), " ".join(sorted(c))))

    print()
    print("most common failure per duty:")
    for d in duties:
        cnt = collections.Counter()
        for f in by:
            for k in by[f][d]["fails"].split(","):
                if k:
                    cnt[k] += 1
        top = ", ".join("%s x%d" % (k, n) for k, n in cnt.most_common(3))
        print("  %-6s %s" % (d, top or "none"))
