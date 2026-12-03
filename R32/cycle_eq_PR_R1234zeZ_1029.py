"""
cycle_eq_PR_R1234zeZ_1029.py -- R-1234ze(Z) single-stage cycle as an
equation-oriented Pyomo model on IDAES's own Peng-Robinson phase expressions.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 10/29/2026

What this does
    cycle_eq_PR_1015.py retargeted from R-32 to R-1234ze(Z). The model is
    identical -- phase of every state stated explicitly, no vapour-fraction
    variable, all block constraints deactivated, only enth_mol_phase[p] and
    entr_mol_phase[p] used.

        1  evaporator outlet   Vap   T1 = T_e + SH
        2s isentropic outlet   Vap   s_V(T2s, Pc) = s_V(T1, Pe)
        2  compressor outlet   Vap   h_V(T2, Pc) = h1 + (h2s - h1)/eta
        3  condenser outlet    Liq   T3 = T_cond - SC
        4  valve outlet        2-ph  T4 = T_e, h4 = h3 (quality checked after)

    DOF 2 = SH, SC, so IPOPT maximises COP by choosing both.

WHAT CHANGED FROM THE R-32 VERSION, AND WHY IT IS A COPY NOT AN IMPORT
    Three things in the R-32 chain are hardwired to that fluid:
        - cycle_eq_PR_1015.py imports phase_1_..._1001 (the R-32 file)
        - PRProbe lives in vapor_compression_cubic_FPhx_1015.py and imports
          the same R-32 file
        - both spell the component key "R32"
    PRProbe and closed_form are therefore reproduced here against the
    R-1234ze(Z) parameter file and the component key "R1234zeZ". Nothing in
    the R-32 chain is edited, so its verified results still stand.

OPERATING WINDOW -- NOT THE R-32 DUTY
    R-1234ze(Z) boils at +9.7 C against R-32's -51.7 C. At the R-32 duty
    (-29 C evaporator) its suction pressure is 0.169 bar, a working vacuum,
    and the 10/08 chain failed 0/4 there across four solver configurations.
    Fukuda et al. (Int. J. Refrig. 40 (2013) 161) call it a high-temperature
    heat-pump fluid rather than an air-conditioning one.

    So this runs the window identified on 10/08:
        T_evap   30 C
        T_cond   70-100 C
        approach 10 K (Petr & Raabe, Energy 93 (2015) 266)
    That window was chosen by hand, bounded by the NBP and Tc, and is listed
    in R1234zeZ_STATUS_2026-10-08.md as pending sign-off with Tina. Say so
    with any number that comes out of it.

Basis
    P_e, P_c = PR's own Psat at T_e and T_cond (fugacity equality), fixed
    before the solve because the spec fixes both temperatures. Bounds keep
    each state on its side of the dome.
    LIMIT: this is the closed form solved simultaneously -- it must match the
    closed form, and energy closes by construction. The independent checks
    are Carnot, Helmholtz, phase of each state, and 0 < x4 < 1.
Outputs
    build(...) -> model; solve_point(...) -> dict. Nothing written.
Run
    imported by sweep_eq_PR_R1234zeZ_1029.py
"""
import math
import logging
import warnings

from pyomo.environ import (ConcreteModel, Constraint, Expression, Objective,
                           Var, value, maximize, units as pyunits)
from idaes.core import FlowsheetBlock
from idaes.core.solvers import get_solver
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.models.properties.modular_properties.base.generic_property import (
    GenericParameterBlock)
from idaes.models.properties.modular_properties.eos.ceos import Cubic

from phase_1_cubic_eos_validation_refstate_R1234zeZ_1008 import (
    make_config, METHODS, MW)

logging.getLogger("idaes").setLevel(logging.ERROR)
warnings.filterwarnings("ignore")

COMP = "R1234zeZ"
STATES = {"s1": "Vap", "s2s": "Vap", "s2": "Vap", "s3": "Liq"}


class NoBracket(ValueError):
    """An h or s inversion has no solution on the requested branch.

    For the isentropic end point this means s1 < s_g(P_c): the compressor
    discharge lands INSIDE the dome, so the dry-compression cycle being
    specified does not exist at that superheat. It is a real result about
    the fluid and the spec, not a solver failure, and must be reported
    rather than silently replaced by an endpoint.
    """


# ---------------------------------------------------------------- PR probe --
class PRProbe:
    """Evaluates PR expressions on a scratch FTPx block. No solver.

    Same as the R-32 PRProbe in vapor_compression_cubic_FPhx_1015.py, with
    the parameter file and the component key swapped.
    """

    def __init__(self, method):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = GenericParameterBlock(**make_config(METHODS[method]))
        m.fs.sb = m.fs.pp.build_state_block([0], defined_state=True)
        self.b = m.fs.sb[0]
        self.m = m
        self.Tc = METHODS[method]["Tc"]
        self.Pc = METHODS[method]["Pc"]

    def _set(self, T, P):
        b = self.b
        b.temperature.set_value(T); b.pressure.set_value(P)
        b.flow_mol.set_value(1.0); b.mole_frac_comp[COMP].set_value(1.0)
        for ph in ("Liq", "Vap"):
            b.mole_frac_phase_comp[ph, COMP].set_value(1.0)

    def dlnphi(self, T, P):
        self._set(T, P)
        return (math.log(value(Cubic.fug_coeff_phase_comp(self.b, "Liq", COMP)))
                - math.log(value(Cubic.fug_coeff_phase_comp(self.b, "Vap", COMP))))

    def tsat(self, P, lo=220.0, hi=None):
        import numpy as np
        hi = hi or self.Tc - 0.01
        grid = np.linspace(lo, hi, 120)
        vals = [self.dlnphi(T, P) for T in grid]
        a = b = None
        for i in range(len(grid) - 1):
            if vals[i] < 0 and vals[i + 1] > 0:
                a, b = grid[i], grid[i + 1]; break
        if a is None:
            raise ValueError(f"no PR Tsat bracket at P={P:.0f} Pa")
        for _ in range(60):
            mid = 0.5 * (a + b); f = self.dlnphi(mid, P)
            if f < 0: a = mid
            elif f > 0: b = mid
            else: return mid
        return 0.5 * (a + b)

    def psat(self, T, lo=1.0e3, hi=None):
        # dlnphi < 0 -> liquid stable -> P above Psat. Outside the 3-root
        # window both phases take the same root and dlnphi == 0 exactly, so
        # bracket on a scan of NONZERO values first. lo is 1 kPa here, not
        # the R-32 10 kPa: this fluid's Psat at 30 C is about 1.5 bar but
        # the scan has to reach well below any Psat it is asked for.
        import numpy as np
        hi = hi or self.Pc * 0.999
        grid = np.geomspace(lo, hi, 160)
        vals = [self.dlnphi(T, P) for P in grid]
        a = b = None
        for i in range(len(grid) - 1):
            if vals[i] > 0 and vals[i + 1] < 0:
                a, b = grid[i], grid[i + 1]; break
        if a is None:
            raise ValueError(f"no PR Psat bracket at T={T:.2f} K")
        for _ in range(60):
            mid = math.sqrt(a * b); f = self.dlnphi(T, mid)
            if f < 0: b = mid
            elif f > 0: a = mid
            else: return mid
        return math.sqrt(a * b)

    def state(self, T, P, phase=None):
        """(h, s, phase) on the stable root unless phase is forced."""
        if phase is None:
            phase = "Vap" if T > self.tsat(P) else "Liq"
        self._set(T, P)
        return (value(self.b.enth_mol_phase[phase]),
                value(self.b.entr_mol_phase[phase]), phase)

    def T_from(self, prop, target, P, phase, lo, hi):
        """Invert h(T,P) or s(T,P) for T. Raises if [lo, hi] does not bracket.

        10/29/2026: the R-32 original does NOT check f(hi) and silently
        walks to an endpoint when both ends share a sign, returning a
        temperature that solves nothing. That is how the PR/REFPROP row
        came back with a 527 C discharge at T_cond >= 80 C. Here the
        no-bracket case raises NoBracket, which closed_form turns into an
        explicit 'wet compression' result instead of a number.
        """
        idx = 0 if prop == "h" else 1
        f = lambda T: self.state(T, P, phase)[idx] - target
        flo, fhi = f(lo), f(hi)
        if (flo > 0) == (fhi > 0):
            raise NoBracket(
                f"{prop}={target:.4g} is not reached on the {phase} branch at "
                f"P={P / 1e3:.1f} kPa between {lo:.2f} and {hi:.2f} K "
                f"(f_lo={flo:+.4g}, f_hi={fhi:+.4g})")
        for _ in range(80):
            mid = 0.5 * (lo + hi); fm = f(mid)
            if (fm > 0) == (flo > 0): lo, flo = mid, fm
            else: hi = mid
        return 0.5 * (lo + hi)


def closed_form(probe, T_evap_C, T_cond_C, SH, SC, eta):
    """Four state points from the same PR expressions. Reference for the solve."""
    Pe = probe.psat(T_evap_C + 273.15); Pc = probe.psat(T_cond_C + 273.15)
    T1 = T_evap_C + 273.15 + SH
    h1, s1, _ = probe.state(T1, Pe, "Vap")
    T2s = probe.T_from("s", s1, Pc, "Vap", T_cond_C + 273.15, 700.0)
    h2s = probe.state(T2s, Pc, "Vap")[0]
    h2 = h1 + (h2s - h1) / eta
    T2 = probe.T_from("h", h2, Pc, "Vap", T_cond_C + 273.15, 800.0)
    T3 = T_cond_C + 273.15 - SC
    h3 = probe.state(T3, Pc, "Liq")[0]
    return dict(Pe=Pe, Pc=Pc, T1=T1, h1=h1, T2=T2, h2=h2, T3=T3, h3=h3,
                h4=h3, cop=(h1 - h3) / (h2 - h1))


# ------------------------------------------------------------------- cycle --
def build(method="PR", T_cond_C=80.0, T_evap_C=24.5, eta=0.80,
          SH=5.0, SC=2.0, SH_win=(5.0, 10.0), SC_win=(0.0, 5.0)):
    probe = PRProbe(method)
    Te = T_evap_C + 273.15
    Tc = T_cond_C + 273.15
    Pe, Pc = probe.psat(Te), probe.psat(Tc)

    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.pp = GenericParameterBlock(**make_config(METHODS[method]))
    m.fs.sb = m.fs.pp.build_state_block(list(STATES), defined_state=True)

    for k, ph in STATES.items():
        b = m.fs.sb[k]
        # touch the two expressions we use so they are built, then switch off
        # every equation in the block: no flash, no phase split
        b.enth_mol_phase[ph]; b.entr_mol_phase[ph]
        b.deactivate()
        b.flow_mol.fix(1.0); b.mole_frac_comp[COMP].fix(1.0)
        b.mole_frac_phase_comp[ph, COMP].fix(1.0)
        b.log_mole_frac_phase_comp[ph, COMP].fix(0.0)
        b.pressure.fix(Pe if k == "s1" else Pc)
    sb = m.fs.sb
    # h and s as VARIABLES with defining equations, so every state's T sits in
    # an active equation and degrees_of_freedom() counts SH and SC.
    m.fs.h = Var(list(STATES), initialize=0.0, units=pyunits.J / pyunits.mol)
    m.fs.s = Var(["s1", "s2s"], initialize=0.0,
                 units=pyunits.J / pyunits.mol / pyunits.K)
    m.fs.h_def = Constraint(
        list(STATES), rule=lambda fs, k: fs.h[k] == sb[k].enth_mol_phase[STATES[k]])
    m.fs.s_def = Constraint(
        ["s1", "s2s"], rule=lambda fs, k: fs.s[k] == sb[k].entr_mol_phase[STATES[k]])

    # bounds that keep each state on its side of the dome
    sb["s1"].temperature.setlb(Te + SH_win[0]); sb["s1"].temperature.setub(Te + SH_win[1])
    sb["s3"].temperature.setlb(Tc - SC_win[1]); sb["s3"].temperature.setub(Tc - SC_win[0])
    for k in ("s2s", "s2"):
        sb[k].temperature.setlb(Tc + 0.5); sb[k].temperature.setub(700.0)

    m.fs.eta = eta
    m.fs.isentropic = Constraint(expr=m.fs.s["s2s"] == m.fs.s["s1"])
    m.fs.efficiency = Constraint(
        expr=(m.fs.h["s2"] - m.fs.h["s1"]) * eta == m.fs.h["s2s"] - m.fs.h["s1"])
    m.fs.cop = Expression(
        expr=(m.fs.h["s1"] - m.fs.h["s3"]) / (m.fs.h["s2"] - m.fs.h["s1"]))

    # starting point: closed form at the requested SH / SC.
    # R-1234ze(Z) is mildly WET in PR's representation -- s_g RISES with
    # T_cond over this window, so a dry isentropic discharge needs a few K
    # of superheat, and more as the condenser gets hotter (PR/REFPROP needs
    # 5.27 K at T_cond 100 C). At a superheat below that the isentropic end
    # point is inside the dome and there is nothing to seed from, so fall
    # back to the top of the SH window. The SOLVE is unaffected -- it never
    # calls closed_form -- this only moves the starting point.
    try:
        ref = closed_form(probe, T_evap_C, T_cond_C, SH, SC, eta)
        SH_seed = SH
    except NoBracket:
        SH_seed = SH_win[1]
        ref = closed_form(probe, T_evap_C, T_cond_C, SH_seed, SC, eta)
    m.fs.SH_seed = SH_seed
    m.fs.seed_was_wet = SH_seed != SH
    sb["s1"].temperature.set_value(ref["T1"]); sb["s3"].temperature.set_value(ref["T3"])
    sb["s2"].temperature.set_value(ref["T2"])
    s1 = probe.state(ref["T1"], Pe, "Vap")[1]
    sb["s2s"].temperature.set_value(probe.T_from("s", s1, Pc, "Vap", Tc, 700.0))
    for k in STATES:
        m.fs.h[k].set_value(value(sb[k].enth_mol_phase[STATES[k]]))
    for k in ("s1", "s2s"):
        m.fs.s[k].set_value(value(sb[k].entr_mol_phase[STATES[k]]))

    m.fs.Te, m.fs.Tc, m.fs.Pe, m.fs.Pc = Te, Tc, Pe, Pc
    m.fs.dof_free = degrees_of_freedom(m)          # SH, SC free: expect 2
    return m, probe, ref


def solve_point(method, T_cond_C, mode="square", T_evap_C=24.5,
                SH=3.0, SC=8.0, eta=0.80, tee=False):
    m, probe, ref = build(method, T_cond_C, T_evap_C=T_evap_C, eta=eta,
                          SH=SH, SC=SC)
    fs, sb = m.fs, m.fs.sb
    if mode == "square":
        sb["s1"].temperature.fix(fs.Te + SH); sb["s3"].temperature.fix(fs.Tc - SC)
    else:
        fs.obj = Objective(expr=fs.cop, sense=maximize)
    dof = degrees_of_freedom(m)
    res = get_solver("ipopt", options={"max_iter": 500, "tol": 1e-8}).solve(m, tee=tee)
    tc = str(res.solver.termination_condition)

    T = {k: value(sb[k].temperature) for k in STATES}
    h = {k: value(fs.h[k]) for k in STATES}
    SH_act, SC_act = T["s1"] - fs.Te, fs.Tc - T["s3"]
    # check 1: each state really is on the phase we said. P_e and P_c are
    # PR's Psat at T_e and T_cond, so Tsat at each state's P is exactly one
    # of those two.
    Tsat = {"s1": fs.Te, "s2s": fs.Tc, "s2": fs.Tc, "s3": fs.Tc}
    side = {k: ("Vap" if T[k] > Tsat[k] else "Liq") for k in STATES}
    phases_ok = all(side[k] == STATES[k] for k in STATES)
    # check 2: valve outlet is two-phase (0 < x < 1) at T_e
    hL, hV = probe.state(fs.Te, fs.Pe, "Liq")[0], probe.state(fs.Te, fs.Pe, "Vap")[0]
    x4 = (h["s3"] - hL) / (hV - hL)
    # check 3: same SH/SC through the closed form. If the solver's own
    # SH leaves the isentropic end point inside the dome, there is no dry
    # closed form to compare against -- say so rather than inventing one.
    try:
        cf = closed_form(probe, fs.Te - 273.15, fs.Tc - 273.15,
                         SH_act, SC_act, eta)["cop"]
        wet = False
    except NoBracket:
        cf, wet = float("nan"), True
    # check 4: second law for the compressor, s2 >= s1
    s2_ge_s1 = probe.state(T["s2"], fs.Pc, "Vap")[1] >= value(fs.s["s1"]) - 1e-9
    F = 1.0 / MW
    Q_e, W, Q_c = (F * (h["s1"] - h["s3"]), F * (h["s2"] - h["s1"]),
                   F * (h["s3"] - h["s2"]))
    carnot = fs.Te / (fs.Tc - fs.Te)
    cop = value(fs.cop)
    return dict(method=method, T_cond=T_cond_C, T_evap=T_evap_C, mode=mode,
                dof_free=fs.dof_free, dof=dof, term=tc, cop=cop,
                closed_form=cf, diff_pct=100 * (cop - cf) / cf,
                wet_discharge=wet, seed_was_wet=fs.seed_was_wet,
                carnot=carnot, below_carnot=cop < carnot, SH=SH_act, SC=SC_act,
                T2_C=T["s2"] - 273.15, x4=x4,
                phases_ok=phases_ok and 0 < x4 < 1,
                second_law_ok=s2_ge_s1, loop_W=Q_e + W + Q_c,
                Pe_kPa=fs.Pe / 1e3, Pc_kPa=fs.Pc / 1e3)
