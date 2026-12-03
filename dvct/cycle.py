"""
cycle.py -- single-stage cycle as an equation-oriented Pyomo model on IDAES's
Peng-Robinson phase expressions, for any screened fluid.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/20/2026

What this does
    Replaces cycle_eq_PR_1015.py, cycle_eq_PR_R1234zeZ_1029.py and
    cycle_eq_PR_R134a_1105.py, which were the same model three times with the
    component key, the parameter import and the duty hardcoded.

        1   evaporator outlet   Vap   T1 = T_evap + SH
        2s  isentropic outlet   Vap   s_V(T2s, Pc) = s_V(T1, Pe)
        2   compressor outlet   Vap   h_V(T2, Pc) = h1 + (h2s - h1)/eta
        3   condenser outlet    Liq   T3 = T_cond - SC
        4   valve outlet        2-ph  h4 = h3, eliminated analytically;
                                      quality checked after the solve

    Eight active equations (4 h_def, 2 s_def, isentropic, efficiency) against
    ten unknowns (4 T, 4 h, 2 s). DOF 2 = SH and SC.

Basis
    Flow is fixed at 1 mol/s everywhere in a single loop, so the mass balance
    holds by construction and no equation imposes it. Energy closure
    Q_cond = Q_evap + W is an identity in h and is likewise not imposed --
    that is the reason for no unit models and no arcs, since arcs dropped the
    energy balance and the COP curve zigzagged.

    h and s must be Var with defining Constraints. As Expressions, T3 appears
    only in the objective and DOF reads 1.

    Every block constraint is deactivated: no flash, no bubble/dew, no phase
    equilibrium. Each state is told its phase and the corresponding root of
    the cubic is evaluated directly.
    LIMIT: the vapour root does not vanish when vapour stops being stable, so
    a state driven across saturation returns a plausible wrong number. Three
    things prevent it -- the temperature bounds below, the phases_ok check
    after the solve, and SH_win[0] and SC_win[0] being greater than zero. A
    zero lower bound removes the first guard, which is how the R-1234ze(Z)
    SC = 0 case reached the saturation line.
Outputs
    build(...) -> (model, probe, ref);  solve_point(...) -> dict.
    Nothing written.
Run
    imported by run_screen.py and validate.py
"""
from __future__ import annotations

import logging
import warnings

import numpy as np

from pyomo.environ import (ConcreteModel, Constraint, Expression, Objective,
                           Var, value, maximize, units as pyunits)
from idaes.core import FlowsheetBlock
from idaes.core.solvers import get_solver
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.models.properties.modular_properties.base.generic_property import (
    GenericParameterBlock)

from props import PRProbe, make_config, NoBracket

logging.getLogger("idaes").setLevel(logging.ERROR)
warnings.filterwarnings("ignore")

STATES = {"s1": "Vap", "s2s": "Vap", "s2": "Vap", "s3": "Liq"}


def closed_form(probe, T_evap_C, T_cond_C, SH, SC, eta):
    """The four state points from the same PR expressions, without a solver.

    Seeds the model, and afterwards checks that the solver found the same
    cycle. Raises NoBracket when the isentropic end point falls inside the
    dome.
    """
    Te, Tc = T_evap_C + 273.15, T_cond_C + 273.15
    Pe, Pc = probe.psat(Te), probe.psat(Tc)
    T1 = Te + SH
    h1, s1, _ = probe.state(T1, Pe, "Vap")
    T2s = probe.T_from("s", s1, Pc, "Vap", Tc, 700.0)
    h2s = probe.state(T2s, Pc, "Vap")[0]
    h2 = h1 + (h2s - h1) / eta
    T2 = probe.T_from("h", h2, Pc, "Vap", Tc, 800.0)
    T3 = Tc - SC
    h3 = probe.state(T3, Pc, "Liq")[0]
    return dict(Pe=Pe, Pc=Pc, T1=T1, h1=h1, T2s=T2s, T2=T2, h2=h2, T3=T3,
                h3=h3, h4=h3, cop=(h1 - h3) / (h2 - h1))


def min_dry_SH(probe, T_evap_C, T_cond_C, hi=80.0, tol=0.01):
    """Least superheat [K] keeping the isentropic discharge out of the dome.

    A wet fluid has s_g rising with temperature, so compressing saturated
    vapour from the evaporator lands inside the dome at the condenser; dry
    compression needs s1 >= s_g(Pc).

    This was a hand-made table on 11/05 -- 2.99 / 4.38 / 5.33 K for PR at
    T_cond 70 / 85 / 100, one row at a time for one fluid. Across 32 fluids
    nine of them (R113, R114, R218, RC318, R236fa, R1336mzz(E), R1336mzz(Z),
    R1224yd(Z), R1233zd(E)) need more than the duty's own SH window allows,
    so it is computed instead.

    Returns 0.0 for a dry fluid. Raises NoBracket if hi kelvin is not enough.
    """
    Te, Tc = T_evap_C + 273.15, T_cond_C + 273.15
    Pe, Pc = probe.psat(Te), probe.psat(Tc)
    s_g_cond = probe.state(Tc, Pc, "Vap")[1]

    def dry(SH):
        return probe.state(Te + SH, Pe, "Vap")[1] >= s_g_cond

    if dry(0.0):
        return 0.0
    if not dry(hi):
        raise NoBracket(
            "even %.0f K of superheat leaves the discharge inside the dome "
            "(s_g at T_cond = %.4f J/mol/K)" % (hi, s_g_cond))
    lo = 0.0
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if dry(mid):
            hi = mid
        else:
            lo = mid
    return hi


def build(f, T_evap_C, T_cond_C, eta=0.80, SH=None, SC=None,
          SH_win=None, SC_win=None, shomate=None, crit=None, probe=None):
    """Assemble the model for one fluid at one duty point."""
    SH_win = SH_win or f.duty["SH_win"]
    SC_win = SC_win or f.sc_window(T_cond_C)
    SH = SH_win[0] if SH is None else SH
    SC = SC_win[1] if SC is None else SC

    probe = probe or PRProbe(f, shomate, crit)
    Te, Tc = T_evap_C + 273.15, T_cond_C + 273.15
    Pe, Pc = probe.psat(Te), probe.psat(Tc)

    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.pp = GenericParameterBlock(**make_config(f, shomate, crit))
    m.fs.sb = m.fs.pp.build_state_block(list(STATES), defined_state=True)

    for k, ph in STATES.items():
        b = m.fs.sb[k]
        # touch the two expressions we use so they are built, then switch off
        # every equation in the block
        b.enth_mol_phase[ph]
        b.entr_mol_phase[ph]
        b.deactivate()
        b.flow_mol.fix(1.0)
        b.mole_frac_comp[f.name].fix(1.0)
        b.mole_frac_phase_comp[ph, f.name].fix(1.0)
        b.log_mole_frac_phase_comp[ph, f.name].fix(0.0)
        b.pressure.fix(Pe if k == "s1" else Pc)
    sb = m.fs.sb

    m.fs.h = Var(list(STATES), initialize=0.0, units=pyunits.J / pyunits.mol)
    m.fs.s = Var(["s1", "s2s"], initialize=0.0,
                 units=pyunits.J / pyunits.mol / pyunits.K)
    m.fs.h_def = Constraint(
        list(STATES),
        rule=lambda fs, k: fs.h[k] == sb[k].enth_mol_phase[STATES[k]])
    m.fs.s_def = Constraint(
        ["s1", "s2s"],
        rule=lambda fs, k: fs.s[k] == sb[k].entr_mol_phase[STATES[k]])

    # bounds that keep each state on its side of the dome
    sb["s1"].temperature.setlb(Te + SH_win[0])
    sb["s1"].temperature.setub(Te + SH_win[1])
    sb["s3"].temperature.setlb(Tc - SC_win[1])
    sb["s3"].temperature.setub(Tc - SC_win[0])
    for k in ("s2s", "s2"):
        sb[k].temperature.setlb(Tc + 0.5)
        sb[k].temperature.setub(700.0)

    m.fs.eta = eta
    m.fs.isentropic = Constraint(expr=m.fs.s["s2s"] == m.fs.s["s1"])
    m.fs.efficiency = Constraint(
        expr=(m.fs.h["s2"] - m.fs.h["s1"]) * eta == m.fs.h["s2s"] - m.fs.h["s1"])
    m.fs.cop = Expression(
        expr=(m.fs.h["s1"] - m.fs.h["s3"]) / (m.fs.h["s2"] - m.fs.h["s1"]))

    # Seed from the closed form. For a wet fluid the isentropic end point can
    # be inside the dome at the requested SH, leaving nothing to seed from;
    # fall back to the top of the window. The solve never calls closed_form,
    # so only the starting point moves.
    try:
        ref = closed_form(probe, T_evap_C, T_cond_C, SH, SC, eta)
        SH_seed = SH
    except NoBracket:
        SH_seed = SH_win[1]
        ref = closed_form(probe, T_evap_C, T_cond_C, SH_seed, SC, eta)
    m.fs.SH_seed = SH_seed
    m.fs.seed_was_wet = SH_seed != SH

    sb["s1"].temperature.set_value(ref["T1"])
    sb["s3"].temperature.set_value(ref["T3"])
    sb["s2"].temperature.set_value(ref["T2"])
    sb["s2s"].temperature.set_value(ref["T2s"])
    for k in STATES:
        m.fs.h[k].set_value(value(sb[k].enth_mol_phase[STATES[k]]))
    for k in ("s1", "s2s"):
        m.fs.s[k].set_value(value(sb[k].entr_mol_phase[STATES[k]]))

    m.fs.Te, m.fs.Tc, m.fs.Pe, m.fs.Pc = Te, Tc, Pe, Pc
    m.fs.SH_win, m.fs.SC_win = SH_win, SC_win
    m.fs.dof_free = degrees_of_freedom(m)        # SH, SC free: expect 2
    return m, probe, ref


TIMING_COLS = ("ipopt_wall_s", "ipopt_solver_s", "ipopt_cpu_s",
               "ipopt_nlp_s", "ipopt_iters")


def _no_timing():
    return {k: float("nan") if k != "ipopt_iters" else -1
            for k in TIMING_COLS}


# IPOPT 3.11-3.13 print the first two; 3.14 collapses them into the third.
_PAT = {
    "ipopt_cpu_s": r"Total CPU secs in IPOPT \(w/o function evaluations\)\s*=\s*([\d.eE+-]+)",
    "ipopt_nlp_s": r"Total CPU secs in NLP function evaluations\s*=\s*([\d.eE+-]+)",
    "ipopt_iters": r"Number of Iterations\.*:\s*(\d+)",
}
_PAT_314 = r"Total seconds in IPOPT\s*=\s*([\d.eE+-]+)"


def _solve_timed(m, max_iter, tol, tee, log_path=None, tag=""):
    """One IPOPT call, fully timed. Returns (results, timing dict).

    Shilpa, 11/29: log IPOPT computational times, ALL of them. There is
    exactly one IPOPT call per cycle point, so every point is one row.

        ipopt_wall_s    around the call -- includes Pyomo writing the .nl
                        file and reading the solution back, which is the
                        honest cost and usually dominates
        ipopt_solver_s  what Pyomo reports for the solver itself
        ipopt_cpu_s     IPOPT's own, excluding function evaluations
        ipopt_nlp_s     IPOPT's own, function evaluations only
        ipopt_iters     iteration count

    The last three come from IPOPT's log, which is the only place it
    publishes them, so the solve writes one to a scratch file and parses it.
    """
    import os
    import re
    import tempfile
    import time

    fd, log = tempfile.mkstemp(suffix=".ipopt.log")
    os.close(fd)
    keep = log_path is not None
    t0 = time.perf_counter()
    try:
        res = get_solver("ipopt", options={"max_iter": max_iter,
                                           "tol": tol}).solve(
            m, tee=tee, logfile=log)
    finally:
        wall = time.perf_counter() - t0

    out = _no_timing()
    out["ipopt_wall_s"] = wall
    try:
        out["ipopt_solver_s"] = float(res.solver.time)
    except (AttributeError, TypeError, ValueError):
        pass
    try:
        with open(log) as fh:
            txt = fh.read()
        for k, pat in _PAT.items():
            hit = re.findall(pat, txt)
            if hit:
                out[k] = int(hit[-1]) if k == "ipopt_iters" else float(hit[-1])
        if np.isnan(out["ipopt_cpu_s"]):
            hit = re.findall(_PAT_314, txt)
            if hit:
                out["ipopt_cpu_s"] = float(hit[-1])
    except OSError:
        pass
    finally:
        if keep:
            # Every IPOPT log is kept, so the cycle data can be checked
            # against the solver's own account of each solve rather than
            # against our summary of it. (Shilpa, 11/29.)
            try:
                with open(log) as src, open(log_path, "a") as dst:
                    dst.write("\n===== %s =====\n" % tag)
                    dst.write(src.read())
            except OSError:
                pass
        try:
            os.remove(log)
        except OSError:
            pass
    return res, out


def solve_point(f, T_evap_C, T_cond_C, mode="square", eta=0.80,
                SH=None, SC=None, SH_win=None, SC_win=None,
                shomate=None, crit=None, probe=None, tee=False,
                max_iter=500, tol=1e-8, log_path=None):
    """Solve one point. Returns a result dict; never raises on a bad solve.

    mode "square"   SH and SC fixed, DOF 0. Used for the regression.
    mode "optimize" SH and SC free inside their windows, COP maximised.
    """
    SH_win = SH_win or f.duty["SH_win"]
    SC_win = SC_win or f.sc_window(T_cond_C)
    SH = SH_win[0] if SH is None else SH
    SC = SC_win[1] if SC is None else SC

    base = dict(fluid=f.name, duty_group=f.duty_group, mode=mode,
                T_evap=T_evap_C, T_cond=T_cond_C, eta=eta,
                SH_req=SH, SC_req=SC,
                SH_win_lo=SH_win[0], SH_win_hi=SH_win[1],
                SC_win_lo=SC_win[0], SC_win_hi=SC_win[1])

    # PHYSICS BEFORE NUMERICS. A solver asked to find something that does
    # not exist fails messily -- infeasible, or wandering to max_iter --
    # and that looks exactly like a conditioning problem. Separating the
    # two matters: a method must be charged for predicting a fluid out of
    # existence, and NEVER for our solver having a bad day.
    Tc_m = crit[0] if crit else f.Tc_K
    for label, T in (("T_cond", T_cond_C), ("T_evap", T_evap_C)):
        if T + 273.15 >= Tc_m:
            return dict(base, ok=False, term="no_cycle", **_no_timing(),
                        reason="%s %.2f C is at or above the method's Tc "
                               "%.2f C -- no saturation state, so there is "
                               "no cycle to find" % (label, T, Tc_m - 273.15))
    try:
        m, probe, ref = build(f, T_evap_C, T_cond_C, eta=eta, SH=SH, SC=SC,
                              SH_win=SH_win, SC_win=SC_win,
                              shomate=shomate, crit=crit, probe=probe)
    except NoBracket as e:
        # No Psat bracket, or no dry suction state. Physics, not numerics:
        # build() never calls a solver.
        return dict(base, ok=False, term="no_cycle",
                    reason=str(e)[:200], **_no_timing())
    except ValueError as e:
        return dict(base, ok=False, term="build_error",
                    reason=str(e)[:200], **_no_timing())

    fs, sb = m.fs, m.fs.sb
    if mode == "square":
        sb["s1"].temperature.fix(fs.Te + SH)
        sb["s3"].temperature.fix(fs.Tc - SC)
    else:
        fs.obj = Objective(expr=fs.cop, sense=maximize)
    dof = degrees_of_freedom(m)

    try:
        res, timing = _solve_timed(
            m, max_iter, tol, tee, log_path=log_path,
            tag="%s  T_evap %.2f C  T_cond %.2f C  mode %s"
                % (f.name, T_evap_C, T_cond_C, mode))
        term = str(res.solver.termination_condition)
    except Exception as e:
        return dict(base, ok=False, term="solver_error", reason=str(e)[:200],
                    **_no_timing())

    base.update(timing)
    if term != "optimal":
        # A point that burns 500 iterations and then fails is a cost worth
        # seeing, so the timings go out on the failures too.
        return dict(base, ok=False, term=term, dof=dof, reason="")

    T = {k: value(sb[k].temperature) for k in STATES}
    h = {k: value(fs.h[k]) for k in STATES}
    SH_act, SC_act = T["s1"] - fs.Te, fs.Tc - T["s3"]

    # Pe and Pc are PR's Psat at Te and Tc, so Tsat at each state's pressure
    # is exactly one of those two.
    Tsat = {"s1": fs.Te, "s2s": fs.Tc, "s2": fs.Tc, "s3": fs.Tc}
    phases_ok = all(("Vap" if T[k] > Tsat[k] else "Liq") == STATES[k]
                    for k in STATES)

    hL = probe.state(fs.Te, fs.Pe, "Liq")[0]
    hV = probe.state(fs.Te, fs.Pe, "Vap")[0]
    x4 = (h["s3"] - hL) / (hV - hL)

    try:
        cf = closed_form(probe, T_evap_C, T_cond_C, SH_act, SC_act, eta)["cop"]
        wet = False
    except NoBracket:
        cf, wet = float("nan"), True

    s2 = probe.state(T["s2"], fs.Pc, "Vap")[1]
    second_law_ok = s2 >= value(fs.s["s1"]) - 1e-9

    cop = value(fs.cop)
    carnot = fs.Te / (fs.Tc - fs.Te)
    F = 1.0 / f.MW_kg_mol
    Q_e, W, Q_c = (F * (h["s1"] - h["s3"]), F * (h["s2"] - h["s1"]),
                   F * (h["s3"] - h["s2"]))

    return dict(
        base, ok=True, term=term, dof_free=fs.dof_free, dof=dof,
        cop=cop, closed_form=cf,
        diff_pct=(float("nan") if wet else 100 * (cop - cf) / cf),
        carnot=carnot, below_carnot=cop < carnot,
        SH=SH_act, SC=SC_act, x4=x4, T2_C=T["s2"] - 273.15,
        T1_C=T["s1"] - 273.15, T3_C=T["s3"] - 273.15,
        # Coldest and hottest states the cycle actually reaches, so
        # run_screen can record whether cp0 was evaluated inside the range
        # its source covers. The evaporator is the floor (s4 leaves the
        # valve at Te) and the compressor discharge is the ceiling.
        T_min_K=fs.Te, T_max_K=T["s2"],
        Pe_kPa=fs.Pe / 1e3, Pc_kPa=fs.Pc / 1e3, ratio=fs.Pc / fs.Pe,
        phases_ok=phases_ok, x4_ok=0.0 < x4 < 1.0,
        wet_discharge=wet, seed_was_wet=fs.seed_was_wet,
        second_law_ok=second_law_ok, loop_W=Q_e + W + Q_c,
        # loop_W is the check the arc-based flowsheet failed in October:
        # Q_evap + W_comp + Q_cond must be zero. In this formulation it is an
        # algebraic identity in the shared h variables, so it closes to
        # round-off -- but it is asserted rather than assumed.
        checks_ok=bool(phases_ok and 0.0 < x4 < 1.0 and second_law_ok
                       and cop < carnot and abs(Q_e + W + Q_c) < 1.0e-6),
        reason="")
