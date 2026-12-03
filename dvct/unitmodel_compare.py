"""
unitmodel_compare.py -- the EO cycle against an arc-based unit-model cycle.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 12/02/2026

What this does
    Builds the SAME cycle twice, on the SAME property package, and compares
    them on two numbers:

        COP                  do the two formulations agree?
        energy closure       |Q_evap + W + Q_cond|, which is the defect
                             that retired the arc model in the first place

    Model A, EQUATION-ORIENTED: dvct/cycle.py as the screen runs it. Four
    state blocks, every internal equation deactivated, tied by explicit
    constraints. No arcs, no unit models.

    Model B, UNIT MODELS AND ARCS: Heater -> Compressor -> Heater ->
    PressureChanger, wired with pyomo.network Arcs, mirroring
    ../vapor_compression.py. Built here rather than imported because that
    file is bound to a Helmholtz package and a PLR driver; what is being
    compared is the ARCHITECTURE, so it has to sit on the same
    GenericParameterBlock as Model A or the comparison measures the
    property package instead.

WHY THIS EXISTS, AND WHAT IS ALREADY DECIDED
    CLAUDE.md, 11/29, already rules on this and the ruling has NOT been
    reversed by this file:

        Cubic (PR) COPs from IDAES, arc-based flowsheet (pre-10/29)
            -> DO NOT REPORT
        Cubic (PR) COPs from IDAES, equation-oriented (dvct/cycle.py)
            -> sound

        "Arcs enforced flow, composition, pressure and temperature but not
        enthalpy, so the loop leaked 12-43 % of the evaporator duty."

    Measured there: the EO model closes to 5.8e-11 J/kg, the arc model to
    12-43 % of duty.

    So this file is NOT a validation of the EO model against a trusted
    reference. The arc model is not a trusted reference. It is the
    reverse: it puts a number on the gap, on demand, for anyone who asks
    "you did not use unit models, how do you know it is the same cycle?"

    THE ANSWER THAT DOES NOT NEED THIS FILE is that in the EO model there
    is ONE h variable per state, shared by every expression using it, so

        Q_cond = Q_evap + W   i.e.   (h2-h3) = (h1-h3) + (h2-h1)

    is an algebraic identity. Closure is not a result there, it is
    structural. This file measures what the other architecture does with
    the same physics.

Basis
    SAME EVERYTHING EXCEPT THE WIRING. Both models take
    make_config(f, shomate, crit) -- identical PR parameters, identical
    Shomate coefficients, identical critical constants. Both are given the
    same T_evap, T_cond, SH, SC, eta, and both run SQUARE (specs fixed,
    no objective), because an optimised COP would let the two models land
    on different superheats and the comparison would be meaningless.

    ENERGY SIGN CONVENTION. Q_evap > 0 into the cycle, W > 0 into the
    cycle, Q_cond < 0 out of it, so a closed loop sums to zero. Model A
    has no duties as variables, so they are formed from its h values; this
    is not a second derivation, it is the same identity written out.

    LIMIT: a disagreement here does NOT by itself condemn either model.
    The arc flowsheet is known to be hard to converge on an FTPx cubic
    package -- that is documented in BREADCRUMB_07-20.md. A failure to
    solve Model B is reported as a failure to solve, never as agreement
    and never as a defect in Model A.
Outputs
    data/unitmodel_compare.csv
Run
    python unitmodel_compare.py                  R32 on its own duty
    python unitmodel_compare.py R32 R134a        named fluids
"""
from __future__ import annotations

import csv
import logging
import os
import sys
import warnings

from pyomo.environ import (ConcreteModel, Constraint, TransformationFactory,
                           value)
from pyomo.network import Arc

from idaes.core import FlowsheetBlock
from idaes.core.solvers import get_solver
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.models.properties.modular_properties.base.generic_property import (
    GenericParameterBlock)
from idaes.models.unit_models import Compressor, Heater, PressureChanger
from idaes.models.unit_models.pressure_changer import ThermodynamicAssumption

import cycle as C
import fluids as F
from props import PRProbe, make_config, NoBracket

logging.getLogger("idaes").setLevel(logging.ERROR)
logging.getLogger("pyomo").setLevel(logging.CRITICAL)
warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "unitmodel_compare.csv")


# ---------------------------------------------------------------- A ------
def run_eo(f, Te_C, Tc_C, SH, SC, eta):
    """Model A. The screen's own cycle, called exactly as run_screen calls it.

    THE CLOSURE IS NOT RECOMPUTED HERE. cycle.solve_point already returns
    it as `loop_W` = Q_evap + W + Q_cond in J/kg (cycle.py:417), which is
    the number CLAUDE.md quotes as 5.8e-11. Deriving it a second time from
    the state enthalpies would be a different arithmetic path presented as
    a check, which is not a check.
    """
    r = C.solve_point(f, Te_C, Tc_C, mode="square", eta=eta, SH=SH, SC=SC)
    if not r.get("ok"):
        return dict(ok=False, term=r.get("term"), reason=r.get("reason", ""))
    lw = r.get("loop_W")
    # Evaporator duty in J/kg, for expressing the closure as a fraction of
    # it. cycle.py scales by F = 1 / MW_kg_mol, so this matches loop_W.
    q_evap = None
    if r.get("cop") is not None and r.get("cop") != 0:
        pass    # duties are not returned individually; see q_evap below
    return dict(ok=True, term=r.get("term"), cop=r.get("cop"),
                dof=r.get("dof"),
                closure=(abs(lw) if lw is not None else None),
                q_evap=q_evap, units="J/kg")


# ---------------------------------------------------------------- B ------
def build_unit_model(f, Te_C, Tc_C, SH, SC, eta, Pe, Pc):
    """Model B. Heater -> Compressor -> Heater -> PressureChanger, on arcs.

    Mirrors ../vapor_compression.py's topology. Specs are fixed to match
    Model A's square mode exactly: evaporator outlet at Te+SH, condenser
    outlet at Tc-SC, the two pressures, unit molar flow, pure component.
    """
    Te, Tc = Te_C + 273.15, Tc_C + 273.15
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.pp = GenericParameterBlock(**make_config(f))

    m.fs.evaporator = Heater(property_package=m.fs.pp)
    m.fs.compressor = Compressor(property_package=m.fs.pp)
    m.fs.condenser = Heater(property_package=m.fs.pp)
    m.fs.valve = PressureChanger(
        property_package=m.fs.pp,
        thermodynamic_assumption=ThermodynamicAssumption.adiabatic,
        compressor=False)

    m.fs.a1 = Arc(source=m.fs.evaporator.outlet,
                  destination=m.fs.compressor.inlet)
    m.fs.a2 = Arc(source=m.fs.compressor.outlet,
                  destination=m.fs.condenser.inlet)
    m.fs.a3 = Arc(source=m.fs.condenser.outlet, destination=m.fs.valve.inlet)
    m.fs.a4 = Arc(source=m.fs.valve.outlet,
                  destination=m.fs.evaporator.inlet)
    TransformationFactory("network.expand_arcs").apply_to(m)

    # Closed loop: one flow equality is redundant and must come out, exactly
    # as ../vapor_compression.py does it.
    for nm in ("fs.a1_expanded", "fs.a1_expanded_flow_mol_equality"):
        blk = m.find_component(nm)
        if blk is not None:
            for cname in ("flow_mol_equality", "flow_mass_equality"):
                con = blk.find_component(cname) if hasattr(
                    blk, "find_component") else None
                if con is not None:
                    con.deactivate()
            break

    e_out = m.fs.evaporator.control_volume.properties_out[0]
    c_out = m.fs.condenser.control_volume.properties_out[0]

    # SPEC COUNT. The first attempt fixed three quantities the arcs already
    # determine and came back DOF = -3:
    #   compressor outlet P -- Heater has no deltaP, so the condenser outlet
    #                          pressure already sets it back through arc a2
    #   valve outlet P      -- same, through a4 from the evaporator inlet
    #   mole_frac_comp      -- one component, so the sum-to-one constraint
    #                          in the state block already pins it at 1
    # Each pressure is therefore fixed in exactly ONE place and allowed to
    # propagate. Keep it that way.
    e_out.temperature.fix(Te + SH)        # the SH spec
    e_out.pressure.fix(Pe)                # low side, fixed once
    c_out.temperature.fix(Tc - SC)        # the SC spec
    c_out.pressure.fix(Pc)                # high side, fixed once
    m.fs.compressor.efficiency_isentropic.fix(eta)
    m.fs.valve.control_volume.properties_in[0].flow_mol.fix(1.0)
    return m


def run_units(f, Te_C, Tc_C, SH, SC, eta, Pe, Pc, tol=1e-6, max_iter=300):
    """Solve Model B and report COP and closure, or why it did not solve."""
    try:
        m = build_unit_model(f, Te_C, Tc_C, SH, SC, eta, Pe, Pc)
    except Exception as e:
        return dict(ok=False, term="build_error", reason=str(e)[:180])
    dof = degrees_of_freedom(m)
    if dof != 0:
        # Do NOT hand a non-square system to IPOPT and report the result as
        # if it meant something. Negative is over-specified, positive is
        # under-specified; either way the spec list here is wrong, and that
        # is a defect in THIS file, not in the arc architecture.
        return dict(ok=False, term="bad_dof", dof=dof,
                    reason=("over-specified by %d; the spec list in "
                            "build_unit_model is wrong" % -dof) if dof < 0
                    else ("under-specified by %d; %d more spec(s) needed"
                          % (dof, dof)))
    try:
        res = get_solver("ipopt", options={"tol": tol,
                                           "max_iter": max_iter}).solve(m)
        term = str(res.solver.termination_condition)
    except Exception as e:
        return dict(ok=False, term="solver_error", dof=dof,
                    reason=str(e)[:180])
    if term != "optimal":
        return dict(ok=False, term=term, dof=dof,
                    reason="did not converge")
    # Duties come back in W. flow_mol is fixed at 1 mol/s, so the mass flow
    # is MW_kg_mol kg/s and dividing by it puts these in J/kg -- the SAME
    # units as Model A's loop_W. Without this the two closures are not
    # comparable and the whole table is meaningless.
    mw = f.MW_kg_mol
    q_evap = value(m.fs.evaporator.heat_duty[0]) / mw
    w_comp = value(m.fs.compressor.work_mechanical[0]) / mw
    q_cond = value(m.fs.condenser.heat_duty[0]) / mw
    return dict(ok=True, term=term, dof=dof,
                q_evap=q_evap, w_comp=w_comp, q_cond=q_cond,
                closure=abs(q_evap + w_comp + q_cond),
                cop=(q_evap / w_comp) if w_comp else None, units="J/kg")


# -------------------------------------------------------------- main -----
def one(f, Te_C, Tc_C, SH, SC, eta, rows):
    print("\n%s   T_evap %.2f C   T_cond %.2f C   SH %.1f   SC %.1f   eta %.2f"
          % (f.name, Te_C, Tc_C, SH, SC, eta))
    try:
        probe = PRProbe(f)
        Pe = probe.psat(Te_C + 273.15)
        Pc = probe.psat(Tc_C + 273.15)
    except NoBracket as e:
        print("   no saturation bracket: %s" % e)
        rows.append([f.name, Te_C, Tc_C, "no_bracket", "", "", "", "", ""])
        return
    print("   Pe %.1f Pa   Pc %.1f Pa   (both models get these)" % (Pe, Pc))

    a = run_eo(f, Te_C, Tc_C, SH, SC, eta)
    b = run_units(f, Te_C, Tc_C, SH, SC, eta, Pe, Pc)

    print("   %-28s %-10s %12s %14s %10s"
          % ("model", "term", "COP", "closure J/mol", "DOF"))
    for nm, r in (("A  equation-oriented", a), ("B  unit models + arcs", b)):
        print("   %-28s %-10s %12s %14s %10s"
              % (nm, str(r.get("term"))[:10],
                 ("%.6f" % r["cop"]) if r.get("cop") is not None else "-",
                 ("%.3e" % r["closure"]) if r.get("closure") is not None
                 else "-",
                 r.get("dof", "-")))
        if not r.get("ok"):
            print("        -> %s" % r.get("reason", ""))

    if a.get("cop") is not None and b.get("cop") is not None:
        d = 100.0 * (b["cop"] - a["cop"]) / a["cop"]
        print("   COP difference  B vs A  %+.4f %%" % d)
        if a.get("closure") is not None and b.get("closure") is not None:
            # Both closures are J/kg: A from loop_W, B divided by MW above.
            qe = b.get("q_evap")
            if qe:
                print("   closure as %% of B's evaporator duty:"
                      "  A %.3e %%   B %.3e %%"
                      % (100.0 * a["closure"] / abs(qe),
                         100.0 * b["closure"] / abs(qe)))
            print("   CLAUDE.md 11/29 recorded A at 5.8e-11 J/kg and the arc")
            print("   model at 12-43 %% of duty. Compare against that.")
    else:
        print("   NO COMPARISON: at least one model did not produce a COP.")
        print("   A failure of B is a failure of B. It is not evidence")
        print("   about A, and it is not agreement.")

    rows.append([f.name, Te_C, Tc_C,
                 a.get("term"), a.get("cop"), a.get("closure"),
                 b.get("term"), b.get("cop"), b.get("closure")])


def main(only=None):
    fl = F.load()
    names = only or ["R32"]
    rows = []
    for n in names:
        if n not in fl:
            print("not in the fluid table: %s" % n)
            continue
        f = fl[n]
        d = F.DUTY[f.duty_group]
        one(f, d["T_evap_C"], d["T_cond_C"],
            d["SH_win"][0], d["SC_win"][1], d["eta"], rows)

    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["fluid", "T_evap_C", "T_cond_C",
                    "A_term", "A_cop", "A_closure",
                    "B_term", "B_cop", "B_closure"])
        w.writerows(rows)
    print("\nwrote %s" % OUT)
    print("Model B is NOT a reference. CLAUDE.md 11/29 rules arc-based PR")
    print("COPs unreportable; this file quantifies that, it does not")
    print("overturn it.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:] or None))
