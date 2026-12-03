"""
props.py -- one IDAES Peng-Robinson property package for any screened fluid,
and the probe that evaluates its expressions without a solver.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/20/2026

What this does
    Replaces the per-fluid phase_1_cubic_eos_validation_refstate_*.py files,
    which hardwired the component key, molar mass, Antoine coefficients and
    the state bounds. All four now come from the Fluid.

    make_config takes optional shomate= and crit= overrides, which is how an
    alternative Cp0 method (SPGP, GCGP, a narrower refit) is substituted
    without editing the fluid table.

Basis
    The config declares phases_in_equilibrium and a pressure_sat_comp method
    because GenericParameterBlock needs them to build. The cycle then
    deactivates every block constraint, so no flash is solved and Antoine is
    never evaluated inside the model. Pe and Pc come from PRProbe.psat --
    PR's own fugacity equality, the same equation of state the cycle uses.
    Antoine therefore only has to initialise, which is why a 0.5 % fit is
    enough.
Outputs
    make_config(f) -> dict;  PRProbe(f) -> probe. Nothing written.
Run
    imported by cycle.py
"""
from __future__ import annotations

import logging
import math
import warnings

import numpy as np
from pyomo.environ import ConcreteModel, value, units as pyunits
from idaes.core import FlowsheetBlock, Component, LiquidPhase, VaporPhase
from idaes.models.properties.modular_properties.base.generic_property import (
    GenericParameterBlock)
from idaes.models.properties.modular_properties.eos.ceos import Cubic, CubicType
from idaes.models.properties.modular_properties.pure import NIST
from idaes.models.properties.modular_properties.phase_equil import SmoothVLE
from idaes.models.properties.modular_properties.phase_equil.bubble_dew import (
    LogBubbleDew)
from idaes.models.properties.modular_properties.phase_equil.forms import (
    log_fugacity)
from idaes.models.properties.modular_properties.state_definitions import FTPx

logging.getLogger("idaes").setLevel(logging.ERROR)
warnings.filterwarnings("ignore")


class NoBracket(ValueError):
    """An h or s inversion has no solution on the requested branch.

    For the isentropic end point this means s1 < s_g(Pc): the discharge
    lands inside the dome, so the dry-compression cycle being specified does
    not exist at that superheat. A real result about the fluid and the spec,
    not a solver failure, and it must be reported rather than replaced by an
    endpoint.
    """


def make_config(f, shomate=None, crit=None):
    """Generic Property Package config for one Fluid."""
    A, B, C, D, E = shomate if shomate else (f.A, f.B, f.C, f.D, f.E)
    if A is None:
        raise ValueError(
            "%s has no Shomate coefficients (fit error %.4f %% exceeds the "
            "0.05 %% gate). Pass shomate=(A,B,C,D,E) explicitly."
            % (f.name, f.fit_max_err_pct or float("nan")))
    if not f.has_antoine:
        raise ValueError("%s has no Antoine fit (Tc below its duty)" % f.name)
    Tc, Pc, omega = crit if crit else (f.Tc_K, f.Pc_Pa, f.omega)
    k = f.name

    # The per-fluid files hardcoded (220, 320, 470) K, which is meaningless
    # for R-11 (Tc 471 K) or R-116 (Tc 293 K). Lower bound is the fluid's own
    # validity limit; the upper one is generous because the cycle bounds the
    # discharge separately.
    T_lo = max(f.Tmin_K, f.Ttriple_K) + 1.0
    T_hi = 700.0
    T_mid = min(max(0.5 * (T_lo + Tc), T_lo + 10.0), T_hi - 10.0)

    return {
        "components": {
            k: {
                "type": Component,
                "cp_mol_ig_comp": NIST,       # Shomate ideal-gas Cp
                "enth_mol_ig_comp": NIST,
                "entr_mol_ig_comp": NIST,
                "pressure_sat_comp": NIST,    # Antoine, initialisation only
                "phase_equilibrium_form": {("Vap", "Liq"): log_fugacity},
                "parameter_data": {
                    "mw": (f.MW_kg_mol, pyunits.kg / pyunits.mol),
                    "pressure_crit": (Pc, pyunits.Pa),
                    "temperature_crit": (Tc, pyunits.K),
                    "omega": omega,
                    "cp_mol_ig_comp_coeff": {
                        "A": (A, pyunits.J / pyunits.mol / pyunits.K),
                        "B": (B, pyunits.J / pyunits.mol / pyunits.K / pyunits.kiloK),
                        "C": (C, pyunits.J / pyunits.mol / pyunits.K / pyunits.kiloK ** 2),
                        "D": (D, pyunits.J / pyunits.mol / pyunits.K / pyunits.kiloK ** 3),
                        "E": (E, pyunits.J * pyunits.kiloK ** 2 / pyunits.mol / pyunits.K),
                        # F/G zeroed as in the R-32 and R-1234ze(Z) files:
                        # they are per-method constants added uniformly to
                        # every h and s, so they cancel out of every
                        # difference the COP is built from.
                        "F": (0.0, pyunits.kJ / pyunits.mol),
                        "G": (0.0, pyunits.J / pyunits.mol / pyunits.K),
                        "H": (0.0, pyunits.kJ / pyunits.mol),
                    },
                    "pressure_sat_comp_coeff": {
                        "A": (f.antoine_A, None),
                        "B": (f.antoine_B, pyunits.K),
                        "C": (f.antoine_C, pyunits.K),
                    },
                },
            }
        },
        "phases": {
            "Liq": {"type": LiquidPhase, "equation_of_state": Cubic,
                    "equation_of_state_options": {"type": CubicType.PR}},
            "Vap": {"type": VaporPhase, "equation_of_state": Cubic,
                    "equation_of_state_options": {"type": CubicType.PR}},
        },
        "base_units": {"time": pyunits.s, "length": pyunits.m,
                       "mass": pyunits.kg, "amount": pyunits.mol,
                       "temperature": pyunits.K},
        "state_definition": FTPx,
        "state_bounds": {
            "flow_mol": (0.0, 1.0, 1000.0, pyunits.mol / pyunits.s),
            "temperature": (T_lo, T_mid, T_hi, pyunits.K),
            # wide: suction is sub-10 kPa for a high-NBP fluid on the cold
            # duty, discharge exceeds 50 bar for R-410A.
            "pressure": (1.0e2, 1.0e5, 2.0e7, pyunits.Pa),
        },
        "pressure_ref": (1.0e5, pyunits.Pa),
        "temperature_ref": (298.15, pyunits.K),
        "include_enthalpy_of_formation": False,
        "phases_in_equilibrium": [("Vap", "Liq")],
        "phase_equilibrium_state": {("Vap", "Liq"): SmoothVLE},
        "bubble_dew_method": LogBubbleDew,
        "parameter_data": {"PR_kappa": {(k, k): 0.000}},
    }


class PRProbe:
    """PR expressions on a scratch FTPx block. No solver."""

    def __init__(self, f, shomate=None, crit=None):
        self.f = f
        self.comp = f.name
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = GenericParameterBlock(**make_config(f, shomate, crit))
        m.fs.sb = m.fs.pp.build_state_block([0], defined_state=True)
        self.b = m.fs.sb[0]
        self.m = m
        self.Tc = crit[0] if crit else f.Tc_K
        self.Pc = crit[1] if crit else f.Pc_Pa
        # The R-32 file used a 10 kPa Psat floor and the R-134a copy had to
        # drop it to 1 kPa. Across 32 fluids the floor is derived.
        self._T_floor = max(f.Tmin_K, f.Ttriple_K) + 1.0

    def _set(self, T, P):
        b = self.b
        b.temperature.set_value(T)
        b.pressure.set_value(P)
        b.flow_mol.set_value(1.0)
        b.mole_frac_comp[self.comp].set_value(1.0)
        for ph in ("Liq", "Vap"):
            b.mole_frac_phase_comp[ph, self.comp].set_value(1.0)

    def dlnphi(self, T, P):
        self._set(T, P)
        return (math.log(value(Cubic.fug_coeff_phase_comp(self.b, "Liq", self.comp)))
                - math.log(value(Cubic.fug_coeff_phase_comp(self.b, "Vap", self.comp))))

    def tsat(self, P, lo=None, hi=None):
        lo = lo or self._T_floor
        hi = hi or self.Tc - 0.01
        grid = np.linspace(lo, hi, 160)
        vals = []
        for T in grid:
            try:
                vals.append(self.dlnphi(T, P))
            except (ValueError, ZeroDivisionError):
                vals.append(float("nan"))
        a = b = None
        for i in range(len(grid) - 1):
            if vals[i] < 0 and vals[i + 1] > 0:
                a, b = grid[i], grid[i + 1]
                break
        if a is None:
            raise NoBracket("no PR Tsat bracket at P=%.0f Pa for %s"
                            % (P, self.comp))
        for _ in range(60):
            mid = 0.5 * (a + b)
            fm = self.dlnphi(mid, P)
            if fm < 0:
                a = mid
            elif fm > 0:
                b = mid
            else:
                return mid
        return 0.5 * (a + b)

    def psat(self, T, lo=None, hi=None):
        """Saturation pressure from fugacity equality.

        dlnphi < 0 means the liquid is stable, so P is above Psat. Outside
        the three-root window both phases take the same root and dlnphi is
        exactly zero, so the bracket is found on a scan of nonzero values.
        """
        if T >= self.Tc:
            raise NoBracket("T=%.2f K is at or above Tc=%.2f K for %s: no "
                            "saturation line" % (T, self.Tc, self.comp))
        lo = lo or 1.0
        hi = hi or self.Pc * 0.999
        grid = np.geomspace(lo, hi, 220)
        vals = []
        for P in grid:
            try:
                vals.append(self.dlnphi(T, P))
            except (ValueError, ZeroDivisionError):
                vals.append(float("nan"))
        a = b = None
        for i in range(len(grid) - 1):
            if vals[i] > 0 and vals[i + 1] < 0:
                a, b = grid[i], grid[i + 1]
                break
        if a is None and lo == 1.0 and hi == self.Pc * 0.999:
            # NEAR-CRITICAL FALLBACK (added 12/02). Only runs when the
            # coarse scan above found nothing, so it CANNOT move any
            # saturation pressure that already resolved.
            #
            # The coarse grid spans six decades from 1 Pa in 220 points,
            # so consecutive points are ~7 % apart. Above about Tr 0.97
            # the three-root window -- the pressure span where the liquid
            # and vapour roots are distinct and dlnphi is nonzero -- is
            # only 12-16 % of Psat wide, and dlnphi is EXACTLY ZERO on
            # both sides of it. Two coarse points can therefore straddle
            # the window, see zeros, and report no bracket for a
            # saturation point that exists. Measured 12/02: R-114 at
            # 408.15 K and R-142b at 398.15 K both failed this way, and
            # both resolve to within 0.7 % of their reference values once
            # the scan is placed properly.
            #
            # ANCHORED ON THE METHOD'S OWN Pc, never on a reference
            # equation. Seeding a cubic's saturation search from CoolProp
            # would make the cubic's answer depend on the thing it is
            # being measured against, which is the one thing this project
            # cannot do. 0.3 Pc to Pc covers every near-critical case;
            # anything below that is not near-critical and the coarse
            # scan already found it.
            fine = np.geomspace(0.3 * self.Pc, self.Pc * 0.9995, 400)
            fvals = []
            for P in fine:
                try:
                    fvals.append(self.dlnphi(T, P))
                except (ValueError, ZeroDivisionError):
                    fvals.append(float("nan"))
            for i in range(len(fine) - 1):
                if fvals[i] > 0 and fvals[i + 1] < 0:
                    a, b = fine[i], fine[i + 1]
                    break
        if a is None:
            raise NoBracket("no PR Psat bracket at T=%.2f K for %s"
                            % (T, self.comp))
        for _ in range(60):
            mid = math.sqrt(a * b)
            fm = self.dlnphi(T, mid)
            if fm < 0:
                b = mid
            elif fm > 0:
                a = mid
            else:
                return mid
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

        Without the bracket check the bisection walks to an endpoint and
        returns a temperature that solves nothing -- that is how the
        PR/REFPROP row came back with a 527 C discharge on 10/29.
        """
        idx = 0 if prop == "h" else 1

        def fn(T):
            return self.state(T, P, phase)[idx] - target

        flo, fhi = fn(lo), fn(hi)
        if (flo > 0) == (fhi > 0):
            raise NoBracket(
                "%s=%.4g is not reached on the %s branch at P=%.1f kPa between "
                "%.2f and %.2f K (f_lo=%+.4g, f_hi=%+.4g)"
                % (prop, target, phase, P / 1e3, lo, hi, flo, fhi))
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            fm = fn(mid)
            if (fm > 0) == (flo > 0):
                lo, flo = mid, fm
            else:
                hi = mid
        return 0.5 * (lo + hi)
