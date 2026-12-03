"""
COPY for reference-state isolation testing -- see BREADCRUMB_07-20.md,
2026-08-10 update. Identical to phase_1_cubic_eos_validation.py except:
METHODS now carries per-method "F" (kJ/mol) and "G" (J/mol/K) Shomate
offsets, calibrated so each method's own predicted saturated liquid at
0 C lands on the IIR reference state (h=200 kJ/kg, s=1.00 kJ/kg-K) --
the same convention Helmholtz/CoolProp already use. make_config() reads
F/G from p["F"]/p["G"] instead of the hardcoded 0.0. Original file is
untouched.

This code serves as a validation to check if IDAES-generated cubic equations of
state properties align with the vanilla python code PR_EOS
 for all methods within the Colon group collaboration.
This file calls pr_eos_lib.py which is a version of the vanilla python code created
for this project
Date created: 07/20/2026 (original phase_1_cubic_eos_validation.py)
This _GCN copy created: 08/10/2026, repurposed 08/26/2026 for the
Colon group's first_principle/gcn methods (see note below)

Author: Shilpa Narasimhan

Support: Claude AI

--- 08/26/2026 ---
This is the working copy for registering the Colon group's new
collaborator-supplied Shomate fits. Changes made to METHODS below:
  - SPGP commented out (not deleted), per "comment out old SPGP."
  - "first_principle" and "gcn" added -- Shomate-style Cp coefficients
    from spgp_r32.xlsx's a-e columns, rescaled from raw-T form to this
    file's t = T/1000 Shomate convention (A=a, B=1000b, C=1e6*c,
    D=1e9*d, E=e/1e6).
  - Both new methods' omega is computed from the Colon group's own
    "pvap" spreadsheet column, read as Pa (not mmHg as labeled -- that
    literal reading gives Psat > Pc for both methods, physically
    impossible) and taken as Psat at Tr=0.7*Tc, the standard Pitzer
    input: omega = -1 - log10(Psat/Pc). Values: first_principle =
    0.191312, gcn = 0.667570 (replacing earlier Linde-derived
    placeholders of -0.2385/0.6234). Tr=0.7 is an assumption, not yet
    confirmed with the collaborator.
  - F/G set to 0.0 for every method (not just the new ones) -- confirmed
    algebraically COP-invariant, see phase_1_cubic_eos_validation_
    refstate.py's 08/26 note for the full reasoning. NIST's F/G updated
    from its old calibrated 25.9022/84.9031 to 0.0/0.0 for consistency
    with GCGP/SPGP(commented)/first_principle/gcn.
  - Even with omega/F-G resolved, first_principle/gcn still show large
    errors vs Linde in compare_cp_methods_GCN.py (65.99%/46.72% pressure
    MAPE) -- likely a genuine Tc/Pc data-quality issue, not a units or
    omega-computation bug. Not yet resolved.

--- 09/03/2026 ---
Both first_principle and gcn updated to the Colon group's post-
thermoreconciliation values from spgp_r32 (4).xlsx (new Pc, Tc, pvap,
Shomate a-e for both methods). Per Shilpa's explicit direction, today's
computations use ONLY the thermoreconciled numbers -- no mixing with
the pre-reconciliation (2)/(3) values.

first_principle: Pc=49.62 bar, Tc=392.094 K, pvap=4579.217 -- confirmed
as an mmHg reading (gives a physical omega=-0.090036; the Pa reading
gives an unphysical omega=2.03). Independently verified: this data
passes the IDAES-vs-vanilla-PR cubic-EOS gate (|dZ|=4.10e-07).

gcn: Pc=63.572 bar, Tc=328.614 K, pvap=36566.042. Applying the SAME
mmHg reading convention as first_principle (same spreadsheet, same
reconciliation batch, same column -- the unit convention is a property
of the column, not of the individual method) gives omega=-0.88. This is
well outside any physically normal acentric-factor range (real fluids
run roughly -0.2 to 0.9), but is used anyway for procedural consistency
with first_principle. This is corroborating evidence of gcn's already-
flagged data-quality problem (the Colon group's own reconciled
spreadsheet notes gcn's CI is only "4.5% feasible"), not a reason to
use a different unit convention than first_principle. Treat any gcn
COP result from this data as provisional/exploratory only.

--- 09/06/2026 ---
New spreadsheet delivery (spgp_r32 (5).xlsx): first_principle and gcn's
"after thermoreconciliation" section was UPDATED (superseding the
09/03/(4).xlsx numbers), and two new sections appeared --
"multi-output raw" and "multi after recon" -- added here as
first_principle_multi / gcn_multi. "Multi-output" is not yet defined by
the collaborators; asked, not yet confirmed.

first_principle: Pc=60.921 bar (was 49.62), Tc=355.615 K (was 392.094),
pvap=7409.643 (was 4579.217). Shomate a-e UNCHANGED from 09/03. omega
via the same mmHg convention: -0.209932 -- physically reasonable,
actually looks better than the 09/03 value.

gcn: Pc=62.836 bar (was 63.572), Tc=339.914 K (was 328.614),
pvap=12585.513 (was 36566.042). Shomate a-e ALSO changed this time
(unlike first_principle). omega (mmHg): -0.426564 -- still on the
negative side but a meaningful improvement over 09/03's -0.88.

first_principle_multi (new, from "multi after recon"): Pc=64.965 bar,
Tc=454.253 K, pvap=4243.056. omega (mmHg): 0.060099 -- comfortably
within the normal physical range, the best-looking omega of any
first_principle/gcn variant so far.

gcn_multi (new, from "multi after recon"): Pc=35.704 bar, Tc=385.664 K,
pvap=149.061. omega (mmHg): 1.254451 -- unphysical, same category of
problem as gcn's original 09/03 value. Treat as provisional/exploratory
only, same caveat as gcn.

All four use the mmHg-reading convention for omega_from_psat, per the
same "unit convention belongs to the column, not the method" reasoning
established 09/03.

UNCONFIRMED, pending collaborator reply: whether the Shomate a-e
coefficients are fit against T in Kelvin directly (what this file
assumes -- A=a, B=1000b, C=1e6c, D=1e9d, E=e/1e6 rescaling to this
file's t=T/1000 convention) or already fit against t=T/1000 (which
would mean NO rescaling should be applied here). Tested empirically:
evaluating first_principle's raw a-e directly with t=T/1000 (no
rescaling) gives Cp=-565,198 J/mol/K at T=298.15K -- physically absurd
-- while evaluating with T in Kelvin directly gives Cp=76.2 J/mol/K,
a sane value, matching this file's rescaled-A-E-with-t=T/1000
evaluation exactly (as it must, algebraically). This is evidence the
T-in-Kelvin assumption is right, but it's an inference from the
numbers, not a confirmation from the collaborators -- question sent to
Tina (Ching Ting Leung) today, reply pending as of this writing.

--- 09/10/2026 ---
New spreadsheet delivery (spgp_r32 (7).xlsx). Cross-checked against the
still-coded 09/06 values: the (7).xlsx workbook restates the 09/06
numbers unchanged in one block (D-H columns) and adds a genuinely new,
revised fit in a second block (I-L columns, "additional vapor
information") -- confirmed by direct cell-by-cell comparison, not
assumed. Wired in the I-L block's revised numbers here:

first_principle: Pc/Tc unchanged (60.921 bar / 355.615 K), pvap=
7853.748 (was 7409.643). Shomate a-e revised to a much larger raw
scale (a=-662.612 vs old 32.5919, etc.) -- same rescaling convention
applied (A=a, B=1000b, C=1e6c, D=1e9d, E=e/1e6), still pending Tina's
T-vs-t=T/1000 confirmation. Cp sanity check @298.15K: 84.6 J/mol/K
(was 76.2) -- still physically sane. omega (mmHg convention): -0.2352
(was -0.2099) -- similar range.

gcn: Pc/Tc unchanged (62.836 bar / 339.914 K), pvap=1670.067 (was
12585.513, a big drop). Shomate a-e also revised to a larger raw
scale. Cp sanity check @298.15K: 140.2 J/mol/K (was 142.5 under the
old fit at the same T) -- consistent. omega (mmHg convention): +0.4506
(was -0.4266) -- notable sign flip, and now much closer to real R32's
literature omega (~0.277) than any prior gcn revision. Worth flagging
to collaborators as the best-looking gcn fit yet, not just noting and
moving on.

first_principle_multi: Pc=64.94 bar (was 64.965), Tc=455.096 K (was
454.253), pvap=3392.137 (was 4243.056). Shomate a-e revised. omega
(mmHg): 0.1571 (was 0.0601) -- still comfortably in the normal range.

gcn_multi: fit FAILED this round -- (7).xlsx's I-L block has no Pc/Tc/
Shomate for gcn_multi, just pvap="failed". Kept the 09/06 fit as a
fallback (see comment above gcn_multi in METHODS_RAW) rather than
dropping the method; still provisional/unphysical (omega=1.254451),
same caveat as before.

All Cp sanity checks and omega recomputations done independently in a
plain-Python sandbox check (no IDAES needed) before wiring these
numbers in, same verification pattern as the 09/06 Shomate-convention
check above.

--- 10/08/2026 -- retargeted to R-1234ze(Z) ---
Derived from phase_1_cubic_eos_validation_refstate_1001.py by
build_r1234zeZ_chain.py. Changed: METHODS_RAW (one PR row from
REFPROP), MW, R, the Antoine init guess, the component key
R32 -> R1234zeZ, and the temperature/pressure state bounds.
Everything else is byte-identical to the R-32 original -- diff
the two files to confirm.
"""

## Importing packages

import numpy as np
from pyomo.environ import units as pyunits ## To enable IDAES to attach physical units

from idaes.core import Component, LiquidPhase, VaporPhase # To declare the component phase
from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock
## Generic parameter block reads the configuration file provided as dict and builds all the
## thermodynamic property knowledge that will be used within IDAES
from idaes.models.properties.modular_properties.state_definitions import FTPx
## Tell IDAES which variables describe the thermodynamic state of each stream       /point
# F: Molar flow rate, T: Temperature, P = Pressure, x = mole fraction
from idaes.models.properties.modular_properties.eos.ceos import Cubic, CubicType
## Type of equations of state, here we use cubic equations of state: Cubic
## CubicType: which cubic equation, e.g., SRK/PR
from idaes.models.properties.modular_properties.pure import NIST
# For IDAES built-in expressions for Shomate 
from idaes.models.properties.modular_properties.phase_equil import SmoothVLE
#the method that lets the solver cross those edges smoothly —
#  going from all-liquid → two-phase → all-vapor — 
# without a hard jump when a phase appears or disappears.
#  "Smooth" so ipopt doesn't choke at the transition.
from idaes.models.properties.modular_properties.phase_equil.bubble_dew import LogBubbleDew
#finds the edges of the two-phase region: the bubble point (where the first vapor bubble
#  appears) and the dew point (where the first liquid drop appears). For a pure fluid
#  like R-32, both are just the saturation point. It's where boiling/condensing happens.
from idaes.models.properties.modular_properties.phase_equil.forms import log_fugacity
# the rule for equilibrium: liquid and vapor coexist when their fugacities are equal
#  (ln f_liquid = ln f_vapor). 


##############################################################################################
#           Defining all the constants
##############################################################################################
R = 8.3144598 # Real gas constant, J/mol/K -- R1234ZEZ.FLD !Gas constant (R-32 chain used 8.314, 0.0055 % low)
MW = 1.140416e-01 # kg/mol, R-1234ze(Z) -- R1234ZEZ.FLD !Molar mass 114.0416 g/mol
# (NOT from the NIST WebBook -- it has no record for CAS 29118-25-0; this is REFPROP.)
# Antoine: log10(P_bar) = A - B/(T_K + C) -- saturation-pressure init guess,
# refitted 10/08/2026 to the Akasaka-Lemmon saturation curve over 238-420 K
# (max 1.8 % error, <0.7 % over the cycle's range). Initialisation only.
Antoine_A = 4.33220
Antoine_B = 1106.78020   # K
Antoine_C = -27.20229   # K
## Defining all the properties
# "omega" = Pitzer acentric factor: omega = -1 - log10(Psat(Tr=0.7) / Pc).
# NIST/GCGP/SPGP: Psat(Tr=0.7) from Linde's own vapor-pressure table, using
# each method's own Tc and Pc. Values: NIST 0.2769, GCGP 0.1711, SPGP -0.2741.
# (Negative for SPGP because its Tc is far too high -> a symptom of bad
#  critical properties, not a real acentric factor.)
# first_principle/gcn/first_principle_multi/gcn_multi: Psat(Tr=0.7)
# instead comes directly from the Colon group's own "pvap" spreadsheet
# column -- read as mmHg (confirmed physically correct for this reading,
# reversing the earlier (2)/(3)-era assumption that it was Pa). Same
# formula, different Psat source. Current (09/06) values: first_principle
# -0.209932, gcn -0.426564, first_principle_multi 0.060099 (best-behaved),
# gcn_multi 1.254451 (unphysical, provisional only).

MMHG_TO_PA = 133.322 # 1mmHg in Pa

def omega_from_psat(name, PC_pa, psat_mmHg):
    psat_pa = psat_mmHg* MMHG_TO_PA
    return -1.0 - np.log10(psat_pa/PC_pa)


METHODS_RAW = {
    # ---------------------------------------------------------------------
    # PR -- the NIST/REFPROP row, and the only method defined so far for
    # this fluid. Tc, Pc and omega are taken verbatim from the REFPROP fluid
    # file R1234ZEZ.FLD (NIST SRD 23 v10.0, compiled by E.W. Lemmon):
    #       423.27    !Critical temperature [K]
    #       3530.6    !Critical pressure [kPa]
    #       0.327     !Acentric factor
    #
    # NOTE Pc: Higashi et al. (2013) MEASURED 3536 kPa. NIST refitted it to
    # 3530.6 kPa when building the equation of state. The NIST number is the
    # one used here, because that is the equation everything else is scored
    # against.
    #
    # The Shomate A-E are NOT published. The NIST WebBook has no record for
    # CAS 29118-25-0 at all (checked by ID, by name and by formula), so there
    # is no Shomate set to copy. A-E here are least-squares refitted to the
    # ideal-gas Cp carried by the Akasaka & Lemmon (2019) equation itself --
    # a Planck-Einstein form with Einstein temperatures 20 K and 1335 K --
    # over 238.13-372.61 K, the experimental range. The refit reproduces that
    # Cp to 0.0047 %. verify_akasaka_lemmon_SI.py checks this against the
    # paper's own Supporting Information and must be kept passing.
    #
    # Say this out loud in any report: A-E are this work, not a citation.
    # ---------------------------------------------------------------------
    "PR": {"Pc": 3.5306e+06, "Tc": 423.27, "omega": 0.327,
           "A": -25.715129, "B": 424.511818, "C": -116.375285,
           "D": -256.761855, "E": 0.895699,
           "F": 0.0, "G": 0.0},

    # ---------------------------------------------------------------------
    # 10/26/2026 delivery ("spgp .xlsx", sheet r1234zeZ, red band A1).
    # The FIRST parameter sets the Colon group has delivered for this fluid
    # -- open item 3 in R1234zeZ_STATUS_2026-10-08.md. Two columns, both
    # first-principle:
    #       B3:B11  "fp direct prediction"        -> fp_direct_1026
    #       C3:C11  "fp thermo reconciliation"    -> fp_recon_1026
    #
    # Shomate A-E converted from the sheet's raw Cp A-E (a polynomial in T,
    # in kelvin) by the usual A=a, B=b*1e3, C=c*1e6, D=d*1e9, E=e*1e-6,
    # read at the sheet's full stored precision -- the displayed values are
    # rounded and must not be transcribed from the screen.
    #
    # OMEGA IS SUPPLIED, NOT DERIVED, for both rows. The sheet carries an
    # explicit "omega" row (B5 0.309, C5 0.288) and its own note says
    # "pvap direct prediction is disabled" -- fp_direct has no pvap at all.
    # This matches how the REFPROP "PR" row above already works and needs
    # no change to the METHODS loop: a row that has "omega" keeps it, only
    # a row with "psat_mmHg" gets omega derived.
    #
    # DISCREPANCY TO RAISE, same as the R-32 sheet: for fp_recon the sheet
    # gives BOTH omega 0.288 and pvap 1047.986 mmHg, but
    # omega_from_psat(43.247 bar, 1047.986) is 0.4909, not 0.288. The
    # supplied value is used here. For reference the three independent
    # derivations for this fluid all sit near 0.326 (REFPROP 0.32684,
    # Fedele Wagner fit 0.3257, Pitzer from the experimental table
    # 0.325795), so 0.288 is low and 0.4909 is high against all three.
    # ---------------------------------------------------------------------
    "fp_direct_1026": {"Pc": 43.154e5, "Tc": 439.201, "omega": 0.309,
           "A": 43.5468, "B": 155.959, "C": -29.2328, "D": -18.496,
           "E": 0.000571234,
           "F": 0.0, "G": 0.0},
    "fp_recon_1026": {"Pc": 43.247e5, "Tc": 436.88, "omega": 0.288,
           "A": 49.8603, "B": 108.605, "C": 112.465, "D": -156.951,
           "E": -0.00446415,
           "F": 0.0, "G": 0.0},
}

METHODS = {}
for name, p in METHODS_RAW.items():
    p = dict(p)
    if "psat_mmHg" in p:
        psat_mmHg = p.pop("psat_mmHg")
        p["omega"] = omega_from_psat(name, p["Pc"], psat_mmHg)
    METHODS[name] = p
# F/G: set to 0.0 for every method (08/26/2026) -- NIST/GCGP/SPGP's F/G were
# never supplied externally either; they were back-calculated offline via
# calibrate_FG.py to anchor each method's saturated liquid at 0 C to the IIR
# reference state (h=200 kJ/kg, s=1.00 kJ/kg-K). Confirmed algebraically that
# zeroing F/G changes no COP number -- F/G are per-method constants added
# uniformly to every h/s a method computes, so they cancel out of every h/s
# DIFFERENCE (compressor work, evaporator/condenser heat) and out of the
# compressor's isentropic equality (s_out=s_in), which is all COP is built
# from. Only effect: absolute h/s values are no longer IIR-anchored.

##############################################################################################
#           Build the IDAES generic-property configuration for parameters p from methods
##############################################################################################


def make_config(p):
    ## Return which property methods + parameter values
    return{
        "components":{
            "R1234zeZ":{
                "type": Component,
                "cp_mol_ig_comp": NIST, # Shomate ideal-gas Cp
                "enth_mol_ig_comp": NIST, # Shomate ideal-gas enthalpy
                "entr_mol_ig_comp": NIST, # Shomate ideal-gas entropy
                "pressure_sat_comp": NIST,  # Antoine saturation pressure (init guess)
                "phase_equilibrium_form": {("Vap","Liq"): log_fugacity}, ## VLE form
                "parameter_data": {
                    "mw": (MW, pyunits.kg/pyunits.mol),
                    "pressure_crit": (p["Pc"], pyunits.Pa),
                    "temperature_crit": (p["Tc"], pyunits.K),
                    "omega": p["omega"],
                    "cp_mol_ig_comp_coeff":{
                        "A": (p["A"], pyunits.J/pyunits.mol/pyunits.K),
                        "B": (p["B"], pyunits.J/pyunits.mol/pyunits.K/pyunits.kiloK),
                        "C": (p["C"], pyunits.J/pyunits.mol/pyunits.K/pyunits.kiloK**2),
                        "D": (p["D"], pyunits.J/pyunits.mol/pyunits.K/pyunits.kiloK**3),
                        "E": (p["E"], pyunits.J*pyunits.kiloK**2/pyunits.mol/pyunits.K),
                        "F": (p["F"], pyunits.kJ/pyunits.mol),
                        "G": (p["G"], pyunits.J/pyunits.mol/pyunits.K),
                        "H": (0.0, pyunits.kJ/pyunits.mol),
                    },
                    "pressure_sat_comp_coeff":{
                        "A": (Antoine_A, None),
                        "B": (Antoine_B, pyunits.K),
                        "C": (Antoine_C, pyunits.K),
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
        "base_units": {"time": pyunits.s, "length": pyunits.m, "mass": pyunits.kg,
                       "amount": pyunits.mol, "temperature": pyunits.K},
        "state_definition": FTPx,
        "state_bounds": {
            "flow_mol": (0.0, 1.0, 1000.0, pyunits.mol/pyunits.s),
            "temperature": (220.0, 320.0, 470.0, pyunits.K),
            "pressure": (5.0e3, 1.0e5, 1.0e7, pyunits.Pa),
        },
        "pressure_ref": (1.0e5, pyunits.Pa),
        "temperature_ref": (298.15, pyunits.K),
        "include_enthalpy_of_formation": False,
        "phases_in_equilibrium": [("Vap", "Liq")],
        "phase_equilibrium_state": {("Vap", "Liq"): SmoothVLE},
        "bubble_dew_method": LogBubbleDew,
        "parameter_data": {"PR_kappa": {("R1234zeZ", "R1234zeZ"): 0.000}},
    }

##############################################################################################
#   Vanilla (hand-written) Peng-Robinson references, parameterized per method
##############################################################################################
# Same physics as pr_eos_lib.py, but taking Tc, Pc, omega, and the Shomate
# coefficients as arguments so ONE function works for NIST, GCGP, and SPGP.
# Verified against pr_eos_lib for NIST: Z_vap 0.876, Cp_ideal 42.455.

def vanilla_z_vap(T, P, Tc, Pc, omega):
    """Vapor-root compressibility Z from the PR cubic (largest real root)."""
    kappa = 0.37464 + 1.54226*omega - 0.26992*omega**2
    alpha = (1.0 + kappa*(1.0 - np.sqrt(T/Tc)))**2
    a = 0.45724 * R**2 * Tc**2 * alpha / Pc
    b = 0.07780 * R * Tc / Pc
    A = a*P/(R*T)**2
    B = b*P/(R*T)
    coeffs = [1.0, -(1.0 - B), A - 2.0*B - 3.0*B**2, -(A*B - B**2 - B**3)]
    roots = np.roots(coeffs)
    real = roots[np.abs(roots.imag) < 1e-8].real
    return max(real)

def vanilla_cp_ideal(T, A, B, C, D, E):
    """Shomate ideal-gas Cp [J/mol/K], t = T/1000."""
    t = T/1000.0
    return A + B*t + C*t**2 + D*t**3 + E/t**2


##############################################################################################
#   Phase-1 validation: IDAES cubic-EoS Z (and Cp) vs the vanilla PR code
##############################################################################################

if __name__ == "__main__":
    from pyomo.environ import ConcreteModel, value
    from idaes.core import FlowsheetBlock
    from idaes.core.util.model_statistics import degrees_of_freedom
    from idaes.core.solvers import get_solver
    import pr_eos_lib as pr   # NIST-only, hand-written reference (the "vanilla" code)
    import idaes.logger as idaeslog

    T_test, P_test = 293.15, 10e5   # 20 deg C, 10 bar

    # Field width widened to 22 (from 6) to fit "first_principle_multi",
    # the longest method name now in METHODS -- avoids the column-merging
    # display bug seen in phase6_final_0903.py's report ("GCGPfirst_principle").
    print(f"\n{'method':>22}{'Z_idaes':>10}{'Z_vanilla':>11}{'dZ':>9}"
          f"{'Cp_idaes':>11}{'Cp_ideal':>11}")
    print("-" * 74)

    z_idaes = {} # dictionary that stashes the IDAES-computed vapor Z for each method so you can use it after the loop.
    z_van = {} # disctionary that stasges the vanilla python-based vapor Z for each method so you can use it after the loop
    for name, p in METHODS.items():
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.properties = GenericParameterBlock(**make_config(p))
        m.fs.state = m.fs.properties.build_state_block([0], defined_state=True)
        state_r32 = m.fs.state[0]
        state_r32.flow_mol.fix(1.0)
        state_r32.mole_frac_comp["R1234zeZ"].fix(1.0)
        state_r32.temperature.fix(T_test)
        state_r32.pressure.fix(P_test)
        assert degrees_of_freedom(m) == 0, f"{name}: DOF != 0"
        m.fs.state.initialize(outlvl=idaeslog.WARNING)
        get_solver().solve(m)

        zi = value(state_r32.compress_fact_phase["Vap"])
        cpi = value(state_r32.cp_mol_phase["Vap"])            # total (ideal + departure)
        zv = vanilla_z_vap(T_test, P_test, p["Tc"], p["Pc"], p["omega"])
        cpv = vanilla_cp_ideal(T_test, p["A"], p["B"], p["C"], p["D"], p["E"])
        z_idaes[name] = zi
        z_van[name] = zv
        print(f"{name:>22}{zi:10.4f}{zv:11.4f}{zi-zv:9.4f}{cpi:11.3f}{cpv:11.3f}")

    # Per-method gate: IDAES cubic solver vs the vanilla property prediction
    TOL = 1e-3
    print()
    all_pass = True
    for name in METHODS:
        dZ = abs(z_idaes[name] - z_van[name])
        ok = dZ< TOL
        all_pass &= ok ## Boolean AND on the truth table: &=
        print(f"{name} gate: |dZ| = {dZ:.2e}  -> {'PASS' if ok else 'FAIL'}")
    # Anchor: the vanilla helper reproduces the actual standalone code (NIST only)
    z_pr = pr.z_roots(T_test, P_test)[0][-1]
    print(f"\nHelper anchor (NIST): vanilla {z_van['NIST']:.4f} vs "
          f"pr_eos_lib {z_pr:.4f}  |dZ| = {abs(z_van['NIST'] - z_pr):.2e}")
    print("\nALL GATES PASSED" if all_pass else "\nSOME GATES FAILED")