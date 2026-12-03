"""
fluids.py -- the screened fluid table and the nine duties.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/20/2026

What this does
    Replaces the per-fluid parameter files. One Fluid carries what the IDAES
    Peng-Robinson package needs: Tc, Pc, omega, MW, the Shomate
    coefficients, and the Antoine coefficients used only to initialise.

    Numbers come from data/fluids_1120.json, built from each fluid's own
    reference equation in CoolProp. Shomate A-E are refitted in this work,
    not a citation -- the NIST WebBook has a Shomate table for only nine of
    these fluids and all nine are Chase (1998), valid from 298 K up, which
    is above most of the evaporator range. Say so with any A-E in a report.

    load() clears A-E for any fluid whose fit exceeds the 0.05 % gate, so a
    rejected fit cannot be used downstream by accident.

Basis
    NINE duties. Four from the group's screening chapter, Table 6.5; five
    sourced from the literature, each cited in the comment beside it.
    SH and SC windows are stated per duty with their source. LTR and HTHP
    carry the windows the committed results were produced with and must not
    be changed -- validate.py regresses against those results.
    LIMIT: no heat exchanger is modelled. Approach temperatures are applied
    when a duty is defined, not enforced inside the cycle, so a pinch
    violation inside an HX would be invisible.
    LIMIT: no pressure drops anywhere. True of the arc-based model this
    replaces as well.
Outputs
    load() -> {name: Fluid}. Nothing written.
Run
    python fluids.py   prints the table and the point count per fluid.
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass
from typing import Optional

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.join(HERE, "data", "fluids_1120.json")

# ----------------------------------------------------------------- duties --
# SIX applications. Four come from the group's own screening chapter
# (Table 6.5); two are the project's existing duties, named to sit alongside
# them.
#
#   DAC    domestic air cooling          household air conditioner
#   ICAC   IC-engine air conditioning    car air conditioner
#   LTHP   low-temperature heat pump     ground source, winter heating
#   LSC    large-scale cooling           grocery store refrigeration
#   LTR    low-temperature refrigeration frozen storage      (ours)
#   HTHP   high-temperature heat pump    data-centre waste heat, ORNL (ours)
#
# LTHP and HTHP are both heat pumps and share nothing else: LTHP lifts from
# frozen ground at -30 C, HTHP from a data centre at +24.5 C. A fluid good at
# one is useless at the other -- R-1234ze(Z) is the HTHP fluid and failed
# 0/4 at a -29 C evaporator, 0.17 bar suction.
#
# `mark` is the incumbent refrigerant the screening criteria compare a
# candidate against. The four from Table 6.5 carry theirs; HTHP's is R-245fa,
# the ORNL paper's own benchmark (Table 6, COP 3.03 against R-1234ze(Z)'s
# 3.33). LTR has no published incumbent, so the mark-relative criteria
# (3, 4, 6) cannot be evaluated for it.
#
# SH and SC: Table 6.5 does NOT specify them. The 3-8 K windows on the four
# new duties are OUR choice, carried over from the existing cold duty, and
# should be said to be ours in any write-up.
DUTY = {
    # ------------------------------------------------ Table 6.5, p. 153 --
    "DAC": dict(
        T_app_C=20.0, T_amb_C=30.0, dT_K=10.0,
        T_evap_C=10.0, T_cond_C=40.0,
        sweep="cond", sweep_amb=[20.0, 25.0, 30.0, 35.0, 40.0],
        # Fedele et al. 2023, Sec. 2.1: 5 K superheat at the evaporator
        # outlet, 6 K subcooling at the condenser outlet. Chosen for DAC
        # because its baseline is R-410A, the mark Table 6.5 names here,
        # and because it covers cooling-season operation.
        SH_win=(5.0, 10.0), SC_win=(0.0, 10.0), eta=0.80,
        mark="R410A", sink_rise_K=None, sink_approach_K=None,
    ),
    "ICAC": dict(
        T_app_C=24.0, T_amb_C=35.0, dT_K=20.0,
        T_evap_C=4.0, T_cond_C=55.0,
        sweep="cond", sweep_amb=[25.0, 30.0, 35.0, 40.0, 45.0],
        # Gohel & Kapadia 2016, p. 2: 10 K superheat, isentropic
        # efficiency 0.7. Subcooling is NOT stated -- they varied it as a
        # parameter -- so the SC ceiling is the duty dT (20 K), from the
        # Table 6.5 definition T_cond = T_amb + dT.
        SH_win=(10.0, 15.0), SC_win=(0.0, 20.0), eta=0.80,
        mark="R134a", sink_rise_K=None, sink_approach_K=None,
    ),
    # The only duty where ambient drives the EVAPORATOR: the ground is the
    # heat source, the condenser is the heated indoor space (35 + 20 K).
    "LTHP": dict(
        T_app_C=35.0, T_amb_C=-10.0, dT_K=20.0,
        T_evap_C=-30.0, T_cond_C=55.0,
        sweep="evap", sweep_amb=[-20.0, -15.0, -10.0, -5.0, 0.0],
        # Fedele et al. 2023, Sec. 2.1 -- a ground-source heat pump study
        # with R-410A and R-134a baselines, so a direct fit to this duty.
        SH_win=(5.0, 10.0), SC_win=(0.0, 20.0), eta=0.80,
        mark="R410A", sink_rise_K=None, sink_approach_K=None,
    ),
    "LSC": dict(
        T_app_C=-5.0, T_amb_C=35.0, dT_K=20.0,
        T_evap_C=-25.0, T_cond_C=55.0,
        sweep="cond", sweep_amb=[25.0, 30.0, 35.0, 40.0, 45.0],
        # Fricke, Sharma & Abdelaziz 2017, ORNL/TM-2017/289, Sec. 3.2.5
        # p. 28: 4 K superheat, NO subcooling at the condenser exit.
        # Commercial refrigeration, so a direct fit.
        SH_win=(4.0, 9.0), SC_win=(0.0, 20.0), eta=0.80,
        mark="R404A", sink_rise_K=None, sink_approach_K=None,
    ),
    # --------------------------------------------------- the project's --
    # Frozen storage. Colder than LSC and with the condenser tracking
    # ambient rather than fixed. This is the duty the R-32 and R-134a
    # results were produced at, so it stays for continuity.
    "LTR": dict(
        T_app_C=None, T_amb_C=25.0, dT_K=9.0,
        T_evap_C=-29.0, T_cond_C=34.0,
        sweep="cond", sweep_amb=[10.0, 15.0, 20.0, 25.0, 30.0],
        SH_win=(3.0, 8.0), SC_win=(3.0, 8.0), eta=0.80,
        mark=None, sink_rise_K=None, sink_approach_K=None,
    ),
    # ORNL, Wang et al., Energy & Buildings 315 (2024) 114327, Table 5 and
    # Eqs. (4) and (6).  T_cond 85 C and T_evap 24.5 C are the design point;
    # 70-100 C is the sensitivity sweep around it.
    #
    # The sink is described by its RISE, not by a fixed inlet temperature,
    # because the sweep moves T_cond and the water moves with it. Inverting
    # Eq. (4) for a 10 K rise:
    #       T_HW,in  = T_cond - dT_ap - rise/2
    #       SC_max   = T_cond - (T_HW,in + dT_ap) = rise/2 = 5 K
    # which is the 5 K recorded on 11/05, now holding at every T_cond rather
    # than only at 85. Freezing T_HW,in at 75 C collapses the SC window to
    # zero at T_cond 70 and costs 4.5 % of COP there.
    # Data-centre waste heat into district heating. Wang et al.,
    # Energy & Buildings 315 (2024) 114327, Table 5 and Eqs. (4) and (6).
    # 85 C is the design point; 70-100 is the sensitivity sweep.
    "HTHP": dict(
        T_app_C=85.0, T_amb_C=None, dT_K=5.0,
        T_evap_C=24.5, T_cond_C=85.0,
        sweep="cond_direct", sweep_cond=[70.0, 80.0, 85.0, 90.0, 100.0],
        SH_win=(5.0, 10.0), SC_win=(0.0, 5.0), eta=0.80,
        mark="R245fa", sink_rise_K=10.0, sink_approach_K=5.0,
    ),

    # ------------------------------------ very high temperature heat pump --
    # Arpagaus & Bertsch, "Experimental results of HFO/HCFO refrigerants in a
    # laboratory scale HTHP with up to 150 C supply temperature", 2nd
    # Conference on High Temperature Heat Pumps, Copenhagen, 2019.
    # Slide deck, not a paper -- cite by slide.
    #
    # Their conditions, slide 17:
    #     heat source inlet    60 +/- 1 C reference, range 40-80 C
    #     heat sink outlet    110 +/- 1 C reference, range 70-150 C
    #     heat sink dT          5 K reference
    #     superheat             5 K after the evaporator
    #     lift                 50 K reference, range 30-70 K
    #     subcooling           NOT STATED
    #     eta_is               0.7 -- their SIMULATION assumption (slide 11),
    #                          not a measured value
    # They tested R1336mzz(Z), R1233zd(E) and R1224yd(Z) (slide 9).
    #
    # THE DESIGN POINT IS OURS, NOT THEIRS. Their reference source of 60 C
    # gives T_evap 55 C with a 5 K approach, which misses R113 (it needs
    # T_evap >= 57.7 C to boil and to clear 1.4 bar). Source 65 C -- inside
    # their 40-80 C range but not their reference point -- gives T_evap 60 C
    # and catches all five of the warm fluids. SAY SO in any write-up.
    #
    # This duty exists because four fluids qualified for none of the other
    # seven: R11, R113, R1233zd(E), R1336mzz(Z).
    "VHTHP": dict(
        T_app_C=110.0, T_amb_C=None, dT_K=5.0,
        T_evap_C=60.0, T_cond_C=115.0,
        sweep="cond_direct", sweep_cond=[95.0, 105.0, 115.0, 125.0, 135.0],
        SH_win=(5.0, 10.0), SC_win=(0.0, 5.0), eta=0.70,
        mark="R245fa", sink_rise_K=10.0, sink_approach_K=5.0,
    ),

    # --------------------------------------------- ultra-low temperature --
    # Rogala & Kwiatkowski, "Modeling of a Three-Stage Cascaded Refrigeration
    # System Based on Standard Refrigeration Compressors in Cryogenic
    # Applications above 110 K", Modelling 3(2) 255 (2022).
    # DOI 10.3390/modelling3020017. Set 1.1, Table 5: R125 / R23 / R14.
    #
    # THE TEMPERATURES COME FROM THAT PAPER'S THIRD STAGE. THE ARCHITECTURE
    # DOES NOT. We model a single stage here, as everywhere else in this
    # project, because the COP of a cascade and the COP of a single stage are
    # not comparable -- different compressor count, different
    # irreversibilities -- and every other fluid is screened single-stage.
    # The paper's only role is to say what T_evap and T_cond a real machine
    # runs R-14 at.
    #
    # R-14 cannot reach ambient at all: Tc = 227.4 K against a 313 K sink, so
    # it is supercritical by 86 K. That is why it fails all six HVAC duties
    # and why it only appears in a cryogenic application.
    #
    # THE SWEEP RUNS BELOW THE DESIGN POINT, NOT ABOVE IT (Shilpa, 11/29).
    # It was 205-220 K. 220 K is Tr = 0.97 against R-14's critical point of
    # 227.4 K, and 215 K is Tr = 0.95. A refrigeration condenser sits around
    # Tr 0.7-0.9; nobody designs a machine at 0.97, where the latent heat is
    # collapsing and the compressor work is climbing. The paper's 30 bar
    # discharge limit (Table 4) permits 220 K, but permitting is not the
    # same as sensible.
    #
    # It is also the worst place to judge a method: the cubic and
    # Ambrose-Walton are both least reliable as the two roots merge.
    #
    # Now 190-210 K, Tr 0.84 to 0.92, with the paper's design point of
    # 205 K in the MIDDLE of the sweep rather than at its bottom edge.
    # 190 K is the floor: T_evap is 180 K, so below that the lift becomes
    # trivial and the COP runs away.
    #
    # TWO OF THE SIX CRITERIA DO NOT HOLD HERE, which is a property of the
    # application, not a defect in either:
    #   c2 (Tc > T_cond + 20 K): R-14 has 7.4 K at its own published point.
    #   c5 (Psat(T_evap) > 1.4 bar): satisfied here (7.03 bar) but not by the
    #      fluids the paper uses in its upper stages.
    # Below about -80 C, running near-critical is the price of the
    # temperature.
    "ULT": dict(
        T_app_C=-93.1, T_amb_C=None, dT_K=5.0,
        T_evap_C=-93.15, T_cond_C=-68.15,
        sweep="cond_direct",
        sweep_cond=[-83.15, -78.15, -73.15, -68.15, -63.15],
        # SC <= 5 K from Rogala & Kwiatkowski Table 2: R-14 rejects into
        # the stage above across a 5 K interstage approach, which is the
        # sink limit by the same argument used for HTHP.
        # SH HAS NO SOURCE. 5 K is carried over as the project default --
        # three independent sources converge there (Wang Table 6, Fedele
        # Sec. 2.1, Bitzer p. 13). SAY SO in any write-up.
        SH_win=(5.0, 10.0), SC_win=(0.0, 5.0), eta=0.70,
        mark="R14", sink_rise_K=None, sink_approach_K=None,
    ),
    # ------------------------------------------- cascade bottom stage --
    # Gimenez-Prades, Udroiu, Navarro-Esbri and Mota-Babiloni (2025),
    # "Thermodynamic Evaluation of Low-GWP A1 Refrigerants for Ultra-Low
    # Temperature Refrigeration Applications", Energies 18(16) 4428.
    # DOI 10.3390/en18164428. Section 2.3.
    #
    # R-23 IS THEIR LOW-TEMPERATURE-STAGE BASELINE, named and pure, which
    # is why it is the mark here. That paper's role is to say what T_evap a
    # real R-23 bottom stage runs at, and what SH, SC and approach go with
    # it. As everywhere else in this project we model ONE stage; the
    # cascade's upper stage (their R-448A, condensing at 35 C) is not
    # modelled, because a cascade COP and a single-stage COP are not
    # comparable.
    #
    # WHAT IS THEIRS:  T_evap -70 C, the coldest of their three LTS
    #                  evaporation temperatures (-70, -60, -50 C);
    #                  SH 7 K; SC 2 K; the 5 K LTS-condensation to
    #                  HTS-evaporation approach; mark = R-23.
    # WHAT IS OURS:    THE SWEEP. Their LTS condensation temperature IS
    #                  swept (their Figure 3) but the values exist only in
    #                  an image axis and in Table 2; the HTML tables are
    #                  images and the PDF and XML both refused, so the
    #                  numbers could not be read. WE CHOSE -40 to -20 C in
    #                  5 K steps. SAY SO in any write-up (Shilpa, 12/02).
    #                  eta 0.70 is also ours -- they use a
    #                  compression-ratio correlation, not a fixed value.
    #
    # The sweep bound is physics, not taste. Over -40 to -20 C the three
    # fluids this duty exists for sit at Tr 0.77 to 0.86, the same
    # refrigeration band that moved the ULT sweep off Tr 0.97.
    #
    # WHO CLEARS IT:  R-23 and R-13 pass all six criteria at all five
    # condenser points. R-116 FAILS c3_hvap, and only just: 113382 J/mol
    # at -70 C against R-23's 229153, a ratio of 0.495 where c3 needs
    # > 0.500. It misses by one percent. The duty is NOT tuned to admit
    # it -- the mark is the paper's own baseline fluid, and a weak latent
    # heat is R-116's property, not a defect in the criterion. R-116 is
    # getting its own cycle instead (Shilpa, 12/02).
    #
    # R-14 is excluded by c2: its Tc is -45.75 C, below every condenser
    # point here, so ULT stays R-14's duty alone.
    #
    # R-116 QUALIFIES. It was briefly recorded here on 12/02 as failing
    # c3 by one percent. THAT WAS WRONG, and the error is kept because it
    # is an easy one to repeat: the latent heats were taken from CoolProp's
    # PropsSI("H",...), which is MASS-specific (J/kg), while criteria.py
    # uses CP("Hmolar",...) -- MOLAR (J/mol). R-116's molar mass is 138.01
    # against R-23's 70.01, so the mass basis understated the ratio by
    # almost exactly that factor:
    #       mass  basis   R-116/R-23 = 0.495   would FAIL
    #       MOLAR basis   R-116/R-23 = 0.975   PASSES
    # R-13 is 0.935 and also passes. R-14 at 0.472 is the only genuine c3
    # failure here, and c2 excludes it anyway.
    # The 12/02 screen settles it: R-116 took 20 CASCADE_LOW rows, 10 per
    # method, every one terminating optimal.
    # SO THIS DUTY ADMITS R-23, R-13 AND R-116, and all 32 fluids qualify
    # for at least one duty.
    # This is the mass-vs-mole trap that already cost this project once on
    # blend composition. CHECK THE BASIS BEFORE QUOTING ANY RATIO.
    "CASCADE_LOW": dict(
        T_app_C=None, T_amb_C=None, dT_K=5.0,
        T_evap_C=-70.0, T_cond_C=-30.0,
        sweep="cond_direct",
        sweep_cond=[-40.0, -35.0, -30.0, -25.0, -20.0],
        # SH 7 K and SC 2 K are the paper's own, Section 2.3. This is the
        # ONLY duty in the set whose superheat has a source; the windows
        # are centred on their values.
        SH_win=(7.0, 12.0), SC_win=(0.0, 2.0), eta=0.70,
        mark="R23", sink_rise_K=None, sink_approach_K=None,
    ),
}

# Psat exists arbitrarily close to Tc, but the liquid and vapour roots merge
# and the fugacity bracket collapses before it is reached.
TC_MARGIN_K = 5.0


@dataclass
class Fluid:
    name: str                     # project key, a valid identifier
    coolprop_name: str
    pure: bool
    duty_group: str

    Tc_K: float
    Pc_Pa: float
    omega: float
    MW_kg_mol: float
    Ttriple_K: float
    Tmin_K: float
    NBP_C: float

    # Shomate, J/mol/K, t = T/1000.  None when the fit missed the gate.
    A: Optional[float] = None
    B: Optional[float] = None
    C: Optional[float] = None
    D: Optional[float] = None
    E: Optional[float] = None
    fit_max_err_pct: Optional[float] = None

    # Antoine, log10(P[bar]) = A - B/(T[K] + C).  Initialisation only.
    antoine_A: Optional[float] = None
    antoine_B: Optional[float] = None
    antoine_C: Optional[float] = None

    eos_reference: str = ""
    cas: str = ""

    @property
    def has_shomate(self) -> bool:
        return self.A is not None

    @property
    def has_antoine(self) -> bool:
        return self.antoine_A is not None

    @property
    def usable(self) -> bool:
        return self.has_shomate and self.has_antoine

    @property
    def duty(self) -> dict:
        return DUTY[self.duty_group]

    def points(self):
        """(T_evap_C, T_cond_C, T_amb_C) for this fluid, and what was dropped.

        A condenser within TC_MARGIN_K of Tc is dropped here with a reason
        rather than being left to fail inside the solver.
        """
        d = self.duty
        mode = d["sweep"]
        if mode == "cond":
            # ambient drives the condenser; evaporator fixed by the
            # application temperature
            raw = [(d["T_evap_C"], a + d["dT_K"], a) for a in d["sweep_amb"]]
        elif mode == "evap":
            # ambient IS the heat source; condenser fixed by the heated space
            raw = [(a - d["dT_K"], d["T_cond_C"], a) for a in d["sweep_amb"]]
        else:                                   # "cond_direct"
            raw = [(d["T_evap_C"], tc, None) for tc in d["sweep_cond"]]

        Tc_C = self.Tc_K - 273.15
        keep, dropped = [], []
        for te, tc, amb in raw:
            if tc >= Tc_C - TC_MARGIN_K:
                dropped.append((tc, "T_cond %.1f C within %.0f K of Tc %.1f C"
                                % (tc, TC_MARGIN_K, Tc_C)))
            else:
                keep.append((te, tc, amb))
        return keep, dropped

    def sc_window(self, T_cond_C: float):
        """SC window at this point, capped by the condenser sink if modelled.

        The refrigerant leaving the condenser cannot approach the entering
        sink fluid closer than the approach temperature.
        """
        lo, hi = self.duty["SC_win"]
        rise = self.duty.get("sink_rise_K")
        if rise is not None:
            hi = min(hi, 0.5 * rise)
        return (min(lo, hi), hi)


def load(path: str = TABLE) -> dict:
    out = {}
    for r in json.load(open(path)):
        out[r["refrigerant"]] = Fluid(
            name=r["refrigerant"],
            coolprop_name=r["coolprop_name"],
            pure=bool(r["pure"]),
            duty_group=r["duty_group"],
            Tc_K=r["Tc_K"], Pc_Pa=r["Pc_Pa"], omega=r["omega"],
            MW_kg_mol=r["MW_g_mol"] / 1000.0,
            Ttriple_K=r["Ttriple_K"], Tmin_K=r["Tmin_K"], NBP_C=r["NBP_C"],
            A=r.get("shomate_A"), B=r.get("shomate_B"), C=r.get("shomate_C"),
            D=r.get("shomate_D"), E=r.get("shomate_E"),
            fit_max_err_pct=r.get("fit_max_err_pct"),
            antoine_A=r.get("antoine_A"), antoine_B=r.get("antoine_B"),
            antoine_C=r.get("antoine_C"),
            eos_reference=r.get("eos_reference", ""), cas=r.get("cas", ""),
        )
    for f in out.values():
        if f.fit_max_err_pct is not None and f.fit_max_err_pct > 0.05:
            f.A = f.B = f.C = f.D = f.E = None
    return out


if __name__ == "__main__":
    fl = load()
    print("%-11s %-17s %8s %8s %7s %7s  %s"
          % ("fluid", "duty", "Tc [C]", "NBP [C]", "shomate", "antoine",
             "points"))
    for f in fl.values():
        pts, dropped = f.points()
        note = "" if not dropped else "(dropped: %s)" % dropped[0][1]
        print("%-11s %-17s %8.1f %8.1f %7s %7s  %d/%d %s"
              % (f.name, f.duty_group, f.Tc_K - 273.15, f.NBP_C,
                 "yes" if f.has_shomate else "NO",
                 "yes" if f.has_antoine else "NO",
                 len(pts), len(pts) + len(dropped), note))
    n = sum(1 for f in fl.values() if f.usable)
    print("\n%d of %d fluids can build a PR package" % (n, len(fl)))
