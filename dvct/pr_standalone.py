"""
pr_standalone.py -- Peng-Robinson properties without IDAES, any fluid, any
method.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/29/2026

What this does
    A port of compare_cp_methods_1001.py from one fluid to all of them. Same
    model, same equations, same references:

        1  Ambrose-Walton saturation pressure   Poling et al. (2001), 7-4
        2  PR h and s departure functions       Poling et al. (2001), Tbl 6-3
        3  Shomate ideal-gas Cp integration     t = T/1000
        4  IIR anchoring                        sat. liquid at 0 C:
                                                h = 200 kJ/kg, s = 1 kJ/kg/K

    NOT IDAES. The cycle uses IDAES and a different saturation route -- PR's
    own fugacity equality -- because there the pressures must come from the
    same equation that supplies the enthalpies. Here the question is
    property accuracy, and Ambrose-Walton is what the published comparison
    used.

Basis
    omega enters only through kappa in the alpha function, and the method's
    own omega is used as methods.py resolved it. The original backed omega
    out of the Linde table at Tr = 0.7; that table exists for R-32 only, so
    across 32 fluids the reference is each fluid's own equation of state.
    LIMIT: Ambrose-Walton is a corresponding-states correlation in Tc, Pc
    and omega. It is NOT the cubic's own saturation line. The two differ,
    and the published comparison used Ambrose-Walton, so this does too.
    LIMIT: no pressure drops, as everywhere else in this project.
Outputs
    PRMethod(params) -> object with saturation_pressure, hf/hg, sf/sg.
    python pr_standalone.py writes data/sat_curves.csv.
Run
    python pr_standalone.py
"""
from __future__ import annotations

import json
import os
import warnings

import numpy as np
from CoolProp.CoolProp import PropsSI

warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
# WRITES GO TO $DVCT_OUT WHEN IT IS SET; READS ALWAYS COME FROM data/.
# A verification run can therefore see the real inputs and cannot touch
# them. Unset, everything behaves exactly as before. (Shilpa, 12/02.)
#     DVCT_OUT=verify_out python <this file>
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "sat_curves.csv")

R = 8.3144598           # J/mol/K. The R-32 scripts used 8.314, 0.0055 % low.
u, w = 2.0, -1.0        # Peng-Robinson
OMEGA_A, OMEGA_B = 0.45724, 0.07780

# The three standard reference states, in the order REFPROP lists them and
# in the order they are tried here. Each fixes h and s for the SATURATED
# LIQUID at one temperature, so a fluid whose critical point is below that
# temperature has no such state and the next one is tried.
#
#   IIR      h = 200 kJ/kg, s = 1.0 kJ/kg/K   at   0 C
#   ASHRAE   h = 0,         s = 0             at -40 C
#   NBP      h = 0,         s = 0             at the normal boiling point
#
# R-14 is the only fluid in the 32 that needs this: Tc = 227.4 K = -45.8 C,
# below BOTH 0 C and -40 C. CoolProp refuses IIR and ASHRAE for it with
# "Temperature to QT_flash may not be above the numerical critical point"
# and accepts NBP, which is the check that this chain is the standard
# practice and not a local invention.
#
# name, T [K] (None = the method's own normal boiling point), h, s
REF_STATES = (("IIR", 273.15, 200.0, 1.0),
              ("ASHRAE", 233.15, 0.0, 0.0),
              ("NBP", None, 0.0, 0.0))
P_ATM = 101325.0        # Pa, the NBP defining pressure

# Origin of the ideal-gas integrals. NOT the reference state: it is an
# arbitrary lower limit that cancels exactly against the anchor offset, and
# it stays fixed when the reference state changes. The original used 273.15
# for both and the two were easy to confuse, which is why they are named
# apart here.
T_INT0 = 273.15


class PRMethod:
    """One method's PR model for one fluid.

    mw is in g/mol, NOT kg/mol: the ideal-gas and departure terms are J/mol,
    so dividing by g/mol lands h in kJ/kg and s in kJ/kg/K, which is the unit
    the IIR reference state is quoted in and the unit every figure in this
    project uses. Dividing by kg/mol instead gives J/kg, the anchor offsets
    stop cancelling against H_REF, and the error runs to five orders of
    magnitude -- which is how this was caught, against the committed R-32
    table.
    """

    def __init__(self, name, Tc, Pc, omega, shomate, mw_g_mol, label=""):
        self.name = name
        self.Tc, self.Pc, self.omega = float(Tc), float(Pc), float(omega)
        self.A, self.B, self.C, self.D, self.E = (float(x) for x in shomate)
        self.mw = float(mw_g_mol)
        self.label = label or name
        self.kappa = (0.37464 + 1.54226 * self.omega
                      - 0.26992 * self.omega ** 2)
        self.b = OMEGA_B * R * self.Tc / self.Pc
        # Anchoring is lazy and the chain is tried on first use, so that a
        # fluid which cannot be anchored still has a SATURATION PRESSURE --
        # which does not depend on the anchor at all. Doing this eagerly cost
        # R-14 its whole curve on the first run.
        self._off = None
        self.anchor = None

    def T_nbp(self):
        """The method's own normal boiling point [K], from its own Psat.

        Its own, not the real one: a method that puts the boiling point in
        the wrong place should be anchored where IT thinks the liquid boils,
        or the anchor would import information the method did not predict.
        """
        from scipy.optimize import brentq
        g = lambda T: np.log(self.saturation_pressure(T) / P_ATM)
        return brentq(g, 0.3 * self.Tc, 0.999 * self.Tc, xtol=1e-8)

    def set_anchor(self, want):
        """Force one named reference state. Raises if it is not attainable.

        Used to hold every method of a fluid on the SAME reference state as
        the Helmholtz curve it is scored against. h and s are offsets from a
        reference, so two curves anchored differently sit on different
        vertical axes and the difference between them is not an error.
        """
        self._off, self.anchor = None, None
        self._anchor(want=want)

    def _anchor(self, want=None):
        """First reference state the fluid actually has. REFPROP's order."""
        for name, T0, h0, s0 in REF_STATES:
            if want is not None and name != want:
                continue
            try:
                T0 = self.T_nbp() if T0 is None else T0
                if not T0 < self.Tc:
                    continue
                P0 = self.saturation_pressure(T0)
                off = (h0 - self._h_mass(T0, P0, "liquid"),
                       s0 - self._s_mass(T0, P0, "liquid"))
                if not all(np.isfinite(v) for v in off):
                    continue
            except (ValueError, ArithmeticError) as e:
                # Deliberately NOT a bare except. A bare one here swallowed a
                # NameError and reported it as "no fluid has a reference
                # state" -- a code fault wearing a physics result's clothes.
                # Only the two failures a real fluid can produce are caught:
                # no Z root above the critical point, and overflow in the
                # Ambrose-Walton exponent.
                del e
                continue
            self.anchor, self._off = name, off
            return
        raise ValueError("%s/%s: reference state %s is not attainable"
                         % (self.name, self.label, want or "(any)"))

    @property
    def h_off(self):
        if self._off is None:
            self._anchor()
        return self._off[0]

    @property
    def s_off(self):
        if self._off is None:
            self._anchor()
        return self._off[1]

    # ------------------------------------------- saturation pressure ----
    def saturation_pressure(self, T):
        """Ambrose-Walton. Poling et al. (2001), Sec. 7-4."""
        Tr = np.asarray(T) / self.Tc
        tau = 1.0 - Tr
        f0 = (-5.97616 * tau + 1.29874 * tau ** 1.5 - 0.60394 * tau ** 2.5
              - 1.06841 * tau ** 5) / Tr
        f1 = (-5.03365 * tau + 1.11505 * tau ** 1.5 - 5.41217 * tau ** 2.5
              - 7.46628 * tau ** 5) / Tr
        f2 = (-0.64771 * tau + 2.41539 * tau ** 1.5 - 4.26979 * tau ** 2.5
              + 3.25259 * tau ** 5) / Tr
        return self.Pc * np.exp(f0 + self.omega * f1 + self.omega ** 2 * f2)

    # --------------------------------------------- Peng-Robinson terms ---
    def a_param(self, T):
        return (OMEGA_A * R ** 2 * self.Tc ** 2
                * (1 + self.kappa * (1 - np.sqrt(T / self.Tc))) ** 2 / self.Pc)

    def dadT(self, T):
        Tr = T / self.Tc
        return (OMEGA_A * R ** 2 * self.Tc ** 2 / self.Pc
                * (-self.kappa * (1 + self.kappa * (1 - np.sqrt(Tr)))
                   / (self.Tc * np.sqrt(Tr))))

    def z_roots(self, T, P):
        a = self.a_param(T)
        A = a * P / (R ** 2 * T ** 2)
        B = self.b * P / (R * T)
        coeffs = [1.0, -(1.0 + B - u * B), A - u * B - (u - w) * B ** 2,
                  -(A * B + w * B ** 2 + w * B ** 3)]
        roots = sorted(r.real for r in np.roots(coeffs)
                       if abs(r.imag) < 1e-9 and r.real > B)
        if not roots:
            raise ValueError("%s: no Z root at T=%.4g K, P=%.4g Pa"
                             % (self.name, T, P))
        return roots, A, B

    # ---------------------------------- ideal-gas and departure terms ----
    def _int_h(self, T):
        t = T / 1000.0
        return 1000.0 * (self.A * t + self.B * t ** 2 / 2 + self.C * t ** 3 / 3
                         + self.D * t ** 4 / 4 - self.E / t)

    def _int_s(self, T):
        t = T / 1000.0
        return (self.A * np.log(t) + self.B * t + self.C * t ** 2 / 2
                + self.D * t ** 3 / 3 - self.E / (2 * t ** 2))

    def h_ideal(self, T):
        return self._int_h(T) - self._int_h(T_INT0)

    def s_ideal(self, T, P):
        return (self._int_s(T) - self._int_s(T_INT0)) - R * np.log(P / 1e5)

    def _departure(self, T, P, phase):
        """PR h and s departures. Poling et al. (2001), Table 6-3."""
        a = self.a_param(T)
        da = self.dadT(T)
        roots, A, B = self.z_roots(T, P)
        Z = roots[-1] if phase == "vapor" else roots[0]
        s = np.sqrt(u ** 2 - 4.0 * w)
        log_arg = (2.0 * Z + B * (u + s)) / (2.0 * Z + B * (u - s))
        dh = R * T * (Z - 1.0) + (T * da - a) / (self.b * s) * np.log(log_arg)
        ds = R * np.log(Z - B) + da / (self.b * s) * np.log(log_arg)
        return dh, ds

    def _h_mass(self, T, P, phase):
        dh, _ = self._departure(T, P, phase)
        return (self.h_ideal(T) + dh) / self.mw

    def _s_mass(self, T, P, phase):
        _, ds = self._departure(T, P, phase)
        return (self.s_ideal(T, P) + ds) / self.mw

    # ------------------------------------- anchored saturated values -----
    def hf(self, T):
        return self._h_mass(T, self.saturation_pressure(T), "liquid") + self.h_off

    def hg(self, T):
        return self._h_mass(T, self.saturation_pressure(T), "vapor") + self.h_off

    def sf(self, T):
        return self._s_mass(T, self.saturation_pressure(T), "liquid") + self.s_off

    def sg(self, T):
        return self._s_mass(T, self.saturation_pressure(T), "vapor") + self.s_off


# ------------------------------------------------------------ reference --
def curve_window(f, lo_frac=0.55, hi_frac=0.999):
    """Temperature span for a saturation curve.

    0.999 Tc, NOT 0.98. THIS WAS SETTLED ON 09/29 AND I UNDID IT. At 0.98
    the liquid and vapour branches are still 0.2 kJ/kg/K apart, so a dome
    drawn from this window gets a straight line across its top and looks
    flat-topped. At 0.999 the gap closes and the dome comes to a point,
    which is what compare_cp_methods_1001.py has used since 09/29 -- see
    its build_dome() note and the breadcrumb entry for that date.

    The last few points ARE the least reliable, because Ambrose-Walton and
    the cubic both degrade as the roots merge. That is a reason to treat
    them carefully, not a reason to truncate the curve and mislead the eye.
    """
    Tc = f["Tc_K"]
    lo = max(lo_frac * Tc, f["Tmin_K"] + 1.0, f["Ttriple_K"] + 1.0)
    return lo, hi_frac * Tc


def reference_state(cpn):
    """The first standard reference state this fluid has, and set CoolProp
    to it.

    The same chain the PR rows use, so that the reference curve and the
    curves scored against it share a vertical axis. CoolProp refuses a state
    the fluid does not have -- for R-14 it refuses both IIR and ASHRAE with
    "Temperature to QT_flash may not be above the numerical critical point"
    -- which is the chain validating itself against the reference
    implementation rather than against our own guess.
    """
    import CoolProp.CoolProp as C
    for name, _, _, _ in REF_STATES:
        try:
            C.set_reference_state(cpn, name)
            PropsSI("H", "P", P_ATM, "Q", 0, cpn)
            return name
        except Exception:
            continue
    C.set_reference_state(cpn, "DEF")
    return "DEF"


def helmholtz_sat(cpn, T):
    """Reference saturation state: P [bar], hf/hg [kJ/kg], sf/sg [kJ/kg/K]."""
    return dict(Psat_bar=PropsSI("P", "T", T, "Q", 1, cpn) / 1e5,
                hf=PropsSI("H", "T", T, "Q", 0, cpn) / 1e3,
                hg=PropsSI("H", "T", T, "Q", 1, cpn) / 1e3,
                sf=PropsSI("S", "T", T, "Q", 0, cpn) / 1e3,
                sg=PropsSI("S", "T", T, "Q", 1, cpn) / 1e3)


def main(n=60):
    import csv
    import methods as M

    fl = {r["refrigerant"]: r for r in
          json.load(open(os.path.join(DATA, "fluids_1120.json")))}
    meth = M.load()
    EXTRA_CPN = {"R1234zeZ": "R1234ze(Z)"}
    EXTRA_MW = {"R1234zeZ": 114.0416}       # g/mol

    rows = []
    built = skipped = 0
    for name, byname in sorted(meth.items()):
        rec = fl.get(name)
        cpn = rec["coolprop_name"] if rec else EXTRA_CPN.get(name)
        mw = rec["MW_g_mol"] if rec else EXTRA_MW.get(name)
        if not cpn or not mw:
            continue
        ref_rec = rec or {"Tc_K": PropsSI("Tcrit", cpn),
                          "Tmin_K": PropsSI("Tmin", cpn),
                          "Ttriple_K": PropsSI("Ttriple", cpn)}
        lo, hi = curve_window(ref_rec)
        T = np.linspace(lo, hi, n)

        # One reference state per FLUID, chosen by the real fluid and then
        # imposed on every method of it. h and s are offsets from a reference,
        # so a method anchored elsewhere is not on the same axis and the gap
        # to the reference curve would not be an error.
        anchor = reference_state(cpn)
        if anchor != "IIR":
            print("  %-10s reference state %s (no saturated liquid at the "
                  "IIR temperature)" % (name, anchor))

        # the reference curve, once per fluid
        for x in T:
            try:
                rows.append(dict(fluid=name, method="Helmholtz",
                                 source="reference", T_K=round(float(x), 4),
                                 anchor=anchor,
                                 **_round(helmholtz_sat(cpn, x))))
            except Exception:
                pass

        for mname, p in sorted(byname.items()):
            try:
                m = PRMethod(name, p.Tc_K, p.Pc_Pa, p.omega, p.shomate(), mw,
                             label=mname)
                m.set_anchor(anchor)
            except Exception as e:
                # The saturation pressure needs no anchor, so a row that
                # cannot reach the fluid's reference state still contributes
                # its Psat curve. Its h and s are left blank rather than
                # quoted against an axis it is not on.
                print("  %-10s %-22s no %s anchor, Psat only"
                      % (name, mname, anchor))
                m = PRMethod(name, p.Tc_K, p.Pc_Pa, p.omega, p.shomate(), mw,
                             label=mname)
                m.anchor = None
            kept = 0
            for x in T:
                # Above a row's OWN critical temperature there is no
                # saturation state, and Ambrose-Walton's tau**1.5 goes
                # complex. A predicted Tc below the real one therefore
                # truncates that row's dome, which is part of the finding --
                # so the point is dropped, not clamped.
                if x >= m.Tc - 0.01:
                    continue
                try:
                    vals = dict(Psat_bar=float(m.saturation_pressure(x)) / 1e5)
                    if m.anchor is not None:
                        vals.update(hf=m.hf(x), hg=m.hg(x),
                                    sf=m.sf(x), sg=m.sg(x))
                    if not all(np.isfinite(v) for v in vals.values()):
                        continue
                except Exception:
                    continue
                rows.append(dict(fluid=name, method=mname, source="PR",
                                 T_K=round(float(x), 4),
                                 anchor=m.anchor or "", **_round(vals)))
                kept += 1
            built += 1
            if kept < n:
                print("  %-10s %-22s %d of %d points (Tc = %.1f K)"
                      % (name, mname, kept, n, m.Tc))

    with open(OUT, "w", newline="") as fh:
        wtr = csv.DictWriter(fh, fieldnames=["fluid", "method", "source",
                                             "T_K", "Psat_bar", "hf", "hg",
                                             "sf", "sg", "anchor"])
        wtr.writeheader()
        wtr.writerows(rows)
    print("\n%d rows -> %s" % (len(rows), OUT))
    print("%d method curves built, %d skipped" % (built, skipped))


def _round(d):
    return {k: round(float(v), 6) for k, v in d.items()}


if __name__ == "__main__":
    main()
