"""
compare_cp_methods_R1234zeZ_1029.py -- R-1234ze(Z) property comparison with
the 10/26 SPGP delivery added.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 10/29/2026

What this does
    The 10/08 comparison widened from two series to four:

        Helmholtz (CoolProp)      Akasaka & Lemmon fundamental EoS
        PR (REFPROP params)       cubic, Tc/Pc/omega from R1234ZEZ.FLD
        PR / SPGP direct 10/26    cubic, fp_direct_1026
        PR / SPGP recon  10/26    cubic, fp_recon_1026

    Four figures: p-T, p-h, T-s, and an ideal-gas Cp panel. The Cp panel is
    where the three cubics actually differ -- they share the same PR
    machinery and differ only in Tc, Pc, omega and Shomate A-E.

    No deviation plot (Shilpa, 10/29). The BIAS/AAD table in report() is
    the quotable form of the same comparison.

WHY A NEW FILE RATHER THAN EDITS
    compare_cp_methods_R1234zeZ_1008.py is verified and its figures are
    cited. This script IMPORTS it and reuses its machinery verbatim --
    PRMethod, the 64 Fedele points, the Shomate fit to the Akasaka-Lemmon
    Cp, the IIR anchoring. Nothing in the 10/08 file is modified or
    retyped, so its verification still stands and `diff` is not needed to
    see what changed: everything here is additive.

WHERE THE SPGP PARAMETERS COME FROM
    phase_1_cubic_eos_validation_refstate_R1234zeZ_1008.py, the single
    place parameters are entered. Not retyped here.

    Both rows carry their OWN acentric factor, supplied by the 10/26 sheet
    (direct 0.309, recon 0.288). PRMethod takes omega explicitly, so the
    fallback _omega_from_experiment() is never reached.

    DISCREPANCY TO RAISE WITH FATHYA: for fp_recon the sheet gives both
    omega 0.288 and pvap 1047.986 mmHg, but deriving omega from that pvap
    the way every R-32 SPGP row was done gives 0.4907. Your three
    independent derivations for this fluid all sit near 0.326 (REFPROP
    0.32684, Fedele Wagner fit 0.3257, Pitzer from the experimental table
    0.325795), so 0.288 is low and 0.4907 is high against all three.

WHAT IS AND IS NOT SCORED AGAINST EXPERIMENT
    Pressure is scored against the 64 measured points -- experiment is the
    arbiter for all four series. Enthalpy and entropy have no experimental
    counterpart in this reference, so the cubics are scored against
    Helmholtz and the tables say so. That is model-to-model and must not
    be quoted as agreement with experiment.

Outputs
    pT_diagram_R1234zeZ_1029.png
    ph_diagram_R1234zeZ_1029.png
    ts_diagram_R1234zeZ_1029.png
    cp0_R1234zeZ_1029.png
    compare_cp_methods_R1234zeZ_1029.xlsx
Run
    python compare_cp_methods_R1234zeZ_1029.py 2>&1 | tee compare_cp_methods_R1234zeZ_1029.log
"""
import sys
sys.path.insert(0, "/mnt/user-data/outputs")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# The 10/08 module, imported not copied. Its plots and report run only
# under __main__, so importing it builds the data and the machinery and
# nothing else.
import compare_cp_methods_R1234zeZ_1008 as B
from compare_cp_methods_R1234zeZ_1008 import (
    PRMethod, PR_ROW, CP, FLUID, MW, T_MIN, _MAXREL,
    E_T, E_P, E_TC, E_LAB, S_T, S_P, S_SRC, S_TC, SUB_I,
    pr as PR_NIST, pr_dome, helm_dome, cp0_eos,
)

# Parameters come from the one file that holds them.
from phase_1_cubic_eos_validation_refstate_R1234zeZ_1008 import METHODS

SPGP_KEYS = [("SPGP direct 10/26", "fp_direct_1026"),
             ("SPGP recon 10/26",  "fp_recon_1026")]


def build(label, key):
    """One PRMethod from the parameter file. Pc is stored in Pa there."""
    p = METHODS[key]
    return PRMethod(name=label, Pc_bar=p["Pc"] / 1e5, Tc=p["Tc"],
                    A=p["A"], B=p["B"], C=p["C"], D=p["D"], E=p["E"],
                    omega=p["omega"])


# Palette matched to the R-32 COP figures (plot_cop_1026_paper_1029.py), so
# the same method occupies the same colour across both fluids:
#     Helmholtz           black, thick       the reference curve
#     PR / NIST slot      #2a78d6  blue      here, the REFPROP row
#     SPGP direct 10/26   #8e44ad  purple
#     SPGP recon  10/26   #c0392b  red
# label, PRMethod, dome, colour, linestyle, marker
CUBICS = [("PR (REFPROP params)", PR_NIST, pr_dome, "#2a78d6", "-", "s")]
for lab, key in SPGP_KEYS:
    m = build(lab, key)
    CUBICS.append((lab, m, m.build_dome(),
                   "#8e44ad" if "direct" in lab else "#c0392b",
                   "-", "v" if "direct" in lab else "P"))


# =============================================================================
# Report
# =============================================================================

def report():
    print("\n" + "=" * 78)
    print("  PARAMETERS")
    print("=" * 78)
    print(f"   {'series':<24}{'Tc [K]':>10}{'Pc [bar]':>11}{'omega':>10}"
          f"{'Cp0(300K)':>12}")
    for lab, m, _, _, _, _ in CUBICS:
        t = 300.0 / 1000.0
        cp = m.A + m.B * t + m.C * t * t + m.D * t ** 3 + m.E / t ** 2
        print(f"   {lab:<24}{m.Tc:>10.3f}{m.Pc / 1e5:>11.4f}"
              f"{m.omega:>10.6f}{cp:>12.3f}")
    print(f"   {'Akasaka-Lemmon Cp0':<24}{423.27:>10.3f}{35.306:>11.4f}"
          f"{0.326839:>10.6f}{float(cp0_eos(300.0)[0]):>12.3f}")
    print("   (Cp0 in J/mol/K. The 4R floor for a non-linear polyatomic is "
          f"{4 * 8.3144598:.2f}.)")

    print("\n" + "=" * 78)
    print("  SATURATION PRESSURE vs EXPERIMENT  (Fedele et al. 2014, 64 points)")
    print("=" * 78)
    P = {"Helmholtz": np.array(
        [CP.PropsSI("P", "T", T, "Q", 0, FLUID) / 1e5 for T in E_T])}
    for lab, m, _, _, _, _ in CUBICS:
        P[lab] = np.array([m.saturation_pressure(T) / 1e5 for T in E_T])

    print(f"   {'method':<24}{'BIAS %':>10}{'AAD %':>10}{'max|d| %':>11}{'n':>6}")
    for lab, Pm in P.items():
        d = 100.0 * (Pm - E_P) / E_P
        print(f"   {lab:<24}{d.mean():>10.3f}{np.abs(d).mean():>10.3f}"
              f"{np.abs(d).max():>11.3f}{len(d):>6}")
    print("   BIAS% and AAD% use Fedele et al. Table 4's definitions, so these")
    print("   are directly comparable to the seven correlations scored there.")

    print(f"\n   {'method':<24}{'lab':<10}{'BIAS %':>10}{'AAD %':>10}{'n':>6}")
    for lab, Pm in P.items():
        for site in ("ITC-CNR", "UnivPM"):
            k = E_LAB == site
            d = 100.0 * (Pm[k] - E_P[k]) / E_P[k]
            print(f"   {lab:<24}{site:<10}{d.mean():>10.3f}"
                  f"{np.abs(d).mean():>10.3f}{k.sum():>6}")

    print("\n" + "=" * 78)
    print("  ENTHALPY / ENTROPY  --  cubics vs HELMHOLTZ  (NOT vs experiment)")
    print("=" * 78)
    print("   No experimental h or s exists for R-1234ze(Z) in this reference")
    print("   data set, which is vapour pressure only.")
    H = {q: np.array([CP.PropsSI(k_, "T", T, "Q", q_, FLUID) / 1000.0
                      for T in E_T])
         for q, (k_, q_) in {"hf": ("H", 0), "hg": ("H", 1),
                             "sf": ("S", 0), "sg": ("S", 1)}.items()}
    dev = {}
    print(f"\n   {'series':<24}{'quantity':<8}{'MAE':>12}{'max|d|':>12}{'units':>10}")
    for lab, m, _, _, _, _ in CUBICS:
        vals = {"hf": np.array([m.hf(T) for T in E_T]),
                "hg": np.array([m.hg(T) for T in E_T]),
                "sf": np.array([m.sf(T) for T in E_T]),
                "sg": np.array([m.sg(T) for T in E_T])}
        dev[lab] = vals
        for q, un in (("hf", "kJ/kg"), ("hg", "kJ/kg"),
                      ("sf", "kJ/kg/K"), ("sg", "kJ/kg/K")):
            d = vals[q] - H[q]
            print(f"   {lab:<24}{q:<8}{np.abs(d).mean():>12.4f}"
                  f"{np.abs(d).max():>12.4f}{un:>10}")

    # ---- AAD % against Helmholtz, for P, h and s -----------------------
    # Requested 10/29. Same AAD definition as the pressure table above,
    # but with Helmholtz rather than experiment as the reference, so every
    # column here is model-to-model.
    #
    # READ h AND s WITH CARE. Both are anchored to the IIR reference state
    # (saturated liquid at 0 C: h = 200 kJ/kg, s = 1.00 kJ/kg/K), which is
    # an arbitrary zero. A percentage of an offset-anchored quantity is
    # offset-dependent -- shift the anchor and the percentage changes while
    # the physics does not. The kJ/kg and kJ/kg/K table above is the
    # offset-free statement. These percentages are for ranking the methods
    # against each other on a common reference, not for quoting as error.
    print("\n" + "=" * 78)
    print("  AAD % vs HELMHOLTZ  --  P, h, s")
    print("=" * 78)
    print("   AAD% = mean|100*(X_method - X_Helmholtz)/X_Helmholtz| over the")
    print("   64 experimental temperatures. h and s are IIR-anchored, so their")
    print("   percentages depend on that anchor -- see the kJ/kg table above.")
    print(f"\n   {'series':<24}{'P':>9}{'hf':>9}{'hg':>9}{'sf':>9}{'sg':>9}")
    P_h = P["Helmholtz"]
    for lab, _, _, _, _, _ in CUBICS:
        cells = [np.abs(100.0 * (P[lab] - P_h) / P_h).mean()]
        for q in ("hf", "hg", "sf", "sg"):
            cells.append(np.abs(100.0 * (dev[lab][q] - H[q]) / H[q]).mean())
        print(f"   {lab:<24}" + "".join(f"{c:>9.3f}" for c in cells))
    return P, H, dev


# =============================================================================
# Plots
# =============================================================================

def plots(P):
    # ---- 1: p-T saturation curve, with the experimental points ----------
    fig, ax = plt.subplots(figsize=(7.6, 5.6))
    rest = np.setdiff1d(np.arange(len(E_T)), SUB_I)
    ax.plot(E_TC[rest], E_P[rest], ".", ms=4, color="0.72", ls="none",
            label=f"Experimental, remaining ({len(rest)} pts)")
    ax.plot(S_TC[:-1], S_P[:-1], "o", ms=6, mfc="none", mec="b", mew=1.3,
            ls="none", label="Experimental, 19 pts (Fedele et al. 2014)")
    ax.plot(S_TC[-1], S_P[-1], "*", ms=15, mfc="none", mec="g", mew=1.5,
            ls="none", label="Critical point (Higashi et al. 2013)")
    ax.plot(helm_dome["T_C"], helm_dome["Pd"], "k-", lw=2.2,
            label="Helmholtz (CoolProp)")
    for lab, _, dome, col, ls, _ in CUBICS:
        ax.plot(dome["T_C"], dome["Pd"], color=col, lw=1.6, ls=ls, label=lab)
    ax.set_xlabel("Temperature [$^\\circ$C]")
    ax.set_ylabel("Saturation pressure [bar]")
    ax.set_title("R-1234ze(Z) saturation curve vs experimental data")
    ax.set_yscale("log")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig("pT_diagram_R1234zeZ_1029.png", dpi=150)
    plt.close(fig)

    # No deviation plot (Shilpa, 10/29). The same information is in the
    # BIAS/AAD table in report(), which is what gets quoted.

    # ---- 2 and 3: p-h and T-s domes, models only ------------------------
    # The Linde markers on the R-32 versions have no counterpart here.
    # Fedele et al. measured vapour pressure only, so nothing experimental
    # can be drawn on these axes.
    for fname, xk, yk, xlab, ylab, ttl, logy in (
            ("ph_diagram_R1234zeZ_1029.png", ("hf", "hg"), ("Pd", "Pd"),
             "h [kJ/kg]", "P [bar]", "p-h", True),
            ("ts_diagram_R1234zeZ_1029.png", ("sf", "sg"), ("T_C", "T_C"),
             "s [kJ/kg/K]", "T [$^\\circ$C]", "T-s", False)):
        fig, ax = plt.subplots(figsize=(9.6, 7.2))
        for lab, _, dome, col, ls, _ in CUBICS:
            ax.plot(np.r_[dome[xk[0]], dome[xk[1]][::-1]],
                    np.r_[dome[yk[0]], dome[yk[1]][::-1]],
                    color=col, lw=1.5, ls=ls, label=lab)
        ax.plot(np.r_[helm_dome[xk[0]], helm_dome[xk[1]][::-1]],
                np.r_[helm_dome[yk[0]], helm_dome[yk[1]][::-1]],
                "k-", lw=2.5, label="Helmholtz (CoolProp)")
        ax.set_xlabel(xlab)
        ax.set_ylabel(ylab)
        ax.set_title(f"R-1234ze(Z) {ttl} diagram: methods vs Helmholtz\n"
                     f"(no experimental {'h' if ttl == 'p-h' else 's'} "
                     f"exists for this fluid)")
        if logy:
            ax.set_yscale("log")
        ax.grid(True, which="both", ls=":", alpha=0.45)
        ax.legend(loc="lower center", fontsize=10)
        fig.tight_layout()
        fig.savefig(fname, dpi=150)
        plt.close(fig)

    # ---- 4: ideal-gas Cp ------------------------------------------------
    # The three cubics share the same PR machinery. Tc, Pc and omega set the
    # dome; Shomate A-E set everything that depends on the ideal-gas path.
    # This is the panel that separates the deliveries from your own fit.
    T = np.linspace(T_MIN, 400.0, 300)
    t = T / 1000.0
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    ax.plot(T, [float(cp0_eos(x)[0]) for x in T], "k-", lw=2.2,
            label="Akasaka & Lemmon $c_p^0$ (Planck-Einstein)")
    for lab, m, _, col, ls, _ in CUBICS:
        ax.plot(T, m.A + m.B * t + m.C * t * t + m.D * t ** 3 + m.E / t ** 2,
                color=col, lw=1.6, ls=ls, label=lab)
    ax.axhline(4 * 8.3144598, color="0.6", ls=":", lw=1.2,
               label="$4R$ floor (non-linear polyatomic)")
    ax.axvspan(238.13, 372.61, color="0.93", zorder=0)
    ax.text(0.02, 0.95, "shaded: the fitted window, 238-373 K",
            transform=ax.transAxes, fontsize=7.5, color="0.35", va="top")
    ax.set_xlabel("$T$ [K]")
    ax.set_ylabel("$c_p^0$ [J/mol/K]")
    ax.set_title("R-1234ze(Z) ideal-gas heat capacity")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.5, loc="lower right")
    fig.tight_layout()
    fig.savefig("cp0_R1234zeZ_1029.png", dpi=150)
    plt.close(fig)

    for f in ("pT_diagram", "ph_diagram", "ts_diagram", "cp0"):
        print(f"   wrote {f}_R1234zeZ_1029.png")


# =============================================================================
# Excel
# =============================================================================

def excel(P, H, dev):
    try:
        import pandas as pd
    except ImportError:
        print("\n   pandas not available -- skipping Excel export")
        return
    sat = {"T [K]": E_T, "T [C]": E_TC, "lab": E_LAB, "P_exp [bar]": E_P}
    for lab, Pm in P.items():
        sat[f"P_{lab} [bar]"] = Pm
        sat[f"dP_{lab} [%]"] = 100 * (Pm - E_P) / E_P

    hs = {"T [K]": E_T, "T [C]": E_TC}
    for q in ("hf", "hg", "sf", "sg"):
        hs[f"{q}_Helmholtz"] = H[q]
        for lab, _, _, _, _, _ in CUBICS:
            hs[f"{q}_{lab}"] = dev[lab][q]
            hs[f"d_{q}_{lab}"] = dev[lab][q] - H[q]

    par = {"quantity": ["Tc [K]", "Pc [bar]", "omega", "Shomate A",
                        "Shomate B", "Shomate C", "Shomate D", "Shomate E"]}
    for lab, m, _, _, _, _ in CUBICS:
        par[lab] = [m.Tc, m.Pc / 1e5, m.omega, m.A, m.B, m.C, m.D, m.E]
    par["notes"] = ["", "", "supplied for both 10/26 rows; see header",
                    f"REFPROP row refit max rel err {_MAXREL:.4f} %",
                    "", "", "", ""]

    out = "compare_cp_methods_R1234zeZ_1029.xlsx"
    with pd.ExcelWriter(out) as xl:
        pd.DataFrame(sat).to_excel(xl, sheet_name="saturation_pressure",
                                   index=False)
        pd.DataFrame(hs).to_excel(xl, sheet_name="h_s_vs_Helmholtz",
                                  index=False)
        pd.DataFrame(par).to_excel(xl, sheet_name="parameters", index=False)
    print(f"   wrote {out}")


# =============================================================================
if __name__ == "__main__":
    print("=" * 78)
    print("  R-1234ze(Z) property comparison -- 10/29/2026")
    print("  Helmholtz + PR/REFPROP + the two 10/26 SPGP rows")
    print("=" * 78)
    print(f"\n   experimental points : {len(E_T)}  "
          f"({E_T.min():.2f}-{E_T.max():.2f} K)")
    P, H, dev = report()
    print()
    plots(P)
    excel(P, H, dev)
    print("\n" + "=" * 78)
