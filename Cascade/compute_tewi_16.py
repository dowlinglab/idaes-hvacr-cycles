"""
compute_tewi_16.py -- TEWI for the 16 DOE reference cities.

    TEWI = sum over refrigerants [ GWP*m*L*n + GWP*m*(1 - alpha) ] + E*beta*n
    (cascade: hot-loop fluid + R-744; single stage: one fluid)

Inputs
    E    : annual_energy_tmyx_results.csv (present climate, shift 0 K)
    beta : grid_factors_egrid2023.csv (EPA eGRID2023 rev2, subregion CO2e output rate)
    m    : specific charge x capacity; 2 kg/kW (HFC/HFO), 1 kg/kW (CO2)
           (Bellos & Tzivanidis 2019, Appl. Sci. 9(4) 790, Sec. 2.2.2); capacity 81.9 kW (ORNL)
    L, n, alpha : 10 %/yr, 15 yr, 70 % (IPCC 2019 Refinement, Vol. 3, Ch. 7, Table 7.9)
    GWP  : IPCC AR6, 100 yr; R-515B = 0.911*1.37 + 0.089*3600
Output
    tewi_outputs/tewi_16cities_results.csv
"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
CAPACITY_KW = 81.9
SPECIFIC_CHARGE = {"HFC": 2.0, "CO2": 1.0}       # kg per kW
LEAK_RATE, LIFETIME_YR, RECOVERY = 0.10, 15, 0.70
GWP = {"R134a": 1530.0, "R1234yf": 0.501, "R515B": 0.911 * 1.37 + 0.089 * 3600.0, "CO2": 1.0}
OUT = os.path.join(HERE, "tewi_outputs", "tewi_16cities_results.csv")


def charges(cycle, fluid):
    """(refrigerant, kg) pairs in this system."""
    hot = (fluid, SPECIFIC_CHARGE["HFC"] * CAPACITY_KW)
    if cycle.startswith("Cascade"):
        return [hot, ("CO2", SPECIFIC_CHARGE["CO2"] * CAPACITY_KW)]
    return [hot]


def main():
    energy = pd.read_csv(os.path.join(HERE, "annual_energy_tmyx_results.csv"))
    energy = energy[energy["shift_K"] == 0.0]
    beta = pd.read_csv(os.path.join(HERE, "grid_factors_egrid2023.csv")).set_index("City")["beta_kg_per_kWh"]
    rows = []
    for _, r in energy.iterrows():
        leaks = eol = 0.0
        for ref, m in charges(r["Cycle"], r["Refrigerant"]):
            leaks += GWP[ref] * m * LEAK_RATE * LIFETIME_YR
            eol += GWP[ref] * m * (1.0 - RECOVERY)
        elec = r["E_kWh_per_yr"] * beta[r["City"]] * LIFETIME_YR
        rows.append({"zone": r["zone"], "City": r["City"], "Cycle": r["Cycle"], "Refrigerant": r["Refrigerant"],
                     "E_kWh_per_yr": r["E_kWh_per_yr"], "beta_kg_per_kWh": beta[r["City"]],
                     "leaks_t": leaks / 1000, "end_of_life_t": eol / 1000, "electricity_t": elec / 1000,
                     "TEWI_t": (leaks + eol + elec) / 1000})
    out = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    out.to_csv(OUT, index=False, float_format="%.3f")
    print(f"Saved {OUT} ({len(out)} rows)")
    print(out.pivot_table(index=["zone", "City"], columns=["Cycle", "Refrigerant"], values="TEWI_t",
                          sort=False).round(0).to_string())


if __name__ == "__main__":
    main()
