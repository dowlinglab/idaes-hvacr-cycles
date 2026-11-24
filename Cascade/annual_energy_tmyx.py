"""
annual_energy_tmyx.py -- annual electricity for the 16 DOE reference cities
from the steady-state optimal COP and hourly TMYx 2011-2025 dry-bulb data.

For every hour:
    T       = TMYx dry bulb, clipped to the sweep range (-30 to 50 C)
    cap(T)  = CAPACITY_KW * Q_box(T) / Q_box(T_DESIGN_C)     (rated at T_DESIGN_C)
    PLR     = LOAD_KW / cap(T)
    COP     = COP_full(T) * [1 - CD * (1 - PLR)]
    E_h     = LOAD_KW / COP                                   (1 h steps: kW = kWh)
COP_full(T) and Q_box(T) are linear interpolations of the optimal sweeps.

Basis (decisions in BREADCRUMB.md):
    CAPACITY_KW = 81.9 kW: ORNL low-temperature load (Fricke 2011, Table 6),
                  taken as the rated capacity at T_DESIGN_C.
    LOAD_KW     = PROVISIONAL constant load = 0.75 x capacity (the sweeps'
                  part-load ratio). Change once the load shape is decided.
Inputs : grid_factors_egrid2023.csv (city list), weather_tmyx/*.epw, sweep CSVs
Output : annual_energy_tmyx_results.csv
"""
import glob
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

CAPACITY_KW = 81.9
T_DESIGN_C = 35.0
LOAD_KW = 1.0 * CAPACITY_KW          # ASSUMPTION (paper): constant load = ORNL LT load 81.9 kW (Fricke 2011 Table 6), no hourly profile
CD = 0.13
T_MIN_C, T_MAX_C = -30.0, 50.0        # sweep range; colder hours held at -30 C (Fairbanks)
SHIFTS_K = [0.0, 1.5, 3.0]            # uniform warming cases

FLUIDS = ["R134a", "R1234yf", "R515B"]
CYCLES = {"Single stage": "single", "Cascade (with CO2)": "cascade"}
CITIES_CSV = os.path.join(HERE, "grid_factors_egrid2023.csv")
WEATHER_DIR = os.path.join(HERE, "weather_tmyx")
OUT_CSV = os.path.join(HERE, "annual_energy_tmyx_results.csv")


def sweep(cycle, fluid):
    if cycle == "single":
        path = os.path.join(REPO, "R1234yf", f"sweep_single_{fluid}_nolimit.csv")
    else:
        path = os.path.join(HERE, f"sweep_cascade_{fluid}_nolimit.csv")
    df = pd.read_csv(path).sort_values("ambient_C")
    return df["ambient_C"].to_numpy(), df["cop_full"].to_numpy(), df["Q_box_kW"].to_numpy()


def read_tmyx(wmo):
    files = glob.glob(os.path.join(WEATHER_DIR, f"*.{wmo}_TMYx.2011-2025.epw"))
    assert len(files) == 1, f"expected one EPW for WMO {wmo}, found {files}"
    return pd.read_csv(files[0], skiprows=8, header=None)[6].to_numpy(dtype=float)   # dry bulb, C


def annual(T_out, cycle, fluid):
    T, cop, qbox = sweep(cycle, fluid)
    T_h = np.clip(T_out, T_MIN_C, T_MAX_C)
    cap = CAPACITY_KW * np.interp(T_h, T, qbox) / np.interp(T_DESIGN_C, T, qbox)
    plr = np.minimum(LOAD_KW / cap, 1.0)
    cop_h = np.interp(T_h, T, cop) * (1.0 - CD * (1.0 - plr))
    E = (LOAD_KW * np.minimum(1.0, cap / LOAD_KW) / cop_h).sum()
    unmet = np.maximum(LOAD_KW - cap, 0.0).sum()
    return E, plr.max(), unmet


def main():
    cities = pd.read_csv(CITIES_CSV)
    rows = []
    for _, c in cities.iterrows():
        T_tmyx = read_tmyx(int(c["WMO"]))
        for shift in SHIFTS_K:
            for cycle_name, cycle in CYCLES.items():
                for fluid in FLUIDS:
                    E, plr_max, unmet = annual(T_tmyx + shift, cycle, fluid)
                    rows.append({"zone": c["zone"], "City": c["City"], "Cycle": cycle_name,
                                 "Refrigerant": fluid, "shift_K": shift,
                                 "E_kWh_per_yr": E, "Q_kWh_per_yr": LOAD_KW * 8760,
                                 "SCOP": LOAD_KW * 8760 / E, "max_PLR": plr_max,
                                 "unmet_kWh": unmet, "hours_clipped_cold": int((T_tmyx + shift < T_MIN_C).sum())})
    out = pd.DataFrame(rows)
    out.to_csv(OUT_CSV, index=False, float_format="%.4f")
    print(f"Saved {OUT_CSV} ({len(out)} rows)")
    base = out[out.shift_K == 0].pivot_table(index=["zone", "City"], columns=["Cycle", "Refrigerant"],
                                             values="E_kWh_per_yr", sort=False) / 1000
    print("Annual electricity, MWh/yr (present climate):")
    print(base.round(1).to_string())


if __name__ == "__main__":
    main()
