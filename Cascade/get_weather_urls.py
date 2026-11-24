import pandas as pd
stations = pd.read_excel("Region4_USA_TMYx_EPW_Processing_locations.xlsx")

print(stations.columns.tolist())
print(len(stations))


my_cities = {
    722020: "Miami",       722430: "Houston",      722780: "Phoenix",
    722190: "Atlanta",     722950: "Los Angeles",  723860: "Las Vegas",
    724940: "San Francisco", 724060: "Baltimore",  723650: "Albuquerque",
    727930: "Seattle",     725300: "Chicago",      720533: "Boulder",
    726580: "Minneapolis", 727720: "Helena",       727450: "Duluth",
    702610: "Fairbanks",
}

# 1) rows whose WMO is one of ours
picked = stations[stations["WMO"].isin(my_cities.keys())]

# 2) of those, only the 2011-2025 file
picked = picked[picked["URL"].str.endswith("_TMYx.2011-2025.zip")]

# 3) add a plain city name column
picked = picked.assign(City=picked["WMO"].map(my_cities))

# 4) keep the useful columns and save
picked = picked[["City", "State", "WMO", "City/Station", "URL"]]
picked.to_excel("my_cities_tmyx.xlsx", index=False)

print(picked[["City", "WMO"]])
print(len(picked), "rows")    # should be 16