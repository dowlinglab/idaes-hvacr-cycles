import os
import zipfile
import urllib.request
import pandas as pd

cities = pd.read_excel("my_cities_tmyx.xlsx")
os.makedirs("weather_tmyx", exist_ok = True)

for _, row in cities.iterrows():
    url = row["URL"]
    zip_path = os.path.join("weather_tmyx", url.split("/")[-1])

    print("Downloading", row["City"])
    urllib.request.urlretrieve(url,zip_path)

    with zipfile.ZipFile(zip_path) as z:
        for name in z.namelist():
            if name.endswith(".epw"):
                z.extract(name,"weather_tmyx")
print("Done")
