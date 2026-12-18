"""Copy the inventory, control check and map into docs/ for the report page."""
import json, shutil
import pandas as pd
import controls, mosaic as m
p = pd.read_csv(m.D / "plateaus.csv")
for c in ("name", "other_names", "laser_check"):   # the page splits the CSV on commas
    p[c] = p[c].fillna("").str.replace(",", " ", regex=False)
p.to_csv("docs/plateaus.csv", index=False)
shutil.copy(m.D / "compare.json", "docs/compare.json")
shutil.copy(m.D / "map.jpg", "docs/map.jpg")
rows = []
for r in controls.run().itertuples():
    num = lambda v, f=float: None if pd.isna(v) else f(v)
    rows.append(dict(name=r.name, found=r.found, area=num(r.area_km2), pub_area=num(r.pub_area),
                     top=num(r.top_m, int), pub_h=int(r.pub_height), inside=num(r.summits_inside, int)))
json.dump(rows, open("docs/controls.json", "w"), ensure_ascii=False)
