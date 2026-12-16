"""Grade detected plateaus and print summary statistics for the report."""
import numpy as np, pandas as pd
import detect as d
df = pd.read_csv(d.D / "plateaus.csv")
RIM, DROP = 0.25, 400
df["grade"] = np.where((df.rim_cliff >= RIM) & (df.drop_m >= DROP), "clear", "possible")
df.to_csv(d.D / "plateaus.csv", index=False)
top = df[df.within == 0]
for g in ("clear", "possible"):
    t = top[top.grade == g]
    print(f"{g}: {len(t)} plateaus, {t.area_km2.sum():.0f} km2, median {t.area_km2.median():.1f} km2")
c = df[df.grade == "clear"]
lab = np.load(d.D / "plateau_labels180.npy")
lat, dx, dy = d.geo(lab.shape)
union = ((lab > 0) * (dx * dy)[:, None]).sum()
print(f"top-level area: listed {top.area_km2.sum():.0f} km2, union of outlines {union:.0f} km2")
print("\nsensitivity of the clear grade (top-level plateaus):")
for rim in (0.20, 0.25, 0.30):
    for drop in (300, 400, 500):
        t = top[(top.rim_cliff >= rim) & (top.drop_m >= drop)]
        big = t[t.area_km2 >= 500]
        print(f"  rim>={rim:.2f} drop>={drop}: {len(t):3d} plateaus, {t.area_km2.sum():5.0f} km2, {len(big)} over 500 km2 hold {big.area_km2.sum() / max(t.area_km2.sum(), 1):.0%}")
print("all clear incl. summits inside massifs:", len(c))
print("\nsize classes (top-level, clear):")
t = top[top.grade == "clear"]
for lo, hi in [(1, 5), (5, 25), (25, 100), (100, 500), (500, 5000)]:
    s = t[(t.area_km2 >= lo) & (t.area_km2 < hi)]
    print(f"  {lo:>4}-{hi:<5} km2: {len(s):3d}  ({s.area_km2.sum():6.0f} km2)")
print("\nrim level histogram (clear, all levels incl. summits inside):")
h, e = np.histogram(c.rim_level_m, bins=range(500, 3001, 100))
for n, lo in zip(h, e[:-1]): print(f"  {lo:4d} {'#' * n}")
print("\nlargest 15 (top-level):")
print(top.sort_values("area_km2", ascending=False).head(15)[["n","lat","lon","area_km2","rim_level_m","top_m","drop_m","rim_cliff","flat_top","grade"]].to_string(index=False))
