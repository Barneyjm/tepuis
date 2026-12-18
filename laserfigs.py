"""Data for the laser figures on the page: docs/laser.json and docs/img/laser-relief.png.

    uv run python laserfigs.py       # after correct.py fit/apply

- map: laser shots around Roraima and Kukenán, coloured on the page by laser minus radar height,
  over a grey relief image of the same box (docs/img/laser-relief.png)
- profile: one ICESat-2 beam across Roraima: laser, Copernicus, and Copernicus after the correction
- bars: highest point before and after the correction, for plateaus whose top rose by 100 m or more
"""
import json, os
os.environ.setdefault("PROJ_NETWORK", "ON")   # geoid grid for laser heights; must be set before pyproj loads
import numpy as np, pandas as pd
from PIL import Image
from pyproj import Transformer
import atlas, correct, mosaic as m

BOX = (5.10, 5.30, -60.90, -60.66)          # lat0, lat1, lon0, lon1: Roraima and Kukenán
PASS = "is2:29470"                          # ICESat-2 pass that crosses Roraima from lowland to lowland


def rc(lat, lon):
    return int(round((m.LAT_TOP - lat) * 3600)), int(round((lon - m.LON_LEFT) * 3600))


def relief(z):
    """Grey hillshade, light from the north-west, that reads on light and dark pages."""
    gy, gx = np.gradient(z.astype(float), 30.0)
    slope = np.arctan(np.hypot(gx, gy)); aspect = np.arctan2(-gx, gy)
    az, alt = np.radians(315), np.radians(40)
    s = np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect)
    return Image.fromarray((np.clip(s, 0, 1) * 150 + 70).astype(np.uint8))


def main():
    egm = Transformer.from_crs("EPSG:4979", "EPSG:4326+3855", always_xy=True)
    lab = np.load(m.D / "plateau_labels180.npy", mmap_mode="r")
    la0, la1, lo0, lo1 = BOX
    R0, C0 = rc(la1, lo0); R1, C1 = rc(la0, lo1)
    z = atlas.window30(R0, R1, C0, C1)
    relief(z).save("docs/img/laser-relief.png", optimize=True)

    ror = correct.laser(31, lab, egm)
    shots = pd.concat([ror, correct.laser(62, lab, egm)], ignore_index=True)
    shots = shots.drop_duplicates(["lat", "lon"])
    s = shots[(shots.lat > la0) & (shots.lat < la1) & (shots.lon > lo0) & (shots.lon < lo1)]
    s = s.sample(min(len(s), 7000), random_state=1).sort_values("d")      # shifted shots drawn last, on top
    pts = [[round(a, 5), round(b, 5), int(round(c))] for a, b, c in zip(s.lon, s.lat, s.d)]

    # profile: the beam of PASS with the most shots on the plateau, ordered north to south
    p = ror[ror["pass"] == PASS]
    beam = p[p.on].beam.value_counts().index[0]
    p = p[p.beam == beam].sort_values("lat", ascending=False)
    p = p[(p.lat > 5.12) & (p.lat < 5.28)]
    rr = np.array([rc(a, b) for a, b in zip(p.lat, p.lon)])
    cz = correct.correction_window(rr[:, 0].min(), rr[:, 0].max() + 1, rr[:, 1].min(), rr[:, 1].max() + 1)
    corr = cz[rr[:, 0] - rr[:, 0].min(), rr[:, 1] - rr[:, 1].min()]
    km = np.r_[0, np.cumsum(np.hypot(np.diff(p.lat), np.diff(p.lon) * np.cos(np.radians(5.2))) * 111.2)]
    prof = dict(km=np.round(km, 2).tolist(), laser=np.round(p.H, 0).astype(int).tolist(),
                dem=np.round(p.dem, 0).astype(int).tolist(), corrected=np.round(p.dem + corr, 0).astype(int).tolist(),
                start=[round(p.lat.iloc[0], 4), round(p.lon.iloc[0], 4)], end=[round(p.lat.iloc[-1], 4), round(p.lon.iloc[-1], 4)])

    df = pd.read_csv(m.D / "plateaus.csv")
    b = df[(df.within == 0) & (df.top_m - df.top_m_dem >= 100)].sort_values("top_m", ascending=False)
    bars = [dict(n=int(r.n), name=r.name if isinstance(r.name, str) else "", off=int(r.laser_offset_m),
                 top_dem=int(r.top_m_dem), top=int(r.top_m)) for r in b.itertuples()]

    json.dump(dict(box=BOX, pts=pts, profile=prof, bars=bars), open("docs/laser.json", "w"), separators=(",", ":"))
    print(len(pts), "shots,", len(prof["km"]), "profile shots,", len(bars), "bars")


if __name__ == "__main__":
    main()
