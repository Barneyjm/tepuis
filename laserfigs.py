"""Data for the laser figures on the page: docs/laser.json and docs/img/laser-relief.png.

    uv run python laserfigs.py       # after correct.py fit/apply

- map: laser shots around Roraima and Kukenán, coloured on the page by laser minus radar height,
  over a grey relief image of the same box (docs/img/laser-relief.png)
- profiles: for each tepui in PROFILES, one laser track across it: laser, Copernicus, and Copernicus after the correction
- bars: highest point before and after the correction, for plateaus whose top rose by 100 m or more
"""
import json, os
os.environ.setdefault("PROJ_NETWORK", "ON")   # geoid grid for laser heights; must be set before pyproj loads
import numpy as np, pandas as pd
from PIL import Image
from pyproj import Transformer
import atlas, correct, mosaic as m

BOX = (5.10, 5.30, -60.90, -60.66)          # lat0, lat1, lon0, lon1: Roraima and Kukenán
# tepuis offered in the profile switch: three big corrections, and one where the radar was already right
PROFILES = [(31, "Roraima"), (62, "Kukenán"), (4, "Auyán-tepui"), (1, "Sarisariñama")]
GAP = 0.5                                   # km: a longer gap between shots (cloud) splits a track


def rc(lat, lon):
    return int(round((m.LAT_TOP - lat) * 3600)), int(round((lon - m.LON_LEFT) * 3600))


def relief(z):
    """Grey hillshade, light from the north-west, that reads on light and dark pages."""
    gy, gx = np.gradient(z.astype(float), 30.0)
    slope = np.arctan(np.hypot(gx, gy)); aspect = np.arctan2(-gx, gy)
    az, alt = np.radians(315), np.radians(40)
    s = np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect)
    return Image.fromarray((np.clip(s, 0, 1) * 150 + 70).astype(np.uint8))


def track(n, name, shots):
    """The laser track that best shows plateau n's walls: one beam of one pass, from lowland up onto the
    summit (and down again if it can), scored by shots on top, height climbed and lowland at both ends."""
    best, coslat = None, np.cos(np.radians(5.5))
    for (ps, beam), g in shots.groupby(["pass", "beam"]):
        if g.on.sum() < 10: continue
        g = g.sort_values("lat", ascending=False)
        step = np.hypot(np.diff(g.lat), np.diff(g.lon) * coslat) * 111.2
        for seg in np.split(np.arange(len(g)), np.where(step > GAP)[0] + 1):
            t = g.iloc[seg]
            on = np.where(t.on.values)[0]
            if len(on) < 10: continue
            a, b = max(on[0] - 60, 0), min(on[-1] + 60, len(t) - 1)   # up to ~3-4 km of lowland either side
            t = t.iloc[a:b + 1]
            ends = (on[0] - a >= 10) + (b - on[-1] >= 10)
            if not ends: continue
            climb = t.H.max() - t.H.min()
            score = min(len(on), 150) * min(1.0, climb / 600) * (1 if ends == 2 else 0.6)
            if best is None or score > best[0]: best = (score, ps, t)
    if best is None: print("no track for", n); return None
    _, ps, p = best
    rr = np.array([rc(a, b) for a, b in zip(p.lat, p.lon)])
    cz = correct.correction_window(rr[:, 0].min(), rr[:, 0].max() + 1, rr[:, 1].min(), rr[:, 1].max() + 1)
    corr = cz[rr[:, 0] - rr[:, 0].min(), rr[:, 1] - rr[:, 1].min()]
    km = np.r_[0, np.cumsum(np.hypot(np.diff(p.lat), np.diff(p.lon) * coslat) * 111.2)]
    inst = "ICESat-2" if ps.startswith("is2") else "GEDI"
    return dict(n=n, name=name, inst=inst, km=np.round(km, 2).tolist(), laser=np.round(p.H, 0).astype(int).tolist(),
                dem=np.round(p.dem, 0).astype(int).tolist(), corrected=np.round(p.dem + corr, 0).astype(int).tolist(),
                start=[round(p.lat.iloc[0], 4), round(p.lon.iloc[0], 4)], end=[round(p.lat.iloc[-1], 4), round(p.lon.iloc[-1], 4)], **{"pass": ps})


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

    prof = [track(n, name, ror if n == 31 else correct.laser(n, lab, egm)) for n, name in PROFILES]
    prof = [p for p in prof if p]

    df = pd.read_csv(m.D / "plateaus.csv")
    b = df[(df.within == 0) & (df.top_m - df.top_m_dem >= 100)].sort_values("top_m", ascending=False)
    bars = [dict(n=int(r.n), name=r.name if isinstance(r.name, str) else "", off=int(r.laser_offset_m),
                 top_dem=int(r.top_m_dem), top=int(r.top_m)) for r in b.itertuples()]

    json.dump(dict(box=BOX, pts=pts, profiles=prof, bars=bars), open("docs/laser.json", "w"), separators=(",", ":"))
    print(len(pts), "shots,", [(p["name"], len(p["km"]), p["pass"]) for p in prof], len(bars), "bars")


if __name__ == "__main__":
    main()
