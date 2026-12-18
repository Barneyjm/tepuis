"""Is the tepui height error a tepui thing? The same laser check on steep-walled places elsewhere.

For each site box: ICESat-2 ground segments (SlideRule, ATL08 ground photons, as in lidar.py), converted to
EGM2008, against Copernicus GLO-30 read straight from its public AWS bucket with its fill mask (FLM) and
height error mask (HEM). Passes whose flat original-radar cells disagree with the DEM by more than 15 m
(median) on the low half of the site are dropped as cloud or bad geolocation.

    uv run python steep.py fetch     # -> data/steep/<site>.parquet (laser + DEM, FLM, HEM, slope per segment)
    uv run python steep.py report    # per-site table
"""
import os, sys, time
os.environ.setdefault("PROJ_NETWORK", "ON")
import numpy as np, pandas as pd
from pathlib import Path

OUT = Path(__file__).parent / "data" / "steep"

# name: (lat0, lat1, lon0, lon1, kind). Boxes are generous; what is "top" is found from the data.
SITES = {
    "Roraima (control)":        (5.14, 5.25, -60.80, -60.70, "tepui"),
    "Uluru":                    (-25.37, -25.32, 131.00, 131.07, "inselberg"),
    "Kata Tjuta":               (-25.33, -25.27, 130.69, 130.77, "inselberg"),
    "Mount Conner":             (-25.58, -25.49, 131.85, 131.98, "mesa"),
    "Spitzkoppe":               (-21.87, -21.79, 15.14, 15.24, "inselberg"),
    "Table Mountain":           (-33.99, -33.94, 18.37, 18.44, "mesa"),
    "Drakensberg Amphitheatre": (-28.73, -28.66, 28.86, 28.96, "escarpment"),
    "Bandiagara escarpment":    (14.30, 14.45, -3.65, -3.50, "escarpment"),
    "Monument Valley":          (36.93, 37.03, -110.16, -110.04, "buttes"),
    "Shiprock":                 (36.66, 36.71, -108.87, -108.80, "volcanic neck"),
    "Devils Tower":             (44.57, 44.61, -104.74, -104.69, "volcanic neck"),
    "Yosemite Valley":          (37.70, 37.77, -119.66, -119.50, "granite walls"),
    "Grand Canyon inner gorge": (36.05, 36.15, -112.17, -112.03, "canyon"),
    "Rio de Janeiro peaks":     (-23.00, -22.93, -43.30, -43.15, "granite domes"),
    "Morro do Pai Inácio":      (-12.48, -12.43, -41.50, -41.44, "mesa"),
    "Meteora":                  (39.70, 39.74, 21.60, 21.66, "towers"),
    "Zhangjiajie":              (29.28, 29.38, 110.38, 110.48, "towers"),
    "Yangshuo karst":           (24.73, 24.83, 110.44, 110.54, "towers"),
    "Lysefjord":                (58.95, 59.07, 6.10, 6.45, "fjord walls"),
    "Mount Thor":               (66.50, 66.58, -65.45, -65.28, "rock wall"),
}


def key(name):
    return "".join(c if c.isalnum() else "_" for c in name).strip("_").lower()


def laser(box):
    import sliderule
    from sliderule import icesat2
    la0, la1, lo0, lo1 = box
    poly = [{"lon": lo0, "lat": la0}, {"lon": lo1, "lat": la0}, {"lon": lo1, "lat": la1}, {"lon": lo0, "lat": la1}, {"lon": lo0, "lat": la0}]
    parms = {"poly": poly, "srt": icesat2.SRT_LAND, "cnf": icesat2.CNF_SURFACE_LOW, "atl08_class": ["atl08_ground"],
             "len": 40, "res": 20, "ats": 20, "cnt": 5, "maxi": 6}
    for _ in range(3):
        try:
            df = icesat2.atl06p(parms); break
        except Exception as e:
            print("  retry:", e, flush=True); time.sleep(10)
    else:
        return pd.DataFrame()
    if not len(df) or "geometry" not in df: return pd.DataFrame()
    return pd.DataFrame({"lon": df.geometry.x.values, "lat": df.geometry.y.values, "h_ell": df.h_mean.values,
                         "sigma": df.h_sigma.values, "beam": df.spot.values, "pass": (df.rgt.values * 1000 + df.cycle.values).astype(int)})


def tile(lat, lon):
    """Copernicus GLO-30 tile name for the 1-degree cell whose lower-left corner holds (lat, lon)."""
    a, o = int(np.floor(lat)), int(np.floor(lon))
    return f"Copernicus_DSM_COG_10_{'N' if a >= 0 else 'S'}{abs(a):02d}_00_{'E' if o >= 0 else 'W'}{abs(o):03d}_00"


def copernicus(df):
    """DEM height, FLM code, HEM and slope (max over 3x3, degrees) for each segment."""
    import rasterio
    from rasterio.windows import from_bounds
    from scipy import ndimage as ndi
    base = "/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/{t}_DEM/{f}"
    out = {k: np.full(len(df), np.nan) for k in ("dem", "flm", "hem", "slope")}
    names = np.array([tile(a, b) for a, b in zip(df.lat, df.lon)])
    for t in np.unique(names):
        i = np.where(names == t)[0]
        la0, la1, lo0, lo1 = df.lat.values[i].min(), df.lat.values[i].max(), df.lon.values[i].min(), df.lon.values[i].max()
        layers = {}
        for k, f in (("dem", f"{t}_DEM.tif"), ("flm", f"AUXFILES/{t}_FLM.tif"), ("hem", f"AUXFILES/{t}_HEM.tif")):
            with rasterio.open(base.format(t=t, f=f)) as ds:
                pad = 3 * max(abs(ds.res[0]), abs(ds.res[1]))
                w = from_bounds(lo0 - pad, la0 - pad, lo1 + pad, la1 + pad, ds.transform).round_offsets().round_lengths()
                a = ds.read(1, window=w).astype(float); tr = ds.window_transform(w)
                if k == "dem": res = ds.res
            rr, cc = rasterio.transform.rowcol(tr, df.lon.values[i], df.lat.values[i])
            rr, cc = np.clip(rr, 0, a.shape[0] - 1), np.clip(cc, 0, a.shape[1] - 1)
            out[k][i] = a[rr, cc]
            if k == "dem":
                dy = res[1] * 111320.0; dx = res[0] * 111320.0 * np.cos(np.radians((la0 + la1) / 2))
                gy, gx = np.gradient(a, dy, dx)
                s = ndi.maximum_filter(np.degrees(np.arctan(np.hypot(gx, gy))), size=3)
                out["slope"][i] = s[rr, cc]
    for k, v in out.items(): df[k] = v
    return df


def fetch(only=None):
    import sliderule
    from pyproj import Transformer
    sliderule.init(rethrow=True)
    egm = Transformer.from_crs("EPSG:4979", "EPSG:4326+3855", always_xy=True)
    OUT.mkdir(parents=True, exist_ok=True)
    for name, (la0, la1, lo0, lo1, kind) in SITES.items():
        f = OUT / f"{key(name)}.parquet"
        if f.exists() or (only and only.lower() not in name.lower()): continue
        df = laser((la0, la1, lo0, lo1))
        if len(df):
            _, _, h = egm.transform(df.lon.values, df.lat.values, df.h_ell.values)
            df["H"] = h
            df = copernicus(df)
            df["d"] = df.H - df.dem
        df.assign(site=name, kind=kind).to_parquet(f)
        print(f"{name}: {len(df)} segments, {df['pass'].nunique() if len(df) else 0} passes", flush=True)


def load():
    parts = [pd.read_parquet(f) for f in sorted(OUT.glob("*.parquet"))]
    a = pd.concat([p for p in parts if len(p)], ignore_index=True)
    a = a[np.isfinite(a.d) & (a.dem > -100)]
    # cloud / geolocation screen: a pass must match the DEM on flat original radar
    # judged on the low ground only (DEM in the site's lower half), so a pass that crosses a shifted summit is kept
    low = a.dem <= a.groupby("site").dem.transform("median")
    flat = a[(a.flm == 2) & (a.slope < 12) & low]           # FLM 2 = original TanDEM-X radar, as in correct.py
    m = flat.groupby(["site", "pass"]).d.median()
    good = m[m.abs() < 15].index
    return a.set_index(["site", "pass"]).loc[lambda x: x.index.isin(good)].reset_index()


def report():
    a = load()
    a["radar"] = a.flm == 2
    rows = []
    for site, g in a.groupby("site", sort=False):
        f = g[g.slope < 12]
        top = f.dem >= f.dem.quantile(0.8)
        r, fl = f[f.radar], f[~f.radar]
        sh = r[r.d.abs() > 100]
        # a "block": >=2 passes, each with >=5 shifted flat radar segments, medians within 30 m of each other
        pm = sh.groupby("pass").d.agg(["size", "median"])
        pm = pm[pm["size"] >= 5]
        block = len(pm) >= 2 and (pm["median"].max() - pm["median"].min()) <= 30
        rows.append(dict(site=site, kind=g.kind.iloc[0], passes=g["pass"].nunique(), segs=len(g), flat=len(f),
                         relief=round(float(g.dem.quantile(.98) - g.dem.quantile(.02))),
                         top_radar_med=round(float(r[top[r.index]].d.median()), 1) if (top[r.index]).any() else np.nan,
                         fill_pct=round(100 * len(fl) / max(len(f), 1), 1),
                         fill_med=round(float(fl.d.median()), 1) if len(fl) else np.nan,
                         fill_off100=int((fl.d.abs() > 100).sum()),
                         radar_off100=len(sh), radar_off100_passes=int(sh["pass"].nunique()),
                         block=f"{pm['median'].median():.0f} m, {len(pm)} passes" if block else "",
                         hem_med=round(float(r.hem.median()), 1)))
    t = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(t.to_string(index=False))
    return t


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "report"
    fetch(sys.argv[2] if len(sys.argv) > 2 else None) if cmd == "fetch" else report()
