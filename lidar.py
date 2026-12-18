"""Check the Copernicus heights against GEDI laser altimetry, plateau by plateau.

For every top-level plateau, fetch GEDI L2A ground returns (quality-filtered) over its
bounding box plus a margin, convert them from the WGS84 ellipsoid to EGM2008 heights
(the datum Copernicus uses), and sample the 30 m DEM at each shot.

    uv run python lidar.py fetch     # GEDI shots per plateau -> data/gedi/<n>.parquet (resumable)
    uv run python lidar.py fetch_is2 # ICESat-2 segments per plateau -> data/is2/<n>.parquet (resumable)
    uv run python lidar.py summary   # per-plateau comparison -> data/lidar_check.csv

GEDI is fetched through SlideRule (slideruleearth.io), which needs a one-time GitHub
device sign-in; the token is cached in ~/.cache/sliderule.
"""
import sys, os, time
import numpy as np, pandas as pd
from scipy.ndimage import find_objects, map_coordinates
import atlas, mosaic as m

os.environ.setdefault("PROJ_NETWORK", "ON")          # EGM2008 grid from cdn.proj.org
G = m.D / "gedi"
I2 = m.D / "is2"
MARGIN = 0.03                                          # degrees around each plateau (~3 km) to catch its foot


def plateaus():
    df = pd.read_csv(m.D / "plateaus.csv")
    df = df[df.within == 0]
    lab = np.load(m.D / "plateau_labels180.npy", mmap_mode="r")
    sl = find_objects(np.asarray(lab))
    out = []
    for n in df.n:
        s = sl[n - 1]
        if s is None: continue
        lat1, lat0 = 7 - s[0].start / 600, 7 - s[0].stop / 600
        lon0, lon1 = -68 + s[1].start / 600, -68 + s[1].stop / 600
        out.append((int(n), lat0 - MARGIN, lat1 + MARGIN, lon0 - MARGIN, lon1 + MARGIN))
    return out


def fetch():
    import sliderule
    from sliderule import gedi
    sliderule.init(rethrow=True)
    G.mkdir(exist_ok=True)
    todo = [p for p in plateaus() if not (G / f"{p[0]}.parquet").exists()]
    print(len(todo), "plateaus to fetch", flush=True)
    for i, (n, la0, la1, lo0, lo1) in enumerate(todo):
        poly = [{"lon": lo0, "lat": la0}, {"lon": lo1, "lat": la0}, {"lon": lo1, "lat": la1}, {"lon": lo0, "lat": la1}, {"lon": lo0, "lat": la0}]
        for attempt in range(3):
            try:
                df = gedi.gedi02ap({"poly": poly, "degrade_flag": 0, "l2_quality_flag": 1}); break
            except Exception as e:
                print("retry", n, e, flush=True); time.sleep(10)
        else:
            continue
        if len(df) and "geometry" in df:
            df = pd.DataFrame({"lon": df.geometry.x.values, "lat": df.geometry.y.values, "h_ell": df.elevation_lm.values,
                               "sens": df.sensitivity.values, "beam": df.beam.values, "orbit": df.orbit.values,
                               "sun": df.solar_elevation.values, "time": df.index.values})
        else:
            df = pd.DataFrame(columns=["lon", "lat", "h_ell", "sens", "beam", "orbit", "sun", "time"])
        df.to_parquet(G / f"{n}.parquet")
        print(f"{i + 1}/{len(todo)} plateau {n}: {len(df)} shots", flush=True)


def fetch_is2():
    """ICESat-2 ground segments (SlideRule ATL06-SR on ATL08 ground photons, 40 m segments every 20 m) per plateau -> data/is2/<n>.parquet."""
    import sliderule
    from sliderule import icesat2
    sliderule.init(rethrow=True)
    I2.mkdir(exist_ok=True)
    todo = [p for p in plateaus() if not (I2 / f"{p[0]}.parquet").exists()]
    print(len(todo), "plateaus to fetch", flush=True)
    for i, (n, la0, la1, lo0, lo1) in enumerate(todo):
        poly = [{"lon": lo0, "lat": la0}, {"lon": lo1, "lat": la0}, {"lon": lo1, "lat": la1}, {"lon": lo0, "lat": la1}, {"lon": lo0, "lat": la0}]
        parms = {"poly": poly, "srt": icesat2.SRT_LAND, "cnf": icesat2.CNF_SURFACE_LOW, "atl08_class": ["atl08_ground"],   # ground photons only: drops cloud
                 "len": 40, "res": 20, "ats": 20, "cnt": 5, "maxi": 6}
        for attempt in range(3):
            try:
                df = icesat2.atl06p(parms); break
            except Exception as e:
                print("retry", n, e, flush=True); time.sleep(10)
        else:
            continue
        if len(df) and "geometry" in df:
            df = pd.DataFrame({"lon": df.geometry.x.values, "lat": df.geometry.y.values, "h_ell": df.h_mean.values,
                               "sens": df.h_sigma.values, "beam": df.spot.values, "orbit": df.rgt.values * 1000 + df.cycle.values,
                               "sun": np.nan, "time": df.index.values})
        else:
            df = pd.DataFrame(columns=["lon", "lat", "h_ell", "sens", "beam", "orbit", "sun", "time"])
        df.to_parquet(I2 / f"{n}.parquet")
        print(f"{i + 1}/{len(todo)} plateau {n}: {len(df)} segments", flush=True)


def shots(n, lab, egm, src=None):
    """Laser shots for plateau n (GEDI, or ICESat-2 with src=I2) with EGM2008 height, DEM height and whether they fall on the plateau.
    "orbit" identifies a pass: GEDI orbit, or ICESat-2 track*1000+cycle."""
    df = pd.read_parquet((src or G) / f"{n}.parquet")
    if not len(df): return df
    df["H"] = egm.transform(df.lon.values, df.lat.values, df.h_ell.values)[2]
    R0, R1 = int((7 - df.lat.max()) * 3600) - 2, int((7 - df.lat.min()) * 3600) + 3
    C0, C1 = int((df.lon.min() + 68) * 3600) - 2, int((df.lon.max() + 68) * 3600) + 3
    w = atlas.window30(R0, R1, C0, C1)
    df["dem"] = map_coordinates(w, [(7 - df.lat.values) * 3600 - R0 - 0.5, (df.lon.values + 68) * 3600 - C0 - 0.5], order=1)
    df["on"] = lab[((7 - df.lat.values) * 600).astype(int), ((df.lon.values + 68) * 600).astype(int)] == n
    df["d"] = df.H - df.dem
    return df


def summary():
    from pyproj import Transformer
    egm = Transformer.from_crs("EPSG:4979", "EPSG:4326+3855", always_xy=True)
    lab = np.load(m.D / "plateau_labels180.npy", mmap_mode="r")
    pl = pd.read_csv(m.D / "plateaus.csv").set_index("n")
    rows = []
    for n, *_ in plateaus():
        f = G / f"{n}.parquet"
        if not f.exists(): continue
        df = shots(n, lab, egm)
        r_pass = (0, 0)
        if len(df):
            # cloud screen: keep a pass only if its shots around the plateau match the DEM (the lowland is reliable)
            g = df[~df.on].groupby("orbit").d.agg(["median", "size"])
            good = g[(g["size"] >= 10) & (g["median"].abs() < 15)].index
            r_pass = (len(good), df.orbit.nunique())
            df = df[df.orbit.isin(good)]
        on, off = (df[df.on], df[~df.on]) if len(df) else (df, df)
        r = dict(n=n, name=pl.at[n, "name"], top_m=pl.at[n, "top_m"], rim_level_m=pl.at[n, "rim_level_m"],
                 summit_median_m=pl.at[n, "summit_median_m"], foot_m=pl.at[n, "foot_m"], drop_m=pl.at[n, "drop_m"],
                 shots_on=len(on), shots_off=len(off), passes_kept=r_pass[0], passes=r_pass[1])
        if len(off): r["foot_offset_m"] = float(np.median(off.d))          # GEDI minus DEM around the plateau
        if len(on) >= 5:
            r["top_offset_p90_m"] = float(np.percentile(on.d, 90))         # how far the highest-reading part of the top is off
            r["top_share_over_100m"] = float((on.d > 100).mean())          # share of on-plateau shots 100 m+ above the DEM
            r["gedi_top_m"] = float(np.percentile(on.H, 98))               # near-highest laser height on the plateau
            r["dem_top_at_shots_m"] = float(np.percentile(on.dem, 98))
        rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(m.D / "lidar_check.csv", index=False)
    print(out.describe().T.round(1).to_string())


if __name__ == "__main__":
    {"fetch": fetch, "fetch_is2": fetch_is2, "summary": summary}[sys.argv[1]]()
