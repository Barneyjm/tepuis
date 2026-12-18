"""Measure each plateau's cliff walls on the full 30 m Copernicus DEM, along outward rays.

For every plateau outline (rebuilt by names.masks), up to MAX_RAYS rays run from 0.5 km inside
the rim to 2.5 km outside, perpendicular to the outline, sampled every 30 m. On each ray the
wall is the longest run of steps steeper than STEEP_DEG (one gentler step allowed, for ledges);
its height is the drop over that run. Below it, any further drop to the ray's end is talus or
lower slopes. The FLM layer says whether each wall sample is original TanDEM-X radar (code 2)
or filled from another DEM; walls in filled areas are less reliable.
Tiles are streamed from AWS and kept in memory only (an LRU of a few tiles).
"""
import io, sys, urllib.request
from collections import OrderedDict
from functools import lru_cache
import numpy as np, pandas as pd, tifffile
from scipy import ndimage as ndi
import mosaic as m, detect as d, names

URL = "https://copernicus-dem-30m.s3.amazonaws.com/{n}_DEM/{n}_DEM.tif"
FLM = "https://copernicus-dem-30m.s3.amazonaws.com/{n}_DEM/AUXFILES/{n}_FLM.tif"
STEP_M, IN_M, OUT_M = 30.0, 500.0, 2500.0
STEEP_DEG, MIN_WALL_M, MAX_RAYS = 45.0, 100.0, 240
_cache = OrderedDict()


def tile(lat, lon):
    """(dem, flm) for the 1x1 degree tile whose south-west corner is (lat, lon); None if ocean."""
    key = (lat, lon)
    if key in _cache:
        _cache.move_to_end(key); return _cache[key]
    n = f"Copernicus_DSM_COG_10_N{lat:02d}_00_W{-lon:03d}_00"
    try:
        dem = tifffile.imread(io.BytesIO(urllib.request.urlopen(URL.format(n=n), timeout=300).read())).astype(np.float32)
        flm = tifffile.imread(io.BytesIO(urllib.request.urlopen(FLM.format(n=n), timeout=300).read())).astype(np.uint8)
    except Exception:
        dem = flm = None
    _cache[key] = (dem, flm)
    while len(_cache) > 8: _cache.popitem(last=False)
    return dem, flm


CORRECT = False                                   # set by correct.apply: add the laser correction to the DEM


def sample(lat, lon):
    """DEM height and FLM code at arrays of points (nearest 30 m cell)."""
    z = np.full(lat.shape, np.nan, np.float32); f = np.zeros(lat.shape, np.uint8)
    tl, tn = np.floor(lat).astype(int), np.floor(lon).astype(int)
    for a, b in set(zip(tl.ravel(), tn.ravel())):
        if CORRECT:
            import atlas, correct
            dem, flm = atlas.tile30(a, b), correct.flm30(a, b)
            if dem is not None: dem = dem.astype(np.float32) + correct.correction_tile(a, b)
        else:
            dem, flm = tile(a, b)
        if dem is None or flm is None: continue
        sel = (tl == a) & (tn == b)
        r = np.clip(((a + 1 - lat[sel]) * 3600).astype(int), 0, dem.shape[0] - 1)
        c = np.clip(((lon[sel] - b) * dem.shape[1]).astype(int), 0, dem.shape[1] - 1)
        z[sel] = dem[r, c]; f[sel] = flm[r, c]
    return z, f


def rays(r0, c0, mk):
    """Rim points and outward unit normals (in lat/lon degrees per metre) for one outline."""
    pad = np.pad(mk, 3)
    edge = pad & ~ndi.binary_erosion(pad)
    g = ndi.gaussian_filter(pad.astype(np.float32), 1.5)
    gy, gx = np.gradient(g)
    rr, cc = np.nonzero(edge)
    if len(rr) > MAX_RAYS:
        k = np.linspace(0, len(rr) - 1, MAX_RAYS).astype(int); rr, cc = rr[k], cc[k]
    ny, nx = -gy[rr, cc], -gx[rr, cc]                 # outward: down the mask gradient (rows grow southwards)
    norm = np.hypot(ny, nx); ok = norm > 0
    rr, cc, ny, nx, norm = rr[ok], cc[ok], ny[ok], nx[ok], norm[ok]
    lat = m.LAT_TOP - (r0 + rr - 3 + 0.5) * d.F / m.N
    lon = m.LON_LEFT + (c0 + cc - 3 + 0.5) * d.F / m.N
    dlat = -(ny / norm) / 111320.0                    # +row is south
    dlon = (nx / norm) / (111320.0 * np.cos(np.radians(lat)))
    return lat, lon, dlat, dlon


def walls_on(prof, flm):
    """Wall height, wall fill share and talus drop for one profile (outward, 30 m steps)."""
    if np.isnan(prof).any(): return np.nan, np.nan, np.nan, np.nan
    drop = prof[:-1] - prof[1:]                       # metres down per step outward
    steep = drop >= STEP_M * np.tan(np.radians(STEEP_DEG))
    best, bs, be, i = 0.0, 0, 0, 0
    while i < len(steep):
        if steep[i]:
            j, gap = i, 0
            while j + 1 < len(steep) and (steep[j + 1] or (gap == 0 and j + 2 < len(steep) and steep[j + 2])):
                gap += 0 if steep[j + 1] else 1; j += 1
            h = prof[i] - prof[j + 1]
            if h > best: best, bs, be = h, i, j + 1
            i = j + 1
        i += 1
    maxslope = float(np.degrees(np.arctan(max(drop.max(), 0) / STEP_M)))
    if best < MIN_WALL_M: return 0.0, maxslope, np.nan, np.nan
    fill = float((flm[bs:be + 1] != 2).mean())
    talus = float(prof[be] - prof[be:].min())
    return best, maxslope, fill, talus


def run():
    df = pd.read_csv(m.D / "plateaus.csv")
    mk = names.masks(df)
    order = sorted(df.index, key=lambda k: (int(df.lat[k]), int(df.lon[k] // 1)))
    s = np.arange(-IN_M, OUT_M + STEP_M, STEP_M)
    out = {}
    for n_done, k in enumerate(order, 1):
        la, lo, dla, dlo = rays(*mk[k])
        L = la[:, None] + dla[:, None] * s[None, :]; G = lo[:, None] + dlo[:, None] * s[None, :]
        z, f = sample(L, G)
        res = np.array([walls_on(z[i], f[i]) for i in range(len(la))], float)
        h, ms, fl, ta = res.T
        walled = h >= MIN_WALL_M
        out[k] = dict(rays=len(h), wall_share=round(float(walled.mean()), 3),
                      wall_share_300=round(float((h >= 300).mean()), 3),
                      wall_med_m=round(float(np.median(h[walled])), 0) if walled.any() else 0.0,
                      wall_p90_m=round(float(np.percentile(h[walled], 90)), 0) if walled.any() else 0.0,
                      max_slope_med=round(float(np.nanmedian(ms)), 1),
                      talus_med_m=round(float(np.nanmedian(ta)), 0) if walled.any() else np.nan,
                      wall_fill_share=round(float(np.nanmean(fl)), 3) if walled.any() else np.nan)
        if n_done % 25 == 0: print(n_done, "of", len(order), flush=True)
    w = pd.DataFrame.from_dict(out, orient="index")
    df = pd.concat([df.drop(columns=[c for c in w.columns if c in df]), w.sort_index()], axis=1)
    df.to_csv(m.D / "plateaus.csv", index=False)
    return df


if __name__ == "__main__":
    df = run()
    for nm in ("Monte Roraima", "Auyán Tepuy Massif", "Kukenán Tepuy", "Chimatá Tepuy", "Cerro Marahuaca"):
        x = df[df.name == nm]
        if len(x): print(nm, x.iloc[0][["wall_share", "wall_med_m", "wall_p90_m", "max_slope_med", "talus_med_m", "wall_fill_share"]].to_dict())
