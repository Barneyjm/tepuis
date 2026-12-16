"""Fetch Copernicus DEM GLO-30 tiles for the tepui region and keep a 90 m version.

Each 1 x 1 degree tile (3600 x 3600 at 30 m) is block-averaged 3 x 3 to 1200 x 1200
(about 92 m) and saved as int16 metres in data/t90/N{lat}_W{lon}.npy, and the 3 x 3 maximum
(to keep sharp summits) in data/t90max/. The 30 m GeoTIFF
is deleted after use. Missing tiles (ocean) are skipped.
"""
import io, sys, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, tifffile

OUT = Path(__file__).parent / "data" / "t90"
OUTMAX = OUT.parent / "t90max"
URL = "https://copernicus-dem-30m.s3.amazonaws.com/{n}/{n}.tif"
LATS, LONS = range(0, 7), range(59, 69)          # N00..N06, W059..W068

def name(lat, lon):
    return f"Copernicus_DSM_COG_10_N{lat:02d}_00_W{lon:03d}_00_DEM"

def one(ll):
    lat, lon = ll
    out = OUT / f"N{lat:02d}_W{lon:03d}.npy"
    omax = OUTMAX / out.name
    if out.exists() and omax.exists(): return f"{out.name} cached"
    try:
        raw = urllib.request.urlopen(URL.format(n=name(lat, lon)), timeout=300).read()
    except urllib.error.HTTPError as e:
        return f"N{lat:02d} W{lon:03d} missing ({e.code})"
    a = tifffile.imread(io.BytesIO(raw)).astype(np.float32)
    if a.shape != (3600, 3600): return f"N{lat:02d} W{lon:03d} odd shape {a.shape}"
    blocks = a.reshape(1200, 3, 1200, 3)
    b = blocks.mean((1, 3))
    np.save(out, np.round(b).astype(np.int16))
    np.save(omax, np.round(blocks.max((1, 3))).astype(np.int16))
    return f"{out.name} ok max {b.max():.0f}"

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); OUTMAX.mkdir(exist_ok=True)
    jobs = [(la, lo) for la in LATS for lo in LONS]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as ex:
        for msg in ex.map(one, jobs): print(msg, flush=True)
