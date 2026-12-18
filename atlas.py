"""Build the interactive atlas for docs/: relief base image, plateau outlines, Roraima Group layer, and one
3D height tile per plateau.

    uv run python atlas.py      # after detect.py, geology.py, names.py, walls.py

Writes docs/atlas/base.jpg (3000 x 2100, 360 m pixels), docs/atlas/shapes.json (outline of each separate
plateau, lon/lat), docs/atlas/geology.json (Roraima Group and Venezuela outlines from the USGS map),
and docs/tiles/<n>.png + docs/tiles/index.json (30 m heights, coarser for big plateaus, around each plateau: R*256+G = metres above
the tile minimum, B = 255 on the plateau's outline).
"""
import io, json, sys, urllib.request
import tifffile
import numpy as np, pandas as pd
from PIL import Image
from scipy import ndimage as ndi
from skimage.measure import find_contours, approximate_polygon
import mosaic as m, detect as d

OUT = m.D.parent / "docs"
(OUT / "atlas").mkdir(exist_ok=True); (OUT / "tiles").mkdir(exist_ok=True)


def lonlat(r, c, cells_per_deg):
    return m.LON_LEFT + c / cells_per_deg, m.LAT_TOP - r / cells_per_deg


def outlines(mask, cells_per_deg, r0=0, c0=0, tol=0.7, min_pts=4):
    """Closed rings around a boolean mask, as [[lon, lat], ...] rounded to 4 decimals."""
    pad = np.pad(mask, 1).astype(np.float32)
    rings = []
    for ring in find_contours(pad, 0.5):
        ring = approximate_polygon(ring, tol)
        if len(ring) < min_pts: continue
        lo, la = lonlat(ring[:, 0] - 1 + 0.5 + r0, ring[:, 1] - 1 + 0.5 + c0, cells_per_deg)
        rings.append(np.round(np.stack([lo, la], 1), 4).tolist())
    return rings


def base(z90):
    """Shaded relief tuned to make tepui walls stand out: two-light hillshade, dark lowland, warm high ground."""
    S = 4                                                     # 90 m -> 360 m
    z = d.down(z90.astype(np.float32), S)
    lat, dx, dy = d.geo(z.shape, S)
    gy, gx = np.gradient(z); gx /= dx[:, None] * 1000; gy /= dy * 1000
    slope = np.arctan(np.hypot(gx, gy) * 1.6); aspect = np.arctan2(-gx, gy)
    def shade(az, alt):
        az, alt = np.radians(az), np.radians(alt)
        return np.clip(np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect), 0, 1)
    sh = 0.65 * shade(315, 35) + 0.35 * shade(250, 55)
    stops = np.array([[0, .10, .19, .17], [250, .13, .25, .19], [600, .22, .31, .21], [1000, .42, .39, .27],
                      [1500, .62, .50, .34], [2100, .80, .66, .48], [2800, .95, .90, .82]])
    rgb = np.stack([np.interp(z, stops[:, 0], stops[:, i]) for i in (1, 2, 3)], -1)
    rgb *= (0.25 + 1.05 * sh)[..., None]
    rgb = rgb ** 0.95
    Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8)).save(OUT / "atlas" / "base.jpg", quality=80, optimize=True, progressive=True)
    return rgb.shape


T30 = m.D / "t30"
URL30 = "https://copernicus-dem-30m.s3.amazonaws.com/{n}_DEM/{n}_DEM.tif"
_t30 = {}


def tile30(lat, lon):
    """30 m DEM tile with south-west corner (lat, lon), lon negative; cached as .npy in data/t30. None if ocean."""
    key = (lat, lon)
    if key in _t30: return _t30[key]
    T30.mkdir(exist_ok=True)
    f = T30 / f"N{lat:02d}_W{-lon:03d}.npy"
    if f.exists(): a = np.load(f)
    else:
        n = f"Copernicus_DSM_COG_10_N{lat:02d}_00_W{-lon:03d}_00"
        try: a = tifffile.imread(io.BytesIO(urllib.request.urlopen(URL30.format(n=n), timeout=300).read()))
        except Exception as e: print("no tile", n, e); a = None
        if a is not None:
            assert a.shape == (3600, 3600), a.shape
            a = np.round(a).astype(np.int16); np.save(f, a)
    if len(_t30) > 12: _t30.pop(next(iter(_t30)))
    _t30[key] = a
    return a


def window30(R0, R1, C0, C1):
    """Heights on the global 30 m grid (row 0 = 7 N, col 0 = 68 W, 3600 per degree)."""
    out = np.zeros((R1 - R0, C1 - C0), np.float32)
    for tr in range(R0 // 3600, (R1 - 1) // 3600 + 1):
        for tc in range(C0 // 3600, (C1 - 1) // 3600 + 1):
            a = tile30(m.LAT_TOP - tr - 1, m.LON_LEFT + tc)
            if a is None: continue
            r0, r1 = max(R0, tr * 3600), min(R1, (tr + 1) * 3600)
            c0, c1 = max(C0, tc * 3600), min(C1, (tc + 1) * 3600)
            out[r0 - R0:r1 - R0, c0 - C0:c1 - C0] = a[r0 - tr * 3600:r1 - tr * 3600, c0 - tc * 3600:c1 - tc * 3600]
    return out


def tiles(lab, df, cap=640):
    """One height tile per separate plateau from the 30 m DEM, at most cap x cap cells (coarser for big plateaus)."""
    import correct                                     # laser corrections (correct.py); none until it has been run
    N30 = 3600
    index = {}
    objs = ndi.find_objects(lab)
    # visit plateaus tile by tile so the tile cache is reused
    order = sorted(df.itertuples(), key=lambda r: (int(7 - r.lat), int(r.lon + 68)))
    for r in order:
        sl = objs[r.n - 1]
        if sl is None: continue
        # 180 m bbox -> 30 m (x6), margin 25% of the size, at least 3 km
        a0, a1, b0, b1 = sl[0].start * 6, sl[0].stop * 6, sl[1].start * 6, sl[1].stop * 6
        size = max(a1 - a0, b1 - b0)
        half = size // 2 + max(int(size * 0.25), 100)
        cr, cc = (a0 + a1) // 2, (b0 + b1) // 2
        R0, R1 = max(cr - half, 0), min(cr + half, 7 * N30)
        C0, C1 = max(cc - half, 0), min(cc + half, 10 * N30)
        step = max(1, int(np.ceil(max(R1 - R0, C1 - C0) / cap)))
        R1 = R0 + (R1 - R0) // step * step; C1 = C0 + (C1 - C0) // step * step
        h = window30(R0, R1, C0, C1) + correct.correction_window(R0, R1, C0, C1)   # laser-corrected where checked
        h = np.maximum(h.reshape(h.shape[0] // step, step, h.shape[1] // step, step).mean((1, 3)), 0)
        # outline: the 180 m mask, smoothed onto this grid
        s0, s1, t0, t1 = R0 // 6, -(-R1 // 6), C0 // 6, -(-C1 // 6)
        mk180 = (lab[s0:s1, t0:t1] == r.n).astype(np.float32)
        yy = (np.arange(h.shape[0]) * step + step / 2 + R0) / 6 - s0 - 0.5
        xx = (np.arange(h.shape[1]) * step + step / 2 + C0) / 6 - t0 - 0.5
        mk = ndi.map_coordinates(ndi.gaussian_filter(mk180, 0.6), np.meshgrid(yy, xx, indexing="ij"), order=1, mode="nearest") > 0.45
        lo = int(h.min()); q = np.clip(np.round(h - lo), 0, 65535).astype(np.uint16)
        img = np.stack([q >> 8, q & 255, np.where(mk, 255, 0)], -1).astype(np.uint8)
        Image.fromarray(img).save(OUT / "tiles" / f"{r.n}.png", optimize=True)
        cell = 30 * step
        index[int(r.n)] = dict(w=img.shape[1], h=img.shape[0], min=lo, max=int(h.max()), res=cell,
                               dx=round(cell * np.cos(np.radians(r.lat)), 1), dy=cell,
                               lon0=round(m.LON_LEFT + C0 / N30, 5), lat0=round(m.LAT_TOP - R0 / N30, 5),
                               lon1=round(m.LON_LEFT + C1 / N30, 5), lat1=round(m.LAT_TOP - R1 / N30, 5))
    json.dump({k: index[k] for k in sorted(index)}, open(OUT / "tiles" / "index.json", "w"), separators=(",", ":"))
    return index


def main():
    df = pd.read_csv(m.D / "plateaus.csv")
    top = df[df.within == 0]
    lab = np.load(m.D / "plateau_labels180.npy")
    z90 = np.load(m.D / "z90.npy", mmap_mode="r")
    print("base", base(np.asarray(z90)))
    N180 = m.N // d.F
    shapes = []
    objs = ndi.find_objects(lab)
    for r in top.itertuples():
        sl = objs[r.n - 1]
        if sl is None: continue
        rings = outlines(lab[sl] == r.n, N180, sl[0].start, sl[1].start, tol=0.6)
        shapes.append(dict(n=int(r.n), rings=rings))
    json.dump(shapes, open(OUT / "atlas" / "shapes.json", "w"), separators=(",", ":"))
    # geology: 720 m grid is plenty at 1:750,000
    G = 4
    ror = d.down(np.load(m.D / "roraima180.npy").astype(np.float32), G) > 0.5
    ven = d.down(np.load(m.D / "venezuela180.npy").astype(np.float32), G) > 0.5
    ror = ndi.binary_opening(ror, iterations=1)
    keep = lambda rings: [x for x in rings if len(x) >= 6]
    geo = dict(roraima=keep(outlines(ror, N180 / G, tol=0.8)), venezuela=keep(outlines(ven, N180 / G, tol=1.0)))
    json.dump(geo, open(OUT / "atlas" / "geology.json", "w"), separators=(",", ":"))
    idx = tiles(lab, top)
    print(len(shapes), "outlines;", len(idx), "tiles;", sum(len(r) for r in geo["roraima"]), "geology points")


if __name__ == "__main__":
    if sys.argv[1:] == ["tiles"]:
        df = pd.read_csv(m.D / "plateaus.csv"); print(len(tiles(np.load(m.D / "plateau_labels180.npy"), df[df.within == 0])), "tiles")
    else: main()
