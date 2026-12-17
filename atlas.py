"""Build the interactive atlas for docs/: relief base image, plateau outlines, Roraima Group layer, and one
3D height tile per plateau.

    uv run python atlas.py      # after detect.py, geology.py, names.py, walls.py

Writes docs/atlas/base.jpg (3000 x 2100, 360 m pixels), docs/atlas/shapes.json (outline of each separate
plateau, lon/lat), docs/atlas/geology.json (Roraima Group and Venezuela outlines from the USGS map),
and docs/tiles/<n>.png + docs/tiles/index.json (90 m heights around each plateau: R*256+G = metres above
the tile minimum, B = 255 on the plateau's outline).
"""
import json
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


def tiles(z90, lab, df):
    """One height tile per separate plateau, from the 90 m grid."""
    N90 = m.N                                                  # cells per degree on z90
    index = {}
    objs = ndi.find_objects(lab)
    for r in df.itertuples():
        sl = objs[r.n - 1]
        if sl is None: continue
        # 180 m bbox -> 90 m, with a margin of 45% of the size and at least 3.5 km
        a0, a1, b0, b1 = sl[0].start * 2, sl[0].stop * 2, sl[1].start * 2, sl[1].stop * 2
        size = max(a1 - a0, b1 - b0)
        mg = max(int(size * 0.45), 40)
        cr, cc = (a0 + a1) // 2, (b0 + b1) // 2
        half = size // 2 + mg
        R0, R1 = max(cr - half, 0), min(cr + half, z90.shape[0])
        C0, C1 = max(cc - half, 0), min(cc + half, z90.shape[1])
        step = max(1, int(np.ceil(max(R1 - R0, C1 - C0) / 220)))
        R1 = R0 + (R1 - R0) // step * step; C1 = C0 + (C1 - C0) // step * step
        h = z90[R0:R1, C0:C1].astype(np.float32)
        h = h.reshape(h.shape[0] // step, step, h.shape[1] // step, step).mean((1, 3))
        h = np.maximum(h, 0)
        mk = (lab[R0 // 2:(R1 + 1) // 2, C0 // 2:(C1 + 1) // 2] == r.n).repeat(2, 0).repeat(2, 1)[R0 % 2:R0 % 2 + R1 - R0, C0 % 2:C0 % 2 + C1 - C0]
        mk = mk.reshape(mk.shape[0] // step, step, mk.shape[1] // step, step).mean((1, 3)) > 0.5
        lo = int(h.min()); q = np.clip(np.round(h - lo), 0, 65535).astype(np.uint16)
        img = np.stack([q >> 8, q & 255, np.where(mk, 255, 0)], -1).astype(np.uint8)
        Image.fromarray(img).save(OUT / "tiles" / f"{r.n}.png", optimize=True)
        cell = 90 * step
        index[int(r.n)] = dict(w=img.shape[1], h=img.shape[0], min=lo, max=int(h.max()),
                               dx=round(cell * np.cos(np.radians(r.lat)), 1), dy=cell,
                               lon0=round(m.LON_LEFT + C0 / N90, 4), lat0=round(m.LAT_TOP - R0 / N90, 4),
                               lon1=round(m.LON_LEFT + C1 / N90, 4), lat1=round(m.LAT_TOP - R1 / N90, 4))
    json.dump(index, open(OUT / "tiles" / "index.json", "w"), separators=(",", ":"))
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
    idx = tiles(np.asarray(z90), lab, top)
    print(len(shapes), "outlines;", len(idx), "tiles;", sum(len(r) for r in geo["roraima"]), "geology points")


if __name__ == "__main__":
    main()
