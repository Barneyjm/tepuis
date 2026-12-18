"""Pilot: cliff-top heights from the shadows tepui walls cast in Sentinel-2 images.

For a wall facing away from the sun, the shadow starts at the cliff top and ends where the sun
ray grazing the top meets the ground. Walking outward from the summit along the shadow direction
in the NIR band (lit forest is bright, shadow is dark), the first lit->dark step is the cliff top
and the next dark->lit step is the shadow's end. The ground there is in TanDEM-X radar cells,
whose heights the lasers confirm, so

    H_top = z_end + L * tan(sun elevation)

with one correction: Sentinel-2 is orthorectified with a DEM that has these summits far too low,
so the cliff top appears displaced away from the satellite by (H_top - z_dem) * tan(view zenith).
That displacement's component along the shadow direction is added to the observed length and
solved for together with H_top (view angles from the granule metadata, band 8).

    uv run python shadows.py <name> <plateau n> <item id> [<item id> ...]
"""
import sys, io, urllib.request, xml.etree.ElementTree as ET
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from pyproj import Transformer
import rasterio
from rasterio.windows import from_bounds
from pystac_client import Client
import atlas, correct, mosaic as m

STAC = "https://earth-search.aws.element84.com/v1"
OUT_M, IN_M, STEP = 2500.0, 1500.0, 10.0


def view_angles(xml_url, x, y):
    """Band-8 view zenith and azimuth (degrees) at UTM point (x, y), from the granule's 5 km angle grids."""
    root = ET.fromstring(urllib.request.urlopen(xml_url, timeout=120).read())
    geo = root.find(".//Tile_Geocoding")
    pos = geo.find("Geoposition[@resolution='10']")
    ulx, uly = float(pos.find("ULX").text), float(pos.find("ULY").text)
    zen, azi = [], []
    for g in root.iter("Viewing_Incidence_Angles_Grids"):
        if g.get("bandId") != "7": continue                     # B08
        z = np.array([[float(v) for v in r.text.split()] for r in g.find("Zenith/Values_List")])
        a = np.array([[float(v) for v in r.text.split()] for r in g.find("Azimuth/Values_List")])
        zen.append(z); azi.append(a)
    Z, A = np.nanmean(zen, 0), np.nanmean(azi, 0)               # detectors overlap little; mean of what is there
    step = 5000.0
    i, j = (uly - y) / step, (x - ulx) / step
    zv = ndi.map_coordinates(np.nan_to_num(Z, nan=np.nanmean(Z)), [[i], [j]], order=1)[0]
    av = ndi.map_coordinates(np.nan_to_num(A, nan=np.nanmean(A)), [[i], [j]], order=1)[0]
    return float(zv), float(av)


def scene(item, bbox):
    """NIR reflectance (10 m), cloud mask, transform and CRS for the bbox."""
    with rasterio.open(item.assets["nir"].href) as src:
        b = rasterio.warp.transform_bounds("EPSG:4326", src.crs, *bbox)
        w = from_bounds(*b, src.transform).round_offsets().round_lengths()
        nir = src.read(1, window=w).astype(np.float32); tr = src.window_transform(w); crs = src.crs
    off = 0.0                                                 # Earth Search COGs already have the baseline-4 offset removed
    nir = (nir + off) / 1e4
    with rasterio.open(item.assets["scl"].href) as src:
        b = rasterio.warp.transform_bounds("EPSG:4326", src.crs, *bbox)
        w = from_bounds(*b, src.transform).round_offsets().round_lengths()
        scl = src.read(1, window=w)
    scl = np.kron(scl, np.ones((2, 2), scl.dtype))[:nir.shape[0], :nir.shape[1]]
    cloud = ndi.binary_dilation(np.isin(scl, [8, 9, 10]), iterations=30)   # cloud, cirrus, + 300 m
    return nir, cloud, tr, crs


def run(name, n, ids):
    import rasterio.warp
    lab = np.load(m.D / "plateau_labels180.npy", mmap_mode="r")
    pl = pd.read_csv(m.D / "plateaus.csv").set_index("n")
    sl = ndi.find_objects(np.asarray(lab))[n - 1]
    la1, la0 = 7 - sl[0].start / 600 + 0.02, 7 - sl[0].stop / 600 - 0.02
    lo0, lo1 = -68 + sl[1].start / 600 - 0.02, -68 + sl[1].stop / 600 + 0.02
    bbox = [lo0, la0, lo1, la1]
    items = {it.id: it for it in Client.open(STAC).search(ids=ids, collections=["sentinel-2-l2a"]).items()}
    rows = []
    for iid in ids:
        it = items[iid]
        nir, cloud, tr, crs = scene(it, bbox)
        H, W = nir.shape
        to_ll = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
        xs = tr.c + (np.arange(W) + 0.5) * tr.a; ys = tr.f + (np.arange(H) + 0.5) * tr.e
        X, Y = np.meshgrid(xs, ys); LON, LAT = to_ll.transform(X, Y)
        # DEM (30 m, uncorrected = what orthorectification used, roughly), radar/fill mask and plateau mask on the image grid
        R0, R1 = int((7 - LAT.max()) * 3600) - 2, int((7 - LAT.min()) * 3600) + 3
        C0, C1 = int((LON.min() + 68) * 3600) - 2, int((LON.max() + 68) * 3600) + 3
        z30 = atlas.window30(R0, R1, C0, C1); f30 = correct.flm_window(R0, R1, C0, C1)
        rr, cc = (7 - LAT) * 3600 - R0 - 0.5, (LON + 68) * 3600 - C0 - 0.5
        Z = ndi.map_coordinates(z30, [rr, cc], order=1)
        RAD = f30[np.clip(rr.round().astype(int), 0, f30.shape[0] - 1), np.clip(cc.round().astype(int), 0, f30.shape[1] - 1)] == 2
        P = np.asarray(lab)[((7 - LAT) * 600).astype(int), ((LON + 68) * 600).astype(int)] == n
        sun_el, sun_az = it.properties["view:sun_elevation"], it.properties["view:sun_azimuth"]
        shade_az = np.radians(sun_az + 180)
        ux, uy = np.sin(shade_az), np.cos(shade_az)                     # shadow direction, east/north
        vz, vaz = view_angles(it.assets["granule_metadata"].href, xs.mean(), ys.mean())
        away = np.radians(vaz + 180)                                     # tall objects lean away from the satellite
        k = np.tan(np.radians(vz)) * (np.sin(away) * ux + np.cos(away) * uy)
        te = np.tan(np.radians(sun_el))
        # dark/lit threshold: Otsu on NIR near the plateau edge
        edge = ndi.binary_dilation(P, iterations=150) & ~cloud
        v = nir[edge]; v = v[(v > 0) & (v < 0.6)]
        hist, bins = np.histogram(v, 200); c = (bins[1:] + bins[:-1]) / 2
        w0 = np.cumsum(hist); w1 = w0[-1] - w0; m0 = np.cumsum(hist * c) / np.maximum(w0, 1); m1 = (np.sum(hist * c) - np.cumsum(hist * c)) / np.maximum(w1, 1)
        T = float(c[np.argmax(w0 * w1 * (m0 - m1) ** 2)])
        # start points: plateau edge cells whose outward side faces the shadow direction
        gy, gx = np.gradient(ndi.gaussian_filter(P.astype(np.float32), 3))
        nx, ny = -gx, gy                                                  # outward normal, east/north (rows grow south)
        nn = np.hypot(nx, ny) + 1e-9
        bd = P & ~ndi.binary_erosion(P)
        faces = bd & ((nx * ux + ny * uy) / nn > 0.6) & ~cloud
        pr, pc = np.nonzero(faces)
        if len(pr) > 400: s = np.linspace(0, len(pr) - 1, 400).astype(int); pr, pc = pr[s], pc[s]
        dist = np.arange(-IN_M, OUT_M, STEP)
        for r0, c0 in zip(pr, pc):
            rs = r0 - (dist * uy) / 10.0; cs = c0 + (dist * ux) / 10.0
            ok = (rs >= 0) & (rs < H - 1) & (cs >= 0) & (cs < W - 1)
            if not ok.all(): continue
            prof = ndi.map_coordinates(nir, [rs, cs], order=1)
            if ndi.map_coordinates(cloud.astype(np.float32), [rs, cs], order=0).any(): continue
            dark = ndi.binary_closing(prof < T, np.ones(3, bool))        # bridge single bright specks
            # the longest dark run that has lit surface (summit) just before it and lit ground after it
            lbl, k_ = ndi.label(dark)
            best = None
            for q in range(1, k_ + 1):
                idx = np.nonzero(lbl == q)[0]; a, b = idx[0], idx[-1] + 1
                if a < 5 or b > len(dark) - 5: continue
                if dark[a - 5:a].any() or dark[b:b + 5].any(): continue
                if best is None or b - a > best[1] - best[0]: best = (a, b)
            if best is None: continue
            a, b = best
            L = (b - a) * STEP
            if L < 60: continue
            re, ce = int(round(rs[b])), int(round(cs[b])); ra, ca = int(round(rs[a])), int(round(cs[a]))
            if not RAD[re, ce]: continue                                  # shadow must end on radar-measured ground
            if not P[ra, ca]: continue                                    # and start on the plateau
            z_end, z_rim = float(Z[re, ce]), float(Z[ra, ca])
            Hn = z_end + L * te                                           # no view correction
            Hv = (L + z_end / te + z_rim * k) / (1 / te + k)              # with view displacement solved in
            rows.append(dict(scene=iid, date=it.properties["datetime"][:10], sun_el=round(sun_el, 1), sun_az=round(sun_az, 1),
                             view_zen=round(vz, 1), lat=float(LAT[ra, ca]), lon=float(LON[ra, ca]), L=L, z_end=z_end,
                             z_rim_dem=z_rim, H_plain=Hn, H_view=Hv, thr=T,
                             lat_end=float(LAT[re, ce]), lon_end=float(LON[re, ce])))
        print(f"{iid}: sun el {sun_el:.1f} az {sun_az:.1f}, view zenith {vz:.1f} az {vaz:.1f}, NIR threshold {T:.3f}, profiles kept {sum(r['scene'] == iid for r in rows)}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(m.D / f"shadows_{name}.csv", index=False)
    if len(df):
        print(df.groupby("date")[["L", "z_end", "z_rim_dem", "H_plain", "H_view"]].median().round(0).to_string())
    return df


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), sys.argv[3:])
