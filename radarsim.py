"""Can a TanDEM-X style radar lose a tepui's summit? Simulate a pass and unwrap it with SNAPHU.

Terrain is Copernicus plus our laser correction (correct.py), so Roraima stands at its true height. Each
azimuth line is projected into slant range with layover and shadow; echoes landing in the same range cell are
summed, so walls blur or go dark as they do for a real side-looking radar. Speckle comes from finite looks.
The flattened phase is 2*pi*height/step ("step" = height of ambiguity). SNAPHU (statistical-cost network
flow) counts the wraps knowing nothing about the terrain. Error = rebuilt minus true height, with the
lowland as zero.

Simplifications: no vegetation, no radiometric calibration, a single pass, smooth-cost SNAPHU rather than DLR's own processor.
Published figures used: 12 m independent posting, 40-60 m steps in the first global coverage (DLR).

    uv run --with snaphu python radarsim.py 31 48 40 east 0     # plateau number, step m, incidence deg, look towards, seed
"""
import sys, json, os
import numpy as np
from scipy import ndimage as ndi

CELL, FACET, LOOKS, SNR = 12.0, 3.0, 16, 10.0      # m, m, looks per cell, flat-ground signal/noise


def terrain(n, pad=2500):
    """True height around plateau n, and a mask of its summit cells that the real TanDEM-X measured itself (not filled)."""
    import atlas, correct, lidar, mosaic as m
    lab = np.load(m.D / "plateau_labels180.npy", mmap_mode="r")
    _, la0, la1, lo0, lo1 = next(x for x in lidar.plateaus() if x[0] == n)
    R0, R1 = int((m.LAT_TOP - la1) * 3600), int((m.LAT_TOP - la0) * 3600)
    C0, C1 = int((lo0 - m.LON_LEFT) * 3600), int((lo1 - m.LON_LEFT) * 3600)
    on = correct.label30_factory(lab)(R0, R1, C0, C1, n)
    rr, cc = np.where(on.any(1))[0], np.where(on.any(0))[0]; p = int(pad / 30.8)
    R0, R1, C0, C1 = R0 + rr[0] - p, R0 + rr[-1] + p, C0 + cc[0] - p, C0 + cc[-1] + p
    on = correct.label30_factory(lab)(R0, R1, C0, C1, n)
    z = atlas.window30(R0, R1, C0, C1).astype(np.float32); cz = correct.correction_window(R0, R1, C0, C1)
    # the correction only reaches cells near laser shots: close narrow gaps on the summit, which would be false trenches
    big = cz > 100
    if big.any():
        gap = ndi.binary_closing(np.pad(big, 20), iterations=15)[20:-20, 20:-20] & (cz == 0) & (z > np.percentile(z[big], 5) - 60)
        near = ndi.distance_transform_edt(~big, return_distances=False, return_indices=True)
        cz = np.where(gap, cz[tuple(near)], cz)
    radar = correct.flm_window(R0, R1, C0, C1) < 3
    return z + cz, on & radar, on, cz


def alos_terrain(la0, la1, lo0, lo1):
    """ALOS (optical) terrain for a box in one 1-degree tile: independent of any radar or of our correction.
    Mask: where Copernicus sits over 100 m below ALOS, i.e. where the real maps lost the top."""
    import rasterio, demcompare as dc
    from rasterio.windows import from_bounds
    x = int(np.floor(lo0)); assert int(np.floor(lo1)) == x
    out = []
    for k in ("alos", "cop"):
        rows = []
        for y in range(int(np.floor(la1)), int(np.floor(la0)) - 1, -1):      # north tile first
            with rasterio.open(dc.urls(y, x)[k]) as ds:
                w = from_bounds(lo0, max(la0, y), lo1, min(la1, y + 1), ds.transform).round_offsets().round_lengths()
                rows.append(ds.read(1, window=w, boundless=True, fill_value=-9999).astype(np.float32))
        w = min(r.shape[1] for r in rows); out.append(np.vstack([r[:, :w] for r in rows]))
    a, c = out; c = c[:a.shape[0], :a.shape[1]]; a = a[:c.shape[0], :c.shape[1]]
    bad = ~(a > -100); a[bad] = c[bad]
    lost = ndi.binary_opening(a - c > 100, iterations=3)
    return ndi.median_filter(a, 3), lost, lost, a - c


BOXES = {"monument": (36.95, 37.07, -110.17, -110.04), "utah_az": (36.88, 37.01, -111.30, -111.17),
         "mali": (15.03, 15.15, -2.25, -2.08), "matogrosso": (-16.31, -16.18, -54.18, -54.04),
         "auyan": (5.68, 6.09, -62.80, -62.35)}


def project(z, masks, step, inc, look, seed):
    """Interferogram, coherence and true height in slant-range geometry. z rows run north-south, columns west-east."""
    if look == "west": z = z[:, ::-1]; masks = [q[:, ::-1] for q in masks]     # radar on the east side
    ny, nx = z.shape; D = 30.8
    x = np.arange(0, (nx - 1) * D, FACET); y = np.arange(0, (ny - 1) * D, CELL)
    yx = np.meshgrid(y / D, x / D, indexing="ij")
    h = ndi.map_coordinates(z, yx, order=1).astype(np.float32)
    ms = [ndi.map_coordinates(q.astype(np.uint8), yx, order=0) for q in masks]
    t = np.radians(inc); s, c = np.sin(t), np.cos(t)
    r = x * s - (h - h.min()) * c                           # slant range
    e = x * c + h * s                                       # across the beam
    vis = e >= np.maximum.accumulate(e, 1) - 1e-3          # not in shadow
    slope = np.gradient(h, FACET, axis=1)
    cosl = np.clip((c + slope * s) / np.sqrt(1 + slope ** 2), 0, 1)     # cosine of local incidence, range plane
    p = np.where(vis, np.sqrt(1 + slope ** 2) * cosl ** 2, 0)
    dr = CELL * s; k = ((r - r.min()) / dr).astype(int); nr = k.max() + 1
    idx = (np.arange(len(y))[:, None] * nr + k).ravel(); n = len(y) * nr
    b = lambda w: np.bincount(idx, w.ravel(), n).reshape(len(y), nr)
    P = b(p); ph = 2 * np.pi * h / step
    S = b(p * np.cos(ph)) + 1j * b(p * np.sin(ph))
    noise = CELL / FACET * c ** 2 / SNR
    g = S / (P + noise)                                     # complex coherence: mixing + thermal noise
    H = b(p * h) / np.maximum(P, 1e-9)
    H2 = b(p * h * h) / np.maximum(P, 1e-9)
    spread = np.sqrt(np.maximum(H2 - H ** 2, 0))            # height spread within the cell: layover if large
    M = [b(p * q) / np.maximum(P, 1e-9) > .9 for q in ms]
    rng = np.random.default_rng(seed)
    cn = lambda: (rng.standard_normal(g.shape, np.float32) + 1j * rng.standard_normal(g.shape, np.float32)) / np.sqrt(2)
    I = np.zeros(g.shape, np.complex64); A = np.zeros(g.shape, np.float32); B = A.copy()
    q = np.sqrt(1 - np.minimum(np.abs(g), .999) ** 2)
    for _ in range(LOOKS):
        u, v = cn(), cn(); w = np.conj(g) * u + q * v
        I += u * np.conj(w); A += np.abs(u) ** 2; B += np.abs(w) ** 2
    valid = P > 0
    valid &= np.cumsum(valid, 1) > 0
    return I.astype(np.complex64), np.clip(np.abs(I) / np.sqrt(A * B), 0, 1).astype(np.float32), H, spread, valid, M


def run(n, step, inc, look, seed, keep=None):
    import snaphu
    z, radar, on, cz = alos_terrain(*BOXES[n]) if n in BOXES else terrain(n)
    I, coh, H, spread, valid, (mr, mo) = project(z, [radar, on], step, inc, look, seed)
    unw, _ = snaphu.unwrap(I, coh, nlooks=float(LOOKS), cost="smooth", init="mcf")
    err = unw * step / (2 * np.pi) - H
    clean = valid & (spread < 5) & (coh > .6)
    ground = clean & ~ndi.binary_dilation(mo, iterations=20)
    def steps(e):
        k, c = np.unique(np.round(e / step), return_counts=True); o = np.argsort(-c)
        return [[int(k[i]), round(float(c[i] / c.sum()), 2)] for i in o[:4]]
    err -= np.median(err[ground])
    err -= step * steps(err[ground])[0][0]
    out = dict(n=n, step=step, inc=inc, look=look, seed=seed, px=int(I.size), ground=steps(err[ground]))
    for name, q in (("radar_top", mr & clean), ("whole_top", mo & clean)):
        out[name] = steps(err[q]) if q.sum() > 200 else None
        out[name + "_km2"] = round(float(q.sum() * 144 / 1e6), 1)
    if keep: np.savez_compressed(keep, err=err.astype(np.float32), H=H.astype(np.float32), coh=coh, valid=valid, step=step)
    return out


if __name__ == "__main__":
    a = sys.argv
    print(json.dumps(run(a[1] if a[1] in BOXES else int(a[1]), float(a[2]), float(a[3]), a[4], int(a[5]), a[6] if len(a) > 6 else None)), flush=True)
