"""Find tepui-like plateaus: areas whose edge, at some contour level, is mostly cliff.

Method (on a 180 m version of the mosaic):
  1. For each level t from 500 m to 3,000 m in 50 m steps, take the connected areas above t.
  2. For each area of at least MIN_KM2, measure its rim: the share of cells in a 2-cell ring
     just outside it that are steeper than CLIFF degrees, and the drop from the area to the
     ground 3-6 cells beyond it.
  3. Follow each area upward as a chain; when it splits, the largest piece carries the chain
     on and each smaller piece of at least MIN_KM2 starts its own. On each chain keep the level whose rim is most cliff-bound (the cliff top), if
     the rim is at least RIM cliff, the drop at least DROP and at least FLAT of the top is
     gentler than FLAT_DEG (which separates table mountains from ordinary peaks and ridges). Chains that split off from a kept
     chain are recorded separately; a plateau whose outline lies at least 90% inside a larger
     one is listed as a summit within it.

Heights in the Copernicus DEM can be hundreds of metres wrong on some plateaus (Roraima
reads 400-540 m low against a 2026 GNSS survey, Neblina 232 m low against IBGE's GPS
height; partly radar gaps filled from SRTM), so the method relies on shape, and absolute
heights are reported as unverified.
"""
import numpy as np, pandas as pd
from scipy import ndimage as ndi
import mosaic as m

D = m.D
F = 2                         # 90 m -> 180 m
P = dict(levels=range(500, 3001, 50), min_km2=1.0, max_km2=5000, cliff=35, rim=0.15, drop=250, keep=0.5, flat_deg=12, flat=0.5)


def down(a, f=F, how="mean"):
    h, w = (a.shape[0] // f) * f, (a.shape[1] // f) * f
    b = a[:h, :w].reshape(h // f, f, w // f, f)
    return b.mean((1, 3)) if how == "mean" else b.max((1, 3))


def geo(shape, f=F):
    lat = m.LAT_TOP - (np.arange(shape[0]) + 0.5) * f / m.N
    dy = 111.32 * f / m.N
    return lat, dy * np.cos(np.radians(lat)), dy          # km per cell


def slope_deg(z, dx, dy):
    gy, gx = np.gradient(z)
    return np.degrees(np.arctan(np.hypot(gx / (dx[:, None] * 1000), gy / (dy * 1000))))


def candidates(z, s, flat, area_px, p=P):
    """Walk up the contour levels, following each area as a chain until it splits.

    Returns candidate areas with their chain id and the chain of the area they split from.
    """
    cliff = (s > p["cliff"]).astype(np.float32)
    out, prev, prev_chain, next_chain = [], None, {}, 1
    for t in p["levels"]:
        lab, n = ndi.label(z > t)
        if n == 0: break
        idx = np.arange(1, n + 1)
        area = ndi.sum(area_px, lab, idx)
        keep = idx[area >= p["min_km2"]]
        if keep.size == 0: break
        lab = np.where(np.isin(lab, keep), lab, 0)
        sl = ndi.find_objects(lab)
        # parent at the level below: label of any pixel of this area there
        par = {}
        for k in keep:
            box = sl[k - 1]; mk = lab[box] == k
            r, c = np.argwhere(mk)[0]
            par[k] = int(prev[box][r, c]) if prev is not None else 0
        # the largest piece of each parent carries its chain on; the others start new chains
        size = dict(zip(keep.tolist(), ndi.sum(area_px, lab, keep).tolist()))
        heir = {}
        for k, q in par.items():
            if q and (q not in heir or size[k] > size[heir[q]]): heir[q] = k
        chain, parent_chain = {}, {}
        for k, q in par.items():
            if q and heir.get(q) == k and q in prev_chain:
                chain[k] = prev_chain[q]; parent_chain[k] = None
            else:
                chain[k] = next_chain; parent_chain[k] = prev_chain.get(q, 0); next_chain += 1
        near = ndi.grey_dilation(lab, size=5)
        far = ndi.grey_dilation(lab, size=13)
        ring = (lab == 0) & (near > 0)
        outer = (lab == 0) & (near == 0) & (far > 0)
        rim = ndi.mean(cliff, np.where(ring, near, 0), keep)
        zin = ndi.median(z, lab, keep)
        zout = ndi.median(z, np.where(outer, far, 0), keep)
        areas = ndi.sum(area_px, lab, keep)
        fl = ndi.mean(flat, lab, keep)
        nc = 0
        for k, r, a, zi, zo, f in zip(keep, rim, areas, zin, zout, fl):
            if r >= p["rim"] and zi - zo >= p["drop"] and a <= p["max_km2"] and f >= p["flat"]:
                box = sl[k - 1]
                out.append(dict(level=t, rim=float(r), flat=float(f), area=float(a), zin=float(zi), zout=float(zo),
                                r0=box[0].start, c0=box[1].start, mask=lab[box] == k,
                                chain=chain[k], parent_chain=parent_chain[k]))
                nc += 1
        print(f"level {t}: {len(keep)} areas, {nc} candidates", flush=True)
        prev, prev_chain = lab, chain
    return out


def select(cands, p=P):
    """Pick one level per chain; link each chain to the nearest selected ancestor chain."""
    best, first_parent, by_chain = {}, {}, {}
    for c in cands:
        if c["parent_chain"] is not None: first_parent.setdefault(c["chain"], c["parent_chain"])
        by_chain.setdefault(c["chain"], []).append(c)
    for ch, cs in by_chain.items():
        # small high remnants of a plateau have steep rims too; only compare levels where the
        # area is still at least KEEP of the chain's largest qualifying area
        amax = max(c["area"] for c in cs)
        best[ch] = max((c for c in cs if c["area"] >= p["keep"] * amax), key=lambda c: c["rim"])
    # chains that never had their start recorded as a candidate still need ancestry
    for c in cands: first_parent.setdefault(c["chain"], 0)
    return best, first_parent


def run(p=P):
    z90 = np.load(D / "z90.npy").astype(np.float32)
    zmx = np.load(D / "z90max.npy").astype(np.float32) if (D / "z90max.npy").exists() else z90
    z, zm = down(z90), down(zmx, how="max")
    lat, dx, dy = geo(z.shape)
    # cliffs from the 90 m grid (a 180 m grid smears a 500 m wall over too many cells),
    # then the steepest 90 m cell in each 180 m cell
    _, dx90, dy90 = geo(z90.shape, 1)
    s = down(slope_deg(z90, dx90, dy90), how="max")
    # gentle ground on top: 180 m slope under FLAT_DEG
    flat = (slope_deg(ndi.uniform_filter(z, 2), dx, dy) < p["flat_deg"]).astype(np.float32)
    area_px = np.broadcast_to((dx * dy)[:, None], z.shape)
    best, _ = select(candidates(z, s, flat, area_px, p), p)

    # nesting by geometry: a plateau is inside the smallest larger plateau that covers at
    # least 90% of its outline
    order = sorted(best, key=lambda ch: -best[ch]["area"])
    num = {ch: i for i, ch in enumerate(order, 1)}
    box = {ch: (best[ch]["r0"], best[ch]["c0"], best[ch]["r0"] + best[ch]["mask"].shape[0], best[ch]["c0"] + best[ch]["mask"].shape[1]) for ch in order}
    within = {}
    for j, ch in enumerate(order):
        a0, b0, a1, b1 = box[ch]; mk = best[ch]["mask"]; host = 0
        for big in order[:j][::-1]:                       # smallest larger first
            A0, B0, A1, B1 = box[big]
            if A0 > a0 or B0 > b0 or A1 < a1 or B1 < b1:
                if not (A0 < a1 and a0 < A1 and B0 < b1 and b0 < B1): continue
            r0, c0, r1, c1 = max(a0, A0), max(b0, B0), min(a1, A1), min(b1, B1)
            if r0 >= r1 or c0 >= c1: continue
            ov = (mk[r0 - a0:r1 - a0, c0 - b0:c1 - b0] & best[big]["mask"][r0 - A0:r1 - A0, c0 - B0:c1 - B0]).sum()
            if ov >= 0.9 * mk.sum(): host = num[big]; break
        within[ch] = host
    lab = np.zeros(z.shape, np.int32)
    rows = []
    # rock type from geology.py (USGS map, Venezuela only), if it has been run
    ror = np.load(D / "roraima180.npy") if (D / "roraima180.npy").exists() else None
    ven = np.load(D / "venezuela180.npy") if (D / "venezuela180.npy").exists() else None
    for ch in order:
        c = best[ch]; i = num[ch]
        r0, c0, mk = c["r0"], c["c0"], c["mask"]
        if not within[ch]: lab[r0:r0 + mk.shape[0], c0:c0 + mk.shape[1]][mk] = i
        rr, cc = np.nonzero(mk)
        zz = zm[r0:r0 + mk.shape[0], c0:c0 + mk.shape[1]][mk]
        k = int(np.argmax(zz))
        tla, tlo = m.LAT_TOP - (r0 + rr[k] + 0.5) * F / m.N, m.LON_LEFT + (c0 + cc[k] + 0.5) * F / m.N
        cla, clo = m.LAT_TOP - (r0 + rr.mean() + 0.5) * F / m.N, m.LON_LEFT + (c0 + cc.mean() + 0.5) * F / m.N
        rows.append(dict(n=i, within=within[ch], lat=round(cla, 4), lon=round(clo, 4), area_km2=round(c["area"], 1),
                         rim_level_m=c["level"], top_m=int(zz.max()), top_lat=round(tla, 4), top_lon=round(tlo, 4),
                         flat_top=round(c["flat"], 3), summit_median_m=int(c["zin"]), foot_m=int(c["zout"]), drop_m=int(c["zin"] - c["zout"]),
                         rim_cliff=round(c["rim"], 3)))
        if ror is not None and ven is not None:
            win = (slice(r0, r0 + mk.shape[0]), slice(c0, c0 + mk.shape[1]))
            v = float(ven[win][mk].mean())
            rows[-1]["in_venezuela"] = round(v, 3)
            rows[-1]["on_roraima"] = round(float(ror[win][mk].mean()), 3) if v >= 0.5 else None
    np.save(D / "plateau_labels180.npy", lab)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    df = run()
    df.to_csv(D / "plateaus.csv", index=False)
    top = df[df.within == 0]
    print(len(df), "plateaus;", len(top), "not inside another;", round(top.area_km2.sum()), "km2 of summit in those")
    print(df.head(40).to_string())
