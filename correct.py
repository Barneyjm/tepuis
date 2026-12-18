"""Correct the Copernicus heights on plateaus where laser altimetry shows them to be wrong.

What the lasers show (lidar.py): over original TanDEM-X radar (FLM code 2) the DEM matches GEDI
and ICESat-2 to a few metres, on plateau tops as well as lowlands. All the large errors sit in
cells Copernicus filled from other elevation models (FLM code 3 and up): on some tepui summits
the radar left a void, the void was filled, and the fill was pinned at the wrong height
(Auyán ~240 m low). The error is roughly constant across a filled void
and fades out over its outer few hundred metres, where the fill was blended into the radar.

Model, per filled void touching a plateau: correction = O * [distance inside the void > x0 and DEM > zc],
with O, x0 and zc fitted to the laser shots in the void (median, least absolute error). x0 places
the cliff edge; the summit inside it gets O added. A void needs MIN_SHOTS laser shots beyond x0
from at least 2 passes to be corrected; voids with an offset under MIN_OFFSET are left alone
(checked, no shift). Voids without enough shots stay uncorrected and the plateau is flagged.
A second, rarer error is in the radar itself: on Roraima's southern summit TanDEM-X cells read ~435 m
low as a block (a phase-unwrapping error Copernicus did not catch). Such radar islands are found as
the parts of {DEM > zc} near the plateau that hold shifted laser shots, and get the shots' median offset.
Each plateau is checked by holding out one group of passes at a time and predicting it with a
correction rebuilt from the other passes.

    uv run python correct.py fit      # -> data/corrections.csv, data/corr/<n>.npy
    uv run python correct.py apply    # corrected heights into data/plateaus.csv (originals kept as *_dem)
"""
import sys, os
import numpy as np, pandas as pd
from scipy import ndimage as ndi
import atlas, lidar, mosaic as m

os.environ.setdefault("PROJ_NETWORK", "ON")
CORR = m.D / "corr"
FLM_URL = "https://copernicus-dem-30m.s3.amazonaws.com/{n}_DEM/AUXFILES/{n}_FLM.tif"
X0S = np.arange(0, 1201, 60)           # candidate cliff positions, metres inside the void edge
MIN_SHOTS, MIN_PASSES, MIN_OFFSET = 10, 2, 40.0
REACH = 3000.0                          # m: how far from a laser shot a correction may reach
NEAR = 33                              # 30 m cells (~1 km) around the plateau outline that count as its surroundings
_flm = {}


def flm30(lat, lon):
    """FLM (fill/edit mask) tile, cached as data/t30/F_N..W...npy; None if ocean."""
    import io, urllib.request, tifffile
    key = (lat, lon)
    if key in _flm: return _flm[key]
    f = atlas.T30 / f"F_N{lat:02d}_W{-lon:03d}.npy"
    if f.exists(): a = np.load(f)
    else:
        n = f"Copernicus_DSM_COG_10_N{lat:02d}_00_W{-lon:03d}_00"
        try: a = tifffile.imread(io.BytesIO(urllib.request.urlopen(FLM_URL.format(n=n), timeout=300).read())).astype(np.uint8)
        except Exception as e: print("no FLM", n, e); a = None
        if a is not None:
            assert a.shape == (3600, 3600), a.shape
            np.save(f, a)
    if len(_flm) > 12: _flm.pop(next(iter(_flm)))
    _flm[key] = a
    return a


def flm_window(R0, R1, C0, C1):
    out = np.zeros((R1 - R0, C1 - C0), np.uint8)
    for tr in range(R0 // 3600, (R1 - 1) // 3600 + 1):
        for tc in range(C0 // 3600, (C1 - 1) // 3600 + 1):
            a = flm30(m.LAT_TOP - tr - 1, m.LON_LEFT + tc)
            if a is None: continue
            r0, r1 = max(R0, tr * 3600), min(R1, (tr + 1) * 3600)
            c0, c1 = max(C0, tc * 3600), min(C1, (tc + 1) * 3600)
            out[r0 - R0:r1 - R0, c0 - C0:c1 - C0] = a[r0 - tr * 3600:r1 - tr * 3600, c0 - tc * 3600:c1 - tc * 3600]
    return out


def laser(n, lab, egm):
    """GEDI + ICESat-2 shots for plateau n, keeping only passes whose shots off the plateau match the DEM (cloud screen)."""
    parts = []
    for src, d in (("gedi", lidar.G), ("is2", lidar.I2)):
        if (d / f"{n}.parquet").exists():
            s = lidar.shots(n, lab, egm, d)
            if len(s): parts.append(s.assign(src=src))
    if not parts: return pd.DataFrame()
    df = pd.concat(parts, ignore_index=True)
    df["pass"] = df.src + ":" + df.orbit.astype(str)
    g = df[~df.on].groupby("pass").d.agg(["median", "size"])
    good = g[(g["size"] >= 10) & (g["median"].abs() < 15)].index
    return df[df["pass"].isin(good)].reset_index(drop=True)


def trusted(s, o, x0, zc):
    """A void's fit is trusted if enough shots in its shifted part come from 2+ passes that agree with the offset and with each other."""
    inner = s[(s.dist > x0) & (s.dem > zc)]
    if len(inner) < MIN_SHOTS or inner["pass"].nunique() < MIN_PASSES: return False
    pm = inner.groupby("pass").d.median()
    agree = (pm - o).abs() <= max(60.0, 0.3 * abs(o))
    q1, q3 = np.percentile(inner.d, [25, 75])
    return agree.sum() >= MIN_PASSES and agree.mean() >= 2 / 3 and (q3 - q1) <= max(60.0, 0.5 * abs(o))


def fit_void(d, dist, z):
    """Best (offset, x0, zc, mae) for one void's shots: the shifted part is the cells more than x0 inside
    the void and above DEM height zc (the summit; the void can also cover unshifted wall and talus)."""
    best = (0.0, 0.0, -1e9, float(np.abs(d).mean()))
    zcs = [-1e9] + list(np.unique(np.percentile(z, np.arange(10, 91, 10)))) if len(z) else [-1e9]
    for zc in zcs:
        for x0 in X0S:
            inner = (dist > x0) & (z > zc)
            if inner.sum() < MIN_SHOTS: break
            o = float(np.median(d[inner]))
            mae = float(np.abs(d - o * inner).mean())
            if mae < best[3] - 0.5: best = (o, float(x0), float(zc), mae)   # a more complex split must earn its keep
    return best


def fit_plateau(n, box, lab, egm, label30):
    """Correction raster (window origin, int16 metres) and a summary row for plateau n."""
    df = laser(n, lab, egm)
    _, la0, la1, lo0, lo1 = box
    R0, R1 = int((m.LAT_TOP - la1) * 3600), int((m.LAT_TOP - la0) * 3600)
    C0, C1 = int((lo0 - m.LON_LEFT) * 3600), int((lo1 - m.LON_LEFT) * 3600)
    R0, R1, C0, C1 = max(R0, 0), min(R1, 7 * 3600), max(C0, 0), min(C1, 10 * 3600)   # stay inside the study area
    F = flm_window(R0, R1, C0, C1)
    Z = atlas.window30(R0, R1, C0, C1)
    fill = F >= 3
    near = ndi.binary_dilation(label30(R0, R1, C0, C1, n), iterations=NEAR)
    comp, k = ndi.label(fill)
    ids = np.unique(comp[near & fill])
    ids = ids[ids > 0]
    dist = ndi.distance_transform_edt(fill) * 30.0
    row = dict(n=n, voids=len(ids), void_km2=round(float(np.isin(comp, ids).sum()) * 9e-4, 1),
               shots=len(df), passes=df["pass"].nunique() if len(df) else 0)
    if not len(df):
        row["status"] = "no laser data"
        return (R0, C0, np.zeros(F.shape, np.int16)), row
    r = ((m.LAT_TOP - df.lat.values) * 3600 - R0).astype(int).clip(0, F.shape[0] - 1)
    c = ((df.lon.values - m.LON_LEFT) * 3600 - C0).astype(int).clip(0, F.shape[1] - 1)
    df["r"], df["c"] = r, c
    df["void"] = comp[r, c]; df["dist"] = dist[r, c]; df["vfill"] = fill[r, c]; df["near"] = near[r, c]
    radar_near = near & ~fill

    def sampled(inner):
        """Cells the laser actually vouches for: within REACH of one of the shots behind a fit and no more than
        50 m above the highest DEM height they sampled. The correction is not extrapolated beyond that."""
        g = np.zeros(F.shape, bool); g[inner.r.values, inner.c.values] = True
        return (ndi.distance_transform_edt(~g) * 30.0 <= REACH) & (Z <= inner.dem.max() + 50)

    def build(tr):
        """Correction raster and fit details from the shots in tr."""
        corr = np.zeros(F.shape, np.int16)
        info = dict(fits=[], checked=0.0, unchecked=0.0, island_km2=0.0)
        for v in ids:                                   # 1) filled voids
            s = tr[tr.void == v]
            km2 = float((comp == v).sum()) * 9e-4
            o, x0, zc, _ = fit_void(s.d.values, s.dist.values, s.dem.values) if len(s) else (0.0, 0.0, -1e9, 0.0)
            if not len(s) or not trusted(s, o, x0, zc):
                info["unchecked"] += km2; continue
            info["checked"] += km2
            if abs(o) >= MIN_OFFSET:
                inner = s[(s.dist > x0) & (s.dem > zc)]
                info["fits"].append(o)
                corr[(comp == v) & (dist > x0) & (Z > zc) & sampled(inner)] = int(round(o))
        # 2) radar islands: summit areas measured by the radar but offset as a block (phase unwrapping),
        #    found as the parts of {DEM > zc} that hold shifted laser shots
        rs = tr[tr.near & ~tr.vfill]
        sh = rs[rs.d > 100]
        if len(sh) >= MIN_SHOTS and sh["pass"].nunique() >= MIN_PASSES:
            best = (float(np.abs(rs.d).mean()) - 0.5, None)
            for zc in np.unique(np.percentile(sh.dem, [0, 2, 5, 10, 20, 30])) - 1:
                lz, _ = ndi.label((Z > zc) & radar_near)
                hits = lz[sh.r.values, sh.c.values]
                keep = np.unique(hits[hits > 0])
                cnt = pd.Series(hits[hits > 0]).value_counts()
                keep = cnt[cnt >= 3].index.values
                if not len(keep): continue
                pin = np.isin(lz[rs.r.values, rs.c.values], keep)
                if pin.sum() < MIN_SHOTS: continue
                o = float(np.median(rs.d.values[pin]))
                mae = float(np.abs(rs.d.values - o * pin).mean())
                if mae < best[0]: best = (mae, (zc, o, np.isin(lz, keep), pin))
            if best[1] is not None:
                zc, o, area, pin = best[1]
                inner = rs[pin]
                pm = inner.groupby("pass").d.median()
                agree = (pm - o).abs() <= max(60.0, 0.3 * abs(o))
                if abs(o) >= MIN_OFFSET and agree.sum() >= MIN_PASSES and agree.mean() >= 2 / 3:
                    add = area & (corr == 0) & sampled(inner)
                    corr[add] = int(round(o)); info["fits"].append(o); info["island_km2"] += float(add.sum()) * 9e-4
        return corr, info

    corr, info = build(df)
    # hold-out check: rebuild without a group of passes, predict that group's shots near the plateau
    vs = df[df.near]
    passes = vs["pass"].unique()
    err0 = err1 = 0.0; nn = 0
    if len(passes) >= 3:
        for grp in np.array_split(np.random.default_rng(n).permutation(passes), min(10, len(passes))):
            te = vs[vs["pass"].isin(grp)]
            cf, _ = build(df[~df["pass"].isin(grp)])
            pred = cf[te.r.values, te.c.values]
            err0 += np.abs(te.d.values).sum(); err1 += np.abs(te.d.values - pred).sum(); nn += len(te)
    offs = info["fits"]
    on = df[df.on]
    checked, unchecked_km2 = info["checked"], info["unchecked"]
    row.update(void_km2_checked=round(checked, 1), void_km2_unchecked=round(unchecked_km2, 1),
               offset_m=round(max(offs, key=abs), 0) if offs else 0.0,
               corrected_km2=round(float((corr != 0).sum()) * 9e-4, 1), radar_island_km2=round(info["island_km2"], 1),
               shots_on=len(on), shots_on_radar=int((~on.vfill).sum()) if len(on) else 0,
               radar_on_median_m=round(float(np.median(on.d[~on.vfill])), 1) if len(on) and (~on.vfill).any() else np.nan,
               holdout_shots=nn, holdout_mae_before=round(err0 / nn, 1) if nn else np.nan,
               holdout_mae_after=round(err1 / nn, 1) if nn else np.nan)
    part = " (part unchecked)" if unchecked_km2 > 0.25 * (checked + unchecked_km2) else ""
    if offs: row["status"] = "corrected" + part
    elif checked > 0: row["status"] = "checked, no shift" + part
    elif len(ids) == 0: row["status"] = "radar only, no fill"
    else: row["status"] = "fill not checked"
    return (R0, C0, corr), row


def label30_factory(lab):
    def label30(R0, R1, C0, C1, n):
        rr, cc = np.arange(R0, R1) // 6, np.arange(C0, C1) // 6
        blk = np.asarray(lab[rr.min():rr.max() + 1, cc.min():cc.max() + 1]) == n
        return blk[np.ix_(rr - rr.min(), cc - cc.min())]
    return label30


def fit(only=None):
    from pyproj import Transformer
    egm = Transformer.from_crs("EPSG:4979", "EPSG:4326+3855", always_xy=True)
    lab = np.load(m.D / "plateau_labels180.npy", mmap_mode="r")
    l30 = label30_factory(lab)
    CORR.mkdir(exist_ok=True)
    rows = []
    for box in lidar.plateaus():
        n = box[0]
        if only and n not in only: continue
        if not (lidar.G / f"{n}.parquet").exists() and not (lidar.I2 / f"{n}.parquet").exists(): continue
        (R0, C0, corr), row = fit_plateau(n, box, lab, egm, l30)
        np.save(CORR / f"{n}.npy", corr); row.update(R0=R0, C0=C0)
        rows.append(row); print(row, flush=True)
    out = pd.DataFrame(rows)
    f = m.D / "corrections.csv"
    if only and f.exists():
        old = pd.read_csv(f); out = pd.concat([old[~old.n.isin(out.n)], out]).sort_values("n")
    out.to_csv(f, index=False)
    return out


def correction_window(R0, R1, C0, C1):
    """Summed laser correction (metres) on the global 30 m grid window; where plateau windows overlap, the larger correction wins."""
    out = np.zeros((R1 - R0, C1 - C0), np.float32)
    f = m.D / "corrections.csv"
    if not f.exists(): return out
    for _, r in pd.read_csv(f).iterrows():
        p = CORR / f"{int(r.n)}.npy"
        if not p.exists() or r.get("corrected_km2", 0) == 0: continue
        a = np.load(p, mmap_mode="r"); r0, c0 = int(r.R0), int(r.C0)
        a0, a1, b0, b1 = max(R0, r0), min(R1, r0 + a.shape[0]), max(C0, c0), min(C1, c0 + a.shape[1])
        if a0 >= a1 or b0 >= b1: continue
        blk = np.asarray(a[a0 - r0:a1 - r0, b0 - c0:b1 - c0], np.float32)
        cur = out[a0 - R0:a1 - R0, b0 - C0:b1 - C0]
        out[a0 - R0:a1 - R0, b0 - C0:b1 - C0] = np.where(np.abs(blk) > np.abs(cur), blk, cur)
    return out


_ctile = {}


def correction_tile(lat, lon):
    """Correction for one 1x1 degree tile (south-west corner lat, lon), cached in memory."""
    key = (lat, lon)
    if key not in _ctile:
        R0, C0 = (m.LAT_TOP - lat - 1) * 3600, (lon - m.LON_LEFT) * 3600
        _ctile[key] = correction_window(R0, R0 + 3600, C0, C0 + 3600)
        if len(_ctile) > 8: _ctile.pop(next(iter(_ctile)))
    return _ctile[key]


KEEP = ["top_m", "summit_median_m", "drop_m", "rays", "wall_share", "wall_share_300", "wall_med_m", "wall_p90_m",
        "max_slope_med", "talus_med_m", "wall_fill_share"]


def apply():
    """Put laser-corrected heights into data/plateaus.csv; the uncorrected values are kept once as <column>_dem."""
    import names, detect as d, walls
    df = pd.read_csv(m.D / "plateaus.csv")
    for c in KEEP:
        if c + "_dem" not in df: df[c + "_dem"] = df[c]
    cs = pd.read_csv(m.D / "corrections.csv").set_index("n")
    mk = names.masks(df.assign(**{c: df[c + "_dem"] for c in KEEP}))
    for c in ("top_lat", "top_lon"):
        if c + "_dem" not in df: df[c + "_dem"] = df[c]
    top, tlat, tlon, med, drop, status, off = [], [], [], [], [], [], []
    for k, r in df.iterrows():
        r0, c0, a = mk[k]                                   # 180 m mask
        R0, C0 = r0 * 6, c0 * 6; R1, C1 = R0 + a.shape[0] * 6, C0 + a.shape[1] * 6
        a30 = np.repeat(np.repeat(a, 6, 0), 6, 1)
        z = atlas.window30(R0, R1, C0, C1); cz = correction_window(R0, R1, C0, C1)
        zc = z + cz
        t = int(round(float(zc[a30].max()))) if a30.any() else int(r.top_m_dem)
        if t > r.top_m_dem:                                 # the highest point moved: record where it is now
            i, j = np.unravel_index(np.argmax(np.where(a30, zc, -1e9)), zc.shape)
            tlat.append(round(m.LAT_TOP - (R0 + i + 0.5) / 3600, 5)); tlon.append(round(m.LON_LEFT + (C0 + j + 0.5) / 3600, 5))
        else:
            tlat.append(r.top_lat_dem); tlon.append(r.top_lon_dem)
        shift = float(np.median(zc[a30]) - np.median(z[a30])) if a30.any() else 0.0
        top.append(max(t, int(r.top_m_dem)))
        med.append(int(round(r.summit_median_m_dem + shift)))
        drop.append(int(round(r.drop_m_dem + shift)))
        root = int(r.n if r.within == 0 else r.within)
        while root in df.n.values and int(df.loc[df.n == root, "within"].iloc[0]) != 0:
            root = int(df.loc[df.n == root, "within"].iloc[0])
        st = cs.status.get(root, "no laser data") if root in cs.index else "no laser data"
        status.append(st)
        v = cz[a30] if a30.any() else np.zeros(1)
        off.append(float(v[np.argmax(np.abs(v))]))       # largest correction on this plateau, with its sign
    df["top_m"], df["summit_median_m"], df["drop_m"] = top, med, drop
    df["top_lat"], df["top_lon"] = tlat, tlon
    df["laser_check"], df["laser_offset_m"] = status, np.round(off, 0)
    df.to_csv(m.D / "plateaus.csv", index=False)
    walls.CORRECT = True
    return walls.run()


if __name__ == "__main__":
    if sys.argv[1] == "fit": fit([int(x) for x in sys.argv[2:]] or None)
    elif sys.argv[1] == "apply": apply()
