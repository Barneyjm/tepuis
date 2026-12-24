"""Four global elevation models against the same laser shots: Copernicus GLO-30, FABDEM, NASADEM, ALOS AW3D30.

Every GEDI / ICESat-2 shot near a plateau (the cloud-screened shots correct.py uses) is compared with the nearest
cell of each model. NASADEM and AW3D30 heights are EGM96, so the laser height is converted for them; Copernicus
and FABDEM are EGM2008. Error = model minus laser: negative means the model is too low.

    uv run python demcompare.py sample    # -> data/demcompare.parquet
    uv run python demcompare.py report    # -> data/demcompare_plateaus.csv and the summary tables
    uv run python demcompare.py summits   # low summits counted one by one -> data/demcompare_summits.csv
    uv run python demcompare.py steep     # the same four models at steep.py's sites -> data/demcompare_steep.parquet
"""
import os, sys, time
os.environ["PROJ_NETWORK"] = "ON"
os.environ.setdefault("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
os.environ.setdefault("GDAL_HTTP_MAX_RETRY", "5"); os.environ.setdefault("GDAL_HTTP_RETRY_DELAY", "3")
import numpy as np, pandas as pd, rasterio
from pyproj import Transformer
import correct, mosaic as m

FAB = "https://data.bris.ac.uk/datasets/s5hqmjcdj8yo2ibzi9b4ew3sn"


def c2(v, pos, neg, w): return f"{pos if v >= 0 else neg}{abs(v):0{w}d}"


_tok = {}


def token(coll):
    """Planetary Computer's anonymous read token, renewed every 20 minutes."""
    import json, urllib.request
    if coll not in _tok or time.time() - _tok[coll][1] > 1200:
        r = urllib.request.urlopen(f"https://planetarycomputer.microsoft.com/api/sas/v1/token/{coll}", timeout=60)
        _tok[coll] = (json.load(r)["token"], time.time())
    return _tok[coll][0]


def urls(la, lo):
    """la, lo: lower-left corner of the 1-degree tile."""
    ns, ew = c2(la, "N", "S", 2), c2(lo, "E", "W", 3)
    a, o = la // 10 * 10, lo // 10 * 10
    z = f"{c2(a, 'N', 'S', 2)}{c2(o, 'E', 'W', 3)}-{c2(a + 10, 'N', 'S', 2)}{c2(o + 10, 'E', 'W', 3)}_FABDEM_V1-2.zip"
    cop = f"Copernicus_DSM_COG_10_{ns}_00_{ew}_00_DEM"
    return dict(cop=f"/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/{cop}/{cop}.tif",
                nasadem=f"/vsicurl/https://nasademeuwest.blob.core.windows.net/nasadem-cog/v001/NASADEM_HGT_{ns.lower()}{ew.lower()}.tif?{token('nasadem')}",
                alos=f"/vsicurl/https://ai4edataeuwest.blob.core.windows.net/alos-dem/AW3D30_global/ALPSMLC30_{c2(la,'N','S',3)}{ew}_DSM.tif?{token('alos-dem')}",
                fabdem=f"/vsizip//vsicurl/{FAB}/{z}/{ns}{ew}_FABDEM_V1-2.tif")


def shots():
    egm = Transformer.from_crs("EPSG:4979", "EPSG:4326+3855", always_xy=True)
    lab = np.load(m.D / "plateau_labels180.npy", mmap_mode="r")
    out = []
    for n in pd.read_csv(m.D / "plateaus.csv").n:
        s = correct.laser(int(n), lab, egm)
        if not len(s): continue
        R = ((m.LAT_TOP - s.lat.values) * 3600).astype(int); C = ((s.lon.values - m.LON_LEFT) * 3600).astype(int)
        F = correct.flm_window(R.min(), R.max() + 1, C.min(), C.max() + 1)
        out.append(s.assign(n=int(n), flm=F[R - R.min(), C - C.min()])[["n", "src", "pass", "beam", "lat", "lon", "H", "on", "flm"]])
    return pd.concat(out, ignore_index=True)


def read(job):
    """One model on one tile: heights at the shots (and slope, for Copernicus). Only the window holding shots is read."""
    from rasterio.windows import Window
    from scipy import ndimage as ndi
    y, x, k, lat, lon = job
    for attempt in range(4):
        try:
            with rasterio.open(urls(y, x)[k]) as ds:
                c, r = ~ds.transform * (lon, lat)
                r = np.floor(r).astype(int).clip(0, ds.height - 1); c = np.floor(c).astype(int).clip(0, ds.width - 1)
                r0, c0 = max(r.min() - 3, 0), max(c.min() - 3, 0)
                r1, c1 = min(r.max() + 4, ds.height), min(c.max() + 4, ds.width)
                z = ds.read(1, window=Window(c0, r0, c1 - c0, r1 - r0)).astype(np.float32); nd = ds.nodata
            break
        except Exception as e:
            err = str(e).split("?")[0][:120]; time.sleep(4)
    else:
        return f"MISSING {k} {y},{x}: {err}", None, None
    if nd is not None: z[z == nd] = np.nan
    z[z < -500] = np.nan
    s = None
    if k == "cop":
        gy, gx = np.gradient(z, 30.9, 30.9 * np.cos(np.radians(y + .5)))
        s = ndi.maximum_filter(np.degrees(np.arctan(np.hypot(gx, gy))), 3)[r - r0, c - c0]
    return "", z[r - r0, c - c0], s


def sample():
    from concurrent.futures import ThreadPoolExecutor
    f = m.D / "demcompare_shots.parquet"
    if f.exists(): a = pd.read_parquet(f)
    else:
        a = shots(); a.to_parquet(f)
    print(len(a), "shots", flush=True)
    t96 = Transformer.from_crs("EPSG:4326+3855", "EPSG:4326+5773", always_xy=True)
    a["H96"] = t96.transform(a.lon.values, a.lat.values, a.H.values)[2]
    assert np.isfinite(a.H96).all() and 0.01 < (a.H96 - a.H).abs().max() < 20, "EGM96 conversion did not run"
    la, lo = np.floor(a.lat.values).astype(int), np.floor(a.lon.values).astype(int)
    out = {k: np.full(len(a), np.nan) for k in ("cop", "nasadem", "alos", "fabdem", "slope")}
    for c in ("nasadem", "alos-dem"): token(c)
    jobs, where = [], []
    for y, x in sorted(set(zip(la, lo))):
        i = np.where((la == y) & (lo == x))[0]
        for k in ("cop", "nasadem", "alos", "fabdem"):
            jobs.append((y, x, k, a.lat.values[i], a.lon.values[i])); where.append(i)
    with ThreadPoolExecutor(10) as ex:
        for q, (j, i, (msg, v, s)) in enumerate(zip(jobs, where, ex.map(read, jobs))):
            if msg: print(msg, flush=True); continue
            out[j[2]][i] = v
            if s is not None: out["slope"][i] = s
            if q % 20 == 0: print(f"{q}/{len(jobs)}", flush=True)
    a = a.assign(**out)
    a.to_parquet(m.D / "demcompare.parquet")
    print("done", len(a), a[["cop", "nasadem", "alos", "fabdem"]].notna().mean().round(4).to_dict())


MODELS = dict(cop="Copernicus", fabdem="FABDEM", nasadem="NASADEM", alos="AW3D30")


def report():
    a = pd.read_parquet(m.D / "demcompare.parquet")
    for k in MODELS: a["e_" + k] = a[k] - (a.H96 if k in ("nasadem", "alos") else a.H)
    E = ["e_" + k for k in MODELS]
    p = pd.read_csv(m.D / "plateaus.csv").set_index("n")
    f = a[(a.slope < 12) & a[E].notna().all(axis=1)]          # flat ground, and only shots all four models cover
    u = f.sort_values("on").drop_duplicates(["pass", "beam", "lat", "lon"], keep="last")
    def table(lbl, s):
        print(f"\n{lbl}: {len(s)} shots")
        for k, nm in MODELS.items():
            e = s["e_" + k]
            print(f"  {nm:11} median {e.median():7.1f}  mean abs {e.abs().mean():6.1f}  below -100 m {100*(e<-100).mean():5.2f}%  above +100 m {100*(e>100).mean():5.2f}%")
    table("flat ground off the plateaus", u[~u.on])
    table("flat plateau tops, Copernicus original radar", u[u.on & (u.flm == 2)])
    table("flat plateau tops, Copernicus filled", u[u.on & (u.flm >= 3)])
    rows = []
    for n, g in f[f.on].groupby("n"):
        if p.within.get(n, 1) != 0 or len(g) < 10: continue
        r = dict(n=n, name=p.loc[n, "name"], shots=len(g), passes=g["pass"].nunique(), filled=round((g.flm >= 3).mean(), 2))
        for k in MODELS:
            pm = g.groupby("pass")["e_" + k].agg(["median", "size"]); pm = pm[pm["size"] >= 3]["median"]
            med = g["e_" + k].median()
            r[k] = round(med, 1); r[k + "_agree"] = int(((pm - med).abs() <= max(30, .3 * abs(med))).sum())
        rows.append(r)
    t = pd.DataFrame(rows); t.to_csv(m.D / "demcompare_plateaus.csv", index=False)
    print(f"\n{len(t)} top-level plateaus with 10+ flat laser shots on top. Median error on top worse than -100 m, 2+ passes agreeing:")
    for k, nm in MODELS.items():
        b = t[(t[k] < -100) & (t[k + "_agree"] >= 2)]
        print(f"  {nm:11} {len(b):3d}   (-50 m: {((t[k] < -50) & (t[k+'_agree'] >= 2)).sum()})   above +50 m: {((t[k] > 50) & (t[k+'_agree'] >= 2)).sum()}")
    b = t[(t[list(MODELS)].abs().max(axis=1) > 50)].sort_values("cop")
    print(b.drop(columns=[c for c in b if c.endswith("_agree")]).to_string(index=False))
    r = a[(a.n == 31) & a.on]
    print("\nerror correlation between models on tops with any error over 50 m:"); print(b[list(MODELS)].corr().round(2).to_string())
    print("Roraima top by Copernicus mask:"); print(r[r.slope < 12].groupby(r.flm == 2)[E].median().round(0).to_string())


def steep():
    """The four models at the steep places outside the tepuis, on steep.py's screened ICESat-2 segments."""
    import steep as st
    from concurrent.futures import ThreadPoolExecutor
    a = st.load().reset_index(drop=True)
    a["H96"] = Transformer.from_crs("EPSG:4326+3855", "EPSG:4326+5773", always_xy=True).transform(a.lon.values, a.lat.values, a.H.values)[2]
    assert np.isfinite(a.H96).all() and 0.01 < (a.H96 - a.H).abs().max() < 20, "EGM96 conversion did not run"
    la, lo = np.floor(a.lat.values).astype(int), np.floor(a.lon.values).astype(int)
    for c in ("nasadem", "alos-dem"): token(c)
    out = {k: np.full(len(a), np.nan) for k in MODELS}
    jobs, where = [], []
    for site, y, x in sorted(set(zip(a.site, la, lo))):
        i = np.where((a.site == site) & (la == y) & (lo == x))[0]
        for k in MODELS: jobs.append((y, x, k, a.lat.values[i], a.lon.values[i])); where.append(i)
    with ThreadPoolExecutor(10) as ex:
        for j, i, (msg, v, _) in zip(jobs, where, ex.map(read, jobs)):
            if msg: print(msg, flush=True)
            else: out[j[2]][i] = v
    a = a.assign(**out)
    for k in MODELS: a["e_" + k] = a[k] - (a.H96 if k in ("nasadem", "alos") else a.H)
    a.to_parquet(m.D / "demcompare_steep.parquet")
    E = ["e_" + k for k in MODELS]
    f = a[a.slope < 12]
    top = f[f.dem >= f.groupby("site").dem.transform(lambda z: z.quantile(.8))]
    print("median error on flat high ground (top fifth of each site):")
    print(top.groupby("site")[E].median().round(1).assign(n=top.groupby("site").size()).to_string())
    print("\nflat ground Copernicus filled:")
    g = f[~f.flm.isin([1, 2])]; print(g.groupby("site")[E].median().round(1).assign(n=g.groupby("site").size(), passes=g.groupby("site")["pass"].nunique()).to_string())
    print("\nflat cells where a model is over 100 m low (segments / passes):")
    for k, nm in MODELS.items():
        b = f[f["e_" + k] < -100]
        print(f"  {nm:11}", {s: (len(q), q["pass"].nunique()) for s, q in b.groupby("site")})


LINK, MIN_SHOTS, MIN_PASSES = 2000, 5, 2          # 2 km: laser tracks leave gaps of 1 km and more on one summit


def summits():
    """Low summits one by one: groups of flat on-plateau readings where a model is off by 100 m or more, linked within
    LINK metres. A group counts if it has MIN_SHOTS readings, MIN_PASSES passes that each agree with its median to
    max(30 m, 30%), and most flat readings within 250 m of its members are off too, and
    most passes there as well (so rims, stray shots and a single bad pass drop out). Different tepuis are never merged.
    The same rules on readings 100 m too HIGH give the false-alarm rate."""
    from scipy.spatial import cKDTree
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    a = pd.read_parquet(m.D / "demcompare.parquet")
    for k in MODELS: a["e_" + k] = a[k] - (a.H96 if k in ("nasadem", "alos") else a.H)
    p = pd.read_csv(m.D / "plateaus.csv").set_index("n")
    a = a[a.on & (a.slope < 12)].drop_duplicates(["pass", "beam", "lat", "lon"]).reset_index(drop=True)
    w = p.within.to_dict()
    def root(n):
        while w.get(n, 0): n = w[n]
        return n
    a["n"] = a.n.map({n: root(n) for n in a.n.unique()})
    xy = np.c_[a.n * 1e6 + (a.lon + 64) * 111320 * np.cos(np.radians(5)), a.lat * 110570]
    tree = cKDTree(xy)
    def groups(bad):
        i = np.where(bad)[0]
        if not len(i): return []
        q = cKDTree(xy[i]).query_pairs(LINK, output_type="ndarray")
        _, l = connected_components(coo_matrix((np.ones(len(q)), (q[:, 0], q[:, 1])), shape=(len(i), len(i))), directed=False)
        return [i[l == j] for j in np.unique(l) if (l == j).sum() >= MIN_SHOTS]
    def good(g, e, bad):
        med = np.median(e[g]); pm = pd.Series(e[g]).groupby(a["pass"].values[g]).median()
        if ((pm - med).abs() <= max(30, .3 * abs(med))).sum() < MIN_PASSES: return False
        near = np.unique(np.concatenate(tree.query_ball_point(xy[g], 250)).astype(int))
        off = pd.Series(e[near]).groupby(a["pass"].values[near]).median().abs() > 100        # one vote per pass
        return bad[near].mean() > .5 and off.mean() > .5
    E = {k: a["e_" + k].values for k in MODELS}
    print("groups that pass, too low / too high:")
    for k, nm in MODELS.items():
        lo = [g for g in groups(E[k] < -100) if good(g, E[k], E[k] < -100)]; hi = [g for g in groups(E[k] > 100) if good(g, E[k], E[k] > 100)]
        print(f"  {nm:11} {len(lo):3d} / {len(hi)}")
    anylow = np.min([E[k] for k in MODELS], axis=0) < -100               # one list of summits for all four models
    rows = []
    for g in groups(anylow):
        ok = {k: good(g[E[k][g] < -100], E[k], E[k] < -100) if (E[k][g] < -100).sum() >= MIN_SHOTS else False for k in MODELS}
        if not any(ok.values()): continue
        n = int(a.n.values[g][0]) if a.n.nunique() == 1 else int(pd.Series(a.n.values[g]).mode()[0])
        rows.append(dict(n=n, name=p.loc[n, "name"], lat=round(a.lat.values[g].mean(), 3), lon=round(a.lon.values[g].mean(), 3), shots=len(g), passes=len(set(a["pass"].values[g])),
                         laser_m=round(np.median(a.H.values[g])), filled=round(float((a.flm.values[g] >= 3).mean()), 2),
                         **{k: round(float(np.median(E[k][g]))) for k in MODELS}, low_in=" ".join(k for k in MODELS if ok[k])))
    t = pd.DataFrame(rows).sort_values("cop"); t.to_csv(m.D / "demcompare_summits.csv", index=False)
    pd.set_option("display.width", 220); print(f"\n{len(t)} summits on {t.n.nunique()} plateaus low in at least one model"); print(t.to_string(index=False))
    print(t.low_in.value_counts().to_string())


if __name__ == "__main__": dict(sample=sample, report=report, steep=steep, summits=summits)[sys.argv[1]]()
