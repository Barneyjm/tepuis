"""Where in the world did Copernicus GLO-30 fill a gap with shuttle (SRTM) data, and is that fill wrong?

    uv run python globalfill.py mask [N]    # every tile's fill mask -> data/globalfill/patches.parquet (N = random test tiles)
    uv run python globalfill.py compare [N] # patches of 100+ cells against ALOS at 120 m -> data/globalfill/compare.parquet
    uv run python globalfill.py verify      # laser check of the candidates -> data/globalfill/verified.parquet (resumable)
    uv run python globalfill.py blind       # laser check of a random sample where the two models agree -> data/globalfill/blind.parquet (resumable)
    uv run python globalfill.py tally       # judge the patches at two slope limits -> data/globalfill/verified_tally.csv

A patch is a connected group of 30+ cells whose fill mask is SRTM90, SRTM30 or SRTM30plus (codes 4, 5, 7).
"""
import os, sys, time, random
os.environ.setdefault("PROJ_NETWORK", "ON")
import numpy as np, pandas as pd
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

OUT = Path(__file__).parent / "data" / "globalfill"
BUCKET = "https://copernicus-dem-30m.s3.amazonaws.com"
SRTM = (4, 5, 7)
KNOWN = ["Copernicus_DSM_COG_10_N37_00_W111_00", "Copernicus_DSM_COG_10_N05_00_W061_00", "Copernicus_DSM_COG_10_N05_00_W063_00"]
_s = None


def corner(t):
    p = t.split("_")
    return int(p[4][1:]) * (1 if p[4][0] == "N" else -1), int(p[6][1:]) * (1 if p[6][0] == "E" else -1)


def get(url):
    global _s
    import requests
    from requests.adapters import HTTPAdapter
    if _s is None:
        _s = requests.Session(); _s.mount("https://", HTTPAdapter(pool_maxsize=16, max_retries=3))
    r = _s.get(url, timeout=60); r.raise_for_status()
    return r.content


def patches(t):
    import rasterio
    from rasterio.io import MemoryFile
    from scipy import ndimage as ndi
    try:
        with MemoryFile(get(f"{BUCKET}/{t}_DEM/AUXFILES/{t}_FLM.tif")) as mf, mf.open() as ds:
            a = ds.read(1); tr = ds.transform
    except Exception as e:
        return t, str(e)[:100], []
    f = np.isin(a, SRTM)
    if f.sum() < 30: return t, "", []
    lab, n = ndi.label(f, np.ones((3, 3)))
    size = np.bincount(lab.ravel()); box = ndi.find_objects(lab)
    out = []
    for i in np.where(size[1:] >= 30)[0]:
        r, c = box[i]
        out.append((t, int(size[i + 1]), r.start, r.stop, c.start, c.stop, tr.f + tr.e * (r.start + r.stop) / 2, tr.c + tr.a * (c.start + c.stop) / 2, a.shape[0], a.shape[1]))
    return t, "", out


def chunk(ts):
    with ThreadPoolExecutor(6) as ex: return list(ex.map(patches, ts))


def mask(n=None):
    T = [l.strip()[:-4] for l in open(OUT / "tiles.txt") if l.strip()]
    T = [t for t in T if -57 <= corner(t)[0] < 60]              # shuttle coverage
    if n: random.seed(1); T = KNOWN + random.sample(T, n)
    else: random.seed(2); random.shuffle(T)
    t0 = time.time(); rows, bad, done = [], [], 0
    parts = [T[i:i + 24] for i in range(0, len(T), 24)]
    with ProcessPoolExecutor(8, initializer=os.nice, initargs=(10,)) as ex:
        for q, res in enumerate(ex.map(chunk, parts)):
            for t, e, o in res:
                done += 1; rows += o
                if e: bad.append((t, e))
            if q % 25 == 0: print(f"{done}/{len(T)} tiles, {len(rows)} patches, {len(bad)} failed, {time.time() - t0:.0f} s", flush=True)
    d = pd.DataFrame(rows, columns="tile cells r0 r1 c0 c1 lat lon h w".split())
    d.to_parquet(OUT / ("patches_test.parquet" if n else "patches.parquet"))
    pd.DataFrame(bad, columns=["tile", "error"]).to_csv(OUT / ("failed_test.csv" if n else "failed.csv"), index=False)
    print(f"done {done} tiles in {time.time() - t0:.0f} s; {len(d)} patches in {d.tile.nunique()} tiles; failed {len(bad)} {bad[:3]}")
    return d


def alos_url(t):
    import demcompare as dc
    la, lo = corner(t)
    return f"https://ai4edataeuwest.blob.core.windows.net/alos-dem/AW3D30_global/ALPSMLC30_{dc.c2(la, 'N', 'S', 3)}{dc.c2(lo, 'E', 'W', 3)}_DSM.tif?{dc.token('alos-dem')}"


def quarter(url):
    """The 4x overview (about 120 m) of a cloud-optimised GeoTIFF."""
    import rasterio
    with rasterio.Env(CPL_VSIL_CURL_CHUNK_SIZE=524288, GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MAX_RETRY=4, GDAL_HTTP_RETRY_DELAY=2,
                      VSI_CACHE=False, CPL_VSIL_CURL_CACHE_SIZE=16777216):
        with rasterio.open("/vsicurl/" + url) as ds:
            z = ds.read(1, out_shape=(900, 900)).astype(np.float32)      # 900 = a quarter of 3600: picks that overview
    z[z < -500] = np.nan
    return z


def compare_tile(t):
    """Per patch of 100+ cells: Copernicus minus ALOS on ground ALOS calls flat, and the drop round it."""
    from rasterio.io import MemoryFile
    from scipy import ndimage as ndi
    try:
        with MemoryFile(get(f"{BUCKET}/{t}_DEM/AUXFILES/{t}_FLM.tif")) as mf, mf.open() as ds: a = ds.read(1)
        lab, n = ndi.label(np.isin(a, SRTM), np.ones((3, 3)))
        size = np.bincount(lab.ravel()); size[0] = 0
        if size.max() < 100: return t, "", []
        cop, al = quarter(f"{BUCKET}/{t}_DEM/{t}_DEM.tif"), quarter(alos_url(t))
    except Exception as e:
        return t, str(e).split("?")[0][:100], []
    r = np.minimum((np.arange(900) + .5) * a.shape[0] / 900, a.shape[0] - 1).astype(int)
    c = np.minimum((np.arange(900) + .5) * a.shape[1] / 900, a.shape[1] - 1).astype(int)
    L = lab[np.ix_(r, c)]; L[size[L] < 100] = 0
    la, lo = corner(t)
    gy, gx = np.gradient(al, 123.7, 123.7 * np.cos(np.radians(la + .5)))
    flat = np.hypot(gx, gy) < np.tan(np.radians(15))
    use = (L > 0) & flat & np.isfinite(al) & np.isfinite(cop)
    if not use.any(): return t, "", []
    d = cop - al
    # local offset between the models on unfilled flat ground, so datum and tile biases drop out
    ref = flat & (a[np.ix_(r, c)] == 2) & np.isfinite(d)
    base = float(np.median(d[ref])) if ref.sum() > 50 else 0.0
    near_min = ndi.minimum_filter(np.nan_to_num(al, nan=9e3), 9)          # lowest ground within about 500 m
    g = pd.DataFrame(dict(p=L[use], d=d[use] - base, z=al[use], drop=(al - near_min)[use], r=np.nonzero(use)[0], c=np.nonzero(use)[1])).groupby("p")
    out = [(t, int(p), int(size[p]), len(q), float(q.d.median()), float((q.d - q.d.median()).abs().median()), float(q.z.median()), float(q["drop"].median()),
            la + 1 - (q.r.median() + .5) / 900, lo + (q.c.median() + .5) / 900) for p, q in g]
    return t, "", out


def chunk2(ts):
    with ThreadPoolExecutor(10) as ex: return list(ex.map(compare_tile, ts))


def compare(n=None):
    T = [l.strip()[:-4] for l in open(OUT / "tiles.txt") if l.strip()]
    T = [t for t in T if -57 <= corner(t)[0] < 60]
    if n: random.seed(1); T = KNOWN + random.sample(T, n)
    else: random.seed(2); random.shuffle(T)
    t0 = time.time(); rows, bad, done = [], [], 0
    tag = "_test" if n else ""
    def save():
        d = pd.DataFrame(rows, columns="tile patch cells flat120 diff mad z drop lat lon".split())
        d.to_parquet(OUT / f"compare{tag}.parquet"); pd.DataFrame(bad, columns=["tile", "error"]).to_csv(OUT / f"compare_failed{tag}.csv", index=False)
        return d
    with ProcessPoolExecutor(8, initializer=os.nice, initargs=(10,)) as ex:
        for q, res in enumerate(ex.map(chunk2, [T[i:i + 20] for i in range(0, len(T), 20)])):
            for t, e, o in res:
                done += 1; rows += o
                if e: bad.append((t, e))
            if q % 20 == 19: save(); print(f"{done}/{len(T)} tiles, {len(rows)} patches, {len(bad)} failed, {time.time() - t0:.0f} s", flush=True)
    d = save()
    print(f"done {done} tiles in {time.time() - t0:.0f} s; {len(d)} patches with flat ground; {(d['diff'] < -50).sum()} over 50 m low; failed {len(bad)} {bad[:3]}")
    return d


MARGIN, HALF = 0.03, 0.1          # degrees: ground kept round a patch to screen passes; most of a big patch looked at


def gedi(box):
    """GEDI L2A ground returns in a box (lat0, lat1, lon0, lon1), quality-filtered as in lidar.py."""
    from sliderule import gedi as gd
    la0, la1, lo0, lo1 = box
    poly = [{"lon": lo0, "lat": la0}, {"lon": lo1, "lat": la0}, {"lon": lo1, "lat": la1}, {"lon": lo0, "lat": la1}, {"lon": lo0, "lat": la0}]
    for k in range(3):
        try: d = gd.gedi02ap({"poly": poly, "degrade_flag": 0, "l2_quality_flag": 1}); break
        except Exception as e: err = e; time.sleep(5)
    else: raise RuntimeError(f"GEDI: {err}")
    if not len(d) or "geometry" not in d: return pd.DataFrame()
    return pd.DataFrame({"lon": d.geometry.x.values, "lat": d.geometry.y.values, "h_ell": d.elevation_lm.values, "beam": d.beam.values, "pass": d.orbit.values})


def laser_at(row):
    """GEDI and ICESat-2 ground readings on one patch, against all four models at 30 m. A pass is kept only if 10+ of its
    readings on original radar ground round the patch match Copernicus to 15 m (median): the cloud screen correct.py uses."""
    import steep, demcompare as dc
    from rasterio.io import MemoryFile
    from scipy import ndimage as ndi
    from pyproj import Transformer
    t = row.tile; f = OUT / "laser" / f"{t}_{row.patch}_both.parquet"
    if f.exists(): return pd.read_parquet(f)
    with MemoryFile(get(f"{BUCKET}/{t}_DEM/AUXFILES/{t}_FLM.tif")) as mf, mf.open() as ds: a = ds.read(1); tr = ds.transform
    lab, _ = ndi.label(np.isin(a, SRTM), np.ones((3, 3)))
    r, c = ndi.find_objects(lab, max_label=int(row.patch))[int(row.patch) - 1]
    la, lo = corner(t)
    y1, y0 = tr.f + tr.e * r.start, tr.f + tr.e * r.stop; x0, x1 = tr.c + tr.a * c.start, tr.c + tr.a * c.stop
    y0, y1 = max(y0, row.lat - HALF, la) - MARGIN, min(y1, row.lat + HALF, la + 1) + MARGIN
    x0, x1 = max(x0, row.lon - HALF, lo) - MARGIN, min(x1, row.lon + HALF, lo + 1) + MARGIN
    box = (max(y0, la + 1e-4), min(y1, la + 1 - 1e-4), max(x0, lo + 1e-4), min(x1, lo + 1 - 1e-4))     # stay on this tile
    parts = []
    for src, get_laser in (("is2", steep.laser), ("gedi", gedi)):
        q = get_laser(box)
        if len(q): parts.append(q.assign(src=src, **{"pass": src + ":" + q["pass"].astype(str)}))
    d = pd.concat(parts, ignore_index=True)[["src", "pass", "beam", "lat", "lon", "h_ell"]] if parts else pd.DataFrame()
    if len(d):
        d["beam"] = d.beam.astype(str)
        rr = np.floor((d.lat.values - tr.f) / tr.e).astype(int).clip(0, a.shape[0] - 1); cc = np.floor((d.lon.values - tr.c) / tr.a).astype(int).clip(0, a.shape[1] - 1)
        d["on"], d["flm"] = lab[rr, cc] == row.patch, a[rr, cc]
        d["H"] = Transformer.from_crs("EPSG:4979", "EPSG:4326+3855", always_xy=True).transform(d.lon.values, d.lat.values, d.h_ell.values)[2]
        d["H96"] = Transformer.from_crs("EPSG:4326+3855", "EPSG:4326+5773", always_xy=True).transform(d.lon.values, d.lat.values, d.H.values)[2]
        msg, v, sl = dc.read((la, lo, "cop", d.lat.values, d.lon.values))
        if msg: raise RuntimeError(msg)
        d["e_cop"], d["slope"] = v - d.H, sl
        g = d[(d.flm == 2) & (d.slope < 25)].groupby("pass").e_cop.agg(["median", "size"])
        d["kept"] = d["pass"].isin(g[(g["size"] >= 10) & (g["median"].abs() < 15)].index)
        d = d[d.on].reset_index(drop=True)
    if len(d):
        for k in ("fabdem", "nasadem", "alos"):
            msg, v, _ = dc.read((la, lo, k, d.lat.values, d.lon.values))
            d["e_" + k] = np.nan if msg else v - (d.H96 if k in ("nasadem", "alos") else d.H)
    f.parent.mkdir(exist_ok=True); d.to_parquet(f)
    return d


def summary(row):
    """One line per patch, from screened readings on ground Copernicus calls flat (under 12 degrees)."""
    o = dict(lat=round(row.lat, 3), lon=round(row.lon, 3), cells=row.cells, vs_alos=round(row.diff))
    try: d = laser_at(row)
    except Exception as e: return dict(o, error=str(e).split("?")[0][:120])
    if not len(d): return dict(o, on_patch=0, n=0)
    k = d[d.kept & (d.slope < 12)]
    o.update(on_patch=len(d), n=len(k), is2=int((k.src == "is2").sum()), gedi=int((k.src == "gedi").sum()), passes=k["pass"].nunique())
    if len(k):
        for x in ("cop", "fabdem", "nasadem", "alos"): o[x] = round(float(k["e_" + x].median()), 1)
        for x in ("is2", "gedi"): o["cop_" + x] = round(float(k[k.src == x].e_cop.median()), 1) if (k.src == x).any() else np.nan
        pm = k.groupby("pass").e_cop.median(); o["agree"] = int(((pm - o["cop"]).abs() <= max(30, .3 * abs(o["cop"]))).sum())
    return o


def _init():
    import sliderule
    os.environ["PROJ_NETWORK"] = "ON"; os.nice(10); sliderule.init(rethrow=True)


def candidates():
    """Patches 100 m+ below ALOS (low), 100 m+ above it (high), and a random 150 beside steep drops where the two agree."""
    d = pd.read_parquet(OUT / "compare.parquet"); d = d[d.flat120 >= 5]
    lo, hi = d[d["diff"] < -100].sort_values("diff"), d[d["diff"] > 100].sort_values("diff", ascending=False)
    ag = d[(d["diff"].abs() < 50) & (d["drop"] >= 150)]
    print(f"{len(lo)} low, {len(hi)} high, {len(ag)} agreeing beside a 150 m+ drop", flush=True)
    return pd.concat([lo.assign(kind="low"), ag.sample(150, random_state=1).assign(kind="agree"), hi.assign(kind="high")])


def _one(x):
    import types
    return dict(kind=x["kind"], tile=x["tile"], patch=x["patch"], **summary(types.SimpleNamespace(**x)))


def verify(workers=8):
    from concurrent.futures import as_completed
    c = candidates().to_dict("records"); t0 = time.time(); out = []
    with ProcessPoolExecutor(workers, initializer=_init) as ex:
        for q, f in enumerate(as_completed([ex.submit(_one, x) for x in c])):
            out.append(f.result())
            if q % 10 == 9: pd.DataFrame(out).to_parquet(OUT / "verified.parquet"); print(f"{q + 1}/{len(c)} {time.time() - t0:.0f} s", flush=True)
    v = pd.DataFrame(out); v.to_parquet(OUT / "verified.parquet"); print("done", len(v), "errors", int(v.error.notna().sum()) if "error" in v else 0)


DROPS, BIG = [-1, 50, 150, 9e9], 1000      # metres of drop in ALOS; cells (about 1 km2)
WANT = {(0, 0): 200, (1, 0): 300, (2, 0): 400, (0, 1): 200, (1, 1): 200, (2, 1): 200}     # (drop class, big): patches drawn


def frame():
    """Every patch where Copernicus and ALOS agree, by drop and size. No drop cut-off: where both models are low the drop
    is understated (Kukenan's patch shows only 69 m), so a cut-off would hide the very errors being looked for."""
    d = pd.read_parquet(OUT / "compare.parquet"); d = d[(d.flat120 >= 5) & (d["diff"].abs() < 50)].copy()
    d["dc"], d["big"] = pd.cut(d["drop"], DROPS, labels=False), (d.cells >= BIG).astype(int)
    return d


def blind(workers=16):
    from concurrent.futures import as_completed
    d = frame(); N = d.groupby(["dc", "big"]).size(); print(N.to_string(), flush=True)
    c = pd.concat([d[(d.dc == k[0]) & (d.big == k[1])].sample(min(n, N[k]), random_state=11) for k, n in WANT.items()])
    c = c.assign(kind="blind").sample(frac=1, random_state=12); extra = c.set_index(["tile", "patch"])[["dc", "big", "drop", "z"]]
    t0 = time.time(); out = []
    def save(): pd.DataFrame(out).join(extra, on=["tile", "patch"]).to_parquet(OUT / "blind.parquet")
    with ProcessPoolExecutor(workers, initializer=_init) as ex:
        for q, f in enumerate(as_completed([ex.submit(_one, x) for x in c.to_dict("records")])):
            out.append(f.result())
            if q % 20 == 19: save(); print(f"BLIND {q + 1}/{len(c)} {time.time() - t0:.0f} s, {sum('error' in o for o in out)} errors", flush=True)
    save(); print("BLIND done", len(out), "errors", sum("error" in o for o in out), flush=True)


def tally():
    """A patch is judged if 5+ kept readings and 2+ passes, most of them, agree on its median error."""
    pd.set_option("display.width", 240); pd.set_option("display.max_rows", 200)
    v=pd.read_parquet(OUT / 'verified.parquet')
    def judge(r,S):
        d=pd.read_parquet(OUT / 'laser' / f'{r.tile}_{r.patch}_both.parquet')
        if not len(d): return dict(n=0)
        k=d[d.kept&(d.slope<S)]
        if len(k)<5: return dict(n=len(k),nk=int(d.kept.sum()))
        pm=k.groupby('pass').e_cop.median(); m=k.e_cop.median(); ag=((pm-m).abs()<=max(30,.3*abs(m))).sum()
        lo=k.groupby('pass').e_cop.apply(lambda e:(e<-100).mean()>.5)
        am=k.e_alos.median()
        return dict(n=len(k),nk=int(d.kept.sum()),passes=len(pm),agree=ag,ok=bool(ag>=2 and ag/len(pm)>.5),cop=round(m),nas=round(k.e_nasadem.median()),alos=round(am),mad=round((k.e_cop-m).abs().median()),lowshare=round((k.e_cop<-100).mean(),2),bothlow=round(((k.e_cop<-100)&(k.e_alos<-100)).mean(),2))
    for S in (12,25):
        j=pd.concat([v[['kind','lat','lon','cells','vs_alos']],pd.DataFrame([judge(r,S) for r in v.itertuples()],index=v.index)],axis=1); j['ok']=j.ok.fillna(False).astype(bool)
        print('slope <',S)
        for k,g in j.groupby('kind'):
            o=g[g.ok]; print(' ',k,len(g),'judged',len(o),'| Cop low>100',(o.cop<-100).sum(),'| Cop -50..-100',((o.cop>=-100)&(o.cop<-50)).sum(),'| within 50',(o.cop.abs()<=50).sum(),'| Cop high>100',(o.cop>100).sum(),'| ALOS off>100',(o.alos.abs()>100).sum(),'| both low',((o.cop<-100)&(o.alos<-100)).sum())
    print(j[j.ok&(j.cop.abs()>50)].sort_values('cop').drop(columns='ok').to_string())
    print('agree group: any with 20%+ readings low in both:',(j[(j.kind=='agree')].bothlow>.2).sum())
    j.to_csv(OUT / 'verified_tally.csv',index=False)


def blindtally():
    """Share of agreeing patches where the laser says both models are low, with 95% limits, by drop and size."""
    from scipy.stats import beta
    pd.set_option("display.width", 240)
    v, N = pd.read_parquet(OUT / "blind.parquet"), frame().groupby(["dc", "big"]).size()
    def judge(r, S):
        f = OUT / "laser" / f"{r.tile}_{r.patch}_both.parquet"
        d = pd.read_parquet(f) if f.exists() else pd.DataFrame()
        k = d[d.kept & (d.slope < S)] if len(d) else d
        if len(k) < 5: return dict(n=len(k), ok=False, share=np.nan)
        pm = k.groupby("pass").e_cop.median(); m = k.e_cop.median(); ag = ((pm - m).abs() <= max(30, .3 * abs(m))).sum()
        low = (k.e_cop < -100) & (k.e_alos < -100)
        return dict(n=len(k), passes=len(pm), ok=bool(ag >= 2 and ag / len(pm) > .5), cop=round(m), alos=round(k.e_alos.median()),
                    share=round(low.mean(), 2), lowpasses=k[low]["pass"].nunique())
    for S in (12, 25):
        j = v.join(pd.DataFrame([judge(r, S) for r in v.itertuples()], index=v.index), rsuffix="_j"); o = j[j.ok]
        print(f"\nslope < {S}: {len(v)} drawn, {len(o)} judged"); up = lo = 0
        for (dc, big), g in j.groupby(["dc", "big"]):
            q = g[g.ok]; x, n = int(((q.cop_j < -100) & (q.alos_j < -100)).sum()), len(q)
            hi = beta.ppf(.95, x + 1, n - x) if n > x else 1
            print(f"  drop {['<50', '50-150', '150+'][dc]:>6} {'big' if big else 'small':5} of {N[(dc, big)]:6}: drawn {len(g)}, judged {n}, both low {x}, below -50 in Copernicus {int((q.cop_j < -50).sum())}, one-sided 95% limit {hi:.1%}")
        x = int(((o.cop_j < -100) & (o.alos_j < -100)).sum()); print(f"  pooled {x} of {len(o)}, 95% limit {beta.ppf(.95, x + 1, len(o) - x):.2%}")
        print("  partly low (10%+ of readings, 2+ passes):"); print(j[(j.share >= .1) & (j.lowpasses >= 2)][["lat", "lon", "cells", "drop", "n_j", "passes_j", "cop_j", "alos_j", "share", "lowpasses", "ok"]].to_string())
        print(o[o.cop_j.abs() > 50][["lat", "lon", "cells", "drop", "n_j", "passes_j", "cop_j", "alos_j", "share"]].to_string())
    j.to_csv(OUT / "blind_tally.csv", index=False)


if __name__ == "__main__":
    if sys.argv[1] == "mask": mask(int(sys.argv[2]) if len(sys.argv) > 2 else None)
    elif sys.argv[1] == "compare": compare(int(sys.argv[2]) if len(sys.argv) > 2 else None)
    elif sys.argv[1] == "verify": verify()
    elif sys.argv[1] == "blind": blind()
    elif sys.argv[1] == "blindtally": blindtally()
    elif sys.argv[1] == "tally": tally()
