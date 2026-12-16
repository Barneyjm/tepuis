"""Attach place names to plateaus from GeoNames and OpenStreetMap.

A name is assigned to the smallest plateau whose outline contains its point ("on"), or else to
the nearest plateau within NEAR_KM of it ("near"). Gazetteer points here are often rounded or
placed off the feature, so "near" matters. A plateau with neither is "no name found" in these
two sources, which is not the same as unnamed: local and indigenous names are often missing.
Plateaus are matched by their top cell and rim level, not by their number, which changes
between detection runs.
"""
import io, json, re, urllib.request, urllib.parse, zipfile
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
import mosaic as m, detect as d

ND = m.D / "names"
NEAR_KM = 3.0
COUNTRIES = ["VE", "GY", "BR", "CO", "SR"]
GN_CODES = {"MESA", "MT", "MTS", "PK", "PKS", "UPLD", "PLAT", "HLL", "HLLS", "RDGE", "CLF", "SPUR"}
OSM_NATURAL = {"peak", "plateau", "mesa", "ridge", "cliff", "mountain_range", "massif", "hill", "bare_rock"}
TEPUI = re.compile(r"tepu[iy]|meseta|cerro|serra|sierra|mount|monte", re.I)
NOT_TERRAIN = re.compile(r"^(comunidad|sabana|selva|ca[ñn][oó]n|r[ií]o|quebrada|salto|aeropuerto)", re.I)
BOX = (0, -68, 7, -58)


def fetch():
    ND.mkdir(parents=True, exist_ok=True)
    for c in COUNTRIES:
        if not (ND / f"{c}.txt").exists():
            z = zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(f"https://download.geonames.org/export/dump/{c}.zip", timeout=600).read()))
            (ND / f"{c}.txt").write_bytes(z.read(f"{c}.txt"))
    if not (ND / "osm.json").exists():
        q = ('[out:json][timeout:180];(nwr["natural"]["name"]({0},{1},{2},{3});'
             'nwr["name"~"[Tt]epu[iy]"]({0},{1},{2},{3}););out center tags;').format(*BOX)
        req = urllib.request.Request("https://overpass-api.de/api/interpreter",
                                     data=urllib.parse.urlencode({"data": q}).encode(),
                                     headers={"User-Agent": "tepui-inventory research script"})
        (ND / "osm.json").write_bytes(urllib.request.urlopen(req, timeout=300).read())


def load_names():
    cols = ["id", "name", "ascii", "alt", "lat", "lon", "fclass", "fcode", "cc"]
    rows, every = [], []
    for c in COUNTRIES:
        g = pd.read_csv(ND / f"{c}.txt", sep="\t", header=None, usecols=[0, 1, 2, 3, 4, 5, 6, 7, 8],
                        names=cols, quoting=3, dtype=str, keep_default_na=False)
        g["lat"], g["lon"] = g.lat.astype(float), g.lon.astype(float)
        g = g[(g.lat.between(BOX[0] - 1, BOX[2] + 1)) & (g.lon.between(BOX[1] - 1, BOX[3] + 1))]
        every.append(g[["lat", "lon", "cc"]])
        t = g[(g.fclass == "T") & (g.fcode.isin(GN_CODES) | g.name.str.contains(TEPUI))]
        rows.append(pd.DataFrame(dict(name=t.name, lat=t.lat, lon=t.lon, kind=t.fcode, source="GeoNames")))
    osm = json.load(open(ND / "osm.json"))["elements"]
    o = []
    for e in osm:
        tg = e.get("tags", {}); nm = tg.get("name", "")
        la, lo = (e.get("lat"), e.get("lon")) if "lat" in e else (e.get("center", {}).get("lat"), e.get("center", {}).get("lon"))
        if la is None or NOT_TERRAIN.search(nm): continue
        nat = tg.get("natural", "")
        if nat in OSM_NATURAL or re.search(r"tepu[iy]\b", nm, re.I):
            o.append(dict(name=nm, lat=la, lon=lo, kind=nat or "named", source="OSM"))
    names = pd.concat(rows + [pd.DataFrame(o)], ignore_index=True)
    return names, pd.concat(every, ignore_index=True)


def masks(df):
    """Rebuild each plateau outline: the area above its rim level that holds its top cell."""
    z = d.down(np.load(m.D / "z90.npy").astype(np.float32))
    out, cache = {}, {}
    for r in df.itertuples():
        lev = int(r.rim_level_m)
        if lev not in cache: cache[lev] = ndi.label(z > lev)[0]
        lab = cache[lev]
        i, j = int((m.LAT_TOP - r.top_lat) * m.N / d.F), int((r.top_lon - m.LON_LEFT) * m.N / d.F)
        k = lab[i, j]
        if k == 0:                                  # top cell on an edge: take the nearest labelled cell
            w = lab[max(i - 2, 0):i + 3, max(j - 2, 0):j + 3]; k = w[w > 0][0] if (w > 0).any() else 0
        rr, cc = np.nonzero(lab == k) if k else (np.array([i]), np.array([j]))
        r0, c0 = rr.min(), cc.min()
        mk = np.zeros((rr.max() - r0 + 1, cc.max() - c0 + 1), bool); mk[rr - r0, cc - c0] = True
        out[r.Index] = (r0, c0, mk)
    return out


def run():
    fetch()
    df = pd.read_csv(m.D / "plateaus.csv")
    names, every = load_names()
    mk = masks(df)
    lat, dx, dy = d.geo((4200, 6000))
    order = sorted(mk, key=lambda k: df.area_km2[k])                 # smallest first
    got = {k: [] for k in mk}
    for nm in names.itertuples():
        i, j = (m.LAT_TOP - nm.lat) * m.N / d.F, (nm.lon - m.LON_LEFT) * m.N / d.F
        if not (0 <= i < 4200 and 0 <= j < 6000): continue
        best, bestd, tier = None, 1e9, None
        for k in order:
            r0, c0, a = mk[k]
            if not (r0 - 20 <= i < r0 + a.shape[0] + 20 and c0 - 20 <= j < c0 + a.shape[1] + 20): continue
            ii, jj = int(i) - r0, int(j) - c0
            if 0 <= ii < a.shape[0] and 0 <= jj < a.shape[1] and a[ii, jj]:
                best, bestd, tier = k, 0.0, "on"; break
            rr, cc = np.nonzero(a)
            dist = np.min(np.hypot((rr + r0 + 0.5 - i) * dy, (cc + c0 + 0.5 - j) * dx[int(min(max(i, 0), 4199))]))
            if dist < bestd: best, bestd, tier = k, dist, "near"
        if best is not None and bestd <= NEAR_KM:
            got[best].append((tier, round(float(bestd), 1), nm.name, nm.source, nm.kind))
    tree = cKDTree(np.c_[every.lat, every.lon]); ccs = every.cc.to_numpy()
    # prefer names that sit on the outline, then names of whole tables or massifs over single
    # peaks, then tepui names, then the closest
    BIG = {"MESA", "MTS", "UPLD", "PLAT", "plateau", "mesa", "mountain_range", "massif"}
    rank = lambda t: (t[0] != "on", t[4] not in BIG, not re.search(r"tepu[iy]", t[2], re.I), t[1])
    out = []
    for k in df.index:
        g = sorted(got[k], key=rank)
        uniq = list(dict.fromkeys(x[2] for x in g))
        out.append(dict(name=uniq[0] if uniq else "", other_names="; ".join(uniq[1:6]),
                        name_match=g[0][0] if g else "none", name_km=g[0][1] if g else np.nan,
                        name_sources="+".join(sorted({x[3] for x in g})),
                        country=ccs[tree.query([df.lat[k], df.lon[k]])[1]]))
    df = pd.concat([df.drop(columns=[c for c in ("name", "other_names", "name_match", "name_km", "name_sources", "country") if c in df]), pd.DataFrame(out)], axis=1)
    df.to_csv(m.D / "plateaus.csv", index=False)
    return df, mk


if __name__ == "__main__":
    df, mk = run()
    # check the rebuilt outlines against the stored areas
    lat, dx, dy = d.geo((4200, 6000))
    err = [abs((mk[k][2] * (dx[mk[k][0]:mk[k][0] + mk[k][2].shape[0]] * dy)[:, None]).sum() - df.area_km2[k]) / df.area_km2[k] for k in df.index]
    print("outline rebuild: median area error", round(float(np.median(err)), 3), "worst", round(float(np.max(err)), 3))
    top = df[df.within == 0]
    print(pd.crosstab(top.country, top.name_match, margins=True))
    print(top[top.area_km2 >= 100][["n", "lat", "lon", "area_km2", "name", "name_match", "name_km", "other_names"]].to_string(index=False))
