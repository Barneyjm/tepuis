"""Compare plateaus that carry a name in GeoNames/OSM with those that carry none.

Named plateaus are larger, so comparisons are made within size classes. Detection limits
(rim >= 0.15, drop >= 250 m) were tuned on named tepuis, so both groups passed the same
filter: differences in rim_cliff are not independent evidence. Wall metrics come from the
30 m DEM (walls.py), which detection did not use. Writes data/compare.json for the page.
"""
import json
import numpy as np, pandas as pd
import mosaic as m

SIZES = [(1, 5, "1–5 km²"), (5, 25, "5–25 km²"), (25, 100, "25–100 km²"), (100, 1e9, "100 km² and up")]
METRICS = ["wall_share", "wall_med_m", "wall_p90_m", "drop_m", "max_slope_med", "talus_med_m", "top_m"]


def load():
    df = pd.read_csv(m.D / "plateaus.csv")
    df["grade"] = np.where((df.rim_cliff >= 0.25) & (df.drop_m >= 400), "clear", "possible")
    top = df[df.within == 0].copy()
    top["named"] = top.name_match.ne("none")
    top["size"] = pd.cut(top.area_km2, [s[0] for s in SIZES] + [1e9], labels=[s[2] for s in SIZES], right=False)
    top["original"] = top.wall_fill_share < 0.5
    # nearest named plateau, centroid to centroid
    nm = top[top.named]
    lat0 = np.radians(top.lat.to_numpy())[:, None]
    dk = np.hypot((top.lat.to_numpy()[:, None] - nm.lat.to_numpy()[None]) * 111.3,
                  (top.lon.to_numpy()[:, None] - nm.lon.to_numpy()[None]) * 111.3 * np.cos(lat0))
    dk[top.named.to_numpy()[:, None] & (top.index.to_numpy()[:, None] == nm.index.to_numpy()[None])] = np.inf
    top["near_named_km"] = dk.min(1).round(1)
    return df, top


def table(top, subset=None):
    t = top if subset is None else top[subset]
    rows = []
    for sz in [s[2] for s in SIZES]:
        for named in (True, False):
            g = t[(t["size"] == sz) & (t.named == named)]
            r = dict(size=sz, named=named, n=len(g), clear=int((g.grade == "clear").sum()),
                     n_mapped=int(g.on_roraima.notna().sum()),
                     on_roraima=None if g.on_roraima.notna().sum() == 0 else round(float((g.on_roraima.dropna() >= 0.5).mean()), 2))
            for k in METRICS:
                v = g[k].dropna(); r[k] = None if v.empty else round(float(v.median()), 2 if k == "wall_share" else 0)
                if k in ("wall_share", "wall_med_m") and len(v) >= 4:
                    r[k + "_iqr"] = [round(float(v.quantile(.25)), 2), round(float(v.quantile(.75)), 2)]
            rows.append(r)
    return rows


def candidates(top):
    """No-name plateaus whose walls reach the named median for their size class, on Roraima rock or unmapped."""
    out = []
    for sz in [s[2] for s in SIZES]:
        ref = top[(top["size"] == sz) & top.named]
        if len(ref) < 5: continue
        for r in top[(top["size"] == sz) & ~top.named].itertuples():
            pct_share = float((ref.wall_share <= r.wall_share).mean())
            pct_h = float((ref.wall_med_m <= r.wall_med_m).mean())
            rock_ok = pd.isna(r.on_roraima) or r.on_roraima >= 0.5
            if pct_share >= 0.5 and pct_h >= 0.5 and rock_ok:
                out.append(dict(n=int(r.n), lat=r.lat, lon=r.lon, country=r.country, area=r.area_km2, grade=r.grade,
                                wall_share=r.wall_share, wall_med=r.wall_med_m, wall_p90=r.wall_p90_m,
                                pct_share=round(pct_share, 2), pct_height=round(pct_h, 2),
                                rock=None if pd.isna(r.on_roraima) else round(float(r.on_roraima), 2),
                                fill=None if pd.isna(r.wall_fill_share) else round(float(r.wall_fill_share), 2),
                                near_named_km=r.near_named_km))
    return sorted(out, key=lambda x: -x["area"])


if __name__ == "__main__":
    df, top = load()
    res = dict(
        counts=top.groupby(["country", "named"]).size().unstack(fill_value=0).rename(columns={True: "named", False: "none"}).reset_index().to_dict("records"),
        all=table(top), original=table(top, top.original), candidates=candidates(top),
        near_named_median=dict(named=float(top[top.named].near_named_km.median()), none=float(top[~top.named].near_named_km.median())),
        near_named_within_10km=float((top[~top.named].near_named_km <= 10).mean()),
        points=[dict(n=int(r.n), area=r.area_km2, share=r.wall_share, h=r.wall_med_m, named=bool(r.named), name=r.name if isinstance(r.name, str) else "")
                for r in top.itertuples() if pd.notna(r.wall_share)])
    json.dump(res, open(m.D / "compare.json", "w"), ensure_ascii=False, default=float)
    pd.set_option("display.width", 200)
    print(pd.DataFrame(res["all"]).drop(columns=[c for c in pd.DataFrame(res["all"]).columns if c.endswith("_iqr")]).to_string(index=False))
    print("\noriginal-radar walls only"); print(pd.DataFrame(res["original"])[["size", "named", "n", "wall_share", "wall_med_m", "wall_p90_m"]].to_string(index=False))
    print("\nnearest named plateau, median km:", res["near_named_median"], "no-name within 10 km:", round(res["near_named_within_10km"], 2))
    print(len(res["candidates"]), "candidates"); print(pd.DataFrame(res["candidates"]).head(20).to_string(index=False))
