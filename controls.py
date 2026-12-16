"""Check detection against named tepuis: which plateau contains each, and its area/height."""
import numpy as np, pandas as pd
import mosaic as m, detect as d
# name: (lat, lon, published summit area km2 or None, published height m or None)
CTRL = {
    "Roraima": (5.17, -60.76, 31, 2806), "Kukenán": (5.215, -60.83, None, 2680), "Auyán-tepui": (5.85, -62.55, 700, 2450),
    "Chimantá massif": (5.30, -62.15, None, 2698), "Duida": (3.40, -65.65, None, 2358), "Marahuaka": (3.66, -65.41, None, 2832),
    "Neblina": (0.83, -65.97, None, 2995), "Sarisariñama": (4.53, -64.23, None, 2350), "Jaua": (4.80, -64.45, None, 2250),
    "Autana": (4.86, -67.45, None, 1300), "Ptari": (5.78, -61.78, None, 2400), "Guaiquinima": (5.80, -63.60, None, 1650),
    "Ilú (Tramen)": (5.38, -60.95, None, 2700),
}
def run():
    df = pd.read_csv(d.D / "plateaus.csv")
    lab = np.load(d.D / "plateau_labels180.npy")
    out = []
    for k, (la, lo, A, H) in CTRL.items():
        r, c = int((m.LAT_TOP - la) * m.N / d.F), int((lo - m.LON_LEFT) * m.N / d.F)
        w = lab[r - 8:r + 9, c - 8:c + 9]; ids = w[w > 0]
        if ids.size == 0: out.append(dict(name=k, found="no", pub_area=A, pub_height=H)); continue
        i = np.bincount(ids).argmax(); row = df[df.n == i].iloc[0]
        subs = df[df.within == i]
        out.append(dict(name=k, found=f"#{i}", area_km2=row.area_km2, pub_area=A, rim_level=row.rim_level_m,
                        top_m=row.top_m, pub_height=H, rim=row.rim_cliff, summits_inside=len(subs)))
    return pd.DataFrame(out)
if __name__ == "__main__":
    print(run().to_string(index=False))
