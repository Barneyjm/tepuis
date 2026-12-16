"""Draw the overview map: hillshade of the region with detected plateaus outlined."""
import numpy as np, pandas as pd
from PIL import Image
from scipy import ndimage as ndi
import mosaic as m, detect as d
S = 6                                              # 90 m -> 540 m pixels
z = d.down(np.load(m.D / "z90.npy").astype(np.float32), S)
lat, dx, dy = d.geo(z.shape, S)
gy, gx = np.gradient(z); gx /= dx[:, None] * 1000; gy /= dy * 1000
az, alt = np.radians(315), np.radians(40)
slope = np.arctan(np.hypot(gx, gy)); aspect = np.arctan2(-gx, gy)
shade = np.clip(np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect), 0, 1)
stops = np.array([[0, 0.62, 0.74, 0.55], [400, 0.66, 0.76, 0.52], [1000, 0.82, 0.76, 0.58], [1800, 0.70, 0.60, 0.50], [2800, 0.95, 0.93, 0.90]])
rgb = np.stack([np.interp(z, stops[:, 0], stops[:, i]) for i in (1, 2, 3)], -1)
rgb *= (0.2 + 0.95 * shade)[..., None]
df = pd.read_csv(m.D / "plateaus.csv")
lab = np.load(m.D / "plateau_labels180.npy")
f = S // d.F
lab = lab[: (lab.shape[0] // f) * f, : (lab.shape[1] // f) * f].reshape(lab.shape[0] // f, f, lab.shape[1] // f, f).max((1, 3))
lab = lab[: z.shape[0], : z.shape[1]]
grade = dict(zip(df.n, df.grade))
for g, col in (("possible", (0.15, 0.45, 0.85)), ("clear", (0.84, 0.07, 0.49))):
    ids = [i for i, gg in grade.items() if gg == g]
    mk = np.isin(lab, ids)
    edge = mk & ~ndi.binary_erosion(mk)
    rgb[mk] = rgb[mk] * 0.55 + np.array(col) * 0.45
    rgb[edge] = col
img = Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8))
img.save(m.D / "map.jpg", quality=85)
print(img.size)
