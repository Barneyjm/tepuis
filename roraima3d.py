"""Crop Roraima and Kukenán from Copernicus tile N05 W061 and write docs/roraima/height.json for the 3D page. Usage: uv run python roraima3d.py <tile.tif> docs/roraima/height.json"""
import sys, numpy as np, tifffile, base64, json
a = tifffile.imread(sys.argv[1]).astype(np.float32)   # rows N->S, lat 6..5, lon -61..-60
ny, nx = a.shape
print(a.shape, a.min(), a.max())
def rc(lat, lon): return int((6-lat)*ny), int((lon+61)*nx)
# box around Roraima (5.14N,-60.76) and Kukenan (5.21,-60.83)
r0,c0 = rc(5.30,-60.95); r1,c1 = rc(5.05,-60.65)
b = a[r0:r1, c0:c1]
print('crop', b.shape, b.min(), b.max())
step = 1
b = b[:(b.shape[0]//step)*step, :(b.shape[1]//step)*step].reshape(b.shape[0]//step, step, b.shape[1]//step, step).mean((1,3))
h = np.clip(np.round(b), 0, 65535).astype('<u2')
print('out', h.shape, h.min(), h.max())
lat_c = 5.175
out = dict(w=h.shape[1], h=h.shape[0], dx=0.30/h.shape[1]*111320*np.cos(np.radians(lat_c)), dy=0.25/h.shape[0]*110600,
  lat0=5.30, lat1=5.05, lon0=-60.95, lon1=-60.65, min=int(h.min()), max=int(h.max()), data=base64.b64encode(h.tobytes()).decode())
open(sys.argv[2],'w').write(json.dumps(out))
print(round(out['dx'],1), round(out['dy'],1), len(out['data'])//1024, 'KB')
from scipy import ndimage
H = h.astype(float); lab, n = ndimage.label(H > 2150); pk = []
for i in range(1, n+1):
    m = lab == i
    if m.sum() * out['dx'] * out['dy'] / 1e6 < 3: continue
    r, c = np.unravel_index(np.where(m, H, 0).argmax(), H.shape)
    pk.append(dict(r=int(r), c=int(c), z=int(H[r, c]), east=bool(c > H.shape[1] * 0.52)))
out['peaks'] = pk; open(sys.argv[2], 'w').write(json.dumps(out)); print(pk)
