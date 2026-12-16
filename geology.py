"""Mark which plateaus sit on Roraima Group rock, using the USGS geologic map of Venezuela.

Source: Hackley, Urbani, Karlsen and Garrity (2006), Digital geologic map and GIS database
of Venezuela, USGS Data Series 199 (1:750,000). It is a personal geodatabase (.mdb); shapes
are read directly from the ESRI shape blobs. Venezuela only: plateaus in Brazil or Guyana
get no answer.
"""
import io, struct, sys, urllib.request, zipfile
from pathlib import Path
import numpy as np, pandas as pd
from access_parser import AccessParser
from pyproj import Transformer
from skimage.draw import polygon as fill_poly
import mosaic as m, detect as d

GEO = m.D / "geo"
MDB = GEO / "USGS_06_DS_199" / "GMV.mdb"
URL = "https://pubs.usgs.gov/ds/2006/199/USGS_06_DS_199.zip"
# SRID 19 in GDB_SpatialRefs: WGS 84 equidistant conic, central meridian 66 W, parallels 4 and 9 N
PROJ = "+proj=eqdc +lat_0=0 +lon_0=-66 +lat_1=4 +lat_2=9 +datum=WGS84 +units=m"


def fetch():
    if MDB.exists(): return
    GEO.mkdir(parents=True, exist_ok=True)
    zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(URL, timeout=600).read())).extractall(GEO)


def rings(blob):
    """Rings of an ESRI polygon shape blob, as (n, 2) arrays of projected x, y."""
    kind, = struct.unpack_from("<i", blob, 0)
    if kind not in (5, 15, 25, 13, 23): return []
    nparts, npts = struct.unpack_from("<2i", blob, 36)
    parts = list(struct.unpack_from(f"<{nparts}i", blob, 44)) + [npts]
    xy = np.frombuffer(blob, "<f8", npts * 2, 44 + 4 * nparts).reshape(npts, 2)
    return [xy[a:b] for a, b in zip(parts[:-1], parts[1:])]


def rasterize(table, keep, shape):
    """Even-odd fill of the chosen polygons onto the 180 m grid."""
    tr = Transformer.from_crs(PROJ, "EPSG:4326", always_xy=True)
    out = np.zeros(shape, bool)
    shapes = table["SHAPE"] if "SHAPE" in table else table["Shape"]
    for blob, name in zip(shapes, table["Unit_name"]):
        if not keep(name or ""): continue
        for ring in rings(blob):
            lon, lat = tr.transform(ring[:, 0], ring[:, 1])
            r = (m.LAT_TOP - np.asarray(lat)) * m.N / d.F
            c = (np.asarray(lon) - m.LON_LEFT) * m.N / d.F
            rr, cc = fill_poly(r, c, shape)
            out[rr, cc] ^= True
    return out


def run():
    fetch()
    db = AccessParser(str(MDB))
    lab = np.load(m.D / "plateau_labels180.npy")
    units = db.parse_table("Geologic_units")
    roraima = rasterize(units, lambda n: "Roraima" in n, lab.shape)
    border = db.parse_table("GMV_border")
    venezuela = rasterize({"Shape": border["Shape"], "Unit_name": ["x"] * len(border["Shape"])}, lambda n: True, lab.shape)
    np.save(m.D / "roraima180.npy", roraima)
    np.save(m.D / "venezuela180.npy", venezuela)
    return roraima, venezuela


if __name__ == "__main__":
    ror, ven = run()
    lat, dx, dy = d.geo(ror.shape)
    print("Roraima Group area mapped:", round(float((ror * (dx * dy)[:, None]).sum())), "km2;",
          "Venezuela mapped:", round(float((ven * (dx * dy)[:, None]).sum())), "km2")
