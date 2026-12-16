"""Stitch data/t90 tiles into one grid: rows from 7N down to 0N, columns from 68W to 58W."""
from pathlib import Path
import numpy as np
D = Path(__file__).parent / "data"
LAT_TOP, LON_LEFT, N = 7, -68, 1200        # cells per degree
def load(folder="t90"):
    rows = []
    for lat in range(6, -1, -1):
        rows.append(np.hstack([np.load(D / folder / f"N{lat:02d}_W{lon:03d}.npy") for lon in range(68, 58, -1)]))
    return np.vstack(rows)
def rc(lat, lon): return int((LAT_TOP - lat) * N), int((lon - LON_LEFT) * N)
def ll(r, c): return LAT_TOP - (r + 0.5) / N, LON_LEFT + (c + 0.5) / N
if __name__ == "__main__":
    z = load(); np.save(D / "z90.npy", z); print(z.shape, z.min(), z.max())
    if (D / "t90max").exists():
        zm = load("t90max"); np.save(D / "z90max.npy", zm); print("max layer", zm.max())
