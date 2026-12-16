# Tepui inventory

Finds tepui-like plateaus (flat tops ringed by cliffs) across the Guiana Highlands,
0-7 N and 58-68 W, in the Copernicus DEM GLO-30, and measures each one the same way.

    uv run python fetch.py 10     # download 70 tiles, keep 90 m mean and max versions (data/, ~400 MB)
    uv run python mosaic.py       # stitch data/z90.npy (and z90max.npy, see below)
    uv run python detect.py       # data/plateaus.csv and data/plateau_labels180.npy (~5 min)
    uv run python summarize.py    # grade clear/possible, print summary figures
    uv run python controls.py     # check against named tepuis
    uv run python map.py          # data/map.jpg
    uv run python build_site.py   # copy data into site/ for the report page

`dbg.py NAME LAT LON` prints every contour level's area, rim cliff share and drop at a point.

Heights in this DEM can be hundreds of metres wrong on some plateaus: Roraima reads 540 m
low against a 2026 survey-grade GNSS measurement (2,805.8 m), with no sign of it in the
quality masks. Detection therefore uses shape, and heights are reported as unverified.

Data: Copernicus WorldDEM-30 (c) DLR e.V. 2010-2014 and (c) Airbus Defence and Space GmbH
2014-2018, provided under COPERNICUS by the European Union and ESA.
