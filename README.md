# Tepui inventory

Finds tepui-like plateaus (flat tops ringed by cliffs) across the Guiana Highlands,
0-7 N and 58-68 W, in the Copernicus DEM GLO-30, and measures each one the same way.

    uv run python fetch.py 10     # download 70 tiles, keep 90 m mean and max versions (data/, ~400 MB)
    uv run python mosaic.py       # stitch data/z90.npy (and z90max.npy, see below)
    uv run python detect.py       # data/plateaus.csv and data/plateau_labels180.npy (~5 min)
    uv run python summarize.py    # grade clear/possible, print summary figures
    uv run python controls.py     # check against named tepuis
    uv run python map.py          # data/map.jpg
    uv run python build_site.py   # copy data into docs/ for the report page
    uv run python atlas.py        # interactive map layers and per-plateau 3D tiles (docs/atlas/, docs/tiles/)

`dbg.py NAME LAT LON` prints every contour level's area, rim cliff share and drop at a point.

Heights in this DEM can be hundreds of metres wrong on some plateaus: Roraima's true summit
reads 540 m low against a 2026 survey-grade GNSS measurement (2,805.8 m) and Pico da Neblina
232 m low against IBGE's GPS height (2,995.3 m). Both points sit in radar gaps filled from
SRTM (see the FLM mask), but Maverick Rock on Roraima is original radar data and still reads
409 m low. Detection therefore uses shape, and heights are reported as unverified.

Data: Copernicus WorldDEM-30 (c) DLR e.V. 2010-2014 and (c) Airbus Defence and Space GmbH
2014-2018, provided under COPERNICUS by the European Union and ESA.

## Rock check (geology.py)

`geology.py` downloads the USGS Digital geologic map and GIS database of Venezuela (Hackley,
Urbani, Karlsen and Garrity, 2006, USGS Data Series 199, 1:750,000), reads its Access
geodatabase with access-parser, and rasterizes the Roraima Group units and Venezuela's outline
onto the 180 m grid. `detect.py` then adds `in_venezuela` and `on_roraima` (share of each
outline) to plateaus.csv. Run order: fetch.py, mosaic.py, geology.py, detect.py, summarize.py,
map.py, build_site.py. Result (2026-12-15): 42 of 50 clear plateaus in Venezuela are mostly on
Roraima rock (99% of clear area); 100 of 148 possible ones are too (96% of their area).
Brazil and Guyana have no rock check yet.

## Names and walls (names.py, walls.py, compare.py)

`names.py` matches GeoNames (VE, GY, BR, CO, SR dumps; terrain codes MESA, MT, MTS, PK, UPLD,
RDGE, HLL...) and OpenStreetMap (named natural=peak/plateau/ridge/cliff and *tepui* names) to
plateaus: on the outline, or within 3 km; each name goes to the smallest plateau. All 11 found
controls get a name. "No name found" means neither source has one, not that none exists
(Brazil: 19 of 23 plateaus have none). `walls.py` streams the 30 m DEM and FLM tiles (memory
only) and measures walls along up to 240 outward rays per rim: wall = tallest run of steps
steeper than 45 deg (one gentler step allowed), counted from 100 m. 88% of plateaus have most
wall samples in filled radar gaps, so walls read low. `compare.py` compares the two groups
within size classes and lists no-name plateaus whose walls reach the named median for their
size. Run order after detect.py: names.py, walls.py, compare.py, summarize.py, map.py,
build_site.py.

## Laser height check (lidar.py, correct.py)

The radar DEM is hundreds of metres low on some summits. `lidar.py fetch` and `lidar.py fetch_is2`
download NASA GEDI L2A and ICESat-2 ATL06 ground-photon heights around every plateau through
SlideRule (it asks for a one-time GitHub sign-in) into data/gedi/ and data/is2/. `correct.py fit`
finds where the laser disagrees with the DEM: filled radar gaps pinned too low, and on Roraima a
block of radar cells ~435 m low. It fits one offset per patch where at least two passes agree,
applies it only within 3 km of a laser reading and up to the heights sampled, and checks each
plateau by holding out passes. `correct.py apply` writes the corrected heights into
data/plateaus.csv (originals kept as *_dem) and reruns walls.py on the corrected surface; atlas.py
uses the same correction for the 3D tiles. Run after walls.py, before summarize.py and build_site.py.
`laserfigs.py` writes docs/laser.json and docs/img/laser-relief.png for the page's laser figures.
`shadows.py` is a parked pilot that tried to measure wall heights from Sentinel-2 shadows.

The SRTM version of this error is not new: J. de Ferranti reported Roraima's plateau as about 400 m
too low in 2004, and Farr et al. (2007, "The Shuttle Radar Topography Mission", Reviews of
Geophysics) explain it as a phase-unwrapping error. The laser work here shows it is
still there in Copernicus, FABDEM, NASADEM and ALOS (420 to 435 m low on Roraima's flat top; the four
are not independent) and corrects Copernicus, the model this project uses.

## Published article

`docs/` is served by GitHub Pages at https://barneyjm.github.io/tepuis/ (the inventory) and https://barneyjm.github.io/tepuis/roraima/ (3D model, built by `roraima3d.py`). `build_site.py` refreshes the inventory's data files in `docs/`; they are committed because Pages serves them.

Photos in `docs/img/` are from Wikimedia Commons (CC BY-SA 2.0/3.0 or public domain), resized to 1,400 px; each is credited with its author, licence and file page on the article. Up (2009) is linked, not shown: its poster and stills are Disney copyright.

## Interactive map and 3D (atlas.py)

`atlas.py` writes the layers for the article's interactive map: a 360 m relief image (`docs/atlas/base.jpg`),
vector outlines of all 268 separate plateaus (`shapes.json`), and the USGS Roraima Group and Venezuela outlines
(`geology.json`). It also writes one height tile per plateau from the 30 m DEM (`docs/tiles/<n>.png`, at most 640 x 640 cells, so the
32 largest plateaus are coarsened to 60-180 m; red*256+green = metres above the tile minimum, blue = plateau outline;
~26 MB in all). The 30 m source tiles are cached in `data/t30/` (~1.2 GB); `uv run python atlas.py tiles` rebuilds only
the height tiles. Each plateau also links to Google Maps satellite view. `docs/atlas.js` draws the map (click a plateau for
its numbers, search by name, toggle layers) and a 3D viewer that loads three.js only when first opened and reuses
one WebGL context for every plateau. The map in the rock-check section fades in the Roraima Group layer when it
scrolls into view. Preview locally with `python3 -m http.server -d docs`.
