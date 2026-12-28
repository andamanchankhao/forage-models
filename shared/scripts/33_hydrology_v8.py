"""33_hydrology_v8.py  HY-2 (2026-12-28; HY-2: Gaussian smoothing, edge and reservoir segments dropped, the user: streams, main and secondary, and reservoirs on Figure 4).

No hydrography layer exists in the repository, so streams are traced from the GLO-30 DEM (dem band of the December composite,
EPSG:3857, 30 m): priority-flood depression filling (Barnes et al. 2014 style, with a tiny gradient so flats drain), D8 flow
directions, flow accumulation, channels where the contributing area is >= CH_KM2, and Strahler order on the channel network.
Reservoirs / open water = patches of the permanent open-water mask (MNDWI > 0 in every month; shared/raster/
permanent_water.tif, from the six 2019 Sentinel-2 composites) of at least MIN_HA.
Writes shared/output/V8/HYDRO/{streams.gpkg, water.gpkg, STREAM_SUMMARY.csv}.
Run from the package root.
"""
import heapq, os
import numpy as np, pandas as pd, geopandas as gpd, rasterio
from rasterio.features import shapes
from shapely.geometry import LineString, shape

ABC = 'shared/'
OUT = 'shared/output/V8/HYDRO/'
CH_KM2, MIN_HA = 1.0, 1.0
os.makedirs(OUT, exist_ok=True)

with rasterio.open(ABC + 'raster/2019_dec_Composite.tif') as r:
    z = r.read(r.descriptions.index('dem') + 1).astype('float64'); T, CRS = r.transform, r.crs
    z[~np.isfinite(z)] = np.nan
H, W = z.shape; res = abs(T.a); assert abs(res - 30) < 1e-6
valid = np.isfinite(z)
# Gaussian smoothing (sigma 2 cells, NaN-aware) before filling, so flat floodplains drain along the valley, not in straight lines
from scipy.ndimage import gaussian_filter, distance_transform_edt
_m = valid.astype(float); z = np.where(valid, gaussian_filter(np.where(valid, z, 0), 2) / np.maximum(gaussian_filter(_m, 2), 1e-9), np.nan)
EDGE = distance_transform_edt(np.pad(valid, 1, constant_values=False))[1:-1, 1:-1] * res   # distance to the DEM edge (m)

# 1. priority-flood fill: cells enter from the edge / nodata border; each popped cell raises unvisited neighbours to >= itself + eps
D8 = [(-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0), (1, -1), (0, -1), (-1, -1)]
f = z.copy(); seen = ~valid.copy(); pq = []
for i in range(H):
    for j in range(W):
        if valid[i, j] and (i in (0, H - 1) or j in (0, W - 1) or any(not (0 <= i + di < H and 0 <= j + dj < W) or not valid[i + di, j + dj] for di, dj in D8)):
            heapq.heappush(pq, (f[i, j], i, j)); seen[i, j] = True
EPS = 1e-4
while pq:
    e, i, j = heapq.heappop(pq)
    for di, dj in D8:
        a, b = i + di, j + dj
        if 0 <= a < H and 0 <= b < W and not seen[a, b]:
            seen[a, b] = True
            if f[a, b] <= e: f[a, b] = e + EPS
            heapq.heappush(pq, (f[a, b], a, b))

# 2. D8 steepest descent (diagonals over sqrt 2); edge cells with no lower neighbour drain off the grid (-1)
down = np.full((H, W), -1, dtype=np.int64)
pad = np.pad(f, 1, constant_values=np.nan)
best = np.zeros((H, W))
for k, (di, dj) in enumerate(D8):
    nb = pad[1 + di:1 + di + H, 1 + dj:1 + dj + W]
    s = (f - nb) / (np.hypot(di, dj))
    s = np.where(np.isfinite(s), s, -np.inf)
    take = s > best
    best = np.where(take, s, best)
    ii, jj = np.indices((H, W)); idx = (ii + di) * W + (jj + dj)
    down = np.where(take, idx, down)
down[~valid] = -1
flat = down.ravel()

# 3. accumulation (cells) in descending filled elevation
order = np.argsort(-np.where(valid, f, -np.inf).ravel(), kind='stable')
acc = valid.ravel().astype('float64')
for c in order:
    d = flat[c]
    if d >= 0 and valid.ravel()[c]: acc[d] += acc[c]
area_km2 = acc * res * res / 1e6
ch = (area_km2 >= CH_KM2) & valid.ravel()

# 4. Strahler order on channel cells, upstream first
so = np.zeros(H * W, dtype=np.int64); mx = np.zeros(H * W, dtype=np.int64); nmx = np.zeros(H * W, dtype=np.int64)
for c in order:
    if not ch[c]: continue
    so[c] = 1 if mx[c] == 0 else (mx[c] + 1 if nmx[c] >= 2 else mx[c])
    d = flat[c]
    if d >= 0 and ch[d]:
        if so[c] > mx[d]: mx[d], nmx[d] = so[c], 1
        elif so[c] == mx[d]: nmx[d] += 1

# 5. lines: one segment from each channel cell centre to its downstream cell centre, merged by order
xy = lambda c: T * ((c % W) + 0.5, (c // W) + 0.5)
segs = [(LineString([xy(c), xy(flat[c])]), int(so[c]), float(area_km2[c])) for c in np.flatnonzero(ch) if flat[c] >= 0 and ch[flat[c]]]
st = gpd.GeoDataFrame({'strahler': [s for _, s, _ in segs], 'area_km2': [a for _, _, a in segs]}, geometry=[g for g, _, _ in segs], crs=CRS)
st = st[[EDGE.ravel()[c] > 300 for c in np.flatnonzero(ch) if flat[c] >= 0 and ch[flat[c]]]]   # edge artefacts

# 6. open water >= MIN_HA
with rasterio.open('shared/raster/permanent_water.tif') as r:
    w = r.read(1); wt, wc = r.transform, r.crs
polys = [shape(g) for g, v in shapes(w.astype('uint8'), mask=w == 1, transform=wt) if v == 1]
wa = gpd.GeoDataFrame(geometry=polys, crs=wc); wa['ha'] = wa.area / 1e4
wa = wa[wa.ha >= MIN_HA].reset_index(drop=True); assert len(wa) >= 1 and wa.ha.max() > 500, wa.ha.max()
wa.to_file(OUT + 'water.gpkg', driver='GPKG'); print(f'open-water patches >= {MIN_HA} ha: {len(wa)}, largest {wa.ha.max():.0f} ha')
st = st[~st.intersects(wa.to_crs(CRS).buffer(45).union_all())]   # streams are not drawn across reservoirs (flat water surface)
st.to_file(OUT + 'streams.gpkg', driver='GPKG')
st.groupby('strahler').agg(n_segments=('area_km2', 'size'), max_area_km2=('area_km2', 'max')).to_csv(OUT + 'STREAM_SUMMARY.csv')
print(st.groupby('strahler').agg(n=('area_km2', 'size'), max_km2=('area_km2', 'max')))
