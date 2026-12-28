"""Supporting Information Figure S1: map of the study area (the user's request of 2026-12-04, "Study area ที่เป็นแผนที่ของพื้นที่ ... ใส่ใน SI").

The left panel shows the GLO-30 elevation of the study area as a hypsometric tint over a hillshade. The tint uses the ramp of Figure 1
and Figure 4a at full strength, and it is faded outside the study area. The panel also shows the study-area boundary and the 119 plots.
The right column holds a locator map of mainland Southeast Asia (Natural Earth 1:10m land and country boundaries) and the
elevation scale. Nothing is modelled. The plot count and the plots lying inside the study area are asserted.
Run from the package root; writes shared/output/V8/SI_FIGURES/FIG_SI_STUDY_AREA.{png,pdf}.
"""
import importlib.util, os
import numpy as np, pandas as pd, geopandas as gpd
from rasterio.features import geometry_mask
from rasterio.warp import transform as warp_transform
from shapely.geometry import box as sbox
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from scipy.ndimage import uniform_filter
def smooth3(a):   # 3 x 3 mean that ignores NaN, for the 100 m contours (the user, 2026-12-28)
    m = np.isfinite(a); f = uniform_filter(np.where(m, a, 0.0), 3); w = uniform_filter(m.astype(float), 3)
    return np.where(m, f / np.maximum(w, 1e-9), np.nan)
def levels100(a): return np.arange(100 * np.ceil(np.nanmin(a) / 100), np.nanmax(a) + 1, 100)
# Hypsometric tint after the user's example map (2026-12-28): sage green -> cream -> tan -> brown, fixed limits (as Figure 4).
HYPSO = [(0, '#a8c99e'), (0.2, '#c4daa4'), (0.38, '#ece5ae'), (0.55, '#e2c48f'), (0.72, '#c99b6a'), (0.88, '#a0714a'), (1, '#7a543a')]
HLIM = (140.0, 860.0)
def hypso_rgb(z):   # elevation -> RGB 0-255
    st = np.array([s for s, _ in HYPSO]); co = np.array([matplotlib.colors.to_rgb(c) for _, c in HYPSO]) * 255
    n = np.clip((z - HLIM[0]) / (HLIM[1] - HLIM[0]), 0, 1)
    return np.stack([np.interp(n, st, co[:, k]) for k in range(3)], axis=-1)

ABC = ''
OUT = 'shared/output/V8/SI_FIGURES/FIG_SI_STUDY_AREA'
NE = 'shared/raster/natural_earth/'
INK, PLOT = '#000000', '#eda100'                                  # plot colour as in Figure 1
plt.rcParams['font.family'] = 'Times New Roman'; plt.rcParams['font.size'] = 9

spec = importlib.util.spec_from_file_location('tb', 'shared/scripts/terrain_basemap.py'); tb = importlib.util.module_from_spec(spec)
with matplotlib.rc_context(): spec.loader.exec_module(tb)
dem, valid, tr, crs = tb.load_and_reproject_dem(tb.DEFAULT_DEM_PATH, tb.DEFAULT_DEM_BAND, tb.DEFAULT_DST_CRS, tb.DEFAULT_RESOLUTION)
hypso = hypso_rgb(dem); emin, emax = HLIM
shade = tb.compute_hillshade(dem, tb.DEFAULT_RESOLUTION, tb.DEFAULT_AZIMUTH, tb.DEFAULT_ALTITUDE)
tint = hypso                                                      # full-strength tint, for contrast within the study area
sa = gpd.read_file(ABC + 'shared/raster/study_area.shp').to_crs(crs)
inside = geometry_mask(sa.geometry, out_shape=dem.shape, transform=tr, invert=True)
rgb = np.clip(tint * (1 - 0.38 + 0.38 * shade)[..., None], 0, 255) / 255.0
rgb = np.where(inside[..., None], rgb, 1 - 0.65 * (1 - rgb))     # fade outside the study area
relief = np.dstack([rgb, valid.astype(float)])

obs = pd.read_csv(ABC + 'DEC_TUB/input/dec_understory.csv'); assert len(obs) == 119 and obs['plot'].is_unique
px, py = warp_transform('EPSG:4326', crs, obs.longitude.tolist(), obs.latitude.tolist())
pts = gpd.GeoSeries(gpd.points_from_xy(px, py), crs=crs)
assert pts.within(sa.buffer(60).union_all()).all(), 'a plot lies outside the study area'

H, W = dem.shape; x0, y1 = tr * (0, 0); x1, y0 = tr * (W, H)
fig = plt.figure(figsize=(6.5, 4.75))
a = fig.add_axes([0.09, 0.10, 0.60, 0.87])
a.imshow(relief, extent=(x0, x1, y0, y1), interpolation='antialiased')
dz = smooth3(np.where(valid, dem, np.nan))
lv20 = np.arange(20 * np.ceil(np.nanmin(dz) / 20), np.nanmax(dz) + 1, 20); lv20 = lv20[lv20 % 100 != 0]
a.contour(dz, levels=lv20, extent=(x0, x1, y0, y1), origin='upper', colors='#3d3226', linewidths=0.15, alpha=0.4, zorder=2)   # 20 m contours
ci = a.contour(dz, levels=levels100(dz), extent=(x0, x1, y0, y1), origin='upper', colors='#3d3226', linewidths=0.5, alpha=0.8, zorder=2)   # 100 m, labelled
a.clabel(ci, fmt='%d', fontsize=5, inline=True, inline_spacing=1)
sa.boundary.plot(ax=a, color=INK, lw=0.8)
a.scatter(px, py, s=11, facecolor=PLOT, edgecolor=INK, lw=0.4, zorder=3, label='Plot (n = 119)')
bx0, by0, bx1, by1 = sa.total_bounds; pad = 1500
a.set_xlim(bx0 - pad, bx1 + pad); a.set_ylim(by0 - pad, by1 + pad)
km = lambda v, _: f'{v / 1000:.0f}'
a.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(5000)); a.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(5000))
a.xaxis.set_major_formatter(km); a.yaxis.set_major_formatter(km)
a.set_xlabel('Easting (km, UTM zone 47N)'); a.set_ylabel('Northing (km, UTM zone 47N)')
a.tick_params(labelsize=8, length=3)
# scale bar lower right and north arrow upper left, both outside the study-area polygon
sx, sy = bx1 + pad - 5600, by0 - pad + 900
a.add_patch(Rectangle((sx, sy), 2000, 220, facecolor='black', edgecolor='black', lw=0.6, zorder=4))
a.add_patch(Rectangle((sx + 2000, sy), 2000, 220, facecolor='white', edgecolor='black', lw=0.6, zorder=4))
for k, v in enumerate([0, 2, 4]): a.text(sx + 2000 * k, sy + 450, str(v), ha='center', va='bottom', fontsize=7.5)
a.text(sx + 4000 + 350, sy + 110, 'km', ha='left', va='center', fontsize=7.5)
nx, ny = bx0 - pad + 1000, by1 + pad - 3600
a.annotate('', xy=(nx, ny + 1500), xytext=(nx, ny), arrowprops=dict(arrowstyle='-|>', lw=1.0, color='black', mutation_scale=10))
a.text(nx, ny + 1700, 'N', ha='center', va='bottom', fontsize=9, fontweight='bold')
a.legend(loc='upper right', frameon=True, fontsize=8, handletextpad=0.3, borderpad=0.4, framealpha=0.9, edgecolor='0.6')

# locator: mainland Southeast Asia, study area marked
LON, LAT = (92.0, 110.0), (5.0, 24.0)
clip = sbox(LON[0], LAT[0], LON[1], LAT[1])
land = gpd.read_file(NE + 'physical/ne_10m_land.shp', bbox=clip.bounds).clip(clip)
bnd = gpd.read_file(NE + 'cultural/ne_10m_admin_0_boundary_lines_land.shp', bbox=clip.bounds).clip(clip)
b = fig.add_axes([0.76, 0.52, 0.22, 0.45])
b.set_facecolor('#dfe9f2'); land.plot(ax=b, color='#f4f1ea', edgecolor='#8c8984', lw=0.3); bnd.plot(ax=b, color='#6e6a64', lw=0.4)
lon_c, lat_c = sa.to_crs('EPSG:4326').union_all().centroid.coords[0]
b.plot(lon_c, lat_c, marker='s', ms=6, mfc='#c00000', mec='black', mew=0.5)
b.text(102.3, 16.6, 'THAILAND', fontsize=6.5, ha='center', style='italic')
b.text(lon_c - 0.6, lat_c + 0.5, 'Study\narea', fontsize=6.5, ha='right', va='bottom', linespacing=1.0)
b.set_xlim(*LON); b.set_ylim(*LAT); b.set_aspect(1 / np.cos(np.radians(np.mean(LAT))))
b.set_xticks([95, 100, 105]); b.set_yticks([10, 15, 20])
b.set_xticklabels([f'{v}°E' for v in (95, 100, 105)]); b.set_yticklabels([f'{v}°N' for v in (10, 15, 20)])
b.tick_params(labelsize=6.5, length=2)

# elevation scale: the ramp of the map, without hillshade
c = fig.add_axes([0.77, 0.12, 0.025, 0.26])
ramp = np.linspace(0, 1, 256)[:, None]
lut = hypso_rgb(HLIM[0] + ramp[:, 0] * (HLIM[1] - HLIM[0])) / 255.0
c.imshow(lut[:, None, :], aspect='auto', origin='lower', extent=(0, 1, emin, emax))
c.set_xticks([]); c.yaxis.tick_right(); c.tick_params(labelsize=7, length=2)
c.set_title('Elevation (m)', fontsize=7.5, loc='left', pad=4)

fig.savefig(OUT + '.png', dpi=300, facecolor='white'); fig.savefig(OUT + '.pdf', facecolor='white')
print(f'elevation {emin:.0f}-{emax:.0f} m (DEM extent); written {OUT}.png/.pdf')
