"""Figure 1 of the manuscript: the workflow as a boxed flow chart (the user's request of 2026-12-04, after an example figure).

Six steps stacked in dashed frames with red italic titles, each a chain of process boxes naming the method and the tools, and a
no software bar (removed by the user, 2026-12-04). Pictures only in step 1 (the plot map and the predictor stack) and step 6
(the bottom-20% TUB-AFB overlap map); the poster's pictures of steps 2-5 were left out at the user's request. Settings in the boxes
are those of Methods; the one number read from the outputs (Jaccard of the step-6 map) is asserted against the CSV.
Drawing helpers and the step-1 pictures are copied from 22_workflow_poster.py (the poster itself is unchanged).
Run from the package root; writes shared/output/V8/MAIN_FIGURES/FIG0_WORKFLOW.{png,pdf}.
"""
import importlib.util, os
import numpy as np, pandas as pd, geopandas as gpd, rasterio
from rasterio.warp import transform as warp_transform
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import FancyArrowPatch, Rectangle, Polygon
from matplotlib.transforms import Affine2D
from rasterio.warp import reproject, Resampling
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
V = 'shared/output/'   # grass rerun 2026-12-09
OUT = V + 'V8/MAIN_FIGURES/FIG0_WORKFLOW'
INK, INK2, RED = '#000000', '#404040', '#000000'   # step titles black (the user, 2026-12-04; were red #c00000)
HEAD_BLUE, HEAD_GREEN = '#9dc3e6', '#a9d18e'                       # header fills, as in the user's example
TEST = '#eda100'
OVL_COL = ['#e9e9e6', '#2a78d6', '#eb6834', '#7b2a9e']             # as 08 and 25 (Both = purple)
W, H = 6.6, 9.56   # software bar removed (the user, 2026-12-04); frames keep their former width
FS_T, FS, FS_S = 9.5, 6.4, 5.8
plt.rcParams['font.family'] = 'Times New Roman'; plt.rcParams['mathtext.fontset'] = 'stix'

fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis('off')
def inset(x, y, w, h): return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])
def text(x, y, s, size=FS, color=INK, ha='center', va='center', weight='normal', style='normal', rot=0, z=6):
    return ax.text(x, y, s, fontsize=size, color=color, ha=ha, va=va, fontweight=weight, fontstyle=style, rotation=rot, zorder=z, linespacing=1.15)
def box(x, y, w, h, s='', fill='white', lw=0.8, size=FS, weight='normal', head=None, head_fill=HEAD_BLUE, head_h=0.2):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor=INK, lw=lw, zorder=3))
    if head:
        ax.add_patch(Rectangle((x, y), w, head_h, facecolor=head_fill, edgecolor=INK, lw=lw, zorder=3.1))
        text(x + w / 2, y + head_h / 2, head, size=size, weight='bold')
    if s: text(x + w / 2, y + (head_h if head else 0) + (h - (head_h if head else 0)) / 2, s, size=size, weight=weight)
    return (x, y, w, h)
def arrow(p0, p1, lw=0.8, scale=7):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle='-|>', mutation_scale=scale, lw=lw, color=INK, shrinkA=0, shrinkB=0, zorder=5))
def block(p0, p1):   # hollow block arrow between groups, as in the example
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle='simple,head_width=0.9,head_length=0.7,tail_width=0.35', mutation_scale=9,
                                 facecolor='white', edgecolor=INK, lw=0.7, shrinkA=0, shrinkB=0, zorder=5))
R = lambda b: (b[0] + b[2], b[1] + b[3] / 2); L = lambda b: (b[0], b[1] + b[3] / 2)
def chain(*bs):
    for a_, b_ in zip(bs, bs[1:]): arrow(R(a_), L(b_))
def row(y, h, labels, g=0.25, x0=None, x1=None):   # n boxes spread evenly over the step's width, chained by arrows
    x0 = X0 + 0.15 if x0 is None else x0; x1 = X0 + XW - 0.15 if x1 is None else x1
    bw = (x1 - x0 - g * (len(labels) - 1)) / len(labels)
    bs = [box(x0 + k * (bw + g), y, bw, h, s) for k, s in enumerate(labels)]; chain(*bs); return bs
LOGO = {k: plt.imread(ABC + f'shared/logos/{k}.png') for k in ['R', 'Python', 'GEE']   # software logos (the user, 2026-12-05); sources in shared/logos/SOURCES.txt
        if os.path.isfile(ABC + f'shared/logos/{k}.png')}   # trademarks, not in the code release: drawn only where present (2026-12-28)
LOGO_H = 0.17
def step(y, h, title, tools, logos=('R',)):
    ax.add_patch(Rectangle((X0, y), XW, h, facecolor='none', edgecolor=INK, lw=0.9, ls=(0, (3, 2)), zorder=1))
    text(X0 + 0.1, y + 0.17, title, size=FS_T, color=RED, ha='left', weight='bold', style='italic')
    x = X0 + XW - 0.1                                    # logos in the top right corner, the tool names to their left
    for k in reversed([k for k in logos if k in LOGO]):
        im = LOGO[k]; w = LOGO_H * im.shape[1] / im.shape[0]
        ax.imshow(im, extent=(x - w, x, y + 0.17 + LOGO_H / 2, y + 0.17 - LOGO_H / 2), zorder=6, interpolation='antialiased', aspect='auto')
        ax.set_xlim(0, W); ax.set_ylim(H, 0)             # imshow would otherwise rescale the page axes
        x -= w + 0.05
    text(x - 0.01, y + 0.17, tools, size=FS_S, color=INK2, ha='right', style='italic')

# ---------------------------------------------------------------- frame ------------------------------------------
X0, XW = 0.08, W - 0.13          # step frames
GAP = 0.16
HS = [2.05, 1.0, 1.45, 1.0, 1.2, 1.95]   # step 6 taller for the map (the user, 2026-12-04)
YS = [0.05 + sum(HS[:i]) + i * GAP for i in range(6)]
assert YS[-1] + HS[-1] <= H - 0.04, YS[-1] + HS[-1]
for i in range(5): arrow((X0 + XW / 2, YS[i] + HS[i]), (X0 + XW / 2, YS[i + 1]), scale=8)

# ---------------------------------------------------------------- Step 1 ------------------------------------------
y = YS[0]; step(y, HS[0], 'Step 1:  Data collection and processing', 'Google Earth Engine (Python API, geemap) · R terra, car', ('GEE', 'Python', 'R'))
def load_script(name, path):
    spec = importlib.util.spec_from_file_location(name, path); mod = importlib.util.module_from_spec(spec)
    with matplotlib.rc_context(): spec.loader.exec_module(mod)
    return mod
obs = pd.read_csv(ABC + 'DEC_TUB/input/dec_understory.csv'); assert len(obs) == 119
tb = load_script('terrain_basemap', 'shared/scripts/terrain_basemap.py')
dem, valid, t_tr, t_crs = tb.load_and_reproject_dem(tb.DEFAULT_DEM_PATH, tb.DEFAULT_DEM_BAND, tb.DEFAULT_DST_CRS, tb.DEFAULT_RESOLUTION)
hypso = hypso_rgb(dem)
shade = tb.compute_hillshade(dem, tb.DEFAULT_RESOLUTION, tb.DEFAULT_AZIMUTH, tb.DEFAULT_ALTITUDE)
tint = hypso + (255.0 - hypso) * 0.35
relief = np.dstack([np.clip(tint * (1 - 0.38 + 0.38 * shade)[..., None], 0, 255) / 255.0, valid.astype(float)])
mx0, MS = X0 + 0.12, 1.3
a = inset(mx0, y + 0.33, MS, MS); a.imshow(relief, interpolation='antialiased')
dz = smooth3(np.where(valid, dem, np.nan)); a.contour(dz, levels=levels100(dz), colors=INK2, linewidths=0.2, alpha=0.55, zorder=2)   # 100 m contours
sa = gpd.read_file(ABC + 'shared/raster/study_area.shp').to_crs(t_crs)
for geom in sa.geometry:
    for poly in getattr(geom, 'geoms', [geom]):
        ex = np.asarray(poly.exterior.coords); cc, rr = ~t_tr * (ex[:, 0], ex[:, 1]); a.plot(cc, rr, color=INK2, lw=0.6)
px_, py_ = warp_transform('EPSG:4326', t_crs, obs.longitude.tolist(), obs.latitude.tolist())
pc, pr = ~t_tr * (np.asarray(px_), np.asarray(py_))
a.scatter(pc, pr, s=4, facecolor=TEST, edgecolor=INK, lw=0.3, zorder=3)
mn, mx = sa.total_bounds[[0, 1]], sa.total_bounds[[2, 3]]
c0, r1 = ~t_tr * (mn[0], mn[1]); c1, r0 = ~t_tr * (mx[0], mx[1]); half = max(c1 - c0, r1 - r0) / 2 * 1.06
a.set_xlim((c0 + c1) / 2 - half, (c0 + c1) / 2 + half); a.set_ylim((r0 + r1) / 2 + half, (r0 + r1) / 2 - half)
a.set_xticks([]); a.set_yticks([]); [s_.set_linewidth(0.8) for s_ in a.spines.values()]
text(mx0 + MS / 2, y + 0.33 + MS + 0.11, '119 plots on a 1-km grid', size=FS_S)
bx1, bw1 = mx0 + MS + 0.22, 1.4
bx2, bw2 = bx1 + bw1 + 0.22, 1.4
dx = bx2 + bw2 + 0.3; dw = X0 + XW - 0.12 - dx
f0 = box(bx1, y + 0.36, bw1, 0.36, 'Field survey: December 2018\n(dry) and June 2019 (early rainy)')
f1 = box(bx1, y + 0.92, bw1, 0.88, 'Responses (dry weight, kg/ha)\n\nTUB: all understory\nplants harvested\n\nAFB: forbs, shrubs, tree\nseedlings and grasses')
arrow((mx0 + MS, f0[1] + f0[3] / 2), (bx1, f0[1] + f0[3] / 2)); arrow((bx1 + bw1 / 2, y + 0.72), (bx1 + bw1 / 2, y + 0.92))
src = [box(bx2, y + 0.36 + k * 0.3, bw2, 0.23, s) for k, s in enumerate(
       ['Sentinel-2 L2A: median composite', 'Sentinel-1 GRD: VV, VH median', 'Copernicus GLO-30 DEM', 'Forest stand: field, each plot'])]
db = box(dx, y + 0.33, dw, 1.5, head='Plot database')
for b_ in src: arrow(R(b_), (dx, R(b_)[1]))
arrow((bx1 + bw1, y + 1.62), (dx, y + 1.62))
text(bx2 + bw2 / 2, y + 1.56, 'responses', size=FS_S, style='italic', color=INK2)
# predictor stack (copied from 22) and the group table inside the database block
def norm(a, lo=2, hi=98):
    v = np.nanpercentile(a, [lo, hi]); return np.clip((a - v[0]) / (v[1] - v[0]), 0, 1)
def ramp(*h): return LinearSegmentedColormap.from_list('r', list(h))
comp = ABC + 'shared/raster/2019_dec_Composite.tif'
def band(name, step=3):
    with rasterio.open(comp) as r: b = r.read(r.descriptions.index(name) + 1)[::step, ::step].astype(float)
    b[~np.isfinite(b)] = np.nan; return b
def ftif(f, step=3):
    with rasterio.open('shared/raster/forest-stand/' + f) as r: b = r.read(1)[::step, ::step].astype(float); nd = r.nodata
    if nd is not None: b[b == nd] = np.nan
    b[~np.isfinite(b)] = np.nan; return b
def layer(img, cmap, x0, yb, w, depth, skew, z=4):
    tr = Affine2D.from_values(w, 0, skew, -depth, x0, yb) + ax.transData
    if img.ndim == 3: ax.imshow(img, extent=(0, 1, 0, 1), origin='upper', transform=tr, zorder=z, interpolation='antialiased', aspect='auto')
    else:
        cm = cmap.copy(); cm.set_bad((1, 1, 1, 0))
        ax.imshow(np.ma.masked_invalid(img), cmap=cm, extent=(0, 1, 0, 1), origin='upper', transform=tr, zorder=z, interpolation='antialiased', aspect='auto')
    ax.add_patch(Polygon([(x0, yb), (x0 + w, yb), (x0 + w + skew, yb - depth), (x0 + skew, yb - depth)], closed=True, facecolor='none', edgecolor=INK2, lw=0.5, zorder=z + 0.001))
rgb = np.dstack([norm(band(b)) for b in ('B4', 'B3', 'B2')] + [np.isfinite(band('B4')).astype(float)])
LAYERS = [(rgb, None), (norm(band('ndvi')), ramp('#e2f0e2', '#6fbf6f', '#008300', '#004d00')), (norm(band('VV')), ramp('#efeee9', '#a9a7a0', '#52514e')),
          (norm(band('dem')), ramp('#f4f3f0', '#b8b6b0', '#6b6a66', '#2b2a28')), (norm(ftif('canopy.final.tif')), ramp('#f6f1e6', '#d6c08c', '#9c7a2e', '#5a4414'))]
lx0 = dx + 0.08
for i, (img, cm) in reversed(list(enumerate(LAYERS))): layer(img, cm, lx0, y + 0.86 + i * 0.17, 0.42, 0.24, 0.18, z=4 + (len(LAYERS) - i) * 0.01)
COUNTS = [('TOPO', 4), ('S2', 10), ('S1', 2), ('IND', 5), ('F', 3)]
assert sum(c for _, c in COUNTS) == 24
tx = lx0 + 0.72
for k, (g, c) in enumerate(COUNTS): text(tx, y + 0.66 + k * 0.17, f'{g} · {c}', size=FS_S, ha='left')
text(dx + dw / 2, y + 1.71, '4 datasets × 119 plots\n24 predictors, VIF < 10', size=FS_S, style='italic')
assert tx + 0.45 < dx + dw, 'group labels outside the database box'

# ---------------------------------------------------------------- Step 2 ------------------------------------------
y = YS[1]; step(y, HS[1], 'Step 2:  Explanatory analysis', 'R MuMIn, car, spdep')
row(y + 0.36, 0.52, ['8 a priori GLMs: null,\nGLM-TOPO, + S1, S2, IND or F,\n+ S1 + S2 + IND, + all',
    'Ranking by AICc:\nAkaike weights, evidence\nratios vs GLM-TOPO',
    'Model averaging (95% CI);\nsummed weight of each\npredictor group',
    "Diagnostics: VIF, Moran's I\n(999 permutations);\n16-model sensitivity set"])

# ---------------------------------------------------------------- Step 3 ------------------------------------------
y = YS[2]; step(y, HS[2], 'Step 3:  Predictive pipelines and hyperparameter tuning', 'R rpart, randomForest')
pw, ph = 1.4, 0.2
pl = [box(X0 + 0.15, y + 0.34 + k * 0.26, pw, ph, s) for k, s in enumerate(['GLM-TOPO (trend)', 'GLM-TOP-RANKED (AICc)', 'GLM-TOPO + CART (residuals)', 'GLM-TOPO + RF (residuals)'])]
gx = X0 + 0.15 + pw + 0.3
gc = box(gx, y + 0.34, 1.55, 0.42, 'CART: minbucket 3–15 × 1–12\nterminal nodes = 30 settings')
gr = box(gx, y + 0.86, 1.55, 0.42, 'RF: nodesize 3–15 × mtry 1–12,\n100 trees = 35 settings')
arrow(R(pl[2]), L(gc)); arrow(R(pl[3]), L(gr))
cv = box(gx + 1.55 + 0.32, y + 0.34, 1.2, 0.94, '67 configurations\nper dataset:\n10-fold CV × 100\n(same folds)')
tn = box(cv[0] + cv[2] + 0.32, y + 0.34, X0 + XW - 0.15 - (cv[0] + cv[2] + 0.32), 0.94, 'Tuned setting:\nlowest CV-MSEP\n(ties: simpler tree,\nlarger node size)')
block((gc[0] + gc[2] + 0.03, y + 0.81), (cv[0] - 0.03, y + 0.81)); block((cv[0] + cv[2] + 0.03, y + 0.81), (tn[0] - 0.03, y + 0.81))

# ---------------------------------------------------------------- Step 4 ------------------------------------------
y = YS[3]; step(y, HS[3], 'Step 4:  Nested cross-validation', '')   # the R logo alone
row(y + 0.36, 0.52, ['Outer loop: 10-fold CV\nrepeated 100 times',
    'Inner loop: 10-fold CV × 100\nretunes CART and RF,\nre-ranks GLM-TOP-RANKED',
    'Out-of-fold predictions:\nCV-RMSEP, MAE, bias,\nCV-R², G, calibration',
    'Full-data refit: apparent\nR² and optimism\n(apparent − CV-R²)'])

# ---------------------------------------------------------------- Step 5 ------------------------------------------
y = YS[4]; step(y, HS[4], 'Step 5:  Illustrative model-selection scenarios and mapping', 'R terra')
sw, sh = 2.2, 0.22
sc = [box(X0 + 0.15, y + 0.34 + k * 0.27, sw, sh, s) for k, s in enumerate([
    'AF-selected: highest full-data R² (GLM-TOPO + RF)', 'CV-hybrid: lowest tuning CV-MSEP (hybrids)', 'AICc-GLM: GLM-TOP-RANKED'])]
rf, mp, m12 = row(y + 0.34, 0.76, ['Refit on all\n119 plots', 'Predict every 30-m\ncell of the study area', '12 maps\n(3 scenarios ×\n4 datasets)'], g=0.3, x0=X0 + 0.15 + sw + 0.35)
for s_ in sc: arrow(R(s_), (rf[0], R(s_)[1]))

# ---------------------------------------------------------------- Step 6 ------------------------------------------
y = YS[4 + 1]; step(y, HS[5], 'Step 6:  Candidate low-biomass zones and map agreement', 'R terra')
bw = 1.5
# the map: bottom-20% overlap of TUB and AFB, December, CV-selected (the only picture kept in this step)
lvl = pd.read_csv(V + 'OBJECTIVE3_v6/tables/OBJ3_MODEL_LEVELS.csv'); ta = pd.read_csv(V + 'V7/OBJECTIVE3/OBJ3_TUB_AFB_JACCARD.csv')
def read_map(ds, level, step=2):
    cid = lvl[(lvl.dataset == ds) & (lvl.level == level)].config_id.iloc[0]
    with rasterio.open(f'{V}OBJECTIVE3_v6/maps/{ds}_{cid}.tif') as r: a = r.read(1)[::step, ::step].astype(float)
    a[~np.isfinite(a)] = np.nan; return a
t_, a_ = read_map('DEC_TUB', 'Optimal fitted'), read_map('DEC_AFB', 'Optimal fitted')
ok = np.isfinite(t_) & np.isfinite(a_)
lt, la = t_ <= np.quantile(t_[ok], 0.2), a_ <= np.quantile(a_[ok], 0.2)
cls = np.where(ok, 1 + lt + 2 * la, np.nan)
J = (lt & la & ok).sum() / ((lt | la) & ok).sum()
j_csv = ta[(ta.period == 'DEC') & (ta.level == 'CV-selected') & (ta.priority_class == 'Bottom') & (ta.fraction.round(1) == .2)].Jaccard.iloc[0]
assert abs(J - j_csv) < 0.01, (J, j_csv)
# the map fills the rest of the step, with no frame, and a small legend (the user, 2026-12-04)
cid_ = lvl[(lvl.dataset == 'DEC_TUB') & (lvl.level == 'Optimal fitted')].config_id.iloc[0]
with rasterio.open(f'{V}OBJECTIVE3_v6/maps/DEC_TUB_{cid_}.tif') as r, rasterio.open(comp) as s:   # DEM on the map grid, for 100 m contours
    dg = np.full((r.height, r.width), np.nan)
    reproject(s.read(s.descriptions.index('dem') + 1).astype(float), dg, src_transform=s.transform, src_crs=s.crs,
              dst_transform=r.transform, dst_crs=r.crs, resampling=Resampling.bilinear)
dz = np.where(ok, smooth3(dg[::2, ::2]), np.nan); assert dz.shape == cls.shape
rr, cc = np.where(np.isfinite(cls)); cls = cls[rr.min():rr.max() + 1, cc.min():cc.max() + 1]   # crop the empty margin
dz = dz[rr.min():rr.max() + 1, cc.min():cc.max() + 1]
mxb = X0 + 0.15 + 2 * bw + 0.25 + 0.4; lgw = 0.55             # legend column at the right
mt = y + 0.36; ih = HS[5] - 0.36 - 0.08; iw = min(ih * cls.shape[1] / cls.shape[0], X0 + XW - 0.1 - lgw - mxb)
ih = iw * cls.shape[0] / cls.shape[1]
# the two rows of boxes span the map exactly, so the map's top and bottom line up with the boxes (the user, 2026-12-04)
bh = (ih - 0.14) / 2
p1 = box(X0 + 0.15, mt, bw, bh, 'Bottom 20% of cells =\ncandidate low-biomass zones\n(top 20%, 10% and 30%:\nsensitivity)')
p2 = box(X0 + 0.15 + bw + 0.25, mt, bw, bh, 'Jaccard index between\nscenarios and between\nTUB and AFB (0.11 expected\nfor independent maps)')
p3 = box(X0 + 0.15, mt + bh + 0.14, bw, bh, 'Field reference: Jaccard\nat the 119 plots (bootstrap\nCI, permutation test)')
p4 = box(X0 + 0.15 + bw + 0.25, mt + bh + 0.14, bw, bh, "AFB:TUB ratio at the\nplots: Lin's concordance\ncorrelation coefficient")
chain(p1, p2); arrow((p2[0] + bw / 2, p2[1] + p2[3]), (p4[0] + bw / 2, p4[1])); arrow((p1[0] + bw / 2, p1[1] + p1[3]), (p3[0] + bw / 2, p3[1]))
assert abs(p1[1] - mt) < 1e-9 and abs(p3[1] + p3[3] - (mt + ih)) < 1e-9, 'boxes do not span the map'
block((p2[0] + bw + 0.03, mt + ih / 2), (mxb - 0.05, mt + ih / 2))
a = inset(mxb, mt, iw, ih)
cm = ListedColormap(OVL_COL).copy(); cm.set_bad((1, 1, 1, 0))
a.imshow(np.ma.masked_invalid(cls), cmap=cm, vmin=0.5, vmax=4.5, interpolation='antialiased'); a.set_axis_off()
a.contour(dz, levels=levels100(dz), colors=INK2, linewidths=0.2, alpha=0.6, zorder=3)   # 100 m contours
lgx = mxb + iw + 0.08
text(lgx, mt, f'Bottom 20%\nDecember,\nCV-hybrid\nJ = {j_csv:.2f}', size=FS_S - 0.6, ha='left', va='top')
for k, (c, l) in enumerate(zip(OVL_COL, ['Neither', 'TUB only', 'AFB only', 'Both'])):
    yk = mt + ih - 0.08 - (3 - k) * 0.13                       # last swatch ends on the map's bottom edge
    ax.add_patch(Rectangle((lgx, yk), 0.09, 0.08, facecolor=c, edgecolor='none', zorder=4)); text(lgx + 0.13, yk + 0.04, l, size=FS_S - 0.6, ha='left')
assert lgx + lgw <= X0 + XW and mt + ih <= y + HS[5] - 0.04, 'map or legend outside step 6'

os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT + '.png', dpi=300); fig.savefig(OUT + '.pdf')
print('written', OUT + '.png/.pdf')
