############################################################
# SHARED | MANUSCRIPT v8 | MAIN FIGURES 1-3 (the user's request of 2026-12-01; 100 m contours added 2026-12-28; Figure 4 (a) hypsometric tint and 20/100 m labelled contours after the user's example, 2026-12-28)
# Figure 1 (DEC) and Figure 2 (JUN): maps of TUB and AFB under the Overfitted, CV-selected and Underfitted
#   scenarios (rows 1-2) over a terrain hillshade, and observed against fitted log10(AFB/TUB) at the
#   119 plots for each scenario (row 3).
# Figure 3: overlap of the bottom-20% cells of the TUB and AFB maps, DEC and JUN x three scenarios,
#   over the hillshade, with the Jaccard index in each title.
# Reads only existing outputs (no model is fitted): OBJECTIVE3_v6/maps, OBJ3_MODEL_LEVELS.csv,
#   OBJ3_PLOT_RATIO_119.csv, OBJ3_PLOT_RATIO_AGREEMENT.csv, OBJ3_JACCARD_PERCENTILE.csv, the DEC composite's
#   dem band (hillshade: azimuth 315, altitude 45, as in glm-rf) and the study-area polygon.
# Writes shared/output/V8/MAIN_FIGURES/. Run from the package root.
############################################################
suppressPackageStartupMessages({library(terra); library(sf); library(ggplot2); library(tidyterra)
  library(ggnewscale); library(ggspatial); library(patchwork)})
ABC <- 'shared/'
O3 <- 'shared/output/OBJECTIVE3_v6/'
OUT <- 'shared/output/V8/MAIN_FIGURES/'
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
CRS_D <- 'EPSG:32647'
LEVELS <- c('Overfitted', 'Optimal fitted', 'Underfitted')
LABEL <- c(Overfitted = 'AF-selected', `Optimal fitted` = 'CV-hybrid', Underfitted = 'AICc-GLM')   # advisor C2 names (2026-12-09)
COL <- c(Overfitted = '#eb6834', `Optimal fitted` = '#2a78d6', Underfitted = '#1baf7a')   # as Figure S15
OVL_COL <- c('#e6e6e1', '#1f5fd1', '#e8562a', '#7b2a9e')                                 # as the v6 overlap maps
GREENS <- c('#8c5a0f', '#c98d10', '#f2c12e', '#ffff4d', '#a6d96a', '#33a02c', '#1a6b1a')   # 7 classes, brown -> yellow -> green, after the user's example (2026-12-03)
BRK <- list(TUB = seq(200, 1200, 200), AFB = seq(20, 120, 20))   # class breaks (kg/ha), Figures 2-3
# Hypsometric tint after the user's example map (2026-12-28): sage green -> cream -> tan -> brown, on fixed elevation limits.
HYPSO <- c('#a8c99e', '#c4daa4', '#ece5ae', '#e2c48f', '#c99b6a', '#a0714a', '#7a543a'); HSTOP <- c(0, 0.2, 0.38, 0.55, 0.72, 0.88, 1)
HLIM <- c(140, 860)   # study area 147-819 m; higher ground outside it takes the darkest brown

lev <- read.csv(paste0(O3, 'tables/OBJ3_MODEL_LEVELS.csv'), stringsAsFactors = FALSE)
reg <- read.csv(paste0(ABC, 'model_definitions.csv'), stringsAsFactors = FALSE)
cfg <- function(ds, level) lev$config_id[lev$dataset == ds & lev$level == level]
lab <- function(ds, level) { k <- which(lev$dataset == ds & lev$level == level)
  nm <- setNames(reg$model, reg$model_id)[[lev$model_id[k]]]
  if (lev$setting[k] == 'none') nm else sprintf('%s (%s)', nm, lev$setting[k]) }
raw_map <- function(ds, level) rast(sprintf('%smaps/%s_%s.tif', O3, ds, cfg(ds, level)))[['raw']]

# Hillshade and study area in the display CRS, on the grid of the projected maps.
tmpl <- project(raw_map('DEC_TUB', 'Overfitted'), CRS_D, method = 'near')
dem <- rast(paste0(ABC, 'raster/2019_dec_Composite.tif'))[['dem']]
hs <- shade(terrain(dem, 'slope', unit = 'radians'), terrain(dem, 'aspect', unit = 'radians'), angle = 45, direction = 315)
# Every map frame extends 1.2 km beyond the map grid, so the AOI does not touch it (the user, 2026-12-03); the DEM covers it.
OVX <- ext(tmpl) + 1200; stopifnot(relate(OVX, ext(project(dem, CRS_D)), 'within'))
hs <- crop(project(hs, CRS_D, res = res(tmpl)), OVX); names(hs) <- 'hs'
area <- st_transform(st_read(paste0(ABC, 'raster/study_area.shp'), quiet = TRUE), CRS_D)
# 100 m elevation contours on every map (the user, 2026-12-28), traced on the DEM smoothed by a 3 x 3 mean in the display CRS.
CI <- 100
dem_c <- focal(crop(project(dem, CRS_D, res = res(tmpl)), OVX), 3, mean, na.rm = TRUE)
CONT <- st_as_sf(as.contour(dem_c, levels = seq(CI * ceiling(global(dem_c, 'min', na.rm = TRUE)[[1]] / CI),
                                                 CI * floor(global(dem_c, 'max', na.rm = TRUE)[[1]] / CI), CI)))
stopifnot(nrow(CONT) >= 5)
CONT_L <- geom_sf(data = CONT, colour = 'grey15', linewidth = 0.15, alpha = 0.6)
disp <- function(r) { r <- project(r, tmpl, method = 'near'); names(r) <- 'value'; r }

base_map <- function(r, fill_scale, title = NULL, subtitle = NULL, furniture = FALSE, lim = NULL, under = NULL, over = NULL) {   # over: layers above the hillshade, before coord_sf   # lim: zoom c(xmin, xmax, ymin, ymax); under: layer drawn first
  g <- ggplot() + under + geom_spatraster(data = r, aes(fill = value), maxcell = 1e7) + fill_scale +
    new_scale_fill() +
    geom_spatraster(data = hs, aes(fill = hs), alpha = 0.35, maxcell = 1e7, show.legend = FALSE) +
    scale_fill_gradient(low = 'black', high = 'white', na.value = NA, guide = 'none') +
    CONT_L + over +
    geom_sf(data = area, fill = NA, colour = 'grey15', linewidth = 0.3) +
    coord_sf(crs = CRS_D, expand = FALSE, xlim = lim[1:2], ylim = lim[3:4]) + labs(title = title, subtitle = subtitle) +
    theme_void(base_family = 'serif', base_size = 8) +
    theme(plot.title = element_text(hjust = 0.5, face = 'bold', size = 9),
          plot.subtitle = element_text(hjust = 0.5, size = 6.5, colour = 'grey25'))
  if (furniture) g <- g +
    annotation_north_arrow(location = 'tr', height = unit(0.55, 'cm'), width = unit(0.42, 'cm'),
                           style = north_arrow_orienteering(text_size = 6, text_family = 'serif')) +
    annotation_scale(location = 'bl', style = 'bar', text_family = 'serif', text_cex = 0.55,
                     height = unit(0.12, 'cm'), width_hint = 0.3)
  g
}

# Lin's concordance correlation (population moments).
ccc <- function(x, y) 2 * mean((x - mean(x)) * (y - mean(y))) / (mean((x - mean(x))^2) + mean((y - mean(y))^2) + (mean(x) - mean(y))^2)
pr <- read.csv(paste0(O3, 'tables/OBJ3_PLOT_RATIO_119.csv'), stringsAsFactors = FALSE)
ra <- read.csv(paste0(O3, 'tables/OBJ3_PLOT_RATIO_AGREEMENT.csv'), stringsAsFactors = FALSE)
pr <- pr[pr$fitted_TUB > 0 & pr$fitted_AFB > 0, ]
pr$lo <- log10(pr$observed_ratio); pr$lp <- log10(pr$predicted_ratio)
lims <- range(c(pr$lo, pr$lp))

fig_period <- function(per) {
  panels <- list()
  for (resp in c('TUB', 'AFB')) {
    ds <- paste(per, resp, sep = '_')
    rs <- lapply(LEVELS, function(l) disp(raw_map(ds, l)))
    # Classes of real kg/ha, the same in December and June (the user, 2026-12-03); end classes open (negatives in the lowest).
    sc <- scale_fill_stepsn(colours = GREENS, breaks = BRK[[resp]], limits = range(BRK[[resp]]) + c(-1, 1) * diff(BRK[[resp]][1:2]),
                            oob = scales::squish, na.value = NA, name = sprintf('%s\n(kg/ha)', resp),
                            guide = guide_coloursteps(even.steps = TRUE, show.limits = FALSE))
    for (i in seq_along(LEVELS)) panels[[length(panels) + 1]] <- base_map(rs[[i]], sc,
      title = if (resp == 'TUB') LABEL[[LEVELS[i]]] else NULL, subtitle = sprintf('%s: %s', resp, lab(ds, LEVELS[i])),
      furniture = resp == 'TUB' && i == 1, lim = as.vector(OVX))
  }
  for (l in LEVELS) {
    z <- pr[pr$period == per & pr$level == l, ]
    k <- ra$period == per & ra$level == l & ra$scale == 'log_ratio'
    stopifnot(nrow(z) == ra$n[k], abs(ccc(z$lo, z$lp) - ra$CCC[k]) < 1e-6)   # same plots and CCC as Table S20
    panels[[length(panels) + 1]] <- ggplot(z, aes(lo, lp)) +
      geom_abline(slope = 1, intercept = 0, linetype = 'dashed', colour = 'grey40', linewidth = 0.3) +
      geom_point(colour = COL[[l]], size = 0.7, alpha = 0.85) +
      annotate('text', x = lims[1], y = lims[2], hjust = 0, vjust = 1, size = 2.4, family = 'serif',
               label = sprintf('CCC = %.2f\nn = %d', ra$CCC[k], nrow(z))) +
      coord_equal(xlim = lims, ylim = lims) +
      labs(x = 'Observed log10(AFB/TUB)', y = if (l == LEVELS[1]) 'Fitted log10(AFB/TUB)' else NULL) +
      theme_bw(base_family = 'serif', base_size = 7) + theme(panel.grid.minor = element_blank())
  }
  wrap_plots(panels, ncol = 3, guides = 'collect') & theme(legend.position = 'right')
}
for (k in 1:2) {
  per <- c('DEC', 'JUN')[k]
  ggsave(sprintf('%sFIG%d_MAPS_RATIO_%s.png', OUT, k, per), fig_period(per), width = 7, height = 6.5, dpi = 300, bg = 'white')
}

# Figure 3 (manuscript Figure 4): bottom-20% overlap of TUB and AFB, computed exactly as 08_objective3_jaccard_bias.R.
# The six maps (DEC, JUN x scenarios) enlarged to a 3-km square (the user's red box of 2026-12-03, read off the DEC
# Overfitted panel at ~21 m per pixel), beside an elevation overview, so they can be compared cell by cell. J is still of the whole maps.
ZOOM <- c(539800, 542800, 1718480, 1721480)
zbox <- st_as_sfc(st_bbox(c(xmin = ZOOM[1], xmax = ZOOM[2], ymin = ZOOM[3], ymax = ZOOM[4]), crs = st_crs(CRS_D)))
stopifnot(lengths(st_within(zbox, area)) == 1)   # the zoom lies inside the study area
hs_ov <- hs   # the extended hillshade above
# Overview contours as in the user's example (2026-12-28): every 20 m thin, every 100 m bold with a label along the line.
CONT20 <- st_as_sf(as.contour(dem_c, levels = seq(CI * ceiling(global(dem_c, 'min', na.rm = TRUE)[[1]] / CI), global(dem_c, 'max', na.rm = TRUE)[[1]], 20)))
CONT20 <- CONT20[CONT20$level %% CI != 0, ]
CLAB <- do.call(rbind, lapply(seq_len(nrow(CONT)), function(i) {
  ls <- st_cast(st_geometry(CONT)[i], 'LINESTRING'); ls <- ls[as.numeric(st_length(ls)) > 2500]
  do.call(rbind, lapply(ls, function(l) { l <- st_sfc(l, crs = st_crs(CONT)); n <- max(1, floor(as.numeric(st_length(l)) / 9000))
    do.call(rbind, lapply((seq_len(n) - 0.5) / n, function(f) {
      p <- st_coordinates(st_line_sample(l, sample = c(max(0, f - 0.01), f, min(1, f + 0.01))))
      a <- atan2(p[3, 2] - p[1, 2], p[3, 1] - p[1, 1]) * 180 / pi; a <- if (a > 90) a - 180 else if (a < -90) a + 180 else a
      data.frame(x = p[2, 1], y = p[2, 2], angle = a, level = CONT$level[i]) })) }))
}))
CLAB <- CLAB[lengths(st_within(st_as_sf(CLAB, coords = c('x', 'y'), crs = CRS_D), st_buffer(st_union(area), -150))) > 0, ]   # labels inside the study area only
stopifnot(nrow(CLAB) > 5)
# Labels sit in a gap of the line, as in the user's example (2026-12-28): the 100 m line is cut within LGAP m of each label.
LGAP <- 300
CONT_A <- st_difference(CONT, st_union(st_buffer(st_as_sf(CLAB, coords = c('x', 'y'), crs = CRS_D), LGAP)))
HALO <- expand.grid(dx = c(-1, 0, 1) * 22, dy = c(-1, 0, 1) * 22)[-5, ]
CLAB_H <- do.call(rbind, lapply(seq_len(nrow(HALO)), function(k) transform(CLAB, x = x + HALO$dx[k], y = y + HALO$dy[k])))
# Streams and reservoirs (33_hydrology_v8.py): main = Strahler >= 4, secondary = 2-3; open water >= 1 ha.
HY <- 'shared/output/V8/HYDRO/'
ST <- st_transform(st_read(paste0(HY, 'streams.gpkg'), quiet = TRUE), CRS_D)
ST <- st_crop(ST[ST$strahler >= 2, ], st_bbox(setNames(as.vector(OVX)[c(1, 3, 2, 4)], c('xmin', 'ymin', 'xmax', 'ymax')), crs = st_crs(CRS_D)))
ST$cls <- factor(ifelse(ST$strahler >= 4, 'Main stream', 'Secondary stream'), c('Main stream', 'Secondary stream'))
WAT <- st_transform(st_read(paste0(HY, 'water.gpkg'), quiet = TRUE), CRS_D); WAT$cls <- 'Reservoir'
stopifnot(any(ST$cls == 'Main stream'), nrow(WAT) >= 1)
BLUE <- c('Main stream' = '#2b6cb0', 'Secondary stream' = '#5b9bd5'); BLW <- c('Main stream' = 0.45, 'Secondary stream' = 0.18)
HYD_L <- list(geom_sf(data = WAT, fill = '#a9cbea', colour = '#2b6cb0', linewidth = 0.15),
              geom_sf(data = ST, aes(colour = cls, linewidth = cls), lineend = 'round', show.legend = FALSE),
              scale_colour_manual(values = BLUE, guide = 'none'), scale_linewidth_manual(values = BLW, guide = 'none'))
# Terrain + hypsometric tint over the whole frame; outside the AOI a white veil fades it (the user, 2026-12-03).
dem_ov <- project(dem, hs_ov, method = 'bilinear'); names(dem_ov) <- 'value'
EL <- HLIM   # fixed limits (2026-12-28; was the AOI's range)
veil <- st_difference(st_as_sfc(st_bbox(setNames(as.vector(OVX)[c(1, 3, 2, 4)], c('xmin', 'ymin', 'xmax', 'ymax')), crs = st_crs(CRS_D))), st_union(area))
# Faint hypsometric tint under the zooms (the user, 2026-12-03): Terrain 2 on the AOI's range, blended with white.
PAL <- scales::gradient_n_pal(HYPSO, HSTOP)(seq(0, 1, length.out = 256))
tint_rgb <- function(x, a) { v <- values(x, mat = FALSE); k <- round(255 * scales::squish((v - EL[1]) / diff(EL))) + 1
  m <- col2rgb(PAL[k]) * a + 255 * (1 - a); m[, is.na(v)] <- NA; o <- rast(x, nlyrs = 3); values(o) <- t(m); RGB(o) <- 1:3; o }
TINT_Z <- tint_rgb(crop(dem_ov, ext(ZOOM) + 300), 0.4)
pj <- read.csv(paste0(O3, 'tables/OBJ3_JACCARD_PERCENTILE.csv'), stringsAsFactors = FALSE)
zooms <- list(); TAG <- c(Overfitted = 'b', `Optimal fitted` = 'c', Underfitted = 'd')
for (per in c('DEC', 'JUN')) for (l in LEVELS) {
  v <- lapply(c('TUB', 'AFB'), function(r) values(raw_map(paste(per, r, sep = '_'), l), mat = FALSE))
  ok <- !is.na(v[[1]]) & !is.na(v[[2]])
  lo <- lapply(v, function(x) x <= quantile(x[ok], 0.2, names = FALSE))
  cls <- rep(NA_integer_, length(ok)); cls[ok] <- 1L + lo[[1]][ok] + 2L * lo[[2]][ok]
  J <- sum(lo[[1]][ok] & lo[[2]][ok]) / sum(lo[[1]][ok] | lo[[2]][ok])
  Jc <- pj$Jaccard[pj$period == per & pj$level == l & pj$priority == 'low' & abs(pj$fraction - 0.2) < 1e-9]
  stopifnot(abs(J - Jc) < 1e-9)
  r <- raw_map(paste0(per, '_TUB'), l); values(r) <- cls
  r <- disp(r); r <- as.factor(r); levels(r) <- data.frame(id = 1:4, value = c('Neither', 'TUB only', 'AFB only', 'Both'))
  sc3 <- function() scale_fill_manual(values = setNames(c('transparent', OVL_COL[-1]), c('Neither', 'TUB only', 'AFB only', 'Both')),
      breaks = c('TUB only', 'AFB only', 'Both'), na.value = NA, na.translate = FALSE, name = 'Bottom 20%', drop = FALSE)   # Neither shows the tint; Both purple, not the tint's green (the user, 2026-12-03)
  d <- 0.045 * (ZOOM[2] - ZOOM[1])
  z <- base_map(r, sc3(), lim = ZOOM, under = geom_spatraster_rgb(data = TINT_Z, maxcell = 1e7), over = HYD_L) +
    annotate('label', x = ZOOM[1] + d, y = ZOOM[4] - d, hjust = 0, vjust = 1, label = sprintf('J = %.2f', J), family = 'serif',
             size = 2.6, fill = 'white', border.colour = NA, label.padding = unit(0.08, 'lines')) +
    annotate('label', x = ZOOM[2] - d, y = ZOOM[3] + d, hjust = 1, vjust = 0, label = sprintf('(%s%d)', TAG[[l]], match(per, c('DEC', 'JUN'))),
             family = 'serif', fontface = 'bold', size = 2.9, fill = 'white', border.colour = NA, label.padding = unit(0.08, 'lines')) +
    theme(panel.border = element_rect(fill = NA, colour = 'black', linewidth = 0.6), plot.margin = margin(0, 0, 0, 0), legend.position = 'none')
  if (per == 'DEC' && l == LEVELS[1]) z <- z + annotation_scale(location = 'bl', style = 'bar', text_family = 'serif', text_cex = 0.5,
                                               height = unit(0.1, 'cm'), width_hint = 0.3, pad_y = unit(0.15, 'cm'))
  zooms[[paste(per, l)]] <- z
}
# Layout of the user's example (2026-12-03): (a) overview map with the zoom square, connector lines, and a framed block of
# the six zooms, rows = scenarios (b-d), columns = December (1) and June (2). Placed by cowplot in inches.
ov <- ggplot() + geom_spatraster(data = dem_ov, aes(fill = value), maxcell = 1e7) +
  scale_fill_gradientn(colours = HYPSO, values = HSTOP, limits = EL, breaks = seq(200, 800, 200), oob = scales::squish, na.value = NA, name = 'Elevation (m)') +
  new_scale_fill() +
  geom_spatraster(data = hs_ov, aes(fill = hs), alpha = 0.35, maxcell = 1e7, show.legend = FALSE) +
  scale_fill_gradient(low = 'black', high = 'white', na.value = NA, guide = 'none') +
  geom_sf(data = CONT20, colour = '#3d3226', linewidth = 0.07, alpha = 0.45) +
  geom_sf(data = CONT_A, colour = '#3d3226', linewidth = 0.25, alpha = 0.8) +
  HYD_L +
  geom_sf(data = veil, fill = 'white', alpha = 0.6, colour = NA) +
  geom_text(data = CLAB_H, aes(x, y, label = level, angle = angle), family = 'serif', size = 1.9, colour = scales::alpha('white', 0.7)) +
  geom_text(data = CLAB, aes(x, y, label = level, angle = angle), family = 'serif', size = 1.9, colour = '#3d3226') +
  geom_sf(data = area, fill = NA, colour = 'grey10', linewidth = 0.4) +
  geom_sf(data = zbox, fill = NA, colour = 'black', linewidth = 0.7) +
  coord_sf(crs = CRS_D, expand = FALSE, xlim = c(OVX[1], OVX[2]), ylim = c(OVX[3], OVX[4])) +
  annotate('text', x = OVX[2] - 300, y = OVX[3] + 300, hjust = 1, vjust = 0, label = '(a)', family = 'serif', fontface = 'bold', size = 3.2) +
  annotation_north_arrow(location = 'tr', height = unit(0.6, 'cm'), width = unit(0.45, 'cm'),
                         style = north_arrow_orienteering(text_size = 6, text_family = 'serif')) +
  annotation_scale(location = 'bl', style = 'bar', text_family = 'serif', text_cex = 0.55, height = unit(0.12, 'cm'), width_hint = 0.3) +
  theme_void(base_family = 'serif', base_size = 7) +
  theme(plot.margin = margin(0, 0, 0, 0), panel.border = element_rect(fill = NA, colour = 'black', linewidth = 0.6),
        legend.position = 'bottom', legend.title.position = 'top', legend.title = element_text(hjust = 0.5),
        legend.key.height = unit(0.22, 'cm'), legend.key.width = unit(1.1, 'cm'))
leg_el <- cowplot::get_legend(ov)   # elevation legend above (a), outside the map (the user, 2026-12-03: it covered the AOI)
ov <- ov + theme(legend.position = 'none')
leg <- cowplot::get_legend(zooms[[1]] + theme(legend.position = 'bottom', legend.text = element_text(size = 7), legend.title = element_text(size = 8),
                                              legend.key.size = unit(0.35, 'cm')) + guides(fill = guide_legend(nrow = 2)))
hl <- ggplot() + geom_sf(data = ST, aes(colour = cls, linewidth = cls)) + geom_sf(data = WAT, aes(fill = cls), colour = '#2b6cb0', linewidth = 0.15) +
  scale_colour_manual(values = BLUE, name = NULL) + scale_linewidth_manual(values = BLW * 2, name = NULL) +
  scale_fill_manual(values = c(Reservoir = '#a9cbea'), name = NULL) + theme_void(base_family = 'serif') +
  theme(legend.position = 'bottom', legend.text = element_text(size = 7), legend.key.width = unit(0.5, 'cm'), legend.key.height = unit(0.3, 'cm'))
leg_h <- cowplot::get_legend(hl)
FW <- 7; FH <- 5.8; e <- as.vector(OVX)
OV <- c(x = 0.05, w = 3.2); OV['h'] <- OV[['w']] * (e[4] - e[3]) / (e[2] - e[1]); OV['y'] <- 1.25
FR <- c(x0 = 3.45, x1 = 6.95, y0 = 0.3, y1 = 5.55)                       # frame of the zoom block
PX <- c(3.82, 5.37); PY <- c(3.75, 2.15, 0.55); PS <- 1.5                  # panel corners (bottom-left) and size
fx <- function(x) (OV[['x']] + (x - e[1]) / (e[2] - e[1]) * OV[['w']]) / FW
fy <- function(y) (OV[['y']] + (y - e[3]) / (e[4] - e[3]) * OV[['h']]) / FH
g <- cowplot::ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
  cowplot::draw_plot(ov, OV[['x']] / FW, OV[['y']] / FH, OV[['w']] / FW, OV[['h']] / FH) +
  cowplot::draw_plot(leg, OV[['x']] / FW, 0.45 / FH, OV[['w']] / FW, 0.7 / FH) +
  cowplot::draw_plot(leg_h, OV[['x']] / FW, 0.12 / FH, OV[['w']] / FW, 0.4 / FH) +
  cowplot::draw_plot(leg_el, OV[['x']] / FW, (OV[['y']] + OV[['h']] + 0.08) / FH, OV[['w']] / FW, 0.5 / FH) +
  cowplot::draw_line(c(fx(ZOOM[2]), FR[['x0']] / FW), c(fy(ZOOM[4]), FR[['y1']] / FH), linewidth = 0.35) +
  cowplot::draw_line(c(fx(ZOOM[2]), FR[['x0']] / FW), c(fy(ZOOM[3]), FR[['y0']] / FH), linewidth = 0.35) +
  annotate('rect', xmin = FR[['x0']] / FW, xmax = FR[['x1']] / FW, ymin = FR[['y0']] / FH, ymax = FR[['y1']] / FH,
           fill = NA, colour = 'black', linewidth = 0.5)
for (k in 1:2) g <- g + cowplot::draw_label(c('December', 'June')[k], x = (PX[k] + PS / 2) / FW, y = (PY[1] + PS + 0.17) / FH,
                                            fontfamily = 'serif', fontface = 'bold', size = 9)
for (i in seq_along(LEVELS)) {
  g <- g + cowplot::draw_label(LABEL[[LEVELS[i]]], x = 3.63 / FW, y = (PY[i] + PS / 2) / FH, angle = 90, fontfamily = 'serif', fontface = 'bold', size = 9)
  for (k in 1:2) g <- g + cowplot::draw_plot(zooms[[paste(c('DEC', 'JUN')[k], LEVELS[i])]], PX[k] / FW, PY[i] / FH, PS / FW, PS / FH)
}
stopifnot(OV[['y']] + OV[['h']] + 0.58 <= FH, PX[2] + PS <= FR[['x1']], PY[3] >= FR[['y0']], PY[1] + PS + 0.3 <= FR[['y1']], OV[['y']] + OV[['h']] <= FH)
ggsave(paste0(OUT, 'FIG3_PRIORITY_LOW20.png'), g, width = FW, height = FH, dpi = 300, bg = 'white')
cat('written', list.files(OUT), '\n')
