# In-sample residuals (observed - fitted, kg/ha) of the AF-selected, CV-hybrid and AICc-GLM scenarios at the 119 plots,
# one panel per dataset (the user's request of 2026-12-04: "residual ของทั้งสามแบบจำลอง เพื่อดู distribution (IS)").
# Reads only OBJECTIVE3_v6/tables/OBJ3_PLOT_RATIO_119.csv (fitted values of the models refitted to all plots, as in
# Figures 2-3); no model is fitted. Writes V8/SI_FIGURES/FIG_SI_RESIDUALS_IS.png and RESIDUALS_IS_SUMMARY.csv.
# Run from the package root: Rscript shared/scripts/26_residual_figure_v8.R
suppressPackageStartupMessages({ library(ggplot2) })
O3 <- 'shared/output/OBJECTIVE3_v6/'
OUT <- 'shared/output/V8/SI_FIGURES/'
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LEVELS <- c('Overfitted', 'Optimal fitted', 'Underfitted')
LABEL <- c(Overfitted = 'AF-selected', `Optimal fitted` = 'CV-hybrid', Underfitted = 'AICc-GLM')   # advisor C2 names (2026-12-09)
COL <- setNames(c('#eb6834', '#2a78d6', '#1baf7a'), LABEL)   # as 25_main_figures_v8.R

pr <- read.csv(paste0(O3, 'tables/OBJ3_PLOT_RATIO_119.csv'), stringsAsFactors = FALSE)
stopifnot(all(table(pr$period, pr$level) == 119), setequal(unique(pr$level), LEVELS))
d <- do.call(rbind, lapply(c('TUB', 'AFB'), function(r)
  data.frame(period = pr$period, response = r, level = pr$level, plot = pr$plot,
             residual = pr[[paste0('observed_', r)]] - pr[[paste0('fitted_', r)]])))
d$dataset <- factor(paste(d$period, d$response, sep = '-'), levels = c('DEC-TUB', 'JUN-TUB', 'DEC-AFB', 'JUN-AFB'))
d$scenario <- factor(LABEL[d$level], levels = LABEL)

sk <- function(x) mean((x - mean(x))^3) / sd(x)^3 * length(x)^2 / ((length(x) - 1) * (length(x) - 2))   # sample skewness, as pandas
s <- aggregate(residual ~ dataset + scenario, d, function(x) c(mean = mean(x), sd = sd(x), min = min(x), max = max(x), skew = sk(x)))
s <- cbind(s[1:2], as.data.frame(s$residual)); s <- s[order(s$dataset, s$scenario), ]
stopifnot(nrow(s) == 12, all(s$skew > 0), all(abs(s$mean[s$scenario == LABEL[['Underfitted']]]) < 1e-6))   # OLS residuals sum to zero
write.csv(s, paste0(OUT, 'RESIDUALS_IS_SUMMARY.csv'), row.names = FALSE)

set.seed(1)
p <- ggplot(d, aes(scenario, residual, colour = scenario)) +
  geom_hline(yintercept = 0, linetype = 'dashed', linewidth = 0.4, colour = 'grey40') +
  geom_jitter(width = 0.18, height = 0, size = 0.9, alpha = 0.55, stroke = 0) +
  geom_boxplot(fill = NA, outlier.shape = NA, width = 0.55, linewidth = 0.45, colour = 'grey15') +
  facet_wrap(~ dataset, scales = 'free_y', nrow = 2) +
  scale_colour_manual(values = COL, guide = 'none') +
  labs(x = NULL, y = 'In-sample residual, observed − fitted (kg/ha)') +
  theme_bw(base_size = 10, base_family = 'Times New Roman') +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = 'grey92', colour = NA), strip.text = element_text(face = 'bold'))
ggsave(paste0(OUT, 'FIG_SI_RESIDUALS_IS.png'), p, width = 6.5, height = 5.2, dpi = 300, bg = 'white')
print(s, digits = 3)
cat('written', paste0(OUT, 'FIG_SI_RESIDUALS_IS.png'), '\n')
