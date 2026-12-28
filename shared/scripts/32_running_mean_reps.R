# 32_running_mean_reps.R  RM-2 (2026-12-28): RM-1 + viridis colours (the user)
# Running pooled nested CV-RMSEP against the number of outer repetitions (1-100), from saved Module B outputs only (no refit).
# Pooled RMSEP after k reps = sqrt(mean(MSEP_1..k)); 95% band = +-1.96 SE by the delta method, SE = SD(MSEP)/sqrt(k)/(2 RMSEP).
# Usage: Rscript 32_running_mean_reps.R [--v=<results root>]
suppressMessages(library(ggplot2))
a <- commandArgs(TRUE); V <- sub('^--v=', '', grep('^--v=', a, value = TRUE))
if (!length(V)) V <- '.'
OUT <- file.path(V, 'shared/output/CHECKS'); dir.create(OUT, FALSE, TRUE)
DS <- c('DEC_TUB', 'JUN_TUB', 'DEC_AFB', 'JUN_AFB')
NAMES <- c(M1 = 'GLM-TOPO', M2 = 'GLM-TOP-RANKED', M3 = 'GLM-TOPO + CART', M4 = 'GLM-TOPO + RF')
r <- do.call(rbind, lapply(DS, function(d) {
  b <- file.path(V, d, 'output/MODULE_B_NESTED_CV')
  s <- read.csv(file.path(b, 'NESTED_CV_STATISTICS_BY_REPETITION.csv'))
  p <- read.csv(file.path(b, 'NESTED_CV_MODEL_STATISTICS.csv'))
  do.call(rbind, lapply(split(s, s$model_id), function(z) {
    z <- z[order(z$outer_repetition), ]; k <- seq_len(nrow(z))
    stopifnot(identical(z$outer_repetition, k), nrow(z) == 100)
    m <- cumsum(z$MSEP) / k; rm <- sqrt(m)
    sdm <- sapply(k, function(i) if (i > 1) sd(z$MSEP[1:i]) else NA)
    se <- sdm / sqrt(k) / (2 * rm)
    fin <- p$CV_RMSEP[p$model_id == z$model_id[1]]
    stopifnot(abs(rm[100] - fin) < 1e-6)  # equals the reported pooled RMSEP
    data.frame(dataset = sub('_', '-', d), model_id = z$model_id[1], reps = k, RMSEP = rm, SE = se,
               dev_pct = 100 * (rm / fin - 1), ci_halfwidth_pct = 100 * 1.96 * se / rm)
  }))
}))
r$dataset <- factor(r$dataset, sub('_', '-', DS)); r$model <- factor(NAMES[r$model_id], NAMES)
write.csv(r, file.path(OUT, 'RUNNING_RMSEP_BY_REPS.csv'), row.names = FALSE)
summ <- subset(r, reps %in% c(10, 30, 50, 100), c(dataset, model_id, reps, RMSEP, dev_pct, ci_halfwidth_pct))
write.csv(summ, file.path(OUT, 'RUNNING_RMSEP_SUMMARY.csv'), row.names = FALSE)
g <- ggplot(r, aes(reps, RMSEP, colour = model, fill = model)) +
  geom_ribbon(aes(ymin = RMSEP - 1.96 * SE, ymax = RMSEP + 1.96 * SE), alpha = 0.15, colour = NA, na.rm = TRUE) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 50, linetype = 'dashed', colour = 'gray45', linewidth = 0.4) +
  facet_wrap(~dataset, scales = 'free_y', nrow = 2) +
  scale_colour_viridis_d(end = 0.85, name = NULL, aesthetics = c('colour', 'fill')) +
  scale_x_continuous(breaks = c(1, 25, 50, 75, 100), expand = c(0.01, 0)) +
  labs(x = 'Number of outer repetitions', y = 'Pooled nested CV-RMSEP (kg/ha)') +
  theme_bw(base_family = 'Times New Roman', base_size = 10) +
  theme(legend.position = 'bottom', panel.grid.minor = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = 'bold'))
ggsave(file.path(OUT, 'FIG_RUNNING_RMSEP_BY_REPS.png'), g, width = 7, height = 5.6, dpi = 300)
print(summ, row.names = FALSE, digits = 4)
