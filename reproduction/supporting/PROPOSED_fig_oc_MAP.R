#!/usr/bin/env Rscript
# ============================================================================
# PROPOSED_fig_oc_MAP.R  (public-data edition)
# Producer for Figure 3, the operating-characteristics figure. Added 2026-09-05 because the figure
# previously shipped with no script behind it (harness G15 / finding #24) and therefore could not be
# regenerated when the engine's numbers changed.
# Reads the deposited CSVs only; runs no simulation.
#   left   : covariate imbalance and mean cross-arm mobility leakage, normalised to simple randomisation
#   centre : bias of the naive ITT estimator vs contamination strength c, SR vs CRR
#   right  : 95% CI coverage of the same estimator vs c, SR vs CRR
# Run: CCR_OUT=supporting CCR_FIGS=figures Rscript supporting/PROPOSED_fig_oc_MAP.R
# ============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })
OUT  <- Sys.getenv("CCR_OUT", if (dir.exists("outputs")) "outputs" else "supporting")
FIGS <- Sys.getenv("CCR_FIGS", "figures"); dir.create(FIGS, showWarnings = FALSE, recursive = TRUE)
sens <- read.csv(file.path(OUT, "PROPOSED_oc_sensitivity_MAP.csv"))
dsum <- read.csv(file.path(OUT, "PROPOSED_oc_design_summary_MAP.csv"))
NOM  <- 0.95

sr <- dsum[dsum$design == "SR", ]
left <- data.frame(
  design = factor(rep(dsum$design, 2), levels = c("SR", "CR", "CRR"), labels = c("SR", "CCR", "CRR")),  # the manuscript labels covariate-constrained randomization CCR; the CSV code stays CR
  quantity = rep(c("Covariate imbalance", "Cross-arm mobility leakage"), each = nrow(dsum)),
  value = c(dsum$mean_covariate_imbalance / sr$mean_covariate_imbalance,
            dsum$mean_cross_arm_leakage  / sr$mean_cross_arm_leakage),
  raw = c(sprintf("%.3f", dsum$mean_covariate_imbalance),
          sprintf("%.2fM", dsum$mean_cross_arm_leakage / 1e6)))
p1 <- ggplot(left, aes(design, value, fill = quantity)) +
  geom_col(position = position_dodge(0.75), width = 0.68) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey30") +
  geom_text(aes(label = raw), position = position_dodge(0.75), vjust = -0.45, size = 2.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = c("Covariate imbalance" = "#4575b4", "Cross-arm mobility leakage" = "#d73027")) +
  labs(x = NULL, y = "relative to simple randomization (SR = 1)", fill = NULL,
       title = "Balance is not contamination control") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")

long <- sens %>%
  select(c, bias_SR, bias_CRR, cov_SR, cov_CRR) %>%
  pivot_longer(-c, names_to = "k", values_to = "value") %>%
  mutate(measure = ifelse(grepl("^bias", k), "bias", "coverage"),
         design  = factor(ifelse(grepl("SR$", k), "SR", "CRR"), levels = c("SR", "CRR")))
p2 <- ggplot(filter(long, measure == "bias"), aes(c, value, colour = design)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
  scale_colour_manual(values = c(SR = "#999999", CRR = "#1b9e77")) +
  labs(x = "contamination strength c", y = expression(paste("bias of naive ITT ", hat(delta))),
       colour = NULL, title = "Bias") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
p3 <- ggplot(filter(long, measure == "coverage"), aes(c, value, colour = design)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
  geom_hline(yintercept = NOM, linetype = "dashed", colour = "grey30") +
  scale_colour_manual(values = c(SR = "#999999", CRR = "#1b9e77")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "contamination strength c", y = "95% CI coverage", colour = NULL,
       title = "Coverage (dashed = nominal 0.95)") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")

g <- tryCatch({
  if (requireNamespace("patchwork", quietly = TRUE)) { library(patchwork); p1 | p2 | p3 } else NULL
}, error = function(e) NULL)
if (is.null(g)) {
  png(file.path(FIGS, "oc_balance_contamination_MAP.png"), width = 3300, height = 1150, res = 300)
  gridExtra_ok <- requireNamespace("gridExtra", quietly = TRUE)
  if (gridExtra_ok) gridExtra::grid.arrange(p1, p2, p3, ncol = 3) else { dev.off(); stop("patchwork or gridExtra is required for the three-panel Figure 3") }
  dev.off()
} else {
  ggsave(file.path(FIGS, "oc_balance_contamination_MAP.png"), g, width = 11, height = 3.9, dpi = 300)
}
cat("wrote", file.path(FIGS, "oc_balance_contamination_MAP.png"), "\n")
print(left, row.names = FALSE)
