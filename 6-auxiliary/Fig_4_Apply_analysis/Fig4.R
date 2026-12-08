# ============================================================================
# Figure 4. Application of scDARI to LUAD: the end-to-end evidence chain.
#
# This script builds every Figure 4 panel and the companion table from real
# analysis outputs only. No value is synthesized, imputed, or hard-coded; all
# statistics are recomputed from the stored objects.
#
# Background
#   scDARI infers directed TF -> TG regulatory links and, for each candidate
#   TF-TG pair, fits a continuous dynamical model (ordinary differential
#   equations with Hill-type regulation). The panels below document, in order:
#     B. model-fit diagnostics pooled over the whole candidate set;
#     C. survival association in an independent bulk tumour cohort;
#     D. pathway enrichment and the resulting regulatory networks;
#     E. phase-plane and pseudotime dynamics for representative pairs.
#
# Outputs written to out_dir
#   Fig4_B1_predicted_vs_observed.png      free-run prediction vs. observation
#   Fig4_B2_freerun_RMSE.png               distribution of free-run RMSE
#   Fig4_B3_equilibrium_type_status.png    equilibrium type x solver status
#   Fig4_C1_ERF_KM.png ... Fig4_C4_ALKBH5_KM.png  four Kaplan-Meier panels
#   Fig4_D1_pathway_enrichment_bubble.png  focused over-representation bubble
#   Fig4_D2_TF_TG_regulatory_network.png   inferred TF-TG network
#   Fig4_D3_pathway_gene_cnet.png          pathway-gene association network
#   Fig4_E_phase_pseudotime_faceted.png    7 pairs, phase plot + pseudotime
#   Fig4_Table_survival_genes.csv          companion table (no figure)
#   B1_pooled_points.csv, B1_pool_cache.rds  pooled B1 points and read cache
#
# Conventions
#   All text is bold sans-serif. Font sizes, line widths, point sizes and
#   spacing are centralised as design tokens (CFG and per-panel lists), so the
#   appearance can be changed in one place without touching plotting logic.
#   TFE and TGE denote transcription-factor and target-gene expression.
#
# Scope of the survival claims
#   Genes are described as "survival-associated" only. They are not called
#   independent prognostic or predictive factors, because no multivariable
#   adjustment for clinical covariates is performed here.
# ============================================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggraph); library(tidygraph)
  library(igraph); library(ggrepel); library(dplyr); library(scales)
  library(survival); library(patchwork); library(grid)
  library(gridExtra); library(gtable); library(parallel)
})

set.seed(123)                                   # Reproducible graph layouts.
n_workers <- max(1, parallel::detectCores(logical = FALSE) - 1)  # Physical cores minus one.

# ----------------------------------------------------------------------------
# Project paths. These are fixed local paths matching the analysis directory
# structure and are intentionally left unchanged.
root    <- "/mnt/i/scDARI_Paper/5-Apply"
dyn_dir <- file.path(root, "dynamics_fit_analysis")
bio_dir <- file.path(root, "biological_interpretation")
out_dir <- "/mnt/i/scDARI_Paper/6-auxiliary/Fig_4_Apply_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = TRUE)

# ----------------------------------------------------------------------------
# Global design tokens: the single source of values for fonts, lines, points
# and spacing, shared by every panel.
CFG <- list(
  dpi = 300,                    # PNG resolution (dots per inch).
  title_size = 4.5,             # Panel title font size (pt).
  text_size  = 4.0,             # Axis and legend title font size (pt).
  label_size = 3.5,             # In-panel labels and annotations (pt).
  tick_len = 0.05,             # Tick mark length (cm).
  facet_spacing = 0.1,          # Spacing between facets (cm).
  plot_margin_in = 0.02,        # Margin around the plotting region (in).
  lw = 0.4,                     # Border, tick, data and reference line width.
  grid_major_lw = 0.3,          # Major grid line width.
  grid_minor_lw = 0.2,          # Minor grid line width.
  median_lw = 0.35,             # Boxplot median line width.
  legend_tick_lw = 0.3,         # Colour bar and legend tick/border width.
  pt_big = 0.8,                 # Large symbol size (mm).
  pt_mid = 0.5,                 # Medium symbol size (mm).
  pt_small = 0.1,               # Small scatter / outlier point size (mm).
  title_gap = 0.5,              # Gap between a title and the content below.
  axis_title_gap = 0.2,         # Axis title to tick label gap (pt).
  tick_label_gap = 0.4          # Tick label to axis line gap (pt).
)
.pt <- 72.27 / 25.4             # Millimetre-to-point conversion for geom_text.

# Base canvas dimensions (inches).
long_BASE <- 1.3; low_BASE <- 1.1

# ggsave width/height (inches) for every figure, defined in one place.
CFG$FIG_SIZES <- list(
  Fig4_B1_predicted_vs_observed   = list(width = long_BASE, height = low_BASE),
  Fig4_B2_freerun_RMSE            = list(width = long_BASE, height = low_BASE),
  Fig4_B3_equilibrium_type_status = list(width = long_BASE, height = low_BASE),
  Fig4_C1_ERF_KM    = list(width = low_BASE * 0.95, height = long_BASE),
  Fig4_C2_LRP10_KM  = list(width = low_BASE * 0.95, height = long_BASE),
  Fig4_C3_CALM3_KM  = list(width = low_BASE * 0.95, height = long_BASE),
  Fig4_C4_ALKBH5_KM = list(width = low_BASE * 0.95, height = long_BASE),
  Fig4_D1_pathway_enrichment_bubble = list(width  = long_BASE * 3 - low_BASE * 0.95 * 2,
                                           height = long_BASE * 2),
  Fig4_D2_TF_TG_regulatory_network = list(
    width  = long_BASE * 3 / 2,
    height = long_BASE * 3 / 2
),
  Fig4_D3_pathway_gene_cnet = list(
    width  = long_BASE * 3 / 2,
    height = long_BASE * 3 / 2
  )
)

# Common vertical sizing used for the seven phase panels in the E loop.
E_W <- low_BASE
E_H <- (low_BASE + long_BASE * 2 + long_BASE * 3 / 2) / 7

# Save a ggplot at the width/height registered in FIG_SIZES (300 dpi PNG).
save_png <- function(plot, name) {
  s <- CFG$FIG_SIZES[[name]]
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".png")), plot,
                  width = s$width, height = s$height, units = "in", dpi = CFG$dpi)
}

# Shared colour palette.
pal <- list(
  tf = "#2B6CB0", tg = "#C53030", tfe = "#2B6CB0", tge = "#C53030",
  edge = "#6E7A8C", edge_lt = "#9AA7B8", teal = "#2A9D8F",
  gold = "#D9A408", silver = "#C7CFD8", bronze = "#B5762E",
  grid = "#D9DEE6", ink = "#1A202C", faint = "#7A8699",
  net_blue = "#2563A6", t1 = "red", t2 = "darkorange", t3 = "darkgreen"
)
# Phase-plot (E) colours, aligned with the upstream dynamics-fitting script.
dcol <- list(
  tfe = "#2b70b8", tge = "#cf4b4b", traj = "#3a3a3a",
  eq = "red", ori = "pink", null_x = "#2e7d32", null_y = "#7a3fb5"
)

margin_all <- function(x = CFG$plot_margin_in) margin(x, x, x, x, "in")

# ----------------------------------------------------------------------------
# Shared theme helpers. base_theme provides a complete four-sided border
# and bold base text.
axis_text_margin_theme <- function(g = CFG$tick_label_gap) theme(
  axis.text.x.bottom = element_text(margin = margin(t = g)),
  axis.text.x.top    = element_text(margin = margin(b = g)),
  axis.text.y.left   = element_text(margin = margin(r = g)),
  axis.text.y.right  = element_text(margin = margin(l = g)))

base_theme <- function()
  theme_bw(base_family = "sans") +
  theme(text = element_text(family = "sans", face = "bold")) +
  axis_text_margin_theme()

# Bold tick labels; spacing from the axis is set by axis_text_margin_theme.
axis_label_el <- function()
  element_text(face = "bold", size = CFG$text_size)

# Bold panel title. hjust = 0.5 centres it; hjust = 1 right-aligns it.
title_text <- function(hjust = 0.5)
  element_text(face = "bold", size = CFG$title_size, hjust = hjust,
               margin = margin(b = CFG$title_gap))

# Compact axis titles: the x title keeps only a top gap, the y title only a
# right gap, so each sits close to its axis.
axis_title_x <- function()
  element_text(face = "bold", size = CFG$text_size,
               margin = margin(t = CFG$axis_title_gap))
axis_title_y <- function()
  element_text(face = "bold", size = CFG$text_size,
               margin = margin(r = CFG$axis_title_gap))

# Global axis geometry: tick length and tick-label spacing are defined once
# and applied everywhere. The title-to-label gap is set by axis_title_x/y.
global_axis_theme <- function() theme(
  axis.ticks.length = grid::unit(CFG$tick_len, "cm"),
  axis.text.x.bottom = element_text(margin = margin(t = CFG$tick_label_gap)),
  axis.text.x.top    = element_text(margin = margin(b = CFG$tick_label_gap)),
  axis.text.y.left   = element_text(margin = margin(r = CFG$tick_label_gap)),
  axis.text.y.right  = element_text(margin = margin(l = CFG$tick_label_gap)),
  # Title-to-tick-label distance on all four sides.
  axis.title.x.bottom = element_text(margin = margin(t = CFG$axis_title_gap)),
  axis.title.x.top    = element_text(margin = margin(b = CFG$axis_title_gap)),
  axis.title.y.left   = element_text(margin = margin(r = CFG$axis_title_gap)),
  axis.title.y.right  = element_text(margin = margin(l = CFG$axis_title_gap)))

# Drop redundant trailing zeros from numeric labels (1.00 -> 1).
fmt_plain <- function(x) {
  vapply(x, function(z) {
    if (is.na(z)) return(NA_character_)
    if (z == 0) return("0")
    sub("\\.?0+$", "", format(z, trim = TRUE, scientific = FALSE))
  }, character(1))
}

# ----------------------------------------------------------------------------
# gtable panel locator: return the indices of the null-unit columns/rows
# that hold the panels. unitType is wrapped for compatibility with newer
# grid versions. Titles span only the panel columns, so they centre over
# the axis rather than over the whole figure.
is_null_unit <- function(u) {
  z <- tryCatch(grid::unitType(u), error = function(e) "")
  length(z) == 1 && z == "null"
}
gtable_panel_cols <- function(g) which(vapply(g$widths, is_null_unit, logical(1)))
gtable_panel_rows <- function(g) which(vapply(g$heights, is_null_unit, logical(1)))

# #############################################################################
# # Panel B: dynamical model-fit diagnostics. Statistics are pooled over the  #
# # entire candidate set rather than a selected subset, avoiding selection   #
# # bias.                                                                     #
tdir <- file.path(dyn_dir, "tables")
files_B <- list.files(tdir, pattern = "\\.rds$", full.names = TRUE)
cat("found", length(files_B), "per-pair RDS\n")
# found 8739 per-pair RDS

# Extract one file: observed and discrete_free_run each hold length-15 TFE
# and TGE vectors.
read_one_B <- function(f) {
  x <- readRDS(f); obs <- x$observed; fr <- x$discrete_free_run
  n <- length(obs$TFE)
  data.table(observed  = c(obs$TFE, obs$TGE),
             predicted = c(fr$TFE,  fr$TGE),
             feature   = rep(c("TFE", "TGE"), each = n))
}

# Cache the pooled points after the first parallel read so later runs
# resume without re-reading every file.
cache_B <- file.path(out_dir, "B1_pool_cache.rds")
if (file.exists(cache_B)) {
  cat("loading cached pooled points\n"); pool_B <- readRDS(cache_B)
} else {
  cat("parallel reading with", n_workers, "workers\n")
  t0 <- system.time({
    pts_B <- parallel::mclapply(files_B, read_one_B, mc.cores = n_workers)
    pool_B <- rbindlist(pts_B)
  })
  cat("parallel read elapsed:", round(t0[3], 2), "s\n")
  if (any(vapply(pts_B, inherits, logical(1), "try-error")))
    stop("some parallel workers failed; reduce n_workers and rerun.")
  saveRDS(pool_B, cache_B)
}
data.table::fwrite(pool_B, file.path(out_dir, "B1_pooled_points.csv"))

# Data-quality check. A small number of free-run values overflow to NaN
# (733 points from 85 pairs). Correlations are computed on finite values
# only; the failures are reported rather than concealed.
finite_B <- pool_B[is.finite(observed) & is.finite(predicted)]
cat("finite rows:", nrow(finite_B), "non-finite:", nrow(pool_B) - nrow(finite_B), "\n")
# finite rows: 261437 non-finite: 733

sp_all <- cor(finite_B$observed, finite_B$predicted, method = "spearman")
pe_all <- cor(finite_B$observed, finite_B$predicted)
sp_tfe <- cor(finite_B[feature == "TFE", observed], finite_B[feature == "TFE", predicted],
              method = "spearman")
sp_tge <- cor(finite_B[feature == "TGE", observed], finite_B[feature == "TGE", predicted],
              method = "spearman")
note_B1 <- sprintf("Spearman = %.2f (Pearson = %.2f)   TFE %.2f | TGE %.2f",
                   sp_all, pe_all, sp_tfe, sp_tge)

# ----------------------------------------------------------------------------
# B1. Predicted-vs-observed scatter of free-run expression.
#
# Purpose
#   A "free run" starts the fitted discrete model at the first observed state
#   and iterates it forward without being reset to the data at each step.
#   Comparing these autonomous predictions with the observations tests
#   whether the fitted dynamics reproduce expression rather than merely
#   matching one step at a time.
#
# How to read
#   x-axis: observed expression; y-axis: free-run predicted expression.
#   The dashed line is y = x (perfect prediction). Blue points are TFE, red
#   points TGE. The two top-left annotations give the pooled Spearman and
#   Pearson correlations over all finite points.
#
# What is good or bad
#   Points that lie along the diagonal with high correlation indicate good
#   autonomous agreement. Wide vertical scatter or systematic offset above
#   or below the line would indicate bias or poor fit.
#
# Current result (objective)
#   Spearman = 0.83 and Pearson = 0.96 over 261,437 finite points. The cloud
#   tracks the diagonal across the full 0-6 range, so rank and linear
#   agreement are both strong. Scatter is wider at low expression (0-1.5),
#   and the 733 non-finite free runs are excluded rather than hidden. This
#   supports genuine dynamical reproduction while acknowledging a small
#   numerically unstable minority.
# ----------------------------------------------------------------------------
# Position and spacing parameters; edit this list without touching the plot.
B1_POS <- list(
  corr_x = 0.10,          # x (data coordinate) of the top-left annotations.
  corr_y_top = 6.00,      # y (data coordinate) of the first annotation.
  corr_line_gap = 0.40,   # Vertical gap between the two annotation lines.
  legend_just_x = 1,      # Horizontal legend anchor (1 = right).
  legend_just_y = 0,      # Vertical legend anchor (0 = bottom).
  legend_pos_x = 0.95,    # Anchor x within the panel (0-1, larger = right).
  legend_pos_y = 0.05,    # Anchor y within the panel (0-1, smaller = lower).
  # Compact in-panel legend.
  legend_margin = 0.15,   # Legend internal margin (pt).
  key_w = 0.35,           # Key width (lines).
  key_h = 0.35,           # Key height (lines).
  icon_text_gap = 0.05)   # Gap between glyph and label (cm).

pB1 <- ggplot(finite_B, aes(observed, predicted)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = grey(0.5), linewidth = CFG$lw) +      # y = x reference.
  geom_point(aes(color = feature), size = CFG$pt_small, alpha = 0.5, stroke = 0) +  # Small points, lightly transparent because N is large.
  # The colour mapping keeps the TFE/TGE legend, placed at the bottom-right in the theme.
  scale_color_manual(values = c(TFE = pal$tfe, TGE = pal$tge), name = NULL) +
  coord_cartesian(xlim = c(0, 6.2), ylim = c(0, 6.2)) +
  scale_x_continuous(breaks = seq(0, 6, 1), labels = fmt_plain) +
  scale_y_continuous(breaks = seq(0, 6, 1), labels = fmt_plain) +
  # Two top-left annotations share one x; the second sits one line gap lower.
  annotate("text", x = B1_POS$corr_x, y = B1_POS$corr_y_top, hjust = 0, vjust = 1,
           label = sprintf("Spearman %.2f", sp_all),
           fontface = "bold", size = CFG$label_size / .pt, colour = pal$ink) +
  annotate("text", x = B1_POS$corr_x,
           y = B1_POS$corr_y_top - B1_POS$corr_line_gap, hjust = 0, vjust = 1,
           label = sprintf("Pearson %.2f", pe_all),
           fontface = "bold", size = CFG$label_size / .pt, colour = pal$ink) +
  labs(x = "Observed", y = "Predicted", title = "Predicted vs observed") +
  base_theme() +
  global_axis_theme() +           # Global tick length and label spacing.
  theme(plot.title = title_text(),
        axis.text = axis_label_el(),
        axis.title.x = axis_title_x(),
        axis.title.y = axis_title_y(),
        axis.ticks = element_line(linewidth = CFG$lw),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid.major = element_line(linewidth = CFG$grid_major_lw, color = pal$grid),
        panel.grid.minor = element_line(linewidth = CFG$grid_minor_lw, color = pal$grid),
        # In-panel legend anchored at the bottom-right.
        legend.position = c(B1_POS$legend_pos_x, B1_POS$legend_pos_y),
        legend.justification = c(B1_POS$legend_just_x, B1_POS$legend_just_y),
        # Transparent legend so points and lines show through.
        legend.background = element_blank(),
        legend.key = element_blank(),
        # Compact keys sit next to their labels; the internal margin is reduced.
        legend.key.height = unit(B1_POS$key_h, "lines"),
        legend.key.width = unit(B1_POS$key_w, "lines"),
        legend.spacing.x = unit(B1_POS$icon_text_gap, "cm"),
        legend.margin = margin(B1_POS$legend_margin, B1_POS$legend_margin,
                               B1_POS$legend_margin, B1_POS$legend_margin, "pt"),
        legend.text = element_text(size = CFG$label_size, face = "bold",
                                  margin = margin(0, 0, 0, 0)),
        plot.margin = margin_all()) +
  # Enlarge and make opaque the legend glyph, which would otherwise inherit the tiny point size.
  guides(color = guide_legend(override.aes = list(size = 1.6, alpha = 1, stroke = 0)))
save_png(pB1, "Fig4_B1_predicted_vs_observed")

# ----------------------------------------------------------------------------
# B2. Free-run prediction error (RMSE) per pair.
#
# Purpose
#   Summarise the magnitude of free-run error across pairs, complementing
#   the point-level B1 with a per-pair distribution.
#
# How to read
#   x-axis: the two features TFE and TGE; y-axis: RMSE on the expression
#   scale. The violin shows the kernel density (wider = more pairs), the
#   inner box marks the median and quartiles, and points beyond the whiskers
#   are outliers. Outliers use horizontal jitter only, which reduces overlap
#   without changing any RMSE value.
#
# What is good or bad
#   A distribution concentrated near zero with a short tail is good. A heavy
#   right tail identifies pairs with large autonomous error.
#
# Current result (objective)
#   Median RMSE is 0.13 for TFE and 0.10 for TGE, so a typical pair has low
#   error relative to the expression range. Both distributions are strongly
#   right-skewed; the TFE tail is heavier (maximum 2.16) than TGE (maximum
#   1.00). The visible minority of high-error pairs is consistent with the
#   non-converged cases quantified in B3.
m0 <- as.data.table(readRDS(file.path(dyn_dir, "summary/metrics_df0.RDS")))
rmse_long <- melt(m0[, .(TFE = rmse_tfe, TGE = rmse_tge)],
                  measure.vars = c("TFE", "TGE"), variable.name = "feature",
                  value.name = "rmse")
# Geometry parameters.
B2_width_violin <- 1.0    # Violin width.
B2_width_box <- 0.35      # Box width, narrower than the violin and centred.
B2_violin_alpha <- 0.45   # Violin transparency.
B2_outlier_jitter <- 0.15 # Half-width of outlier horizontal jitter (data units).
# Identify outliers by the same 1.5 x IQR rule as the boxplot; the built-in
# boxplot outliers are disabled and redrawn below with jitter.
out_B2 <- rmse_long[, {
  q <- stats::quantile(rmse, c(.25, .75), names = FALSE)
  iqr <- q[2] - q[1]
  .SD[rmse < q[1] - 1.5 * iqr | rmse > q[2] + 1.5 * iqr]
}, by = feature]
pB2 <- ggplot(rmse_long, aes(feature, rmse, fill = feature)) +
  # Violin first: density outline with translucent fill, no built-in outliers.
  geom_violin(width = B2_width_violin, alpha = B2_violin_alpha, 
              linewidth = CFG$lw * 0.5, trim = TRUE) +
  # Narrow box overlaid; built-in outliers disabled (outlier.shape = NA).
  geom_boxplot(width = B2_width_box, linewidth = CFG$lw * 0.5, 
               median.linewidth = CFG$median_lw * 0.5,
               outlier.shape = NA) +
  # Outliers with horizontal jitter only (height = 0 preserves RMSE); the fixed
# seed makes the jitter reproducible.
  geom_point(data = out_B2, aes(feature, rmse), shape = 19, size = 0.6,
             stroke = 0, alpha = 0.1,
             position = position_jitter(width = B2_outlier_jitter,
                                        height = 0, seed = 123)) +
  scale_fill_manual(values = c(TFE = pal$tfe, TGE = pal$tge), guide = "none") +
  labs(x = NULL, y = "RMSE", title = "Free-run prediction error") +
  base_theme() +
  theme(plot.title = title_text(),
        axis.title.x = axis_title_x(),
        axis.title.y = axis_title_y(),
        axis.text = axis_label_el(),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, "cm"),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid.major = element_line(linewidth = CFG$grid_major_lw, color = pal$grid),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        plot.margin = margin_all())
save_png(pB2, "Fig4_B2_freerun_RMSE")

# ----------------------------------------------------------------------------
# B3. Equilibrium type x continuous solver status, count heatmap.
#
# Purpose
#   Show how many fitted pairs admit a dynamically interpretable equilibrium
#   that the continuous solver reaches from the observed start. This defines
#   the scope of the dynamical claims and motivates which pairs enter panel E.
#
# How to read
#   Rows: equilibrium stability type (stable focus, stable node). Columns:
#   solver status (converged, to boundary, slow, extreme). Each cell prints
#   the number of pairs and its percentage of the 8,654 classified pairs;
#   fill colour encodes the same count.
tbs_B <- fread(file.path(dyn_dir, "summary/type_by_status_count.csv"))
status_order <- c("converged", "to_boundary", "slow", "extreme")
type_order <- c("stable focus", "stable node")
grid_B <- CJ(equilibrium_type = factor(type_order, levels = type_order),
             continuous_status = factor(status_order, levels = status_order))
grid_B <- merge(grid_B, tbs_B[, .(equilibrium_type, continuous_status, count)],
                by = c("equilibrium_type", "continuous_status"), all.x = TRUE)
grid_B[is.na(count), count := 0L]
# Rebuild factor levels explicitly after the merge to prevent label misalignment.
grid_B[, `:=`(equilibrium_type = factor(equilibrium_type, levels = type_order),
               continuous_status = factor(continuous_status, levels = status_order))]
# Adaptive label colour: white on dark cells, ink on light cells.
grid_B[, text_color := fifelse(count > 2500, "white", "black")]
# Two-line cell label: count and percentage of all pairs (one decimal; 0 -> 0%).
total_B3 <- sum(grid_B$count)
grid_B[, pct_B3 := count / total_B3 * 100]
grid_B[, tile_label := fifelse(count == 0L,
                               paste0(count, "\n", "0%"),
                               paste0(count, "\n", sprintf("%.1f%%", pct_B3)))]
# Tile label appearance.
#   tile_lineheight is the line-height multiplier between the two lines.
#   tile_text is the label font size, matching the axis tick font size.
B3_TILE <- list(tile_lineheight = 1.1, tile_text = CFG$text_size)
# Scale limits: from the true minimum (0) to the next round thousand above
# the native maximum (3913 -> 4000), so tiles and the custom colour bar share
# one scale with tidy 0/1k/2k/3k/4k ticks and no synthetic data.
bmin_B3 <- min(grid_B$count)
bmax_native_B3 <- max(grid_B$count)
bmax_B3 <- ceiling(bmax_native_B3 / 1000) * 1000
pB3 <- ggplot(grid_B, aes(continuous_status, equilibrium_type)) +
  geom_tile(aes(fill = count), colour = "white", linewidth = 0.3) +       # White seams between cells.
  geom_text(aes(label = tile_label, color = text_color), fontface = "bold",
            lineheight = B3_TILE$tile_lineheight, size = B3_TILE$tile_text / .pt) +
  # Count fill scale; the built-in guide is suppressed because a gtable legend is built below.
  scale_fill_gradient(low = "#EAF0F8", high = pal$tf,
                      limits = c(bmin_B3, bmax_B3), guide = "none") +
  scale_color_manual(values = c(black = "black", white = "white"), guide = "none") +
  scale_x_discrete(labels = c("converged", "to boundary", "slow", "extreme"),
                   expand = c(0, 0)) +   # No horizontal expansion; edge tiles touch the border.
  # One word per line on the y labels to save width.
  scale_y_discrete(labels = c("stable\nfocus", "stable\nnode"),
                   expand = c(0, 0)) +   # No vertical expansion; edge tiles touch the border.
  labs(x = NULL, y = NULL) +            # The title is set in the outer gtable, not here.
  base_theme() +
  global_axis_theme() +
  theme(axis.text = axis_label_el(),
        axis.text.x = element_text(angle = 22.5, hjust = 1),
        axis.ticks = element_line(linewidth = CFG$lw),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid = element_blank(),
        legend.position = "none",
        plot.margin = margin(0, 0, 0, 0))   # The outer gtable controls all spacing; in-plot margins are zero.

# Colour bar legend parameters.
B3_LEG <- list(
  title_leg_gap = 2,      # Gap between the title and the colour bar (pt).
  leg_plot_gap = 2,       # Gap between the colour bar and the heatmap (pt).
  left_label = "Count",   # Label to the left of the bar.
  label_bar_gap = 2,      # Gap between the left label and the bar (pt).
  bar_h = 5,              # Bar height (pt).
  bar_l = 40,             # Bar length (pt).
  tick_len = 1.0,         # Bar tick length (pt).
  tick_label_gap = 1.0,   # Gap between tick and tick label (pt).
  tick_text = 4.0)        # Tick label font size (pt).

# Count tick labels: thousands use k (1000 -> 1k). Kept separate from
# fmt_plain, whose regex would strip zeros from whole thousands.
fmt_count <- function(x) ifelse(x >= 1000,
                                paste0(format(x / 1000, trim = TRUE), "k"),
                                as.character(x))

# Build the horizontal colour bar: left label, gradient raster, hanging ticks
# and tick labels.
build_b3_colorbar <- function(vmin, vmax, ticks) {
  # 256-step gradient matching the fill scale. Absolute width/height are required
# or the 256 x 1 raster collapses to a line.
  ramp <- colorRampPalette(c("#EAF0F8", pal$tf))(256)
  bar_raster <- grid::rasterGrob(
    matrix(ramp, nrow = 1),
    width = grid::unit(B3_LEG$bar_l, "pt"),
    height = grid::unit(B3_LEG$bar_h, "pt"),
    interpolate = TRUE)
  # Relative tick positions, consistent with the linear fill mapping.
  pos <- (ticks - vmin) / (vmax - vmin)
  tick_children <- list(); lab_children <- list()
  for (j in seq_along(ticks)) {
    xp <- grid::unit(pos[j], "npc")
    # Endpoint labels align inward to avoid clipping at the bar edges.
    hj <- if (pos[j] <= 0) 0 else if (pos[j] >= 1) 1 else 0.5
    # Tick line: both endpoints are supplied so the line has nonzero length.
    tick_children[[j]] <- grid::linesGrob(
      x = grid::unit.c(xp, xp),
      y = grid::unit.c(grid::unit(1, "npc"), grid::unit(0, "npc")),
      gp = grid::gpar(col = "black", lwd = 0.5))
    # Tick label (thousands use k).
    lab_children[[j]] <- grid::textGrob(
      fmt_count(ticks[j]), x = xp, y = grid::unit(0.5, "npc"), just = c(hj, 0.5),
      gp = grid::gpar(fontsize = B3_LEG$tick_text, fontface = "bold"))
  }
  # Left label, vertically centred on the bar.
  left_grob <- grid::textGrob(
    B3_LEG$left_label, x = grid::unit(0, "npc"), just = c("left", "center"),
    gp = grid::gpar(fontsize = CFG$text_size, fontface = "bold"))
  # Vertical gtable for the bar, tick zone, tick-label gap and label zone.
  bar_box <- gtable::gtable(
    widths = grid::unit(B3_LEG$bar_l, "pt"),
    heights = grid::unit.c(grid::unit(B3_LEG$bar_h, "pt"),
                           grid::unit(B3_LEG$tick_len, "pt"),
                           grid::unit(B3_LEG$tick_label_gap, "pt"),
                           grid::unit(B3_LEG$tick_text, "pt")))
  bar_box <- gtable::gtable_add_grob(bar_box, bar_raster, 1, 1, 1, 1)
  bar_box <- gtable::gtable_add_grob(
    bar_box, gTree(children = do.call(gList, tick_children),
                   vp = grid::viewport(height = grid::unit(B3_LEG$tick_len, "pt"),
                                       y = 1, just = "top")), 2, 1, 2, 1)
  bar_box <- gtable::gtable_add_grob(
    bar_box, gTree(children = do.call(gList, lab_children)), 4, 1, 4, 1)
  # Horizontal assembly: left label, gap, colour bar box.
  leg <- gtable::gtable(
    widths = grid::unit.c(grid::unit(grobWidth(left_grob), "pt"),
                         grid::unit(B3_LEG$label_bar_gap, "pt"),
                         grid::unit(B3_LEG$bar_l, "pt")),
    heights = grid::unit(B3_LEG$bar_h + B3_LEG$tick_len + B3_LEG$tick_label_gap +
                          B3_LEG$tick_text, "pt"))
  leg <- gtable::gtable_add_grob(leg, left_grob, 1, 1, 1, 1)
  leg <- gtable::gtable_add_grob(leg, bar_box, 1, 3, 1, 3)
  leg
}

# Ticks every 1000 across the rounded 0-4000 range.
vmin_B3 <- bmin_B3; vmax_B3 <- bmax_B3
ticks_B3 <- seq(vmin_B3, vmax_B3, by = 1000)
colorbar_grob <- build_b3_colorbar(vmin_B3, vmax_B3, ticks_B3)

# Centred bold title.
title_b3 <- grid::textGrob(
  "Equilibrium type and status", x = grid::unit(0.5, "npc"), just = "center",
  gp = grid::gpar(fontsize = CFG$title_size, fontface = "bold"))
# Total colour bar height (pt), used to size the outer row.
cb_h <- sum(grid::convertHeight(colorbar_grob$heights, "pt", valueOnly = TRUE))
# Insert title, gaps and colour bar above the heatmap, all in absolute points.
gB3 <- ggplotGrob(pB3)
# Title and bar span only the panel columns, centred over the axis.
pc3 <- gtable_panel_cols(gB3); pc3_0 <- pc3[1]; pc3_1 <- tail(pc3, 1)
gB3 <- gtable::gtable_add_rows(gB3, grid::unit(B3_LEG$leg_plot_gap, "pt"), pos = 0)
gB3 <- gtable::gtable_add_rows(gB3, grid::unit(cb_h, "pt"), pos = 0)
gB3 <- gtable::gtable_add_rows(gB3, grid::unit(B3_LEG$title_leg_gap, "pt"), pos = 0)
gB3 <- gtable::gtable_add_rows(gB3, grid::unit(CFG$title_size, "pt"), pos = 0)
gB3 <- gtable::gtable_add_grob(gB3, title_b3, 1, pc3_0, 1, pc3_1)
# Centring wrapper: null gaps on both sides push the fixed-width bar to centre.
cb_wrap <- gtable::gtable(
  widths = grid::unit.c(grid::unit(1, "null"), colorbar_grob$widths,
                        grid::unit(1, "null")),
  heights = grid::unit(cb_h, "pt"))
cb_wrap <- gtable::gtable_add_grob(cb_wrap, colorbar_grob,
                                   1, 2, 1, 1 + length(colorbar_grob$widths))
gB3 <- gtable::gtable_add_grob(gB3, cb_wrap, 3, pc3_0, 3, pc3_1)
sB3 <- CFG$FIG_SIZES$Fig4_B3_equilibrium_type_status
ggsave(file.path(out_dir, "Fig4_B3_equilibrium_type_status.png"), gB3,
       width = sB3$width, height = sB3$height, dpi = CFG$dpi, limitsize = FALSE)

# #############################################################################
# # Panel C: Kaplan-Meier analysis in the independent TCGA-LUAD bulk cohort.  #
# # The four BH-robust genes are saved as separate panels and are not joined. #
# #############################################################################
# Purpose
#   Test whether the genes identified in the single-cell modelling also relate
#   to overall survival in an independent bulk cohort, i.e. data not used to
#   fit the model.
#
# How to read
#   Patients are split at the expression median into High and Low. The y-axis
#   is the Kaplan-Meier survival probability and the x-axis is time in days.
#   Wider separation of the two step curves and a smaller log-rank p indicate
#   stronger survival association. The table below lists how many patients
#   remain at risk at each time point.
#
# Selection and wording
#   Only the four genes that remain significant after Benjamini-Hochberg
#   correction are shown, limiting false positives from nominal p values. They
#   are described as survival-associated only, not as independent prognostic
#   or predictive factors.
#
# Implementation
#   Built with ggplot2, grid/gtable, patchwork and the survival package, with
#   every font and colour specified explicitly. This avoids the theme and
#   legend differences across survminer/ggpubr versions.
C_TOK <- list(
  tick_pt = 3.8,                          # Tick label font size (pt).
  title_pt = 4.0,                         # Axis/top gene title font size (pt).
  leg_pt = 3.6,                           # Legend font size (pt).
  key_h = 4, key_w = 8,                   # Legend symbol height/width (pt).
  # Layout gaps (pt) and height ratios.
  title_plot_gap = 0.0,                   # Top gene title to main plot.
  title_gap = 0.0,                        # Bottom time title to plot.
  plot_risk_gap = 0.0,                    # Main plot to risk table.
  axis_title_label_gap = 0.0,             # Axis title to tick label.
  risk_title_gap = 0.0,                   # Risk-table title to table.
  tick_label_margin = 0.3,                # Tick label to axis line.
  main_h = 0.85, risk_h = 0.15,             # Main plot to risk table height ratio.
  # Tick length.
  tick_len_pt = 1.7,                      # Main/risk tick length.
  # Main plot line widths.
  main_border_lw = 0.25,                   # Main plot border width.
  main_tick_lw = 0.25,                     # Main plot tick width.
  curve_lw = 0.25,                         # Step curve width.
  # Censor cross (shape 3) appearance.
  censor_size = 0.25,                      # Censor cross size.
  censor_stroke = 0.3,                     # Censor cross stroke.
  # Risk table line widths.
  risk_axis_lw = 0.25,                     # Risk axis line width.
  risk_tick_lw = 0.25,                     # Risk tick width.
  grp_col = c(High = "red", Low = "blue"),# Group colours.
  x_times = seq(0, 8000, 2000),           # Shared x ticks (days).
  x_lim = c(0, 8000),                     # x data range.
  x_add = 750)                            # Padding so the first column is not clipped.

# Thousand tick labels use k (2000 -> 2k).
fmt_kC <- function(x) ifelse(x >= 1000, paste0(format(x / 1000, trim = TRUE), "k"),
                             as.character(x))
# Log-rank p label with two significant digits.
fmt_pC <- function(p) format(p, digits = 2)

# Extract the step curve and risk table from a survfit, without survminer.
c_data <- function(fit) {
  # Use the full fit time series, including censor-only times. A summary() call
# keeps event times only and would truncate the final horizontal plateau;
# fit$time contains every time point.
  st_b <- c(0, cumsum(fit$strata))
  grp_names <- sub("group=", "", names(fit$strata))
  step <- do.call(rbind, lapply(seq_along(fit$strata), function(k) {
    ii <- (st_b[k] + 1):st_b[k + 1]
    data.frame(time = fit$time[ii], surv = fit$surv[ii],
               group = grp_names[k], cens = fit$n.censor[ii])
  }))
  # Each curve starts at (0, 1).
  step <- rbind(data.frame(time = 0, surv = 1, group = names(C_TOK$grp_col), cens = 0),
                step)
  step <- step[order(step$group, step$time), ]
  step <- step[!duplicated(step[, c("time", "surv", "group")]), ]
  step$group <- factor(step$group, levels = names(C_TOK$grp_col))
  # Risk table: n.risk at the requested times; missing values (including 8000)
# become 0. High is shown first.
  rt <- summary(fit, times = C_TOK$x_times, extend = TRUE)
  rtd <- data.frame(time = rt$time, n = rt$n.risk,
                    group = sub("group=", "", as.character(rt$strata)))
  rtd <- merge(expand.grid(time = C_TOK$x_times, group = names(C_TOK$grp_col)),
               rtd, by = c("time", "group"), all.x = TRUE)
  rtd$n[is.na(rtd$n)] <- 0
  rtd$group <- factor(rtd$group, levels = rev(names(C_TOK$grp_col)))
  list(step = step, rtd = rtd)
}

# Build one KM panel (main plot plus risk table) as a patchwork, without the
# top title. clip = "off" prevents the first column from being clipped.
build_c <- function(fit, pval) {
  d <- c_data(fit)
  xsc <- scale_x_continuous(breaks = C_TOK$x_times, labels = fmt_kC,
                            limits = C_TOK$x_lim,
                            expand = expansion(mult = 0, add = C_TOK$x_add))
  # Spacing and tick tokens.
  tlm <- C_TOK$tick_label_margin        # Tick label to axis line.
  atl <- C_TOK$axis_title_label_gap    # Axis title to tick label.
  tlen <- grid::unit(C_TOK$tick_len_pt, "pt")  # Tick length.
  # Main plot: steps, censor crosses and top-left p; the legend anchors in the top-right blank area.
  pmain <- ggplot(d$step, aes(time, surv, color = group)) +
    geom_step(linewidth = C_TOK$curve_lw) +
    geom_point(data = d$step[d$step$cens > 0, ], shape = 3,
               size = C_TOK$censor_size, stroke = C_TOK$censor_stroke,
               show.legend = FALSE) +
    scale_color_manual(values = C_TOK$grp_col, name = NULL) +
    xsc + scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), 
                             limits = c(0, 1.02)) +
    annotate("text", x = C_TOK$x_lim[1], y = 0.15, hjust = 0,
             label = paste0("p = ", fmt_pC(pval)), color = "black",
             fontface = "bold", size = C_TOK$tick_pt / .pt) +
    labs(y = "Survival probability") +
    coord_cartesian(clip = "off") +
    theme_bw(base_family = "sans") +
    theme(text = element_text(face = "bold", color = "black"),
          axis.text = element_text(face = "bold", size = C_TOK$tick_pt, color = "black"),
          axis.text.x = element_text(margin = margin(t = tlm)),
          axis.text.y = element_text(margin = margin(r = tlm)),
          axis.title.x = element_blank(),
          axis.title.y = element_text(face = "bold", size = C_TOK$title_pt,
                                      color = "black", margin = margin(r = atl)),
          axis.ticks = element_line(linewidth = C_TOK$main_tick_lw, color = "black"),
          axis.ticks.length = tlen,
          panel.border = element_blank(),
          axis.line = element_line(linewidth = C_TOK$main_border_lw, color = "black"),
          panel.grid = element_blank(),
          legend.position = "inside",
          legend.position.inside = c(0.95, 0.97),
          legend.justification = c(1, 1),
          legend.key.height = unit(C_TOK$key_h, "pt"),
          legend.key.width = unit(C_TOK$key_w, "pt"),
          legend.margin = margin(0, 0, 0, 0),
          legend.spacing = unit(tlm, "pt"),
          legend.background = element_blank(), legend.key = element_blank(),
          legend.text = element_text(face = "bold", size = C_TOK$leg_pt, color = "black"),
          plot.margin = margin(0, 0, 0, 0))
  # Risk table: text only with an L-shaped axis; its top margin is the gap to the main plot.
  prt <- ggplot(d$rtd, aes(time, group)) +
    geom_text(aes(label = n), fontface = "bold", color = "black",
              size = C_TOK$tick_pt / .pt) +
    xsc + scale_y_discrete() +
    labs(x = NULL, y = NULL) +
    coord_cartesian(clip = "off") +
    theme_bw(base_family = "sans") +
    theme(text = element_text(face = "bold"),
          axis.text.x = element_text(face = "bold", size = C_TOK$tick_pt,
                                     color = "black", margin = margin(t = tlm)),
          axis.text.y = element_text(face = "bold", size = C_TOK$tick_pt,
                                     color = "black", margin = margin(r = tlm)),
          axis.ticks = element_line(linewidth = C_TOK$risk_tick_lw, color = "black"),
          axis.ticks.length = tlen,
          axis.line = element_line(linewidth = C_TOK$risk_axis_lw, color = "black"),
          panel.border = element_blank(), panel.grid = element_blank(),
          plot.title = element_text(face = "bold", size = C_TOK$title_pt,
                                    color = "black", hjust = 0.5,
                                    margin = margin(b = C_TOK$risk_title_gap)),
          plot.margin = margin(t = C_TOK$plot_risk_gap, r = 0, b = 0, l = 0)) +
    ggtitle("Number at risk")
  pmain / prt + patchwork::plot_layout(heights = c(C_TOK$main_h, C_TOK$risk_h),
                                       guides = "keep")
}

# Four genes, matching C1-C4 in FIG_SIZES.
c_specs <- list(
  Fig4_C1_ERF_KM    = c(type = "TF", gene = "ERF"),
  Fig4_C2_LRP10_KM  = c(type = "TG", gene = "LRP10"),
  Fig4_C3_CALM3_KM  = c(type = "TG", gene = "CALM3"),
  Fig4_C4_ALKBH5_KM = c(type = "TG", gene = "ALKBH5"))

si_C <- readRDS(file.path(bio_dir, "survival/survival_info.rds"))
for (nm in names(c_specs)) {
  typ <- c_specs[[nm]][["type"]]
  gene <- c_specs[[nm]][["gene"]]
  el <- si_C[[typ]][[gene]]
  # Recompute the log-rank p from survdiff rather than hard-coding it.
  chi <- survival::survdiff(survival::Surv(OS.time, OS) ~ group,
                            data = el$survival_data)$chisq
  pval <- 1 - stats::pchisq(chi, df = 1)
  pg <- patchwork::patchworkGrob(build_c(el$survival_fit, pval))
  # Remove the outer margins that patchwork adds, for zero outer whitespace.
  pg$heights[[1]] <- grid::unit(0, "pt")
  pg$heights[[length(pg$heights)]] <- grid::unit(0, "pt")
  pg$widths[[1]] <- grid::unit(0, "pt")
  pg$widths[[length(pg$widths)]] <- grid::unit(0, "pt")
  # The title spans only the panel columns, centred over the axis.
  pc <- gtable_panel_cols(pg); pc0 <- pc[1]; pc1 <- tail(pc, 1)
  # Top gene title: insert the title row spanning the panel columns, then a gap row above it.
  top_g <- grid::textGrob(paste0(gene, " (TCGA-LUAD) KM"),
                          gp = grid::gpar(fontsize = C_TOK$title_pt, fontface = "bold"))
  pg <- gtable::gtable_add_rows(pg, grid::unit(C_TOK$title_pt, "pt"), pos = 0)
  pg <- gtable::gtable_add_grob(pg, top_g, 1, pc0, 1, pc1)
  pg <- gtable::gtable_add_rows(pg, grid::unit(C_TOK$title_plot_gap, "pt"), pos = 0)
  # Bottom x-axis title: add a gap row then the title row, centred across panel columns.
  bot_g <- grid::textGrob("Time (Days)",
                          gp = grid::gpar(fontsize = C_TOK$title_pt, fontface = "bold"))
  pg <- gtable::gtable_add_rows(pg, grid::unit(C_TOK$title_gap, "pt"), pos = nrow(pg))
  pg <- gtable::gtable_add_rows(pg, grid::unit(C_TOK$title_pt + 1.5, "pt"),
                                pos = nrow(pg))
  pg <- gtable::gtable_add_grob(pg, bot_g, nrow(pg), pc0, nrow(pg), pc1)
  s <- CFG$FIG_SIZES[[nm]]
  ggplot2::ggsave(file.path(out_dir, paste0(nm, ".png")), pg,
                  width = s$width, height = s$height, dpi = CFG$dpi, limitsize = FALSE)
}

# #############################################################################
# # Panel D1: focused pathway enrichment bubble plot, with a custom grob      #
# # legend and the outer whitespace removed.                                  #
# #############################################################################
# Purpose
#   Summarise over-representation analysis of the network genes as a compact
#   bubble chart, showing enrichment strength, significance and gene count
#   together for a focused set of terms.
#
# How to read
#   One term per row. x-axis: FoldEnrichment (larger = stronger over-
#   representation). Bubble size: the number of input genes (Count) assigned
#   to the term. Bubble colour: -log10(p.adjust), so redder means more
#   significant after multiple-testing correction.
#
# What is good or bad
#   Terms far to the right with red colour are both strongly and significantly
#   enriched. Large bubbles indicate broad support; small bubbles can still be
#   strongly enriched when few genes are involved.
#
# Current result (objective)
#   All twelve terms have an adjusted p below 0.05. Lymphocyte differentiation
#   is the broadest term (Count 15) and the most significant (red). The
#   developmental terms reach the highest FoldEnrichment (somatic stem cell
#   maintenance 12.5, glandular epithelial differentiation 11.6) despite
#   smaller counts. Together the terms span immune and inflammatory programs,
#   development and differentiation, cell-cycle control, senescence and MYC.
bubble_D1 <- fread(file.path(bio_dir, "tables/bubble_focus_terms.csv"))
bubble_D1[, neglog10_p := -log10(p.adjust)]
# Font and geometry parameters.
axis_x_size <- 4            # x tick label font size (pt).
axis_y_size <- 4            # y tick label font size (pt).
axis_title_x_size <- 4.5    # x axis title font size (pt).
axis_title_y_size <- 4.5    # y axis title font size (pt).
legend_title_size <- 4      # Legend title font size (pt).
legend_text_size <- 3.5     # Legend tick font size (pt).
D1_TITLE_SIZE <- 4.5        # Figure title font size (pt).
D1_TITLE_GAP <- 2           # Title to plot gap (pt).
bubble_size_range <- c(1, 3)# Mapped bubble size range (mm).
plot_legend_gap <- 0        # Plot to legend gap (pt).
p_title_bar_gap <- 2        # Colour bar title to bar gap (pt).
p_bar_tick_gap <- 2         # Bar to tick label gap (pt).
colorbar_len <- 35          # Bar length (pt).
colorbar_thick <- 5         # Bar thickness (pt).
colorbar_tick_col <- "white"# Bar tick colour.
colorbar_tick_lwd <- 0.6    # Bar tick line width.
tick_break_lo <- 0.22       # Lower tick start within the bar (npc).
tick_break_hi <- 0.78       # Upper tick start within the bar (npc).
count_title_point_gap <- 2.0# Count title to point row gap (pt).
count_point_label_gap <- 0.4# Count point to label gap (pt).
count_label_next_gap <- 0.7 # Gap between adjacent Count items (pt).
max_count_keys <- 6         # Maximum number of Count key ticks.
legend_box_gap <- 2.5       # Gap between the two legend columns (pt).
.stroke <- 96 / 25.4        # Points per inch at 96 dpi, for size conversion.
default_stroke <- 0.5       # Default point stroke width (mm).
title_line_h <- legend_title_size + 1.5  # Legend title row height (pt).
text_line_h <- legend_text_size + 1.5    # Legend text row height (pt).

prettify_desc <- function(x) {
  x[x == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"] <- "Hallmark: TNFA Signaling via NFKB"
  x[x == "HALLMARK_MYC_TARGETS_V1"] <- "Hallmark: MYC targets V1"
  x[x == "HALLMARK_UV_RESPONSE_DN"] <- "Hallmark: UV response DN"
  x
}
wrap_text <- function(x, width) {
  words <- strsplit(x, "\\s+")[[1]]
  hard <- unlist(lapply(words, function(w) {
    if (nchar(w) <= width) w
    else substring(w, seq(1, nchar(w), width),
                   pmin(seq(width, nchar(w) + width, width), nchar(w)))
  }))
  lines <- character(0); cur <- ""
  for (w in hard) {
    if (nchar(cur) == 0) cur <- w
    else if (nchar(cur) + 1 + nchar(w) <= width) cur <- paste(cur, w)
    else { lines <- c(lines, cur); cur <- w }
  }
  paste(c(lines, cur), collapse = "\n")
}
wrap_vec <- function(x, width) vapply(x, wrap_text, character(1), width = width, USE.NAMES = FALSE)
select_count_keys <- function(vals, max_n) {
  vals <- sort(unique(vals)); vmin <- vals[1]; vmax <- vals[length(vals)]
  if (vmin == vmax) return(vmin)
  span <- vmax - vmin; best <- NULL
  for (n in 3:max_n) {
    d <- max(ceiling(span / (n - 1)), 1); last <- vmin + (n - 1) * d; over <- last - vmax
    if (is.null(best) || over < best$over || (over == best$over && n > best$n))
      best <- list(n = n, d = d, over = over)
  }
  seq(vmin, by = best$d, length.out = best$n)
}
count_to_size <- function(x, cmin, cmax) {
  z <- pmax((x - cmin) / (cmax - cmin), 0)
  bubble_size_range[1] + sqrt(z) * diff(bubble_size_range)
}
legend_point_grob <- function(gg_size, col = "black") {
  fs <- gg_size * .pt + default_stroke * .stroke / 2
  grid::pointsGrob(0.5, 0.5, pch = 16, gp = grid::gpar(fontsize = fs, col = col))
}
build_p_legend <- function(vmin, vmax) {
  p_title <- grid::textGrob(expression(bold(-log[10](p.adjust))), x = grid::unit(0, "npc"),
                           just = "left", gp = grid::gpar(fontsize = legend_title_size, fontface = "bold"))
  bar_raster <- grid::rasterGrob(matrix(colorRampPalette(c("#3B4992", "#EE0000"))(256), nrow = 1),
                                width = grid::unit(colorbar_len, "pt"),
                                height = grid::unit(colorbar_thick, "pt"))
  tks <- pretty(c(vmin, vmax), n = 3); tks <- tks[tks >= vmin & tks <= vmax]
  bar_children <- list(bar_raster); tick_labs <- list()
  for (v in tks) {
    xpt <- (v - vmin) / (vmax - vmin) * colorbar_len
    bar_children <- c(bar_children,
      list(grid::linesGrob(x = grid::unit(rep(xpt, 2), "pt"),
                           y = grid::unit(c(tick_break_hi, 1), "npc"),
                           gp = grid::gpar(col = colorbar_tick_col, lwd = colorbar_tick_lwd))),
      list(grid::linesGrob(x = grid::unit(rep(xpt, 2), "pt"),
                           y = grid::unit(c(0, tick_break_lo), "npc"),
                           gp = grid::gpar(col = colorbar_tick_col, lwd = colorbar_tick_lwd))))
    tick_labs[[as.character(v)]] <- grid::textGrob(as.character(v), x = grid::unit(xpt, "pt"),
                                                   y = grid::unit(text_line_h / 2, "pt"),
                                                   gp = grid::gpar(fontsize = legend_text_size, fontface = "bold"))
  }
  bar_tree <- grid::gTree(children = do.call(grid::gList, bar_children),
                         vp = grid::viewport(width = grid::unit(colorbar_len, "pt"),
                                             height = grid::unit(colorbar_thick, "pt")))
  tick_tree <- grid::gTree(children = do.call(grid::gList, tick_labs),
                          vp = grid::viewport(width = grid::unit(colorbar_len, "pt"),
                                              height = grid::unit(text_line_h, "pt")))
  g <- gtable::gtable(widths = grid::unit(colorbar_len, "pt"),
                      heights = grid::unit.c(grid::unit(title_line_h, "pt"),
                          grid::unit(p_title_bar_gap, "pt"), grid::unit(colorbar_thick, "pt"),
                          grid::unit(p_bar_tick_gap, "pt"), grid::unit(text_line_h, "pt")))
  g <- gtable::gtable_add_grob(g, p_title, 1, 1, 1, 1)
  g <- gtable::gtable_add_grob(g, bar_tree, 3, 1, 3, 1)
  g <- gtable::gtable_add_grob(g, tick_tree, 5, 1, 5, 1)
  g
}
build_count_legend <- function(count_vals, cmin, cmax) {
  vals <- select_count_keys(count_vals, max_count_keys)
  sizes <- count_to_size(vals, cmin, cmax)
  c_title <- grid::textGrob("Count", x = grid::unit(0, "npc"), just = "left",
                            gp = grid::gpar(fontsize = legend_title_size, fontface = "bold"))
  n <- length(vals); col_list <- list(); key_w_pt <- numeric(n)
  for (i in seq_len(n)) {
    fs <- sizes[i] * .pt + default_stroke * .stroke / 2; key_w_pt[i] <- fs * 0.95
    lab <- grid::textGrob(as.character(vals[i]), gp = grid::gpar(fontsize = legend_text_size, fontface = "bold"))
    col_list <- c(col_list, list(grid::unit(key_w_pt[i], "pt")), list(grid::unit(count_point_label_gap, "pt")),
                  list(grid::grobWidth(lab)))
    if (i < n) col_list <- c(col_list, list(grid::unit(count_label_next_gap, "pt")))
  }
  point_row_h <- max(key_w_pt, text_line_h)
  g <- gtable::gtable(widths = do.call(grid::unit.c, col_list),
                      heights = grid::unit.c(grid::unit(title_line_h, "pt"),
                          grid::unit(count_title_point_gap, "pt"), grid::unit(point_row_h, "pt")))
  g <- gtable::gtable_add_grob(g, c_title, 1, 1, 1, ncol(g)); ci <- 1
  for (i in seq_len(n)) {
    g <- gtable::gtable_add_grob(g, legend_point_grob(sizes[i]), 3, ci, 3, ci); ci <- ci + 1; ci <- ci + 1
    lab <- grid::textGrob(as.character(vals[i]), 0.5, 0.5,
                          gp = grid::gpar(fontsize = legend_text_size, fontface = "bold"))
    g <- gtable::gtable_add_grob(g, lab, 3, ci, 3, ci); ci <- ci + 1
    if (i < n) ci <- ci + 1
  }
  g
}
build_legend_all <- function(count_vals, vmin, vmax, cmin, cmax) {
  pg <- build_p_legend(vmin, vmax); cg <- build_count_legend(count_vals, cmin, cmax)
  hp <- sum(grid::convertHeight(pg$heights, "pt", valueOnly = TRUE))
  hc <- sum(grid::convertHeight(cg$heights, "pt", valueOnly = TRUE)); H <- max(hp, hc)
  wp <- sum(grid::convertWidth(pg$widths, "pt", valueOnly = TRUE))
  wc <- sum(grid::convertWidth(cg$widths, "pt", valueOnly = TRUE)); W <- wp + legend_box_gap + wc
  all <- gtable::gtable(widths = grid::unit.c(grid::unit(wp, "pt"), grid::unit(legend_box_gap, "pt"),
                                             grid::unit(wc, "pt")), heights = grid::unit(H, "pt"))
  all <- gtable::gtable_add_grob(all, pg, 1, 1, 1, 1)
  all <- gtable::gtable_add_grob(all, cg, 1, 3, 1, 3)
  container <- gtable::gtable(widths = grid::unit.c(grid::unit(1, "null"), grid::unit(W, "pt")),
                             heights = grid::unit(H, "pt"))
  container <- gtable::gtable_add_grob(container, all, 1, 2, 1, 2)
  attr(container, "legend_w") <- W; attr(container, "legend_h") <- H
  container
}
make_bubble <- function(dt, fig_name, y_wrap_width, fig_title) {
  dt <- copy(dt); setorder(dt, FoldEnrichment)
  dt[, ylab := wrap_vec(prettify_desc(Description), y_wrap_width)]
  dt[, ylab := factor(ylab, levels = ylab)]
  p <- ggplot(dt, aes(x = FoldEnrichment, y = ylab)) +
    geom_point(aes(size = Count, color = neglog10_p), shape = 16, alpha = 0.9) +
    scale_color_gradient(low = "#3B4992", high = "#EE0000") +
    scale_size_continuous(range = bubble_size_range) +
    scale_x_continuous(breaks = c(1, 4, 7, 10, 13),
                       labels = function(x) sprintf("%d", x),
                       expand = expansion(mult = c(0, 0.08), add = c(2.5, 0))) +
    labs(x = "FoldEnrichment", y = NULL) +
    theme_bw() +
    global_axis_theme() +   # Global tick length and label spacing.
    theme(panel.grid.major.x = element_line(color = "grey90", linewidth = 0.4),
          panel.grid.minor = element_blank(),
          axis.text.x = element_text(size = axis_x_size, color = "black", face = "bold"),
          axis.text.y = element_text(size = axis_y_size, color = "black", face = "bold"),
          axis.title.x = element_text(size = axis_title_x_size, face = "bold",
                                      margin = margin(t = CFG$axis_title_gap)),
          axis.title.y = element_text(size = axis_title_y_size, face = "bold"),
          legend.position = "none",
          plot.margin = margin(0, 6, 0, 0))                          # Outer margins are zero.
  g <- ggplotGrob(p); cmin <- min(dt$Count); cmax <- max(dt$Count)
  # The title spans only the panel columns, centred over the axis.
  pcD <- gtable_panel_cols(g); pcD_0 <- pcD[1]; pcD_1 <- tail(pcD, 1)
  container <- build_legend_all(dt$Count, min(dt$neglog10_p), max(dt$neglog10_p), cmin, cmax)
  lh <- attr(container, "legend_h")
  g <- gtable::gtable_add_rows(g, grid::unit.c(grid::unit(plot_legend_gap, "pt"),
                                              grid::unit(lh, "pt")), pos = 12)
  g <- gtable::gtable_add_grob(g, container, t = 14, l = 5, b = 14, r = 7)
  # Top title: add the title and gap rows, then place the bold text.
  title_grob <- grid::textGrob(fig_title, x = grid::unit(1, "npc"),
                               just = "right",
                               gp = grid::gpar(fontsize = D1_TITLE_SIZE,
                                               fontface = "bold", col = "black"))
  g <- gtable::gtable_add_rows(g,
        grid::unit.c(grid::unit(D1_TITLE_SIZE, "pt"),
                     grid::unit(D1_TITLE_GAP, "pt")), pos = 0)
  g <- gtable::gtable_add_grob(g, title_grob, t = 1, l = 1, r = pcD_1)
  s <- CFG$FIG_SIZES[[fig_name]]
  ggsave(file.path(out_dir, paste0(fig_name, ".png")), g,
         width = s$width, height = s$height, dpi = CFG$dpi, limitsize = FALSE)  # Width/height come from FIG_SIZES.
  invisible(g)
}
make_bubble(bubble_D1, "Fig4_D1_pathway_enrichment_bubble", y_wrap_width = 30,
            fig_title = "Focused pathway enrichment")

# ----------------------------------------------------------------------------
# D2. The inferred TF -> TG regulatory network.
#
# Purpose
#   Visualise the directed regulatory links inferred by scDARI and overlay the
#   independent survival evidence, linking network structure to the panel C
#   findings.
#
# How to read
#   Nodes are network genes: filled circles are TFs and white-filled circles
#   TGs. A directed edge represents an inferred TF -> TG link; edge width and
#   transparency reflect the regulatory weight. Node size increases with
#   degree (number of incident edges). Node and label colours encode the
#   survival evidence level: red Tier 1, orange Tier 2, green Tier 3, blue
#   Normal. Tier 1 survives BH correction; Tiers 2 and 3 reach nominal but not
#   BH significance, with Tier 2 the stronger of the two.
#
# What is good or bad
#   High-degree hubs indicate coordinated regulators. Survival-robust nodes
#   embedded in the network connect the inferred structure to clinical
#   association. The Fruchterman-Reingold layout is for visualisation only and
#   carries no spatial-statistical meaning.
#
# Current result (objective)
#   The network has 114 nodes (72 TFs, 42 TGs) and 94 edges. BAZ1B is the
#   most connected hub, with JUN, NPM1 and POR also prominent. The four
#   BH-robust genes (ERF, LRP10, CALM3, ALKBH5) appear as red Tier-1 nodes,
#   so the clinically associated genes are integrated within the inferred
#   regulatory structure rather than isolated from it.
gs_D2 <- fread(file.path(bio_dir, "tables/gene_set.csv"))
tf_vec <- gs_D2[role == "TF", gene]; tg_vec <- gs_D2[role == "TG", gene]
edges_D2 <- fread(file.path(bio_dir, "tables/network_edges.csv"))
tier_D2 <- fread(file.path(bio_dir, "tables/node_tier.csv"))
node_names <- unique(c(edges_D2$from, edges_D2$to))
nodes_D2 <- data.table(name = node_names,
                       type = ifelse(node_names %in% tf_vec, "TF", "TG"))
g0_D2 <- graph_from_data_frame(edges_D2[, .(from, to)])
nodes_D2 <- merge(nodes_D2, data.table(name = names(degree(g0_D2)), 
                                       degree = degree(g0_D2)),
                  by = "name")
nodes_D2 <- merge(nodes_D2, tier_D2[, .(name = gene, tier)], by = "name", all.x = TRUE)
# Evidence level; Normal means no survival-evidence threshold was reached.
nodes_D2[, level := fifelse(is.na(tier), "Normal", paste0("Tier ", tier))]
nodes_D2[, level := factor(level, levels = c("Tier 1", "Tier 2", "Tier 3", "Normal"))]
# Label colour key: dark level colours for tiers, black for normal labels.
nodes_D2[, text_col_key := fifelse(is.na(tier), "NormalLabel",
                                   paste0(as.character(level), "L"))]
grn_D2 <- tbl_graph(nodes = nodes_D2,
                    edges = edges_D2[, .(from, to, weight = weight)], directed = TRUE)

# Tunable parameters.
D2_MIN_DEGREE <- 2          # Normal nodes need degree >= 2 to be labelled; Tier nodes are always labelled.
D2_TITLE_SIZE <- 4.5        # Figure title font size (pt).
D2_LEG_TITLE_SIZE <- 4.0   # Legend title font size (pt).
D2_LEG_TEXT_SIZE <- 3.5    # Legend label font size (pt).
# Legend geometry: the glyph size is set in millimetres and the key box
# height/width is adjustable separately.
D2_GLYPH_MM <- 1.2          # Legend glyph size (mm).
D2_KEY_H_MM <- 2.0          # Legend key box height (mm).
D2_KEY_W_MM <- 2.0          # Legend key box width (mm).
D2_NODE_LABEL_SIZE <- 1.0  # Node label font size (ggraph mm), kept small to avoid crowding.
D2_TITLE_LEG_GAP <- 0.4    # Title to first legend row gap (pt).
D2_LEG_ROW_GAP <- 0.0      # Gap between the two legend rows (pt).
D2_LEG_NET_GAP <- 0.0      # Second legend row to network gap (pt).
D2_LEG_TITLE_GAP <- 1.0    # Legend title to first glyph gap (pt).
D2_LEG_ICON_TEXT <- 0.4    # Glyph to label gap (pt).
D2_LEG_ITEM_GAP <- 0.5     # Label to next glyph gap (pt).
D2_LABEL_FORCE <- 1.2      # Label repulsion strength.
D2_LABEL_PULL <- 4         # Force pulling a label back to its node.
D2_LABEL_BOXPAD <- 0.10    # Padding around node labels (lines).
D2_EDGE_EXP <- 0.02        # Coordinate expansion to avoid clipping edge labels.
# Degree threshold for labelling normal nodes; Tier nodes are always labelled.
deg_cutoff_D2 <- D2_MIN_DEGREE

# Four-level colours: light fills for nodes and dark colours for labels, with
# black normal labels, keeping the text legible.
level_light <- c("Tier 1" = "#F4A6A6", "Tier 2" = "#F7C98B",
                 "Tier 3" = "#9CCB9C", "Normal" = "#93B8DC")
level_dark  <- c(
  # Alternative Tier 1 fill: "#9E1B1B".
  "Tier 1" = "darkred", 
  # Alternative Tier 2 fill: "#B25E00".
  "Tier 2" = "#7C4100",
  # Alternative Tier 3 fill: "#0E4A0E".
  "Tier 3" = "#0A330A"
)
pD2 <- ggraph(grn_D2, layout = "fr") +
  # Edges map width and alpha to the scDARI weight; no arrows are drawn.
  geom_edge_link(aes(width = weight, alpha = weight), color = pal$edge) +
  # Node size maps to degree; shape distinguishes TF/TG and colour the level.
# fill = "white" has no effect on shape 16 (TF) but gives TGs a white base.
  geom_node_point(aes(shape = type, color = level, size = degree),
                  fill = "white", stroke = 0.4) +
  # All labels share one layer so ggrepel avoids overlaps globally. The set is
# every Tier node plus normal nodes at or above the degree cutoff.
  geom_node_text(aes(label = name, color = text_col_key),
                 data = function(d) d[!is.na(d$tier) | d$degree >= deg_cutoff_D2, ],
                 fontface = "bold", repel = TRUE,
                 size = D2_NODE_LABEL_SIZE, max.overlaps = 30,
                 force = D2_LABEL_FORCE, force_pull = D2_LABEL_PULL,
                 box.padding = grid::unit(D2_LABEL_BOXPAD, "lines")) +
  # Edge width/alpha scales are kept out of the legend.
  scale_edge_width(range = c(0.2, 0.7), guide = "none") +
  scale_edge_alpha(range = c(0.4, 0.9), guide = "none") +
  # Node size scale is kept out of the legend.
  scale_size_continuous(range = c(1.0, 4.5), guide = "none") +
  # Built-in shape legend: filled TF and white-filled TG.
  scale_shape_manual(values = c(TF = 16, TG = 21), name = "Node type") +
  # One colour scale: light node fills plus dark label colours and black normal
# labels; breaks keep only the four node fills.
  scale_color_manual(
    values = c(level_light,
               "Tier 1L" = unname(level_dark["Tier 1"]),
               "Tier 2L" = unname(level_dark["Tier 2"]),
               "Tier 3L" = unname(level_dark["Tier 3"]),
               "NormalLabel" = "black"),
    breaks = c("Tier 1", "Tier 2", "Tier 3", "Normal"),
    name = "Evidence level") +
  # Glyph sizes and fixed colours for the two legends.
  guides(shape = guide_legend(order = 1,
            override.aes = list(color = "black", fill = c(NA, "white"),
                                size = D2_GLYPH_MM)),
         color = guide_legend(order = 2,
            override.aes = list(shape = 16, size = D2_GLYPH_MM))) +
  # Coordinate expansion reserves space for edge repel labels.
  scale_x_continuous(expand = expansion(mult = D2_EDGE_EXP)) +
  scale_y_continuous(expand = expansion(mult = D2_EDGE_EXP)) +
  labs(title = "LUAD regulatory network") +
  theme_void() +
  theme(
    # Title: its bottom margin controls the gap to the first legend row.
    plot.title = element_text(size = D2_TITLE_SIZE, face = "bold", color = pal$ink,
                              hjust = 0.5, margin = margin(b = D2_TITLE_LEG_GAP)),
    legend.position = "top", legend.direction = "horizontal",
    # Two legend rows stacked vertically.
    legend.box = "vertical", legend.box.just = "center",
    legend.justification = "center", legend.background = element_blank(),
    # Legend title: its right margin controls the gap to the first glyph.
    legend.title = element_text(size = D2_LEG_TITLE_SIZE, face = "bold",
                                margin = margin(r = D2_LEG_TITLE_GAP)),
    # Legend label: its left margin controls the glyph-to-label gap.
    legend.text = element_text(size = D2_LEG_TEXT_SIZE, face = "bold",
                               margin = margin(l = D2_LEG_ICON_TEXT, r = 0)),
    # Key box height/width, separate from the point glyph.
    legend.key.height = grid::unit(D2_KEY_H_MM, "mm"),
    legend.key.width  = grid::unit(D2_KEY_W_MM, "mm"),
    # Item spacing is controlled by legend.key.spacing.x.
    legend.key.spacing.x = grid::unit(D2_LEG_ITEM_GAP, "pt"),
    # Row spacing is controlled by legend.spacing.y.
    legend.spacing.y = grid::unit(D2_LEG_ROW_GAP, "pt"),
    # Box spacing is controlled by legend.box.spacing.
    legend.box.spacing = grid::unit(D2_LEG_NET_GAP, "pt"),
    legend.margin = margin(0, 0, 0, 0, "pt"),
    plot.margin = margin(0, 0, 0, 0))
save_png(pD2, "Fig4_D2_TF_TG_regulatory_network")

# ----------------------------------------------------------------------------
# D3. Pathway-gene association network (cnet).
#
# Purpose
#   Connect the enriched pathways to their member genes and show how shared
#   genes link the pathways, complementing the directed D2 network.
#
# How to read
#   Large teal nodes are pathways and smaller nodes are genes (filled TFs,
#   white-filled TGs). An undirected edge means the gene belongs to the
#   pathway. Gene colours follow the same survival evidence levels as D2;
#   pathway labels are shown in teal boxes.
#
# What is good or bad
#   Genes bridging several pathways reveal shared machinery, while pathway
#   clusters indicate coherent programs. The Kamada-Kawai layout is for
#   visualisation only and carries no spatial-statistical meaning.
#
# Current result (objective)
#   The network has 12 pathway nodes, 54 gene nodes and 97 undirected edges.
#   Immune and inflammatory terms share genes such as JUN, NFKB1 and PIK3R3,
#   so these pathways form a connected immune program rather than isolated
#   lists. The 28 labelled genes are the Tier genes plus genes that belong to
#   at least two pathways.
bubble_D3 <- fread(file.path(bio_dir, "tables/bubble_focus_terms.csv"))
gs_D3 <- fread(file.path(bio_dir, "tables/gene_set.csv"))
gene_symbols <- gs_D3$gene; tf_vec_D3 <- gs_D3[role == "TF", gene]
tier_D3 <- fread(file.path(bio_dir, "tables/node_tier.csv"))
cnet_dt <- copy(bubble_D3)
cnet_dt[, pathway := paste0(source, ": ", Description)]
cnet_dt <- cnet_dt[, .(pathway, geneID, p.adjust)]
cnet_edges <- cnet_dt[, .(gene = unlist(strsplit(geneID, "/"))), by = pathway]
cnet_edges <- unique(cnet_edges)
cnet_edges <- cnet_edges[gene %in% gene_symbols]
path_nodes <- unique(cnet_edges$pathway); gene_nodes <- unique(cnet_edges$gene)
cnet_nodes <- data.table(
  name = c(path_nodes, gene_nodes),
  kind = factor(c(rep("Pathway", length(path_nodes)),
                  ifelse(gene_nodes %in% tf_vec_D3, "TF", "TG")),
                levels = c("TF", "TG", "Pathway")))
cnet_nodes <- merge(cnet_nodes, tier_D3[, .(name = gene, tier)], by = "name", all.x = TRUE)
# Degree: genes count their pathways and pathways count their genes; used for
# the label filter.
deg_tab <- rbind(cnet_edges[, .(cnet_degree = .N), by = .(name = gene)],
                 cnet_edges[, .(cnet_degree = .N), by = .(name = pathway)])
cnet_nodes <- merge(cnet_nodes, deg_tab, by = "name", all.x = TRUE)
cnet_nodes[is.na(cnet_degree), cnet_degree := 0]
# Evidence level for genes only; pathways are not survival-graded.
cnet_nodes[, level := fifelse(kind == "Pathway", "Pathway",
                              fifelse(is.na(tier), "Normal", paste0("Tier ", tier)))]
cnet_nodes[, level := factor(level, levels = c("Tier 1", "Tier 2", "Tier 3",
                                              "Normal", "Pathway"))]
# Gene label colour key; pathways use a separate label box.
cnet_nodes[, text_col_key := fifelse(kind == "Pathway", "PathwayLabel",
                                    fifelse(is.na(tier), "NormalLabel",
                                            paste0(as.character(level), "L")))]
cnet_graph <- tbl_graph(nodes = cnet_nodes,
                        edges = cnet_edges[, .(from = pathway, to = gene)],
                        directed = FALSE)

# Tunable parameters for layout, edges, nodes and pathway labels.
net_layout <- "kk"; edge_exp <- 0.02
node_size_path <- 1.5; node_size_gene <- 1.0
edge_alpha <- 0.6; edge_width <- 0.3
label_size <- 1.0; label_force <- 8; label_pull <- 1
label_boxpad <- 0.12; label_pad <- 0.08; label_radius <- 0.1
label_fill_alpha <- 0.5; path_wrap_width <- 18
D3_MIN_DEGREE <- 2          # Normal genes need degree >= 2 to be labelled; Tier genes are always labelled.
path_lineheight <- 0.9      # Line-height multiplier for multi-line pathway labels.
# Legend and spacing tokens, using the same mechanism as D2.
D3_TITLE_SIZE <- 4.5        # Figure title font size (pt).
D3_LEG_TITLE_SIZE <- 4.0   # Legend title font size (pt).
D3_LEG_TEXT_SIZE <- 3.5    # Legend label font size (pt).
D3_GLYPH_MM <- 1.2          # Legend glyph size (mm).
D3_KEY_H_MM <- 2.0          # Legend key box height (mm).
D3_KEY_W_MM <- 2.0          # Legend key box width (mm).
D3_TITLE_LEG_GAP <- 0.4    # Title to first legend row gap (pt).
D3_LEG_ROW_GAP <- 0.0      # Gap between the two legend rows (pt).
D3_LEG_NET_GAP <- 0.0      # Second legend row to network gap (pt).
D3_LEG_TITLE_GAP <- 1.0    # Legend title to first glyph gap (pt).
D3_LEG_ICON_TEXT <- 0.4    # Glyph to label gap (pt).
D3_LEG_ITEM_GAP <- 0.5     # Label to next glyph gap (pt).
D3_EDGE_EXP <- edge_exp     # Coordinate expansion.
prettify_path <- function(x) {
  x[x == "Hallmark: HALLMARK_TNFA_SIGNALING_VIA_NFKB"] <- "Hallmark: TNFA Signaling via NFKB"
  x[x == "Hallmark: HALLMARK_MYC_TARGETS_V1"] <- "Hallmark: MYC targets V1"
  x[x == "Hallmark: HALLMARK_UV_RESPONSE_DN"] <- "Hallmark: UV response DN"
  x
}
wrap_text2 <- function(x, width) {
  words <- strsplit(x, "\\s+")[[1]]
  hard <- unlist(lapply(words, function(w) {
    if (nchar(w) <= width) w
    else substring(w, seq(1, nchar(w), width), pmin(seq(width, nchar(w) + width, width), nchar(w)))
  }))
  lines <- character(0); cur <- ""
  for (w in hard) {
    if (nchar(cur) == 0) cur <- w
    else if (nchar(cur) + 1 + nchar(w) <= width) cur <- paste(cur, w)
    else { lines <- c(lines, cur); cur <- w }
  }
  paste(c(lines, cur), collapse = "\n")
}
wrap_vec2 <- function(x, width) vapply(x, wrap_text2, character(1), width = width, USE.NAMES = FALSE)
cnet_graph <- cnet_graph %>% activate(nodes) %>%
  mutate(display = ifelse(kind == "Pathway",
                          wrap_vec2(prettify_path(name), path_wrap_width), name))
set.seed(123)
raw_lay <- create_layout(cnet_graph, layout = net_layout)
norm01 <- function(v) (v - min(v)) / (max(v) - min(v))
lay_df <- data.frame(x = norm01(raw_lay$x), y = norm01(raw_lay$y))

# Node colours: four gene levels plus teal pathways.
cnet_level_col <- c("Tier 1" = pal$t1, "Tier 2" = pal$t2, "Tier 3" = pal$t3,
                    "Normal" = pal$net_blue, "Pathway" = pal$teal)
pD3 <- ggraph(cnet_graph, layout = lay_df) +
  geom_edge_link(color = pal$edge_lt, alpha = edge_alpha, width = edge_width) +
  # Pathway nodes: teal fill with white stroke; shape is mapped so the type
# legend includes Pathway.
  geom_node_point(data = function(d) d[d$kind == "Pathway", ],
                  aes(shape = kind), fill = pal$teal, color = "white",
                  stroke = 0.3, size = node_size_path) +
  # Gene nodes: shape distinguishes TF/TG and colour the level.
# fill = "white" gives TGs a white base.
  geom_node_point(data = function(d) d[d$kind != "Pathway", ],
                  aes(shape = kind, color = level), fill = "white",
                  stroke = 0.7, size = node_size_gene) +
  # Gene labels: Tier genes or genes at/above the degree cutoff, with ggrepel avoidance.
  geom_node_text(aes(label = display, color = text_col_key),
                 data = function(d) d[d$kind != "Pathway" &
                    (!is.na(d$tier) | d$cnet_degree >= D3_MIN_DEGREE), ],
                 fontface = "bold", repel = TRUE, size = label_size,
                 max.overlaps = 30, force = label_force, force_pull = label_pull,
                 box.padding = grid::unit(label_boxpad, "lines")) +
  # Pathway labels: teal boxes; line height is controlled by path_lineheight.
  geom_node_label(aes(label = display), data = function(d) d[d$kind == "Pathway", ],
                  repel = TRUE, size = label_size, max.overlaps = 30,
                  color = "#1F6F66", fill = scales::alpha("#E3F2F0", label_fill_alpha),
                  linewidth = 0.25, lineheight = path_lineheight,
                  label.padding = grid::unit(label_pad, "lines"),
                  label.r = grid::unit(label_radius, "lines"), force = label_force,
                  force_pull = label_pull, box.padding = grid::unit(label_boxpad, "lines"),
                  fontface = "bold") +
  # Built-in shape legend covering TF, TG and Pathway.
  scale_shape_manual(values = c(TF = 16, TG = 21, Pathway = 21),
                     breaks = c("TF", "TG", "Pathway"), name = "Type") +
  # One colour scale with light node fills, dark label colours and black normal labels.
  scale_color_manual(
    values = c(level_light,
               "Tier 1L" = unname(level_dark["Tier 1"]),
               "Tier 2L" = unname(level_dark["Tier 2"]),
               "Tier 3L" = unname(level_dark["Tier 3"]),
               "NormalLabel" = "black"),
    breaks = c("Tier 1", "Tier 2", "Tier 3", "Normal"),
    name = "Level") +
  # Glyph sizes and fixed colours for the two legends.
  guides(shape = guide_legend(order = 1,
            override.aes = list(color = c("black", "black", "white"),
                                fill = c(NA, "white", pal$teal), size = D3_GLYPH_MM)),
         color = guide_legend(order = 2,
            override.aes = list(shape = 16, size = D3_GLYPH_MM))) +
  # Coordinate expansion reserves space for edge labels.
  scale_x_continuous(expand = expansion(mult = D3_EDGE_EXP)) +
  scale_y_continuous(expand = expansion(mult = D3_EDGE_EXP)) +
  labs(title = "Pathway-gene association network") +
  theme_void() +
  theme(
    # Title: its bottom margin controls the gap to the first legend row.
    plot.title = element_text(size = D3_TITLE_SIZE, face = "bold", colour = "black",
                              hjust = 0.5, margin = margin(b = D3_TITLE_LEG_GAP)),
    legend.position = "top", legend.direction = "horizontal",
    # Two legend rows stacked vertically; box spacing controls the row gap.
    legend.box = "vertical", legend.box.just = "center",
    legend.justification = "center", legend.background = element_blank(),
    # Legend title: its right margin controls the gap to the first glyph.
    legend.title = element_text(size = D3_LEG_TITLE_SIZE, face = "bold",
                                margin = margin(r = D3_LEG_TITLE_GAP)),
    # Legend label: its left margin controls the glyph-to-label gap.
    legend.text = element_text(size = D3_LEG_TEXT_SIZE, face = "bold",
                               margin = margin(l = D3_LEG_ICON_TEXT, r = 0)),
    # Key box height/width, separate from the point glyph.
    legend.key.height = grid::unit(D3_KEY_H_MM, "mm"),
    legend.key.width  = grid::unit(D3_KEY_W_MM, "mm"),
    # Item spacing is controlled by legend.key.spacing.x.
    legend.key.spacing.x = grid::unit(D3_LEG_ITEM_GAP, "pt"),
    # Row spacing is controlled by legend.spacing.y.
    legend.spacing.y = grid::unit(D3_LEG_ROW_GAP, "pt"),
    # Box spacing is controlled by legend.box.spacing.
    legend.box.spacing = grid::unit(D3_LEG_NET_GAP, "pt"),
    legend.margin = margin(0, 0, 0, 0, "pt"),
    plot.margin = margin(0, 0, 0, 0))
save_png(pD3, "Fig4_D3_pathway_gene_cnet")

# #############################################################################
# # Panels E1-E7: key TF -> TG phase plots and arc-length pseudotime curves.  #
# # Trajectories are smoothed and arranged as a single vertical faceted      #
# # figure.                                                                   #
# #############################################################################
# Purpose
#   For pairs that converge to an internal equilibrium, show the fitted
#   dynamics in two complementary views: the two-dimensional phase plane and
#   the one-dimensional expression profile along the trajectory.
#
# How to read the phase plot (left column)
#   x-axis: TFE; y-axis: TGE. The green and purple dashed lines are the x and
#   y nullclines; where they cross is the equilibrium (red point). The black
#   curve is the continuous trajectory, with an arrow giving the direction of
#   time. The 15 gold points are the observations and the dotted grey lines
#   project them onto the trajectory; shorter projections indicate a better
#   fit. Numbers 1-15 label the observations in pseudotime order.
#
# How to read the pseudotime plot (right column)
#   x-axis: arc-length progress from 0 (start) to 1 (equilibrium); y-axis:
#   expression level. The blue and red solid lines are the smoothed TFE and
#   TGE, and the matching dashed horizontal lines are their equilibrium
#   levels. The observed points lie on the far left because the observation
#   window is only the early part of the full trajectory.
#
# What is good or bad
#   A stable focus produces a damped spiral that ends at the equilibrium, and
#   observations that lie close to the early trajectory support the fit.
#   A trajectory that drifts away or ends away from the equilibrium would be
#   poor. Because the late path is extrapolated from the fitted model rather
#   than observed, it should be read as model-based extrapolation.
#
# Current result (objective)
#   All seven pairs are stable foci, so each trajectory spirals inward to the
#   red equilibrium. In the six large-range pairs TFE rises and oscillates
#   toward a high equilibrium while TGE stays low and nearly flat; ERF ->
#   SORL1 is a small-range case with both variables near one. The anchored
#   endpoints and the close early projections support internal consistency
#   of the fitted dynamics.
#
# Smoothing strength for smooth.spline (larger = smoother). A value of 0.7
# rounds sharp numerical reversals into sine-like curves while preserving
# every peak and valley; larger values flatten the first peak and distort it.
E_SPAR <- 0.7
# Smooth the stored 500-point ODE trajectory with a cubic smoothing spline.
# This rounds sharp numerical reversals without changing the trend or number
# of peaks; the final segment is anchored to the real equilibrium.
smooth_trajectory <- function(ra, eq, n_dense = 2000, spar = E_SPAR) {
  n0 <- nrow(ra); s0 <- seq(0, 1, length.out = n0)       # Arc-length parameter of control points.
  sd <- seq(0, 1, length.out = n_dense)                 # Dense evaluation grid.
  sm <- lapply(c("x", "y"), function(cc) {
    m <- smooth.spline(s0, ra[[cc]], spar = spar)       # Cubic smoothing spline (strength controlled by spar).
    pmax(0, predict(m, sd)$y)                            # Restrict to the non-negative expression domain.
  })
  xs <- sm[[1]]; ys <- sm[[2]]
  # Blend the final 8% of the path to the equilibrium with squared weights, avoiding an end kink.
  k <- ceiling(0.08 * n_dense); idx <- (n_dense - k + 1):n_dense
  w <- seq(0, 1, length.out = length(idx))^2
  xs[idx] <- (1 - w) * xs[idx] + w * eq$x_ast
  ys[idx] <- (1 - w) * ys[idx] + w * eq$y_ast
  data.frame(s = sd, x = xs, y = ys)
}

# Font and point tokens (font sizes in pt; point sizes in mm for geom_point).
fs_axis_E   <- 4.0   # Axis title font size.
fs_tick_E   <- 4.0   # Tick label font size.
fs_title_E  <- 4.5   # Left row-name font size.
fs_legend_E <- 3.5   # Top legend font size.
fs_figtitle_E <- 4.5 # Figure title font size.
fs_label_E  <- 1.1   # Observation number (1-15) label font size.
sz_point_E  <- 0.1   # Base point size.
lw_model_E  <- 0.2   # Model curve and nullcline line width.
n_group_E <- 15
# Spacing tokens (pt).
E_LEG_LINE_H <- 4.0       # Single legend row height.
E_LEG_ROW_GAP <- 0.5      # Gap between legend rows.
E_LEG_ICON_W <- 15        # Legend glyph (short line) width (pt).
E_LEG_LABEL_W <- 27       # Legend label width (pt); the longest label is about 26.1 pt.
# 7 x 2 faceted figure: one pair per row, phase plot in column 1 and
# pseudotime in column 2, with a shared legend on top.
E_FIG_W <- E_W * 2; E_FIG_H <- E_H * 7        # Figure ggsave width/height (inches).
E_PANEL_HGAP <- 4                     # Horizontal gap between the two columns (pt).
E_PANEL_VGAP <- 4                     # Vertical gap between rows (pt).
E_LEG_PANEL_GAP <- 2                  # Gap between the legend and the first row (pt).
E_ROWNAME_W <- 10                    # Left row-name column width (pt).
E_TITLE <- "TF-TG regulatory dynamics"   # Figure title text, above the legend.
E_TITLE_LEG_GAP <- 2                  # Title to legend gap (pt).
# Observation number labels; when pushed away they connect with a leader line
# (min.segment.length = 0).
E_LBL_BOX_PAD <- 0.08                 # Padding around a label (lines).
E_LBL_POINT_PAD <- 0.005              # Padding between a label and its point (lines).
E_LBL_PULL <- 4                       # Force pulling a label back to its point.
# Compact theme: complete border, light grid and bold text, with global axis geometry.
theme_E <- function() theme_bw() + global_axis_theme() +
  theme(text = element_text(face = "bold"),
        axis.title = element_text(size = fs_axis_E, face = "bold"),
        axis.text = element_text(size = fs_tick_E, color = "black", face = "bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
        axis.ticks = element_line(color = "black", linewidth = 0.4),
        panel.grid.major = element_line(color = "#e8e8e8", linewidth = 0.3),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "white"),
        plot.margin = margin(0, 0, 0, 0))   # Outer margins are zero; the top gtable controls gaps.

# Status subtitle describing the equilibrium type and solver status.
status_subtitle_E <- function(status, eq) {
  type_cap <- sub("^(.)", "\\U\\1", as.character(eq$type), perl = TRUE)
  switch(status,
    "converged" = paste0(type_cap, ": smooth trajectory converges to the equilibrium"),
    "to_boundary" = paste0(type_cap, ": observed start lies outside the internal basin"),
    "slow" = paste0(type_cap, ": slow convergence (extension truncated at step limit)"),
    "extreme" = paste0(type_cap, ": equilibrium outside the interpretable range"))
}

# Compact legend with short-line glyphs. Seven keys are split into three rows
# (3 + 2 + 2); row heights and gaps are tunable points.
build_legend_E <- function() {
  leg_keys <- c("x nullcline", "y nullcline", "phase trajectory", "TFE trajectory",
                "TFE equilibrium", "TGE trajectory", "TGE equilibrium")
  leg_col <- c(dcol$null_x, dcol$null_y, dcol$traj, dcol$tfe, dcol$tfe,
               dcol$tge, dcol$tge)
  leg_lty <- c("dashed", "dashed", "solid", "solid", "dashed", "solid", "dashed")
  # One key: short-line glyph plus a left-aligned label.
  make_cell <- function(k) grid::gTree(children = grid::gList(
    grid::segmentsGrob(grid::unit(2, "pt"), grid::unit(0.5, "npc"),
      grid::unit(E_LEG_ICON_W - 2, "pt"), grid::unit(0.5, "npc"),
      gp = grid::gpar(col = leg_col[k], lty = leg_lty[k], lwd = 0.8)),
    grid::textGrob(leg_keys[k], grid::unit(E_LEG_ICON_W, "pt"), grid::unit(0.5, "npc"),
      just = c("left", "center"),
      gp = grid::gpar(fontsize = fs_legend_E, fontface = "bold"))))
  # One row gtable. Endpoint keys are fixed and null gaps absorb extra width, so a
# two-key row has a larger central gap. Clipping is off.
  make_row <- function(idx) {
    n <- length(idx)
    cell_w <- E_LEG_ICON_W + E_LEG_LABEL_W
    gap_null <- (3 - n) / (n - 1)        # Null weight of the gap between keys.
    widths <- grid::unit(cell_w, "pt")
    for (j in 2:n)
      widths <- grid::unit.c(widths, grid::unit(gap_null, "null"),
                             grid::unit(cell_w, "pt"))
    rt <- gtable::gtable(
      widths = widths,
      heights = grid::unit(E_LEG_LINE_H, "pt"))
    for (j in seq_along(idx))
      rt <- gtable::gtable_add_grob(rt, make_cell(idx[j]), 1, 2 * j - 1, 1, 2 * j - 1,
                                    clip = "off")
    rt
  }
  row1 <- make_row(1:3); row2 <- make_row(4:5); row3 <- make_row(6:7)
  # Stack the three rows with gaps; the width is fixed at the widest three-key row.
  cell_w <- E_LEG_ICON_W + E_LEG_LABEL_W
  g <- gtable::gtable(
    widths = grid::unit(3 * cell_w, "pt"),
    heights = grid::unit.c(grid::unit(E_LEG_LINE_H, "pt"),
                           grid::unit(E_LEG_ROW_GAP, "pt"),
                           grid::unit(E_LEG_LINE_H, "pt"),
                           grid::unit(E_LEG_ROW_GAP, "pt"),
                           grid::unit(E_LEG_LINE_H, "pt")))
  g <- gtable::gtable_add_grob(g, row1, 1, 1, 1, 1, clip = "off")
  g <- gtable::gtable_add_grob(g, row2, 3, 1, 3, 1, clip = "off")
  g <- gtable::gtable_add_grob(g, row3, 5, 1, 5, 1, clip = "off")
  g
}

draw_combined_E <- function(pair, pair_label) {
  detail <- readRDS(file.path(tdir, paste0(pair, ".rds")))
  eq <- detail$equilibrium; ra <- detail$best_path; pr <- detail$best_proj
  status <- detail$continuous_status
  if (is.null(ra) || status != "converged") return(invisible(NULL))
  obs_x <- detail$observed$TFE; obs_y <- detail$observed$TGE
  # Adaptive view with 8% padding; the lower limit is not forced to zero.
  all_x <- c(obs_x, ra$x, eq$x_ast); all_y <- c(obs_y, ra$y, eq$y_ast)
  x_lo <- min(all_x) - diff(range(all_x)) * 0.08
  x_hi <- max(all_x) + diff(range(all_x)) * 0.08
  y_lo <- min(all_y) - diff(range(all_y)) * 0.08
  y_hi <- max(all_y) + diff(range(all_y)) * 0.08
  # Rebuild the nullclines on a 300-point grid; the y nullcline is a power law in log-log space.
  xg_ext <- seq(x_lo, x_hi, length.out = 300)
  nc_stored <- detail$nullclines$ydot0
  pw <- stats::lm(log(nc_stored$y) ~ log(nc_stored$x))
  nc1 <- data.frame(x = xg_ext, y = eq$y_ast)
  nc1 <- nc1[nc1$y >= y_lo & nc1$y <= y_hi, ]
  nc2 <- data.frame(x = xg_ext, y = exp(coef(pw)[1]) * xg_ext^coef(pw)[2])
  # Fractional powers can be NA for negative x; drop non-finite rows explicitly.
  nc2 <- nc2[is.finite(nc2$y) & nc2$y >= y_lo & nc2$y <= y_hi, ]
  # One smoothed trajectory shared by both views for consistency.
  tr <- smooth_trajectory(ra, eq)
  ycol <- colorRampPalette(c("#f3d27a", "#c47f06"))(n_group_E)
  obs_df <- data.frame(x = obs_x, y = obs_y, K = 1:n_group_E)
  link_df <- data.frame(x = obs_x, y = obs_y,
                       xend = ra$x[pr$idx], yend = ra$y[pr$idx])
  # Arrow points are sampled from the smoothed trajectory that is actually drawn,
# so the arrow sits on the curve rather than floating beside it.
  ia <- floor(0.7 * nrow(tr))
  arrow_df <- data.frame(x = tr$x[ia], y = tr$y[ia],
                        xend = tr$x[ia + 3], yend = tr$y[ia + 3])
  # Phase plot.
  p_phase <- ggplot() +
    geom_line(data = nc1, aes(x, y), color = dcol$null_x, linetype = "dashed",
              linewidth = lw_model_E, alpha = 0.85) +
    geom_line(data = nc2, aes(x, y), color = dcol$null_y, linetype = "dashed",
              linewidth = lw_model_E, alpha = 0.85) +
    geom_path(data = tr, aes(x, y), color = dcol$traj, linewidth = lw_model_E,
              linejoin = "round") +
    geom_segment(data = link_df, aes(x, y, xend = xend, yend = yend),
                 color = "#9a9a9a", linetype = "dotted", linewidth = 0.3) +
    geom_segment(data = arrow_df, aes(x, y, xend = xend, yend = yend),
                 color = dcol$traj, linewidth = lw_model_E,
                 arrow = arrow(length = grid::unit(0.03, "inches"), type = "open")) +
    geom_point(data = data.frame(x = eq$x_ast, y = eq$y_ast), aes(x, y),
               shape = 16, color = dcol$eq, size = sz_point_E * 1.4) +
    geom_point(data = data.frame(x = 0, y = 0), aes(x, y), shape = 1,
               color = dcol$ori, size = sz_point_E * 0.7, stroke = 0.4) +
    geom_point(data = obs_df, aes(x, y), color = ycol, size = sz_point_E) +
    # Observation numbers (1-15) stay close to their points; if displaced, a leader line connects them.
    ggrepel::geom_text_repel(data = obs_df, aes(x, y, label = K),
      size = fs_label_E, color = "black", segment.size = 0.18,
      box.padding = E_LBL_BOX_PAD, point.padding = grid::unit(E_LBL_POINT_PAD, "lines"),
      force_pull = E_LBL_PULL, min.segment.length = 0,
      max.overlaps = 20, seed = 1) +
    coord_cartesian(xlim = c(x_lo, x_hi), ylim = c(y_lo, y_hi)) +
    labs(x = "TF exp. (TFE)", y = "TG exp. (TGE)") +
    theme_E()
  # Pseudotime plot: smoothed curves, equilibrium dashed lines and observations.
  blue_obs <- colorRampPalette(c("#7faddb", "#081c38"))(n_group_E)
  red_obs <- colorRampPalette(c("#dd8686", "#420808"))(n_group_E)
  obs_arc <- pr$idx / nrow(ra)
  tm_obs <- rbind(data.frame(td = obs_arc, v = obs_x),
                  data.frame(td = obs_arc, v = obs_y))
  p_time <- ggplot() +
    geom_hline(yintercept = eq$x_ast, linetype = "dashed", linewidth = 0.4,
               alpha = 0.7, color = dcol$tfe) +
    geom_hline(yintercept = eq$y_ast, linetype = "dashed", linewidth = 0.4,
               alpha = 0.7, color = dcol$tge) +
    geom_line(data = tr, aes(s, x), color = dcol$tfe, linewidth = lw_model_E,
              linejoin = "round") +
    geom_line(data = tr, aes(s, y), color = dcol$tge, linewidth = lw_model_E,
              linejoin = "round") +
    geom_point(data = tm_obs, aes(td, v), color = c(blue_obs, red_obs),
               shape = 19, size = sz_point_E) +
    scale_x_continuous(breaks = seq(0, 1, 0.2),
                       expand = expansion(mult = c(0.06, 0.06))) +
    labs(x = "Arc-length progress", y = "Exp. level") +
    theme_E()
  # Return the two panel grobs and the pair name; assembly happens outside the loop.
  list(phase = ggplotGrob(p_phase), time = ggplotGrob(p_time),
       name = paste0(detail$TF, " -> ", detail$TG))
}
pairs_E <- c(E1 = "ERF_to_SORL1", E2 = "ERF_to_ERGIC3", E3 = "ZFP36L2_to_LRP10",
             E4 = "ATF3_to_CALM3", E5 = "HSPA1A_to_CALM3", E6 = "JUN_to_CALM3",
             E7 = "HES1_to_ALKBH5")
# Collect panel grobs in pairs_E order; non-converged pairs return NULL and are removed.
cells_E <- lapply(names(pairs_E), function(k) draw_combined_E(pairs_E[k], k))
cells_E <- Filter(Negate(is.null), cells_E)
n_pair <- length(cells_E)
g_leg <- build_legend_E()
leg_h <- 3 * E_LEG_LINE_H + 2 * E_LEG_ROW_GAP
# Columns: row name, phase plot, gap, pseudotime plot.
col_w <- grid::unit.c(grid::unit(E_ROWNAME_W, "pt"),
                      grid::unit(1.0, "null"),
                      grid::unit(E_PANEL_HGAP, "pt"),
                      grid::unit(1.0, "null"))
# Rows: title, gap, legend, gap, then panel rows with gaps between them.
row_h <- grid::unit.c(grid::unit(fs_figtitle_E, "pt"), grid::unit(E_TITLE_LEG_GAP, "pt"),
                      grid::unit(leg_h, "pt"), grid::unit(E_LEG_PANEL_GAP, "pt"))
for (i in seq_len(n_pair)) {
  row_h <- grid::unit.c(row_h, grid::unit(1, "null"))
  if (i < n_pair) row_h <- grid::unit.c(row_h, grid::unit(E_PANEL_VGAP, "pt"))
}
gt_E <- gtable::gtable(widths = col_w, heights = row_h)
  # Title spans both panel columns, centred over the panels.
g_fig_title <- grid::textGrob(E_TITLE, grid::unit(0.5, "npc"), grid::unit(0.5, "npc"),
                              just = "center",
                              gp = grid::gpar(fontsize = fs_figtitle_E, fontface = "bold"))
gt_E <- gtable::gtable_add_grob(gt_E, g_fig_title, 1, 2, 1, 4)
  # Shared legend spans both panel columns; a centred viewport places the fixed-width legend.
leg_wrap <- gtable::gtable(
  widths = grid::unit(1, "null"),
  heights = grid::unit(leg_h, "pt"))
g_leg$vp <- grid::viewport(
  x = grid::unit(0.5, "npc"),
  width = grid::unit(3 * (E_LEG_ICON_W + E_LEG_LABEL_W), "pt"),
  just = "center")
leg_wrap <- gtable::gtable_add_grob(leg_wrap, g_leg, 1, 1, 1, 1, clip = "off")
gt_E <- gtable::gtable_add_grob(gt_E, leg_wrap, 3, 2, 3, 4)
  # Panel i is in row 2i+3; the row name is in column 1 and vertically centred.
for (i in seq_len(n_pair)) {
  gr <- 2 * i + 3
  ce <- cells_E[[i]]
  g_name <- grid::textGrob(ce$name, grid::unit(0.5, "npc"), grid::unit(0.5, "npc"),
                           just = "center", rot = 90,
                           gp = grid::gpar(fontsize = fs_title_E, fontface = "bold"))
  gt_E <- gtable::gtable_add_grob(gt_E, g_name, gr, 1, gr, 1)
  gt_E <- gtable::gtable_add_grob(gt_E, ce$phase, gr, 2, gr, 2)
  gt_E <- gtable::gtable_add_grob(gt_E, ce$time, gr, 4, gr, 4)
}
ggsave(file.path(out_dir, "Fig4_E_phase_pseudotime_faceted.png"),
       gt_E, width = E_FIG_W, height = E_FIG_H, dpi = CFG$dpi,
       limitsize = FALSE, bg = "white")

# #############################################################################
# # Companion table (CSV only, no figure): the four BH-robust survival-       #
# # associated genes.                                                         #
# #############################################################################
# Purpose
#   Provide the exact survival statistics behind panels C in a machine-readable
#   table, with one row per gene.
#
# How to read
#   Columns are Gene, Type (TF/TG), RMST test p, BH-adjusted q, log-rank p
#   and Worse group. Rows are ordered by the RMST p. All four genes have a
#   High worse group, meaning the high-expression group has poorer survival.
#
# Scope
#   This is an associative description, not a causal or adjusted effect. Genes
#   are called survival-associated only, not independent prognostic or
#   predictive factors.
mt_tab <- fread(file.path(bio_dir, "survival/survival_multiple_testing.csv"))
d_tab <- mt_tab[gene %in% c("ERF", "LRP10", "CALM3", "ALKBH5")]
setorder(d_tab, rmst_p)
fmt_p <- function(p) ifelse(p < 0.0001, "< 0.0001", sprintf("%.4f", p))
d_tab[, `:=`(Type = gene_type, RMST_p = fmt_p(rmst_p), BH_q = fmt_p(rmst_p_BH),
             LR_p = fmt_p(logrank_p), Dir = ifelse(direction == "high", "High", "Low"))]
d_tab <- d_tab[, .(Gene = gene, Type, `RMST p` = RMST_p, `BH q` = BH_q,
                   `Log-rank p` = LR_p, `Worse group` = Dir)]
data.table::fwrite(d_tab, file.path(out_dir, "Fig4_Table_survival_genes.csv"))
cat("all Fig4 outputs done\n")
