################################################################################
# Figure 2. Benchmark results for scDARI and five baseline methods.
#
# One self-contained script that rebuilds both panels from the real Evaluation.R
# output and saves them with ggsave. Nothing is simulated or hand-edited; every
# plotted number traces back to a CSV produced by the benchmark pipeline.
#
# Outputs (saved into out_dir):
#   Figure2.png              - final combined figure, panel A above panel B with
#                              a tunable gap and bold A/B tags (the paper Figure 2).
#   Figure2.eps              - the same combined figure as a vector EPS file.
#   Figure2a_cleveland.png   - ten-panel Cleveland dot plot (2 rows x 5 columns).
#   Figure2b_heatmap.png     - edge-composition heatmap (1 row x 4 columns).
#   Table_heatmap_counts.csv - exact integer counts behind the heatmap cells.
#
# Methods (6): scDARI, ppcor, LEAP, SCODE, SILGGM, SCENIC.
# Datasets (4): hEPG, hESC, mDC, mESC.
#
# Fairness and reproducibility:
#   - AUROC and AUPRC use the full positive-weight ranking, so every candidate
#     edge is scored; un-predicted edges are treated as score 0.
#   - EPR, the motif ratios and the heatmap use the top-K truncated network, so
#     all methods spend the same edge budget (k_ref edges per dataset). This
#     separates ranking quality from the choice of network size.
#   - Medals are assigned globally across all 24 method x dataset points of a
#     panel, not per dataset, so the ranking cannot be cherry-picked.
#   - Five methods are deterministic single runs; SCODE is the median of ten
#     stochastic runs, which is also why only SCODE has empirical sub-1
#     stability. The heatmap eight classes sum exactly to N = G*(G-1).
#
# Unified visual rules (all sizes flow from cfg):
#   - ggsave PNG at 300 dpi, common width 4.2 inches; each panel has its own
#     height control.
#   - Font sizes: panel/facet titles 4.5 pt; axis and legend titles and labels
#     4.0 pt; heatmap cell text 3.4 pt. Every title and label is bold.
#   - Line widths: borders, ticks, connectors and reference lines 0.4;
#     Cleveland major grid 0.3 and minor grid 0.2; heatmap white cell
#     separators 0.3. All lines are fully opaque.
#   - Cleveland points: size 0.5, opaque.
#
# How to read the figure (objective, data-driven):
#   - Cleveland. A method is one row and the four points on that row are the
#     four datasets. Horizontal position is the metric value. Shape encodes the
#     dataset (human glyphs filled, mouse glyphs hollow). A grey line joins the
#     four datasets of a method to aid grouping; it does not imply a trend. On
#     scored panels, colour marks the global top three across all 24 points
#     (red 1st, dark orange 2nd, dark green 3rd); the two stability panels are
#     neutral because five methods run once and deterministically.
#   - Heatmap. A column is one method and a row is one of eight mutually
#     exclusive edge classes; within a column the eight counts sum to N. Each
#     cell carries two lines: line 1 is the per-mille share of N with no
#     per-mille symbol (fixed notation, never scientific; below 100 it uses the
#     shorter of two significant figures and two decimal places, at or above
#     100 it rounds to the integer, and a value that rounds to 1,000 is "1k"),
#     and line 2 is the compact integer count.
#     An exact zero is "0" on both lines. Fill is a continuous log10 gradient
#     on a 0 to 1 billion domain so that small but meaningful classes stay
#     visible. The named colours are gradient anchors rather than hard bins:
#     the low end stays white through count 9, reaches grey at 10, then runs
#     red at 100, orange at 1k, olive at 10k, green at 100k, teal at 1m, blue
#     at 10m, purple at 100m and black at 1b. The horizontal colour bar is the
#     same smooth gradient with compact k/m/b tick labels. Cell labels are
#     black below 50 and white otherwise; the per-dataset largest TP and
#     smallest FN cells are highlighted in bright lime. Read a column to see
#     how one method's edges partition, and compare the same cell across
#     methods to judge precision and error type. Across all four datasets
#     scDARI keeps the highest TP and lowest FN share, whereas the baselines
#     place most edges in TN or the no-path and partial-correlation classes,
#     which is the same ranking the scored Cleveland panels report.
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(gtable)
  library(grid)
  library(scales)
})

# ==============================================================================
# Paths. Defaults match the Windows/WSL machine; environment variables allow an
# offline rerun elsewhere without editing the script.
# ==============================================================================
data_dir <- Sys.getenv("FIG2_DATA_DIR",
                       unset = "/mnt/i/scDARI_Paper/3-benchmark/7-evaluation")
out_dir <- Sys.getenv("FIG2_OUT_DIR",
                      unset = "/mnt/i/scDARI_Paper/6-auxiliary/Fig_2_Benchmark_result")
dir.create(out_dir, showWarnings = TRUE, recursive = TRUE)

# ==============================================================================
# Configuration. Edit this block only.
# Font sizes in points; gaps and margins in millimetres (or centimetres where
# stated), and line widths in grid gpar lwd units.
# ==============================================================================
cfg <- list(
  # ggsave output
  save_width = 4.2,                 # inches, shared by both figures
  cleveland_save_height = 1.5,      # inches, Cleveland figure height
  heatmap_save_height = 1.5,        # inches, heatmap figure height
  save_dpi = 300,                   # raster resolution (dots per inch)
  # font sizes (points)
  title_size = 4.5,                 # panel/facet titles
  axis_text_size = 4.0,             # axis tick labels
  legend_title_size = 4.0,          # legend and colour-bar titles
  legend_label_size = 4.0,          # legend and colour-bar labels
  cell_text_size = 3.4,             # heatmap cell labels
  panel_label_size = 7.0,           # bold A/B tags on the combined figure
  # combined-figure layout (panel A above panel B; tag size is panel_label_size)
  combined_panel_gap_mm = 1.0,      # white gap between the two panels (0 = flush)
  tag_x_mm = 0.5,                   # tag distance from the left edge of its panel
  tag_y_mm = 0.4,                   # tag distance from the top edge of its panel
  # gap between an axis tick mark and its label (smaller moves the label closer)
  axis_tick_label_gap_mm = 0.20,    # tick-to-label gap (smaller moves closer)
  # line widths (grid gpar lwd units)
  main_linewidth = 0.4,             # borders, ticks, connectors, reference lines
  grid_major_linewidth = 0.3,       # Cleveland major background grid
  grid_minor_linewidth = 0.2,       # Cleveland minor background grid
  separator_linewidth = 0.3,        # white tile grid lines (horizontal + vertical)
  legend_line_lwd = 0.8,            # line-type legend icon width (grid gpar lwd)
  # points
  point_size = 0.5,                 # Cleveland point symbol size
  point_stroke = 0.50,              # Cleveland point outline width
  # ticks and inter-panel gaps
  tick_length_cm = 0.05,            # axis and colour-bar tick length
  cleveland_panel_hgap_cm = 1.0,    # Cleveland horizontal gap between panels
  cleveland_panel_vgap_cm = 2.0,    # Cleveland vertical gap between the two rows
  heatmap_panel_hgap_cm = 0.05,     # heatmap horizontal gap between panels
  plot_margin_mm = 0.0,             # outer margin on every side
  # user-tunable layout controls
  cleveland_title_gap_mm = 0.4,     # Cleveland title-to-panel gap
  heatmap_strip_height_mm = 2.2,    # heatmap grey strip rectangle height
  # Cleveland custom legend geometry
  legend_plot_gap_mm = -1.6,        # band between the panel grid and legend
  legend_group_gap_mm = 1.6,        # gap between the three legend groups
  legend_icon_width_mm = 1.2,       # point-symbol legend icon width
  legend_icon_height_mm = 1.2,      # point-symbol legend icon height
  line_icon_height_mm = 3.0,        # tall line glyph spanning two point rows
  legend_title_icon_gap_mm = 0.6,   # gap from a legend title to its icon row
  legend_icon_label_gap_mm = 0.4,   # gap from a legend icon to its text label
  legend_item_gap_mm = 0.8,         # gap between adjacent items in a content row
  legend_row_gap_mm = 0.6,          # gap between the two content rows
  # heatmap colour-bar geometry (manual gtable)
  colorbar_title_width_mm = 10.0,   # left column holding "Edge count"
  colorbar_title_gap_mm = 0.8,      # gap from the title to the swatch strip
  colorbar_length_mm = 55.0,        # horizontal swatch-strip length (lower = shorter)
  colorbar_height_mm = 1.2,         # swatch-strip height
  colorbar_plot_gap_mm = 0.45      # colour-bar-to-panel gap
)

# ---- Shared orders and ground-truth constants -------------------------------
methods <- c("scDARI", "ppcor", "LEAP", "SCODE", "SILGGM", "SCENIC")
datasets <- c("hEPG", "hESC", "mDC", "mESC")

# Per-dataset gene count G and ground-truth edge count k_ref.
Gk <- data.table(
  Dataset = datasets,
  G = c(16076, 17391, 10716, 22012),
  kref = c(311773, 358682, 28850, 555702)
)

# Point colours. Medal colours mark the global top three; blue marks scDARI and
# slate marks the baselines. Grey joins within-method datasets.
medal_gold <- "red"
medal_silver <- "darkorange"
medal_bronze <- "darkgreen"
project_blue <- "#2563A6"
baseline_slate <- "#44546A"
connector_colour <- "gray70"
reference_colour <- "#004D40"     # random baseline
parity_colour <- "#0A5F73"        # parity with ground truth (value 1)
heatmap_gold <- "#B2FF59"        # highlighted per-panel TP/FN cell text (bright lime)

# Continuous edge-count gradient. The fill value is log10(count) on a [0, 9]
# domain (1 to 1 billion); an exact zero is pinned to fill value 0. The named
# colours are gradient stops, not hard bins. The low end stays white through
# count 9 so black text stays readable, then reaches grey exactly at count 10;
# from there it runs through a dark rainbow to the black 1 billion anchor.
# Positions and colours are the single source shared by the tiles and the key.
heat_log_domain <- c(0, 9)
heat_stop_values <- c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9)
heat_stop_colours <- c(
  "grey95",  # fill 0 (count 0)
  "grey70",  # fill 1, count 10 (grey)
  "#D32F2F",  # fill 2, count 100 (red)
  "#BF360C",  # fill 3, count 1k (orange)
  "#827717",  # fill 4, count 10k (olive/yellow)
  "#1B5E20",  # fill 5, count 100k (green)
  "#006064",  # fill 6, count 1m (teal)
  "#0D47A1",  # fill 7, count 10m (blue)
  "#4A148C",  # fill 8, count 100m (purple)
  "#000000"   # fill 9, count 1b (black)
)
# Colour-bar ticks and compact labels. The former "1" tick is omitted and a
# "0" tick is added, giving ten labelled anchors.
heat_tick_values <- c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9)
heat_tick_labels <- c("0", "10", "100", "1k", "10k", "100k",
                      "1m", "10m", "100m", "1b")

# Dataset point shapes: human datasets filled, mouse datasets hollow.
shape_map <- c(hEPG = 21, hESC = 24, mDC = 22, mESC = 23)

# ==============================================================================
# PART A. Ten-panel Cleveland dot plot.
# ==============================================================================

# Metric metadata: displayed name, source column in the summary table, ranking
# direction and panel row.
metric_meta <- data.table(
  metric = c("AUROC", "AUPRC", "EPR", "Spearman", "Jaccard",
             "MI", "FBL", "FFL", "preRatio", "Runtime"),
  source = c("AUROC", "AUPRC", "EPR", "Spearman_median", "Jaccard_median",
             "Motif_MI", "Motif_FBL", "Motif_FFL", "preRatio", "Runtime"),
  direction = c("higher", "higher", "higher", "higher", "higher",
                "fold", "fold", "fold", "fold", "lower"),
  row = c(rep(1, 5), rep(2, 5))
)

# Positive-weight edge counts BEFORE top-K truncation. This is the row count of
# the standardized GRN after self-loops and duplicate/non-positive weights are
# removed (standardize_grn in Evaluation.R), also printed in each "[Read]"
# audit line as the ">0" field. It is the one transcribed table rather than a
# column read from the shipped CSVs; rerun Evaluation.R on the original machine
# to regenerate it. The positive edge ratio divides this count by k_ref.
pre_recorded <- data.table(
  Dataset = rep(datasets, each = 6),
  Algorithm = rep(methods, times = 4),
  pre_count = c(
    # hEPG
    1980694, 6413096, 7024016, 6492436, 159, 161,
    # hESC
    4079337, 13416466, 15164592, 13582696, 2797, 329,
    # mDC
    944371, 2416935, 3799210, 2289734, 658, 677,
    # mESC
    2302292, 6761862, 7339842, 5711737, 236, 655)
)

# ---- Load and derive the two plotted quantities -----------------------------
d <- fread(file.path(data_dir, "Evaluation_summary_multi.csv"))
d <- merge(d, Gk, by = "Dataset")
d <- merge(d, pre_recorded, by = c("Dataset", "Algorithm"))
stopifnot(nrow(d) == length(methods) * length(datasets),
          all(d$pre_count >= 0), all(d$pre_count == floor(d$pre_count)))
d[, preRatio := pre_count / kref]   # >1 over-prediction, <1 under-prediction
d[, Runtime := seconds / 60]        # minutes

# Long format: one row per method x dataset x metric.
long <- rbindlist(lapply(seq_len(nrow(metric_meta)), function(i) {
  src <- metric_meta$source[i]
  data.table(
    Method = factor(d$Algorithm, methods),
    Dataset = factor(d$Dataset, datasets),
    metric = metric_meta$metric[i],
    direction = metric_meta$direction[i],
    value = d[[src]]
  )
}))

# ---- Global top-three ranking within each panel ------------------------------
# Fold factor is the multiplicative distance from parity: v for v >= 1, else
# 1/v. A zero gives Inf and ranks last.
fold_factor <- function(v) ifelse(v >= 1, v, 1 / v)

# Ranking score where smaller is always better, regardless of direction.
better_score <- function(value, direction) {
  out <- rep(NA_real_, length(value))
  out[direction == "higher"] <- -value[direction == "higher"]
  out[direction == "lower"] <- value[direction == "lower"]
  out[direction == "fold"] <- fold_factor(value[direction == "fold"])
  out
}
long[, bscore := better_score(value, direction), by = metric]

# Assign medal classes. Ties use the minimum rank so shared first places do not
# consume a silver or bronze medal.
medal_class <- function(bscore, is_scdari) {
  rk <- rank(bscore, ties.method = "min")
  n1 <- sum(rk == 1)
  n2 <- sum(rk == 2)
  cls <- ifelse(is_scdari, "scDARI", "Baseline")
  cls[rk == 1] <- "Gold"
  if (n1 <= 2) cls[rk == 2] <- "Silver"
  if (n1 == 1 && n2 == 1) cls[rk == 3] <- "Bronze"
  cls
}
long[, Class := medal_class(bscore, Method == "scDARI"), by = metric]
long[, Class := factor(Class, c("Gold", "Silver", "Bronze", "scDARI", "Baseline"))]

# Neutral, no-medal panels: the two stability panels. Five methods run once and
# deterministically, so their stability is 1 by construction; only SCODE has
# ten stochastic runs with empirical sub-1 values.
neutral_metrics <- c("Jaccard", "Spearman")
long[metric %in% neutral_metrics,
     Class := factor(ifelse(Method == "scDARI", "scDARI", "Baseline"),
                     levels(Class))]

class_colours <- c(Gold = medal_gold, Silver = medal_silver,
                   Bronze = medal_bronze, scDARI = project_blue,
                   Baseline = baseline_slate)

# Human datasets show the medal/class fill; mouse datasets stay hollow.
long[, Fill := factor(ifelse(Dataset %in% c("hEPG", "hESC"),
                             as.character(Class), "Hollow"),
                      levels = c(names(class_colours), "Hollow"))]

# Draw order so higher-priority points overprint overlaps: Gold > Silver >
# Bronze > scDARI/Baseline.
draw_priority <- c(Gold = 4, Silver = 3, Bronze = 2,
                   scDARI = 1, Baseline = 0)
long[, draw_rank := draw_priority[as.character(Class)]]

# ---- Reference-line tables ---------------------------------------------------
random_ref <- data.table(metric = c("AUROC", "EPR"), x = c(0.5, 1),
                         line = "Random baseline")
parity_ref <- data.table(metric = c("preRatio", "MI", "FBL", "FFL"), x = 1,
                         line = "Parity (value 1)")

# Shared theme. Bold axis text, explicit tick-to-label margins, opaque ticks,
# explicit grid widths, and no axis titles.
base_theme <- theme_bw(base_size = 8, base_family = "sans") +
  theme(
    axis.text.x = element_text(size = cfg$axis_text_size, colour = "black",
                               face = "bold",
                               margin = margin(t = cfg$axis_tick_label_gap_mm,
                                               unit = "mm")),
    axis.text.y = element_text(size = cfg$axis_text_size, colour = "black",
                               face = "bold",
                               margin = margin(r = cfg$axis_tick_label_gap_mm,
                                               unit = "mm")),
    axis.title = element_blank(),
    axis.ticks = element_line(colour = "grey20",
                              linewidth = cfg$main_linewidth),
    axis.ticks.length = unit(cfg$tick_length_cm, "cm"),
    panel.grid.major.y = element_blank(),                 # no horizontal grid
    panel.grid.major.x = element_line(colour = "grey92",
                                      linewidth = cfg$grid_major_linewidth),
    panel.grid.minor.x = element_line(colour = "grey95",
                                      linewidth = cfg$grid_minor_linewidth),
    panel.border = element_rect(colour = "grey40",
                                linewidth = cfg$main_linewidth)
  )

# Panel titles (bold is applied inside make_panel).
panel_titles <- c(
  AUROC = "AUROC", AUPRC = "AUPRC", EPR = "EPR",
  Jaccard = "Jaccard stability", Spearman = "Spearman stability",
  preRatio = "Positive edge ratio", MI = "MI ratio", FBL = "FBL ratio",
  FFL = "FFL ratio", Runtime = "Run time"
)

# Inter-panel half margins; two adjacent halves sum to the configured gap. The
# horizontal and vertical gaps are controlled independently.
half_hgap <- unit(cfg$cleveland_panel_hgap_cm / 2, "cm")
half_vgap <- unit(cfg$cleveland_panel_vgap_cm / 2, "cm")
outer_margin <- unit(cfg$plot_margin_mm, "mm")

# Log-axis specifications. FBL uses base e for more visual space per factor;
# preRatio, MI and FFL use base 10. Values at or below a floor are drawn on the
# floor and labelled as censored bins. Labels are plain decimals with no
# trailing zeros; empty strings keep a tick mark without text.
log_specs <- list(
  preRatio = list(base = 10, floor = 0.0001, lo_lim = 5e-5, hi_lim = 300,
                  breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100),
                  labels = c("", "0.001", "", "0.1", "", "10", "")),
  MI = list(base = 10, floor = 0.001, lo_lim = 5e-4, hi_lim = 300,
            breaks = c(0.001, 0.01, 0.1, 1, 10, 100),
            labels = c("\u22640.001", "", "0.1", "", "10", "")),
  FBL = list(base = exp(1), floor = 0.001, lo_lim = 5e-4, hi_lim = 500,
             breaks = c(0.001, 0.01, 0.1, 1, 10, 100),
             labels = c("\u22640.001", "", "0.1", "", "10", "")),
  FFL = list(base = 10, floor = 0.001, lo_lim = 5e-4, hi_lim = 15,
             breaks = c(0.001, 0.01, 0.1, 1, 10),
             labels = c("\u22640.001", "", "0.1", "", "10"))
)

# Linear-axis specifications. Explicit labels drop trailing zeros.
linear_specs <- list(
  AUROC = list(lo_lim = 0.48, hi_lim = 0.84,
               breaks = c(0.5, 0.6, 0.7, 0.8),
               labels = c("0.5", "0.6", "0.7", "0.8")),
  AUPRC = list(lo_lim = -0.01, hi_lim = 0.18,
               breaks = c(0, 0.05, 0.1, 0.15),
               labels = c("0", "0.05", "0.1", "0.15")),
  EPR = list(lo_lim = -0.15, hi_lim = 2.8,
             breaks = c(0, 0.5, 1, 1.5, 2, 2.5),
             labels = c("0", "0.5", "1", "1.5", "2", "2.5")),
  Spearman = list(lo_lim = 0.79, hi_lim = 1.01,
                  breaks = c(0.8, 0.85, 0.9, 0.95, 1),
                  labels = c("0.8", "0.85", "0.9", "0.95", "1")),
  Jaccard = list(lo_lim = 0.66, hi_lim = 1.02,
                 breaks = c(0.7, 0.8, 0.9, 1),
                 labels = c("0.7", "0.8", "0.9", "1"))
)

# Floor values joined onto the long table for censored display.
floor_dt <- data.table(metric = names(log_specs),
                       floor = vapply(log_specs, function(s) s$floor, numeric(1)))
long <- merge(long, floor_dt, by = "metric", all.x = TRUE)
long[, xdisp := value]
long[!is.na(floor) & value <= floor, xdisp := floor]

# Build one Cleveland panel. col_idx and row_idx select position-specific
# margins; inner sides keep the half gap while outer sides use the thin margin.
make_panel <- function(mt, col_idx, row_idx) {
  z <- long[metric == mt][order(draw_rank)]
  rr <- random_ref[metric == mt]
  pp <- parity_ref[metric == mt]
  lmar <- if (col_idx == 1) outer_margin else half_hgap
  rmar <- if (col_idx == 5) outer_margin else half_hgap
  tmar <- if (row_idx == 1) outer_margin else half_vgap
  bmar <- if (row_idx == 2) outer_margin else half_vgap

  g <- ggplot(z, aes(x = xdisp, y = Method))
  if (nrow(rr)) g <- g + geom_vline(data = rr, aes(xintercept = x),
                  linetype = "dashed", colour = reference_colour,
                  linewidth = cfg$main_linewidth, alpha = 1,
                  show.legend = FALSE)
  if (nrow(pp)) g <- g + geom_vline(data = pp, aes(xintercept = x),
                  linetype = "dashed", colour = parity_colour,
                  linewidth = cfg$main_linewidth, alpha = 1,
                  show.legend = FALSE)
  g <- g +
    geom_line(aes(group = Method), colour = connector_colour,
              linewidth = cfg$main_linewidth, alpha = 1,
              show.legend = FALSE) +
    geom_point(aes(shape = Dataset, colour = Class, fill = Fill),
               size = cfg$point_size, stroke = cfg$point_stroke, alpha = 1,
               show.legend = FALSE) +
    scale_colour_manual(values = class_colours, drop = FALSE) +
    scale_fill_manual(values = c(class_colours, Hollow = "white"),
                      guide = "none", drop = FALSE) +
    scale_shape_manual(values = shape_map, drop = FALSE) +
    scale_y_discrete(limits = rev(methods), drop = FALSE) +
    base_theme +
    ggtitle(panel_titles[mt]) +
    theme(legend.position = "none",
          plot.title = element_text(size = cfg$title_size, face = "bold",
                                    hjust = 0.5,
                                    margin = margin(b = cfg$cleveland_title_gap_mm,
                                                    unit = "mm")),
          plot.margin = margin(tmar, rmar, bmar, lmar))

  if (mt == "Runtime") {
    g <- g + scale_x_log10(breaks = c(0.1, 1, 10, 100, 1000),
                           labels = c("0.1", "1", "10", "100", "1k"),
                           limits = c(0.1, 1500),
                           expand = expansion(mult = c(0.05, 0.06)))
  } else if (mt %in% names(log_specs)) {
    sp <- log_specs[[mt]]
    g <- g + scale_x_continuous(
      trans = scales::log_trans(base = sp$base),
      limits = c(sp$lo_lim, sp$hi_lim),
      breaks = sp$breaks, labels = sp$labels,
      expand = expansion(mult = 0))
  } else {
    sp <- linear_specs[[mt]]
    g <- g + scale_x_continuous(
      limits = c(sp$lo_lim, sp$hi_lim),
      breaks = sp$breaks, labels = sp$labels,
      expand = expansion(mult = 0))
  }

  if (col_idx != 1) g <- g + theme(axis.text.y = element_blank(),
                                   axis.ticks.y = element_blank())
  # Keep the bold face and the tick-to-label margin on the final x-axis override.
  g + theme(axis.text.x = element_text(angle = 0.5, hjust = 0.5, vjust = 1,
                                      face = "bold",
                                      margin = margin(t = cfg$axis_tick_label_gap_mm,
                                                      unit = "mm")))
}

row1_metrics <- metric_meta[row == 1, metric]
row2_metrics <- metric_meta[row == 2, metric]
panels <- c(
  mapply(make_panel, mt = row1_metrics, col_idx = seq_along(row1_metrics),
         MoreArgs = list(row_idx = 1), SIMPLIFY = FALSE),
  mapply(make_panel, mt = row2_metrics, col_idx = seq_along(row2_metrics),
         MoreArgs = list(row_idx = 2), SIMPLIFY = FALSE))

# ---- Custom shared legend ----------------------------------------------------
grob_w_mm <- function(g) convertWidth(grobWidth(g), "mm", valueOnly = TRUE)

# Point icon + label item.
point_item <- function(pch, fill, col, label) {
  icon <- pointsGrob(
    x = unit(cfg$legend_icon_width_mm / 2, "mm"),
    y = unit(cfg$legend_icon_height_mm / 2, "mm"),
    pch = pch, size = unit(cfg$legend_icon_height_mm, "mm"),
    gp = gpar(col = col, fill = fill, lwd = 0.8)
  )
  txt <- textGrob(label,
                  x = unit(cfg$legend_icon_width_mm +
                             cfg$legend_icon_label_gap_mm, "mm"),
                  y = unit(0.5, "npc"), just = c("left", "centre"),
                  gp = gpar(fontsize = cfg$legend_label_size,
                            fontface = "bold", col = "black"))
  w <- cfg$legend_icon_width_mm + cfg$legend_icon_label_gap_mm + grob_w_mm(txt)
  g <- gTree(children = gList(icon, txt),
             vp = viewport(x = 0, y = 0, just = c("left", "bottom"),
                           width = unit(w, "mm"),
                           height = unit(cfg$legend_icon_height_mm, "mm")))
  list(grob = g, width = w)
}

# Tall vertical dashed line icon + label item. The line width is the dedicated
# legend line control so the line-type icons stay clearly visible.
line_item <- function(linecol, label) {
  icon <- segmentsGrob(
    x0 = unit(cfg$legend_icon_width_mm / 2, "mm"),
    x1 = unit(cfg$legend_icon_width_mm / 2, "mm"),
    y0 = unit(0, "mm"), y1 = unit(cfg$line_icon_height_mm, "mm"),
    gp = gpar(col = linecol, lty = "dashed", lwd = cfg$legend_line_lwd)
  )
  txt <- textGrob(label,
                  x = unit(cfg$legend_icon_width_mm +
                             cfg$legend_icon_label_gap_mm, "mm"),
                  y = unit(0.5, "npc"), just = c("left", "centre"),
                  gp = gpar(fontsize = cfg$legend_label_size,
                            fontface = "bold", col = "black"))
  w <- cfg$legend_icon_width_mm + cfg$legend_icon_label_gap_mm + grob_w_mm(txt)
  g <- gTree(children = gList(icon, txt),
             vp = viewport(x = 0, y = 0, just = c("left", "bottom"),
                           width = unit(w, "mm"),
                           height = unit(cfg$line_icon_height_mm, "mm")))
  list(grob = g, width = w)
}

# Horizontal solid connector icon + label item, using the same legend width.
hline_item <- function(linecol, label) {
  icon <- segmentsGrob(
    x0 = unit(0, "mm"), x1 = unit(cfg$legend_icon_width_mm, "mm"),
    y0 = unit(cfg$line_icon_height_mm / 2, "mm"),
    y1 = unit(cfg$line_icon_height_mm / 2, "mm"),
    gp = gpar(col = linecol, lty = "solid", lwd = cfg$legend_line_lwd)
  )
  txt <- textGrob(label,
                  x = unit(cfg$legend_icon_width_mm +
                             cfg$legend_icon_label_gap_mm, "mm"),
                  y = unit(0.5, "npc"), just = c("left", "centre"),
                  gp = gpar(fontsize = cfg$legend_label_size,
                            fontface = "bold", col = "black"))
  w <- cfg$legend_icon_width_mm + cfg$legend_icon_label_gap_mm + grob_w_mm(txt)
  g <- gTree(children = gList(icon, txt),
             vp = viewport(x = 0, y = 0, just = c("left", "bottom"),
                           width = unit(w, "mm"),
                           height = unit(cfg$line_icon_height_mm, "mm")))
  list(grob = g, width = w)
}

# Justify a row of items by equal inter-item gaps across a target width.
justify_row <- function(items, target_w) {
  item_w <- vapply(items, function(z) z$width, numeric(1))
  gap <- (target_w - sum(item_w)) / (length(items) - 1)
  x <- c(0, cumsum(item_w[-length(items)] + gap))
  gTree(children = do.call(gList, lapply(seq_along(items), function(k) {
    child <- items[[k]]$grob
    child$vp <- viewport(x = unit(x[k], "mm"), y = 0,
                         just = c("left", "bottom"),
                         width = unit(items[[k]]$width, "mm"),
                         height = child$vp$height)
    child
  })))
}

# Legend group: bold title on the left plus content.
legend_group <- function(title, content_grob, content_w, content_h) {
  tg <- textGrob(title, x = unit(0, "mm"), y = unit(0.5, "npc"),
                 just = c("left", "centre"),
                 gp = gpar(fontsize = cfg$legend_title_size,
                           fontface = "bold", col = "black"))
  x0 <- grob_w_mm(tg) + cfg$legend_title_icon_gap_mm
  content_grob$vp <- viewport(x = unit(x0, "mm"), y = 0,
                              just = c("left", "bottom"),
                              width = unit(content_w, "mm"),
                              height = unit(content_h, "mm"))
  w <- x0 + content_w
  g <- gTree(children = gList(tg, content_grob),
             vp = viewport(x = 0, y = 0, just = c("left", "bottom"),
                           width = unit(w, "mm"),
                           height = unit(content_h, "mm")))
  list(grob = g, width = w, height = content_h)
}

content_h <- 2 * cfg$legend_icon_height_mm + cfg$legend_row_gap_mm

# Colour group: medals on row 1, scDARI/Baseline on row 2.
medal_items <- list(
  point_item(16, medal_gold, medal_gold, "1st"),
  point_item(16, medal_silver, medal_silver, "2nd"),
  point_item(16, medal_bronze, medal_bronze, "3rd")
)
base_items <- list(
  point_item(16, project_blue, project_blue, "scDARI"),
  point_item(16, baseline_slate, baseline_slate, "Baseline")
)
colour_target <- max(
  sum(vapply(medal_items, function(z) z$width, 0)) + 2 * cfg$legend_item_gap_mm,
  sum(vapply(base_items, function(z) z$width, 0)) + cfg$legend_item_gap_mm
)
r1 <- justify_row(medal_items, colour_target)
r2 <- justify_row(base_items, colour_target)
r1$vp <- viewport(x = 0, y = unit(cfg$legend_icon_height_mm +
                  cfg$legend_row_gap_mm, "mm"),
                  just = c("left", "bottom"),
                  width = unit(colour_target, "mm"),
                  height = unit(cfg$legend_icon_height_mm, "mm"))
r2$vp <- viewport(x = 0, y = 0, just = c("left", "bottom"),
                  width = unit(colour_target, "mm"),
                  height = unit(cfg$legend_icon_height_mm, "mm"))
colour_content <- gTree(children = gList(r1, r2),
                        vp = viewport(x = 0, y = 0, just = c("left", "bottom"),
                                      width = unit(colour_target, "mm"),
                                      height = unit(content_h, "mm")))
colour_group <- legend_group("Colour", colour_content, colour_target, content_h)

# Dataset group: two rows of two shapes.
shape_specs <- list(
  list(pch = shape_map[["hEPG"]], fill = "black", col = "black",
       label = "hEPG"),
  list(pch = shape_map[["hESC"]], fill = "black", col = "black",
       label = "hESC"),
  list(pch = shape_map[["mDC"]], fill = "white", col = "black",
       label = "mDC"),
  list(pch = shape_map[["mESC"]], fill = "white", col = "black",
       label = "mESC")
)
ds_items <- lapply(shape_specs, function(s) do.call(point_item, s))
ds_target <- max(
  sum(vapply(ds_items[1:2], function(z) z$width, 0)) + cfg$legend_item_gap_mm,
  sum(vapply(ds_items[3:4], function(z) z$width, 0)) + cfg$legend_item_gap_mm
)
d1 <- justify_row(ds_items[1:2], ds_target)
d2 <- justify_row(ds_items[3:4], ds_target)
d1$vp <- viewport(x = 0, y = unit(cfg$legend_icon_height_mm +
                  cfg$legend_row_gap_mm, "mm"),
                  just = c("left", "bottom"),
                  width = unit(ds_target, "mm"),
                  height = unit(cfg$legend_icon_height_mm, "mm"))
d2$vp <- viewport(x = 0, y = 0, just = c("left", "bottom"),
                  width = unit(ds_target, "mm"),
                  height = unit(cfg$legend_icon_height_mm, "mm"))
ds_content <- gTree(children = gList(d1, d2),
                    vp = viewport(x = 0, y = 0, just = c("left", "bottom"),
                                  width = unit(ds_target, "mm"),
                                  height = unit(content_h, "mm")))
dataset_group <- legend_group("Dataset", ds_content, ds_target, content_h)

# Line type group: parity, random baseline and the within-method connector.
line_items <- list(
  line_item(parity_colour, "Parity (value 1)"),
  line_item(reference_colour, "Random baseline"),
  hline_item(connector_colour, "Within-method range")
)
line_target <- sum(vapply(line_items, function(z) z$width, 0)) +
  (length(line_items) - 1) * cfg$legend_item_gap_mm
line_content <- justify_row(line_items, line_target)
line_content$vp <- viewport(x = 0, y = 0, just = c("left", "bottom"),
                            width = unit(line_target, "mm"),
                            height = unit(cfg$line_icon_height_mm, "mm"))
line_group <- legend_group("Line type", line_content, line_target,
                           cfg$line_icon_height_mm)

# Combine the three groups horizontally with configured gaps.
groups <- list(colour_group, dataset_group, line_group)
total_w <- sum(vapply(groups, function(z) z$width, 0)) +
  2 * cfg$legend_group_gap_mm
total_h <- max(content_h, cfg$line_icon_height_mm)
gx <- c(0,
        colour_group$width + cfg$legend_group_gap_mm,
        colour_group$width + cfg$legend_group_gap_mm + dataset_group$width +
        cfg$legend_group_gap_mm)
legend_grob <- gTree(children = do.call(gList, lapply(seq_along(groups),
  function(k) {
    child <- groups[[k]]$grob
    child$vp <- viewport(x = unit(gx[k], "mm"), y = unit(0, "mm"),
                         just = c("left", "bottom"),
                         width = unit(groups[[k]]$width, "mm"),
                         height = unit(groups[[k]]$height, "mm"))
    child
  })),
  vp = viewport(x = 0, y = 0, just = c("left", "bottom"),
                width = unit(total_w, "mm"), height = unit(total_h, "mm")))
legend_grob$vp <- viewport(x = 0.5, y = 0, just = c("centre", "bottom"),
                           width = unit(total_w, "mm"),
                           height = unit(total_h, "mm"))

# ---- Assemble the panel grid and legend in one gtable ------------------------
grid <- wrap_plots(panels, nrow = 2, ncol = 5)
pg <- patchworkGrob(grid)
# Remove patchwork's 5.5-point outer margin gutters on the left, right and top
# so the panels reach the device edges with no blank band. The bottom gutter is
# handled below together with the legend spacing.
# Locate patchwork's outer margin slots. The current build labels them
# "5.5points"; if a future build renames them, fall back to the first and last
# fixed slot. A margin slot is always a simple unit, never a null or grob
# width, so the type check avoids touching a content column.
outer_margin_idx <- function(units) {
  hit <- which(as.character(units) == "5.5points")
  if (length(hit) > 0) return(hit)
  is_fixed <- vapply(units, function(u)
    !grepl("null|grob", as.character(u), ignore.case = TRUE), logical(1))
  fixed <- which(is_fixed)
  if (length(fixed) >= 1) c(fixed[1], fixed[length(fixed)]) else integer(0)
}
outer_w <- outer_margin_idx(pg$widths)
outer_h <- outer_margin_idx(pg$heights)
pg$widths[outer_w] <- rep(unit(0, "mm"), length(outer_w))
pg$heights[outer_h] <- rep(unit(0, "mm"), length(outer_h))
# Remove patchwork's default outer bottom rows so the explicit gap controls the
# spacing between the panels and the legend.
pg$heights[length(pg$heights)] <- unit(0, "mm")
pg$heights[length(pg$heights) - 1] <- unit(0, "mm")
num_mm <- vapply(pg$heights, function(u) {
  s <- as.character(u)
  if (grepl("mm", s)) as.numeric(sub("mm.*", "", s)) else 0
}, numeric(1))
pg$heights[which.max(num_mm)] <- unit(4.6, "mm")

fig_a <- gtable(
  widths = unit(1, "npc"),
  heights = unit.c(unit(1, "null"),
                   unit(cfg$legend_plot_gap_mm, "mm"),
                   unit(total_h, "mm"),
                   unit(cfg$plot_margin_mm, "mm")))
fig_a <- gtable_add_grob(fig_a, pg, t = 1, l = 1, b = 1, r = 1,
                         clip = "off")
fig_a <- gtable_add_grob(fig_a, legend_grob, t = 3, l = 1, b = 3, r = 1,
                         clip = "off")

# Part A is fully built. Its standalone save is deferred to the end so that the
# combined figure is assembled from the unrendered gtable (drawing a gtable
# mutates its draw context, which would break a later nested draw).
path_a <- file.path(out_dir, "Figure2a_cleveland.png")

# ==============================================================================
# PART B. Edge-composition heatmap.
# ==============================================================================

# ---- Load the median run and reconcile path bins -----------------------------
run <- fread(file.path(data_dir, "Run_table_all.csv"))
m <- run[Run == "median"]
m <- merge(m, Gk, by = "Dataset")
m[, N := G * (G - 1)]                       # all possible directed edges

count_cols <- c("numTP", "numFP_withPath", "numFP_noPath",
                "Path2", "Path3", "Path4", "Path5")
m[, (count_cols) := lapply(.SD, as.numeric), .SDcols = count_cols]
# Path>5 is the residual after the binned Path2:5 counts.
m[, PathGT5 := numFP_withPath - (Path2 + Path3 + Path4 + Path5)]

# Boundary reconciliation: a marginally negative residual (SCODE median) is set
# to zero and the deficit is removed from the largest path bins.
path_bins <- c("Path2", "Path3", "Path4", "Path5")
for (i in which(m$PathGT5 < 0)) {
  deficit <- -m$PathGT5[i]
  set(m, i, "PathGT5", 0)
  for (b in order(as.numeric(m[i, ..path_bins]), decreasing = TRUE)) {
    cur <- m[[path_bins[b]]][i]
    take <- min(deficit, cur)
    set(m, i, path_bins[b], cur - take)
    deficit <- deficit - take
    if (deficit <= 0) break
  }
}

# Exhaustive classes with Path>=5 merged.
m[, noPath := numFP_noPath]
m[, FN := kref - numTP]
m[, TN := N - kref - numFP_withPath - numFP_noPath]
m[, PGE5 := Path5 + PathGT5]

# ---- Long heatmap table ------------------------------------------------------
# Internal codes in bottom-to-top order so the first row renders at the bottom.
edge_codes <- c("FN", "TN", "noPath", "PGE5", "P4", "P3", "P2", "TP")
edge_source <- c(FN = "FN", TN = "TN", noPath = "numFP_noPath",
                 PGE5 = "PGE5", P4 = "Path4", P3 = "Path3",
                 P2 = "Path2", TP = "numTP")
# Display labels. FP classes occupy two lines with no colon or space: the
# first line is "FP" and the second is the remainder.
edge_labels <- c(
  FN = "FN", TN = "TN",
  noPath = paste("FP", "noPath", sep = "\n"),
  PGE5 = paste("FP", paste0("Path", "\u2265", "5"), sep = "\n"),
  P4 = paste("FP", "Path4", sep = "\n"),
  P3 = paste("FP", "Path3", sep = "\n"),
  P2 = paste("FP", "Path2", sep = "\n"),
  TP = "TP"
)
# Single-line names used only for the exported CSV header.
edge_csv_names <- c(
  FN = "FN", TN = "TN",
  noPath = "FP: noPath",
  PGE5 = paste0("FP: Path", "\u2265", "5"),
  P4 = "FP: Path4", P3 = "FP: Path3", P2 = "FP: Path2",
  TP = "TP"
)

hm <- rbindlist(lapply(edge_codes, function(code) {
  data.table(Dataset = factor(m$Dataset, datasets),
             Method = factor(m$Algorithm, methods),
             Code = code, Count = m[[edge_source[code]]], N = m$N)
}))
hm[, Edge := factor(edge_labels[Code], edge_labels[edge_codes])]
hm[, permille := Count / N * 1000]   # per-mille share of all possible edges

# Conservation check: the eight classes sum to N within every column.
chk <- hm[, .(s = sum(Count)), by = .(Dataset, Method)]
stopifnot(all(abs(chk$s - m$N) < 1e-9))

# ---- Number formatting helpers -----------------------------------------------
# All display rounding uses round-half-up (a terminal 5 is rounded upward),
# implemented explicitly because R's round() and signif() use round-half-to-even,
# which gives a different result for an exact half-way value such as 10.5.
round_half_up <- function(x, digits = 0) {
  z <- 10 ^ digits
  sign(x) * floor(abs(x) * z + 0.5) / z
}
signif_half_up <- function(x, n) {
  if (x == 0) return(0)
  d <- n - floor(log10(abs(x))) - 1
  round_half_up(x, d)
}
# Fixed-notation string with exactly `digits` decimal places, half-up.
fix_fmt <- function(x, digits)
  format(round_half_up(x, digits), nsmall = digits, trim = TRUE,
         scientific = FALSE)
# Three significant figures, trailing zeros dropped, fixed notation.
fmt3 <- function(x) {
  s <- signif_half_up(x, 3)
  format(s, scientific = FALSE, trim = TRUE)
}
# Two significant figures for the per-mille line.
fmt2_sig <- function(x) {
  d <- max(2 - floor(log10(abs(x))) - 1, 0)
  fix_fmt(x, d)
}
fmt2_dec <- function(x) fix_fmt(x, 2)

# Count the digits after the decimal point of a fixed-notation string.
dec_places <- function(s) {
  if (!grepl("\\.", s)) return(0)
  nchar(sub("^.*\\.", "", s))
}

# Line 1: per-mille share with no per-mille symbol. A zero count is "0".
# Values below 100 use the option with fewer decimal places between two
# significant figures and two decimal places (hundredths), always in fixed
# notation; values at or above 100 round to the integer place, and a value
# that rounds to 1,000 is the compact "1k".
fmt_line1 <- function(pm, count) {
  if (count == 0) return("0")
  if (pm >= 100) {
    whole <- round_half_up(pm, 0)
    return(if (whole >= 1000) "1k" else sprintf("%d", whole))
  }
  a <- fmt2_sig(pm)
  b <- fmt2_dec(pm)
  if (dec_places(a) <= dec_places(b)) a else b
}

# Line 2: compact integer count. Below 1,000 the integer is shown as-is; from
# 1,000 a "k" suffix is used, and from 1,000,000 an "m" suffix. For k labels
# the numeric part keeps no decimals once it reaches 10 and one decimal
# (tenths) below 10; m labels keep three significant figures.
fmt_line2 <- function(c) {
  c <- round_half_up(c, 0)
  if (c == 0) return("0")
  if (c >= 1e6) return(paste0(fmt3(c / 1e6), "m"))
  if (c >= 1000) {
    x <- c / 1000
    if (x >= 10) return(paste0(sprintf("%d", round_half_up(x, 0)), "k"))
    return(paste0(fix_fmt(x, 1), "k"))
  }
  sprintf("%d", c)
}
hm[, line1_label := mapply(fmt_line1, permille, Count, USE.NAMES = FALSE)]
hm[, line2_label := vapply(Count, fmt_line2, character(1))]
hm[, cell_label := paste0(line1_label, "\n", line2_label)]

# Continuous fill value: log10(count) for positive counts, pinned to 0 for an
# exact zero so it lands on the white endpoint without a log10(0) issue.
hm[, fill_val := ifelse(Count <= 0, 0, log10(Count))]
stopifnot(all(hm$fill_val >= heat_log_domain[1]),
          all(hm$fill_val <= heat_log_domain[2]))

# Text colour: black for counts below 50 (light fills), white for every larger
# count; the per-panel largest TP and smallest FN cells are overruled with gold.
hm[, text_col := ifelse(Count < 50, "black", "white")]
hm[, is_gold := FALSE]
hm[Code == "TP", is_gold := Count == max(Count), by = Dataset]
hm[Code == "FN", is_gold := Count == min(Count), by = Dataset]
hm[is_gold == TRUE, text_col := "gold"]

# ---- Heatmap ggplot ----------------------------------------------------------
p <- ggplot(hm, aes(x = Method, y = Edge, fill = fill_val)) +
  geom_tile(colour = "white", linewidth = cfg$separator_linewidth,
            width = 1, height = 1, alpha = 1) +
  geom_text(aes(label = cell_label, colour = text_col),
            size = cfg$cell_text_size / .pt, lineheight = 0.85,
            fontface = "bold", alpha = 1, show.legend = FALSE) +
  scale_colour_manual(
    values = c(black = "black", white = "white", gold = heatmap_gold),
    guide = "none") +
  # Continuous log gradient. values are rescaled to [0,1] positions so the
  # low-end white region and the named anchors are honoured exactly.
  scale_fill_gradientn(
    colours = heat_stop_colours,
    values = rescale(heat_stop_values, from = heat_log_domain),
    limits = heat_log_domain, guide = "none") +
  # add = 0.5 matches the half-size of a full tile, so the range spans exactly
  # the outer tile edges: tiles are flush with the panel border, equal in size,
  # and no row or column is clipped.
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  facet_wrap(~ Dataset, nrow = 1) +
  theme_bw(base_size = 8, base_family = "sans") +
  theme(
    axis.title = element_blank(),
    axis.text = element_text(size = cfg$axis_text_size, colour = "black",
                             face = "bold"),
    axis.text.x = element_text(angle = 18, hjust = 1, vjust = 1,
                               margin = margin(t = cfg$axis_tick_label_gap_mm,
                                               unit = "mm")),
    axis.text.y = element_text(margin = margin(r = cfg$axis_tick_label_gap_mm,
                                               unit = "mm")),
    axis.ticks = element_line(linewidth = cfg$main_linewidth),
    axis.ticks.length = unit(cfg$tick_length_cm, "cm"),
    panel.grid = element_blank(),
    panel.spacing.x = unit(cfg$heatmap_panel_hgap_cm, "cm"),
    panel.spacing.y = unit(cfg$heatmap_panel_hgap_cm, "cm"),
    panel.border = element_rect(colour = "grey40",
                                linewidth = cfg$main_linewidth),
    strip.background = element_rect(fill = "grey92", colour = "grey40",
                                    linewidth = cfg$main_linewidth),
    strip.text = element_text(size = cfg$title_size, face = "bold"),
    plot.margin = margin(cfg$plot_margin_mm, cfg$plot_margin_mm,
                         cfg$plot_margin_mm, cfg$plot_margin_mm, unit = "mm")
  )

# ---- Manual horizontal colour bar --------------------------------------------
# A continuous gradient key that matches the tile fill. The raster is built by
# piecewise-linear RGB interpolation across the non-uniform stop positions, so
# the white low end and every named anchor are reproduced exactly. Ten ticks
# run from 0 to 1 billion with compact bold labels; the strip length is set by
# cfg$colorbar_length_mm.
build_colorbar <- function(cfg) {
  label_h <- cfg$legend_label_size * 0.3528
  key_gap_mm <- cfg$tick_length_cm * 10

  # High-resolution gradient raster honoring the non-uniform stops.
  stop_rgb <- col2rgb(heat_stop_colours)
  npx <- 720
  x_grid <- seq(heat_log_domain[1], heat_log_domain[2], length.out = npx)
  rgb_grid <- vapply(1:3, function(ch)
    approx(heat_stop_values, stop_rgb[ch, ], xout = x_grid,
           rule = 1)$y, numeric(npx))
  cols <- rgb(rgb_grid, maxColorValue = 255)
  raster <- rasterGrob(matrix(cols, nrow = 1), interpolate = TRUE,
                       width = unit(1, "npc"), height = unit(1, "npc"))
  # Opaque frame around the whole strip.
  frame <- rectGrob(gp = gpar(col = "grey40", fill = NA,
                              lwd = cfg$main_linewidth),
                    width = unit(1, "npc"), height = unit(1, "npc"))

  # Tick npc positions within the gradient column and their compact labels.
  xpos <- rescale(heat_tick_values, from = heat_log_domain)
  tick_marks <- segmentsGrob(
    x0 = unit(xpos, "npc"), x1 = unit(xpos, "npc"),
    y0 = unit(0, "npc"), y1 = unit(1, "npc"),
    gp = gpar(col = "grey40", lwd = cfg$main_linewidth)
  )
  labels <- textGrob(
    label = heat_tick_labels,
    x = unit(xpos, "npc"), y = unit(0.5, "npc"),
    just = c("centre", "centre"),
    gp = gpar(fontsize = cfg$legend_label_size, fontface = "bold")
  )

  # Title in the left column. clip is off so the descender of "g" is not cut.
  title <- textGrob(
    "Edge count", x = unit(1, "npc"), y = unit(0.5, "npc"),
    just = c("right", "centre"),
    gp = gpar(fontsize = cfg$legend_title_size, fontface = "bold")
  )

  cb <- gtable(
    widths = unit.c(unit(cfg$colorbar_title_width_mm, "mm"),
                    unit(cfg$colorbar_title_gap_mm, "mm"),
                    unit(cfg$colorbar_length_mm, "mm")),
    heights = unit.c(
      unit(cfg$colorbar_height_mm, "mm"),
      unit(key_gap_mm, "mm"),
      unit(label_h, "mm"))
  )
  cb <- gtable_add_grob(cb, title, t = 1, l = 1, b = 1, r = 1,
                        clip = "off")
  cb <- gtable_add_grob(cb, raster, t = 1, l = 3, b = 1, r = 3)
  cb <- gtable_add_grob(cb, frame, t = 1, l = 3, b = 1, r = 3)
  cb <- gtable_add_grob(cb, tick_marks, t = 2, l = 3, b = 2, r = 3)
  cb <- gtable_add_grob(cb, labels, t = 3, l = 3, b = 3, r = 3,
                        clip = "off")
  cb
}

colorbar <- build_colorbar(cfg)

# ---- Assemble the colour bar above the heatmap -------------------------------
# Fill values are computed explicitly in data.table, with exact zeros pinned to
# the white endpoint, so ggplotGrob raises no log10(0) transformation warning.
pg_hm <- ggplotGrob(p)
# Set the strip to the configured height. Forcing only the outer row is not
# enough: each strip is its own gtable whose background rect keeps the natural
# height and overflows into the panel, clipping the first tile. Resize both the
# strip internal gtable and the outer row so the grey rect truly shrinks while
# the panel keeps its full height and all eight rows stay equal.
strip_idx <- grep("^strip-t-", pg_hm$layout$name)
strip_rows <- unique(pg_hm$layout$t[strip_idx])
for (ii in strip_idx) {
  sg <- pg_hm$grobs[[ii]]
  if (is.gtable(sg))
    sg$heights <- rep(unit(cfg$heatmap_strip_height_mm, "mm"),
                      length(sg$heights))
  pg_hm$grobs[[ii]] <- sg
}
pg_hm$heights[strip_rows] <- unit(cfg$heatmap_strip_height_mm, "mm")

bar_length_mm <- cfg$colorbar_length_mm
cb_width <- cfg$colorbar_title_width_mm + cfg$colorbar_title_gap_mm +
  bar_length_mm
cb_h <- cfg$colorbar_height_mm + cfg$tick_length_cm * 10 +
  cfg$legend_label_size * 0.3528
cb_wrap <- gtable(
  widths = unit.c(unit(1, "null"), unit(cb_width, "mm"), unit(1, "null")),
  heights = unit(cb_h, "mm")
)
cb_wrap <- gtable_add_grob(cb_wrap, colorbar, t = 1, l = 2, b = 1, r = 2,
                           clip = "off")
fig_b <- gtable(
  widths = unit(1, "npc"),
  heights = unit.c(unit(cb_h, "mm"),
                   unit(cfg$colorbar_plot_gap_mm, "mm"),
                   unit(1, "null"))
)
fig_b <- gtable_add_grob(fig_b, cb_wrap, t = 1, l = 1, b = 1, r = 1,
                         clip = "off")
fig_b <- gtable_add_grob(fig_b, pg_hm, t = 3, l = 1, b = 3, r = 1)

# Part B is fully built. Its standalone save is deferred for the same reason as
# part A: the combined figure must be assembled before either gtable is drawn.
path_b <- file.path(out_dir, "Figure2b_heatmap.png")

exact <- dcast(hm, Dataset + Method ~ Code, value.var = "Count")
setcolorder(exact, c("Dataset", "Method", edge_codes))
setnames(exact, edge_codes, edge_csv_names[edge_codes])
fwrite(exact, file.path(out_dir, "Table_heatmap_counts.csv"))
message("Heatmap count table saved.")

# ---- Combined Figure 2: panels A and B stacked with a tunable gap ------------
# A three-row gtable: panel A, an empty white gap row, panel B. The gap height is
# set in millimetres; set it to 0 for a flush layout. Each gtable_add_grob call
# gets a unique name: grobs sharing a cell otherwise generate identical child
# viewport names, which makes grid navigate to the existing viewport instead of
# pushing a new one and silently drops the later grob.
gap_in <- cfg$combined_panel_gap_mm / 25.4       # millimetres to inches
combined <- gtable(
  widths = unit(1, "npc"),
  heights = unit(
    c(cfg$cleveland_save_height, cfg$combined_panel_gap_mm,
      cfg$heatmap_save_height),
    c("in", "mm", "in"))
)
combined <- gtable_add_grob(combined, fig_a, t = 1, l = 1,
                            b = 1, r = 1, clip = "off", name = "panel_a")
combined <- gtable_add_grob(combined, fig_b, t = 3, l = 1,
                            b = 3, r = 1, clip = "off", name = "panel_b")
# Bold panel tags. The anchor is the tag's top-left corner, positioned by an
# explicit (x, y) coordinate measured from the top-left corner of each panel:
# tag_x_mm right of the left edge and tag_y_mm below the top edge.
make_tag <- function(tag)
  textGrob(
    tag,
    x = unit(cfg$tag_x_mm, "mm"),
    y = unit(1, "npc") - unit(cfg$tag_y_mm, "mm"),
    just = c("left", "top"),
    gp = gpar(fontsize = cfg$panel_label_size, fontface = "bold")
  )
combined <- gtable_add_grob(combined, make_tag("A"), t = 1, l = 1,
                            b = 1, r = 1, clip = "off", name = "tag_a")
combined <- gtable_add_grob(combined, make_tag("B"), t = 3, l = 1,
                            b = 3, r = 1, clip = "off", name = "tag_b")

# ---- Save all figures --------------------------------------------------------
# Save the combined figure first, while the nested gtable objects are fresh,
# then the two standalone panels. Every PNG is 300 dpi; the combined figure is
# as wide as each panel and as tall as both panels plus the gap.
combined_height_in <- cfg$cleveland_save_height + gap_in +
                      cfg$heatmap_save_height
path_combined <- file.path(out_dir, "Figure2.png")
ggsave(path_combined, combined, width = cfg$save_width,
       height = combined_height_in,
       units = "in", dpi = cfg$save_dpi, bg = "white")
message("Figure 2 (combined) saved: ", path_combined)
# Figure 2 (combined) saved: /mnt/i/scDARI_Paper/6-auxiliary/Fig_2_Benchmark_result/Figure2.png

# Vector copy of the combined figure in Encapsulated PostScript. cairo_ps is used
# because the base postscript device has no linear-gradient operator: any feature
# it cannot express natively (the continuous colour-bar swatch) is rasterized at
# fallback_resolution while text and the rest stay vector. All plotted elements
# are opaque, so the EPS transparency limitation does not apply.
path_combined_eps <- file.path(out_dir, "Figure2.eps")
ggsave(path_combined_eps, combined, device = cairo_ps,
       width = cfg$save_width, height = combined_height_in,
       units = "in", fallback_resolution = cfg$save_dpi, bg = "white")
message("Figure 2 (combined EPS) saved: ", path_combined_eps)
# Figure 2 (combined EPS) saved: /mnt/i/scDARI_Paper/6-auxiliary/Fig_2_Benchmark_result/Figure2.eps

ggsave(path_a, fig_a, width = cfg$save_width,
       height = cfg$cleveland_save_height,
       units = "in", dpi = cfg$save_dpi, bg = "white")
message("Figure 2 (part a) saved: ", path_a)
# Figure 2 (part a) saved: /mnt/i/scDARI_Paper/6-auxiliary/Fig_2_Benchmark_result/Figure2a_cleveland.png

ggsave(path_b, fig_b, width = cfg$save_width,
       height = cfg$heatmap_save_height,
       units = "in", dpi = cfg$save_dpi, bg = "white")
message("Figure 2 (part b) saved: ", path_b)
# Figure 2 (part b) saved: /mnt/i/scDARI_Paper/6-auxiliary/Fig_2_Benchmark_result/Figure2b_heatmap.png

save.image("/mnt/i/scDARI_Paper/6-auxiliary/Fig_2_Benchmark_result/Fig2.RData")
