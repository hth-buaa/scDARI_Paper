# =============================================================================
# scDARI - Figure 3 integrated method-analysis plotting script
# -----------------------------------------------------------------------------
# Purpose. Render every figure from the five method-analysis experiments in one
# run and save each as a 300 dpi PNG, with the shared style (canvas size, font
# sizes, tick length, line widths, point sizes, colours, margins and facet
# spacing) controlled from a single global configuration below.
#
# Experiments and figure counts.
#   E1 feature contribution ........................ 3 figures
#   E2 feature redundancy .......................... 5 figures
#   E3 random-seed stability ....................... 6 figures
#   E4 sparsity robustness ......................... 5 figures
#   E5 parameter sensitivity ....................... 6 figures
# Total: 25 standalone PNG panels.
#
# Data integrity. Every plotted value is read from the saved CSV tables; no
# value is hard-coded, imputed or simulated. The model is never retrained here.
#
# Paths. Defaults match the WSL layout. Override the two roots with
# FIG3_ANALYSIS_ROOT / FIG3_FIG_ROOT, or override a single experiment with
# E1_IN_DIR ... E5_IN_DIR and E1_OUT_DIR ... E5_OUT_DIR.
# =============================================================================

# ---- 0. Packages ------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)  # Fast CSV input and tabular reshaping.
  library(ggplot2)     # All geoms, themes and the ggsave device.
  library(patchwork)   # E2 Fig. 1 heat-map + side-legend assembly.
})

# ---- 1. Paths ---------------------------------------------------------------

ANALYSIS_ROOT <- Sys.getenv(
  "FIG3_ANALYSIS_ROOT", "/mnt/i/scDARI_Paper/4-analyses")
FIG_ROOT <- Sys.getenv(
  "FIG3_FIG_ROOT", "/mnt/i/scDARI_Paper/6-auxiliary/Fig_3_Method_analysis")

# One input directory per experiment; E5 reads its exported results subfolder.
IN_DIR <- list(
  E1 = Sys.getenv("E1_IN_DIR",
                  file.path(ANALYSIS_ROOT, "1-feature_contribution_analysis")),
  E2 = Sys.getenv("E2_IN_DIR",
                  file.path(ANALYSIS_ROOT, "2-feature_redundancy_analysis")),
  E3 = Sys.getenv("E3_IN_DIR",
                  file.path(ANALYSIS_ROOT, "3-seed_stability_analysis")),
  E4 = Sys.getenv("E4_IN_DIR",
                  file.path(ANALYSIS_ROOT, "4-sparsity_robustness_analysis")),
  E5 = Sys.getenv("E5_IN_DIR",
                  file.path(ANALYSIS_ROOT,
                            "5-parameter_sensitivity_analysis/results"))
)

# One output directory per experiment; created on demand.
OUT_DIR <- list(
  E1 = Sys.getenv("E1_OUT_DIR", file.path(FIG_ROOT, "E1")),
  E2 = Sys.getenv("E2_OUT_DIR", file.path(FIG_ROOT, "E2")),
  E3 = Sys.getenv("E3_OUT_DIR", file.path(FIG_ROOT, "E3")),
  E4 = Sys.getenv("E4_OUT_DIR", file.path(FIG_ROOT, "E4")),
  E5 = Sys.getenv("E5_OUT_DIR", file.path(FIG_ROOT, "E5"))
)
lapply(OUT_DIR, dir.create, recursive = TRUE, showWarnings = TRUE)

# ---- 2. Global style configuration ------------------------------------------

CFG <- list(
  dpi = 300,                       # Every PNG is written at 300 dpi.

  # Font sizes in points.
  title_size = 4.5,                # Panel title.
  text_size  = 4.0,                # Axis titles/labels and legend titles/labels.
  label_size = 3.5,                # In-tile labels and all other labels.

  # Axis tick geometry.
  tick_len = 0.05,                 # Tick length ...
  tick_unit = "cm",                # ... in centimetres.

  # Facet spacing in centimetres (horizontal and vertical).
  facet_spacing = 0.1,

  # Outer plot margin in inches, equal on all four sides.
  plot_margin_in = 0.02,

  # Line widths (mm on the device). All lines are fully opaque (alpha = 1).
  lw = 0.4,                        # Borders, ticks, data lines, reference lines.
  grid_major_lw = 0.3,             # Background grid, major.
  grid_minor_lw = 0.2,             # Background grid, minor.
  median_lw = 0.4,                 # Box-plot median.
  legend_tick_lw = 0.3,            # Colour-bar / legend ticks and frame.
  split_lw = 0.3,                  # E2 Fig. 1 white triangle split and frame.
  # E2 Fig. 1 dedicated line widths, kept separate so they do not alter the
  # shared split_lw used by other panels.
  e2_triangle_lw = 0.15,           # White triangle split line.
  e2_group_lw = 0.25,              # Black feature-group horizontal/vertical lines.

  # Point sizes (mm). Opaque unless an explicit alpha is listed.
  pt_big = 0.8,                    # E1 Fig. 3 and E5 Fig. 6.
  pt_mid = 0.5,                    # Radar, PCA, E3/E4 and E5 line panels.
  pt_small = 0.1,                  # Tiny scatter/outlier/jitter points.

  # Spacing controls (points unless noted). Small values keep the title, axis
  # titles and facet strips flush instead of leaving large gaps.
  title_gap = 0.5,                 # Plot-title bottom gap to the legend/plot.
  # Multi-line title line-height multiplier. Lower values tighten the gap
  # between title lines; one matches the single-line spacing.
  title_lineheight = 0.9,
  axis_title_gap = 0.4,            # Axis-title gap to the tick labels.
  # Tick-label gap to the tick marks in points. ggplot2's position-specific
  # axis text elements carry a default 2.2 pt gap; axis_text_margin_theme
  # replaces it with this value. Zero sits flush without touching; raise it to
  # move the labels outward, and a negative value risks overlapping the ticks.
  tick_label_gap = 0.8,
  # E2 Fig. 5 vertical gap between the four legend rows, in mm. 
  pca_legend_gap = 0.25,
  # E1 Fig. 2 external side legends. Row pitch sets the spacing inside each
  # legend; group gap sets the extra vertical space between the two legends.
  e1_legend_row_pitch = 0.2,
  e1_legend_group_gap = 0.4,
  e1_legend_gap = 0.5,              # Horizontal gap (points) between panels and legend.
  e1_legend_label_x = 0.20,         # Icon-to-label x offset inside the legend.
  e1_legend_main_w = 3.5,           # Relative patchwork width of the facet panels.
  e1_legend_w = 0.7,                # Relative patchwork width of the legend column.
  # Outer margin of the assembled patchwork, in points, applied through
  # plot_annotation. Zero fills the canvas edge to edge while keeping every
  # label; raise a value to add headroom on that side.
  e1_outer_t = 0,
  e1_outer_r = 0,
  e1_outer_b = 0,
  e1_outer_l = 0,
  strip_pad = 2.0,                 # Vertical padding inside the grey strip box.
  strip_pad_x = 1.2,               # Horizontal padding inside the strip box.
  strip_switch_pad = 0.02          # Extra strip padding in cm (grid/wrap).
)

# Dataset order shared by every panel.
DATASETS <- c("hEPG", "hESC", "mDC", "mESC")

# Colour-blind-safe dataset colours (Okabe-Ito subset), unified across all
# panels that assign one colour per dataset.
DS_COLOR <- c(hEPG = "#0072B2", hESC = "#D55E00",
              mDC  = "#009E73", mESC = "#CC79A7")

# ---- 3. Shared helpers ------------------------------------------------------

# Numeric labels without trailing-zero decimals: 1.00 -> "1", 0.50 -> "0.5".
# An exact zero is kept as "0" (the generic trim would otherwise erase it).
fmt_plain <- function(x) {
  vapply(x, function(z) {
    if (is.na(z)) return(NA_character_)
    if (z == 0) return("0")
    sub("\\.?0+$", "", format(z, trim = TRUE, scientific = FALSE))
  }, character(1))
}

# Equal outer margin on all four sides.
margin_all <- function(x = CFG$plot_margin_in) margin(x, x, x, x, "in")

# Base themes. Setting the root text element to bold makes every theme text
# child (titles, axis titles/labels, legend titles/labels, strips) inherit bold
# unless a panel explicitly overrides the face.
base_theme <- function()
  theme_bw(base_family = "sans") +
  theme(text = element_text(family = "sans", face = "bold")) +
  axis_text_margin_theme()
base_void <- function()
  theme_void(base_family = "sans") +
  theme(text = element_text(family = "sans", face = "bold"))

# Replace the default 2.2 pt gap on the position-specific axis text elements so
# tick labels sit flush to the tick marks. Only the axis-facing margin is set;
# bold face and size are inherited from the shared axis.text element.
axis_text_margin_theme <- function(g = CFG$tick_label_gap) theme(
  axis.text.x.bottom = element_text(margin = margin(t = g)),
  axis.text.x.top    = element_text(margin = margin(b = g)),
  axis.text.y.left   = element_text(margin = margin(r = g)),
  axis.text.y.right  = element_text(margin = margin(l = g)))

# Bold tick labels; the axis-facing gap is finalized by axis_text_margin_theme.
axis_label_el <- function()
  element_text(face = "bold", size = CFG$text_size)

# Bold panel title with a small bottom margin, so it sits flush to the legend
# or plot below. hjust controls centring (0.5) or right alignment (1).
title_text <- function(hjust = 0.5)
  element_text(face = "bold", size = CFG$title_size, hjust = hjust,
               margin = margin(b = CFG$title_gap))

# Axis titles with a small margin to the tick labels. The x title keeps a top
# margin and the y title a right margin, so the two stay close without touching.
axis_title_x <- function()
  element_text(face = "bold", size = CFG$text_size,
               margin = margin(t = CFG$axis_title_gap))
axis_title_y <- function()
  element_text(face = "bold", size = CFG$text_size,
               margin = margin(r = CFG$axis_title_gap))

# Compact facet strip: tight text padding shrinks the grey rectangle's height.
strip_text_el <- function()
  element_text(face = "bold", size = CFG$text_size,
               margin = margin(t = CFG$strip_pad, b = CFG$strip_pad,
                               l = CFG$strip_pad_x, r = CFG$strip_pad_x))
# Theme elements removing the extra strip padding for grid and wrap facets.
strip_pad_theme <- function()
  theme(strip.switch.pad.grid = unit(CFG$strip_switch_pad, "cm"),
        strip.switch.pad.wrap = unit(CFG$strip_switch_pad, "cm"))

# Canvas size (inches) for every saved panel, keyed by the output file name.
WIDTH_BASE <- 1.26
HEIGHT_BASE <- 1.14
HEIGHT_SCALE <- 0.85
SAVE <- list(
  # E1.
  Fig3_E1_1_jaccard_spearman_facets = list(width = WIDTH_BASE * 2, height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E1_2_radar_ranking           = list(width = WIDTH_BASE,     height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E1_3_permute_vs_block        = list(width = WIDTH_BASE,     height = HEIGHT_BASE * HEIGHT_SCALE),
  # E2.
  Fig3_E2_1_split_correlation            = list(width = WIDTH_BASE * 4/3, height = HEIGHT_BASE * 2 * HEIGHT_SCALE),
  Fig3_E2_2_uniqueness                   = list(width = WIDTH_BASE,       height = HEIGHT_BASE     * HEIGHT_SCALE),
  Fig3_E2_3_marginal_correlation_boxplot = list(width = WIDTH_BASE * 2/3, height = HEIGHT_BASE     * HEIGHT_SCALE),
  Fig3_E2_4_marginal_partial             = list(width = WIDTH_BASE * 2/3, height = HEIGHT_BASE     * HEIGHT_SCALE),
  Fig3_E2_5_pca                          = list(width = WIDTH_BASE,       height = HEIGHT_BASE     * HEIGHT_SCALE),
  # E3 (all default size).
  Fig3_E3_1_jaccard     = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E3_2_edge_count  = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E3_3_agreement   = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E3_4_strength_sd = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E3_5_error_ratio = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E3_6_degree_cv   = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  # E4 (all default size).
  Fig3_E4_1_edge_funnel    = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E4_2_tf_funnel      = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E4_3_sparsity_test  = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E4_4_termination    = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  Fig3_E4_5_prior_thinning = list(width = WIDTH_BASE, height = HEIGHT_BASE * HEIGHT_SCALE),
  # E5.
  Fig3_E5_1_edge_retention      = list(width = WIDTH_BASE,       height = HEIGHT_BASE *     HEIGHT_SCALE),
  Fig3_E5_2_strong_edge_margin  = list(width = WIDTH_BASE,       height = HEIGHT_BASE *     HEIGHT_SCALE),
  Fig3_E5_3_marginal_difference = list(width = WIDTH_BASE,       height = HEIGHT_BASE *     HEIGHT_SCALE),
  Fig3_E5_4_regulon_size        = list(width = WIDTH_BASE * 2/3, height = HEIGHT_BASE *     HEIGHT_SCALE),
  Fig3_E5_5_two_way_interaction = list(width = WIDTH_BASE * 4/3, height = HEIGHT_BASE * 2 * HEIGHT_SCALE),
  Fig3_E5_6_operating_window    = list(width = WIDTH_BASE * 2/3, height = HEIGHT_BASE *     HEIGHT_SCALE)
)

# Save one ggplot at its configured size as a 300 dpi PNG.
save_fig <- function(plot, name, out_dir) {
  s <- SAVE[[name]]
  ggsave(file.path(out_dir, paste0(name, ".png")), plot,
         width = s$width, height = s$height, units = "in", dpi = CFG$dpi)
}

# #############################################################################
# # E1 - FEATURE CONTRIBUTION ANALYSIS                                       #
# #############################################################################

# E1 asks whether the integrated edge score is driven by one feature source or
# supported jointly. Each source is perturbed (permutation / block) and the
# inferred network is compared with the unperturbed baseline. All values come
# from permutation_importance_long.csv.

# Feature-source levels, display labels and colours.
E1_GROUP_LEVELS <- c("dynamics", "iGRN", "TF_expr", "TG_expr")
E1_GROUP_LABELS <- c(dynamics = "Dynamics", iGRN = "iGRN",
                     TF_expr = "TF exp.", TG_expr = "TG exp.")
E1_GROUP_COLOUR <- c(dynamics = "#0072B2", iGRN = "#009E73",
                     TF_expr = "#D55E00", TG_expr = "#CC79A7")

# Treatment levels, display labels and colours (kept from the original script).
E1_TREAT_LEVELS <- c("permute", "block", "neutral")
E1_TREAT_LABELS <- c(permute = "Permute", block = "Block", neutral = "Neutral")
E1_TREAT_COLOUR <- c(permute = "#2b6cb0", block = "#c53030", neutral = "#2f855a")

# Load the per-replicate long table.
e1_raw <- fread(file.path(IN_DIR$E1, "permutation_importance_long.csv"))

# Reshape the two similarity metrics into one long column.
e1_long <- melt(
  e1_raw,
  id.vars = c("dataset", "cell_type", "group", "type", "b"),
  measure.vars = c("jaccard", "IS_spearman"),
  variable.name = "metric", value.name = "value")
# Lock logical factor orders so plots never fall back to alphabetical order.
e1_long[, dataset := factor(dataset, levels = DATASETS)]
e1_long[, group := factor(group, levels = E1_GROUP_LEVELS,
                          labels = E1_GROUP_LABELS)]
e1_long[, type := factor(type, levels = E1_TREAT_LEVELS)]
e1_long[, metric := factor(metric,
                           levels = c("jaccard", "IS_spearman"),
                           labels = c("Jaccard", "Spearman"))]

# Median + Q1 + Q3 for the stochastic replicated treatments.
e1_summ <- e1_long[type %in% c("permute", "block"),
                   .(med = median(value), q1 = quantile(value, 0.25),
                     q3 = quantile(value, 0.75)),
                   by = .(dataset, group, type, metric)]

# Neutral is one deterministic value per dataset x group x metric.
e1_neutral <- e1_long[type == "neutral",
                      .(med = median(value)),
                      by = .(dataset, group, metric)]

# Permute medians -> within-dataset ranks (rank 1 = highest median Spearman).
e1_perm_med <- e1_raw[type == "permute",
                      .(sp_med = median(IS_spearman)),
                      by = .(dataset, group)]
e1_perm_med[, rank := frank(sp_med, ties.method = "min"), by = dataset]
e1_perm_med[, dataset := factor(dataset, levels = DATASETS)]
e1_perm_med[, group := factor(group, levels = E1_GROUP_LEVELS)]

# Block medians joined to permute medians (8 points; TF/TG groups only).
e1_block_med <- e1_raw[type == "block",
                      .(bl_med = median(IS_spearman)),
                      by = .(dataset, group)]
e1_scatter <- merge(e1_perm_med, e1_block_med, by = c("dataset", "group"))
e1_scatter[, group := factor(group, levels = E1_GROUP_LEVELS,
                             labels = E1_GROUP_LABELS)]
# Correlations between the two permutation granularities.
e1_rho_spearman <- e1_scatter[, cor(sp_med, bl_med, method = "spearman")]
e1_rho_pearson  <- e1_scatter[, cor(sp_med, bl_med, method = "pearson")]

# =============================================================================
# E1 FIG. 1 - ranking radar (manual Cartesian geometry, no polar coordinate)
# -----------------------------------------------------------------------------
# Four angular axes are the datasets at top/right/bottom/left. Each closed
# polygon is a feature source. The radial scale runs 1 (inner) to 4 (outer);
# rank 1 maps to the outer ring. The number at a vertex is the rank itself.
# =============================================================================

# Radar geometry constants.
e1_r_max <- 4                 # Outer radius in internal plot units.
e1_zoom <- 1.32               # Radius multiplier; >1 enlarges the radar body.
e1_cat_dist <- 0.70           # Distance of dataset labels beyond the outer ring.
e1_side_drop <- 1.10          # Downward gap of horizontal-axis dataset labels.
e1_vert_left <- 0.60          # Leftward gap of vertical-axis dataset labels.
e1_value_offset <- 0.30       # Radial offset of rank labels from a vertex.
e1_value_tangent <- 0.30      # Tangential nudge keeping rank labels off spokes.
e1_fill_alpha <- 0.08         # Polygon fill transparency (lines stay opaque).

# Angles: hEPG top, hESC right, mDC bottom, mESC left.
e1_ang <- setNames(c(90, 0, 270, 180) * pi / 180, DATASETS)
e1_radar <- copy(e1_perm_med)
e1_radar[, theta := e1_ang[as.character(dataset)]]
e1_radar[, rad := (e1_r_max + 1 - rank) * e1_zoom]  # Rank 1 -> outer ring.
e1_radar[, x := rad * cos(theta)]
e1_radar[, y := rad * sin(theta)]
# Rank-label positions offset radially and tangentially.
e1_radar[, lx := (rad + e1_value_offset) * cos(theta) -
           e1_value_tangent * sin(theta)]
e1_radar[, ly := (rad + e1_value_offset) * sin(theta) +
           e1_value_tangent * cos(theta)]

# Concentric grid polygons (background grid, major line width).
e1_grid <- rbindlist(lapply(seq_len(e1_r_max), function(r)
  data.table(r = r, x = r * e1_zoom * cos(e1_ang),
             y = r * e1_zoom * sin(e1_ang))))
# Radial spokes from the origin.
e1_spokes <- data.table(x = e1_r_max * e1_zoom * cos(e1_ang),
                        y = e1_r_max * e1_zoom * sin(e1_ang))
# Dataset category labels.
e1_cat <- data.table(dataset = DATASETS,
                     x = (e1_r_max + e1_cat_dist) * e1_zoom * cos(e1_ang),
                     y = (e1_r_max + e1_cat_dist) * e1_zoom * sin(e1_ang),
                     hjust = 0.5, vjust = 0.5)
# Horizontal-axis labels sit just below the axis.
e1_cat[dataset %in% c("mESC", "hESC"),
       `:=`(x = e1_r_max * e1_zoom * cos(e1_ang[dataset]),
            y = -e1_side_drop * e1_zoom, vjust = 0)]
# Vertical-axis labels sit just to the left of the axis.
e1_cat[dataset %in% c("hEPG", "mDC"),
       `:=`(x = -e1_vert_left * e1_zoom,
            y = e1_r_max * e1_zoom * sin(e1_ang[dataset]), hjust = 1)]

# Manual lower-right legend: icon left, label right, no title.
e1_leg_icon_x <- 2.0 * e1_zoom * 0.95
e1_leg_gap <- 0.2 * e1_zoom
e1_leg <- data.table(entry = unname(E1_GROUP_LABELS[E1_GROUP_LEVELS]),
                     col = unname(E1_GROUP_COLOUR[E1_GROUP_LEVELS]),
                     icon_x = e1_leg_icon_x,
                     text_x = e1_leg_icon_x + e1_leg_gap,
                     y = seq(-2.0, by = -0.6,
                             length.out = length(E1_GROUP_LEVELS)) * e1_zoom)

e1_fig1 <- ggplot() +
  # Concentric background grid polygons.
  geom_polygon(data = e1_grid, aes(x = x, y = y, group = r),
               fill = NA, colour = grey(0.85),
               linewidth = CFG$grid_major_lw) +
  # Radial spokes.
  geom_segment(data = e1_spokes, aes(x = 0, y = 0, xend = x, yend = y),
               colour = grey(0.85), linewidth = CFG$grid_major_lw) +
  # Data polygons: opaque outline, translucent fill.
  geom_polygon(data = e1_radar,
               aes(x = x, y = y, group = group, colour = group, fill = group),
               alpha = e1_fill_alpha, linewidth = CFG$lw) +
  # Vertex points, mid size, opaque.
  geom_point(data = e1_radar, aes(x = x, y = y, colour = group),
             size = CFG$pt_mid, show.legend = FALSE) +
  # Rank numbers at vertices.
  geom_text(data = e1_radar, aes(x = lx, y = ly, label = rank, colour = group),
            fontface = "bold", size = CFG$text_size / .pt,
            show.legend = FALSE) +
  # Dataset category labels.
  geom_text(data = e1_cat, aes(x = x, y = y, label = dataset,
                               hjust = hjust, vjust = vjust),
            fontface = "bold", size = CFG$text_size / .pt) +
  # Manual lower-right legend icons and labels.
  geom_point(data = e1_leg, aes(x = icon_x, y = y), colour = e1_leg$col,
             size = CFG$pt_mid, show.legend = FALSE) +
  geom_text(data = e1_leg, aes(x = text_x, y = y, label = entry),
            colour = "black", fontface = "bold", hjust = 0,
            size = CFG$text_size / .pt, show.legend = FALSE) +
  # Suppress automatic guides; the manual legend is used.
  scale_colour_manual(values = E1_GROUP_COLOUR, guide = "none") +
  scale_fill_manual(values = E1_GROUP_COLOUR, guide = "none") +
  # coord_equal(xlim = c(-5.82, 5.82), ylim = c(-5.88, 6.52), expand = FALSE) +
  coord_equal(xlim = c(-6.4, 6.25), ylim = c(-5.88, 6.52), expand = FALSE) +
  # Title is drawn inside the coordinate system so it stays flush to the radar.
  annotate("text", x = 0, y = 6.315, label = "Importance rank",
           fontface = "bold", size = CFG$title_size / .pt) +
  base_void() +
  # Opaque white backgrounds replace the transparent void background.
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(0, 0, 0, 0, "in"))

save_fig(e1_fig1, "Fig3_E1_2_radar_ranking", OUT_DIR$E1)

# E1 Fig. 1 interpretation:
# - Angular axes are the four datasets; one closed polygon per feature source;
#   the printed number is the within-dataset rank (1-4), so outer = higher
#   importance. Values are ordinal ranks, not percentage shares, and are not
#   additive across sources.
# - Mean ranks are Dynamics 1.75, TF exp. 1.75, iGRN 2.75 and TG exp. 3.75.
#   Dynamics and TF exp. reach the outer ring on three datasets; the mDC axis
#   shows the documented exception where Dynamics drops to rank 4.

# =============================================================================
# E1 FIG. 2 - combined 2 x 4 facet panel
# -----------------------------------------------------------------------------
# Columns are datasets; rows are Jaccard / Spearman. One median point per
# treatment per feature source; dodged so co-located treatments move apart.
# A manual title-less treatment legend is drawn inside the mESC Spearman panel.
# =============================================================================

e1_dodge <- 0.4                 # Horizontal dodge width for treatments.
e1_whisker_lw <- 0              # Q1-Q3 linerange kept invisible as in original.

# One median row per treatment, stacking the three treatment frames.
e1_perm_pts <- e1_summ[type == "permute",
                       .(dataset, group, metric, type, med, q1, q3)]
e1_block_pts <- e1_summ[type == "block",
                       .(dataset, group, metric, type, med, q1, q3)]
e1_neu_pts <- copy(e1_neutral[, .(dataset, group, metric, med)])
e1_neu_pts[, `:=`(type = "neutral", q1 = NA_real_, q3 = NA_real_)]
e1_all_pts <- rbindlist(list(e1_perm_pts, e1_block_pts, e1_neu_pts),
                        fill = TRUE)
e1_all_pts[, type := factor(type, levels = E1_TREAT_LEVELS)]

# Per-row breaks and limits: Jaccard spans 0.96-1, Spearman spans 0.4-1.
e1_y_breaks <- function(l)
  if (l[1] < 0.9) seq(0.4, 1.0, 0.2) else seq(0.96, 1.0, 0.02)
e1_y_limits <- function(l)
  if (l[1] < 0.9) c(0.4, 1.0) else c(0.959, 1.001)

# External side legends. The treatment legend (coloured dots) sits above the
# feature-number key (1-4 mapped to feature-source names). Both share the same
# icon and label x coordinates, so their left edges align.
e1_leg_pitch <- CFG$e1_legend_row_pitch
e1_leg_gap <- CFG$e1_legend_group_gap

# Treatment legend rows, top to bottom.
e1_treat_leg <- data.table(
  entry = unname(E1_TREAT_LABELS[E1_TREAT_LEVELS]),
  col = unname(E1_TREAT_COLOUR[E1_TREAT_LEVELS]),
  y = seq(0, by = -e1_leg_pitch, length.out = length(E1_TREAT_LEVELS)))

# Feature-number legend rows start one group gap below the treatment legend.
e1_feat_start <- -(length(E1_TREAT_LEVELS) - 1) * e1_leg_pitch - e1_leg_gap
e1_feat_leg <- data.table(
  num = as.character(seq_along(E1_GROUP_LABELS)),
  entry = unname(E1_GROUP_LABELS[E1_GROUP_LEVELS]),
  y = e1_feat_start -
    seq(0, by = e1_leg_pitch, length.out = length(E1_GROUP_LABELS)))

# One legend grob: dots/numbers at x = 0, left-aligned names at x = 0.4.
e1_legend <- ggplot() +
  geom_point(data = e1_treat_leg, aes(x = 0, y = y), colour = e1_treat_leg$col,
             size = CFG$pt_big) +
  geom_text(data = e1_treat_leg, aes(x = CFG$e1_legend_label_x, y = y, label = entry),
            hjust = 0, fontface = "bold", size = CFG$text_size / .pt) +
  geom_text(data = e1_feat_leg, aes(x = 0, y = y, label = num),
            hjust = 0.5, fontface = "bold", size = CFG$text_size / .pt) +
  geom_text(data = e1_feat_leg, aes(x = CFG$e1_legend_label_x, y = y, label = entry),
            hjust = 0, fontface = "bold", size = CFG$text_size / .pt) +
  scale_x_continuous(limits = c(-0.2, 1.25), expand = expansion(0)) +
  scale_y_continuous(limits = c(e1_feat_start -
                                  (length(E1_GROUP_LEVELS) - 1) * e1_leg_pitch - 0.3, 0.4),
                     expand = expansion(0)) +
  coord_cartesian(clip = "off") +
  base_void() +
  theme(plot.margin = margin(0, 0, 0, CFG$e1_legend_gap))

e1_fig2 <- ggplot(e1_all_pts, aes(x = group, y = med, colour = type)) +
  # Q1-Q3 linerange (zero width, so retained but invisible as in original).
  geom_linerange(aes(ymin = q1, ymax = q3),
                 linewidth = e1_whisker_lw,
                 position = position_dodge(e1_dodge), na.rm = TRUE) +
  # Treatment median points, big size, opaque.
  geom_point(size = CFG$pt_big, shape = 16,
             position = position_dodge(e1_dodge), na.rm = TRUE) +
  # Rows = metrics, columns = datasets; free y scales; row labels switch left.
  facet_grid(metric ~ dataset, scales = "free_y", switch = "y") +
  scale_y_continuous(breaks = e1_y_breaks, limits = e1_y_limits,
                     labels = fmt_plain) +
  scale_colour_manual(values = E1_TREAT_COLOUR, guide = "none") +
  # Short numeric x labels; the right-side key maps them to feature names.
  scale_x_discrete(labels = as.character(seq_along(E1_GROUP_LEVELS))) +
  labs(x = NULL, y = NULL, title = "Perturbation similarity") +
  base_theme() +
  theme(plot.title = title_text(),
        # strip.text = strip_text_el(),
        strip.text = element_text(
          face = "bold", size = CFG$text_size,
          margin = margin(t = CFG$strip_pad / 2, b = CFG$strip_pad / 2,
                          l = CFG$strip_pad_x / 2, r = CFG$strip_pad_x / 2)),
        strip.background.y = element_blank(),
        strip.placement = "outside",
        axis.text = axis_label_el(),
        axis.text.x = element_text(face = "bold", size = CFG$text_size,
                                   angle = 0, hjust = 0.5,
                                   margin = margin(t = CFG$tick_label_gap)),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid.major = element_line(linewidth = CFG$grid_major_lw),
        panel.grid.minor = element_blank(),
        panel.spacing = unit(CFG$facet_spacing / 2, CFG$tick_unit),
        plot.margin = margin(0, 0, 0, 0)) +
  strip_pad_theme()

# Place the legend column to the right of the facet panels.
e1_combined <- e1_fig2 + e1_legend +
  plot_layout(ncol = 2, widths = c(CFG$e1_legend_main_w, CFG$e1_legend_w)) +
  # Outer margin must be set here; patchwork ignores component plot margins.
  plot_annotation(theme = theme(plot.margin = margin(
    t = CFG$e1_outer_t, r = CFG$e1_outer_r,
    b = CFG$e1_outer_b, l = CFG$e1_outer_l)))

save_fig(e1_combined, "Fig3_E1_1_jaccard_spearman_facets", OUT_DIR$E1)

# E1 Fig. 2 interpretation:
# - Columns are datasets; rows are Jaccard (top) and Spearman (bottom); the
#   x axis is the four feature sources; each point is a treatment median.
# - Jaccard stays within 0.96-1.00, so the retained edge set is largely
#   unchanged by any single-source perturbation; edge selection is supported
#   jointly rather than controlled by one source.
# - Spearman separates the sources more clearly: TF exp. and Dynamics move
#   lower (greater leverage) while TG exp. stays highest. High = close to the
#   baseline; these are marginal effects, not percentage contributions.

# =============================================================================
# E1 FIG. 3 - Block vs Permute median Spearman scatter
# -----------------------------------------------------------------------------
# One point per dataset x TF/TG group (8 points). X = Block median Spearman,
# Y = Permute median Spearman. The dashed identity line ends at (1, 1).
# Colour encodes the dataset; solid/open circles encode TF/TG. A six-row
# manual legend sits inside the panel.
# =============================================================================

e1_sc3 <- copy(e1_scatter)
e1_sc3[, dataset := factor(dataset, levels = DATASETS)]
e1_sc3[, grp_type := factor(ifelse(group == "TF exp.", "TF exp.", "TG exp."),
                            levels = c("TF exp.", "TG exp."))]
e1_axis_lower <- floor(min(c(e1_sc3$sp_med, e1_sc3$bl_med)) * 20) / 20

# Six-row manual legend: two shape rows then four dataset colour rows.
e1_l3 <- data.table(
  label = c("TF exp.", "TG exp.", "hEPG", "hESC", "mDC", "mESC"),
  col = c("grey50", "grey50",
          DS_COLOR["hEPG"], DS_COLOR["hESC"],
          DS_COLOR["mDC"], DS_COLOR["mESC"]),
  shape = c(16, 1, 16, 16, 16, 16),
  icon_x = 0.85, text_x = 0.868,
  y = seq(0.70, by = -0.034, length.out = 6))
# One point annotation per legend row.
e1_l3_points <- lapply(seq_len(nrow(e1_l3)), function(i)
  annotate("point", x = e1_l3$icon_x[i], y = e1_l3$y[i],
           colour = e1_l3$col[i], shape = e1_l3$shape[i],
           size = CFG$pt_mid))

e1_fig3 <- ggplot(e1_sc3,
                  aes(x = bl_med, y = sp_med,
                      colour = dataset, shape = grp_type)) +
  # Dashed identity reference line.
  annotate("segment", x = e1_axis_lower, y = e1_axis_lower,
           xend = 1, yend = 1, linetype = "dashed", colour = grey(0.4),
           linewidth = CFG$lw) +
  # Data points, big size, opaque.
  geom_point(size = CFG$pt_big, alpha = 1) +
  # Correlation annotation.
  annotate("text", x = e1_axis_lower + 0.01, y = 1 - 0.015,
           hjust = 0, vjust = 1, fontface = "bold",
           size = CFG$text_size / .pt,
           label = paste0("Spearman cor = ", sprintf("%.2f", e1_rho_spearman),
                          "\nPearson cor = ", sprintf("%.3f", e1_rho_pearson))) +
  scale_x_continuous(limits = c(e1_axis_lower, 1), expand = c(0, 0),
                     labels = fmt_plain) +
  scale_y_continuous(limits = c(e1_axis_lower, 1), expand = c(0, 0),
                     labels = fmt_plain) +
  # Unified dataset colours; automatic guides suppressed.
  scale_colour_manual(values = DS_COLOR, guide = "none") +
  scale_shape_manual(values = c("TF exp." = 16, "TG exp." = 1),
                     guide = "none") +
  labs(x = "Block median Spearman", y = "Permute median Spearman",
       title = "Permute vs Block") +
  e1_l3_points +
  geom_text(data = e1_l3, aes(x = text_x, y = y, label = label),
            fontface = "bold", hjust = 0,
            size = CFG$text_size / .pt, inherit.aes = FALSE) +
  base_theme() +
  theme(plot.title = title_text(),
        axis.title.x = axis_title_x(),
        axis.title.y = axis_title_y(),
        axis.text = axis_label_el(),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid.major = element_line(linewidth = CFG$grid_major_lw),
        panel.grid.minor = element_blank(),
        plot.margin = margin_all())

save_fig(e1_fig3, "Fig3_E1_3_permute_vs_block", OUT_DIR$E1)

# E1 Fig. 3 interpretation:
# - Each point is one dataset x TF/TG group; axes are Block (x) and Permute
#   (y) median Spearman, both bounded at 1. Points on the identity line mark
#   agreement between the two permutation granularities.
# - The points lie close to the line with perfect rank agreement (Spearman
#   cor = 1.00) and near-perfect linear agreement (Pearson cor = 0.998); Block
#   is slightly more conservative. This is a robustness check on the
#   permutation scheme, not an independent importance estimate.

message("E1 figures written to: ", OUT_DIR$E1)
# E1 figures written to: /mnt/i/scDARI_Paper/6-auxiliary/Fig_3_Method_analysis/E1

# #############################################################################
# # E2 - FEATURE REDUNDANCY ANALYSIS                                        #
# #############################################################################

# E2 asks whether the nine terminal features carry overlapping information.
# Five views triangulate the question: marginal vs partial correlation,
# reconstructability (uniqueness), the within/between pair distribution, the
# marginal-vs-partial scatter and the PCA eigen-spectrum. All values come from
# saved CSV matrices; the model is not retrained.

# Nine features in the fixed order used by every saved matrix.
e2_FEAT9 <- c("FG.theta_p_norm.R", "FG.Loss_norm.R", "FG.theta_i.R",
              "F.NZER.R", "F.NZEA.R", "F.EA.R",
              "G.NZER.R", "G.NZEA.R", "G.EA.R")
# Compact labels printed beside the numeric codes.
e2_FEAT_SHORT <- c("theta_p", "Loss", "theta_i",
                   "F.NZER", "F.NZEA", "F.EA",
                   "G.NZER", "G.NZEA", "G.EA")
# Biological source of each feature: dynamics (2), iGRN (1), TF (3), TG (3).
e2_GROUP_OF <- c(rep("dynamics", 2), "iGRN",
                 rep("TF_expr", 3), rep("TG_expr", 3))

# Read a square 9 x 9 matrix saved with a row-name column; column order is
# asserted so a reordered file cannot silently misalign a plot.
e2_read_square <- function(path) {
  m <- as.matrix(fread(path, drop = 1)[, e2_FEAT9, with = FALSE])
  storage.mode(m) <- "double"
  m
}

# Diverging fill scale: white at zero, cool negative, warm positive. The
# positive half is reused for the 0-1 uniqueness scale.
e2_ANCHOR_V <- c(-1, -0.75, -0.5, -0.25, 0, 0.25, 0.5, 0.75, 1)
e2_ANCHOR_C <- c("#4527a0", "#1a53b0", "#17a2b8", "#27ae60",
                 # "#ffffff",
                 "grey90",
                 "#f1c40f", "#e67e22", "#d63384", "#d62728")

# =============================================================================
# E2 FIG. 1 - 2 x 2 split-tile heat map (marginal vs partial)
# -----------------------------------------------------------------------------
# Each panel is one dataset. A tile's upper-left triangle carries the marginal
# Spearman correlation and its lower-right triangle the partial correlation.
# Diagonal tiles are full squares fixed at one. A manual feature list and a
# colour bar are stacked in the right column; black lines mark source groups.
# =============================================================================

# Build every tile as polygon rows, splitting off-diagonal tiles into two
# triangles and keeping diagonal tiles as full squares.
e2_tri_list <- list()
e2_pid <- 0L
for (ds in DATASETS) {
  tag <- paste0(ds, "_", ds)
  Rm <- e2_read_square(file.path(IN_DIR$E2,
                                 paste0(tag, "_1_marginal_correlation.csv")))
  Pc <- e2_read_square(file.path(IN_DIR$E2,
                                 paste0(tag, "_2_partial_correlation.csv")))
  for (i in seq_len(9)) for (j in seq_len(9)) {
    if (i == j) {
      e2_pid <- e2_pid + 1L
      e2_tri_list[[length(e2_tri_list) + 1]] <- data.table(
        dataset = ds, poly_id = e2_pid,
        px = c(i - .5, i - .5, i + .5, i + .5),
        py = c(j - .5, j + .5, j + .5, j - .5), value = 1)
    } else {
      e2_pid <- e2_pid + 1L
      e2_tri_list[[length(e2_tri_list) + 1]] <- data.table(
        dataset = ds, poly_id = e2_pid,
        px = c(i - .5, i - .5, i + .5),
        py = c(j - .5, j + .5, j + .5), value = Rm[j, i])
      e2_pid <- e2_pid + 1L
      e2_tri_list[[length(e2_tri_list) + 1]] <- data.table(
        dataset = ds, poly_id = e2_pid,
        px = c(i - .5, i + .5, i + .5),
        py = c(j - .5, j - .5, j + .5), value = Pc[j, i])
    }
  }
}
e2_tri_dt <- rbindlist(e2_tri_list)
e2_tri_dt[, dataset := factor(dataset, levels = DATASETS)]

# Source-group boundaries in tile coordinates (after positions 2, 3, 6).
e2_group_bound <- c(2.5, 3.5, 6.5)

# Heat-map block. The fill guide is drawn by hand in the top legend grob, and
# the title is added later through patchwork plot_annotation.
e2_p_heat <- ggplot(e2_tri_dt,
                    aes(x = px, y = py, fill = value, group = poly_id)) +
  # White polygon edges outline tiles and split the two triangles (0.15).
  geom_polygon(colour = "white", linewidth = CFG$e2_triangle_lw) +
  # Black source-group separators, full span (reference line width 0.25).
  geom_vline(xintercept = e2_group_bound, colour = "black",
             linewidth = CFG$e2_group_lw) +
  geom_hline(yintercept = e2_group_bound, colour = "black",
             linewidth = CFG$e2_group_lw) +
  facet_wrap(~ dataset, nrow = 2, ncol = 2) +
  scale_fill_gradientn(name = NULL, colours = e2_ANCHOR_C,
                       values = (e2_ANCHOR_V + 1) / 2,
                       limits = c(-1, 1), guide = "none") +
  scale_x_continuous(breaks = 1:9, labels = 1:9) +
  scale_y_continuous(breaks = 1:9, labels = 1:9) +
  # Fixed tile extents with a free aspect let the panels fill the tall device
  # instead of leaving a bottom gap.
  coord_cartesian(xlim = c(1, 9), ylim = c(1, 9)) +
  labs(x = NULL, y = NULL) +
  base_theme() +
  theme(strip.text = strip_text_el(),
        axis.text = axis_label_el(),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid = element_blank(),
        panel.spacing = unit(CFG$facet_spacing, CFG$tick_unit),
        plot.margin = margin_all()) +
  strip_pad_theme()

# Top legend geometry constants (all in a normalized 0-1 coordinate system).
e2_top_x0 <- 0.10              # Horizontal colour-bar left edge.
e2_top_x1 <- 0.90              # Horizontal colour-bar right edge.
e2_top_bar_y0 <- 0.78          # Colour-bar bottom edge.
e2_top_bar_y1 <- 0.96          # Colour-bar top edge.
e2_top_tick_y <- 0.64          # Tick-label baseline.
e2_top_key_y <- c(0.46, 0.27)  # Feature-key row baselines (two wrapped rows).

# Feature key split into two rows (5 + 4) so the nine code-name pairs fit the
# narrow device without a right-side column.
e2_key_lab <- paste0(1:9, " ", e2_FEAT_SHORT)
e2_key_rows <- list(1:5, 6:9)
e2_key_dt <- rbindlist(lapply(seq_along(e2_key_rows), function(k) {
  ix <- e2_key_rows[[k]]
  data.table(x = seq(0.1, 0.9, length.out = length(ix)),
             y = e2_top_key_y[k], lab = e2_key_lab[ix])
}))

# Horizontal colour-bar: 300 thin rectangles interpolated in Lab space.
e2_top_v <- seq(-1, 1, length.out = 300)
e2_top_hex <- rgb(colorRamp(e2_ANCHOR_C, space = "Lab")((e2_top_v + 1) / 2),
                  maxColorValue = 255)
e2_top_x <- (e2_top_x1 - e2_top_x0) / 2 * (e2_top_v + 1) + e2_top_x0
e2_top_rect <- data.table(xmin = head(e2_top_x, -1), xmax = tail(e2_top_x, -1),
                         ymin = e2_top_bar_y0, ymax = e2_top_bar_y1,
                         fill = head(e2_top_hex, -1))

# Tick marks and labels at 0.25 steps (tick line width 0.3; zero is now labelled).
e2_top_tick_v <- seq(-1, 1, 0.25)
e2_top_tick_x <- (e2_top_x1 - e2_top_x0) / 2 * (e2_top_tick_v + 1) + e2_top_x0
e2_top_tick_dt <- data.table(x = e2_top_tick_x, xend = e2_top_tick_x,
                             y = e2_top_bar_y0, yend = e2_top_bar_y0 - 0.065)
e2_top_tick_lab <- data.table(x = e2_top_tick_x, y = e2_top_tick_y,
                              lab = fmt_plain(e2_top_tick_v))

e2_p_top <- ggplot() +
  # Feature-key rows.
  geom_text(data = e2_key_dt, aes(x = x, y = y, label = lab),
            fontface = "bold", size = CFG$text_size / .pt) +
  # Horizontal colour-bar rectangles.
  geom_rect(data = e2_top_rect,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                fill = fill), show.legend = FALSE) +
  # Tick marks below the bar.
  geom_segment(data = e2_top_tick_dt,
               aes(x = x, xend = xend, y = y, yend = yend),
               colour = "black", linewidth = CFG$legend_tick_lw) +
  # Tick labels.
  geom_text(data = e2_top_tick_lab, aes(x = x, y = y, label = lab),
            fontface = "bold", size = CFG$label_size / .pt) +
  scale_fill_identity() +
  scale_x_continuous(expand = expansion(mult = 0)) +
  scale_y_continuous(expand = expansion(mult = 0)) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.18, 1)) +
  base_void() +
  theme(plot.margin = margin(0, 0, 0, 0))

# Stack the compact top legend above the heat map; one title spans both. Heights
# give the legend a small fixed share so the heat map keeps most of the device.
e2_fig1 <- e2_p_top / e2_p_heat +
  plot_layout(heights = c(1.0, 4.8)) +
  plot_annotation(title = "Marginal and partial feature correlations",
                  theme = theme(plot.title = title_text(),
                                plot.margin = margin(0)))

save_fig(e2_fig1, "Fig3_E2_1_split_correlation", OUT_DIR$E2)

# E2 Fig. 1 interpretation:
# - Each 2 x 2 panel is one dataset; axes are the nine numeric feature codes.
#   The upper-left triangle is the marginal Spearman correlation and the
#   lower-right triangle is the partial correlation, separated by a white line;
#   diagonal tiles are full squares because both correlations equal one.
# - The top legend maps each numeric code to its name and gives the shared
#   -1 to 1 colour scale. Matching colours inside a tile mean the surface
#   association survives conditioning; a paler lower-right triangle means it was
#   partly driven by the remaining features. Black lines at 2.5, 3.5 and 6.5
#   mark the four biological source groups.

# =============================================================================
# E2 FIG. 2 - uniqueness heat map with a cross-dataset Mean column
# -----------------------------------------------------------------------------
# Rows are features and columns are the four datasets plus their Mean. Tile
# colour is the uniqueness (the share the other eight cannot reconstruct);
# no colour bar is shown because the 0-1 scale is shared with Fig. 1.
# =============================================================================

e2_un <- fread(file.path(IN_DIR$E2, "uniqueness_all.csv"))
e2_un[, feature := factor(feature, levels = e2_FEAT9, labels = e2_FEAT_SHORT)]
e2_un[, dataset := factor(dataset, levels = DATASETS)]
# Unweighted cross-dataset mean; a descriptive summary, not a pooled estimate.
e2_mean_tbl <- e2_un[, .(uniqueness = mean(uniqueness)), by = feature]
e2_mean_tbl[, dataset := "Mean"]
e2_un2 <- rbindlist(list(e2_un, e2_mean_tbl), fill = TRUE)
e2_un2[, dataset := factor(dataset, levels = c(DATASETS, "Mean"))]
# White text on dark tiles and black text on light tiles.
e2_un2[, text_col := ifelse(uniqueness > 0.5, "white", "black")]

# Discrete y-axis separators; the rev axis puts position 1 at the bottom.
e2_un_group_bound <- c(3.5, 6.5, 7.5)

e2_fig2 <- ggplot(e2_un2, aes(x = dataset, y = feature, fill = uniqueness)) +
  # White tile borders (0.3).
  geom_tile(colour = "white", linewidth = CFG$split_lw) +
  # In-tile values at 3.5 pt. Two-digit percent labels (uniqueness x 100) keep
  # the narrow panel from overflowing; white text on dark tiles, black on light.
  geom_text(aes(label = as.character(round(uniqueness, digits = 2)),
                colour = text_col),
            fontface = "bold", size = CFG$label_size / .pt) +
  # Black source-group separators.
  geom_hline(yintercept = e2_un_group_bound, colour = "black",
             linewidth = CFG$lw - 0.1) +
  # Positive half of the diverging scale; no colour bar.
  scale_fill_gradientn(colours = e2_ANCHOR_C[e2_ANCHOR_V >= 0],
                       values = e2_ANCHOR_V[e2_ANCHOR_V >= 0],
                       limits = c(0, 1), guide = "none") +
  scale_colour_identity() +
  # Zero expansion and tile-edge limits remove the gap between tiles and border.
  scale_x_discrete(expand = expansion(0)) +
  scale_y_discrete(limits = rev, expand = expansion(0)) +
  coord_cartesian(xlim = c(0.5, 5.5), ylim = c(0.5, 9.5)) +
  labs(x = NULL, y = NULL, title = "Feature uniqueness") +
  base_theme() +
  theme(plot.title = element_text(size = CFG$title_size, hjust = 0.5,
                                  margin = margin(b = CFG$title_gap)),
        axis.text = axis_label_el(),
        # Rotate the five x labels so they stay legible in the narrow panel.
        axis.text.x = element_text(face = "bold", size = CFG$text_size,
                                   angle = 0, hjust = 0.5,
                                   margin = margin(t = CFG$tick_label_gap)),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
        panel.border = element_rect(linewidth = CFG$lw),
        plot.margin = margin_all())

save_fig(e2_fig2, "Fig3_E2_2_uniqueness", OUT_DIR$E2)

# E2 Fig. 2 interpretation:
# - Rows are features and columns are the four datasets plus their Mean. Tile
#   colour is the uniqueness; the in-tile labels are uniqueness x 100 (e.g.
#   98 = 0.98), white on dark tiles and black on light. Black lines mark the
#   four source groups.
# - The dynamics and iGRN features carry higher uniqueness while the six
#   expression features are largely reconstructable within their source; the
#   Mean column reports the level without smoothing away dataset exceptions.

# =============================================================================
# E2 FIG. 3 - within-group vs between-group box plots
# -----------------------------------------------------------------------------
# Each dataset has two boxes pooling the seven same-source pairs and the 29
# cross-source pairs. Marginal absolute Spearman correlation is used because
# the question is observed co-movement.
# =============================================================================

e2_box_list <- lapply(DATASETS, function(ds) {
  Rm <- e2_read_square(file.path(
    IN_DIR$E2, paste0(ds, "_", ds, "_1_marginal_correlation.csv")))
  ix <- which(upper.tri(Rm), arr.ind = TRUE)
  data.table(dataset = ds, value = abs(Rm[ix]),
             contrast = ifelse(e2_GROUP_OF[ix[, 1]] == e2_GROUP_OF[ix[, 2]],
                               "within", "between"))
})
e2_box_dt <- rbindlist(e2_box_list)
e2_box_dt[, dataset := factor(dataset, levels = DATASETS)]
e2_box_dt[, contrast := factor(contrast, levels = c("within", "between"))]

e2_fig3 <- ggplot(e2_box_dt, aes(x = dataset, y = value, fill = contrast)) +
  # Box and whiskers at 0.4, median at 0.5, tiny outliers at 0.1.
  geom_boxplot(linewidth = CFG$lw, width = 0.7,
               position = position_dodge(width = 0.65),
               median.linewidth = CFG$median_lw,
               outlier.size = CFG$pt_small) +
  annotate("text", x = 2.5, y = 1.00, label = "Within group",
           colour = "#c53030", size = CFG$text_size / .pt, fontface = "bold") +
  annotate("text", x = 2.5, y = -0.03, label = "Between group",
           colour = "#2b6cb0", size = CFG$text_size / .pt, fontface = "bold") +
  scale_fill_manual(values = c(within = "#c53030", between = "#2b6cb0"),
                    guide = "none") +
  scale_y_continuous(limits = c(-0.03, 1), breaks = seq(0, 1, 0.2),
                     labels = fmt_plain) +
  labs(x = NULL, y = "Absolute marginal correlation",
       title = "Within vs between\ngroups correlation") +
  base_theme() +
  theme(plot.title = element_text(size = CFG$title_size, hjust = 1,
                                  margin = margin(b = CFG$title_gap)),
        axis.text = axis_label_el(),
        axis.text.x = element_text(face = "bold", size = CFG$text_size,
                                   angle = 20, hjust = 1),
        axis.title.y = axis_title_y(),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid.major = element_line(linewidth = CFG$grid_major_lw),
        panel.grid.minor = element_line(linewidth = CFG$grid_minor_lw),
        plot.margin = margin_all())

save_fig(e2_fig3, "Fig3_E2_3_marginal_correlation_boxplot", OUT_DIR$E2)

# E2 Fig. 3 interpretation:
# - Each dataset has two boxes: the red within box pools the seven same-source
#   pairs and the blue between box the 29 cross-source pairs. The line is the
#   median, the box spans quartiles and the whiskers span 1.5 x IQR.
# - The within boxes sit well above the between boxes in every dataset, showing
#   the same ordering across systems rather than a single-dataset artefact.

# =============================================================================
# E2 FIG. 4 - marginal vs partial absolute correlation scatter
# -----------------------------------------------------------------------------
# All 144 feature pairs are pooled. Points on the identity line retain their
# association after conditioning; points below it lose shared-driver strength.
# =============================================================================

e2_pair_list <- lapply(DATASETS, function(ds) {
  tag <- paste0(ds, "_", ds)
  Rm <- e2_read_square(file.path(
    IN_DIR$E2, paste0(tag, "_1_marginal_correlation.csv")))
  Pc <- e2_read_square(file.path(
    IN_DIR$E2, paste0(tag, "_2_partial_correlation.csv")))
  ix <- which(upper.tri(Rm), arr.ind = TRUE)
  data.table(dataset = ds, marg = abs(Rm[ix]), part = abs(Pc[ix]),
             pairtype = ifelse(e2_GROUP_OF[ix[, 1]] == e2_GROUP_OF[ix[, 2]],
                               "within", "between"))
})
e2_pair_dt <- rbindlist(e2_pair_list)
e2_pair_dt[, pairtype := factor(pairtype, levels = c("within", "between"))]

# In-plot label positions in data coordinates; edit x/y to move each label.
# Between sits in the empty lower-right gap and Within above the diagonal.
e2_lab_between <- list(x = 0.25, y = 0.35)
e2_lab_within  <- list(x = 0.50, y = 0.77)

e2_fig4 <- ggplot(e2_pair_dt, aes(x = marg, y = part, colour = pairtype)) +
  # Identity reference line (0.4, dashed).
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = grey(0.5), linewidth = CFG$lw) +
  # Tiny opaque points at 0.1; between drawn first so within covers overlap.
  geom_point(data = e2_pair_dt[pairtype == "between"],
             size = CFG$pt_small, alpha = 1) +
  geom_point(data = e2_pair_dt[pairtype == "within"],
             size = CFG$pt_small, alpha = 1) +
  # No legend: the two bold in-plot labels identify the pair types instead.
  scale_colour_manual(values = c(within = "#c53030", between = "#2b6cb0"),
                      guide = "none") +
  # Bold in-plot labels matching the point colours.
  annotate("text", x = e2_lab_between$x, y = e2_lab_between$y,
           label = "Between", hjust = 0.5, vjust = 0.5,
           colour = "#2b6cb0", fontface = "bold",
           size = CFG$text_size / .pt) +
  annotate("text", x = e2_lab_between$x, y = e2_lab_between$y - 0.05,
           label = "group", hjust = 0.5, vjust = 0.5,
           colour = "#2b6cb0", fontface = "bold",
           size = CFG$text_size / .pt) +
  annotate("text", x = e2_lab_within$x, y = e2_lab_within$y,
           label = "Within", hjust = 0.5, vjust = 0.5,
           colour = "#c53030", fontface = "bold",
           size = CFG$text_size / .pt) +
  annotate("text", x = e2_lab_within$x, y = e2_lab_within$y - 0.05,
           label = "group", hjust = 0.5, vjust = 0.5,
           colour = "#c53030", fontface = "bold",
           size = CFG$text_size / .pt) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     labels = fmt_plain) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     labels = fmt_plain) +
  # Short titles keep every label inside the narrow 0.84 in device.
  labs(x = "Marginal correlation", y = "Partial correlation",
       title = "Marginal vs partial\ncorreations      ") +
  base_theme() +
  theme(plot.title = element_text(size = CFG$title_size, hjust = 1,
                                  margin = margin(b = CFG$title_gap)),
        axis.text = axis_label_el(),
        axis.title.x = axis_title_x(),
        axis.title.y = axis_title_y(),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid.major = element_line(linewidth = CFG$grid_major_lw),
        panel.grid.minor = element_line(linewidth = CFG$grid_minor_lw),
        # Legend removed; the in-plot labels carry the pair-type names.
        legend.position = "none",
        plot.margin = margin_all())

save_fig(e2_fig4, "Fig3_E2_4_marginal_partial", OUT_DIR$E2)

# E2 Fig. 4 interpretation:
# - Each point is one of 144 feature pairs pooled over the four datasets.
#   Points on the identity line retain association after conditioning; the
#   vertical distance to the line is the shared-driver component.
# - Within-group points hug the diagonal at high values while most
#   between-group points cluster low or collapse downward, the pair-level
#   mechanism behind the box separation in Fig. 3.

# =============================================================================
# E2 FIG. 5 - cumulative PCA variance with effective dimensionality
# -----------------------------------------------------------------------------
# PCA is fitted on standardized features. Effective dimensionality is the
# participation ratio ED = 1 / sum(variance_pct^2), the effective number of
# independent directions.
# =============================================================================

e2_pca_list <- lapply(DATASETS, function(ds) {
  x <- fread(file.path(IN_DIR$E2,
                       paste0(ds, "_", ds, "_6_pca_variance.csv")))
  x[, dataset := ds]
})
e2_pca_dt <- rbindlist(e2_pca_list)
e2_pca_dt[, dataset := factor(dataset, levels = DATASETS)]
e2_ed_tbl <- e2_pca_dt[, .(ED = 1 / sum(variance_pct^2)), by = dataset]
# Legend labels append the computed ED to each dataset name.
e2_ed_lab <- e2_ed_tbl[, setNames(
  paste0(dataset, " (", fmt_plain(round(ED, 2)), ")"), dataset)]

e2_fig5 <- ggplot(e2_pca_dt, aes(x = PC, y = cumulative, colour = dataset)) +
  # 90% reference line (0.4, dotted).
  geom_hline(yintercept = 0.9, linetype = "dotted",
             colour = grey(0.5), linewidth = CFG$lw) +
  # Data polyline at 0.4, opaque mid points at 0.5.
  geom_line(linewidth = CFG$lw) +
  geom_point(size = CFG$pt_mid, alpha = 1) +
  scale_colour_manual(name = NULL, breaks = DATASETS,
                      values = DS_COLOR, labels = e2_ed_lab) +
  scale_x_continuous(breaks = seq_len(9), labels = fmt_plain) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     # Fraction labels keep the gutter narrow enough to fit the
                     # ED legend inside the panel without clipping.
                     labels = fmt_plain) +
  labs(x = "Principal component", y = "Cumulative variance",
       title = "Cumulative PCA variance") +
  base_theme() +
  theme(plot.title = element_text(size = CFG$title_size, hjust = 0.5,
                                  lineheight = CFG$title_lineheight,
                                  margin = margin(b = CFG$title_gap)),
        axis.text = axis_label_el(),
        axis.title.x = axis_title_x(),
        axis.title.y = axis_title_y(),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid.major = element_line(linewidth = CFG$grid_major_lw),
        panel.grid.minor = element_line(linewidth = CFG$grid_minor_lw),
        # Transparent, frameless legend flush to the bottom-right corner.
        legend.position = c(0.98, 0.02),
        legend.justification = c(1, 0),
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        legend.key.size = unit(0, "mm"),
        legend.spacing = unit(0, "mm"),
        # Vertical gap between legend rows, calibrated to a 10% larger pitch.
        legend.key.spacing.y = unit(CFG$pca_legend_gap, "mm"),
        legend.text = element_text(size = CFG$text_size),
        plot.margin = margin_all())

save_fig(e2_fig5, "Fig3_E2_5_pca", OUT_DIR$E2)

# E2 Fig. 5 interpretation:
# - The x axis is the principal component and the y axis is cumulative
#   variance; the legend reports the effective dimensionality ED per dataset.
# - A few components reach the 90% line and ED is close to the four source
#   groups rather than one (fully redundant) or nine (fully independent), an
#   eigen-spectrum confirmation of the pair-level and uniqueness views.

message("E2 figures written to: ", OUT_DIR$E2)
# E2 figures written to: /mnt/i/scDARI_Paper/6-auxiliary/Fig_3_Method_analysis/E2

# #############################################################################
# # E3 - RANDOM-SEED STABILITY ANALYSIS                                     #
# #############################################################################

# E3 measures how much the inferred GRN changes across random seeds. Six panels
# cover edge-set Jaccard, edge-count deviation, per-regulon binary agreement,
# continuous-strength SD, seed variation relative to model error and node-degree
# CV. Each dataset is run under ten independent seeds (45 seed pairs after the
# seed_i < seed_j filter). Every value is read from the saved CSV tables; no
# extra run is simulated here.

e3_CLASS3 <- c("Unanimous edge", "Unanimous non-edge", "Disagreement")
# Two-word class labels wrap onto two lines.
e3_CLASS_LABEL <- c("Unanimous edge" = "Unanimous\nedge",
                    "Unanimous non-edge" = "Unanimous\nnon-edge",
                    "Disagreement" = "Disagreement")

# Load and stack the per-dataset frames.
e3_jac_rows <- list()
e3_edge_rows <- list()
e3_reg_rows <- list()
e3_deg_rows <- list()
for (ds in DATASETS) {
  jc <- fread(file.path(IN_DIR$E3, ds, "3_edge_set_pairwise_jaccard.csv"))
  e3_jac_rows[[ds]] <- jc[seed_i < seed_j, .(dataset = ds, jaccard)]

  ec <- fread(file.path(IN_DIR$E3, ds, "3b_edge_count.csv"))
  ec_mean <- mean(ec$n_edge)
  e3_edge_rows[[ds]] <- ec[, .(dataset = ds,
                               dev_pct = (n_edge - ec_mean) / ec_mean * 100)]

  rs <- fread(file.path(IN_DIR$E3, ds, "2_regulon_stability.csv"))
  e3_reg_rows[[ds]] <- rs[, .(dataset = ds, edge_seed_frac,
                              binary_fully_stable, theta_p_sd,
                              seed_vs_error_ratio)]

  dg <- fread(file.path(IN_DIR$E3, ds, "6_degree_stability.csv"))
  e3_deg_rows[[ds]] <- dg[!is.na(deg_cv), .(dataset = ds, deg_cv)]
}
e3_jac_dt <- rbindlist(e3_jac_rows)
e3_edge_dt <- rbindlist(e3_edge_rows)
e3_reg_dt <- rbindlist(e3_reg_rows)
e3_deg_dt <- rbindlist(e3_deg_rows)
invisible(lapply(list(e3_jac_dt, e3_edge_dt, e3_reg_dt, e3_deg_dt),
                 function(x) x[, dataset := factor(dataset, DATASETS)]))

# Shared box-plot layer: box/whiskers at 0.4, median at 0.5, no built-in
# outliers because the jitter layer draws every point once.
e3_box <- geom_boxplot(width = 0.7, linewidth = CFG$lw,
                       median.linewidth = CFG$median_lw,
                       outlier.shape = NA)
# Shared jitter: tiny points at 0.1 with alpha 0.1.
e3_jitter <- geom_jitter(width = 0.3, height = 0,
                         size = CFG$pt_small, alpha = 0.1)

# Shared theme for the five box-plot panels.
e3_box_theme <- function() {
  base_theme() +
    theme(plot.title = title_text(),
          axis.title.x = axis_title_x(),
          axis.title.y = axis_title_y(),
          axis.text = axis_label_el(),
          axis.ticks = element_line(linewidth = CFG$lw),
          axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
          panel.border = element_rect(linewidth = CFG$lw),
          panel.grid.major = element_line(linewidth = CFG$grid_major_lw),
          panel.grid.minor = element_line(linewidth = CFG$grid_minor_lw),
          legend.position = "none",
          plot.margin = margin_all())
}

# =============================================================================
# E3 PANEL 1 - pairwise edge-set Jaccard.
# =============================================================================

e3_p1 <- ggplot(e3_jac_dt, aes(dataset, jaccard, fill = dataset)) +
  e3_box + e3_jitter +
  scale_fill_manual(values = DS_COLOR, guide = "none") +
  scale_y_continuous(breaks = seq(0.95, 1, 0.01), labels = fmt_plain) +
  coord_cartesian(ylim = c(0.95, 1.002)) +
  labs(x = NULL, y = "Edge-set Jaccard", title = "Edge-set Jaccard") +
  e3_box_theme()
save_fig(e3_p1, "Fig3_E3_1_jaccard", OUT_DIR$E3)

# E3 Panel 1 interpretation:
# - Each box pools the pairwise Jaccard of ten seed edge sets; a box near one
#   with a short whisker is the favourable, stable pattern.

# =============================================================================
# E3 PANEL 2 - edge-count deviation from the dataset mean.
# =============================================================================

e3_p2 <- ggplot(e3_edge_dt, aes(dataset, dev_pct, fill = dataset)) +
  # Zero reference line (0.4, dashed).
  geom_hline(yintercept = 0, linetype = "dashed", colour = grey(0.4),
             linewidth = CFG$lw) +
  e3_box + e3_jitter +
  scale_fill_manual(values = DS_COLOR, guide = "none") +
  labs(x = NULL, y = "Edge-count deviation (%)",
       title = "Edge-count deviation") +
  e3_box_theme()
save_fig(e3_p2, "Fig3_E3_2_edge_count", OUT_DIR$E3)

# E3 Panel 2 interpretation:
# - Values are per-seed edge counts relative to the dataset mean; points on the
#   zero line mean the network size does not drift across seeds.

# =============================================================================
# E3 PANEL 3 - transposed binary decision agreement heatmap.
# Columns are datasets; rows are decision classes. Fill is the class fraction
# on a white-to-dark-green gradient; the colour bar sits between title and plot.
# =============================================================================

# Classify regulons and keep the full 4 x 3 grid so zero-count cells render.
e3_agree <- e3_reg_dt[, .N, by = .(dataset, binary_fully_stable,
                                   edge_seed_frac)]
e3_agree[, class := fifelse(!binary_fully_stable, "Disagreement",
                            fifelse(edge_seed_frac == 1, "Unanimous edge",
                                    "Unanimous non-edge"))]
e3_agree <- e3_agree[, .(N = sum(N)), by = .(dataset, class)]
e3_grid <- CJ(dataset = factor(DATASETS, DATASETS),
              class = factor(e3_CLASS3, e3_CLASS3))
e3_agree <- merge(e3_grid, e3_agree, by = c("dataset", "class"), all.x = TRUE)
e3_agree[is.na(N), N := 0L]
e3_agree[, class := factor(as.character(class), levels = e3_CLASS3)]
e3_agree[, dataset := factor(as.character(dataset), levels = DATASETS)]
e3_agree[, frac := N / sum(N), by = dataset]
# Reverse the class axis so the dominant unanimous-edge row sits at the top.
e3_agree[, y_class := factor(as.character(class), levels = rev(e3_CLASS3))]
# Two-line cell label: percentage above the raw count.
e3_agree[, pct_txt := as.character(signif(frac * 100, 2))]
e3_agree[, cell_lab := paste0(pct_txt, "%\n", N)]
# Black text on light cells, white on dark cells.
e3_agree[, text_color := fifelse(frac < 0.5, "black", "white")]

# Horizontal colour-bar guide placed above the panel.
e3_cb_guide <- guide_colorbar(
  title = NULL,
  barwidth = unit(1.4, "cm"), barheight = unit(0.16, "cm"),
  # frame.colour = "black", frame.linewidth = CFG$legend_tick_lw,
  # ticks = TRUE, ticks.colour = "black",
  # ticks.linewidth = CFG$legend_tick_lw,
  label = TRUE, label.position = "bottom",
  # Small top margin keeps the labels close under the bar.
  label.theme = element_text(size = CFG$label_size,
                             margin = margin(t = 1.0, unit = "pt")))

e3_p3 <- ggplot(e3_agree, aes(dataset, y_class, fill = frac)) +
  geom_tile(colour = "white", linewidth = CFG$split_lw) +
  geom_text(aes(label = cell_lab, color = text_color),
            fontface = "bold", size = CFG$label_size / .pt,
            lineheight = 1.1) +
  scale_fill_gradient(low = "lightcyan", high = "#1B7837",
                      breaks = seq(0, 1, 1), limits = c(0, 1),
                      guide = e3_cb_guide) +
  scale_color_manual(values = c(black = "black", white = "white"),
                     guide = "none") +
  scale_y_discrete(labels = e3_CLASS_LABEL) +
  labs(x = NULL, y = NULL, title = "Binary decision agreement") +
  base_theme() +
  theme(plot.title = element_text(size = CFG$title_size, face = "bold",
                                  hjust = 1,
                                  margin = margin(b = CFG$title_gap)),
        axis.text = axis_label_el(),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
        panel.border = element_rect(linewidth = CFG$lw),
        # Top colour bar, flush between the title and the panel.
        legend.position = "top",
        legend.justification = "center",
        legend.location = "panel",
        legend.margin = margin(0, 0, -10, 0, "pt"),
        plot.margin = margin_all())
save_fig(e3_p3, "Fig3_E3_3_agreement", OUT_DIR$E3)

# E3 Panel 3 interpretation:
# - Each column is one dataset and each row one decision class; the top line in
#   a cell is the percentage of regulons and the bottom line is the raw count.
#   Dark green marks a large unanimous-edge share; the disagreement row stays
#   near white.

# =============================================================================
# E3 PANEL 4 - across-seed strength SD.
# =============================================================================

e3_p4 <- ggplot(e3_reg_dt, aes(dataset, theta_p_sd, fill = dataset)) +
  e3_box + e3_jitter +
  scale_fill_manual(values = DS_COLOR, guide = "none") +
  labs(x = NULL, y = "Strength SD", title = "Strength SD") +
  e3_box_theme()
save_fig(e3_p4, "Fig3_E3_4_strength_sd", OUT_DIR$E3)

# E3 Panel 4 interpretation:
# - Values are the across-seed SD of the continuous strength; a tight box near
#   zero with a thin tail is the favourable pattern.

# =============================================================================
# E3 PANEL 5 - seed variation relative to model error.
# =============================================================================

e3_p5 <- ggplot(e3_reg_dt,
                aes(dataset, seed_vs_error_ratio, fill = dataset)) +
  # Ratio = 1 reference line (0.4, dashed).
  geom_hline(yintercept = 1, linetype = "dashed", colour = grey(0.4),
             linewidth = CFG$lw) +
  e3_box + e3_jitter +
  scale_fill_manual(values = DS_COLOR, guide = "none") +
  labs(x = NULL, y = "Seed variation / model error",
       title = "Seed variation vs error") +
  e3_box_theme()
save_fig(e3_p5, "Fig3_E3_5_error_ratio", OUT_DIR$E3)

# E3 Panel 5 interpretation:
# - The dashed line marks a ratio of one; boxes at or below it mean seed-induced
#   variation is no larger than the model's own prediction error.

# =============================================================================
# E3 PANEL 6 - node-degree coefficient of variation.
# =============================================================================

e3_p6 <- ggplot(e3_deg_dt, aes(dataset, deg_cv, fill = dataset)) +
  e3_box + e3_jitter +
  scale_fill_manual(values = DS_COLOR, guide = "none") +
  labs(x = NULL, y = "Node-degree CV", title = "Node-degree CV") +
  e3_box_theme()
save_fig(e3_p6, "Fig3_E3_6_degree_cv", OUT_DIR$E3)

# E3 Panel 6 interpretation:
# - Values are the across-seed CV of node degree; a box concentrated at zero
#   means the hub-level topology is reproducible across seeds.

message("E3 panels written to: ", OUT_DIR$E3)
# E3 panels written to: /mnt/i/scDARI_Paper/6-auxiliary/Fig_3_Method_analysis/E3

# #############################################################################
# # E4 - SPARSITY ROBUSTNESS ANALYSIS                                       #
# #############################################################################

# E4 tests behaviour under increasing sparsity: stage-wise edge/TF funnels,
# masking-driven pseudotime-group decline, safe termination and prior thinning.
# Five panels use colour and shape for datasets; all values come from the saved
# M1/M2/M4 summary tables, and the model is not retrained.

# Point shapes add a second cue when lines coincide.
e4_SHAPES <- c(hEPG = 16, hESC = 17, mDC = 15, mESC = 18)

# Compact count labels: integer k/m abbreviations; exact values stay in the CSV.
e4_fmt_count <- function(x) {
  ifelse(abs(x) >= 1e6, paste0(round(x / 1e6), "m"),
  ifelse(abs(x) >= 1e3, paste0(round(x / 1e3), "k"),
         as.character(x)))
}
e4_pct <- function(x) paste0(x * 100, "%")

# Display-only nudges separate coincident dataset lines without changing any
# statistic; setting the steps to zero recovers the exact values.
e4_ds_k <- setNames(seq_along(DATASETS) - (length(DATASETS) + 1) / 2, DATASETS)
e4_x_nudge <- e4_ds_k * 0.003
e4_y_nudge <- e4_ds_k * 0.01
e4_nudge_pad <- max(abs(e4_ds_k) * 0.003, abs(e4_ds_k) * 0.01) + 0.002

# Parameterised theme; the internal legend is added only on panel 1.
e4_theme <- function(show_legend = FALSE, x_angle = 0, x_hjust = 0.5) {
  tt <- base_theme() +
    theme(plot.title = title_text(),
          axis.title.x = axis_title_x(),
          axis.title.y = axis_title_y(),
          axis.text = axis_label_el(),
          # Rotate long categorical stage labels on the funnel panels.
          axis.text.x = element_text(face = "bold", size = CFG$text_size,
                                     angle = x_angle, hjust = x_hjust,
                                     margin = margin(t = CFG$tick_label_gap)),
          axis.ticks = element_line(linewidth = CFG$lw),
          axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
          panel.border = element_rect(linewidth = CFG$lw),
          panel.grid.major = element_line(linewidth = CFG$grid_major_lw),
          panel.grid.minor = element_line(linewidth = CFG$grid_minor_lw),
          plot.margin = margin_all())
  if (show_legend) {
    tt <- tt + theme(
      legend.position = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.background = element_blank(),
      legend.margin = margin(0, 0, 0, 0, "pt"),
      legend.key.width = unit(0.20 * 1.75, "cm"),
      legend.key.height = unit(0.10 * 1.75, "cm"),
      legend.key.spacing = unit(0.015 * 1.75, "cm"),
      legend.key.spacing.y = unit(0.02, "cm"),
      legend.title = element_blank(),
      legend.text = element_text(size = CFG$text_size))
  } else {
    tt <- tt + theme(legend.position = "none")
  }
  tt
}

# Load the three summary tables.
e4_m1 <- fread(file.path(IN_DIR$E4, "m1_set_counts.csv"))
e4_m2 <- fread(file.path(IN_DIR$E4, "m2_summary.csv"))
e4_m4 <- fread(file.path(IN_DIR$E4, "m4_summary.csv"))

# Stage labels; no stage is dropped.
e4_EDGE_STAGE <- c(S1_iGRN_all = "All pairs", S2_iGRN_prior = "Prior-gated",
                   S3_branch_iGRN = "Branch iGRN", S4_select_best = "Select best",
                   S5_filter_GRN = "Filter GRN", S6_final_GRN = "Final GRN")
e4_TF_STAGE <- c(T1_anchor_TF = "Anchor TFs", T2_pseudotime = "Pseudotime",
                 T3_iGRN_all = "All-pair iGRN", T4_iGRN_prior = "Prior-gated",
                 T5_branch_iGRN = "Branch iGRN", T6_training = "Training set",
                 T7_filtered = "Filtered", T8_final = "Final GRN")

e4_edge_dt <- e4_m1[kind == "edge"]
e4_edge_dt[, stage_lab := factor(e4_EDGE_STAGE[stage], e4_EDGE_STAGE)]
e4_tf_dt <- e4_m1[kind == "TF"]
e4_tf_dt[, stage_lab := factor(e4_TF_STAGE[stage], e4_TF_STAGE)]

# M4 normalized retention relative to the unthinned value.
e4_m4[, edge_type_short := fifelse(grepl("Candidate", edge_type),
                                   "Candidate edges", "Final edges")]
e4_base <- e4_m4[remove_frac == 0,
                 .(dataset, edge_type_short, base_n = n_median)]
e4_m4n <- merge(e4_m4, e4_base, by = c("dataset", "edge_type_short"))
e4_m4n[, retain_frac := n_median / base_n]
e4_m4n[, edge_lab := fifelse(edge_type_short == "Candidate edges",
                             "Candidate", "Final")]

# Display coordinates with the nudges applied.
e4_m2[, `:=`(x_display = mask_frac + e4_x_nudge[dataset],
             y_display = n_median + e4_y_nudge[dataset])]
e4_m4n[, `:=`(x_display = remove_frac + e4_x_nudge[dataset],
              y_display = retain_frac + e4_y_nudge[dataset])]

# =============================================================================
# E4 PANEL 1 - edge funnel (six stages); the only panel with a 2x2 legend.
# =============================================================================

e4_p1 <- ggplot(e4_edge_dt,
                aes(stage_lab, n, color = dataset, group = dataset)) +
  geom_line(linewidth = CFG$lw, alpha = 1) +
  geom_point(aes(shape = dataset), size = CFG$pt_mid, alpha = 1) +
  scale_color_manual(values = DS_COLOR,
                     guide = guide_legend(ncol = 2, byrow = TRUE)) +
  scale_shape_manual(values = e4_SHAPES) +
  scale_y_continuous(labels = e4_fmt_count) +
  labs(x = NULL, y = "Number of edges", title = "Edge funnel") +
  e4_theme(show_legend = TRUE, x_angle = 22.5, x_hjust = 1)
save_fig(e4_p1, "Fig3_E4_1_edge_funnel", OUT_DIR$E4)

# E4 Panel 1 interpretation:
# - The x axis lists six stages and the y axis is the edge count; a non-
#   increasing line with no out-of-support edge is the favourable closure
#   pattern.

# =============================================================================
# E4 PANEL 2 - TF funnel (eight stages); no legend.
# =============================================================================

e4_p2 <- ggplot(e4_tf_dt,
                aes(stage_lab, n, color = dataset, group = dataset)) +
  geom_line(linewidth = CFG$lw, alpha = 1) +
  geom_point(aes(shape = dataset), size = CFG$pt_mid, alpha = 1) +
  scale_color_manual(values = DS_COLOR, guide = "none") +
  scale_shape_manual(values = e4_SHAPES, guide = "none") +
  scale_y_continuous(labels = e4_fmt_count) +
  labs(x = NULL, y = "Number of TFs", title = "TF funnel") +
  e4_theme(x_angle = 30, x_hjust = 1)
save_fig(e4_p2, "Fig3_E4_2_tf_funnel", OUT_DIR$E4)

# E4 Panel 2 interpretation:
# - A near-flat line after the anchor stage means edges are filtered among a
#   stable TF set rather than by deleting TFs.

# =============================================================================
# E4 PANEL 3 - sparsity test (median groups with a Q1-Q3 band).
# =============================================================================

e4_p3 <- ggplot(e4_m2, aes(x_display, y_display, color = dataset)) +
  # Q1-Q3 band uses the true x and unmodified quartiles.
  geom_ribbon(aes(x = mask_frac, ymin = n_q1, ymax = n_q3, fill = dataset),
              color = NA, alpha = 0.12) +
  geom_step(linewidth = CFG$lw, alpha = 1) +
  geom_point(aes(shape = dataset), size = CFG$pt_mid, alpha = 1) +
  # Zero reference line (0.4, dashed).
  geom_hline(yintercept = 0, linetype = "dashed", colour = grey(0.35),
             linewidth = CFG$lw) +
  scale_color_manual(values = DS_COLOR, guide = "none") +
  scale_fill_manual(values = DS_COLOR, guide = "none") +
  scale_shape_manual(values = e4_SHAPES, guide = "none") +
  scale_x_continuous(breaks = seq(0, 1, 0.25), labels = e4_pct,
                     limits = c(-e4_nudge_pad, 1 + e4_nudge_pad)) +
  scale_y_continuous(breaks = 0:6, labels = fmt_plain) +
  labs(x = "Observations masked", y = "Median pseudotime groups",
       title = "Sparsity test") +
  e4_theme()
save_fig(e4_p3, "Fig3_E4_3_sparsity_test", OUT_DIR$E4)

# E4 Panel 3 interpretation:
# - Each point is the median group count over repeats and the band is Q1-Q3; a
#   monotone decline with a narrow band is favourable, while a flat or rising
#   line would indicate forced output despite losing data.

# =============================================================================
# E4 PANEL 4 - termination with a compressed axis (break marker).
# =============================================================================

e4_P4_MASK <- c(0, 0.80, 0.85, 0.90, 0.95, 0.99)
e4_P4_LABELS <- c("0%", "80%", "85%", "90%", "95%", "100%")
e4_p4_dt <- copy(e4_m2[mask_frac %in% e4_P4_MASK])
e4_p4_idx <- setNames(seq_along(e4_P4_MASK), e4_P4_MASK)
e4_p4_dt[, cat_idx := e4_p4_idx[as.character(mask_frac)]]
e4_p4_dt[, `:=`(x_display = cat_idx + e4_x_nudge[dataset] * 30,
                y_display = frac_terminated + e4_y_nudge[dataset])]

e4_p4 <- ggplot(e4_p4_dt, aes(x_display, y_display, color = dataset)) +
  geom_step(linewidth = CFG$lw, alpha = 1) +
  geom_point(aes(shape = dataset), size = CFG$pt_mid, alpha = 1) +
  # Axis-break slashes between the 0% and 80% categories.
  annotate("segment",
           x = c(1.40, 1.52), xend = c(1.48, 1.60),
           y = 0.01, yend = 0.05,
           colour = grey(0.35), linewidth = 0.2) +
  scale_color_manual(values = DS_COLOR, guide = "none") +
  scale_shape_manual(values = e4_SHAPES, guide = "none") +
  scale_x_continuous(breaks = seq_along(e4_P4_LABELS), labels = e4_P4_LABELS) +
  scale_y_continuous(limits = c(-e4_nudge_pad, 1 + e4_nudge_pad),
                     breaks = seq(0, 1, 0.25), labels = e4_pct) +
  labs(x = "Observations masked", y = "Repeats terminated",
       title = "Termination") +
  e4_theme()
save_fig(e4_p4, "Fig3_E4_4_termination", OUT_DIR$E4)

# E4 Panel 4 interpretation:
# - The axis is discontinuous: the flat 0-80% interval is compressed and the
#   slashes mark the break, so equal spacing is not equal numerical increment.
#   Lines rising only at high masking show safe termination.

# =============================================================================
# E4 PANEL 5 - prior thinning with the proportional-retention diagonal.
# =============================================================================

e4_p5 <- ggplot(e4_m4n,
                aes(x_display, y_display, color = dataset, linetype = edge_lab)) +
  # Diagonal marks exact proportional retention (0.4, dashed).
  geom_abline(slope = -1, intercept = 1, linetype = "dashed",
              colour = grey(0.35), linewidth = CFG$lw) +
  geom_line(linewidth = CFG$lw, alpha = 1) +
  geom_point(aes(shape = dataset), size = CFG$pt_mid, alpha = 1) +
  scale_color_manual(values = DS_COLOR, guide = "none") +
  scale_linetype_manual(values = c(Candidate = "solid", Final = "dashed"),
                        guide = "none") +
  scale_shape_manual(values = e4_SHAPES, guide = "none") +
  scale_x_continuous(breaks = seq(0, 1, 0.25), labels = e4_pct) +
  scale_y_continuous(limits = c(-e4_nudge_pad, 1 + e4_nudge_pad),
                     breaks = seq(0, 1, 0.25), labels = e4_pct) +
  labs(x = "Prior TFs removed", y = "Relative edges retained",
       title = "Prior thinning") +
  e4_theme()
save_fig(e4_p5, "Fig3_E4_5_prior_thinning", OUT_DIR$E4)

# E4 Panel 5 interpretation:
# - Lines normalized to the unthinned network track the diagonal without
#   rebounding, so removed edges never reappear and retention is non-increasing.

# Supplementary M3 boundary table exported alongside the panels.
e4_m3 <- fread(file.path(IN_DIR$E4, "m3_terminal_tests.csv"))
fwrite(e4_m3, file.path(OUT_DIR$E4, "TableS_E4_M3_terminal_tests.csv"))

message("E4 panels written to: ", OUT_DIR$E4)
# E4 panels written to: /mnt/i/scDARI_Paper/6-auxiliary/Fig_3_Method_analysis/E4

# #############################################################################
# # E5 - PARAMETER SENSITIVITY ANALYSIS                                     #
# #############################################################################

# E5 measures how the inferred network responds to the two quantile cutoffs
# alpha_TF and alpha_TG. Six panels cover edge retention, strong-edge margin,
# marginal TF-vs-TG difference, regulon size, the two-way interaction heat map
# and the operating window. All values come from the saved scan/grid/summary
# tables; the fixed edge-score skeleton is reused rather than retrained.

# Point shapes add a second cue when lines coincide.
e5_SHAPES <- c(hEPG = 16, hESC = 17, mDC = 15, mESC = 18)
# Percent labels for the line panels.
e5_pct <- function(x) paste0(x * 100, "%")
# Plain numeric x labels (no trailing zeros).
e5_X_BREAKS <- seq(0, 1, 0.25)
e5_X_LABELS <- c("0", "0.25", "0.5", "0.75", "1")

# Display-only vertical nudge for coincident dataset curves.
e5_ds_k <- setNames(seq_along(DATASETS) - (length(DATASETS) + 1) / 2, DATASETS)
e5_y_nudge <- e5_ds_k * 0.006

# Parameterised theme for the line panels.
e5_theme <- function(show_legend = FALSE) {
  tt <- base_theme() +
    theme(plot.title = title_text(),
          axis.title.x = axis_title_x(),
          axis.title.y = axis_title_y(),
          axis.text = axis_label_el(),
          axis.ticks = element_line(linewidth = CFG$lw),
          axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
          panel.border = element_rect(linewidth = CFG$lw),
          panel.grid.major = element_line(linewidth = CFG$grid_major_lw),
          panel.grid.minor = element_line(linewidth = CFG$grid_minor_lw),
          plot.margin = margin_all())
  if (show_legend) {
    tt <- tt + theme(
      legend.position = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.background = element_blank(),
      legend.margin = margin(0, 0, 0, 0, "pt"),
      legend.key.width = unit(0.20 * 1.75, "cm"),
      legend.key.height = unit(0.10 * 1.75, "cm"),
      legend.key.spacing = unit(0.015 * 1.75, "cm"),
      legend.key.spacing.y = unit(0.02 * 1.75, "cm"),
      legend.title = element_blank(),
      legend.text = element_text(size = CFG$text_size))
  } else {
    tt <- tt + theme(legend.position = "none")
  }
  tt
}

# Load the three source tables.
e5_ofat <- fread(file.path(IN_DIR$E5, "all_ofat_scan.csv"))
e5_grid <- fread(file.path(IN_DIR$E5, "all_grid2d.csv"))
e5_rs <- fread(file.path(IN_DIR$E5, "robustness_summary.csv"))

# Panel 1: edge retention under joint tightening (clamped at the zero bound).
e5_p1_dt <- e5_ofat[mode == "Joint",
                    .(dataset, alpha = alpha_tf, edge = frac_retained_edges)]
# Clamp the display copy to [0,1] so the cosmetic nudge never exceeds the scale
# limit; the true value in 'edge' is unchanged.
e5_p1_dt[, y_display := pmin(1, pmax(0, edge + e5_y_nudge[dataset]))]

# Panel 2: strong-edge margin (always non-negative).
e5_p2_dt <- e5_ofat[mode == "Joint",
                    .(dataset, alpha = alpha_tf,
                      margin = top_edge_retention - frac_retained_edges)]
e5_p2_dt[, y_display := pmax(0, margin + e5_y_nudge[dataset])]

# Panel 3: TG-only minus TF-only retention. Each one-factor scan moves a
# different cutoff, so the shared x axis uses alpha_tg in TG_only and alpha_tf
# in TF_only; the fixed counterpart stays at zero.
e5_tg_w <- e5_ofat[mode == "TG_only",
                   .(dataset, alpha = alpha_tg, tg = frac_retained_edges)]
e5_tf_w <- e5_ofat[mode == "TF_only",
                   .(dataset, alpha = alpha_tf, tf = frac_retained_edges)]
e5_p3_dt <- merge(e5_tg_w, e5_tf_w, by = c("dataset", "alpha"))
e5_p3_dt[, `:=`(diff = tg - tf,
                y_display = tg - tf + e5_y_nudge[dataset])]

# Panel 4: relative median regulon size.
e5_p4_dt <- copy(e5_ofat[mode == "Joint"])
e5_p4_dt[, base := median_out_degree[alpha_tf == 0], by = dataset]
e5_p4_dt[, rel := median_out_degree / base]
e5_p4_dt <- e5_p4_dt[, .(dataset, alpha = alpha_tf, rel)]
# Clamp the display copy to [0,1] so the cosmetic nudge stays within the scale.
e5_p4_dt[, y_display := pmin(1, pmax(0, rel + e5_y_nudge[dataset]))]

# Panel 6: operating window thresholds plus the first empty alpha.
e5_p6_keep <- melt(e5_rs, id.vars = "dataset",
                   measure.vars = c("alpha_keeping_90pct",
                                    "alpha_keeping_75pct",
                                    "alpha_keeping_50pct"),
                   variable.name = "threshold", value.name = "alpha")
e5_p6_keep[, lab := factor(threshold, labels = c("90%", "75%", "50%"))]
e5_p6_empty <- e5_rs[, .(dataset, alpha = first_empty_alpha)][, lab := "empty"]
e5_p6_dt <- rbindlist(list(e5_p6_keep[, .(dataset, alpha, lab)],
                           e5_p6_empty), fill = TRUE)
e5_p6_dt[, `:=`(dataset = factor(dataset, DATASETS),
                lab = factor(lab, c("90%", "75%", "50%", "empty")))]

# =============================================================================
# E5 PANEL 1 - edge retention; the only line panel with a dataset legend.
# =============================================================================

e5_p1 <- ggplot(e5_p1_dt,
                aes(alpha, y_display, color = dataset, group = dataset)) +
  geom_line(linewidth = CFG$lw, alpha = 1) +
  geom_point(aes(shape = dataset), size = CFG$pt_mid, alpha = 1) +
  scale_color_manual(values = DS_COLOR,
                     guide = guide_legend(ncol = 1, byrow = TRUE)) +
  scale_shape_manual(values = e5_SHAPES, guide = "none") +
  scale_x_continuous(breaks = e5_X_BREAKS, labels = e5_X_LABELS) +
  scale_y_continuous(limits = c(0, 1), labels = e5_pct) +
  labs(x = "Joint quantile cutoff", y = "Edges retained",
       title = "Edge retention") +
  e5_theme(show_legend = TRUE)
save_fig(e5_p1, "Fig3_E5_1_edge_retention", OUT_DIR$E5)

# E5 Panel 1 interpretation:
# - The x axis is the joint cutoff and the y axis is the fraction of baseline
#   edges; a smooth, monotone decline with no rebound is the favourable,
#   predictable size response.

# =============================================================================
# E5 PANEL 2 - strong-edge margin; zero reference line.
# =============================================================================

e5_p2 <- ggplot(e5_p2_dt,
                aes(alpha, y_display, color = dataset, group = dataset)) +
  geom_hline(yintercept = 0, colour = grey(0.35), linewidth = CFG$lw) +
  geom_line(linewidth = CFG$lw, alpha = 1) +
  geom_point(aes(shape = dataset), size = CFG$pt_mid, alpha = 1) +
  scale_color_manual(values = DS_COLOR, guide = "none") +
  scale_shape_manual(values = e5_SHAPES, guide = "none") +
  scale_x_continuous(breaks = e5_X_BREAKS, labels = e5_X_LABELS) +
  scale_y_continuous(labels = e5_pct) +
  labs(x = "Joint quantile cutoff", y = "Retention margin",
       title = "Strong-edge margin") +
  e5_theme()
save_fig(e5_p2, "Fig3_E5_2_strong_edge_margin", OUT_DIR$E5)

# E5 Panel 2 interpretation:
# - The y axis is top-5% retention minus all-edge retention; non-negative
#   values mean higher-weight edges are kept first under joint tightening.

# =============================================================================
# E5 PANEL 3 - marginal difference; zero reference line.
# =============================================================================

e5_p3 <- ggplot(e5_p3_dt,
                aes(alpha, y_display, color = dataset, group = dataset)) +
  geom_hline(yintercept = 0, colour = grey(0.35), linewidth = CFG$lw) +
  geom_line(linewidth = CFG$lw, alpha = 1) +
  geom_point(aes(shape = dataset), size = CFG$pt_mid, alpha = 1) +
  scale_color_manual(values = DS_COLOR, guide = "none") +
  scale_shape_manual(values = e5_SHAPES, guide = "none") +
  scale_x_continuous(breaks = e5_X_BREAKS, labels = e5_X_LABELS) +
  scale_y_continuous(labels = e5_pct) +
  labs(x = "Moved cutoff", y = "TG-only minus TF-only",
       title = "Marginal difference") +
  e5_theme()
save_fig(e5_p3, "Fig3_E5_3_marginal_difference", OUT_DIR$E5)

# E5 Panel 3 interpretation:
# - The y axis is the TG-only retention minus the TF-only retention at the same
#   moved cutoff. Values near zero mean the two cutoffs have equivalent marginal
#   effects; hEPG stays within about +/-0.02 across the full range.
# - mESC shows isolated positive deviations (about 0.13 at alpha 0.5 and 0.42
#   at alpha 0.6), after which the network is empty and the difference returns
#   to zero. This is reported as a dataset-specific feature, not a general rule.
# - The panel compares marginal effects only; it does not retrain the model or
#   establish which cutoff yields more accurate edges.

# =============================================================================
# E5 PANEL 4 - relative regulon size (narrow 0.84 in device).
# =============================================================================

e5_p4 <- ggplot(e5_p4_dt,
                aes(alpha, y_display, color = dataset, group = dataset)) +
  geom_line(linewidth = CFG$lw, alpha = 1, na.rm = TRUE) +
  geom_point(aes(shape = dataset), size = CFG$pt_mid, alpha = 1, na.rm = TRUE) +
  scale_color_manual(values = DS_COLOR, guide = "none") +
  scale_shape_manual(values = e5_SHAPES, guide = "none") +
  scale_x_continuous(breaks = e5_X_BREAKS, labels = e5_X_LABELS) +
  scale_y_continuous(limits = c(0, 1), labels = e5_pct) +
  labs(x = "Joint cutoff", y = "Median regulon size",
       title = "Regulon size") +
  e5_theme()
save_fig(e5_p4, "Fig3_E5_4_regulon_size", OUT_DIR$E5)

# E5 Panel 4 interpretation:
# - The y axis is median TF out-degree relative to baseline; a smooth contraction
#   without an abrupt step means regulons focus without topological collapse.

# =============================================================================
# E5 PANEL 5 - two-way interaction heat map (top colour bar).
# -----------------------------------------------------------------------------
# Four panels map alpha_TF (x) and alpha_TG (y) to edge retention. The colour
# bar sits between the title and the panels per the unified heat-map rule; a
# free-aspect coordinate fills the tall device.
# =============================================================================

e5_hm_dt <- e5_grid[, .(dataset, alpha_tf, alpha_tg,
                        retain = frac_retained_edges)]
e5_hm_dt[, dataset := factor(dataset, DATASETS)]

# Horizontal top colour-bar guide. No frame; white ticks; the title sits to the
# left of the bar. The bar is 60% of the figure width and about 13x thicker.
e5_hm_guide <- guide_colorbar(
  title = "Edges retained",
  title.position = "left",
  title.hjust = 0.5, title.vjust = 0.5,
  # 0.60 x 1.68 in = 1.008 in length; thickness raised from 0.12 cm to 1.5 cm.
  barwidth = unit(0.7, "in"), barheight = unit(0.2, "cm"),
  # No frame: a transparent colour and zero width remove the border.
  frame.colour = NA, frame.linewidth = 0, frame.linetype = 0,
  ticks = TRUE, ticks.colour = "white",
  ticks.linewidth = CFG$legend_tick_lw,
  label = TRUE, label.position = "bottom",
  # Tight top margin (about one third of the default) keeps labels under bar.
  label.theme = element_text(size = CFG$label_size,
                             margin = margin(t = 0.2, unit = "pt")),
  title.theme = element_text(size = CFG$text_size))

e5_p5 <- ggplot(e5_hm_dt, aes(alpha_tf, alpha_tg, fill = retain)) +
  geom_tile(colour = NA) +
  scale_fill_gradientn(
    colours = c("#d73027", "#fc8d59", "#fee08b", "#91cf60", "#4575b4"),
    values = c(0, 0.25, 0.5, 0.75, 1),
    limits = c(0, 1),
    # Break at zero is retained; fmt_plain now prints it as "0".
    breaks = seq(0, 1, 0.2), labels = fmt_plain,
    guide = e5_hm_guide) +
  scale_x_continuous(breaks = seq(0, 1, 0.2), labels = fmt_plain,
                     expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(0, 1, 0.2), labels = fmt_plain,
                     expand = expansion(mult = 0)) +
  # Free-aspect fixed limits fill the tall device (consistent with E2 Fig. 1).
  coord_cartesian(xlim = c(-0.025, 1.025), ylim = c(-0.025, 1.025)) +
  facet_wrap(~ dataset, nrow = 2, ncol = 2) +
  # Literal axis names; the Greek alpha symbol is not used.
  labs(x = "alpha_TF", y = "alpha_TG",
       title = "Two-way interaction") +
  base_theme() +
  theme(plot.title = title_text(),
        strip.text = strip_text_el(),
        axis.text = axis_label_el(),
        axis.title.x = axis_title_x(),
        axis.title.y = axis_title_y(),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid = element_blank(),
        panel.spacing = unit(CFG$facet_spacing, CFG$tick_unit),
        # Top legend; the title-plus-bar group is centred and flush to the plot.
        legend.position = "top",
        legend.justification = "center",
        # Small negative bottom margin closes the gap from the labels to the strip.
        legend.margin = margin(0, 0, -10, 0, "pt"),
        legend.ticks.length = unit(0.04, "cm"), 
        plot.margin = margin_all()) +
  strip_pad_theme()
save_fig(e5_p5, "Fig3_E5_5_two_way_interaction", OUT_DIR$E5)

# E5 Panel 5 interpretation:
# - Each panel maps the two cutoffs to retention; a smooth diagonal gradient
#   with no anomalous off-diagonal tiles indicates approximate additivity.

# =============================================================================
# E5 PANEL 6 - operating window; big points at 0.8 with a threshold legend.
# =============================================================================

e5_p6 <- ggplot(e5_p6_dt, aes(alpha, dataset, color = dataset, shape = lab)) +
  geom_point(size = CFG$pt_big, alpha = 1) +
  scale_color_manual(values = DS_COLOR, guide = "none") +
  scale_shape_manual(values = c("90%" = 16, "75%" = 17,
                                "50%" = 15, "empty" = 4),
                     guide = guide_legend(
                       title = NULL,
                       ncol = 2, byrow = TRUE,
                       override.aes = list(color = "grey50",
                                           size = CFG$pt_mid))) +
  scale_x_continuous(limits = c(0, 1), breaks = e5_X_BREAKS,
                     labels = e5_X_LABELS) +
  labs(x = "Usable alpha", y = NULL, title = "Operating window") +
  base_theme() +
  theme(plot.title = title_text(hjust = 1),
        axis.title.x = axis_title_x(),
        axis.text = axis_label_el(),
        axis.ticks = element_line(linewidth = CFG$lw),
        axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),
        panel.border = element_rect(linewidth = CFG$lw),
        panel.grid.major = element_line(linewidth = CFG$grid_major_lw),
        panel.grid.minor = element_line(linewidth = CFG$grid_minor_lw),
        # Transparent, frameless two-row legend above the panel, flush to title.
        legend.position = "top",
        legend.justification = "center",
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        # Icon box width and height (the cell the shape is centered in).
        legend.key.width = unit(0, "mm"),
        legend.key.height = unit(0.5, "mm"),
        # Icon-to-label gap (x) and gap between the two rows (y).
        legend.key.spacing.x = unit(2.0, "mm"),
        legend.key.spacing.y = unit(0.5, "mm"),
        # Small legend-box spacing closes the gap from the legend to the panel.
        legend.box.spacing = unit(0.05, "cm"),
        legend.text = element_text(size = CFG$text_size),
        plot.margin = margin_all())
save_fig(e5_p6, "Fig3_E5_6_operating_window", OUT_DIR$E5)

# E5 Panel 6 interpretation:
# - Each row is a dataset and markers give the largest alpha keeping 90/75/50%
#   of edges plus the first empty alpha; a window far from the default and a
#   distant empty point are the favourable pattern.

# Supplementary robustness summary table.
fwrite(e5_rs, file.path(OUT_DIR$E5, "TableS_E5_robustness_summary.csv"))

message("E5 panels written to: ", OUT_DIR$E5)
# E5 panels written to: /mnt/i/scDARI_Paper/6-auxiliary/Fig_3_Method_analysis/E5

message("All 25 Figure 3 panels written under: ", FIG_ROOT)
# All 25 Figure 3 panels written under: /mnt/i/scDARI_Paper/6-auxiliary/Fig_3_Method_analysis
