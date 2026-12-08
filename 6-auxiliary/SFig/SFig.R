# ============================================================================
# Unified plotting script for scDARI supplementary figures (SFig.R)
# ----------------------------------------------------------------------------
# Redraws the 9 supplementary figures with ggplot2; font sizes, spacing, line
# widths, colors and placement match main text Figure 3. Outputs 300 dpi PNG.
#
# All spacing, legend keys, legend placement and row gaps are CFG parameters.
#
# Requires R >= 4.4 and ggplot2 only (base R otherwise; no data.table,
# patchwork or dplyr).
#
# Default output dir: /mnt/i/scDARI_Paper/6-auxiliary/SFig (WSL).
# Override with env var SFIG_DIR, e.g. Sys.setenv(SFIG_DIR = "/your/path").
#
# Outputs 9 PNGs (names match archive scDARI_supp_20261207_V3):
#   SFig1.5_Hill_function.png
#   SFig1.6_R.png
#   SFig1.7.1_h0.png
#   SFig1.7.2_h1.png
#   SFig1.7.3_h2.png
#   SFig3.2.3_nullclines_equilibrium.png
#   SFig3.2.4.1_local_focus.png
#   SFig3.2.4.2_local_node.png
#   SFig3.2.6_convergence_penalty.png
# ============================================================================

# ---- 0. Packages ------------------------------------------------------------
suppressPackageStartupMessages(library(ggplot2))  # geoms, themes and ggsave device

# ---- 1. Output path ---------------------------------------------------------
FIG_DIR <- Sys.getenv("SFIG_DIR", "/mnt/i/scDARI_Paper/6-auxiliary/SFig")  # output dir
dir.create(FIG_DIR, recursive = TRUE, showWarnings = TRUE)                 # create if missing

# ---- 2. Global style (matches main text Figure 3; all spacing centralized) --
CFG <- list(
  dpi = 300,            # resolution (dots per inch) for all PNGs
  width = 1.2,          # common canvas width (inches)
  height = 1.2,         # common canvas height (inches)
  
  # Font sizes (pt)
  title_size = 4.5,     # plot title size
  sub_size = 4.0,       # subtitle size
  text_size = 4.0,      # axis title and tick label size
  legend_size = 3.5,    # legend text size
  annot_size = 3.5,     # in-plot annotation size
  phase_axis_text_size = 4.5, # phase-plane 0/x*/y* labels and x/y titles (Figs 6-8)
  
  # Tick geometry
  tick_len = 0.05,      # tick length
  tick_unit = "cm",     # tick length unit
  
  # Outer margin (inches, equal on all sides)
  plot_margin = 0.01,
  
  # Line widths (mm)
  lw_data = 0.3,        # data curve width
  lw_ref = 0.3,         # reference and nullcline width
  lw_axis = 0.3,        # axis line and border width
  lw_grid_major = 0.2,  # major grid width
  lw_grid_minor = 0.15, # minor grid width
  
  # Point size (mm)
  pt_eq = 0.8,          # equilibrium point size
  
  # ==========================================================================
  # Spacing (pt; smaller = tighter, use the minimum that avoids overlap)
  # ==========================================================================
  title_gap = 1.0,        # title bottom margin
  axis_title_gap_x = 1.0, # x-axis title top margin
  axis_title_gap_y = 1.5, # y-axis title right margin
  tick_lab_gap_x = 0.5,   # x tick label top margin
  tick_lab_gap_y = 0.5,   # y tick label right margin
  legend_box_gap = 3.0,   # gap between outer legend and panel (legend.box.spacing)
  
  # ==========================================================================
  # Legend controls
  # ==========================================================================
  legend_key_w = 0.20,    # legend key width (cm)
  legend_key_h = 0.14,    # legend key height (cm); controls row spacing
  legend_key_lwd = 0.2,   # key line width (mm, via override.aes)
  legend_gap_x = 0.0,     # extra key-label horizontal gap (pt)
  legend_gap_y = 0.2,     # extra inter-row gap (pt)
  legend_edge = 0.0       # legend edge margin (pt; 0 = none)
)

# ---- 3. Color palette (Okabe-Ito color-blind safe; from main text Figure 3) --
C_BLUE   <- "#0072B2"   # blue
C_GREEN  <- "#009E73"   # green
C_ORANGE <- "#D55E00"   # orange
C_PINK   <- "#CC79A7"   # pink
C_BLACK  <- "#000000"   # black
C_GRAY   <- "#999999"   # gray (5th h2 parameter set)
C_ARROW  <- "#7A7A7A"   # vector-field arrow gray

# ---- 4. Shared themes -------------------------------------------------------

# Equal margin on all sides.
margin_all <- function(x = CFG$plot_margin) margin(x, x, x, x, "in")

# Shared legend guide; override.aes sets key line width independently of curves.
key_guide <- function()
  guide_legend(override.aes = list(linewidth = CFG$legend_key_lwd))

# Custom edge-to-edge line key: the segment spans x=0 to 1, removing the default
# right padding so the label sits next to the line.
draw_key_line_tight <- function(data, params, size) {
  if (is.null(data$linewidth)) data$linewidth <- 0.5   # default line width fallback
  if (is.null(data$linetype)) data$linetype <- 1       # default linetype fallback
  grid::linesGrob(
    x = c(0, 1), y = c(0.5, 0.5),                     # horizontal segment fills key width
    gp = grid::gpar(col = alpha(data$colour, data$alpha),
                    lwd = data$linewidth * .pt,        # key line width (mm to pt)
                    lty = data$linetype,               # solid/dashed
                    lineend = "butt"))                 # butt cap, no overhang
}
# Replace geom_line key globally (legend only; plots unchanged).
GeomLine$draw_key <- draw_key_line_tight

# Function-figure theme: white panel with border and grid; all text bold.
fun_theme <- function()
  theme_bw(base_family = "sans") +
  theme(
    text = element_text(family = "sans", face = "bold"),     # sans-serif, bold
    plot.title = element_text(face = "bold", size = CFG$title_size,
                              hjust = 0.5,                  # bold, centered
                              margin = margin(b = CFG$title_gap)),  # title bottom gap
    plot.subtitle = element_text(face = "bold", size = CFG$sub_size,
                                 hjust = 0.5,               # bold, centered
                                 margin = margin(b = CFG$title_gap)),# subtitle bottom gap
    axis.title = element_text(face = "bold", size = CFG$text_size),  # common axis title style
    axis.title.x = element_text(margin = margin(t = CFG$axis_title_gap_x)), # x title top gap
    axis.title.y = element_text(margin = margin(r = CFG$axis_title_gap_y)), # y title right gap
    axis.text = element_text(face = "bold", size = CFG$text_size),         # common tick style
    axis.text.x = element_text(margin = margin(t = CFG$tick_lab_gap_x)),   # x tick label top gap
    axis.text.y = element_text(margin = margin(r = CFG$tick_lab_gap_y)),   # y tick label right gap
    axis.ticks = element_line(color = C_BLACK, linewidth = CFG$lw_axis),   # tick line
    axis.ticks.length = unit(CFG$tick_len, CFG$tick_unit),                # tick length
    panel.border = element_rect(color = C_BLACK, fill = NA,
                                linewidth = CFG$lw_axis),     # panel border
    panel.grid.major = element_line(linewidth = CFG$lw_grid_major,
                                    color = "#D9D9D9"),        # major grid
    panel.grid.minor = element_line(linewidth = CFG$lw_grid_minor,
                                    color = "#ECECEC"),        # minor grid
    legend.text = element_text(face = "bold", size = CFG$legend_size),     # legend text
    legend.title = element_blank(),                          # no legend title
    legend.key.width = unit(CFG$legend_key_w, "cm"),        # key width
    legend.key.height = unit(CFG$legend_key_h, "cm"),       # key height
    legend.background = element_rect(fill = NA, color = NA),# transparent, no border
    legend.margin = margin(CFG$legend_edge, CFG$legend_edge,
                           CFG$legend_edge, CFG$legend_edge, "pt"), # edge margin
    legend.spacing.x = unit(CFG$legend_gap_x, "pt"),        # key-label horizontal gap
    legend.spacing.y = unit(CFG$legend_gap_y, "pt"),        # inter-row gap
    legend.box.spacing = unit(CFG$legend_box_gap, "pt"),    # outer legend-panel gap
    plot.margin = margin_all()                              # equal outer margin
  )

# Phase-plane theme (Figs 6-8): void, no grid or border; axes drawn as arrowed segments.
phase_void_theme <- function()
  theme_void(base_family = "sans") +
  theme(
    text = element_text(family = "sans", face = "bold"),     # sans-serif, bold
    plot.title = element_text(face = "bold", size = CFG$title_size,
                              hjust = 0.5,                  # bold, centered
                              margin = margin(b = CFG$title_gap)),  # title bottom gap
    plot.margin = margin_all()                              # same outer margin
  )

# ---- 5. PNG saver (300 dpi; width/height overridable per figure) ------------
save_png <- function(plot, name, width = CFG$width, height = CFG$height) {
  ggsave(
    filename = file.path(FIG_DIR, paste0(name, ".png")),     # full output path
    plot = plot,                                            # ggplot to save
    width = width, height = height,                         # canvas size (per-figure override)
    units = "in", dpi = CFG$dpi,                            # inches, 300 dpi
    device = "png"                                          # PNG only
  )
}

# Stacked in-plot text block: left-aligned expressions at fixed line spacing,
# no background. x0,y0 anchor the first row; gap is the data-coordinate row gap.
stack_labels <- function(x0, y0, gap, exprs, size) {
  lapply(seq_along(exprs), function(i)
    annotate("text", x = x0, y = y0 - (i - 1) * gap,
             label = exprs[[i]], hjust = 0, vjust = 1,      # left, top aligned
             size = size / .pt, fontface = "bold"))         # annotation size (mm)
}

# ============================================================================
# 6. Math functions (ported unchanged)
# ============================================================================

# ---- 6.1 Basic function-figure helpers --------------------------------------

# Hill function H(x) = x^n / (K_H + x^n).
hill_func <- function(x, K, n) x^n / (K + x^n)

# h2: s-th power of a unimodal function.
h2_fun <- function(x, x0, n)
  ((x * (1 - x) / (x0 * (1 - x0))) *
     exp(2 - x / x0 - (1 - x) / (1 - x0)))^n

# Analytic derivative of h2.
h2_prime_fun <- function(x, x0, n) {
  numerator <- n * x^(n - 1) * (1 - x)^(n - 1) * (x0 - x) *
    ((1 - x0) * (1 - x) + x0 * x)
  denominator <- x0^(n + 1) * (1 - x0)^(n + 1) *
    exp(n * (2 * x0 - 1) * (x0 - x) / (x0 * (1 - x0)))
  numerator / denominator
}

# ---- 6.2 Phase-plane ODE model (ported from earlier SFig.R) -----------------

# Hill function and inverse.
hill <- function(x, K, n) x^n / (K + x^n)
hill_inv <- function(v, K, n) (v * K / (1 - v))^(1 / n)

# Unimodal h1: peak 1 at v = vt.
h1_fun <- function(v, vt)
  v * (1 - v) / (vt * (1 - vt)) * exp(2 - v / vt - (1 - v) / (1 - vt))

# Log derivative g of h1.
gfun <- function(v, vt)
  1 / v - 1 / (1 - v) - 1 / vt + 1 / (1 - vt)

# Feedback strength S = s * h1^s * g.
Sfun <- function(v, s, vt) s * h1_fun(v, vt)^s * gfun(v, vt)

# Boundary saturation factor rho.
rho_fun <- function(x, eps) x / (x + eps)

# Parameter sets for stable focus / stable node.
focus <- list(vt = 0.60, s = 1.5,
              u1i = 1, u2i = 2, u1j = 1.2, u2j = 1.5,
              c1 = 1, c2 = 0.3, eps = 0.01)
node <- list(vt = 0.40, s = 1,
             u1i = 1, u2i = 1.3, u1j = 1.5, u2j = 1.2,
             c1 = 4, c2 = 0.05, eps = 0.01)

# Interior equilibrium coordinates.
eq_point <- function(m)
  c(x = hill_inv(m$vt, m$u1i, m$u2i),
    y = hill_inv(m$vt, m$u1j, m$u2j))

# 2D vector field (dx/dt, dy/dt).
vfield <- function(z, m) {
  x <- z[1]; y <- z[2]
  vi <- hill(x, m$u1i, m$u2i)
  vj <- hill(y, m$u1j, m$u2j)
  S  <- Sfun(vj, m$s, m$vt)
  c(m$c2 * rho_fun(x, m$eps) * S,
    m$c1 * (vi - vj))
}

# Numeric Jacobian (forward difference).
jacobian <- function(z, m, h = 1e-6) {
  f0 <- vfield(z, m)
  cbind((vfield(z + c(h, 0), m) - f0) / h,
        (vfield(z + c(0, h), m) - f0) / h)
}

# RK4 trajectory integration.
rk4 <- function(z0, m, Tmax, dt = 0.004, t0 = 0) {
  nt <- ceiling((Tmax - t0) / dt)
  X <- matrix(NA_real_, nt + 1, 2)
  tt <- numeric(nt + 1)
  X[1, ] <- z0; tt[1] <- t0
  z <- z0; t <- t0
  for (k in seq_len(nt)) {
    k1 <- vfield(z, m)
    k2 <- vfield(z + 0.5 * dt * k1, m)
    k3 <- vfield(z + 0.5 * dt * k2, m)
    k4 <- vfield(z + dt * k3, m)
    z <- z + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    t <- t + dt
    X[k + 1, ] <- z; tt[k + 1] <- t
  }
  data.frame(t = tt, x = X[, 1], y = X[, 2])
}

# Truncate near equilibrium; end aligned to equilibrium.
trim_eq <- function(d, ze, tol = 1e-2) {
  rr <- sqrt((d$x - ze[1])^2 + (d$y - ze[2])^2)
  k <- which(rr < tol)[1]
  if (!is.na(k)) {
    d <- d[seq_len(k), ]
    d[nrow(d), ] <- data.frame(t = d$t[nrow(d)], x = ze[1], y = ze[2])
  }
  d
}

# Direction arrow segments along a path.
path_arrows <- function(d, fracs, span = 0.015) {
  n <- nrow(d)
  do.call(rbind, lapply(fracs, function(f) {
    i <- max(2, min(n - 3, round(f * n)))
    j <- min(n - 1, i + max(3, round(span * n)))
    data.frame(x = d$x[i], y = d$y[i], xend = d$x[j], yend = d$y[j])
  }))
}

# y-nullcline (points with dy/dt = 0).
ynullcline <- function(m, ymax) {
  ys <- seq(0, ymax, length.out = 600)
  vj <- hill(ys, m$u1j, m$u2j)
  data.frame(x = hill_inv(vj, m$u1i, m$u2i), y = ys)
}

# Normalized vector-field arrows at sample points.
field_arrow_df <- function(pts, m, L) {
  do.call(rbind, lapply(seq_len(nrow(pts)), function(i) {
    vv <- vfield(c(pts$x[i], pts$y[i]), m)
    u <- vv / sqrt(sum(vv^2))
    data.frame(x = pts$x[i] - u[1] * L / 2,
               y = pts$y[i] - u[2] * L / 2,
               xend = pts$x[i] + u[1] * L / 2,
               yend = pts$y[i] + u[2] * L / 2)
  }))
}

# #############################################################################
# # Fig 1: SFig1.5_Hill_function (Hill function; transparent legend, bottom right)
# #############################################################################

x_hill <- seq(0, 7, length.out = 300)                 # input grid
K_H <- 2                                              # half-saturation constant
df_hill <- data.frame(
  x = rep(x_hill, 4),
  y = c(hill_func(x_hill, K_H, 2),                    # n=2 curve
        hill_func(x_hill, K_H, 1),                    # n=1 curve
        hill_func(x_hill, K_H, 0.5),                  # n=0.5 curve
        rep(1, length(x_hill))),                      # asymptote y=1
  func = rep(c("H1", "H2", "H3", "asym"), each = length(x_hill))
)
df_hill$func <- factor(df_hill$func,
                       levels = c("H1", "H2", "H3", "asym"))  # lock legend order
hill_col <- c(H1 = C_BLUE, H2 = C_GREEN, H3 = C_ORANGE, asym = C_BLACK)  # colors
hill_lty <- c(H1 = "solid", H2 = "solid", H3 = "solid", asym = "dashed") # linetypes
# Legend expressions; K_H subscript H; asymptote y=1.
hill_lab <- c(
  expression(K[H]==2*","~n==2),
  expression(K[H]==2*","~n==1),
  expression(K[H]==2*","~n==0.5),
  expression(y==1)
)

# Legend position (panel normalized coords; (1,0) = bottom right).
hill_legend_pos <- c(0.99, 0.01)

p_hill <- ggplot(df_hill, aes(x = x, y = y, color = func, linetype = func)) +
  geom_line(linewidth = CFG$lw_data) +                # common curve width
  scale_color_manual(values = hill_col, labels = hill_lab,
                     guide = key_guide()) +            # color, labels, key line width
  scale_linetype_manual(values = hill_lty, labels = hill_lab) +# linetype, labels (merged legend)
  ggtitle("Hill Function") +                          # plot title
  coord_cartesian(xlim = c(0, 7), ylim = c(0, 1.05)) +# axis limits (no clipping)
  fun_theme() +
  theme(legend.position = hill_legend_pos,            # legend position
        legend.justification = c(1, 0))               # bottom-right justification
save_png(p_hill, "SFig1.5_Hill_function")

# #############################################################################
# # Fig 2: SFig1.6_R (effect efficiency; no subtitle; params top left, transparent legend)
# #############################################################################

theta <- seq(0, 1, length.out = 300)                  # input
tau <- 0.4                                            # threshold
r1 <- 200; r2 <- 1; r3 <- 0.5; r4 <- 1000; r5 <- 1   # five parameters
# Normalization constants.
term_norm_1 <- 1 / (r1 * tau)
term_norm_2 <- r5 / ((1 + 10^(r2 * (r3 - 1))) *
                       (1 + 10^(r4 * r2 * (tau - 1))))
r6 <- term_norm_1 + term_norm_2
# Effect efficiency R(theta).
R_func <- function(theta) {
  term1 <- theta / (r1 * tau)
  dp1 <- 1 + 10^(r2 * (r3 - theta))
  dp2 <- 1 + 10^(r4 * r2 * (tau - theta))
  term2 <- r5 / (dp1 * dp2)
  (term1 + term2) / r6
}
df_R <- data.frame(x = theta, y = R_func(theta))

# Top-left parameter block: 6 rows, one value each, no commas; position and gap adjustable.
R_block_x <- 0.03                  # block left edge (data x)
R_block_y <- 1.02                  # first row top (data y)
R_block_gap <- 0.115               # row gap (data y)
R_block_exprs <- list(
  expression(tau==0.4),            # row 1
  expression(r[1]==200),           # row 2
  expression(r[2]==1),             # row 3
  expression(r[3]==0.5),           # row 4
  expression(r[4]==1000),          # row 5
  expression(r[5]==1)              # row 6
)
R_block <- stack_labels(R_block_x, R_block_y, R_block_gap,
                        R_block_exprs, CFG$annot_size)  # 6 background-free labels

# Legend expressions R(theta), theta=tau.
R_lab <- c(expression(R(theta)), expression(theta==tau))
# Legend position (normalized; inset from 1 to avoid edge clipping).
R_legend_pos <- c(0.97, 0.03)

p_R <- ggplot(df_R, aes(x = x, y = y)) +
  R_block +                                          # top-left 6-row block
  geom_line(aes(color = "R", linetype = "R"), linewidth = CFG$lw_data) +  # R curve
  geom_vline(aes(xintercept = tau, color = "v", linetype = "v"),          # threshold line
             linewidth = CFG$lw_ref) +
  # Empty name merges color and linetype into one legend.
  scale_color_manual(name = "", values = c(R = C_BLUE, v = C_BLACK),
                     breaks = c("R", "v"), labels = R_lab,
                     guide = key_guide()) +           # color, labels, key line width
  scale_linetype_manual(name = "", values = c(R = "solid", v = "dashed"),
                        breaks = c("R", "v"), labels = R_lab) + # linetype, labels (merged)
  ggtitle("Effect efficiency") +                     # title only
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.05)) +
  fun_theme() +
  theme(legend.position = R_legend_pos,              # legend position
        legend.justification = c(1, 0))              # bottom-right justification
save_png(p_R, "SFig1.6_R")

# #############################################################################
# # Fig 3: SFig1.7.1_h0 (h0 functions; right legend; key size/width/gap from CFG)
# #############################################################################

x_h0 <- seq(0, 3, length.out = 300)
df_h0 <- data.frame(
  x = rep(x_h0, 7),
  y = c(x_h0,                                         # y1 = x
        rep(1, length(x_h0)),                         # y1' = 1
        exp(-x_h0),                                   # y2 = e^-x
        -exp(-x_h0),                                  # y2' = -e^-x
        x_h0 * exp(-x_h0),                            # h0 = y1*y2
        (1 - x_h0) * exp(-x_h0),                      # h0' (original label)
        rep(0, length(x_h0))),                        # y = 0
  func = rep(c("y1", "y1p", "y2", "y2p", "h0", "h0p", "zero"),
             each = length(x_h0))
)
df_h0$func <- factor(df_h0$func,
                     levels = c("y1", "y1p", "y2", "y2p",
                                "h0", "h0p", "zero"))
h0_col <- c(y1 = C_BLUE, y1p = C_BLUE,
            y2 = C_GREEN, y2p = C_GREEN,
            h0 = C_ORANGE, h0p = C_ORANGE, zero = C_BLACK)
h0_lty <- c(y1 = "solid", y1p = "dashed",
            y2 = "solid", y2p = "dashed",
            h0 = "solid", h0p = "dashed", zero = "dashed")
h0_lab <- c(
  expression(y[1]==x),                                # y1 = x
  expression(y[1]^{"'"}==1),                          # y1' = 1
  expression(y[2]==e^{-x}),                           # y2 = e^-x
  expression(y[2]^{"'"}==-e^{-x}),                    # y2' = -e^-x
  expression(h[0](x)==y[1]*y[2]),                     # h0 = y1*y2
  expression(h[0]^{"'"}*(x)),                         # h0' kept; (x) at baseline
  expression(y==0)                                    # y = 0
)

p_h0 <- ggplot(df_h0, aes(x = x, y = y, color = func, linetype = func)) +
  geom_line(linewidth = CFG$lw_data) +
  # Key size, line width and gap set in CFG; right position only here.
  scale_color_manual(values = h0_col, labels = h0_lab, guide = key_guide()) +
  scale_linetype_manual(values = h0_lty, labels = h0_lab) +
  ggtitle(expression(h[0]~bold("Correlation Function"))) +
  coord_cartesian(xlim = c(0, 3), ylim = c(-1.2, 3.2)) +
  fun_theme() +
  theme(legend.position = "right")                     # many entries, right legend
save_png(p_h0, "SFig1.7.1_h0", width = 1.5)            # h0 width 1.5 in

# #############################################################################
# # Fig 4: SFig1.7.2_h1 (h1; inline slash to avoid bulky fraction bar)
# #############################################################################

x_h1 <- seq(0, 1, length.out = 300)
x0 <- 0.6
df_h1 <- data.frame(
  x = rep(x_h1, 3),
  y = c((x_h1 / x0) * exp(1 - x_h1 / x0),                       # y1
        ((1 - x_h1) / (1 - x0)) *
          exp(1 - (1 - x_h1) / (1 - x0)),                       # y2
        (x_h1 * (1 - x_h1) / (x0 * (1 - x0))) *
          exp(2 - x_h1 / x0 - (1 - x_h1) / (1 - x0))),          # h1 = y1*y2
  func = rep(c("y1", "y2", "h1"), each = length(x_h1))
)
df_h1$func <- factor(df_h1$func, levels = c("y1", "y2", "h1"))
h1_col <- c(y1 = C_BLUE, y2 = C_GREEN, h1 = C_ORANGE)
h1_lty <- c(y1 = "solid", y2 = "solid", h1 = "solid")
# Literal *"/"* gives a compact slash; plain() keeps all content non-bold.
h1_lab <- c(
  expression(plain(y[1]==(x*"/"*x[0])*exp(1-x*"/"*x[0]))),
  expression(plain(y[2]==((1-x)*"/"*(1-x[0]))*exp(1-(1-x)*"/"*(1-x[0])))),
  expression(plain(h[1](x)==y[1]*y[2]))
)

p_h1 <- ggplot(df_h1, aes(x = x, y = y, color = func, linetype = func)) +
  geom_line(linewidth = CFG$lw_data) +
  # Three-row stacked legend (nrow=3) prevents long formulas overflowing; override.aes sets key width.
  scale_color_manual(values = h1_col, labels = h1_lab,
                     guide = guide_legend(nrow = 3, byrow = TRUE,
                                          override.aes = list(linewidth = CFG$legend_key_lwd))) +
  scale_linetype_manual(values = h1_lty, labels = h1_lab) +
  ggtitle(expression(h[1]~bold("Correlation Function")~(x[0]==0.6))) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.05)) +
  fun_theme() +
  # Legend on the right; center justified; legend text non-bold; no edge margin.
  theme(legend.position = "right",
        legend.justification = "center",
        legend.text = element_text(size = 3.0, face = "plain"),
        legend.margin = margin(0, 0, 0, 0, "pt"))
save_png(p_h1, "SFig1.7.2_h1", width = 2.1)            # h1 width 2.1 in

# #############################################################################
# # Fig 5: SFig1.7.3_h2 (h2; right legend; key size/width/gap from CFG)
# #############################################################################

x_h2 <- seq(0, 1, length.out = 300)
# Five parameter sets (n renamed s).
h2_params <- list(
  list(x0 = 0.6,  s = 0.5, col = C_BLUE),
  list(x0 = 0.75, s = 0.8, col = C_GREEN),
  list(x0 = 0.25, s = 0.8, col = C_ORANGE),
  list(x0 = 0.6,  s = 1,   col = C_PINK),
  list(x0 = 0.6,  s = 2,   col = C_GRAY)
)
df_h2 <- data.frame()
for (p in h2_params) {
  yv <- h2_fun(x_h2, p$x0, p$s)                       # function values
  yp <- h2_prime_fun(x_h2, p$x0, p$s)                 # derivative values
  yp[yp > 3 | yp < -4] <- NA                          # out-of-range derivatives set NA
  df_h2 <- rbind(df_h2,
                 data.frame(x = x_h2, y = yv,
                            func = paste0("h2_", p$s, "_", p$x0)),
                 data.frame(x = x_h2, y = yp,
                            func = paste0("h2p_", p$s, "_", p$x0)))
}
# Factor order: 5 solid then 5 dashed.
h2_levels <- c(
  vapply(h2_params, function(p) paste0("h2_", p$s, "_", p$x0), character(1)),
  vapply(h2_params, function(p) paste0("h2p_", p$s, "_", p$x0), character(1))
)
df_h2$func <- factor(df_h2$func, levels = h2_levels)
h2_col <- setNames(
  c(vapply(h2_params, function(p) p$col, character(1)),
    vapply(h2_params, function(p) p$col, character(1))), h2_levels)
h2_lty <- setNames(rep(c("solid", "dashed"), each = 5), h2_levels)
# Legend expressions: 5 functions and 5 derivatives; parameter named s.
h2_lab <- c(
  expression(h[2](x)*","~x[0]==0.6*","~s==0.5),
  expression(h[2](x)*","~x[0]==0.75*","~s==0.8),
  expression(h[2](x)*","~x[0]==0.25*","~s==0.8),
  expression(h[2](x)*","~x[0]==0.6*","~s==1),
  expression(h[2](x)*","~x[0]==0.6*","~s==2),
  expression(h[2]^{"'"}*(x)*","~x[0]==0.6*","~s==0.5),
  expression(h[2]^{"'"}*(x)*","~x[0]==0.75*","~s==0.8),
  expression(h[2]^{"'"}*(x)*","~x[0]==0.25*","~s==0.8),
  expression(h[2]^{"'"}*(x)*","~x[0]==0.6*","~s==1),
  expression(h[2]^{"'"}*(x)*","~x[0]==0.6*","~s==2)
)

p_h2 <- ggplot(df_h2, aes(x = x, y = y, color = func, linetype = func)) +
  geom_line(linewidth = CFG$lw_data, na.rm = TRUE) +  # ignore NA derivative points
  # Keep 3 x ticks to avoid overlap.
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  scale_color_manual(values = h2_col, labels = h2_lab, guide = key_guide()) +
  scale_linetype_manual(values = h2_lty, labels = h2_lab) +
  ggtitle(expression(h[2]~bold("Correlation Function"))) +
  coord_cartesian(xlim = c(0, 1), ylim = c(-4, 3)) +
  fun_theme() +
  theme(legend.position = "right")                     # 10-entry right legend
save_png(p_h2, "SFig1.7.3_h2", width = 1.8)            # h2 width 1.8 in

# #############################################################################
# # Arrowed axes and ticks shared by Figs 6-8.
# # Inputs: canvas scale xmax/ymax and equilibrium ze; returns a list of axis geoms.
# #############################################################################
phase_axes <- function(xmax, ymax, ze) {
  list(
    # x axis: right from origin, open arrowhead (two-segment V, not filled triangle).
    geom_segment(aes(x = 0, y = 0, xend = xmax * 1.06, yend = 0),
                 linewidth = CFG$lw_axis,
                 arrow = grid::arrow(length = unit(0.06, "in"),
                                     type = "open")),
    # y axis: up from origin, open arrowhead.
    geom_segment(aes(x = 0, y = 0, xend = 0, yend = ymax * 1.06),
                 linewidth = CFG$lw_axis,
                 arrow = grid::arrow(length = unit(0.06, "in"),
                                     type = "open")),
    # x tick at x*.
    geom_segment(aes(x = ze[1], y = 0, xend = ze[1],
                     yend = -ymax * 0.015), linewidth = CFG$lw_axis),
    # y tick at y*.
    geom_segment(aes(x = -xmax * 0.015, y = ze[2], xend = 0,
                     yend = ze[2]), linewidth = CFG$lw_axis),
    # Tick labels (size from phase_axis_text_size; size in mm hence / .pt).
    annotate("text", x = 0, y = -ymax * 0.07, label = "0",
             size = CFG$phase_axis_text_size / .pt, fontface = "bold"),
    annotate("text", x = ze[1], y = -ymax * 0.07, label = 'x*"*"',
             parse = TRUE, size = CFG$phase_axis_text_size / .pt,
             fontface = "bold"),
    annotate("text", x = -xmax * 0.06, y = 0, label = "0",
             size = CFG$phase_axis_text_size / .pt, fontface = "bold"),
    annotate("text", x = -xmax * 0.06, y = ze[2], label = 'y*"*"',
             parse = TRUE, size = CFG$phase_axis_text_size / .pt,
             fontface = "bold"),
    # Axis names x, y (same size).
    annotate("text", x = xmax * 1.07, y = -ymax * 0.03, label = "x",
             size = CFG$phase_axis_text_size / .pt, fontface = "bold"),
    annotate("text", x = -xmax * 0.03, y = ymax * 1.07, label = "y",
             size = CFG$phase_axis_text_size / .pt, fontface = "bold")
  )
}

# x-nullcline (green horizontal dashed): starts at x=0, ends at x=xmax, no overhang.
x_nullcline_seg <- function(xmax, ye)
  geom_segment(aes(x = 0, y = ye, xend = xmax, yend = ye),
               color = C_GREEN, linetype = "dashed",
               linewidth = CFG$lw_ref)

# #############################################################################
# # Fig 6: SFig3.2.3_nullclines_equilibrium (nullclines and interior equilibrium, with title)
# #############################################################################

m6 <- focus
ze6 <- eq_point(m6)
xmax6 <- 2.4 * ze6[1]
ymax6 <- 2.2 * ze6[2]
nc6 <- ynullcline(m6, ymax6)
arrow_L6 <- 0.30
# Two sample points along y-nullcline.
curve_pts6 <- data.frame(
  x = approx(nc6$y, nc6$x, c(0.25, 0.72) * ymax6, rule = 2)$y,
  y = c(0.25, 0.72) * ymax6)
# Two sample points along x-nullcline (avoid right text area).
horiz_pts6 <- data.frame(x = c(0.28, 0.60) * xmax6,
                         y = rep(ze6[2], 2))
fa6a <- field_arrow_df(curve_pts6, m6, arrow_L6)
fa6b <- field_arrow_df(horiz_pts6, m6, arrow_L6)
# Text annotations placed in blank areas, away from lines, points and arrows.
lab6 <- list(
  # y-nullcline label: upper-left blank area.
  annotate("text", x = 0.58 * xmax6, y = 0.96 * ymax6,
           label = "y-nullcline", size = CFG$annot_size / .pt,
           fontface = "bold"),
  # x-nullcline label: above right end of green line, right-aligned.
  annotate("text", x = 0.98 * xmax6, y = ze6[2] * 1.10,
           label = "x-nullcline", hjust = 1,
           size = CFG$annot_size / .pt, fontface = "bold"),
  # Equilibrium three-row label: lower right of orange point, below green line, left-aligned.
  annotate("text", x = ze6[1] + 0.02 * xmax6, y = ze6[2] * 0.85,
           label = "Equilibrium", hjust = 0,
           size = CFG$annot_size / .pt, fontface = "bold"),
  annotate("text", x = ze6[1] + 0.02 * xmax6, y = ze6[2] * 0.72,
           label = "point", hjust = 0,
           size = CFG$annot_size / .pt, fontface = "bold"),
  annotate("text", x = ze6[1] + 0.02 * xmax6, y = ze6[2] * 0.59,
           label = 'E*"("*x*","*y*")"', parse = TRUE, hjust = 0,
           size = CFG$annot_size / .pt, fontface = "bold")
)

p_nc <- ggplot() +
  phase_axes(xmax6, ymax6, ze6) +
  geom_line(data = nc6, aes(x = x, y = y), color = C_BLUE,
            linetype = "dashed", linewidth = CFG$lw_ref) +
  x_nullcline_seg(xmax6, ze6[2]) +
  geom_segment(data = rbind(fa6a, fa6b),
               aes(x = x, y = y, xend = xend, yend = yend),
               color = C_ARROW, linewidth = CFG$lw_data,
               arrow = grid::arrow(length = unit(0.025, "in"),
                                   type = "closed")) +
  geom_point(aes(ze6[1], ze6[2]), color = C_ORANGE,
             size = CFG$pt_eq) +
  lab6 +
  ggtitle("Nullclines and equilibrium") +          # Fig 6 title
  coord_cartesian(xlim = c(-0.12 * xmax6, xmax6 * 1.15),
                  ylim = c(-0.12 * ymax6, ymax6 * 1.15),
                  expand = FALSE) +
  phase_void_theme()
save_png(p_nc, "SFig3.2.3_nullclines_equilibrium")

# #############################################################################
# # Fig 7: SFig3.2.4.1_local_focus (stable focus; 2 spiral paths, with title)
# #############################################################################

m7 <- focus
ze7 <- eq_point(m7)
xmax7 <- 2.4 * ze7[1]
ymax7 <- 2.2 * ze7[2]
nc7 <- ynullcline(m7, ymax7)
r7 <- 0.3
# Two opposite directions (45 and 225 degrees), 2 spiral paths, avoid crowding.
angles7 <- c(45, 225) * pi / 180
paths7 <- lapply(angles7, function(a)
  rk4(ze7 + r7 * c(cos(a), sin(a)), m7, Tmax = 12.5, dt = 0.003))
# One small arrow per path; smaller span and arrow length avoid overlap.
ar7 <- do.call(rbind, lapply(paths7, path_arrows,
                             fracs = 0.08, span = 0.008))
# Two spiral path layers.
traj7 <- lapply(paths7, function(d)
  geom_path(data = d, aes(x = x, y = y), color = "#3A3A3A",
            linewidth = CFG$lw_data))

p_lf <- ggplot() +
  phase_axes(xmax7, ymax7, ze7) +
  geom_line(data = nc7, aes(x = x, y = y), color = C_BLUE,
            linetype = "dashed", linewidth = CFG$lw_ref) +
  x_nullcline_seg(xmax7, ze7[2]) +
  traj7 +
  geom_segment(data = ar7,
               aes(x = x, y = y, xend = xend, yend = yend),
               color = "#3A3A3A", linewidth = CFG$lw_data,
               arrow = grid::arrow(length = unit(0.025, "in"),
                                   type = "open")) +
  geom_point(aes(ze7[1], ze7[2]), color = C_ORANGE,
             size = CFG$pt_eq) +
  # Trajectories label in lower-right blank area, away from spirals and arrows.
  annotate("text", x = 0.60 * xmax7, y = 0.35 * ymax7,
           label = "Trajectories", size = CFG$annot_size / .pt,
           fontface = "bold") +
  ggtitle("Local stable focus") +                  # Fig 7 title
  coord_cartesian(xlim = c(-0.12 * xmax7, xmax7 * 1.15),
                  ylim = c(-0.12 * ymax7, ymax7 * 1.15),
                  expand = FALSE) +
  phase_void_theme()
save_png(p_lf, "SFig3.2.4.1_local_focus")

# #############################################################################
# # Fig 8: SFig3.2.4.2_local_node (stable node; 8 paths = 4 skeleton + 4 curves, with title)
# #############################################################################

m8 <- node
ze8 <- eq_point(m8)
xmax8 <- 2.4 * ze8[1]
ymax8 <- 2.2 * ze8[2]
nc8 <- ynullcline(m8, ymax8)
# Jacobian eigendecomposition; extract slow and fast eigen-directions.
Je8 <- jacobian(ze8, m8)
eg8 <- eigen(Je8)
ord8 <- order(abs(eg8$values))
v_slow8 <- eg8$vectors[, ord8[1]]
v_fast8 <- eg8$vectors[, ord8[2]]
# Four skeleton paths: slow ±, fast ±; show the two eigen-directions.
skeleton_ic8 <- list(ze8 + 0.40 * v_slow8, ze8 - 0.40 * v_slow8,
                     ze8 + 0.30 * v_fast8, ze8 - 0.30 * v_fast8)
# Four off-direction curve ICs; bend toward slow manifold after integration, 8 total.
r_curv8 <- 0.15
curve_ic8 <- list(ze8 + r_curv8 * c( 1,  0.4),
                  ze8 + r_curv8 * c(-0.4,  1),
                  ze8 + r_curv8 * c(-1, -0.4),
                  ze8 + r_curv8 * c( 0.4, -1))
paths8 <- lapply(c(skeleton_ic8, curve_ic8), function(z0)
  trim_eq(rk4(z0, m8, Tmax = 28, dt = 0.004), ze8, tol = 0.012))
ar8 <- do.call(rbind, lapply(paths8, path_arrows,
                             fracs = 0.12, span = 0.008))
# Eight path layers.
traj8 <- lapply(paths8, function(d)
  geom_path(data = d, aes(x = x, y = y), color = "#3A3A3A",
            linewidth = CFG$lw_data))

p_ln <- ggplot() +
  phase_axes(xmax8, ymax8, ze8) +
  geom_line(data = nc8, aes(x = x, y = y), color = C_BLUE,
            linetype = "dashed", linewidth = CFG$lw_ref) +
  x_nullcline_seg(xmax8, ze8[2]) +
  traj8 +
  geom_segment(data = ar8,
               aes(x = x, y = y, xend = xend, yend = yend),
               color = "#3A3A3A", linewidth = CFG$lw_data,
               arrow = grid::arrow(length = unit(0.025, "in"),
                                   type = "open")) +
  geom_point(aes(ze8[1], ze8[2]), color = C_ORANGE,
             size = CFG$pt_eq) +
  # Trajectories label in lower-right blank area, away from paths and arrows.
  annotate("text", x = 0.60 * xmax8, y = 0.35 * ymax8,
           label = "Trajectories", size = CFG$annot_size / .pt,
           fontface = "bold") +
  ggtitle("Local stable node") +                   # Fig 8 title
  coord_cartesian(xlim = c(-0.12 * xmax8, xmax8 * 1.15),
                  ylim = c(-0.12 * ymax8, ymax8 * 1.15),
                  expand = FALSE) +
  phase_void_theme()
save_png(p_ln, "SFig3.2.4.2_local_node")

# #############################################################################
# # Fig 9: SFig3.2.6_convergence_penalty (discrete stability penalty, with title)
# #############################################################################

wc9 <- 1; kc9 <- 100; dTmax9 <- 1
hgrid9 <- seq(0.5, 1.5, length.out = 500)
lrc9 <- wc9 / (1 + 10^(-kc9 * (dTmax9 - hgrid9)))
df_lrc <- data.frame(x = hgrid9, y = lrc9)

p_lrc <- ggplot(df_lrc, aes(x = x, y = y)) +
  geom_vline(xintercept = dTmax9, linetype = "dashed",
             color = C_ARROW, linewidth = CFG$lw_ref) +
  geom_line(color = C_BLACK, linewidth = CFG$lw_data) +
  # Left two-row label: Penalty / region.
  annotate("text", x = 0.72, y = 0.72, label = "Penalty\nregion",
           size = CFG$annot_size / .pt, fontface = "bold") +
  # Right three-row label: Safe / region / (lrc=0).
  annotate("text", x = 1.28, y = 0.42, label = "Safe\nregion\n(lrc=0)",
           size = CFG$annot_size / .pt, fontface = "bold") +
  # Expression labels do not inherit axis boldness; explicit bold() matches Hill tick weight and size.
  scale_x_continuous(breaks = dTmax9,
                     labels = expression(bold(Delta~T[max]))) +
  scale_y_continuous(breaks = c(0, wc9),
                     labels = expression(bold(0), bold(w[c]))) +
  # Axis titles also bold(); size from fun_theme text_size (4.0, same as Hill).
  labs(x = expression(bold(h[max](p))), y = "lrc") +
  ggtitle("Convergence penalty") +                 # Fig 9 title
  coord_cartesian(xlim = c(0.5, 1.5), ylim = c(0, 1.08)) +
  fun_theme()
save_png(p_lrc, "SFig3.2.6_convergence_penalty")

# ---- End --------------------------------------------------------------------
message("All 9 supplementary figures written to: ", FIG_DIR)
