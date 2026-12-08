# =============================================================================
# draw_helix.R
#
# 1. PURPOSE
#    Generate a single, self-contained schematic graphic: a smooth inward
#    spiral that terminates in an arrow. The graphic is rendered on a fully
#    transparent background so that it can be placed on top of other panels
#    in the graphical abstract without obscuring them.
#
# 2. METHOD CONTEXT (why this schematic exists)
#    scDARI models each candidate TF -> TG regulation with Hill-type kinetic
#    equations. The regulatory response is the Hill function
#
#        H(x; K, n) = x^n / (K + x^n),
#
#    which maps an input expression x to an activation in [0, 1]. The kinetic
#    parameters are fitted by minimizing a one-step prediction error, reported
#    as the mean squared error
#
#        MSE = mean( e_f1^2 + e_f2^2 ),
#
#    where e_f1 and e_f2 are the discrete dynamic residuals of the target-gene
#    and transcription-factor state updates, respectively. Parameter estimation
#    combines a global genetic algorithm with a local gradient-ascent refinement
#    (gradient_ascent_train). Gradient ascent starts from an initial parameter
#    vector and repeatedly steps along the gradient of the fitting objective,
#    driving the parameters from a poorly fitted region toward a converged
#    optimum. The inward spiral is the visual metaphor for this iterative
#    convergence: the outer turn denotes the initial, distant parameter state,
#    and the centre denotes the converged optimum that the arrow points to.
#
# 3. WHAT THIS FIGURE IS - AND WHAT IT IS NOT (please read before citing)
#    The spiral is a deterministic, synthetic geometric curve generated solely
#    for illustration. It is NOT the parameter trajectory of a real scDARI run,
#    and it carries no quantitative optimization evidence. No numerical
#    conclusion about convergence speed, fit quality, or model performance may
#    be inferred from its geometry; those claims are supported elsewhere in the
#    paper by the fitted MSE and by the benchmark metrics. The quality criteria
#    here are purely visual: a visibly smooth curve, an unambiguous arrow
#    direction, and a transparent background for seamless compositing.
#
# 4. MATHEMATICAL CONSTRUCTION
#    A progress parameter t is sampled uniformly on [0, 1]. The polar angle and
#    radius evolve as
#
#        theta(t) = (start_angle + 360 * turns * t) * pi / 180,
#        r(t)     = r_outer + (r_end - r_outer) * t.
#
#    The radius decreases linearly (an Archimedean spiral). Multiplying the
#    y-coordinate by ellipse_k turns the circular spiral into a horizontal
#    ellipse. The Cartesian coordinates are therefore
#
#        x(t) = r(t) * cos(theta(t)),
#        y(t) = ellipse_k * r(t) * sin(theta(t)).
#
#    With the defaults, the total angular sweep is 360 * turns = 464.4 degrees
#    (about 1.29 turns), and the tangent at the inner endpoint is vertical
#    (approximately 90 degrees), so the attached arrow points straight upward.
#
# 5. HOW TO READ THE FIGURE
#    The plotting plane is an abstract, normalized space with no axes, ticks, or
#    legend by design; positions have only relative geometric meaning. Reading
#    from the open outer tail toward the centre, the shrinking radius expresses
#    successive refinement steps that approach a fixed point, and the arrow
#    confirms the direction of convergence. A desirable rendering is a smooth,
#    gap-free curve with a clearly oriented arrow; a kinked, segmented, or
#    misdirected curve would be undesirable. The high point density (2000) and
#    rounded line joins are used to guarantee the smooth appearance.
#
# 6. WORKFLOW AND OUTPUT
#    Load packages -> define all tunable parameters -> build the spiral ->
#    attach the arrow and render with a void, transparent theme -> save a 300 dpi
#    transparent PNG through ggsave.
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Packages
#    ggplot2: build the path and save the figure.
#    grid:    provide arrow(), used to place the standard arrow at the path end.
# -----------------------------------------------------------------------------
library(ggplot2)
library(grid)


# -----------------------------------------------------------------------------
# 1. Tunable parameters (all visual adjustments are confined to this section)
# -----------------------------------------------------------------------------

# 1.1 Spiral geometry
ellipse_k   <- 0.70   # y-to-x semi-axis ratio; 1 = circle, smaller = flatter ellipse
n_points    <- 2000   # number of samples; dense enough to make the curve visibly smooth
start_angle <- 225    # starting polar angle in degrees; 225 places the open tail at lower left
turns       <- 1.29   # number of revolutions; gives the intended "about one and a half" look
r_outer     <- 1.00   # outer radius (normalized scale)
r_end       <- 0.17   # inner radius; chosen so the endpoint tangent is vertical

# 1.2 Colour and stroke
line_color  <- "#2A67A8"  # dark, navy-leaning blue used consistently across the figure
line_width  <- 0.3        # path stroke width (ggplot2 linewidth)

# 1.3 Arrow size and style
arrow_length <- 4      # arrow length in pt; larger values produce a longer arrowhead
arrow_angle  <- 60     # half opening angle in degrees; smaller = sharper, larger = broader
arrow_type   <- "open" # "open" = two-line V shape, "closed" = filled triangle

# 1.4 Figure size, resolution and output path
fig_width  <- 1.1      # width in inches
fig_height <- 0.8      # height in inches
dpi        <- 300      # print resolution
out_path   <- "/mnt/i/scDARI_Paper/6-auxiliary/Fig_1_Method_flowchart/helix.png"


# -----------------------------------------------------------------------------
# 2. Build the spiral data
# -----------------------------------------------------------------------------
# Progress parameter: 0 = outer start, 1 = inner endpoint, uniformly sampled.
t <- seq(from = 0, to = 1, length.out = n_points)

# Polar angle in radians; accumulates turns full revolutions over the progress.
theta <- (start_angle + 360 * turns * t) * pi / 180

# Radius decreases linearly from the outer to the inner radius.
radius <- r_outer + (r_end - r_outer) * t

# Cartesian coordinates. The two columns are the planar positions of the curve:
#   x = radius * cos(angle), y = ellipse_k * radius * sin(angle).
helix_df <- data.frame(
  x = radius * cos(theta),
  y = ellipse_k * radius * sin(theta)
)


# -----------------------------------------------------------------------------
# 3. Render the spiral and attach the standard arrow
# -----------------------------------------------------------------------------
# Arrow object: stores length, opening angle and open/closed style. geom_path
# places it at the final point and orients it along the local endpoint tangent.
arrow_obj <- arrow(
  length = unit(arrow_length, "pt"),
  angle  = arrow_angle,
  type   = arrow_type
)

p <- ggplot(helix_df, aes(x = x, y = y)) +
  geom_path(
    color     = line_color,   # stroke colour
    linewidth = line_width,   # stroke width
    linejoin  = "round",      # rounded joins eliminate visible corners
    arrow     = arrow_obj     # arrow at the inner endpoint, aligned to the tangent
  )

p <- p +
  # Equal aspect ratio prevents the ellipse from being stretched.
  coord_fixed(xlim = c(-1.05, 1.05), ylim = c(-0.72, 0.72)) +
  # Remove all axes, ticks, grid lines, legend and border.
  theme_void() +
  # Explicitly make both the panel and the whole plot transparent and remove
  # margins so the graphic can be composited without covering underlying panels.
  theme(
    panel.background = element_rect(fill = "transparent", colour = NA),
    plot.background  = element_rect(fill = "transparent", colour = NA),
    plot.margin      = margin(0, 0, 0, 0)
  )


# -----------------------------------------------------------------------------
# 4. Save the transparent PNG at 300 dpi
# -----------------------------------------------------------------------------
# Ensure the output directory exists, creating intermediate levels if needed.
dir.create(dirname(out_path), recursive = TRUE, showWarnings = TRUE)

ggsave(
  filename = out_path,
  plot     = p,
  width    = fig_width,
  height   = fig_height,
  units    = "in",
  dpi      = dpi,
  bg       = "transparent"   # transparent background for overlay use
)

# Runtime log: confirm successful completion and the destination path.
message("Spiral figure saved to: ", out_path)
# Spiral figure saved to: /mnt/i/scDARI_Paper/6-auxiliary/Fig_1_Method_flowchart/helix.png
