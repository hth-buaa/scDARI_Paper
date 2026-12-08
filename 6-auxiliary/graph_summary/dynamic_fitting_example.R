# ============================================================================
# dynamic_fitting_example.R
# A self-contained, fully synthetic two-dimensional nonlinear dynamical system
# used to illustrate the dynamics-fitting stage of scDARI in the graphical
# abstract: a fitted phase trajectory together with the corresponding time
# courses, drawn as a transparent-background schematic.
#
# ----------------------------------------------------------------------------
# 1. PURPOSE AND SCOPE
#
# scDARI fits a continuous, two-state autonomous dynamical system to a
# regulator (TF) and a target gene (TG). We need an intuitive picture of
# what such a fit looks like. Real fitted objects are large and data-dependent,
# so this script builds a small, deterministic *example* system from scratch,
# with no external data. It is an illustration of the fitting concept, not an
# analysis of a biological dataset; every number is generated inside the file.
#
# The example is deliberately designed to mimic the imperfections of real
# observations around a smooth fitted trajectory: eight observation points
# include two near-duplicate clumps, three local time-order inversions, small
# off-trajectory residuals, and plotting jitter. The fitted trajectory itself
# stays smooth and converges to a single stable equilibrium.
#
# ----------------------------------------------------------------------------
# 2. MATHEMATICAL MODEL
#
# Let the equilibrium be (x_eq, y_eq) and define centered coordinates
#
#       u = x - x_eq,   v = y - y_eq,
#       r = sqrt(u^2 + v^2),   theta = atan2(v, u).
#
# The autonomous system is written in polar coordinates as
#
#   r_dot     = -k * r * (a0 + a1 * r) - r * a2 * sin(3 * theta + ph),   (1)
#   theta_dot =  w0 + w1 * r^2.                                            (2)
#
# Eq. (1) combines a radial, state-dependent damping term with a three-lobed
# angular modulation; Eq. (2) makes the angular speed increase with radius.
# All right-hand-side terms are C-infinity (polynomials and a sine), so a
# high-resolution fixed-step integrator yields a globally smooth trajectory and
# smooth x(t), y(t).
#
# 2.1 Equilibrium and stability
#
# The origin of the centered system, r = 0, is the equilibrium (the red point
# in the phase plot). Dividing Eq. (1) by r gives the specific radial rate
#
#   r_dot / r = -k * (a0 + a1 * r) - a2 * sin(3 * theta + ph).
#
# A sufficient condition for asymptotic stability is that this quantity stay
# strictly negative for every angle and radius reached by the orbit:
#
#   k * (a0 + a1 * r) > a2  for all r on the trajectory.                   (3)
#
# Under condition (3) the radius contracts in every direction while
# theta_dot > 0 keeps the orbit rotating, so the equilibrium is a stable focus
# and the trajectory is an inward (here counter-clockwise) spiral. With the
# parameters below, the observed maximum of r_dot/r is about -2.00, i.e. the
# weakest contraction is still clearly negative; condition (3) holds with a
# margin, and the radius decreases monotonically. The angular modulation never
# reverses the contraction, but it varies the contraction rate, and the
# r-dependent theta_dot varies the turning rate, so the spiral looks eccentric
# with uneven loop spacing rather than like a regular logarithmic spiral.
#
# 2.2 Determining the damping scalar k
#
# k is not tuned by hand. It is fixed by the terminal condition
#
#   r(t_end) = end_dist,   t_end = 1,   end_dist = 0.05,
#
# solved numerically with a one-dimensional root finder (uniroot). This makes
# the integrated orbit end at a prescribed small distance from the equilibrium
# instead of collapsing exactly onto it.
#
# 2.3 Numerical integration
#
# The polar equations are advanced with the classical fourth-order Runge-Kutta
# method (RK4) on a uniform grid of n_grid = 2000 steps. RK4 is fourth-order
# accurate; at this density the local truncation error is far below the pixel
# scale, so the plotted curves are visually smooth and the terminal radius
# matches the root-finding target to better than 1e-6.
#
# ----------------------------------------------------------------------------
# 3. OBSERVATION DESIGN AND INTERPRETABLE QUANTITIES
#
# Eight observation points are placed along the early part of the orbit
# (all before t = 0.25) using rejection sampling.
#
#   - Time slots s1 < ... < s8 are drawn first. Three adjacent swaps are then
#     applied to produce the labelled observation times tobs: pairs (2,3) and
#     (6,7) coincide with the two clumps and pair (4,5) is a non-clump pair.
#     Hence three descending edges appear in tobs (positions 2, 4, 6), modelling
#     observations whose sampling labels do not strictly follow the true
#     along-orbit order.
#   - Clumps are the index pairs (2,3) and (6,7). The secondary point is
#     anchored to the primary point at a small center distance, modelling
#     near-duplicate samples.
#   - Each non-clump point and each clump primary is displaced from the
#     trajectory along the local unit normal by a distance in [off_near,
#     off_far], with the side chosen at random. Point 8 is the single point
#     kept on the trajectory (zero displacement).
#
# Off-trajectory residual (dline): the minimum Euclidean distance from an
# observation point to any point of the fitted trajectory. Small residuals that
# scatter on both sides of the trajectory indicate that the fitted curve
# captures the underlying trend while the deviations behave like unsystematic
# measurement noise, which is the desired outcome. Large residuals, or residuals
# that are systematically biased to one side, would indicate model mismatch and
# be unfavourable. Here the seven off-line points have residuals between 0.06
# and 0.16 against an initial radius of 1.7, with random sides; the residuals
# are small relative to the orbit scale and show no one-sided bias, so the
# fitted trajectory is consistent with the observations.
#
# Time-course jitter: the nominal observation times and nominal on-curve
# coordinates are never changed (they preserve the one-to-one correspondence
# with the phase labels). Only the *drawn* coordinates receive small random
# offsets, so the plotted points sit slightly off the smooth curves. This
# visually separates noisy observations from the fitted trend without breaking
# the label correspondence.
#
# ----------------------------------------------------------------------------
# 4. OUTPUT FIGURES AND HOW TO READ THEM
#
# Three transparent PNGs are produced.
#
#   Figure A (phase portrait, standalone):
#     Axes are minimal arrows anchored at the origin with no tick labels. The
#     dark curve is the fitted trajectory; the arrowhead marks its direction of
#     motion; the red filled point is the equilibrium; white circles with an
#     orange outline and an inner number are the eight observations.
#     Read it as a state-space view: a good stable-focus fit spirals inward and
#     settles next to the equilibrium while observations cluster around the
#     curve. An outward-moving curve would indicate instability, and a closed
#     loop that never contracts would indicate a limit cycle rather than a
#     point attractor. The current orbit winds inward over about 1.38 turns and
#     terminates at distance 0.05 from the equilibrium, which is the intended
#     stable-focus behaviour.
#
#   Figure B (time courses, standalone):
#     Horizontal axis is normalized time/arc-length progress; vertical axis is
#     the state value. The blue curve is x(t), the green curve is y(t), and the
#     matching dashed horizontal lines are their equilibrium reference values
#     (x_eq = 1.4, y_eq = 0.8). Each numbered point is drawn twice, once on each
#     curve, with a border matching that curve.
#     A good fit shows damped oscillations whose amplitude decays toward the
#     dashed references, with noisy points scattered around the smooth curves.
#     Non-decaying or growing amplitude would be unfavourable. Here x(t) dips
#     first and then overshoots before approaching x_eq, while y(t) falls from
#     its high initial value, undershoots, and settles toward y_eq; both show
#     clear amplitude decay, supporting convergence to the stable equilibrium.
#
#   Figure C (combined): Figures A and B placed side by side for the graphical
#     abstract, sharing the same point numbering.
#
# ----------------------------------------------------------------------------
# 5. PIPELINE OVERVIEW
#
#   0. Load packages.
#   1. Define all visual and numerical parameters in one list (cfg).
#   2. Specify the polar ODE, integrate it with RK4, and solve for k.
#   3. Provide geometry helpers (position, unit normal, distance to trajectory).
#   4. Build the eight observations by rejection sampling, then add time-course
#      jitter.
#   5. Define the transparent theme and arrow objects.
#   6-7. Draw the phase portrait and the time-course figure.
#   8. Compose the two panels.
#   9. Save transparent PNGs, choosing ragg when available and falling back to
#      the base cairo-backed png device otherwise.
#
# Dependencies: ggplot2 and patchwork only; grid ships with base R.
# ============================================================================


# ----------------------------------------------------------------------------
# 0. Load packages
# ----------------------------------------------------------------------------
library(ggplot2)   # data and layer grammar used for every plot
library(patchwork) # side-by-side composition of the two panels
# grid is a base package; grid::arrow and grid::unit build the arrowheads.


# ----------------------------------------------------------------------------
# 1. Global configuration: every visual and numerical setting in one place.
#    Line widths use ggplot units; point sizes and text sizes are in mm.
# ----------------------------------------------------------------------------
cfg <- list(
  # ---- Line widths ----
  lw_traj = 0.7,   # phase trajectory
  lw_time = 0.7,   # time-course curves
  lw_dash = 0.7,   # equilibrium reference dashes
  lw_axis = 0.7,   # manual coordinate axes

  # ---- Point sizes ----
  size_eq    = 3.0, # equilibrium (red filled point)
  size_obs   = 3.0, # observation circle diameter
  obs_stroke = 0.7, # observation outline thickness

  # ---- Text size ----
  label_size = 2.0, # number inside each observation circle

  # ---- Colors ----
  col_traj   = "#3a3a3a", # trajectory and trajectory arrow
  col_eq     = "red",     # equilibrium
  col_obs_ph = "#c47f06", # phase observation outline (white fill, orange edge)
  col_x      = "#2b70b8", # x(t) curve, x point border, x reference dash
  col_y      = "#2e7d32", # all y(t)-related elements
  col_num    = "#111111", # numbers inside observation circles

  # ---- Polar ODE coefficients ----
  a0 = 1.4, a1 = 0.9,    # radial damping: constant and radius terms
  a2 = 0.95, ph = 0.5,   # three-lobed angular modulation of damping
  w0 = 7.5, w1 = 4.0,    # angular speed: constant plus r^2 term, always positive

  # ---- Fixed geometry (absolute coordinates) ----
  x_eq = 1.4, y_eq = 0.8,  # equilibrium
  x0   = 0.6, y0   = 2.3,  # trajectory start

  # ---- Time horizon and terminal condition ----
  n_grid   = 2000L,     # RK4 steps (high density gives visually smooth curves)
  n_obs    = 8L,        # number of observations
  rng_seed = 123L,      # first seed tried; later seeds are attempted if needed
  t_end    = 1.0,       # terminal time
  end_dist = 0.05,      # terminal radius used to solve for k
  t_arrow  = 0.30,      # time of the trajectory direction arrow (30% progress)

  # ---- Time-course plotting jitter (points are close to, but not on, curves) ----
  jit_dt_lo = 0.003, jit_dt_hi = 0.011, # absolute horizontal (time) jitter
  jit_dv_lo = 0.018, jit_dv_hi = 0.045, # absolute vertical (value) jitter
  jit_clump_E = 1.55, # normalized anchor distance of a clump secondary point

  # ---- Observation time windows ----
  t1_lo = 0.01, t1_hi = 0.045, # time of point 1
  g_lo  = 0.024, g_hi = 0.032, # time gap inside a clump (kept separable)
  go_lo = 0.016, go_hi = 0.040,# other random gaps
  t_max_obs = 0.24,            # largest observation time (< arrow time 0.30)

  # ---- Normal displacement (off the curve but following its trend) ----
  off_near = 0.05, # minimum off-line distance (clearly not on the curve)
  off_far  = 0.16, # maximum off-line distance (does not leave the local trend)

  # ---- Phase-plane pairwise distances ----
  ph_min   = 0.070, # minimum center distance for non-clump pairs
  clump_lo = 0.050, # clump center distance, lower bound
  clump_hi = 0.065, # clump center distance, upper bound

  # ---- Ellipse readability metric for the time-course points ----
  # Two points are treated as separable when
  #   E = sqrt((dt / a_t)^2 + (dv / b_v)^2) >= e_req.
  # Calibrated for the figure sizes below and size_obs = 3.0; re-calibrate if
  # the output dimensions or point size are changed substantially.
  a_t = 0.0138, b_v = 0.0523, e_req = 1.6,

  # ---- Trajectory arrow (head only, no visible shaft) ----
  arrow_tiny_len = 0.001,  # near-zero invisible segment carrying the head
  arrow_head     = 3.6,    # arrowhead length (mm)
  arrow_type     = "open", # open or closed arrowhead
  arrow_angle    = 20,     # arrowhead opening angle (degrees)

  # ---- Coordinate-axis end arrows ----
  axis_head = 4.0, axis_type = "open", axis_angle = 22,

  # ---- Output ----
  out_dir = "/mnt/i/scDARI_Paper/6-auxiliary/graph_summary",
  out_name = "Figure Summary: Dynamics.png",
  # Output dimensions in inches; the combined figure is saved at 9 x 3.
  fig_w = 9, fig_h = 3,
  phase_w = 2.8, phase_h = 2.4,
  time_w = 4, time_h = 2.4,
  dpi = 300
)


# ----------------------------------------------------------------------------
# 2. Nonlinear ODE right-hand side and RK4 integrator
# ----------------------------------------------------------------------------
x_eq <- cfg$x_eq; y_eq <- cfg$y_eq
u0 <- cfg$x0 - x_eq                 # centered u of the start
v0 <- cfg$y0 - y_eq                 # centered v of the start
r0     <- sqrt(u0^2 + v0^2)         # initial radius
theta0 <- atan2(v0, u0)             # initial polar angle

# Polar ODE right-hand side; k is the damping scalar to be solved for.
rhs <- function(r, th, k) {
  r_dot <- -k * r * (cfg$a0 + cfg$a1 * r) -
           r * cfg$a2 * sin(3 * th + cfg$ph)
  th_dot <- cfg$w0 + cfg$w1 * r^2
  c(r_dot, th_dot)
}

# Classical fourth-order Runge-Kutta integration; returns full r and theta.
integrate_sys <- function(k, dt = 1 / cfg$n_grid) {
  n <- cfg$n_grid
  r  <- numeric(n + 1); th <- numeric(n + 1)
  r[1] <- r0; th[1] <- theta0
  for (i in seq_len(n)) {
    k1 <- rhs(r[i], th[i], k)
    k2 <- rhs(r[i] + dt/2 * k1[1], th[i] + dt/2 * k1[2], k)
    k3 <- rhs(r[i] + dt/2 * k2[1], th[i] + dt/2 * k2[2], k)
    k4 <- rhs(r[i] + dt * k3[1], th[i] + dt * k3[2], k)
    r[i + 1]  <- r[i]  + dt/6 * (k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
    th[i + 1] <- th[i] + dt/6 * (k1[2] + 2*k2[2] + 2*k3[2] + k4[2])
  }
  list(r = r, th = th)
}

# Solve for k so that the terminal radius equals end_dist.
end_r <- function(k) integrate_sys(k)$r[cfg$n_grid + 1]
k_sol <- uniroot(function(k) end_r(k) - cfg$end_dist,
                 interval = c(0.2, 6), tol = 1e-9)$root

# Generate the main trajectory with the solved damping scalar.
res <- integrate_sys(k_sol)
t_grid <- seq(0, cfg$t_end, length.out = cfg$n_grid + 1)
dat <- data.frame(
  t = t_grid,
  x = x_eq + res$r * cos(res$th),
  y = y_eq + res$r * sin(res$th)
)

# Run log: main trajectory self-check.
cat("==== Main trajectory self-check ====\n")
cat("k =", round(k_sol, 5),
    " min x =", round(min(dat$x), 4),
    " min y =", round(min(dat$y), 4), "(both > 0)\n")
cat("start =", round(dat$x[1], 4), round(dat$y[1], 4),
    " end =", round(dat$x[length(dat$x)], 4), round(dat$y[length(dat$y)], 4),
    " terminal radius =", round(res$r[length(res$r)], 4), "\n")
cat("total rotation (turns) =",
    round((res$th[length(res$th)] - theta0) / 2 / pi, 3),
    " min theta_dot =", round(min(cfg$w0 + cfg$w1 * res$r^2), 3), "\n")
# ==== Main trajectory self-check ====
# k = 2.01631  min x = 0.1941  min y = 0.1323 (both > 0)
# start = 0.6 2.3  end = 1.3875 0.7516  terminal radius = 0.05 
# total rotation (turns) = 1.382  min theta_dot = 7.51

# Hard constraints: first quadrant, exact start, terminal radius, counter-clockwise.
stopifnot(min(dat$x) > 0, min(dat$y) > 0,
          isTRUE(all.equal(dat$x[1], cfg$x0)),
          isTRUE(all.equal(dat$y[1], cfg$y0)),
          abs(res$r[length(res$r)] - cfg$end_dist) < 1e-6,
          min(cfg$w0 + cfg$w1 * res$r^2) > 0)


# ----------------------------------------------------------------------------
# 3. Geometry helpers: position at a given time, unit normal, distance to curve
# ----------------------------------------------------------------------------
# Position on the trajectory at time tt (linear interpolation of r and theta).
pos_at <- function(tt) {
  rr <- approx(t_grid, res$r, tt)$y
  hh <- approx(t_grid, res$th, tt)$y
  c(x_eq + rr * cos(hh), y_eq + rr * sin(hh))
}

# Unit normal at time tt: the tangent from two nearby points rotated by 90 deg.
normal_at <- function(tt) {
  e <- 0.0015
  p1 <- pos_at(tt - e); p2 <- pos_at(tt + e)
  dv <- p2 - p1; tx <- dv / sqrt(sum(dv^2))
  c(-tx[2], tx[1])
}

# Minimum Euclidean distance from an arbitrary point to the gridded trajectory.
dline_fun <- function(px, py)
  sqrt(min((dat$x - px)^2 + (dat$y - py)^2))


# ----------------------------------------------------------------------------
# 4. Build the observations: time slots plus three swaps, normal displacement
#    and clump anchoring; rejection sampling until every constraint is met.
# ----------------------------------------------------------------------------
# Clump index pairs (two points each) and the single on-trajectory point.
clumpA <- c(2, 3); clumpB <- c(6, 7); on_id <- 8
normal_ids <- c(1, 4, 5, 8)              # points with independent normal offsets
main_ids   <- c(clumpA[1], clumpB[1])    # clump primary points: 2, 6
sub_ids    <- c(clumpA[2], clumpB[2])    # clump secondary points: 3, 7

# All lower-triangle pairs and an unordered test for a specific pair.
all_pairs <- which(lower.tri(matrix(0, cfg$n_obs, cfg$n_obs)), arr.ind = TRUE)
match_pair <- function(ap, a, b)
  ((ap[,1] == a & ap[,2] == b) | (ap[,1] == b & ap[,2] == a))

# One construction attempt at a fixed seed; returns a fail marker on failure.
build_once <- function(seed, maxtry = 4000) {
  set.seed(seed)
  for (trial in seq_len(maxtry)) {
    # ---- 4.1 Increasing time slots s1 < ... < s8 ----
    s1 <- runif(1, cfg$t1_lo, cfg$t1_hi)
    g23 <- runif(1, cfg$g_lo, cfg$g_hi)  # gap 2-3 (clump)
    g67 <- runif(1, cfg$g_lo, cfg$g_hi)  # gap 6-7 (clump)
    go <- runif(5, cfg$go_lo, cfg$go_hi) # the other five gaps
    s <- numeric(8); s[1] <- s1
    s[2] <- s[1] + go[1]; s[3] <- s[2] + g23; s[4] <- s[3] + go[2]
    s[5] <- s[4] + go[3]; s[6] <- s[5] + go[4]; s[7] <- s[6] + g67
    s[8] <- s[7] + go[5]
    if (s[8] > cfg$t_max_obs) next                    # maximum time constraint
    if (max(diff(s)) / min(diff(s)) <= 1.6) next      # reject near-uniform gaps

    # ---- 4.2 Labelled times tobs: three adjacent swaps create inversions ----
    # Swaps (2,3) and (6,7) lie on the clumps; swap (4,5) is a non-clump pair.
    tobs <- s
    tobs[2] <- s[3]; tobs[3] <- s[2]
    tobs[6] <- s[7]; tobs[7] <- s[6]
    tobs[4] <- s[5]; tobs[5] <- s[4]

    # ---- 4.3 Independent points and clump primaries: base plus normal offset ----
    P <- matrix(NA_real_, 8, 2)
    for (i in c(normal_ids, main_ids)) {
      B <- pos_at(tobs[i]); nrm <- normal_at(tobs[i])
      d <- if (i == on_id) 0 else runif(1, cfg$off_near, cfg$off_far)
      side <- if (i == on_id) 1 else sample(c(-1, 1), 1)
      P[i, ] <- B + side * d * nrm
    }
    # ---- 4.4 Clump secondaries: anchor to the primary with a small displacement ----
    placed <- TRUE
    for (k in seq_len(2)) {
      mid <- main_ids[k]; sid <- sub_ids[k]; ok <- FALSE
      for (ang_try in seq_len(25)) {
        a <- runif(1, 0, 2 * pi)
        rc <- runif(1, cfg$clump_lo, cfg$clump_hi)
        cand <- P[mid, ] + rc * c(cos(a), sin(a))
        if (any(cand < 0.03)) next                     # stay in the first quadrant
        dl <- dline_fun(cand[1], cand[2])
        if (dl < cfg$off_near || dl > cfg$off_far) next
        P[sid, ] <- cand; ok <- TRUE; break
      }
      if (!ok) { placed <- FALSE; break }
    }
    if (!placed) next
    if (any(P < 0.03)) next

    # ---- 4.5 Off-line distance: point 8 on the curve, the rest in [near, far] ----
    dline <- apply(P, 1, function(q) dline_fun(q[1], q[2]))
    if (dline[on_id] > 0.02) next
    offs <- setdiff(seq_len(8), on_id)
    if (any(dline[offs] < cfg$off_near) || any(dline[offs] > cfg$off_far)) next

    # ---- 4.6 Pairwise distances: clumps in range, all others at least ph_min ----
    D <- as.matrix(dist(P))
    dA <- D[clumpA[1], clumpA[2]]; dB <- D[clumpB[1], clumpB[2]]
    if (dA < cfg$clump_lo || dA > cfg$clump_hi ||
        dB < cfg$clump_lo || dB > cfg$clump_hi) next
    is_cl <- match_pair(all_pairs, clumpA[1], clumpA[2]) |
             match_pair(all_pairs, clumpB[1], clumpB[2])
    if (any(D[lower.tri(D)][!is_cl] < cfg$ph_min)) next

    return(list(tobs = tobs, P = P, dline = dline,
                dA = dA, dB = dB, trial = trial, seed = seed))
  }
  list(fail = TRUE)
}

# Ellipse readability check: all points must be separable in both subplots.
ellipse_ok <- function(r) {
  for (cc in seq_len(2)) {
    vv <- vapply(r$tobs, function(tt) pos_at(tt)[cc], numeric(1))
    for (i in seq_len(7)) for (j in (i + 1):8) {
      e <- sqrt(((r$tobs[i] - r$tobs[j]) / cfg$a_t)^2 +
                ((vv[i] - vv[j]) / cfg$b_v)^2)
      if (e < cfg$e_req) return(FALSE)
    }
  }
  TRUE
}

# Try seeds starting from rng_seed until geometry and readability both pass.
good <- NULL
for (seed in cfg$rng_seed + 0:60) {
  r <- build_once(seed)
  if (is.null(r$fail) && ellipse_ok(r)) { good <- r; break }
}
stopifnot(!is.null(good))

# Phase observations (phase-plane coordinates after displacement).
obs <- data.frame(id = seq_len(8), t = good$tobs,
                  x = good$P[, 1], y = good$P[, 2])
# Nominal on-curve coordinates: the true x and y at each observation time.
obs$xv <- vapply(good$tobs, function(tt) pos_at(tt)[1], numeric(1))
obs$yv <- vapply(good$tobs, function(tt) pos_at(tt)[2], numeric(1))

# Run log: observation construction.
cat("Observations built, seed =", good$seed,
    " inner attempts =", good$trial, "\n")
cat("tobs =", paste(round(good$tobs, 4), collapse = " "), "\n")
cat("descending edges (expected 2, 4, 6):", which(diff(good$tobs) < 0), "\n")
cat("clump distances A, B =", round(good$dA, 4), round(good$dB, 4),
    " on-line point =", on_id, "\n")
cat("off-trajectory distances:\n"); print(round(good$dline, 3))
# Observations built, seed = 123  inner attempts = 1 
# tobs = 0.0201 0.0876 0.0573 0.1432 0.1261 0.1992 0.1719 0.2366 
# descending edges (expected 2, 4, 6): 2 4 6 
# clump distances A, B = 0.0643 0.0604  on-line point = 8 
# off-trajectory distances:
# [1] 0.111 0.061 0.061 0.155 0.125 0.077 0.128 0.000

# ---- 4.7 Time-course jitter: points sit slightly off the smooth curves ----
# Rationale: nominal times and nominal curve points are retained, so all timing
# rules and the one-to-one correspondence with phase labels remain intact; only
# drawing coordinates are perturbed. Independent points get small 2D offsets,
# while clump secondaries are anchored beside their primaries, keeping the two
# clumps compact and readable regardless of their nominal time gap.
rnd_jit <- function(lo, hi) sample(c(-1, 1), 1) * runif(1, lo, hi)
norm_t <- function(tt) tt / cfg$a_t   # map time into ellipse coordinates
norm_v <- function(vv) vv / cfg$b_v   # map value into ellipse coordinates
jit_ok <- FALSE
for (jatt in seq_len(8000)) {
  ddt <- numeric(8); ddv <- numeric(8)
  # Independent points (including the on-line point 8) get separate jitter.
  for (i in normal_ids) {
    ddt[i] <- rnd_jit(cfg$jit_dt_lo, cfg$jit_dt_hi)
    ddv[i] <- rnd_jit(cfg$jit_dv_lo, cfg$jit_dv_hi)
  }
  # Clump primaries get separate jitter.
  for (m in main_ids) {
    ddt[m] <- rnd_jit(cfg$jit_dt_lo, cfg$jit_dt_hi)
    ddv[m] <- rnd_jit(cfg$jit_dv_lo, cfg$jit_dv_hi)
  }
  t_draw <- good$tobs + ddt        # drawn horizontal positions
  x_draw <- obs$xv + ddv           # drawn vertical positions in the x subplot
  y_draw <- obs$yv + ddv           # drawn vertical positions in the y subplot

  # Anchor clump secondaries so their normalized distance to the primary is
  # exactly jit_clump_E in each subplot.
  anchored <- TRUE
  for (k in seq_len(2)) {
    m <- main_ids[k]; s <- sub_ids[k]; ok <- FALSE
    for (ang_try in seq_len(40)) {
      ang <- runif(1, 0, 2 * pi)
      dnt <- cfg$jit_clump_E * cos(ang)              # shared normalized time shift
      if (abs(dnt) >= cfg$jit_clump_E * 0.98) next   # keep the vertical term real
      dnv_abs <- sqrt(cfg$jit_clump_E^2 - dnt^2)     # vertical shift (fixed total)
      cxt <- (norm_t(t_draw[m]) + dnt) * cfg$a_t
      cxv <- (norm_v(x_draw[m]) + sample(c(-1, 1), 1) * dnv_abs) * cfg$b_v
      if (cxt < 0.004 || cxv < 0.05) next
      cyv <- (norm_v(y_draw[m]) + sample(c(-1, 1), 1) * dnv_abs) * cfg$b_v
      if (cyv < 0.05) next
      t_draw[s] <- cxt; x_draw[s] <- cxv; y_draw[s] <- cyv
      ok <- TRUE; break
    }
    if (!ok) { anchored <- FALSE; break }
  }
  if (!anchored) next
  if (any(t_draw < 0.004) || any(x_draw < 0.05) || any(y_draw < 0.05)) next

  # Non-clump pairs must not overlap under the ellipse metric.
  ap <- which(lower.tri(matrix(0, 8, 8)), arr.ind = TRUE)
  is_cl <- match_pair(ap, clumpA[1], clumpA[2]) |
           match_pair(ap, clumpB[1], clumpB[2])
  reject <- FALSE
  for (cc in seq_len(2)) {
    vv <- if (cc == 1) x_draw else y_draw
    E <- sqrt(((t_draw[ap[,1]] - t_draw[ap[,2]]) / cfg$a_t)^2 +
              ((vv[ap[,1]] - vv[ap[,2]]) / cfg$b_v)^2)
    if (any(E[!is_cl] < cfg$e_req)) { reject <- TRUE; break }
  }
  if (reject) next

  obs$t_draw  <- t_draw
  obs$xv_draw <- x_draw
  obs$yv_draw <- y_draw
  jit_ok <- TRUE
  jit_info <- list(ddt = t_draw - good$tobs,
                   ddv_x = x_draw - obs$xv, attempt = jatt)
  break
}
stopifnot(jit_ok)

# Run log: time-course jitter.
cat("Jitter built, attempts =", jit_info$attempt, "\n")
cat("time offsets:", paste(round(jit_info$ddt, 4), collapse = " "), "\n")
cat("value offsets:", paste(round(jit_info$ddv_x, 4), collapse = " "), "\n")
# Jitter built, attempts = 1 
# time offsets: -0.011 -0.0049 0.0277 0.0078 -0.0102 0.006 0.0466 0.0068 
# value offsets: -0.0371 -0.0292 0.2024 -0.022 -0.0395 -0.0217 0.242 -0.0238 


# ----------------------------------------------------------------------------
# 5. Minimal transparent theme and arrow objects
# ----------------------------------------------------------------------------
theme_clean <- theme(
  plot.background  = element_rect(fill = "transparent", colour = NA),
  panel.background = element_rect(fill = "transparent", colour = NA),
  panel.border     = element_blank(),
  panel.grid       = element_blank(),
  axis.line        = element_blank(),
  axis.ticks       = element_blank(),
  axis.text        = element_blank(),
  axis.title       = element_blank(),
  legend.position  = "none"
)
axis_arrow_obj <- grid::arrow(length = grid::unit(cfg$axis_head, "mm"),
                             type = cfg$axis_type, angle = cfg$axis_angle)
traj_arrow_obj <- grid::arrow(length = grid::unit(cfg$arrow_head, "mm"),
                             type = cfg$arrow_type, angle = cfg$arrow_angle)


# ----------------------------------------------------------------------------
# 6. Left panel: phase portrait (direction arrow at t = 0.30, manual axes)
# ----------------------------------------------------------------------------
x_max <- max(dat$x, obs$x) + 0.4
y_max <- max(dat$y, obs$y) + 0.4

# Direction arrow: two nearby points define the tangent; only a near-zero segment
# is kept, so visually only the arrowhead remains.
p_b <- pos_at(cfg$t_arrow - 0.002)
p_a <- pos_at(cfg$t_arrow)
p_p <- pos_at(cfg$t_arrow + 0.002)
dv_t <- p_p - p_b
ux_t <- dv_t / sqrt(sum(dv_t^2))
arrow_tbl <- data.frame(
  x = p_a[1] - ux_t[1] * cfg$arrow_tiny_len,
  y = p_a[2] - ux_t[2] * cfg$arrow_tiny_len,
  xend = p_a[1], yend = p_a[2]
)

p_phase <- ggplot() +
  geom_path(data = dat, aes(x = x, y = y),
            colour = cfg$col_traj, linewidth = cfg$lw_traj) +
  # Direction arrowhead with no visible shaft, pointing along the motion.
  geom_segment(data = arrow_tbl,
               aes(x = x, y = y, xend = xend, yend = yend),
               colour = cfg$col_traj, linewidth = cfg$lw_traj,
               arrow = traj_arrow_obj) +
  annotate("point", x = x_eq, y = y_eq, colour = cfg$col_eq,
           size = cfg$size_eq) +
  # Observations: white fill, orange outline, inner number.
  geom_point(data = obs, aes(x = x, y = y), shape = 21,
             fill = "white", colour = cfg$col_obs_ph,
             size = cfg$size_obs, stroke = cfg$obs_stroke) +
  geom_text(data = obs, aes(x = x, y = y, label = id),
            size = cfg$label_size, colour = cfg$col_num) +
  # Manual axes (two arrowed segments only); constant aes avoids length warnings.
  geom_segment(aes(x = 0, y = 0, xend = x_max, yend = 0),
               colour = "#222222", linewidth = cfg$lw_axis,
               arrow = axis_arrow_obj) +
  geom_segment(aes(x = 0, y = 0, xend = 0, yend = y_max),
               colour = "#222222", linewidth = cfg$lw_axis,
               arrow = axis_arrow_obj) +
  coord_fixed(ratio = 1, xlim = c(0, x_max), ylim = c(0, y_max),
              expand = FALSE, clip = "off") +
  theme_clean


# ----------------------------------------------------------------------------
# 7. Right panel: time courses (horizontal axis 0-1.15; 16 numbered points)
# ----------------------------------------------------------------------------
y_min_t <- min(dat$x, dat$y) - 0.18
y_max_t <- max(dat$x, dat$y) + 0.22

p_time <- ggplot() +
  # Equilibrium reference dashes, drawn over t in 0-1 only.
  geom_segment(aes(x = 0, y = x_eq, xend = 1, yend = x_eq),
               linetype = "dashed", colour = cfg$col_x,
               linewidth = cfg$lw_dash) +
  geom_segment(aes(x = 0, y = y_eq, xend = 1, yend = y_eq),
               linetype = "dashed", colour = cfg$col_y,
               linewidth = cfg$lw_dash) +
  geom_line(data = dat, aes(x = t, y = x), colour = cfg$col_x,
            linewidth = cfg$lw_time) +
  geom_line(data = dat, aes(x = t, y = y), colour = cfg$col_y,
            linewidth = cfg$lw_time) +
  # Eight x points (jittered coordinates, border matching the x curve).
  geom_point(data = obs, aes(x = t_draw, y = xv_draw), shape = 21,
             fill = "white", colour = cfg$col_x,
             size = cfg$size_obs, stroke = cfg$obs_stroke) +
  geom_text(data = obs, aes(x = t_draw, y = xv_draw, label = id),
            size = cfg$label_size, colour = cfg$col_num) +
  # Eight y points (jittered coordinates, border matching the y curve).
  geom_point(data = obs, aes(x = t_draw, y = yv_draw), shape = 21,
             fill = "white", colour = cfg$col_y,
             size = cfg$size_obs, stroke = cfg$obs_stroke) +
  geom_text(data = obs, aes(x = t_draw, y = yv_draw, label = id),
            size = cfg$label_size, colour = cfg$col_num) +
  # Manual axes (arrowed); horizontal range 0-1.15.
  geom_segment(aes(x = 0, y = y_min_t, xend = 1.12, yend = y_min_t),
               colour = "#222222", linewidth = cfg$lw_axis,
               arrow = axis_arrow_obj) +
  geom_segment(aes(x = 0, y = y_min_t, xend = 0, yend = y_max_t),
               colour = "#222222", linewidth = cfg$lw_axis,
               arrow = axis_arrow_obj) +
  coord_cartesian(xlim = c(0, 1.15), ylim = c(y_min_t, y_max_t),
                  clip = "off") +
  theme_clean


# ----------------------------------------------------------------------------
# 8. Compose the two panels (force transparent background at the patchwork level)
# ----------------------------------------------------------------------------
p_all <- (p_phase + p_time + plot_layout(nrow = 1, widths = c(1, 1.5))) &
  theme(plot.background  = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA))


# ----------------------------------------------------------------------------
# 9. Save transparent PNGs. Prefer ragg; otherwise use the cairo-backed base png.
# ----------------------------------------------------------------------------
dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
if (dir.exists(cfg$out_dir)) {
  out_path <- file.path(cfg$out_dir, cfg$out_name)
} else {
  out_path <- file.path(getwd(), cfg$out_name)
  warning("Output directory unavailable; saving to: ", out_path)
}

# Select the raster device once so the same save call works in both environments.
png_device <- if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png
} else {
  grDevices::png
}
save_png <- function(plot_obj, file, width, height) {
  ggsave(file, plot_obj, width = width, height = height,
         dpi = cfg$dpi, bg = "transparent", device = png_device)
}

save_png(p_all, out_path, cfg$fig_w, cfg$fig_h)
save_png(p_phase, file.path(cfg$out_dir, "Figure Summary: Dynamics Trajectory.png"),
         cfg$phase_w, cfg$phase_h)
save_png(p_time, file.path(cfg$out_dir, "Figure Summary: Dynamics Time Evolution Curve.png"),
         cfg$time_w, cfg$time_h)

# Run log: output.
cat("Figure saved:", out_path, "\n")
cat("File size (KB):", round(file.info(out_path)$size / 1024, 1), "\n")
# Figure saved: /mnt/i/scDARI_Paper/6-auxiliary/graph_summary/Figure Summary: Dynamics.png 
# File size (KB): 114.9 
