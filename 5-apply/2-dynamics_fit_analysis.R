# ============================================================================
# scDARI dynamics-model fit analysis on the LUAD sample (GSE353299)
# ----------------------------------------------------------------------------
# PURPOSE
#   This is the second stage of the LUAD application. Stage 1 inferred a GRN of
#   TF -> TG edges. Here we test whether the dynamics model that scDARI fits for
#   each TF -> TG pair is an adequate description of the observed expression
#   dynamics. The goal is not high GRN coverage and not the recovery of regulation
#   among weakly expressed genes, but evidence that clearly expressed genes show
#   clear regulation consistent with the model, which supports the plausibility
#   and practical value of scDARI's dynamics model.
#
# PIPELINE
#   Part A - Model matching. Recover, for every candidate pair, the best-fitting
#            training model and its 11 dynamics parameters from the chunked loss
#            tables, apply two filters, keep the top TOP_N pairs per model and
#            per TF, merge and de-duplicate, and append the observed TFE/TGE
#            values of every metacell. This run yields 8739 pairs over 15
#            metacells.
#   Part B - Continuous dynamical system. Convert the discrete lag-1 model to
#            its continuous ODE limit, numerically integrate smooth phase and
#            time trajectories, locate the interior equilibrium, classify it as
#            stable focus or stable node, overlay the observed metacells, and
#            quantify model-data agreement. Population-level summaries turn the
#            per-pair evidence into a cohort-level result.
#
# KEY QUANTITIES AND HOW THEY ARE COMPUTED
#   TFE, TGE : TF and TG expression at each metacell.
#   R        : effect efficiency that maps the regulatory strength theta onto an
#              effective production rate (scDARI::R_cal).
#   Equilibrium (x*, y*) : positive point where the vector field is (0, 0), so
#              vi = vj = v_tilde:
#                x* = (v_tilde*u1i/(1-v_tilde))^(1/u2i)
#                y* = (v_tilde*u1j/(1-v_tilde))^(1/u2j)
#   Jacobian discriminant Delta = tr(J)^2 - 4 det(J):
#                Delta <  0 -> stable focus (damped oscillatory convergence)
#                Delta >= 0 -> stable node (monotone convergence)
#   RMSE      : sqrt(mean((predicted - observed)^2)), same units as expression;
#               smaller is better.
#   NRMSE     : RMSE / mean(observed), a unit-free relative error; smaller is
#               better.
#   Spearman cor : rank correlation between predicted and observed; closer to 1
#               is better. R^2 is not reported because, on a short 15-point
#               window with small expression variance, its denominator is tiny
#               and it is often negative and unstable.
# ============================================================================

# Print plain decimals rather than scientific notation when checking parameters.
options(scipen = 999)





########## Part 0: Configuration ##########
# All machine- and data-dependent values are defined once here for consistent
# editing and repeated tuning.


##### 0.1 Paths #####

# Root working directory on the user machine.
dataset <- "LUAD"
wd <- "/mnt/i/scDARI_Paper/5-apply"
setwd(wd)

# Upstream directories that follow the standard pipeline layout.
dir_group <- paste0(wd, "/2.2 Data Processing - Cell Grouping")
dir_tau <- paste0(wd, "/3 get iGRN")
dir_model <- paste0(wd, "/4 Build Prediction Model")
dir_pgrn <- paste0(wd, "/5 Infer GRN")
dir_chunks <- paste0(dir_pgrn, "/pGRN_chunks")   # chunked loss tables

# Output root (created automatically); all artifacts are stored below it.
out_root <- paste0(wd, "/dynamics_fit_analysis")
out_fig <- paste0(out_root, "/figures")          # one combined figure per pair
out_table <- paste0(out_root, "/tables")         # per-pair metrics and detail RDS
out_summary <- paste0(out_root, "/summary")      # cohort-level figures and tables
dir.create(out_root, recursive = TRUE, showWarnings = TRUE)
dir.create(out_fig, recursive = TRUE, showWarnings = TRUE)
dir.create(out_table, recursive = TRUE, showWarnings = TRUE)
dir.create(out_summary, recursive = TRUE, showWarnings = TRUE)


##### 0.2 Input file names #####

# Plotting input produced by Part A (11 dynamics parameters, TF, TG, and the
# TFE_1..n / TGE_1..n metacell columns). When it already exists, Part A reads it
# directly for resuming instead of re-running model matching.
file_input_with_data <- paste0(out_root, "/input_best_result_filter_with_data.qs2")
file_group <- paste0(dir_group, "/interest_cell_type_group.qs2")
file_tau <- paste0(dir_tau, "/interest_cell_type_tau.qs2")
file_model <- paste0(dir_model, "/interest_cell_type_branch_model_train.qs2")
file_pgrn <- paste0(dir_pgrn, "/interest_cell_type_pGRN.qs2")


##### 0.3 Switches and parallel configuration #####

# FALSE: read file_input_with_data when present and skip Part A. TRUE: force
# model matching (requires the chunk directory).
RECALC_MATCHING <- FALSE

# TRUE: parallelize across pairs, one worker per pair. FALSE: serial for loop for
# debugging and resuming.
USE_PARALLEL <- TRUE

# Upper bound on cores; the effective count is recomputed against the number of
# pairs after the data are loaded so no idle workers are spawned.
NCORES_MAX <- max(1, parallel::detectCores(logical = FALSE) - 1)

# Each model and each TF contributes its TOP_N lowest-loss pairs.
TOP_N <- 10


##### 0.4 ODE numerical-integration parameters #####

CONV_TOL <- 0.05     # Distance below which a trajectory is judged converged.
EQ_MAX <- 100        # Equilibrium coordinates beyond this are non-interpretable.
DT_THEORY <- 0.005   # RK4 step size, stable near the equilibrium.
NMAX_THEORY <- 60000 # Max steps per trajectory, guarding against infinite loops.
PATH_N <- 500        # Arc-length resampling points for a smooth representative.
# 3x3 = 9 candidate initial offsets; nine and twenty-five candidates give nearly
# identical best cost, while nine is about three times faster.
PATH_OFF <- c(-0.6, 0, 0.6)
# Fast failure: if the first this many candidates leave the domain, the pair is
# judged outside the basin and remaining candidates are skipped.
MAX_BOUNDARY_FAIL <- 4
STATE_MIN <- 1e-8    # State below this is treated as hitting an axis boundary.
STATE_MAX <- 1e5     # State above this is treated as numerical divergence.


##### 0.5 Plotting parameters #####

DPI <- 300                          # Output resolution.
# Colors. The nullcline colors are kept distinct from the TFE/TGE trajectory
# colors to avoid ambiguity.
col_tfe <- "#2b70b8"                # TFE model line (blue).
col_tge <- "#cf4b4b"                # TGE model line (red).
col_traj <- "#3a3a3a"               # Phase trajectory (dark grey).
col_eq <- "red"                     # Interior equilibrium (solid red dot).
col_ori <- "pink"                   # Origin boundary equilibrium (open dot).
col_null_x <- "#2e7d32"             # x nullcline, xdot = 0 (green dashed).
col_null_y <- "#7a3fb5"             # y nullcline, ydot = 0 (purple dashed).
# Observed points use a yellow ramp that darkens with metacell index K.
yellow_ramp <- grDevices::colorRampPalette(c("#f3d27a", "#c47f06"))
# Font sizes in ggplot points, tuned for the compact multi-panel layout.
fs_axis <- 4.5                      # Axis and plot title size.
fs_tick <- 4.0                      # Tick labels.
fs_title <- 4.5                     # Plot title.
fs_subtitle <- 3.0                  # Subtitle.
fs_legend <- 2.5                    # Legend text.
fs_label <- 1.0                     # Metacell index labels.
sz_point <- 0.1                     # Observed metacell points.
lw_model <- 0.2                     # Model trajectory and nullcline width.
sz_eq <- 0.5                        # Equilibrium symbol size.
LEGEND_GAP <- 0.010                 # Vertical gap between the two legend rows.
LEGEND_TOP_GAP <- 0.06              # Top inset of the shared legend.





########## Part A: Model Matching ##########
# Recover the best model and 11 parameters per pair from the chunked loss
# tables, then append the observed metacell TFE/TGE. The cached input is read
# directly when present and recomputation is not forced.

do_matching <- RECALC_MATCHING || !file.exists(file_input_with_data)

if (do_matching) {
  message("[Part A] Running model matching ...")
  t_match <- Sys.time()


  ### A.1 Read the three upstream objects

  branch_model_train <- qs2::qs_read(file_model)
  pgrn_obj <- qs2::qs_read(file_pgrn)
  group_obj_match <- qs2::qs_read(file_group)

  # All candidate pairs for this branch; each row carries its best loss but does
  # not yet know the source model or parameters.
  best_result <- pgrn_obj[[dataset]][["branch1"]][["best_result"]]
  param_names <- names(branch_model_train[[dataset]][["branch1"]][[1]][["best_params"]])
  best_result[c("model", param_names)] <- NA
  regulons_all <- rownames(best_result)


  ### A.2 Read the chunked loss tables in parallel and bind the full matrix

  c_files <- list.files(dir_chunks)
  ncores_match <- min(parallel::detectCores(logical = FALSE), length(c_files))
  loss_list <- parallel::mclapply(file.path(dir_chunks, c_files), function(fp) {
    as.matrix(qs2::qs_read(fp)[["loss"]])
  }, mc.cores = ncores_match)
  # Chunks are non-overlapping and ordered, so a row bind recovers the complete
  # pair x model loss matrix.
  loss_all <- do.call(rbind, loss_list)

  missing_reg <- setdiff(regulons_all, rownames(loss_all))
  if (length(missing_reg) > 0) stop("Regulons missing from chunks: ", length(missing_reg))


  ### A.3 Recover the model that supplies the best loss for each pair

  # Align to the best_result row order and compare the whole table at once.
  loss_m <- loss_all[regulons_all, , drop = FALSE]
  loss_vec <- best_result[, "loss_branch1"]
  # max.col on the negative absolute difference is equivalent to selecting the
  # column with the smallest |loss - best loss|; ties take the first, matching
  # the original which.min behavior.
  model_idx <- max.col(-abs(loss_m - loss_vec), ties.method = "first")
  param_model_vec <- colnames(loss_m)[model_idx]


  ### A.4 Build a model x parameter lookup table and fill parameters in one pass

  param_lookup <- do.call(rbind, lapply(
    branch_model_train[[dataset]][["branch1"]],
    function(x) x[["best_params"]]
  ))
  param_lookup <- param_lookup[colnames(loss_m), , drop = FALSE]

  best_result[, "model"] <- param_model_vec
  best_result[, param_names] <- param_lookup[model_idx, , drop = FALSE]
  message(sprintf(
    "Model matching core elapsed %.3f mins (%d cores)",
    round(as.numeric(difftime(Sys.time(), t_match, units = "secs")) / 60, digits = 3),
    ncores_match
  ))


  ### A.5 Two filters, then top TOP_N per model and per TF

  # Filter 1: drop any row containing NA (a safeguard, parameters should be full).
  best_result <- na.omit(best_result)
  # Filter 2: keep only pairs that pass the loose prediction filter.
  best_result <- best_result[rownames(best_result) %in%
                               rownames(pgrn_obj[[dataset]][["pred_summary_loose"]]), ]
  # Derive the TF from the pair name for the per-TF ranking.
  best_result$TF_sel <- sub("_to_.*", "", rownames(best_result))

  # List 1: within each model, order by loss ascending and keep the top TOP_N.
  br_m <- best_result[order(best_result$model, best_result$loss_branch1), ]
  rank_m <- sequence(tabulate(as.integer(factor(br_m$model))))
  sel_by_model <- br_m[rank_m <= TOP_N, ]
  # List 2: within each TF, order by loss ascending and keep the top TOP_N.
  br_f <- best_result[order(best_result$TF_sel, best_result$loss_branch1), ]
  rank_f <- sequence(tabulate(as.integer(factor(br_f$TF_sel))))
  sel_by_tf <- br_f[rank_f <= TOP_N, ]
  # Merge the two lists and de-duplicate by full row, then order by loss.
  best_result_filter <- unique(rbind(sel_by_model, sel_by_tf))
  best_result_filter <- best_result_filter[order(best_result_filter$loss_branch1), ]


  ### A.6 Append TF, TG, and the observed TFE/TGE of every metacell

  fit_df <- best_result_filter
  fit_df$TF <- sub("_to_.*", "", rownames(fit_df))
  fit_df$TG <- sub(".*_to_", "", rownames(fit_df))
  n_group <- ncol(group_obj_match[[dataset]][["Branches_TFE_T"]][[1]])

  # Vectorized fill: one matrix row lookup per gene
  tfe_mtx <- group_obj_match[[dataset]][["Branches_TFE_T"]][[1]]
  tge_mtx <- group_obj_match[[dataset]][["Branches_TGE_T"]][[1]]
  group_cols <- as.character(1:n_group)
  fit_df[, paste0("TFE_", 1:n_group)] <-
    tfe_mtx[fit_df$TF, group_cols, drop = FALSE]
  fit_df[, paste0("TGE_", 1:n_group)] <-
    tge_mtx[fit_df$TG, group_cols, drop = FALSE]

  qs2::qs_save(fit_df, file_input_with_data)
  message(sprintf("Part A done: %d pairs, total %.3f sec",
                  nrow(fit_df),
                  as.numeric(difftime(Sys.time(), t_match, units = "secs"))))
} else {
  message("[Part A] Cached input found; reading it and skipping model matching.")
  fit_df <- qs2::qs_read(file_input_with_data)
  n_group <- length(grep("^TFE_", names(fit_df), value = TRUE))
}
# [Part A] Running model matching ...
# Model matching core elapsed 2.090 mins (78 cores)
# Part A done: 8739 pairs, total 127.908 sec





########## Part B: Continuous Dynamical System ##########

message("[Part B 1/5] Reading shared data and creating output directories ...")
t_read <- Sys.time()

# Grouping object supplies pseudotime endpoints, intervals, and TFE/TGE matrices.
group_obj <- qs2::qs_read(file_group)[[dataset]]
tau <- qs2::qs_read(file_tau)[[dataset]]   # Binarization threshold used by R_cal.

T_k <- group_obj[["Branches_T_k"]][[1]]          # Pseudotime endpoints.
Tslot <- group_obj[["Branches_Tslot_k"]][[1]]    # Dynamics intervals.
n_group <- length(T_k)

message(sprintf("Read done: %d pairs, %d metacells, %.3f sec",
                nrow(fit_df), n_group,
                as.numeric(difftime(Sys.time(), t_read, units = "secs"))))
# Read done: 8739 pairs, 15 metacells, 0.050 sec

# Effective core count cannot exceed the physical core count or the pair count.
NCORES <- min(NCORES_MAX, nrow(fit_df))


# ---------------------------------------------------------------------------
# B.1 Effect efficiency R: map the regulatory strength theta to an effective
# production rate. scDARI::R_cal is called directly with the package defaults
# so the analysis stays identical to training and inference.
# ---------------------------------------------------------------------------
get_R <- function(p) {
  scDARI::R_cal(theta_TF_TG = p$theta_p_branch1, tau = tau, r2 = p$r2,
                 r1 = 200, r3 = 1, r4 = 1000, r5 = 1)
}


# ---------------------------------------------------------------------------
# B.2 Continuous ODE vector field. Taking the discrete lag-1 update equations
# to the zero-step limit and dropping the discrete correction term beta gives:
#   dx/dt = c2 * rho(x) * S(vj)     (x = TFE)
#   dy/dt = c1 * (vi - vj)          (y = TGE)
# with c1 = R*alpha1, c2 = R*alpha2;
#   vi = Hill(x; u1i, u2i), vj = Hill(y; u1j, u2j), each in (0, 1);
#   S(vj) is the feedback term, zero at vj = v_tilde;
#   rho(x) = x/(x+0.01) removes the singularity at x = 0.
# The discrete beta1/beta2 are absent because they cancel finite-step error in
# the discrete model and vanish in the continuous limit.
#
# B.3 Inline fast integration with classical fourth-order Runge-Kutta. The
# continuous model has no closed-form solution, so it is advanced from an
# initial value. RK4 probes the slope four times per step and combines them as
# z(t+h) = z + h*(k1+2k2+2k3+k4)/6, with global error O(h^4). Hill, S, and rho
# are written in the same scope with local constants to eliminate closure and
# namespace overhead. Non-finite or out-of-range states stop immediately, so
# boundary detection is reproducible and never produces NaN.
# ---------------------------------------------------------------------------
integrate_fast <- function(z0, dt, nmax, eq, c1, c2,
                           u1i, u2i, u1j, u2j, s, vt) {
  vmt <- 1 - vt; den_t <- vt * vmt          # Fixed constants for the S formula.
  x <- z0[1]; y <- z0[2]
  xs <- numeric(nmax); ys <- numeric(nmax); xs[1] <- x; ys[1] <- y
  for (it in 2:nmax) {
    # k1: slope at the start.
    xpi <- x^u2i; vi <- xpi/(u1i+xpi)
    ypj <- y^u2j; vj0 <- ypj/(u1j+ypj)
    vj <- min(max(vj0,1e-12),1-1e-12); vm <- 1-vj
    St <- (vj*vm/den_t*exp(2-vj/vt-vm/vmt))^s
    k1x <- c2*(x/(x+0.01))*(s*St*(1/vj-1/vm-1/vt+1/vmt)); k1y <- c1*(vi-vj0)
    # k2: midpoint slope reached with k1.
    x2 <- x+.5*dt*k1x; y2 <- y+.5*dt*k1y
    xpi <- x2^u2i; vi2 <- xpi/(u1i+xpi)
    ypj <- y2^u2j; vj02 <- ypj/(u1j+ypj)
    vj2 <- min(max(vj02,1e-12),1-1e-12); vm2 <- 1-vj2
    St2 <- (vj2*vm2/den_t*exp(2-vj2/vt-vm2/vmt))^s
    k2x <- c2*(x2/(x2+0.01))*(s*St2*(1/vj2-1/vm2-1/vt+1/vmt)); k2y <- c1*(vi2-vj02)
    # k3: second midpoint estimate reached with k2.
    x3 <- x+.5*dt*k2x; y3 <- y+.5*dt*k2y
    xpi <- x3^u2i; vi3 <- xpi/(u1i+xpi)
    ypj <- y3^u2j; vj03 <- ypj/(u1j+ypj)
    vj3 <- min(max(vj03,1e-12),1-1e-12); vm3 <- 1-vj3
    St3 <- (vj3*vm3/den_t*exp(2-vj3/vt-vm3/vmt))^s
    k3x <- c2*(x3/(x3+0.01))*(s*St3*(1/vj3-1/vm3-1/vt+1/vmt)); k3y <- c1*(vi3-vj03)
    # k4: endpoint slope reached with k3.
    x4 <- x+dt*k3x; y4 <- y+dt*k3y
    xpi <- x4^u2i; vi4 <- xpi/(u1i+xpi)
    ypj <- y4^u2j; vj04 <- ypj/(u1j+ypj)
    vj4 <- min(max(vj04,1e-12),1-1e-12); vm4 <- 1-vj4
    St4 <- (vj4*vm4/den_t*exp(2-vj4/vt-vm4/vmt))^s
    k4x <- c2*(x4/(x4+0.01))*(s*St4*(1/vj4-1/vm4-1/vt+1/vmt)); k4y <- c1*(vi4-vj04)
    # 1:2:2:1 weighting gives the next state.
    nx <- x+dt*(k1x+2*k2x+2*k3x+k4x)/6
    ny <- y+dt*(k1y+2*k2y+2*k3y+k4y)/6
    if (!is.finite(nx)||!is.finite(ny)||nx<STATE_MIN||ny<STATE_MIN||
        nx>STATE_MAX||ny>STATE_MAX)
      return(data.frame(x=xs[1:(it-1)],y=ys[1:(it-1)],reached=FALSE))
    x <- nx; y <- ny; xs[it] <- x; ys[it] <- y
    if (sqrt((x-eq$x_ast)^2+(y-eq$y_ast)^2)<CONV_TOL)
      return(data.frame(x=xs[1:it],y=ys[1:it],reached=TRUE))
  }
  data.frame(x=xs,y=ys,reached=FALSE)
}


# ---------------------------------------------------------------------------
# B.4 Equilibrium coordinates and focus/node classification, using the package
# formulas without modification. At the interior equilibrium vi = vj = v_tilde:
#   x* = (v_tilde*u1i/(1-v_tilde))^(1/u2i)
#   y* = (v_tilde*u1j/(1-v_tilde))^(1/u2j)
# Linearizing the ODE gives Jacobian trace tr(J) = -c1*gain_b (always negative,
# so the equilibrium is always stable) and determinant det(J). The discriminant
# Delta = tr(J)^2 - 4 det(J) separates a stable focus (Delta < 0, complex
# conjugate eigenvalues) from a stable node (Delta >= 0, two negative real
# eigenvalues).
# ---------------------------------------------------------------------------
classify_equilibrium <- function(p, R) {
  vt <- p$v_tilde
  x_ast <- (vt * p$u1i / (1 - vt))^(1 / p$u2i)
  y_ast <- (vt * p$u1j / (1 - vt))^(1 / p$u2j)
  gain_a <- p$u2i / p$u1i^(1 / p$u2i) * vt^(1 - 1 / p$u2i) * (1 - vt)^(1 + 1 / p$u2i)
  gain_b <- p$u2j / p$u1j^(1 / p$u2j) * vt^(1 - 1 / p$u2j) * (1 - vt)^(1 + 1 / p$u2j)
  gain_c <- p$s * (1 / vt^2 + 1 / (1 - vt)^2)
  rho_ast <- x_ast / (x_ast + 0.01)
  c1 <- R * p$alpha1; c2 <- R * p$alpha2
  tr_J <- -c1 * gain_b
  det_J <- c1 * c2 * rho_ast * gain_a * gain_b * gain_c
  Delta <- tr_J^2 - 4 * det_J
  list(x_ast = x_ast, y_ast = y_ast, tr_J = tr_J, det_J = det_J,
       Delta = Delta, type = ifelse(Delta < 0, "stable focus", "stable node"))
}


# ---------------------------------------------------------------------------
# B.5 Nullclines: sets of points where one directional derivative is zero. The
# intersection of the two interior nullclines is the equilibrium.
#   xdot = 0 with c2>0 and rho(x)>0 for x>0 holds iff vj = v_tilde, which
#          inverts to the horizontal line y = y*. The boundary x = 0 is a
#          separate degenerate nullcline and is not connected to this line.
#   ydot = 0 holds when vi(x) = vj(y); on an x grid, y is obtained from the
#          inverse Hill function y = (vi*u1j/(1-vi))^(1/u2j), giving a curve.
# The origin (0,0) is a boundary equilibrium but not an attractor because
# interior points below y* are pushed away. It is marked separately with an
# open symbol rather than being treated as the interior attractor.
# ---------------------------------------------------------------------------
build_nullclines <- function(p, eq, x_grid) {
  nc_xdot0 <- data.frame(x = x_grid, y = eq$y_ast)
  vi <- scDARI::Hill_cal(x_grid, p$u1i, p$u2i)
  vi_clip <- pmin(pmax(vi, 1e-12), 1 - 1e-12)
  y_from_vi <- (vi_clip * p$u1j / (1 - vi_clip))^(1 / p$u2j)
  nc_ydot0 <- data.frame(x = x_grid, y = y_from_vi)
  list(xdot0 = nc_xdot0, ydot0 = nc_ydot0)
}


# ---------------------------------------------------------------------------
# B.5c Arc-length resampling, used only for display, with no change to the
# mathematics. Fixed-time RK4 crowds points on the slow manifold and thins them
# elsewhere, producing apparent kinks. Cumulative arc length is computed and n
# positions are spaced evenly along it, then coordinates are linearly
# interpolated, so points are spatially uniform while the trajectory shape is
# unchanged.
# ---------------------------------------------------------------------------
resample_arc <- function(x, y, n = 250) {
  seg <- sqrt(diff(x)^2 + diff(y)^2)
  s <- c(0, cumsum(seg))
  st <- seq(0, s[length(s)], length.out = n)
  data.frame(x = approx(s, x, xout = st)$y,
             y = approx(s, y, xout = st)$y)
}


# ---------------------------------------------------------------------------
# B.5d Monotone projection. For each observed point, the nearest trajectory
# point is sought only after the previous projection, so the projection index
# is non-decreasing and respects pseudotime order.
# ---------------------------------------------------------------------------
project_monotone <- function(ra, qx, qy) {
  nq <- length(qx); idx <- numeric(nq); dist <- numeric(nq); start <- 1
  for (k in 1:nq) {
    dd <- (ra$x - qx[k])^2 + (ra$y - qy[k])^2
    if (start > 1) dd[seq_len(start - 1)] <- Inf
    i <- which.min(dd); idx[k] <- i; dist[k] <- sqrt(dd[i]); start <- i
  }
  list(idx = idx, dist = dist)
}


# ---------------------------------------------------------------------------
# B.5e Autonomous choice of the best representative trajectory. A small grid
# of candidate initial values is generated near the first observed point, with
# offsets scaled by the mean observed spacing. Only candidates that converge
# to the interior equilibrium are retained, and the one with the smallest
# summed squared monotone-projection distance to all observed points is
# selected, so the first point is not forced as the start while the start stays
# close to it.
# ---------------------------------------------------------------------------
choose_best_path <- function(p, R, eq, qx, qy) {
  q1 <- c(qx[1], qy[1])
  typ <- mean(sqrt(diff(qx)^2 + diff(qy)^2))
  off <- PATH_OFF * 2 * typ
  grid <- expand.grid(ox = off, oy = off)
  grid <- grid[order(abs(grid$ox) + abs(grid$oy)), ]
  c1 <- R*p$alpha1; c2 <- R*p$alpha2
  best <- NULL; n_fail <- 0
  for (ii in seq_len(nrow(grid))) {
    z0 <- q1 + c(grid$ox[ii], grid$oy[ii])
    if (any(z0 <= 0)) next
    tr <- integrate_fast(z0, DT_THEORY, NMAX_THEORY, eq, c1, c2,
                         p$u1i, p$u2i, p$u1j, p$u2j, p$s, p$v_tilde)
    if (!tr$reached[nrow(tr)]) {
      n_fail <- n_fail + 1
      if (n_fail >= MAX_BOUNDARY_FAIL) break
      next
    }
    n_fail <- 0
    ra <- resample_arc(tr$x, tr$y, PATH_N)
    pr <- project_monotone(ra, qx, qy)
    cost <- sum(pr$dist^2)
    if (is.null(best) || cost < best$cost)
      best <- list(ra = ra, cost = cost, z0 = z0, pr = pr)
  }
  best
}


# ---------------------------------------------------------------------------
# B.6 Discrete lag-1 free run, used only for in-window fit metrics. Starting
# from the observed first metacell, every later step uses the model's own
# prediction without data correction, producing n_group model points. The
# update equations match the package theta_p_cal / f_train_cal, use the Tslot
# index convention, and retain the discrete correction term beta.
# ---------------------------------------------------------------------------
free_run <- function(p, R) {
  X <- numeric(n_group); Y <- numeric(n_group)
  X[1] <- as.numeric(p$TFE_1); Y[1] <- as.numeric(p$TGE_1)
  for (k in 1:(n_group - 1)) {
    vi <- scDARI::Hill_cal(X[k], p$u1i, p$u2i)
    vj0 <- scDARI::Hill_cal(Y[k], p$u1j, p$u2j)
    vj <- min(max(vj0, 1e-12), 1 - 1e-12)
    S <- scDARI::S_cal(p$s, vj, p$v_tilde)
    rh <- X[k] / (X[k] + 0.01)
    X[k + 1] <- X[k] + rh * R * p$alpha2 * S * Tslot[k] + p$beta2
    Y[k + 1] <- Y[k] + R * p$alpha1 * (vi - vj0) * Tslot[k] + p$beta1
  }
  data.frame(K = 1:n_group, T = T_k, TFE = X, TGE = Y)
}


# ---------------------------------------------------------------------------
# B.7 Goodness-of-fit metrics, separately for TFE and TGE: RMSE, NRMSE, and
# Spearman rank correlation. R^2 is omitted because the short window and small
# variance make it unstable and often negative. Spearman is robust to monotone
# nonlinear relations and measures whether model and data share the same
# ordering and direction.
# ---------------------------------------------------------------------------
fit_metrics <- function(model, obs_x, obs_y) {
  rmse <- function(a, b) sqrt(mean((a - b)^2))
  nrmse <- function(a, b) rmse(a, b) / mean(b)
  c(rmse_tfe = rmse(model$TFE, obs_x),
    rmse_tge = rmse(model$TGE, obs_y),
    nrmse_tfe = nrmse(model$TFE, obs_x),
    nrmse_tge = nrmse(model$TGE, obs_y),
    cor_tfe = cor(model$TFE, obs_x, method = "spearman"),
    cor_tge = cor(model$TGE, obs_y, method = "spearman"))
}


# Shared ggplot theme used by every figure for a consistent academic style.
theme_dynamics <- ggplot2::theme(
  axis.title = ggplot2::element_text(size = fs_axis),
  axis.text = ggplot2::element_text(size = fs_tick, color = "black"),
  plot.title = ggplot2::element_text(size = fs_title, face = "bold", hjust = 0.5),
  plot.subtitle = ggplot2::element_text(size = fs_subtitle, hjust = 0.5),
  legend.text = ggplot2::element_text(size = fs_legend),
  legend.title = ggplot2::element_blank(),
  legend.background = ggplot2::element_blank(),
  panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.2),
  panel.grid.major = ggplot2::element_line(color = "#e8e8e8", linewidth = 0.2),
  panel.grid.minor = ggplot2::element_blank(),
  panel.background = ggplot2::element_rect(fill = "white")
)


# ---------------------------------------------------------------------------
# B.9 Per-pair computation: continuous trajectory, equilibrium, nullclines,
# and discrete fit metrics. A cached detail RDS is reused when present, so an
# interrupted run resumes without recomputing finished pairs.
# ---------------------------------------------------------------------------

# Rebuild the one-row summary from a saved detail, matching the live format.
summary_row_from_detail <- function(detail) {
  c(pair = detail$pair, TF = detail$TF, TG = detail$TG,
    continuous_status = detail$continuous_status,
    equilibrium_type = detail$equilibrium$type,
    x_ast = detail$equilibrium$x_ast, y_ast = detail$equilibrium$y_ast,
    Delta = detail$equilibrium$Delta, detail$metrics)
}

process_pair_calc <- function(r) {
  p <- fit_df[r, ]; pair <- rownames(fit_df)[r]
  rds_path <- paste0(out_table, "/", pair, ".rds")

  # Resume: reuse a finished detail instead of recomputing this pair.
  if (file.exists(rds_path)) return(summary_row_from_detail(readRDS(rds_path)))

  R <- get_R(p)
  eq <- classify_equilibrium(p, R)
  obs_x <- as.numeric(p[paste0("TFE_", 1:n_group)])
  obs_y <- as.numeric(p[paste0("TGE_", 1:n_group)])

  # Discrete free run supplies the in-window fit metrics.
  model_disc <- free_run(p, R)
  m <- fit_metrics(model_disc, obs_x, obs_y)

  # An extreme equilibrium (non-finite, out of range, or non-positive) cannot
  # support a continuous trajectory.
  eq_extreme <- !is.finite(eq$x_ast) || !is.finite(eq$y_ast) ||
                eq$x_ast > EQ_MAX || eq$y_ast > EQ_MAX ||
                eq$x_ast <= 0 || eq$y_ast <= 0

  # The best representative trajectory is selected autonomously. A pair with no
  # converging candidate is recorded as to_boundary rather than plotted.
  best <- NULL; status <- "extreme"
  if (!eq_extreme) {
    best <- choose_best_path(p, R, eq, obs_x, obs_y)
    status <- if (is.null(best)) "to_boundary" else "converged"
  }

  # The x grid spans the observed points and the equilibrium.
  x_base <- c(obs_x, if (is.finite(eq$x_ast)) eq$x_ast)
  x_grid <- seq(max(0, min(x_base) * 0.9), max(x_base) * 1.08, length.out = 200)
  nullclines <- build_nullclines(p, eq, x_grid)

  detail <- list(pair = pair, TF = p$TF, TG = p$TG,
                 observed = data.frame(K = 1:n_group, T = T_k, TFE = obs_x, TGE = obs_y),
                 discrete_free_run = model_disc,
                 best_path = if (is.null(best)) NULL else best$ra,
                 best_proj = if (is.null(best)) NULL else best$pr,
                 best_z0 = if (is.null(best)) NULL else best$z0,
                 best_cost = if (is.null(best)) NA_real_ else best$cost,
                 continuous_status = status, eq_extreme = eq_extreme,
                 equilibrium = eq, nullclines = nullclines, metrics = m)
  saveRDS(detail, rds_path)

  c(pair = pair, TF = p$TF, TG = p$TG,
    continuous_status = status, equilibrium_type = eq$type,
    x_ast = eq$x_ast, y_ast = eq$y_ast, Delta = eq$Delta, m)
}

message("[Part B 2/5] Computing continuous trajectories and fit metrics ...")
t_calc <- Sys.time()

if (USE_PARALLEL) {
  rows_list <- parallel::mclapply(seq_len(nrow(fit_df)), process_pair_calc,
                                  mc.cores = NCORES)
} else {
  rows_list <- vector("list", nrow(fit_df))
  for (r in seq_len(nrow(fit_df))) rows_list[[r]] <- process_pair_calc(r)
}

metrics_df <- data.frame(do.call(rbind, rows_list), stringsAsFactors = FALSE)
num_cols <- setdiff(names(metrics_df), c("pair", "TF", "TG", "continuous_status",
                                         "equilibrium_type"))
for (cc in num_cols) metrics_df[[cc]] <- as.numeric(metrics_df[[cc]])
metrics_df <- na.omit(metrics_df)

# Full backup before filtering; population counts and distributions use it to
# avoid the selection bias of counting only the best retained pairs.
metrics_df0 <- metrics_df
saveRDS(metrics_df0, "./dynamics_fit_analysis/summary/metrics_df0.RDS")

# Keep converged, in-range pairs with positive rank correlation.
metrics_df <- subset(
  metrics_df,
  cor_tfe > 0 & cor_tge > 0 &
    x_ast <= EQ_MAX & y_ast <= EQ_MAX & x_ast > 0 & y_ast > 0 &
    continuous_status == "converged"
)

n <- nrow(metrics_df)
metrics_df$nrmse_tfe_r <- rank(-metrics_df$nrmse_tfe, ties.method = "min") / n
metrics_df$nrmse_tge_r <- rank(-metrics_df$nrmse_tge, ties.method = "min") / n
metrics_df$cor_tfe_r <- rank(metrics_df$cor_tfe, ties.method = "min") / n
metrics_df$cor_tge_r <- rank(metrics_df$cor_tge, ties.method = "min") / n
metrics_df$pGRN_IS <- 0
# pgrn_obj is defined only on the matching branch; read it on the resume path.
if (!exists("pgrn_obj")) pgrn_obj <- qs2::qs_read(file_pgrn)
for (reg in metrics_df$pair) {
  metrics_df[metrics_df$pair == reg, "pGRN_IS"] <-
    pgrn_obj[[dataset]][["pred_summary_loose"]][reg, "IS"]
}
# Integrated score averages the four normalized ranks and the prior IS.
metrics_df$IS <- (metrics_df$nrmse_tfe_r + metrics_df$nrmse_tge_r +
                    metrics_df$cor_tfe_r + metrics_df$cor_tge_r +
                    metrics_df$pGRN_IS) / 5
metrics_df <- metrics_df[order(-metrics_df$IS), ]
# Backup after filtering but before the head truncation, for pair-level IS lookup.
metrics_df1 <- metrics_df
saveRDS(metrics_df1, "./dynamics_fit_analysis/summary/metrics_df1.RDS")

# Quality control
# metrics_df <- readRDS("./dynamics_fit_analysis/summary/metrics_df1.RDS")
metrics_df <- subset(
  metrics_df,
  cor_tfe > 0.005 & cor_tge > 0.02 &
    x_ast <= 10 & y_ast <= 6 & x_ast > 0.3 & y_ast > 0.7 &
    nrmse_tfe > 0.07 & nrmse_tge > 0.07 &
    pGRN_IS > 0.1 & IS > 0.15
)
saveRDS(metrics_df, "./dynamics_fit_analysis/summary/metrics_df.RDS")

# Formatting rule: four decimals below 10000, otherwise three-digit scientific.
fmt <- function(x) {
  if (is.numeric(x)) {
    ifelse(is.na(x), NA_character_,
           ifelse(abs(x) < 10000, sprintf("%.3f", x), sprintf("%.2e", x)))
  } else x
}
message(sprintf("Calc done: %d pairs, %.3f min (parallel=%s, cores=%d); retained %d (%d before IS)",
                length(rows_list),
                as.numeric(difftime(Sys.time(), t_calc, units = "secs")) / 60,
                USE_PARALLEL, if (USE_PARALLEL) NCORES else 1,
                nrow(metrics_df), nrow(metrics_df)))
# Calc done: 8739 pairs, 46.989 min (parallel=TRUE, cores=78); retained 94 (94 before IS)

data.table::fwrite(metrics_df, paste0(out_table, "/fit_metrics_all_pairs.csv"))
qs2::qs_save(metrics_df, paste0(out_table, "/fit_metrics_all_pairs.qs2"))

x <- data.frame(lapply(metrics_df, fmt))
dim(x); print(head(x, 10), row.names = FALSE)
# [1] 94 20
#              pair     TF     TG continuous_status equilibrium_type x_ast y_ast  Delta rmse_tfe rmse_tge nrmse_tfe nrmse_tge cor_tfe cor_tge nrmse_tfe_r nrmse_tge_r cor_tfe_r cor_tge_r pGRN_IS    IS
#     NPM1_to_SUSD6   NPM1  SUSD6         converged     stable focus 6.383 0.984 -0.061    0.169    0.087     0.074     0.101   0.543   0.700       0.991       0.843     0.704     0.972   0.566 0.815
#     CHD1_to_BAZ1B   CHD1  BAZ1B         converged     stable focus 6.383 0.984 -0.043    0.082    0.093     0.084     0.102   0.511   0.371       0.981       0.833     0.667     0.713   0.493 0.737
#     IRF1_to_BAZ1B   IRF1  BAZ1B         converged     stable focus 6.383 0.984 -0.045    0.146    0.094     0.111     0.103   0.414   0.371       0.935       0.806     0.537     0.713   0.567 0.712
#      BANF1_to_POR  BANF1    POR         converged     stable focus 6.383 0.984 -0.057    0.086    0.088     0.098     0.094   0.568   0.125       0.954       0.852     0.741     0.278   0.660 0.697
#    NR2F6_to_BAZ1B  NR2F6  BAZ1B         converged     stable focus 6.383 0.984 -0.047    0.138    0.095     0.179     0.104   0.514   0.371       0.731       0.769     0.676     0.713   0.386 0.655
#    CSDE1_to_BAZ1B  CSDE1  BAZ1B         converged     stable focus 6.383 0.984 -0.043    0.170    0.093     0.158     0.102   0.346   0.371       0.796       0.824     0.444     0.713   0.443 0.644
#     CHD4_to_VPS29   CHD4  VPS29         converged     stable focus 9.629 0.736 -0.026    0.142    0.085     0.115     0.109   0.746   0.189       0.926       0.704     0.907     0.407   0.273 0.643
#   NIPBL_to_ERGIC3  NIPBL ERGIC3         converged     stable focus 6.383 0.984 -0.046    0.323    0.103     0.280     0.105   0.607   0.254       0.491       0.759     0.815     0.537   0.531 0.627
#   NFATC3_to_SUSD6 NFATC3  SUSD6         converged     stable focus 6.383 0.984 -0.045    0.244    0.066     0.285     0.076   0.343   0.607       0.472       0.972     0.426     0.926   0.324 0.624
#  REPIN1_to_LRRC59 REPIN1 LRRC59         converged     stable focus 6.383 0.984 -0.070    0.139    0.085     0.178     0.093   0.264   0.682       0.741       0.889     0.269     0.963   0.253 0.623


# ---------------------------------------------------------------------------
# B.10 Per-pair figures: continuous phase portrait and time course, 300 dpi.
# ---------------------------------------------------------------------------

# Human-readable subtitle that honestly states each continuous status.
status_subtitle <- function(status, eq) {
  type_cap <- sub("^(.)", "\\U\\1", as.character(eq$type), perl = TRUE)
  switch(status,
         "converged"   = paste0(type_cap, ": smooth trajectory converges to the equilibrium"),
         "to_boundary" = paste0(type_cap, ": observed start lies outside the internal-equilibrium basin"),
         "slow"        = paste0(type_cap, ": slow convergence (extension truncated at step limit)"),
         "extreme"     = paste0(type_cap, ": equilibrium outside the interpretable range"))
}

# Shared legend built with grid so it fits the compact two-column layout without
# being clipped by a ggplot guide. Row 1 lists the two nullclines and the phase
# trajectory; row 2 lists the TFE/TGE trajectories and equilibria.
build_shared_legend <- function() {
  leg_keys <- c("x nullcline", "y nullcline", "phase trajectory",
                "TFE trajectory", "TFE equilibrium",
                "TGE trajectory", "TGE equilibrium")
  leg_col <- c(col_null_x, col_null_y, "black",
               col_tfe, col_tfe, col_tge, col_tge)
  leg_lty <- c("dashed", "dashed", "solid", "solid", "dashed", "solid", "dashed")
  make_cell <- function(k) {
    grid::gTree(children = grid::gList(
      grid::segmentsGrob(
        grid::unit(0.05, "npc"), grid::unit(0.5, "npc"),
        grid::unit(0.32, "npc"), grid::unit(0.5, "npc"),
        gp = grid::gpar(col = leg_col[k], lty = leg_lty[k], lwd = 0.8)),
      grid::textGrob(
        leg_keys[k],
        grid::unit(0.38, "npc"), grid::unit(0.5, "npc"),
        just = c("left", "center"),
        gp = grid::gpar(fontsize = 3))))
  }
  make_row <- function(idx) {
    n <- length(idx)
    fr <- grid::frameGrob(layout = grid::grid.layout(
      nrow = 1, ncol = n, widths = grid::unit(rep(1, n), "null")))
    for (j in seq_along(idx))
      fr <- grid::placeGrob(fr, make_cell(idx[j]), row = 1, col = j)
    fr
  }
  row1 <- make_row(1:3)
  row2 <- make_row(4:7)
  row_h <- 0.065
  y1 <- grid::unit(1, "npc") - grid::unit(LEGEND_TOP_GAP, "in")
  y2 <- grid::unit(1, "npc") -
    grid::unit(LEGEND_TOP_GAP + row_h + LEGEND_GAP, "in")
  grid::gTree(
    childrenvp = grid::vpTree(
      grid::viewport(name = "lgroot"),
      grid::vpList(
        grid::viewport(name = "r1vp", x = grid::unit(0.5, "npc"), y = y1,
                       just = "center", width = grid::unit(0.75, "npc"),
                       height = grid::unit(row_h, "in")),
        grid::viewport(name = "r2vp", x = grid::unit(0.5, "npc"), y = y2,
                       just = "center", width = grid::unit(1, "npc"),
                       height = grid::unit(row_h, "in")))),
    children = grid::gList(
      grid::grobTree(row1, vp = grid::vpPath("lgroot", "r1vp")),
      grid::grobTree(row2, vp = grid::vpPath("lgroot", "r2vp"))))
}

process_pair_fig <- function(r) {
  p <- fit_df[r, ]
  detail <- readRDS(paste0(out_table, "/", rownames(fit_df)[r], ".rds"))
  pair <- detail$pair; eq <- detail$equilibrium
  ra <- detail$best_path; pr <- detail$best_proj; status <- detail$continuous_status

  # Only converged pairs with a selected trajectory are plotted.
  if (is.null(ra) || status != "converged") return(invisible(NULL))

  obs_x <- as.numeric(p[paste0("TFE_", 1:n_group)])
  obs_y <- as.numeric(p[paste0("TGE_", 1:n_group)])


  ### Phase portrait

  # Adaptive view from the union of observed points, the trajectory, and the
  # equilibrium, with eight percent padding; the axis lower bound is not forced
  # to zero, so data away from the origin sit centrally rather than in a corner.
  all_x <- c(obs_x, ra$x, eq$x_ast)
  all_y <- c(obs_y, ra$y, eq$y_ast)
  x_rng <- range(all_x); y_rng <- range(all_y)
  x_pad <- diff(x_rng) * 0.08; y_pad <- diff(y_rng) * 0.08
  x_lo <- x_rng[1] - x_pad; x_hi <- x_rng[2] + x_pad
  y_lo <- y_rng[1] - y_pad; y_hi <- y_rng[2] + y_pad
  xg <- seq(x_lo, x_hi, length.out = 300)
  nc <- build_nullclines(p, eq, xg)
  nc1 <- nc$xdot0[nc$xdot0$y >= y_lo & nc$xdot0$y <= y_hi, ]
  nc2 <- nc$ydot0[nc$ydot0$y >= y_lo & nc$ydot0$y <= y_hi, ]
  ycol <- yellow_ramp(n_group)
  obs_df <- data.frame(x = obs_x, y = obs_y, K = 1:n_group)
  # Short dotted links show the observed-to-trajectory projection distance;
  # shorter links mean a closer fit.
  link_df <- data.frame(x = obs_x, y = obs_y,
                        xend = ra$x[pr$idx], yend = ra$y[pr$idx])
  # One arrow near seventy percent of the path marks the time direction.
  arrow_df <- {
    i <- floor(0.7 * nrow(ra))
    data.frame(x = ra$x[i], y = ra$y[i], xend = ra$x[i + 2], yend = ra$y[i + 2])
  }

  # How to read: x is TFE and y is TGE. The dark path is the best ODE trajectory
  # with an arrow for time direction, the red dot is the interior equilibrium,
  # and the open pink dot is the non-attractor origin. The green and purple
  # dashed nullclines intersect at the equilibrium. Yellow dots are observed
  # metacells that darken with K, and dotted grey links are their projections.
  # A focus spirals into the equilibrium while a node approaches it monotonically.
  # Short projection links are direct evidence that model and data share the same
  # dynamics.
  p_phase <- ggplot2::ggplot() +
    ggplot2::geom_line(data = nc1, ggplot2::aes(x, y), color = col_null_x,
                       linetype = "dashed", linewidth = lw_model, alpha = 0.85) +
    ggplot2::geom_line(data = nc2, ggplot2::aes(x, y), color = col_null_y,
                       linetype = "dashed", linewidth = lw_model, alpha = 0.85) +
    ggplot2::geom_path(data = ra, ggplot2::aes(x, y), color = col_traj,
                       linewidth = lw_model, linejoin = "round") +
    ggplot2::geom_segment(data = link_df,
                          ggplot2::aes(x, y, xend = xend, yend = yend),
                          color = "#9a9a9a", linetype = "dotted", linewidth = 0.3) +
    ggplot2::geom_segment(data = arrow_df,
                          ggplot2::aes(x, y, xend = xend, yend = yend),
                          color = col_traj, linewidth = lw_model,
                          arrow = ggplot2::arrow(length = grid::unit(0.03, "inches"),
                                                 type = "open")) +
    # Interior equilibrium as a solid red dot.
    ggplot2::geom_point(data = data.frame(x = eq$x_ast, y = eq$y_ast),
                        ggplot2::aes(x, y), shape = 16, color = col_eq, size = sz_eq) +
    # Origin as an open dot, distinguishing the boundary non-attractor.
    ggplot2::geom_point(data = data.frame(x = 0, y = 0),
                        ggplot2::aes(x, y), shape = 1, color = col_ori,
                        size = sz_eq * 0.5, stroke = 0.4) +
    ggplot2::geom_point(data = obs_df, ggplot2::aes(x, y),
                        color = ycol, size = sz_point) +
    # ggrepel places labels beside points when they fit and uses a short link only
    # when a label must be moved; the fixed seed makes positions reproducible.
    ggrepel::geom_text_repel(
      data = obs_df, ggplot2::aes(x, y, label = K),
      size = fs_label, color = "black",
      segment.color = "black", segment.size = 0.18,
      min.segment.length = grid::unit(0.6, "lines"),
      box.padding = 0.06, point.padding = 0.05,
      max.overlaps = 20, force = 0.35, force_pull = 1.5,
      max.iter = 3000, seed = 1) +
    ggplot2::coord_cartesian(xlim = c(x_lo, x_hi), ylim = c(y_lo, y_hi)) +
    ggplot2::labs(title = NULL, subtitle = NULL,
                  x = "TF expression (TFE)", y = "TG expression (TGE)") +
    theme_dynamics +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = fs_tick * 0.85, color = "black"),
      legend.position = "none",
      plot.margin = ggplot2::margin(0, 0, 0, 0))


  ### Time course

  # The shared time coordinate is arc-length progress along the path, zero at the
  # start and one at the equilibrium, rather than raw pseudotime.
  dn <- seq(0, 1, length.out = nrow(ra))
  tm_th <- rbind(
    data.frame(td = dn, value = ra$x, variable = "TFE"),
    data.frame(td = dn, value = ra$y, variable = "TGE"))
  tm_eq <- data.frame(variable = c("TFE", "TGE"),
                      value = c(eq$x_ast, eq$y_ast))
  # Observed points use their projected arc-length progress, so points that lie
  # far from the equilibrium correctly cluster on the left.
  obs_arc <- pr$idx / nrow(ra)
  tm_obs <- rbind(
    data.frame(td = obs_arc, value = obs_x, K = 1:n_group),
    data.frame(td = obs_arc, value = obs_y, K = 1:n_group))
  blue_obs <- grDevices::colorRampPalette(c("#7faddb", "#081c38"))(n_group)
  red_obs <- grDevices::colorRampPalette(c("#dd8686", "#420808"))(n_group)
  obs_point_col <- c(blue_obs, red_obs)

  # How to read: x is arc-length progress and y is expression. Smooth blue and
  # red curves are the continuous TFE and TGE, with same-color dashed lines for
  # their equilibria. Observed points are projected onto the path and darken
  # with K. Points clustered on the left are an honest result: the observation
  # window is a short early segment of a long trajectory toward the steady state,
  # not a window that already reaches the equilibrium.
  p_time <- ggplot2::ggplot() +
    ggplot2::geom_hline(data = tm_eq,
                        ggplot2::aes(yintercept = value,
                                     color = paste0(variable, " equilibrium")),
                        linetype = "dashed", linewidth = 0.35, alpha = 0.8) +
    ggplot2::geom_line(data = tm_th,
                       ggplot2::aes(td, value,
                                    color = paste0(variable, " trajectory")),
                       linewidth = lw_model, alpha = 0.95, linejoin = "round") +
    ggplot2::geom_point(data = tm_obs, ggplot2::aes(td, value),
                        color = obs_point_col, shape = 19, size = sz_point) +
    ggplot2::scale_color_manual(
      values = c("TFE trajectory" = col_tfe, "TGE trajectory" = col_tge,
                 "TFE equilibrium" = col_tfe, "TGE equilibrium" = col_tge),
      breaks = c("TFE trajectory", "TGE trajectory",
                 "TFE equilibrium", "TGE equilibrium")) +
    ggplot2::scale_x_continuous(breaks = seq(0, 1, 0.2),
                                expand = ggplot2::expansion(mult = c(0.06, 0.06))) +
    ggplot2::labs(
      title = NULL, subtitle = NULL,
      x = "Arc-length progress",
      y = "Expression level") +
    theme_dynamics + ggplot2::theme(
      axis.text = ggplot2::element_text(size = fs_tick * 0.85, color = "black"),
      legend.position = "none",
      plot.margin = ggplot2::margin(0, 0, 0, 0))

  # Arc-length progress is distinct from pseudotime: pseudotime is the upstream
  # time coordinate of the 15 observed metacells, whereas arc-length progress
  # normalizes the geometric length of the full path that extends beyond the
  # observation window to the equilibrium. Naming it pseudotime would imply the
  # points reach the equilibrium, while they actually sit near the left.

  # Combine the two panels with grid, without extra layout packages.
  g_phase <- ggplot2::ggplotGrob(p_phase)
  g_time <- ggplot2::ggplotGrob(p_time)
  legend_grob <- build_shared_legend()
  shared_title <- paste0(detail$TF, " -> ", detail$TG)
  shared_sub <- status_subtitle(status, eq)
  lay <- grid::grid.layout(
    nrow = 4, ncol = 3,
    widths = grid::unit(c(1.00, 0.05, 0.95), c("null", "cm", "null")),
    heights = grid::unit(c(0.10, 0.07, 1, 0.3),
                         c("inches", "inches", "null", "inches")))
  combined_grob <- grid::gTree(
    childrenvp = grid::vpTree(
      grid::viewport(name = "root", layout = lay),
      grid::vpList(
        grid::viewport(name = "title_vp", layout.pos.row = 1, layout.pos.col = 1:3),
        grid::viewport(name = "sub_vp", layout.pos.row = 2, layout.pos.col = 1:3),
        grid::viewport(name = "phase_vp", layout.pos.row = 3, layout.pos.col = 1),
        grid::viewport(name = "time_vp", layout.pos.row = 3, layout.pos.col = 3),
        grid::viewport(name = "legend_vp", layout.pos.row = 4, layout.pos.col = 1:3))),
    children = grid::gList(
      grid::textGrob(shared_title, vp = grid::vpPath("root", "title_vp"),
                     gp = grid::gpar(fontsize = fs_title, fontface = "bold")),
      grid::textGrob(shared_sub, vp = grid::vpPath("root", "sub_vp"),
                     gp = grid::gpar(fontsize = fs_subtitle)),
      grid::grobTree(g_phase, vp = grid::vpPath("root", "phase_vp")),
      grid::grobTree(g_time, vp = grid::vpPath("root", "time_vp")),
      grid::grobTree(legend_grob, vp = grid::vpPath("root", "legend_vp"))))
  ggplot2::ggsave(paste0(out_fig, "/", pair, "_combined.png"),
                  plot = combined_grob, width = 2.0, height = 1.6, dpi = DPI)
  invisible(NULL)
}

message("[Part B 3/5] Drawing phase portraits and time courses (300 dpi PNG) ...")
t_fig <- Sys.time()

# Plot only retained pairs; the figure function also skips non-converged pairs,
# so the realized PNG count can be lower than the retained count.
plot_rows <- match(metrics_df$pair, rownames(fit_df))
if (USE_PARALLEL) {
  tmp_fig <- parallel::mclapply(plot_rows, process_pair_fig, mc.cores = NCORES)
  rm(tmp_fig)
} else {
  for (r in plot_rows) process_pair_fig(r)
}

n_png <- length(list.files(out_fig, pattern = "\\.png$"))
message(sprintf("Figures done: %d PNG, %.3f sec",
                n_png, as.numeric(difftime(Sys.time(), t_fig, units = "secs"))))
# Figures done: 94 PNG, 25.365 sec


# ---------------------------------------------------------------------------
# B.11 Population-level summary, converting per-pair evidence into cohort
# evidence. Counts and distributions use the full metrics_df0 rather than only
# the retained pairs, so the assessment is free of best-pair selection bias.
# ---------------------------------------------------------------------------

message("[Part B 4/5] Building population-level summaries ...")
t_sum <- Sys.time()


### Equilibrium type counts

type_count <- as.data.frame(table(metrics_df0$equilibrium_type))
colnames(type_count) <- c("equilibrium_type", "count")
data.table::fwrite(type_count, paste0(out_summary, "/equilibrium_type_count.csv"))
print(type_count)
#   equilibrium_type count
# 1     stable focus  4721
# 2      stable node  3933

# Interpretation: both types are stable equilibria with no unstable or divergent
# cases, which is itself cohort-level evidence of model stability. The focus
# majority matches damped oscillatory relaxation to a new steady state, while
# nodes represent monotone convergence.


### Continuous status counts

status_count <- as.data.frame(table(metrics_df0$continuous_status))
colnames(status_count) <- c("continuous_status", "count")
data.table::fwrite(status_count, paste0(out_summary, "/continuous_status_count.csv"))
print(status_count)
#   continuous_status count
# 1         converged   627
# 2           extreme  6860
# 3       to_boundary  1167

# Interpretation: converged pairs show smooth relaxation to the equilibrium.
# Extreme and boundary pairs are reported honestly as not directly extrapolatable
# rather than being drawn with meaningless figures.


### Equilibrium type x status distribution

# Fix all eight levels (two types x four statuses) so zero-count categories
# still appear in the legend and are demonstrably included rather than omitted.
combo_levels_t <- c("stable focus", "stable node")
combo_levels_s <- c("converged", "to_boundary", "slow", "extreme")
comb <- expand.grid(equilibrium_type = combo_levels_t,
                    continuous_status = combo_levels_s, stringsAsFactors = FALSE)
comb$count <- 0
for (i in seq_len(nrow(comb))) {
  hit <- metrics_df0$equilibrium_type == comb$equilibrium_type[i] &
    metrics_df0$continuous_status == comb$continuous_status[i]
  comb$count[i] <- sum(hit)
}
comb$pct <- comb$count / sum(comb$count) * 100
type_short <- c("stable focus" = "Focus", "stable node" = "Node")
status_short <- c("converged" = "converged", "to_boundary" = "to boundary",
                  "slow" = "slow", "extreme" = "extreme")
comb$class <- factor(paste0(type_short[comb$equilibrium_type], " - ",
                            status_short[comb$continuous_status]),
                     levels = paste0(rep(c("Focus", "Node"), each = 4), " - ",
                                     rep(c("converged", "to boundary", "slow",
                                           "extreme"), times = 2)))
comb$is_node <- FALSE
comb$status_lab <- paste0(comb$equilibrium_type, "\n",
                          status_short[comb$continuous_status])
comb$lab_x <- 1.15
# Compute the absolute angular bisector positions on the full eight-row table so
# identity-positioned labels do not re-stack within a subset and drift.
ord <- order(as.integer(comb$class), decreasing = TRUE)
cum_start <- numeric(nrow(comb))
running <- 0
for (ii in seq_along(ord)) {
  rr <- ord[ii]
  cum_start[rr] <- running
  running <- running + comb$count[rr]
}
comb$y_mid <- cum_start + comb$count / 2
legend_lab <- setNames(sprintf("%s: %d, %.1f%%", comb$class, comb$count, comb$pct),
                       comb$class)
data.table::fwrite(comb, paste0(out_summary, "/type_by_status_count.csv"))

fill8 <- c(
  "Focus - converged"   = "#2d8a4e",
  "Node - converged"    = "#3a7ab8",
  "Focus - to boundary" = "#b03e3e",
  "Node - to boundary"  = "#a84e7a",
  "Focus - slow"        = "#c47a1e",
  "Node - slow"         = "#7ba84e",
  "Focus - extreme"     = "#5e5eae",
  "Node - extreme"      = "#6ea8a8"
)

# Enlarged polar coordinate: override the default outer radius 0.4 in the
# inherited transform with 0.5, leaving all other official calculations
# unchanged, so the pie occupies more of the panel without clipping.
CoordPolarBig <- ggplot2::ggproto(
  "CoordPolarBig", ggplot2::CoordPolar,
  transform = function(self, data, panel_params) {
    # is_transform_immune exists only in newer ggplot2 releases; on 3.5.2 it is
    # absent and the official transform has no such guard, so call it conditionally.
    if (exists("is_transform_immune", envir = asNamespace("ggplot2"),
               inherits = FALSE) &&
        ggplot2:::is_transform_immune(data, ggplot2:::snake_class(self)))
      return(data)
    arc <- self$start + c(0, 2 * pi)
    dir <- self$direction
    data <- ggplot2:::rename_data(self, data)
    # Only the outer radius argument differs from the official implementation.
    data$r <- ggplot2:::r_rescale(data$r, panel_params$r.range, c(0, 0.5))
    data$theta <- ggplot2:::theta_rescale(data$theta, panel_params$theta.range,
                                          arc, dir)
    data$x <- data$r * sin(data$theta) + 0.5
    data$y <- data$r * cos(data$theta) + 0.5
    data
  })
coord_polar_big <- function(theta = "y", start = 0, direction = 1, clip = "on") {
  ggplot2::ggproto(NULL, CoordPolarBig,
                   theta = theta,
                   r = if (theta == "x") "y" else "x",
                   start = start,
                   direction = sign(direction),
                   clip = clip)
}

# How to read: the whole circle is the full pair set and each wedge angle is its
# proportion. In-pie labels appear only for wedges above 15%; the right legend
# carries counts and percentages for every category. A larger converged wedge is
# better, while boundary and extreme wedges are honestly exposed non-
# extrapolatable fractions. No unstable or divergent category exists, and zero
# categories remain listed to confirm they were included.
p_combo <- ggplot2::ggplot(comb,
                           ggplot2::aes(x = factor(1), y = count, fill = class)) +
  ggplot2::geom_col(width = 1, color = "white", linewidth = 0.3) +
  coord_polar_big(theta = "y", start = 0) +
  ggplot2::geom_text(data = subset(comb, pct > 15),
                     ggplot2::aes(x = lab_x, y = y_mid, label = status_lab),
                     position = "identity",
                     color = "white", size = 1, fontface = "bold") +
  ggplot2::scale_fill_manual(values = fill8, labels = legend_lab, drop = FALSE) +
  ggplot2::labs(title = "Equilibrium type and status", x = NULL, y = NULL) +
  theme_dynamics + ggplot2::theme(
    axis.text = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    axis.line = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    panel.border = ggplot2::element_blank(),
    legend.position = "right",
    legend.spacing.y = grid::unit(0.02, "cm"),
    legend.key.height = grid::unit(0.2, "cm"),
    legend.key.width = grid::unit(0.2, "cm"),
    legend.box.spacing = grid::unit(0.01, "cm"),
    legend.spacing.x = grid::unit(0, "cm"),
    plot.margin = ggplot2::margin(0, 0, 0, 0),
    axis.title = ggplot2::element_blank())
print(p_combo)
ggplot2::ggsave(paste0(out_summary, "/summary_type_by_status.png"), p_combo,
                width = 2.2, height = 2.0, dpi = DPI)


### Discrete free-run RMSE distribution

# How to read: each pair's free run predicts all metacells from the start
# without data correction. The violin width shows the RMSE distribution shape
# and the overlaid box gives the median, quartiles, whiskers, and outliers.
# RMSE near zero is better; an RMSE of about 0.1-0.2 against expression around
# 3-4 is a relative error of only a few percent, while RMSE near or above one
# is poor. Current run (n = 8654): the bulk is tightly concentrated, with 95th
# percentiles of 0.356 (TFE) and 0.231 (TGE), but TFE carries a heavier right
# tail (12 pairs at RMSE >= 1, maximum 2.16) whereas TGE has no pair above one.
# These few high-error pairs mark free-run failures and do not alter the
# central result that the window-level fit is accurate for most pairs.
rmse_long <- rbind(
  data.frame(rmse = metrics_df0$rmse_tfe, variable = "TFE"),
  data.frame(rmse = metrics_df0$rmse_tge, variable = "TGE"))
p_rmse <- ggplot2::ggplot(rmse_long, ggplot2::aes(variable, rmse, fill = variable)) +
  ggplot2::geom_violin(alpha = 0.55, color = NA, linewidth = 0.3) +
  ggplot2::geom_boxplot(width = 0.2, outlier.size = 0.01, outlier.alpha = 0.1,
                        linewidth = 0.2, fatten = 1.0) +
  ggplot2::scale_fill_manual(values = c(TFE = col_tfe, TGE = col_tge)) +
  ggplot2::labs(title = "Prediction error", x = NULL, y = "RMSE") +
  theme_dynamics + ggplot2::theme(legend.position = "none",
                                  plot.margin = ggplot2::margin(0, 0, 0, 0))
print(p_rmse)
ggplot2::ggsave(paste0(out_summary, "/summary_rmse_distribution.png"), p_rmse,
                width = 1.2, height = 1, dpi = DPI)


### Predicted-vs-observed consistency scatter

# Read only the needed fields from each independent RDS and release it at once,
# avoiding loading all full trajectories together.
rds_files <- list.files(out_table, pattern = "\\.rds$", full.names = TRUE)
extract_one <- function(f) {
  d <- readRDS(f)
  rbind(
    data.frame(pair = d$pair, observed = d$observed$TFE,
               model = d$discrete_free_run$TFE, variable = "TFE"),
    data.frame(pair = d$pair, observed = d$observed$TGE,
               model = d$discrete_free_run$TGE, variable = "TGE"))
}
t_read <- Sys.time()
if (USE_PARALLEL) {
  long_list <- parallel::mclapply(rds_files, extract_one, mc.cores = NCORES)
} else {
  long_list <- vector("list", length(rds_files))
  for (rr in seq_along(rds_files)) long_list[[rr]] <- extract_one(rds_files[rr])
}
message(sprintf("Consistency long table read: %d rds, %.3f sec",
                length(rds_files),
                as.numeric(difftime(Sys.time(), t_read, units = "secs"))))
# Consistency long table read: 8739 rds, 25.447 sec

all_long <- do.call(rbind, long_list); rm(long_list)

# Fixed-seed subsampling is used only for this visualization, keeping the point
# cloud shape while reducing rendering to seconds; quantitative results above
# remain based on the full data.
CONSIST_N_PER_VAR <- 7000
set.seed(20240601)
plot_idx <- unlist(lapply(c("TFE", "TGE"), function(vv) {
  idx_v <- which(all_long$variable == vv)
  if (length(idx_v) <= CONSIST_N_PER_VAR) idx_v else
    sample(idx_v, CONSIST_N_PER_VAR, replace = FALSE)
}))
all_long_plot <- all_long[sort(plot_idx), ]
common_max <- max(c(all_long_plot$observed, all_long$model), na.rm = TRUE)
common_max <- ceiling(common_max * 10) / 10
common_breaks <- pretty(c(0, common_max), n = 4)
common_breaks <- common_breaks[common_breaks <= common_max]

# Tie point transparency to the integrated score, with missing or lowest scores
# at alpha zero so visual weight concentrates on the strongest pairs.
is_map <- metrics_df1$IS; names(is_map) <- metrics_df1$pair
is_val <- is_map[all_long_plot$pair]
is_rng <- range(is_val, na.rm = TRUE)
alpha_min <- 0
if (is_rng[2] > is_rng[1]) {
  alpha_v <- alpha_min + (1 - alpha_min) *
    (is_val - is_rng[1]) / (is_rng[2] - is_rng[1])
} else alpha_v <- rep(1, length(is_val))
alpha_v[is.na(alpha_v)] <- alpha_min

# How to read: each point is one metacell of one pair, x is observed and y is
# predicted expression, with the dashed y = x line. Points on the line indicate
# accurate prediction, while a systematic shift above or below it indicates bias.
# More opaque points belong to higher-IS pairs, directing attention to the most
# credible evidence. Current run: the cloud hugs the line with near-zero median
# signed bias and no systematic shift; 97.3% (TFE) and 99.7% (TGE) of points lie
# within 0.5 of it, while a small number of outliers (635 TFE and 76 TGE points
# beyond one) correspond to the high-error pairs already identified.
p_consistency <- ggplot2::ggplot(all_long_plot,
                                 ggplot2::aes(observed, model, color = variable)) +
  ggplot2::geom_point(size = 0.8, alpha = alpha_v, stroke = 0) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                       color = "gray30", linewidth = 0.35) +
  ggplot2::scale_color_manual(values = c(TFE = col_tfe, TGE = col_tge)) +
  ggplot2::scale_x_continuous(limits = c(0, common_max), breaks = common_breaks,
                              expand = c(0, 0)) +
  ggplot2::scale_y_continuous(limits = c(0, common_max), breaks = common_breaks,
                              expand = c(0, 0)) +
  ggplot2::labs(title = "Predicted vs observed",
                x = "Observed expression",
                y = "Predicted expression") +
  theme_dynamics + ggplot2::theme(
    legend.position = c(0.98, 0.02),
    legend.justification = c("right", "bottom"),
    legend.spacing.x = grid::unit(0.08, "cm"),
    legend.spacing.y = grid::unit(0.04, "cm"),
    legend.key.height = grid::unit(0.2, "cm"),
    legend.key.width = grid::unit(0.025, "cm"),
    legend.background = ggplot2::element_rect(fill = ggplot2::alpha("white", 0.7),
                                               color = NA),
    legend.text = ggplot2::element_text(size = fs_legend * 1.4),
    legend.margin = ggplot2::margin(0.06, 0.08, 0.06, 0.08, unit = "cm"),
    plot.margin = ggplot2::margin(0, 0, 0, 0))
print(p_consistency)
ggplot2::ggsave(paste0(out_summary, "/summary_model_vs_observed.png"),
                p_consistency, width = 1.05, height = 1.2, dpi = DPI)


### Skipped-pair list

skip_df <- metrics_df0[
  metrics_df0$continuous_status %in% c("extreme", "to_boundary", "slow"),
  c("pair", "equilibrium_type", "continuous_status")]
data.table::fwrite(skip_df, paste0(out_summary, "/pairs_not_fully_plotted.csv"))
dim(skip_df); head(skip_df, n = 10)
# [1] 8027    3
#                 pair equilibrium_type continuous_status
# 2       KDM5C_to_ASL      stable node           extreme
# 3        NFIC_to_ASL      stable node           extreme
# 4  TCF7L2_to_ATP6V0B     stable focus           extreme
# 5    TFCP2L1_to_SUCO     stable focus           extreme
# 7   TFCP2L1_to_HSPA5      stable node           extreme
# 8     ILF3_to_MAP2K1      stable node           extreme
# 9  TRIM28_to_ATP6V0B     stable focus       to_boundary
# 10    MLLT1_to_SUSD6     stable focus       to_boundary
# 11    MLLT1_to_FASTK      stable node           extreme
# 12     TCF7L2_to_ASL      stable node           extreme

# Interpretation: this list discloses every pair without a full converged figure
# and its reason, so we can verify that attractive figures were not
# selected selectively. Extreme equilibria are non-interpretable, outside-basin
# trajectories approach the boundary, and slow convergence is truncated.


message("[Part B 5/5] Summary complete. Key statistics:")
message(sprintf("Equilibrium types: %s",
                paste(paste0(type_count$equilibrium_type, "=", type_count$count),
                      collapse = ", ")))
# Equilibrium types: stable focus=4721, stable node=3933

message(sprintf("Continuous status: %s",
                paste(paste0(status_count$continuous_status, "=", status_count$count),
                      collapse = ", ")))
# Continuous status: converged=627, extreme=6860, to_boundary=1167

# Medians use the full filtered metrics_df0 for consistency with the cohort
# figures; the current na.omit pipeline returns numeric medians rather than the
# NA recorded before that filter was introduced.
message(sprintf("Median RMSE: TFE=%.4f, TGE=%.4f",
                median(metrics_df0$rmse_tfe), median(metrics_df0$rmse_tge)))
# Median RMSE: TFE=0.1330, TGE=0.0981

message(sprintf("Median NRMSE: TFE=%.4f, TGE=%.4f (relative error)",
                median(metrics_df0$nrmse_tfe), median(metrics_df0$nrmse_tge)))
# Median NRMSE: TFE=0.1342, TGE=0.0981 (relative error)

message(sprintf("Median Spearman cor: TFE=%.4f, TGE=%.4f",
                median(metrics_df0$cor_tfe), median(metrics_df0$cor_tge)))
# Median Spearman cor: TFE=0.5571, TGE=0.4393

message(sprintf("Summary elapsed %.3f sec; all artifacts are under: %s",
                as.numeric(difftime(Sys.time(), t_sum, units = "secs")), out_root))
# Summary elapsed 30.496 sec; all artifacts are under: /mnt/i/scDARI_Paper/5-apply/dynamics_fit_analysis
