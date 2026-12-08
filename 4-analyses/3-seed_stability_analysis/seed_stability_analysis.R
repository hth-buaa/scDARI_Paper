# ==============================================================================
# Random-seed stability analysis of the main scDARI function model_train
# (Supplementary experiment for the scDARI benchmark; paper Section 4.3)
# ==============================================================================
#
# ##############################################################################
# A. What this script investigates (a non-specialist introduction)
# ##############################################################################
#
# 1. Background: how scDARI "trains" a regulatory relationship.
#    A single "transcription factor TF regulates a target gene TG" is one
#    regulatory unit, called a regulon in the code (a candidate edge to be
#    trained). For every regulon, model_train estimates its regulatory
#    strength in two steps:
#      - Step 1, a Genetic Algorithm (GA): mimics biological evolution and
#        performs a global search over the parameter space through random
#        selection, crossover and mutation, first locating a promising
#        region;
#      - Step 2, gradient ascent: a deterministic local refinement inside the
#        region found by the GA, polishing the solution to an optimum.
#
# 2. What is a random seed, and why run this analysis?
#    The GA draws random numbers at every step. Computer randomness is
#    pseudo-random: given an integer starting point (the seed), the entire
#    subsequent sequence is fixed.
#      - The same seed -> the GA randomness is identical on every run and the
#        result is fully reproducible;
#      - Different seeds -> the random paths differ and may converge to
#        slightly different solutions.
#    A natural and critical question therefore follows: if the random seed is
#    changed, do the scDARI outputs change, by how much, and can the final
#    inferred network structure be overturned? The experiment that answers
#    this is the seed stability analysis.
#
# 3. What we expect to see.
#    A reliable algorithm should keep the binary "does this edge exist"
#    decision highly consistent across seeds, even when the continuous
#    regulatory strength fluctuates slightly, so the edge set of the whole
#    network remains stable.
#
# ##############################################################################
# B. Audit of every random source (the full source code was reviewed line by
#    line and the conclusions were verified by execution).
# ##############################################################################
#    Under the actual benchmark configuration:
#      (1) The only active random source is the GA (GA::ga) inside
#          model_train, controlled by the argument seed_ga (the model_train
#          default is fixed at 123).
#      (2) Two potential but default-off random sources:
#          - calculate_iGRN (Kraskov mutual information) has a noise argument;
#            the default noise = 0 is fully deterministic, and random
#            perturbation is injected only when noise > 0 (in which case it
#            replicates 10 times internally and carries its own seed).
#          - order_pseudotime_and_divide_branches (Monocle2 DDRTree) contains
#            random initialisation, but the benchmark uses the pseudotime
#            shipped with each dataset and never calls this function.
#      (3) Gradient ascent, parameter initialisation, cell grouping,
#          infer_GRN and filter_GRN are all deterministic and contain no
#          random numbers.
#    Conclusion: changing the GA seed, retraining and comparing the outputs is
#    sufficient to cover the random stability of Section 4.3. The expensive,
#    deterministic upstream and downstream steps do not need to be rerun.
#
# ##############################################################################
# C. Overall design: three strictly separated stages (the core structure).
# ##############################################################################
#    Stage 1 DO_TRAIN: a for loop over datasets and a for loop over seeds,
#         calling model_train for each. Every seed stores only a compact result
#         table with qsave and the large object is released immediately.
#         Completed seeds are skipped automatically on the next run (resume).
#    Stage 2 DO_SUMMARY: reads all seed caches of a dataset, performs the
#         two-level stability calculations and packages the results with
#         qsave. This stage only computes, does not plot and is fast.
#    Stage 3 DO_PLOT: reads only the Stage 2 qsave files to render figures;
#         every text size, colour, shape, dimension and spacing parameter is
#         controlled centrally. When iterating on the figures, set the first
#         two switches to FALSE and keep only DO_PLOT = TRUE, allowing
#         unlimited plotting attempts without retraining.
#
# ##############################################################################
# D. Two analysis levels and the metrics used.
# ##############################################################################
#    Level A (training-output level): across-seed stability of the continuous
#         regulatory strength theta_p, the fit loss, the prediction-observation
#         deviation theta_difference, the binary edge decision theta_p_bin,
#         the number of convergence epochs and the stop cause. It also reports
#         the standard error (SE), an approximate 95% confidence interval and
#         the ratio of seed-induced variation to the model's own error, to
#         answer whether the observed fluctuation is materially large.
#    Level B (network-structure level): the edges of each seed (the regulons
#         with theta_p_bin = 1) form an edge set, from which pairwise
#         Jaccard, edge-count stability and the per-edge across-seed
#         recurrence are computed. A disagreement-edge list pinpoints the
#         specific unstable edges, and node-degree stability (TF out-degree /
#         TG in-degree) addresses stability at the topology level.
#
# ##############################################################################
# E. Metric definitions and formulas.
# ##############################################################################
# For a given regulon, let its values across the n seeds be x_1, ..., x_n
# (n = 10 here). The continuous-strength summaries are:
#   mean:        xbar = (1/n) sum_k x_k
#   std dev:     s    = sqrt( (1/(n-1)) sum_k (x_k - xbar)^2 )
#   coefficient of variation (dimensionless relative spread):
#                CV = s / |xbar|                       (NA when xbar = 0)
#   standard error of the mean:
#                SE = s / sqrt(n)
#   approximate 95% CI half-width (large-sample normal approximation):
#                h = 1.96 * SE,  CI = [xbar - h, xbar + h]
# Binary edge recurrence for a regulon:
#   edge_seed_frac = (1/n) sum_k theta_p_bin_k
#   It is 0 or 1 when every seed agrees and intermediate when seeds disagree.
# Seed variation versus model error (the model error is the mean
# prediction-observation deviation theta_difference):
#   seed_vs_error_ratio = s(theta_p) / |mean(theta_difference)|
#   A value well below 1 means the seed-induced uncertainty is much smaller
#   than the model's own error; a value around or above 1 means the seed
#   variation is no smaller than the model error.
# For two seed edge sets A and B, the Jaccard similarity is:
#   J(A, B) = |A intersect B| / |A union B|,   0 <= J <= 1.
#   Larger means more similar edge sets. When both sets are empty the union
#   has size 0 and J is defined to be 1 (two empty sets are identical).
# Node degree: for a TF the out-degree in a seed is the number of its edges
# (sum of theta_p_bin); for a TG the in-degree is defined analogously. Its
# across-seed mean, sd and CV quantify topology-level stability.
#
# ##############################################################################
# F. Output.
# ##############################################################################
# Per dataset, seven CSV tables, one computed_summary.qs2 package and two
# PNG figures (300 dpi), plus the top-level all_summary.qs2,
# all_datasets_summary.csv and the cross-dataset overview figure. Timing and
# progress are emitted as messages. Effect sizes rather than p-values are
# reported: with hundreds of regulons and repeated runs, p-values would add
# no information beyond the directly observed spread.
# ==============================================================================


# ==============================================================================
# Step 0. Global configuration (the section edited in routine use).
# ==============================================================================

# ---- 0.1 Three stage switches; keep only DO_PLOT TRUE when iterating on plots.
DO_TRAIN   <- TRUE    # TRUE = run training (resume support; completed seeds skipped)
DO_SUMMARY <- TRUE    # TRUE = run the summary calculations (reads caches; fast)
DO_PLOT    <- TRUE    # TRUE = render figures (this alone can be enabled for plotting)

# ---- 0.2 Genetic-algorithm seed configuration.
# Number of seeds used to repeat training, including the original seed 123.
# Ten matches the benchmark repeated_times = 10.
N_SEEDS <- 10L

ORIGIN_SEED    <- 123L   # Original benchmark GA seed (the model_train default)
SEED_GEN_BASE  <- 2026L  # Fixed base used to generate the other seeds reproducibly

# ---- 0.3 Number of parallel cores.
# On an 80-core server, leave one or two cores for the system. Seeds run
# serially (for loops); this count is used only for the model_train-internal
# parallelism over regulons, avoiding nested parallelism and memory blow-up.
NCORES <- parallel::detectCores() - 1L

# ---- 0.4 Whether to store the full model_train return object.
# FALSE (default, recommended): only the compact result table is cached per
# seed; TRUE additionally stores the full fit, which is large and is needed
# only for detailed inspection.
SAVE_FULL_FIT <- FALSE

# ---- 0.5 Paths.
BENCH_ROOT <- "/mnt/i/scDARI_Paper/3-benchmark/6-scDARI"
OUT_DIR    <- "/mnt/i/scDARI_Paper/4-analyses/3-seed_stability_analysis"
# The four benchmark datasets used for the paper.
DATASETS <- c("hEPG", "hESC", "mDC", "mESC")

# ---- 0.6 Training parameters passed to model_train (identical to benchmark).
TRAIN_PARAMS <- list(max_epochs = 500L, early_stop = 10L,
                     popSize_ga = 50L,  maxiter_ga = 150L,
                     pcrossover_ga = 0.5, pmutation_ga = 0.5)

# Fixed per-dataset colours (human data blue, mouse data orange), used by the
# edge-count figure and the cross-dataset overview.
DS_COLORS <- c(hEPG = "#2b6cb0", hESC = "#3182ce",
               mDC  = "#c05621", mESC = "#dd6b20", demo = "#38a169")


# ==============================================================================
# Step 1. Load dependencies and define general helper functions.
# ==============================================================================
suppressPackageStartupMessages({
  library(scDARI)      # Main function model_train and related utilities
  library(data.table)  # Efficient, vectorised, by-reference data handling
  library(qs2)         # Fast reading and writing of R objects (as in benchmark)
  library(ggplot2)     # Plotting
  library(parallel)    # Used only for detectCores
})

# Elapsed-time helper: given a start time t0, return a human-readable duration
# in seconds or minutes.
fmt_elapsed <- function(t0) {
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (secs < 60) sprintf("%.1f sec", secs) else
    sprintf("%.1f min (%.0f sec)", secs / 60, secs)
}

# Safe coefficient of variation: return NA when the mean is zero to avoid
# division by zero. CV = sd / mean is a dimensionless relative spread that
# allows comparison across variables on different scales.
safe_cv <- function(x) {
  m <- mean(x, na.rm = TRUE)
  if (is.na(m) || abs(m) < .Machine$double.eps) return(NA_real_)
  stats::sd(x, na.rm = TRUE) / abs(m)
}

dir.create(OUT_DIR, showWarnings = TRUE, recursive = TRUE)


# ==============================================================================
# Step 2. Reproducibly generate the random-seed vector.
# ==============================================================================
# The first seed is fixed at the original 123; the remaining seeds are drawn
# with the fixed base SEED_GEN_BASE, so the seed list is identical on every
# machine and the experiment itself is reproducible.
set.seed(SEED_GEN_BASE)
cand <- sample.int(100000L, size = N_SEEDS * 5L, replace = FALSE)
cand <- unique(cand[!cand %in% ORIGIN_SEED])
SEED_VEC <- c(ORIGIN_SEED, cand[seq_len(N_SEEDS - 1L)])
message("[Step 2] Seeds used (", N_SEEDS, "): ", paste(SEED_VEC, collapse = ", "))
# [Step 2] Seeds used (10): 123, 36473, 18726, 1647, 56428, 45343, 88920,
# 79, 1134, 22508


# ==============================================================================
# Step 3. Read the five model_train input objects from the benchmark directory.
# ==============================================================================
# The file names and locations match the benchmark output structure.
load_real_inputs <- function(ds) {
  wd <- file.path(BENCH_ROOT, ds)
  list(
    training_set = qs2::qs_read(file.path(
      wd, "4 Build Prediction Model",
      "interest_cell_type_branch_training_set.qs2")),
    initial_params = qs2::qs_read(file.path(
      wd, "4 Build Prediction Model", "initial_params.qs2")),
    group = qs2::qs_read(file.path(
      wd, "2.2 Data Processing - Cell Grouping",
      "interest_cell_type_group.qs2")),
    tau = qs2::qs_read(file.path(
      wd, "3 get iGRN", "interest_cell_type_tau.qs2")),
    pseudotime_info = qs2::qs_read(file.path(
      wd, "2.2 Data Processing - Cell Grouping",
      "interest_cell_type_genes_pseudotime_info.qs2")))
}


# ==============================================================================
# Step 4. Stage 1 DO_TRAIN: for datasets and for seeds, train and cache.
# ==============================================================================
# Design rationale:
#   - for loops throughout, so execution can be interrupted and the in-loop
#     variables inspected at any time;
#   - seeds run serially, with no cross-seed parallelism, avoiding nested
#     parallelism, memory oversubscription and unstable connections;
#   - only the compact table is cached per seed and the full fit is removed
#     with rm and gc, keeping the memory peak low;
#   - a seed with an existing cache is skipped directly, which is the resume
#     mechanism: progress is never lost regardless of interruptions.
if (DO_TRAIN) {
  for (ds in DATASETS) {
    message("\n================ Dataset: ", ds, " ================")
    ds_out_dir <- file.path(OUT_DIR, ds)
    dir.create(ds_out_dir, showWarnings = TRUE, recursive = TRUE)
    cache_dir <- file.path(ds_out_dir, "seed_runs")
    dir.create(cache_dir, showWarnings = TRUE, recursive = TRUE)

    # Prepare the five inputs. They are identical across the seeds of a
    # dataset, so changing the seed is the only factor that varies, which is
    # what makes the comparison fair (controlled comparison).
    t_in <- Sys.time()
    inputs <- load_real_inputs(ds)
    train_wd <- file.path(BENCH_ROOT, ds)   # Working directory entered by model_train
    message("[4.1] Inputs ready. Elapsed ", fmt_elapsed(t_in), ".")

    for (seed in SEED_VEC) {
      cache_file <- file.path(cache_dir, paste0("seed_", seed, ".qs2"))

      # ---- Resume: skip training when the cache already exists. ----
      if (file.exists(cache_file)) {
        message("Seed ", seed, ": cache hit, skip training.")
        next
      }

      # ---- Cache miss: perform the actual training. ----
      message("Seed ", seed, ": training model_train ...")
      t_seed <- Sys.time()
      # model_train uses relative paths inside "4 Build Prediction Model", so
      # switch to the dataset directory first; record the starting directory
      # and return afterwards so repeated calls do not mix working directories.
      safe_wd <- getwd()
      dir.create(train_wd, showWarnings = TRUE, recursive = TRUE)
      setwd(train_wd)
      # suppressMessages keeps the console clean by hiding the verbose progress
      # messages inside model_train; warnings are not suppressed, so genuine
      # warnings remain visible.
      fit <- suppressMessages(model_train(
        interest_cell_type_branch_training_set = inputs$training_set,
        initial_params = inputs$initial_params,
        interest_cell_type_group = inputs$group,
        interest_cell_type_tau = inputs$tau,
        interest_cell_type_genes_pseudotime_info = inputs$pseudotime_info,
        max_epochs = TRAIN_PARAMS$max_epochs,
        early_stop = TRAIN_PARAMS$early_stop,
        popSize_ga = TRAIN_PARAMS$popSize_ga,
        maxiter_ga = TRAIN_PARAMS$maxiter_ga,
        pcrossover_ga = TRAIN_PARAMS$pcrossover_ga,
        pmutation_ga = TRAIN_PARAMS$pmutation_ga,
        parallel_ga = FALSE,        # Benchmark configuration: serial GA
        seed_ga = seed,             # The seed for this run
        iterations_grad = 30L,
        ncores_grad = 1L,
        ncores = NCORES))
      setwd(safe_wd)
      message("Seed ", seed, ": done. Elapsed ", fmt_elapsed(t_seed), ".")

      # ---- Extract the compact table from the full fit (one block per cell type).
      cts <- names(fit)
      tbl_list <- list()
      for (ct in cts) {
        bpr <- fit[[ct]][["best_pred_result"]]
        tbl_list[[ct]] <- data.table(
          cell_type = ct,
          regulon   = rownames(bpr),
          TF        = bpr$TF,
          TG        = bpr$TG,
          theta_i   = bpr$theta_i,
          theta_p   = bpr$theta_p,
          theta_difference = bpr$theta_difference,
          theta_p_bin = bpr$theta_p_bin,
          fit_loss  = bpr$fit_loss,
          # Training-process information (branch1 is the representative branch).
          train_epoch = bpr[["train_epoch_branch1"]],
          stop_cause  = as.character(bpr[["stop_cause_branch1"]]))
      }
      seed_table <- rbindlist(tbl_list)

      # ---- Cache immediately: the small table by default; the full fit if asked.
      qs2::qs_save(seed_table, cache_file)
      if (SAVE_FULL_FIT) {
        qs2::qs_save(fit, file.path(cache_dir, paste0("fullfit_", seed, ".qs2")))
      }

      # ---- Release the large objects to control memory; the table is safely on disk.
      rm(fit, tbl_list, seed_table)
      invisible(gc())
    }

    # The input objects of this dataset are no longer needed; release them.
    rm(inputs)
    invisible(gc())
  }
  message("[Step 4] Training stage finished (all seeds cached).")
}

# Recorded training log (four datasets, ten seeds each). Each seed trains in
# minutes; the exact durations depend on the hardware and are retained here.
#
# ================ Dataset: hEPG ================
# [4.1] Inputs ready. Elapsed 0.6 sec.
# Seed 123: done. Elapsed 13.2 min (795 sec).
# Seed 36473: done. Elapsed 13.9 min (834 sec).
# Seed 18726: done. Elapsed 15.1 min (906 sec).
# Seed 1647: done. Elapsed 13.8 min (827 sec).
# Seed 56428: done. Elapsed 16.4 min (982 sec).
# Seed 45343: done. Elapsed 13.7 min (820 sec).
# Seed 88920: done. Elapsed 12.0 min (720 sec).
# Seed 79: done. Elapsed 11.9 min (715 sec).
# Seed 1134: done. Elapsed 11.9 min (711 sec).
# Seed 22508: done. Elapsed 13.5 min (811 sec).
#
# ================ Dataset: hESC ================
# [4.1] Inputs ready. Elapsed 1.4 sec.
# Seed 123: done. Elapsed 9.3 min (557 sec).
# Seed 36473: done. Elapsed 13.0 min (782 sec).
# Seed 18726: done. Elapsed 10.7 min (642 sec).
# Seed 1647: done. Elapsed 9.8 min (585 sec).
# Seed 56428: done. Elapsed 11.1 min (665 sec).
# Seed 45343: done. Elapsed 9.8 min (586 sec).
# Seed 88920: done. Elapsed 10.5 min (629 sec).
# Seed 79: done. Elapsed 10.4 min (625 sec).
# Seed 1134: done. Elapsed 10.0 min (598 sec).
# Seed 22508: done. Elapsed 10.1 min (603 sec).
#
# ================ Dataset: mDC ================
# [4.1] Inputs ready. Elapsed 0.5 sec.
# Seed 123: done. Elapsed 3.6 min (214 sec).
# Seed 36473: done. Elapsed 3.4 min (205 sec).
# Seed 18726: done. Elapsed 3.8 min (226 sec).
# Seed 1647: done. Elapsed 4.0 min (238 sec).
# Seed 56428: done. Elapsed 3.2 min (191 sec).
# Seed 45343: done. Elapsed 4.1 min (249 sec).
# Seed 88920: done. Elapsed 4.0 min (238 sec).
# Seed 79: done. Elapsed 4.0 min (240 sec).
# Seed 1134: done. Elapsed 3.4 min (203 sec).
# Seed 22508: done. Elapsed 3.6 min (215 sec).
#
# ================ Dataset: mESC ================
# [4.1] Inputs ready. Elapsed 1.0 sec.
# Seed 123: done. Elapsed 4.0 min (241 sec).
# Seed 36473: done. Elapsed 4.1 min (244 sec).
# Seed 18726: done. Elapsed 3.9 min (233 sec).
# Seed 1647: done. Elapsed 4.3 min (257 sec).
# Seed 56428: done. Elapsed 4.2 min (252 sec).
# Seed 45343: done. Elapsed 3.9 min (236 sec).
# Seed 88920: done. Elapsed 4.3 min (255 sec).
# Seed 79: done. Elapsed 3.9 min (236 sec).
# Seed 1134: done. Elapsed 4.2 min (253 sec).
# Seed 22508: done. Elapsed 4.2 min (254 sec).
# [Step 4] Training stage finished (all seeds cached).


# ==============================================================================
# Step 5. Stage 2 DO_SUMMARY: read caches and run the two-level calculations
# (no plotting).
# ==============================================================================
# This step only performs the arithmetic, packaging every result into a
# computed_summary.qs2 for the plotting stage. The formula and reading guide
# for each metric are given inline below.
if (DO_SUMMARY) {
  for (ds in DATASETS) {
    message("\n================ Summarizing: ", ds, " ================")
    ds_out_dir <- file.path(OUT_DIR, ds)
    cache_dir  <- file.path(ds_out_dir, "seed_runs")

    # ---- 5.1 Read all seed caches and build the "regulon x seed" long table.
    t0 <- Sys.time()
    seed_tables <- list()
    for (i in seq_along(SEED_VEC)) {
      cf <- file.path(cache_dir, paste0("seed_", SEED_VEC[i], ".qs2"))
      d <- qs2::qs_read(cf)
      d[, `:=`(seed = SEED_VEC[i], dataset = ds)]   # Tag seed and dataset
      seed_tables[[i]] <- d
    }
    per_seed_dt <- rbindlist(seed_tables)
    setcolorder(per_seed_dt,
                c("dataset", "seed", "cell_type", "regulon", "TF", "TG"))
    fwrite(per_seed_dt, file.path(ds_out_dir, "1_per_regulon_theta_p.csv"))
    message("[5.1] Long table written: ", nrow(per_seed_dt),
            " rows. Elapsed ", fmt_elapsed(t0), ".")

    # ---- 5.2 Level A: per-regulon across-seed stability (SE / CI / ratio).
    t0 <- Sys.time()
    regulon_stab <- per_seed_dt[, {
      n <- .N
      m  <- mean(theta_p, na.rm = TRUE)              # Across-seed mean strength
      sdv <- stats::sd(theta_p, na.rm = TRUE)        # Across-seed sd (absolute spread)
      # SE = sd / sqrt(n): uncertainty of the mean estimated from these n seeds.
      se <- if (n > 1L) sdv / sqrt(n) else NA_real_
      # Approximate 95% CI half-width = 1.96 * SE (normal approximation).
      ci_half <- 1.96 * se
      dmean <- mean(theta_difference, na.rm = TRUE)  # Model's own prediction error
      sc <- stop_cause[!is.na(stop_cause)]
      sc_frac <- if (length(sc) == 0L) NA_real_ else max(table(sc)) / length(sc)
      .(n_seed = n,
        theta_i_mean = mean(theta_i, na.rm = TRUE),
        theta_p_mean = m,
        theta_p_sd  = sdv,
        theta_p_cv  = safe_cv(theta_p),
        theta_p_min = min(theta_p, na.rm = TRUE),
        theta_p_max = max(theta_p, na.rm = TRUE),
        theta_p_se = se,
        theta_p_ci_half = ci_half,
        theta_p_ci_low  = m - ci_half,
        theta_p_ci_high = m + ci_half,
        theta_difference_mean = dmean,
        theta_difference_sd   = stats::sd(theta_difference, na.rm = TRUE),
        fit_loss_mean = mean(fit_loss, na.rm = TRUE),
        fit_loss_sd   = stats::sd(fit_loss, na.rm = TRUE),
        # Fraction of seeds calling an edge: 0 or 1 = unanimous, intermediate =
        # disagreement.
        edge_seed_frac = mean(theta_p_bin, na.rm = TRUE),
        binary_fully_stable = length(unique(theta_p_bin)) == 1L,
        # Seed variation over model error: well below 1 means the seed
        # uncertainty is far smaller than the model's own error.
        seed_vs_error_ratio =
          if (is.na(dmean) || abs(dmean) < .Machine$double.eps) NA_real_
          else sdv / abs(dmean),
        train_epoch_sd = stats::sd(train_epoch, na.rm = TRUE),
        stop_cause_mode_frac = sc_frac)
    }, by = .(cell_type, regulon, TF, TG)]
    fwrite(regulon_stab, file.path(ds_out_dir, "2_regulon_stability.csv"))
    message("[5.2] Regulon stability written. Elapsed ", fmt_elapsed(t0), ".")

    # ---- 5.3 Level B: edge sets, edge counts and pairwise Jaccard.
    t0 <- Sys.time()
    # Distinct cell types in this dataset (the string form of by avoids NSE
    # ambiguity).
    cell_types <- per_seed_dt[, .N, by = "cell_type"]$cell_type
    # Edge set per seed and per cell type (the regulon names with theta_p_bin=1).
    edge_sets <- list()
    for (i in seq_along(SEED_VEC)) {
      edge_sets[[i]] <- list()
      d <- per_seed_dt[seed == SEED_VEC[i]]
      for (ct in cell_types) {
        edge_sets[[i]][[ct]] <- d[cell_type == ct & theta_p_bin == 1L, regulon]
      }
    }

    # Edge-count table and Jaccard (the upper triangle is computed once and
    # mirrored into a complete symmetric matrix).
    edge_count_rows <- list(); jaccard_rows <- list()
    for (ct in cell_types) {
      for (i in seq_along(SEED_VEC)) {
        edge_count_rows[[length(edge_count_rows) + 1L]] <- data.table(
          dataset = ds, cell_type = ct, seed = SEED_VEC[i],
          n_edge = length(edge_sets[[i]][[ct]]),
          is_origin = SEED_VEC[i] == ORIGIN_SEED)
      }
      for (i in seq_along(SEED_VEC)) {
        for (j in seq(i, length(SEED_VEC))) {
          ui <- edge_sets[[i]][[ct]]; uj <- edge_sets[[j]][[ct]]
          inter <- length(intersect(ui, uj))
          uni   <- length(union(ui, uj))
          # Jaccard = |intersection| / |union| in [0,1]; larger means more
          # similar. When both sets are empty the union has size 0 and Jaccard
          # is defined as 1.
          jac <- if (uni == 0L) 1 else inter / uni
          jaccard_rows[[length(jaccard_rows) + 1L]] <- data.table(
            dataset = ds, cell_type = ct,
            seed_i = SEED_VEC[i], seed_j = SEED_VEC[j], jaccard = jac)
        }
      }
    }
    jaccard_dt <- rbindlist(jaccard_rows)
    mirror_dt <- jaccard_dt[seed_i != seed_j,
                            .(dataset, cell_type,
                              seed_i = seed_j, seed_j = seed_i, jaccard)]
    jaccard_dt <- rbind(jaccard_dt, mirror_dt)
    edge_count_dt <- rbindlist(edge_count_rows)
    fwrite(jaccard_dt, file.path(ds_out_dir, "3_edge_set_pairwise_jaccard.csv"))
    fwrite(edge_count_dt, file.path(ds_out_dir, "3b_edge_count.csv"))

    # ---- 5.4 Disagreement-edge list (pinpoint which edges flip across seeds).
    # Even with no disagreement, an empty table with the correct columns is
    # written, confirming that no problematic edges exist.
    disagree_dt <- regulon_stab[binary_fully_stable == FALSE,
                                .(cell_type, regulon, TF, TG, edge_seed_frac,
                                  theta_p_mean, theta_p_sd, theta_p_cv,
                                  theta_p_ci_low, theta_p_ci_high)]
    fwrite(disagree_dt, file.path(ds_out_dir, "5_disagreement_edges.csv"))
    message("[5.4] Disagreement edges: ", nrow(disagree_dt), ".")

    # ---- 5.5 Node-degree stability (the network-topology level).
    # Out-degree: how many edges each TF points to in a seed; in-degree: how
    # many edges each TG receives.
    out_deg <- per_seed_dt[, .(d = sum(theta_p_bin, na.rm = TRUE)),
                           by = .(seed, TF)]
    out_stab <- out_deg[, .(kind = "TF (out-degree)",
                            deg_mean = mean(d), deg_sd = stats::sd(d),
                            deg_cv = safe_cv(d),
                            deg_min = min(d), deg_max = max(d)),
                        by = .(node = TF)]
    in_deg <- per_seed_dt[, .(d = sum(theta_p_bin, na.rm = TRUE)),
                          by = .(seed, TG)]
    in_stab <- in_deg[, .(kind = "TG (in-degree)",
                          deg_mean = mean(d), deg_sd = stats::sd(d),
                          deg_cv = safe_cv(d),
                          deg_min = min(d), deg_max = max(d)),
                      by = .(node = TG)]
    degree_stab <- rbind(out_stab, in_stab, fill = TRUE)
    fwrite(degree_stab, file.path(ds_out_dir, "6_degree_stability.csv"))

    # ---- 5.6 Dataset-level single-value summary (for cross-dataset comparison).
    off_diag <- jaccard_dt[seed_i != seed_j, jaccard]
    ds_summary <- data.table(
      dataset = ds,
      n_regulon = nrow(regulon_stab),
      jaccard_median = median(off_diag, na.rm = TRUE),
      jaccard_min    = min(off_diag, na.rm = TRUE),
      jaccard_q1     = as.numeric(quantile(off_diag, .25, na.rm = TRUE)),
      jaccard_q3     = as.numeric(quantile(off_diag, .75, na.rm = TRUE)),
      binary_stable_regulon_frac = mean(regulon_stab$binary_fully_stable),
      theta_p_sd_median = median(regulon_stab$theta_p_sd, na.rm = TRUE),
      seed_vs_error_ratio_median =
        median(regulon_stab$seed_vs_error_ratio, na.rm = TRUE),
      theta_difference_sd_median =
        median(regulon_stab$theta_difference_sd, na.rm = TRUE),
      edge_count_mean = mean(edge_count_dt$n_edge),
      edge_count_sd   = stats::sd(edge_count_dt$n_edge),
      n_disagreement_edge = nrow(disagree_dt))
    fwrite(ds_summary, file.path(ds_out_dir, "4_dataset_summary.csv"))
    message("[5.6] Dataset summary written. Elapsed ", fmt_elapsed(t0), ".")

    # ---- 5.7 Package every result of this dataset for the plotting stage.
    computed <- list(dataset = ds, cell_types = cell_types,
                     per_seed_dt = per_seed_dt, regulon_stab = regulon_stab,
                     jaccard_dt = jaccard_dt, edge_count_dt = edge_count_dt,
                     disagree_dt = disagree_dt, degree_stab = degree_stab,
                     ds_summary = ds_summary)
    qs2::qs_save(computed, file.path(ds_out_dir, "computed_summary.qs2"))
    rm(computed, per_seed_dt, regulon_stab, jaccard_dt, edge_count_dt,
       disagree_dt, degree_stab, seed_tables)
    invisible(gc())
  }

  # ---- 5.8 Top level: build the cross-dataset all_summary and save it.
  all_summary_list <- list()
  for (i in seq_along(DATASETS)) {
    cs <- qs2::qs_read(file.path(OUT_DIR, DATASETS[i], "computed_summary.qs2"))
    all_summary_list[[i]] <- cs$ds_summary
  }
  all_summary <- rbindlist(all_summary_list)
  qs2::qs_save(all_summary, file.path(OUT_DIR, "all_summary.qs2"))
  fwrite(all_summary, file.path(OUT_DIR, "all_datasets_summary.csv"))
  message("[Step 5] Summary stage finished. all_summary saved.")
}

# Recorded summary log (four datasets).
# ================ Summarizing: hEPG ================
# [5.1] Long table written: 4860 rows. Elapsed 0.1 sec.
# [5.2] Regulon stability written. Elapsed 0.2 sec.
# [5.4] Disagreement edges: 47.
# [5.6] Dataset summary written. Elapsed 0.2 sec.
#
# ================ Summarizing: hESC ================
# [5.1] Long table written: 7210 rows. Elapsed 0.1 sec.
# [5.2] Regulon stability written. Elapsed 0.2 sec.
# [5.4] Disagreement edges: 31.
# [5.6] Dataset summary written. Elapsed 0.2 sec.
#
# ================ Summarizing: mDC ================
# [5.1] Long table written: 2540 rows. Elapsed 0.1 sec.
# [5.2] Regulon stability written. Elapsed 0.1 sec.
# [5.4] Disagreement edges: 2.
# [5.6] Dataset summary written. Elapsed 0.2 sec.
#
# ================ Summarizing: mESC ================
# [5.1] Long table written: 3970 rows. Elapsed 0.1 sec.
# [5.2] Regulon stability written. Elapsed 0.1 sec.
# [5.4] Disagreement edges: 4.
# [5.6] Dataset summary written. Elapsed 0.2 sec.
# [Step 5] Summary stage finished. all_summary saved.

save.image("/mnt/i/scDARI_Paper/4-analyses/3-seed_stability_analysis/cal_finish.RData")


# ==============================================================================
# Step 6. Stage 3 DO_PLOT: read only the qsave files and render the figures
# (English text; centrally controlled parameters; safe to rerun repeatedly).
# ==============================================================================
# Plotting workflow: set DO_TRAIN and DO_SUMMARY to FALSE and keep only
# DO_PLOT = TRUE, then source this stage repeatedly without touching training.
if (DO_PLOT) {

  # ---- 6.1 Central style parameters.
  # Note: these constants and common_theme were defined for an early, unified
  # layout. During the final pixel-level tuning they were not used: the figures
  # actually rendered below (Fig 3, Fig 4 and the overview) set every text and
  # spacing argument inside their own inline theme and do not call
  # common_theme. The constants are retained here as the central reference.
  FIG_DPI <- 300
  SZ_BASE <- 11                 # Base theme_bw font size
  SZ_TITLE <- 12               # Figure title size
  SZ_SUBTITLE <- 9             # Subtitle size
  SZ_AXIS_TITLE <- 10          # Axis title size
  SZ_AXIS_TEXT <- 8            # Axis tick text size
  SZ_LEGEND_TITLE <- 9         # Legend title size
  SZ_LEGEND_TEXT <- 8          # Legend text size
  SZ_GEOM_TEXT <- 3            # In-plot geom_text size
  C_STABLE   <- "#2f855a"      # Stable: green
  C_UNSTABLE <- "#c53030"      # Unstable: red
  C_OTHER    <- "#9ca3af"      # Other-seed bars: grey
  PT_SHAPE <- 16               # Point shape (16 = solid circle)
  PT_SIZE  <- 2.2              # Point size
  BAR_WIDTH <- 0.7             # Bar width
  LINE_WIDTH <- 0.5            # Lollipop stem line width
  # Save dimensions per figure (inches).
  W1 <- 7; H1 <- 4.5
  W2 <- 7; H2 <- 4.5
  W3 <- 6; H3 <- 5
  W4 <- 6.5; H4 <- 4.5
  W5 <- 7; H5 <- 5
  WOV <- 7.5; HOV <- 5

  # Shared theme defined for the unified layout; see the note above: the final
  # figures override it with inline themes rather than applying this object.
  common_theme <- theme_bw(base_size = SZ_BASE) + theme(
    plot.title = element_text(size = SZ_TITLE, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = SZ_SUBTITLE),
    axis.title = element_text(size = SZ_AXIS_TITLE),
    axis.text  = element_text(size = SZ_AXIS_TEXT),
    legend.title = element_text(size = SZ_LEGEND_TITLE),
    legend.text  = element_text(size = SZ_LEGEND_TEXT))

  for (ds in DATASETS) {
    ds_out_dir <- file.path(OUT_DIR, ds)
    # Read the packaged result of this dataset (no reliance on training memory).
    cs <- qs2::qs_read(file.path(ds_out_dir, "computed_summary.qs2"))
    regulon_stab <- cs$regulon_stab
    jaccard_dt   <- cs$jaccard_dt
    edge_count_dt <- cs$edge_count_dt
    disagree_dt  <- cs$disagree_dt
    degree_stab  <- cs$degree_stab
    cell_types   <- cs$cell_types

    # =========================================================================
    # Alternative figures retained but not used in the final output.
    # The two blocks below (Fig 1 and Fig 2) are kept commented out for
    # reference. They are not rendered; the delivered per-dataset figures are
    # Fig 3 and Fig 4.
    # =========================================================================

    # # ---- Fig 1: across-seed sd of the continuous strength theta_p (lollipop).
    # # Reading: x = each regulon; y = the across-seed sd of theta_p (a higher
    # # point means more spread); each point carries a stem to zero; colour marks
    # # whether the binary decision is identical across seeds (green = stable,
    # # red = disagreement).
    # p1 <- ggplot(regulon_stab,
    #              aes(x = regulon, y = theta_p_sd, color = binary_fully_stable)) +
    #   geom_segment(aes(xend = regulon, yend = 0), linewidth = LINE_WIDTH,
    #                show.legend = FALSE) +
    #   geom_point(shape = PT_SHAPE, size = PT_SIZE) +
    #   scale_color_manual(values = c(`TRUE` = C_STABLE, `FALSE` = C_UNSTABLE),
    #                      labels = c(`TRUE` = "Stable", `FALSE` = "Disagreement"),
    #                      name = "Binary decision") +
    #   labs(x = NULL, y = "SD of predicted strength (theta_p)",
    #        title = paste0(ds, ": continuous strength stability"),
    #        subtitle = "Lower points are more stable; color denotes binary decision") +
    #   common_theme +
    #   theme(axis.text.x = element_text(angle = 45, hjust = 1))
    # print(p1)
    # ggsave(file.path(ds_out_dir, "fig1_theta_p_sd.png"),
    #        p1, width = W1, height = H1, dpi = FIG_DPI)
    #
    # # ---- Fig 2: across-seed agreement of the binary edge decision (bars).
    # # Reading: x = each regulon; y = edge_seed_frac, the fraction of seeds
    # # calling an edge. A bar at 1 (all seeds call an edge) or 0 (none do) is a
    # # unanimous decision, shown green; an intermediate bar means the seeds
    # # disagree, shown red. Two dashed grey lines at 0 and 1 make the bars that
    # # do not reach the ends easy to spot.
    # p2 <- ggplot(regulon_stab,
    #              aes(x = regulon, y = edge_seed_frac, fill = binary_fully_stable)) +
    #   geom_col(width = BAR_WIDTH) +
    #   geom_hline(yintercept = c(0, 1), linetype = "dashed",
    #              color = "gray50", linewidth = 0.4) +
    #   scale_fill_manual(values = c(`TRUE` = C_STABLE, `FALSE` = C_UNSTABLE),
    #                     guide = "none") +
    #   scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, .05))) +
    #   labs(x = NULL, y = "Fraction of seeds calling an edge",
    #        title = paste0(ds, ": binary edge agreement"),
    #        subtitle = "Bar at 0 or 1 = unanimous; intermediate = disagreement") +
    #   common_theme +
    #   theme(axis.text.x = element_text(angle = 45, hjust = 1))
    # print(p2)
    # ggsave(file.path(ds_out_dir, "fig2_binary_agreement.png"),
    #        p2, width = W2, height = H2, dpi = FIG_DPI)

    # =========================================================================
    # Fig 3 (delivered): pairwise edge-set Jaccard heat map, one per cell type.
    # =========================================================================
    # Purpose: show the network-structure agreement at a glance without reading
    # pairwise numbers. Both axes list the random seeds and each tile is the
    # Jaccard similarity between the row-seed and column-seed edge sets, in
    # [0,1]; deeper colour and a value nearer one mean greater agreement. The
    # diagonal compares a seed with itself and is always one. A uniformly deep
    # grid with values at one indicates the network structure does not change
    # across seeds.
    for (ct in cell_types) {
      jm <- data.table::dcast(jaccard_dt[cell_type == ct], seed_i ~ seed_j,
                              value.var = "jaccard")
      jm_long <- data.table::melt(jm, id.vars = "seed_i",
                                  variable.name = "seed_j", value.name = "jaccard")
      seeds_here <- sort(unique(c(jm_long$seed_i, as.character(jm_long$seed_j))))
      jm_long[, `:=`(seed_i = factor(seed_i, levels = seeds_here),
                     seed_j = factor(as.character(seed_j), levels = seeds_here))]
      p3 <- ggplot(jm_long, aes(x = seed_i, y = seed_j, fill = jaccard)) +
        geom_tile(color = "white", linewidth = 0.6) +
        geom_text(aes(label = sprintf("%.2f", jaccard)), size = 1.1) +
        scale_fill_gradient(low = "#fff5f5", high = C_UNSTABLE,
                            limits = c(0, 1), name = NULL,
                            guide = guide_colorbar(barwidth = grid::unit(0.6, "lines"))) +
        scale_x_discrete(position = "bottom") +
        labs(x = "Random seed", y = "Random seed",
             title = paste0(ct, ": pairwise edge-set Jaccard")) +
        theme_bw() + theme(
          plot.title = element_text(size = 4.5, face = "bold", hjust = 0.5),
          axis.title = element_text(size = 4.5),
          axis.text  = element_text(size = 4),
          legend.title = element_text(size = 4),
          legend.text  = element_text(size = 3.5, margin = margin(l = 0.05, unit = "cm")),
          legend.key.spacing.x = grid::unit(0.05, "cm"),
          legend.box.spacing = grid::unit(0.2, "cm"),
          legend.margin = margin(t = 0, r = 0, b = 0, l = -0.05, unit = "cm"),
          panel.grid = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1)
        )
      print(p3)
      suffix <- if (length(cell_types) == 1L) "" else paste0("_", ct)
      ggsave(file.path(ds_out_dir, paste0("fig3_jaccard_heatmap", suffix, ".png")),
             p3, width = 2.2, height = 2.0, dpi = 300)
    }

    # =========================================================================
    # Fig 4 (delivered): edge count per seed, with the original seed highlighted.
    # =========================================================================
    # Purpose: show that the size of the inferred network does not drift across
    # seeds. The x axis lists the seeds and the y axis is the number of edges
    # trained by that seed; the original seed 123 uses the dataset colour while
    # the other seeds are grey, and the exact count is printed above each bar.
    # Bars of equal height indicate a stable edge count.
    ds_color <- if (ds %in% names(DS_COLORS)) DS_COLORS[[ds]] else "#4a5568"
    p4 <- ggplot(edge_count_dt, aes(x = factor(seed), y = n_edge, fill = is_origin)) +
      geom_col(width = BAR_WIDTH) +
      geom_text(aes(label = n_edge), vjust = -0.4, size = 1.1) +
      scale_fill_manual(values = c(`TRUE` = ds_color, `FALSE` = C_OTHER),
                        labels = c(`TRUE` = "Original",
                                   `FALSE` = "Others"), name = NULL) +
      coord_cartesian(ylim = c(NA, max(edge_count_dt$n_edge) * 1.02),
                      expand = TRUE) +
      labs(x = "Random seed", y = "Number of edges",
           title = paste0(ds, ": edge count stability")) +
      theme_bw() + theme(
        legend.key.width  = grid::unit(0.5, "lines"),
        legend.key.height = grid::unit(0.5, "lines"),
        plot.title = element_text(size = 4.5, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 4.5),
        axis.text  = element_text(size = 4),
        legend.title = element_text(size = 4),
        legend.text  = element_text(size = 3.5, margin = margin(l = 0.05, unit = "cm")),
        legend.key.spacing.x = grid::unit(0.05, "cm"),
        legend.box.spacing = grid::unit(0.2, "cm"),
        legend.margin = margin(t = 0, r = 0, b = 0, l = -0.05, unit = "cm"),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1)
      )
    print(p4)
    ggsave(file.path(ds_out_dir, "fig4_edge_count.png"),
           p4, width = 2.2, height = 2.0, dpi = 300)

    # =========================================================================
    # More alternative figures retained but not used in the final output.
    # Fig 5 and Fig 6 below are kept commented out for reference.
    # =========================================================================

    # # ---- Fig 5: node-degree stability (horizontal lollipop, faceted by TF/TG).
    # # Reading: y = a specific node (TF or TG), x = the across-seed sd of that
    # # node's degree; two panels separate TF (out-degree) from TG (in-degree).
    # # A point closer to zero (further left) means more stable topology.
    # p5 <- ggplot(degree_stab, aes(x = deg_sd, y = node, color = kind)) +
    #   geom_segment(aes(xend = 0, yend = node), linewidth = LINE_WIDTH,
    #                show.legend = FALSE) +
    #   geom_point(shape = PT_SHAPE, size = PT_SIZE) +
    #   facet_wrap(~ kind, scales = "free_y") +
    #   scale_color_manual(values = c("TF (out-degree)" = "#2b6cb0",
    #                                 "TG (in-degree)" = "#c05621"), guide = "none") +
    #   labs(x = "SD of node degree across seeds", y = NULL,
    #        title = paste0(ds, ": node degree stability"),
    #        subtitle = "Points closer to 0 = more stable network topology") +
    #   common_theme
    # ggsave(file.path(ds_out_dir, "fig5_degree_stability.png"),
    #        p5, width = W5, height = H5, dpi = FIG_DPI)
    #
    # # ---- Fig 6: dedicated disagreement-edge figure (only if such edges exist).
    # if (nrow(disagree_dt) > 0L) {
    #   # Reading: only the edges that flip across seeds are drawn; y = the
    #   # disagreement edge, x = the fraction of seeds calling an edge, pinpointing
    #   # the specific TF->TG pairs that need cautious interpretation.
    #   p6 <- ggplot(disagree_dt, aes(x = edge_seed_frac, y = regulon)) +
    #     geom_col(width = BAR_WIDTH, fill = C_UNSTABLE) +
    #     geom_text(aes(label = sprintf("%.2f", edge_seed_frac)),
    #               hjust = -0.2, size = SZ_GEOM_TEXT) +
    #     scale_x_continuous(limits = c(0, 1.1)) +
    #     labs(x = "Fraction of seeds calling an edge", y = NULL,
    #          title = paste0(ds, ": disagreement edges"),
    #          subtitle = "Edges whose binary decision flips across seeds") +
    #     common_theme
    #   ggsave(file.path(ds_out_dir, "fig6_disagreement_edges.png"),
    #          p6, width = W5, height = H5, dpi = FIG_DPI)
    #   message("[Fig 6] Disagreement-edge plot generated for ", ds, ".")
    # } else {
    #   message("[Fig 6] No disagreement edges for ", ds,
    #           "; plot skipped (network fully stable).")
    # }

    rm(cs); invisible(gc())
  }

  # ---- 6.2 Cross-dataset overview figure.
  # Purpose: place the stability of every dataset on one axis and compare them.
  # The x axis lists the datasets and the y axis is the pairwise edge-set
  # Jaccard; every point lying close to one means the network stays highly
  # stable across seeds in that dataset.

  # Alternative version (kept commented out): one median point per dataset with
  # a min-to-Q3 line, based on the single-row all_summary.
  # all_summary <- qs2::qs_read(file.path(OUT_DIR, "all_summary.qs2"))
  # p_overall <- ggplot(all_summary,
  #                     aes(x = dataset, y = jaccard_median, color = dataset)) +
  #   geom_point(shape = PT_SHAPE, size = 3) +
  #   geom_linerange(aes(ymin = jaccard_min, ymax = jaccard_q3), linewidth = 0.8) +
  #   geom_text(aes(label = sprintf("%.3f", jaccard_median)),
  #             vjust = -1.2, size = SZ_GEOM_TEXT + 0.5, show.legend = FALSE) +
  #   scale_color_manual(values = DS_COLORS, guide = "none") +
  #   scale_y_continuous(limits = c(0, 1.02)) +
  #   labs(x = NULL, y = "Pairwise edge-set Jaccard (median; range min-Q3)",
  #        title = "scDARI seed stability overview",
  #        subtitle = "Closer to 1 = more stable network across seeds") +
  #   common_theme

  # Delivered version: collect the raw Jaccard values of every seed pair across
  # datasets and draw a box plot. all_summary has one row per dataset and cannot
  # show a distribution, so the pairwise values are assembled here.
  box_list <- list()
  for (i in seq_along(DATASETS)) {
    cs_i <- qs2::qs_read(file.path(OUT_DIR, DATASETS[i], "computed_summary.qs2"))
    jd <- cs_i$jaccard_dt
    # Remove the diagonal (always 1) and the mirror, keeping each unordered seed
    # pair exactly once.
    jd <- jd[seed_i != seed_j & seed_i < seed_j]
    jd[, dataset := DATASETS[i]]
    box_list[[i]] <- jd[, .(dataset, jaccard)]
    rm(cs_i)
  }
  box_dt <- rbindlist(box_list)

  # Box plot with faint jittered points; the y axis is restricted to 0.95-1 so
  # the small differences between high Jaccard values remain visible.
  p_overall <- ggplot(box_dt, aes(x = dataset, y = jaccard, fill = dataset)) +
    geom_boxplot(width = 0.6, outlier.shape = 16, outlier.size = 1) +
    geom_jitter(width = 0.12, height = 0, shape = 16, size = 0.5, alpha = 0.2) +
    scale_fill_manual(values = DS_COLORS, guide = "none") +
    # Ticks every 0.01 across the displayed 0.95-1 range.
    scale_y_continuous(breaks = seq(0.95, 1, 0.01)) +
    coord_cartesian(ylim = c(0.95, 1)) +   # Restricts the view without removing data
    labs(x = NULL, y = "Pairwise edge-set Jaccard",
         title = "Seed stability overview") +
    theme_bw() + theme(
      plot.title = element_text(size = 6, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 6),
      axis.text  = element_text(size = 5))
  print(p_overall)
  ggsave(file.path(OUT_DIR, "fig_overall_jaccard.png"),
         p_overall, width = 2.4, height = 2.0, dpi = 300)

  message("[Step 6] Plotting stage finished. Figures saved under: ", OUT_DIR)
}
# [Step 6] Plotting stage finished. Figures saved under:
# /mnt/i/scDARI_Paper/4-analyses/3-seed_stability_analysis


# ==============================================================================
# Step 7. Reading the results (reference section; compare against these outputs).
# ==============================================================================
print(all_summary)
#    dataset n_regulon jaccard_median jaccard_min jaccard_q1 jaccard_q3 binary_stable_regulon_frac theta_p_sd_median seed_vs_error_ratio_median theta_difference_sd_median edge_count_mean edge_count_sd n_disagreement_edge
#     <char>     <int>          <num>       <num>      <num>      <num>                      <num>             <num>                      <num>                      <num>           <num>         <num>               <int>
# 1:    hEPG       486      0.9730849   0.9563410  0.9688150  0.9813278                  0.9032922        0.02516067                  1.3126056                 0.02172254           476.1     4.3576242                  47
# 2:    hESC       721      0.9874302   0.9819193  0.9860530  0.9888889                  0.9570042        0.02722686                  1.3624105                 0.02177947           713.0     2.3094011                  31
# 3:     mDC       254      1.0000000   0.9921260  1.0000000  1.0000000                  0.9921260        0.01780301                  0.3376383                 0.01615265           253.8     0.6324555                   2
# 4:    mESC       397      0.9974811   0.9924433  0.9974811  1.0000000                  0.9899244        0.02287582                  1.1860014                 0.02216044           396.6     0.6992059                   4


# ------------------------------------------------------------------------------
# 7.1 The top-level all_summary table (one row per dataset; the most frequently
# used summary when writing the paper).
# ------------------------------------------------------------------------------
# It is a data.table with one row per dataset. Rule of thumb: every similarity,
# agreement or stable-fraction column is better nearer one; every standard
# deviation column is better nearer zero.
#
#   dataset                       Dataset name (hEPG, hESC, mDC, mESC).
#   n_regulon                     Number of regulons (candidate edges) trained.
#   jaccard_median                Median edge-set Jaccard over all distinct
#                                 seed pairs. One means more than half of the
#                                 seed pairs have identical edge sets; this is
#                                 the core network-stability number, better
#                                 nearer one.
#   jaccard_min                   Minimum (worst-case) Jaccard over seed pairs.
#                                 It matters more than the median: even with a
#                                 median of one, a low min shows that two seeds
#                                 genuinely disagree. Only min = 1 is complete
#                                 stability with no exception.
#   jaccard_q1 / jaccard_q3       Lower and upper quartiles of the Jaccard
#                                 distribution.
#   binary_stable_regulon_frac    Fraction of regulons whose binary decision is
#                                 identical across all seeds. One means the
#                                 presence/absence of every edge is unchanged;
#                                 below one, one minus it estimates the share
#                                 of unstable edges.
#   theta_p_sd_median             Median across-seed sd of the continuous
#                                 strength theta_p. Near zero means the
#                                 continuous values barely change; a small
#                                 positive value is expected because the GA is
#                                 stochastic, and the key question is whether
#                                 it is far smaller than the model error.
#   seed_vs_error_ratio_median    Median of seed variation over model error.
#                                 Well below one (e.g. 0.1) means the seed
#                                 uncertainty is an order of magnitude smaller
#                                 than the model's own prediction-observation
#                                 error, so the seed choice barely affects the
#                                 conclusion.
#   theta_difference_sd_median    Across-seed sd of the prediction-observation
#                                 deviation.
#   edge_count_mean / edge_count_sd  Mean and sd of the per-seed edge count.
#                                 sd = 0 means the edge count never changes;
#                                 a larger sd means a less stable count.
#   n_disagreement_edge           Number of disagreement edges. Zero is ideal;
#                                 when above zero, inspect the dataset's
#                                 5_disagreement_edges.csv to locate them.
#
# Drawing the conclusion: an ideal stable result jointly satisfies
# jaccard_median and jaccard_min near one, binary_stable_regulon_frac near one,
# a small edge_count_sd and n_disagreement_edge, and a seed_vs_error_ratio
# clearly below one. When these hold, the defensible statement is that changing
# the random seed does not alter the inferred network, the continuous strength
# shows only negligible fluctuation, and scDARI is robust to the random seed.

# ------------------------------------------------------------------------------
# 7.2 Other variables that carry important conclusions (in each dataset folder).
# ------------------------------------------------------------------------------
#   1_per_regulon_theta_p.csv  Finest raw long table: theta_p, theta_p_bin,
#                              fit_loss and related values of every regulon in
#                              every seed, the raw material of all later
#                              calculations; use it to check a specific edge.
#   2_regulon_stability.csv    Full per-regulon stability table. Beyond sd and
#                              cv, it contains theta_p_se, the 95% CI bounds
#                              theta_p_ci_low/high and the per-edge
#                              seed_vs_error_ratio; use it to judge an edge and
#                              its plausible range.
#   3_edge_set_pairwise_jaccard.csv  Complete symmetric seed-by-seed Jaccard
#                              matrix in long form, the data source of the
#                              heat map; any seed pair can be checked.
#   3b_edge_count.csv          Per-seed edge count, the data source of Fig 4.
#   5_disagreement_edges.csv   Disagreement-edge list. An empty table (header
#                              only) means no edge flips across seeds; rows
#                              list the specific TF, TG and their spread, the
#                              edges that require most caution.
#   6_degree_stability.csv     Across-seed mean, sd and cv of every TF
#                              out-degree and TG in-degree, showing at the
#                              topology level that hub connectivity is stable.
#   computed_summary.qs2     Package of the objects above; the plotting stage
#                              relies only on it and does not recompute.

# ------------------------------------------------------------------------------
# 7.3 Figure quick reference (the detailed notes sit above each figure).
# ------------------------------------------------------------------------------
#   fig1  (alternative, not rendered): lollipop of theta_p across-seed sd;
#          lower points are more stable and colour marks binary stability.
#   fig2  (alternative, not rendered): bars of the fraction of seeds calling an
#          edge; a bar at 0 or 1 is unanimous and an intermediate bar disagrees.
#   fig3  (delivered): heat map; both axes are seeds and each tile is edge-set
#          Jaccard; a uniformly deep grid at one means the network never changes.
#   fig4  (delivered): bars of per-seed edge count with the original seed
#          coloured; equal bar heights mean a stable count.
#   fig5  (alternative, not rendered): horizontal lollipop of TF out-degree /
#          TG in-degree across-seed sd; further left means more stable topology.
#   fig6  (alternative, not rendered): lists the edges that flip; not produced
#          when no disagreement exists.
#   fig_overall_jaccard (delivered): cross-dataset box plot of the pairwise
#          Jaccard; all boxes lying near one mean every dataset keeps a highly
#          stable network across seeds.
# ==============================================================================
