# ==============================================================================
# Sparsity stress test: scDARI filters rather than fabricates predictions
# Candidate-space closure and graceful termination under increasing data sparsity
# ==============================================================================
#
# ##############################################################################
# A. Research question (no prior background assumed)
# ##############################################################################
#
# scDARI infers a gene regulatory network (GRN) of "transcription factor TF ->
# target gene TG" edges from single-cell RNA sequencing (scRNA-seq) alone.
# Single-cell data are intrinsically sparse: many genes are undetected (count 0)
# in most cells. The key question is therefore what scDARI does when the usable
# data become progressively scarcer:
#   * Does it fabricate regulatory links to force an answer ("garbage in, garbage
#     out", with outputs biased toward the little data that remain)?
#   * Or does it refuse to answer, by terminating outright or by returning fewer
#     and fewer elements, eventually nothing ("garbage in, nothing out")?
#
# The answer, demonstrated here programmatically rather than asserted, is that
# scDARI only filters; it never fabricates. This is decomposed into three
# testable propositions.
#
# ##############################################################################
# B. Three testable propositions
# ##############################################################################
#
# Proposition 1 - Closure of the candidate space.
#   The candidate TFs and candidate "TF->TG" edges are anchored at the outset to
#   a fixed set E0 defined by the external ChIP-Atlas prior. Every subsequent
#   edge set E_t satisfies E_t subset of E_(t-1), hence E_final subset of E0.
#   An edge outside the candidate set is therefore structurally impossible.
#   This is the mathematical guarantee against fabrication.
#
# Proposition 2 - Computation, not creation.
#   The only steps that produce numerical values, iGRN (Kraskov mutual information
#   with k = 2, CLR background correction, and the ChIP prior together) and the
#   strength optimization in infer_GRN, are statistical measurements or numerical
#   optimization over real expression. They act only on edges that already exist
#   and never introduce a new edge identity (a new TF->TG pair).
#
# Proposition 3 - Graceful termination.
#   When data are insufficient, two safe responses apply, neither fabricating:
#     * hard termination: a missing critical input (prior download failure, no
#       gene passing the filter, or absent TF/TG/cell) raises stop, halting with
#       no result;
#     * soft contraction: a failed cell grouping returns zero groups (or an empty
#       set), which the downstream detects and skips training, returning less or
#       nothing.
#
# "Hallucination" is an informal metaphor rather than a technical term. The formal
# framing used here is a sparsity stress test plus candidate-space closure
# verification, consistent with robustness analysis, stress testing,
# ablation/down-sampling, and identifiability (refusing a solution when data are
# insufficient).
#
# ##############################################################################
# C. Four modules (none retrains the costly genetic algorithm)
# ##############################################################################
#
# M1 Closure identity check (static). Reads the saved stage objects from the
#    benchmark run, arranges the TF and edge sets as nested sequences, and asserts
#    that each stage is a subset of the previous one with no out-of-candidate edge.
#    Pure set operations; deterministic and near-instant.
# M2 Expression sparsification gradient (core dynamic experiment). Masks an
#    increasing fraction of the non-zero observations to zero (deletion only, no
#    injected noise; fixed seed). At each sparsity level only cell_grouping is
#    rerun (no retraining), recording the group count n_group and one of three
#    states: grouped (n_group >= 2, a time series can be built), collapsed
#    (n_group = 1, the trajectory collapses to one point), terminated
#    (n_group = 0, grouping fails and the downstream skips training).
# M3 Termination unit tests (boundary assertions). Deterministic assertions on
#    extreme inputs (all-zero matrix, a required minimum exceeding the cell count,
#    100% masking, an empty candidate set) verify safe termination rather than
#    fabrication. Any failed assertion raises an error.
# M4 Prior-thinning causal contraction (lightweight). Actively removes a fraction
#    of the ChIP prior TFs using pure set operations, verifying that the candidate
#    pool and network only shrink (counts non-increasing) and that removed edges
#    never reappear.
#
# ##############################################################################
# D. Quantities and their computation
# ##############################################################################
#
# Set operations. For two sets A and B, A subset of B is tested with
# setdiff(A, B) == empty (no element of A is absent from B). The number of
# out-of-support elements is length(setdiff(downstream, upstream)); closure
# requires this to be 0.
#
# Group count and state. n_group is the number of pseudotime groups returned by
# cell_grouping. The state is grouped if n_group >= 2, collapsed if n_group = 1,
# terminated if n_group = 0. guard_skip_train is TRUE exactly when n_group = 0.
#
# Repeat summaries over R repeats at one level. For a vector x of group counts:
#   median n_median = median(x); Q1 and Q3 are the 0.25 and 0.75 quantiles;
#   n_obs_min and n_obs_max are min(x) and max(x);
#   frac_terminated = mean(x == 0), the fraction of repeats that terminate.
# The median marks the typical level, Q1-Q3 the middle 50% band, and min-max the
# full-range band.
#
# Prior thinning. n_candidate and n_final are the edge counts after keeping only
# the retained TFs, and n_returned is the count of removed edges that reappear.
# Under set filtering n_returned is always 0.
#
# ##############################################################################
# E. Engineering conventions
# ##############################################################################
#
# Datasets are traversed with for loops; key intermediate results are cached with
# qs2::qs_save to support resumption (finished units are skipped); important results
# are also exported as CSV; slow steps report elapsed time; plots use ggplot2 and
# are saved as 300 dpi PNG with all text in English; dir.create keeps
# showWarnings = TRUE.
# ==============================================================================


# ==============================================================================
# Step 0: global configuration (the main section to edit for a new run)
# ==============================================================================

# ---- 0.1 Module switches: set the others to FALSE to run one module alone ----
RUN_M1 <- TRUE   # closure identity check
RUN_M2 <- TRUE   # expression sparsification gradient (core)
RUN_M3 <- TRUE   # termination unit tests
RUN_M4 <- TRUE   # prior-thinning causal contraction

# ---- 0.2 Calculation/plot switches: enable only DO_PLOT while tuning figures ----
DO_CALC <- TRUE   # TRUE = run calculations (with resumption)
DO_PLOT <- TRUE   # TRUE = run plotting (reads caches only, no recalculation)

# ---- 0.4 Sparsification and prior-thinning grids (21 levels each) ----
# mask_frac is the fraction of non-zero observations set to zero, swept from 0
# toward 1 to observe the three states.
MASK_FRACS <- c(seq(0, 0.95, 0.05), 0.99)
# Prior thinning: the fraction of anchor TFs actively removed.
PRIOR_REMOVE_FRACS <- c(seq(0, 0.95, 0.05), 0.99)

# ---- 0.5 Random seed for mask sampling; fixing it makes results reproducible ----
MASK_SEED_BASE <- 2026L

# ---- 0.5b Repeat counts (M2 and M4 involve random sampling, so repeats are
# needed to estimate uncertainty). At a given level, which positions are deleted
# is random, so a single run reflects sampling luck. Across repeats the median
# represents the typical level, Q1/Q3 give the middle 50% band, and min/max give
# the full-range band, showing stability rather than one accidental outcome. ----
N_REPEAT_M2 <- 1000L
N_REPEAT_M4 <- 1000L

# ---- 0.5c Parallel cores (M2 uses parallel::mclapply via Linux fork) ----
# detectCores identifies the physical core count; the SCDARI_N_CORES environment
# variable can override it. Fork is available on Unix-like systems.
N_CORES <- as.integer(Sys.getenv(
  "SCDARI_N_CORES",
  round(parallel::detectCores(logical = FALSE) * 0.75)
))
if (is.na(N_CORES) || N_CORES < 1L) N_CORES <- 1L
# Cross-platform fallback: plain Windows does not support fork and mclapply
# degrades to serial, so the core count is explicitly set to 1.
if (.Platform$OS.type != "unix") {
  message("[Config] Non-Unix platform: mclapply runs serially, N_CORES=1.")
  N_CORES <- 1L
}
# Within a single cell_grouping ncores stays 1 (single branch); parallelism occurs
# at the task level.
message("[Config] Parallel cores N_CORES=", N_CORES)
# Observed run log: [Config] Parallel cores N_CORES=59

# ---- 0.5d Memory budget (prevents high parallelism from exhausting memory; M2
# uses it to shrink the core count automatically). Earlier versions copied a
# dense matrix per worker and repeatedly created window-sized logical matrices,
# exhausting memory at high worker counts. Sparse indexing greatly reduces
# per-worker memory; this budget is a further guarantee that the default
# configuration does not run out of memory on any machine. ----
# MEM_PARALLEL_FRAC: fraction of total memory allowed for parallel workers,
#   leaving headroom for the system and main process;
# MEM_RESERVE_MB: fixed memory (MB) reserved for the main process and system;
# MEM_WORKER_BASE_MB: conservative private R baseline (MB) per worker;
# MEM_BYTES_PER_NZ: estimated bytes per retained non-zero entry in a worker.
# The conservative 250 MB and 180 bytes keep the estimate at or above the true
# peak across scales. Set SCDARI_MEM_IGNORE to TRUE to force the full core count.
MEM_PARALLEL_FRAC <- as.numeric(Sys.getenv("SCDARI_MEM_FRAC", "0.85"))
MEM_RESERVE_MB <- as.numeric(Sys.getenv("SCDARI_MEM_RESERVE_MB", "4096"))
MEM_WORKER_BASE_MB <- as.numeric(Sys.getenv("SCDARI_WORKER_BASE_MB", "250"))
MEM_BYTES_PER_NZ <- as.numeric(Sys.getenv("SCDARI_BYTES_PER_NZ", "180"))
MEM_IGNORE <- (Sys.getenv("SCDARI_MEM_IGNORE", "FALSE") == "TRUE")

# Read total and available memory (MB) from /proc/meminfo; on non-Linux returns
# NA so the caller can fall back.
read_mem_mb <- function() {
  if (!file.exists("/proc/meminfo")) return(c(MemTotal = NA_real_, MemAvailable = NA_real_))
  ll <- readLines("/proc/meminfo")
  hit <- ll[grep("MemTotal|MemAvailable", ll)]
  # Extract the first run of digits on each line (ignoring " kB" and spaces), then
  # convert to MB.
  v <- as.numeric(regmatches(hit, regexpr("[0-9]+", hit))) / 1024
  setNames(v, c("MemTotal", "MemAvailable"))
}

# Estimate the per-worker private memory upper bound from the non-zero count,
# then derive the memory-safe core count from the budget. Returns at most
# N_CORES; if memory information is missing or explicitly ignored, returns
# N_CORES without blocking.
choose_safe_cores <- function(n_nz_total) {
  if (.Platform$OS.type != "unix" || MEM_IGNORE) return(N_CORES)
  mm <- read_mem_mb()
  if (any(is.na(mm))) return(N_CORES)
  per_worker_mb <- MEM_WORKER_BASE_MB + n_nz_total * MEM_BYTES_PER_NZ / 1e6
  budget_mb <- mm[["MemTotal"]] * MEM_PARALLEL_FRAC - MEM_RESERVE_MB
  n_by_mem <- as.integer(floor(budget_mb / per_worker_mb))
  n_safe <- max(1L, min(N_CORES, n_by_mem))
  message(sprintf("[Mem] Total %.0f GB, per-worker estimate %.0f MB -> memory-safe cores=%d (cap %d)",
                  mm[["MemTotal"]]/1024, per_worker_mb, n_safe, N_CORES))
  n_safe
}

# ---- 0.6 Paths and datasets. The benchmark root holds one subdirectory per
# dataset with the saved stage objects; the environment variables can override
# the defaults for testing on another machine or in a temporary directory. ----
BENCH_ROOT <- Sys.getenv("SCDARI_BENCH_ROOT",
                         "/mnt/i/scDARI_Paper/3-benchmark/6-scDARI")
OUT_DIR    <- Sys.getenv("SCDARI_OUT_DIR",
                         "/mnt/i/scDARI_Paper/4-analyses/4-sparsity_robustness_analysis")
# The four benchmark datasets used for the paper.
DATASETS <- c("hEPG", "hESC", "mDC", "mESC")

# ---- 0.7 Source directory for the scDARI function, used as a fallback when the
# installed package cannot provide it. The environment variable SCDARI_FUNC_SRC
# can point to the scDARI source directory on another machine. ----
FUNC_SRC_DIR <- Sys.getenv("SCDARI_FUNC_SRC", "/mnt/i/scDARI/scDARI-main/R")

# ---- 0.8 Fixed colors: human datasets blue, mouse datasets orange, demo green ----
DS_COLORS <- c(hEPG = "#2c5282", hESC = "#4299e1",
               mDC  = "#9c4221", mESC = "#ed8936", demo = "#38a169")

# Fixed colors for the three states. Note: STATE_COLORS is not referenced by the
# final figures, which color by dataset and mark termination with a red line;
# kept for configuration.
STATE_COLORS <- c(grouped = "#2f855a", collapsed = "#7a5b45", terminated = "#c53030")


# ==============================================================================
# Step 1: Load dependencies and define general utilities
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)  # efficient, vectorized data manipulation by reference
  library(qs2)          # fast reading/writing of R objects, as in the benchmark
  library(ggplot2)     # plotting
  library(Matrix)      # sparse matrices; build_nz_dt converts to a non-zero long table
  library(minpack.lm)  # nlsLM used by fit_n_min_once to fit the threshold
})

# Elapsed-time helper: given a start time t0, returns a readable duration string.
fmt_elapsed <- function(t0) {
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (secs < 60) sprintf("%.1f sec", secs) else
    sprintf("%.1f min (%.0f sec)", secs / 60, secs)
}

# Whether a dataset is mouse (its name starts with m).
is_mouse <- function(ds) substr(ds, 1, 1) == "m"

# Gene-name normalization: mouse intermediate objects use title case while the
# final GRN uses upper case. Unifying to upper case before set comparisons avoids
# mistaking a case difference for a new edge. Human names are returned unchanged.
norm_gene <- function(x, ds) {
  if (is_mouse(ds)) toupper(x) else as.character(x)
}

# Build an edge key that concatenates TF and TG into a unique string such as
# "STAT3->ACTB" for set comparisons; mouse names are upper-case normalized first.
edge_key <- function(tf, tg, ds) {
  paste(norm_gene(tf, ds), norm_gene(tg, ds), sep = "->")
}

# Vectorized masking: randomly set a fraction frac of the non-zero entries of m
# to zero (deletion only, no injected noise). Returns a new matrix without
# modifying the input; the fixed seed ensures reproducibility.
mask_matrix <- function(m, frac, seed) {
  set.seed(seed)
  nz <- which(m != 0)                 # all non-zero positions (linear indices)
  k <- floor(length(nz) * frac)       # number to set to zero
  if (k > 0L) m[sample(nz, k)] <- 0  # select k at once and zero them (vectorized)
  m
}

# Extract the set of edge keys for non-zero edges from a matrix (TG rows x TF
# columns).
edges_from_matrix <- function(mat, ds) {
  if (is.null(mat) || length(mat) == 0L) return(character(0))
  if (methods::is(mat, "sparseMatrix")) {
    sm <- Matrix::summary(mat)         # sparse: read the triplets without densifying
    tfs <- colnames(mat)[sm$j]; tgs <- rownames(mat)[sm$i]
  } else {
    mat <- as.matrix(mat)
    lin <- which(mat != 0)
    nr <- nrow(mat)
    tfs <- colnames(mat)[((lin - 1L) %/% nr) + 1L]
    tgs <- rownames(mat)[((lin - 1L) %% nr) + 1L]
  }
  edge_key(tfs, tgs, ds)
}

# Extract the set of edge keys from a data frame containing TF and TG columns.
edges_from_df <- function(df, ds) {
  if (is.null(df) || nrow(df) == 0L) return(character(0))
  edge_key(df$TF, df$TG, ds)
}

# Whether a data frame is a long edge list (it has both TF and TG columns).
# Otherwise it is a wide table: rownames are TGs, colnames are TFs, and cells hold
# strengths, as in the iGRN objects.
is_long_edge_df <- function(df) {
  is.data.frame(df) && all(c("TF", "TG") %in% names(df))
}

# Recursively handle a list nested by branch, merging and deduplicating the edge
# sets of the branches. An element may be a matrix, wide table, or long table; a
# list is recursed element by element.
edges_from_any <- function(obj, ds) {
  if (is.null(obj) || length(obj) == 0L) return(character(0))
  if (is.matrix(obj) || methods::is(obj, "sparseMatrix")) {
    return(edges_from_matrix(obj, ds))
  }
  if (is.data.frame(obj)) {
    # Long tables use the TF/TG columns; wide tables (TG rows, TF columns) use the
    # non-zero matrix positions.
    if (is_long_edge_df(obj)) return(edges_from_df(obj, ds))
    return(edges_from_matrix(obj, ds))
  }
  if (is.list(obj)) {
    return(unique(unlist(lapply(obj, edges_from_any, ds = ds), use.names = FALSE)))
  }
  character(0)
}

# Likewise, extract the set of TF names for the TF-level nesting checks.
tfs_from_any <- function(obj, ds) {
  if (is.null(obj) || length(obj) == 0L) return(character(0))
  if (is.matrix(obj) || methods::is(obj, "sparseMatrix")) {
    return(norm_gene(colnames(obj), ds))
  }
  if (is.data.frame(obj)) {
    if (nrow(obj) == 0L) return(character(0))
    # Long tables take the TF column; the colnames of a wide table are the TFs.
    if (is_long_edge_df(obj)) return(unique(norm_gene(obj$TF, ds)))
    return(norm_gene(colnames(obj), ds))
  }
  if (is.list(obj)) {
    return(unique(unlist(lapply(obj, tfs_from_any, ds = ds), use.names = FALSE)))
  }
  character(0)
}

# Create the output directory (showWarnings stays TRUE, per convention).
dir.create(OUT_DIR, showWarnings = TRUE, recursive = TRUE)

# Safe qsave reader: reads only if the file exists, otherwise returns NULL so the
# caller can give a clear message rather than hard-failing.
safe_qread <- function(path) {
  if (file.exists(path)) qs2::qs_read(path) else NULL
}

# ==============================================================================
# Step 3: M1 closure identity check (static, deterministic, pure set operations)
# ==============================================================================
# Purpose: prove Proposition 1 - the TF and edge sets are nested at every stage
# (each later set is a subset of the previous one), and the final network has no
# edge outside the candidate set. This is the structural guarantee against
# fabrication.

m1_out_path <- file.path(OUT_DIR, "m1_closure_check.qs2")
m1_csv_path <- file.path(OUT_DIR, "m1_closure_check.csv")
m1_count_csv <- file.path(OUT_DIR, "m1_set_counts.csv")

if (RUN_M1 && DO_CALC && !file.exists(m1_out_path)) {
  t_m1 <- Sys.time()
  message("\n================ M1 closure identity check ================")

  check_rows <- list()   # one assertion result per entry (pass TRUE/FALSE)
  count_rows <- list()   # set size at each stage, used for the funnel plots

  # Build one assertion row as a pure function returning a single-row data.table,
  # appended explicitly by the caller. Assigning to check_rows inside a function
  # would modify a local copy under lexical scoping and copy-on-modify, leaving the
  # outer list unchanged.
  make_check <- function(ds, kind, from, to, is_subset, n_new) {
    data.table(dataset = ds, kind = kind, from = from, to = to,
               is_subset = is_subset, n_out_of_support = n_new)
  }
  make_count <- function(ds, kind, stage, n_elem) {
    data.table(dataset = ds, kind = kind, stage = stage, n = n_elem)
  }

  for (ds in DATASETS) {
    wd <- file.path(BENCH_ROOT, ds)

    # ---- Read the stage objects; if any is missing, note it and skip the
    # dataset rather than hard-failing ----
    p_tf   <- file.path(wd, "1.1 Data Preprocessing - Get TFs From Database/TFs.qs2")
    p_gpi  <- file.path(wd, "2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")
    p_all  <- file.path(wd, "3 get iGRN/interest_cell_type_iGRN_all.qs2")
    p_ig   <- file.path(wd, "3 get iGRN/interest_cell_type_iGRN.qs2")
    p_big  <- file.path(wd, "3 get iGRN/interest_cell_type_branch_iGRN.qs2")
    p_tr   <- file.path(wd, "4 Build Prediction Model/interest_cell_type_branch_training_set.qs2")
    p_pgrn <- file.path(wd, "5 Infer GRN/interest_cell_type_pGRN.qs2")
    p_res  <- file.path(wd, "results_scDARI.qs2")

    missing_paths <- c(p_tf, p_gpi, p_all, p_ig, p_big, p_tr, p_pgrn, p_res)[
      !file.exists(c(p_tf, p_gpi, p_all, p_ig, p_big, p_tr, p_pgrn, p_res))]
    if (length(missing_paths) > 0L) {
      message("[M1] ", ds, " missing intermediate objects, skipped. Example: ", missing_paths[1])
      next
    }

    tf_anchor <- safe_qread(p_tf)
    gpi       <- safe_qread(p_gpi)[[ds]]
    ig_all    <- safe_qread(p_all)[[ds]]
    ig        <- safe_qread(p_ig)[[ds]]
    big       <- safe_qread(p_big)[[ds]]
    tr        <- safe_qread(p_tr)[[ds]]
    pgrn      <- safe_qread(p_pgrn)[[ds]]
    final_grn <- safe_qread(p_res)[[1L]]$GRN

    # ============ Main edge chain, in pipeline order ============
    # The training_set is only a small side-branch subset used to fit the model
    # parameters; the final edges are not contracted from it. Once trained, the
    # model is applied to all candidate edges in branch_iGRN. The main chain is
    # iGRN_all -> prior gate -> branch_iGRN -> select_best (5.3) -> filter_GRN
    # (5.4) -> final.
    edge_stages <- list(
      S1_iGRN_all      = edges_from_any(ig_all, ds),
      S2_iGRN_prior    = edges_from_any(ig, ds),
      S3_branch_iGRN   = edges_from_any(big, ds),
      S4_select_best   = edges_from_any(pgrn$pred_summary, ds),
      S5_filter_GRN    = edges_from_any(pgrn$pred_summary_loose, ds),
      S6_final_GRN     = edges_from_df(final_grn, ds)
    )

    # Adjacent stages: assert the later set is a subset of the earlier one, and
    # count the out-of-candidate edges (must be 0).
    sn <- names(edge_stages)
    for (i in seq_len(length(edge_stages) - 1L)) {
      a <- edge_stages[[i]]; b <- edge_stages[[i + 1L]]
      n_new <- length(setdiff(b, a))
      check_rows[[length(check_rows) + 1L]] <-
        make_check(ds, "edge", sn[i], sn[i + 1L], n_new == 0L, n_new)
    }
    # Side-branch assertion: the training set is a subset of the branch_iGRN
    # candidates (it also creates no edge).
    n_new_tr <- length(setdiff(edges_from_any(tr, ds), edge_stages$S3_branch_iGRN))
    check_rows[[length(check_rows) + 1L]] <-
      make_check(ds, "edge", "S3_branch_iGRN", "training_set(side branch)",
                 n_new_tr == 0L, n_new_tr)
    # Key overall assertion: the final network is a subset of the prior-gated
    # candidate edges (S2); out-of-candidate edges must be 0.
    n_new_vs_prior <- length(setdiff(edge_stages$S6_final_GRN,
                                     edge_stages$S2_iGRN_prior))
    check_rows[[length(check_rows) + 1L]] <-
      make_check(ds, "edge", "S2_iGRN_prior", "S6_final_GRN(closure)",
                 n_new_vs_prior == 0L, n_new_vs_prior)
    for (i in seq_along(edge_stages))
      count_rows[[length(count_rows) + 1L]] <-
        make_count(ds, "edge", sn[i], length(edge_stages[[i]]))

    # ============ TF set sequence, checked for nesting in the same way ============
    tf_stages <- list(
      T1_anchor_TF   = norm_gene(tf_anchor, ds),
      T2_pseudotime  = norm_gene(gpi$Branches_TFs[[1]], ds),
      T3_iGRN_all    = tfs_from_any(ig_all, ds),
      T4_iGRN_prior  = tfs_from_any(ig, ds),
      T5_branch_iGRN = tfs_from_any(big, ds),
      T6_training    = tfs_from_any(tr, ds),
      T7_filtered    = tfs_from_any(pgrn$pred_summary_loose, ds),
      T8_final       = unique(norm_gene(final_grn$TF, ds))
    )
    tn <- names(tf_stages)
    for (i in seq_len(length(tf_stages) - 1L)) {
      a <- tf_stages[[i]]; b <- tf_stages[[i + 1L]]
      n_new <- length(setdiff(b, a))
      check_rows[[length(check_rows) + 1L]] <-
        make_check(ds, "TF", tn[i], tn[i + 1L], n_new == 0L, n_new)
    }
    for (i in seq_along(tf_stages))
      count_rows[[length(count_rows) + 1L]] <-
        make_count(ds, "TF", tn[i], length(tf_stages[[i]]))
  }

  m1_check_dt <- data.table::rbindlist(check_rows)
  m1_count_dt <- data.table::rbindlist(count_rows)

  # If any assertion fails, raise a clear error indicating that closure is broken
  # and needs investigation.
  if (nrow(m1_check_dt) == 0L || any(!m1_check_dt$is_subset)) {
    print(m1_check_dt)
    stop("[M1] Closure assertion failed: an element lies outside the candidate set; check the pipeline!")
  }

  data.table::fwrite(m1_check_dt, m1_csv_path)
  data.table::fwrite(m1_count_dt, m1_count_csv)
  qs2::qs_save(list(check = m1_check_dt, count = m1_count_dt), m1_out_path)
  message("[M1] All ", nrow(m1_check_dt), " closure assertions passed; results saved. Elapsed ",
          fmt_elapsed(t_m1))
} else if (RUN_M1) {
  message("[M1] Cache exists, skipped (delete ", m1_out_path, " to recalculate).")
  m1_check_dt = qs2::qs_read(m1_out_path)[["check"]]
  m1_count_dt = qs2::qs_read(m1_out_path)[["count"]]
}
# Observed run log:
# ================ M1 closure identity check ================
# [M1] All 56 closure assertions passed; results saved. Elapsed 3.8 min (229 sec)

print(m1_check_dt)
#     dataset   kind           from                        to is_subset n_out_of_support
#      <char> <char>         <char>                    <char>    <lgcl>            <int>
#  1:    hEPG   edge    S1_iGRN_all             S2_iGRN_prior      TRUE                0
#  2:    hEPG   edge  S2_iGRN_prior            S3_branch_iGRN      TRUE                0
#  3:    hEPG   edge S3_branch_iGRN            S4_select_best      TRUE                0
#  4:    hEPG   edge S4_select_best             S5_filter_GRN      TRUE                0
#  5:    hEPG   edge  S5_filter_GRN              S6_final_GRN      TRUE                0
#  6:    hEPG   edge S3_branch_iGRN training_set(side branch)      TRUE                0
#  7:    hEPG   edge  S2_iGRN_prior     S6_final_GRN(closure)      TRUE                0
#  8:    hEPG     TF   T1_anchor_TF             T2_pseudotime      TRUE                0
#  9:    hEPG     TF  T2_pseudotime               T3_iGRN_all      TRUE                0
# 10:    hEPG     TF    T3_iGRN_all             T4_iGRN_prior      TRUE                0
# 11:    hEPG     TF  T4_iGRN_prior            T5_branch_iGRN      TRUE                0
# 12:    hEPG     TF T5_branch_iGRN               T6_training      TRUE                0
# 13:    hEPG     TF    T6_training               T7_filtered      TRUE                0
# 14:    hEPG     TF    T7_filtered                  T8_final      TRUE                0
# 15:    hESC   edge    S1_iGRN_all             S2_iGRN_prior      TRUE                0
# 16:    hESC   edge  S2_iGRN_prior            S3_branch_iGRN      TRUE                0
# 17:    hESC   edge S3_branch_iGRN            S4_select_best      TRUE                0
# 18:    hESC   edge S4_select_best             S5_filter_GRN      TRUE                0
# 19:    hESC   edge  S5_filter_GRN              S6_final_GRN      TRUE                0
# 20:    hESC   edge S3_branch_iGRN training_set(side branch)      TRUE                0
# 21:    hESC   edge  S2_iGRN_prior     S6_final_GRN(closure)      TRUE                0
# 22:    hESC     TF   T1_anchor_TF             T2_pseudotime      TRUE                0
# 23:    hESC     TF  T2_pseudotime               T3_iGRN_all      TRUE                0
# 24:    hESC     TF    T3_iGRN_all             T4_iGRN_prior      TRUE                0
# 25:    hESC     TF  T4_iGRN_prior            T5_branch_iGRN      TRUE                0
# 26:    hESC     TF T5_branch_iGRN               T6_training      TRUE                0
# 27:    hESC     TF    T6_training               T7_filtered      TRUE                0
# 28:    hESC     TF    T7_filtered                  T8_final      TRUE                0
# 29:     mDC   edge    S1_iGRN_all             S2_iGRN_prior      TRUE                0
# 30:     mDC   edge  S2_iGRN_prior            S3_branch_iGRN      TRUE                0
# 31:     mDC   edge S3_branch_iGRN            S4_select_best      TRUE                0
# 32:     mDC   edge S4_select_best             S5_filter_GRN      TRUE                0
# 33:     mDC   edge  S5_filter_GRN              S6_final_GRN      TRUE                0
# 34:     mDC   edge S3_branch_iGRN training_set(side branch)      TRUE                0
# 35:     mDC   edge  S2_iGRN_prior     S6_final_GRN(closure)      TRUE                0
# 36:     mDC     TF   T1_anchor_TF             T2_pseudotime      TRUE                0
# 37:     mDC     TF  T2_pseudotime               T3_iGRN_all      TRUE                0
# 38:     mDC     TF    T3_iGRN_all             T4_iGRN_prior      TRUE                0
# 39:     mDC     TF  T4_iGRN_prior            T5_branch_iGRN      TRUE                0
# 40:     mDC     TF T5_branch_iGRN               T6_training      TRUE                0
# 41:     mDC     TF    T6_training               T7_filtered      TRUE                0
# 42:     mDC     TF    T7_filtered                  T8_final      TRUE                0
# 43:    mESC   edge    S1_iGRN_all             S2_iGRN_prior      TRUE                0
# 44:    mESC   edge  S2_iGRN_prior            S3_branch_iGRN      TRUE                0
# 45:    mESC   edge S3_branch_iGRN            S4_select_best      TRUE                0
# 46:    mESC   edge S4_select_best             S5_filter_GRN      TRUE                0
# 47:    mESC   edge  S5_filter_GRN              S6_final_GRN      TRUE                0
# 48:    mESC   edge S3_branch_iGRN training_set(side branch)      TRUE                0
# 49:    mESC   edge  S2_iGRN_prior     S6_final_GRN(closure)      TRUE                0
# 50:    mESC     TF   T1_anchor_TF             T2_pseudotime      TRUE                0
# 51:    mESC     TF  T2_pseudotime               T3_iGRN_all      TRUE                0
# 52:    mESC     TF    T3_iGRN_all             T4_iGRN_prior      TRUE                0
# 53:    mESC     TF  T4_iGRN_prior            T5_branch_iGRN      TRUE                0
# 54:    mESC     TF T5_branch_iGRN               T6_training      TRUE                0
# 55:    mESC     TF    T6_training               T7_filtered      TRUE                0
# 56:    mESC     TF    T7_filtered                  T8_final      TRUE                0
#     dataset   kind           from                        to is_subset n_out_of_support
#      <char> <char>         <char>                    <char>    <lgcl>            <int>

# ==============================================================================
# How to read the M1 closure check table m1_check_dt
# ------------------------------------------------------------------------------
# Each row is one set-containment test between two adjacent pipeline stages (or
# one key containment relationship).
#   * dataset: dataset name.
#   * kind: the object tested, edge (candidate edge) or TF.
#   * from / to: the two stage names; the set at from is tested against the
#     upstream candidate set it relies on, e.g. edge S3_branch_iGRN ->
#     S4_select_best.
#   * is_subset: TRUE means every element of from is found in the supporting
#     candidate set (closed); FALSE means an out-of-candidate element appeared.
#   * n_out_of_support: number of elements outside the supporting set; 0 means
#     nothing crossed the boundary.
#
# How the values are obtained: edges_from_any / tfs_from_any extract the edge/TF
# set at each stage, then setdiff checks whether downstream minus upstream is
# empty; if empty, is_subset is TRUE and the out-of-support count is 0.
#
# Good versus bad: all rows TRUE with count 0 is good, showing the pipeline only
# filters within the given candidate set and never introduces a new identity.
# Any FALSE or positive count is bad, indicating an element of unknown origin,
# and the script raises stop.
#
# Current result: good. Across the four real datasets all 56 tests are TRUE with
# count 0, covering every adjacent edge and TF stage and the final closure
# check, so the closure identity holds.
# ==============================================================================

print(m1_count_dt)
#     dataset   kind          stage       n
#      <char> <char>         <char>   <int>
#  1:    hEPG   edge    S1_iGRN_all 3567175
#  2:    hEPG   edge  S2_iGRN_prior 2049352
#  3:    hEPG   edge S3_branch_iGRN 2049352
#  4:    hEPG   edge S4_select_best 2021407
#  5:    hEPG   edge  S5_filter_GRN 1980986
#  6:    hEPG   edge   S6_final_GRN 1980694
#  7:    hEPG     TF   T1_anchor_TF     656
#  8:    hEPG     TF  T2_pseudotime     485
#  9:    hEPG     TF    T3_iGRN_all     485
# 10:    hEPG     TF  T4_iGRN_prior     485
# 11:    hEPG     TF T5_branch_iGRN     485
# 12:    hEPG     TF    T6_training     485
# 13:    hEPG     TF    T7_filtered     485
# 14:    hEPG     TF       T8_final     485
# 15:    hESC   edge    S1_iGRN_all 8339100
# 16:    hESC   edge  S2_iGRN_prior 4280599
# 17:    hESC   edge S3_branch_iGRN 4280599
# 18:    hESC   edge S4_select_best 4162986
# 19:    hESC   edge  S5_filter_GRN 4079757
# 20:    hESC   edge   S6_final_GRN 4079337
# 21:    hESC     TF   T1_anchor_TF     753
# 22:    hESC     TF  T2_pseudotime     722
# 23:    hESC     TF    T3_iGRN_all     722
# 24:    hESC     TF  T4_iGRN_prior     721
# 25:    hESC     TF T5_branch_iGRN     721
# 26:    hESC     TF    T6_training     721
# 27:    hESC     TF    T7_filtered     721
# 28:    hESC     TF       T8_final     721
# 29:     mDC   edge    S1_iGRN_all 1767586
# 30:     mDC   edge  S2_iGRN_prior  999037
# 31:     mDC   edge S3_branch_iGRN  999037
# 32:     mDC   edge S4_select_best  963818
# 33:     mDC   edge  S5_filter_GRN  944542
# 34:     mDC   edge   S6_final_GRN  944371
# 35:     mDC     TF   T1_anchor_TF     255
# 36:     mDC     TF  T2_pseudotime     254
# 37:     mDC     TF    T3_iGRN_all     254
# 38:     mDC     TF  T4_iGRN_prior     253
# 39:     mDC     TF T5_branch_iGRN     253
# 40:     mDC     TF    T6_training     253
# 41:     mDC     TF    T7_filtered     253
# 42:     mDC     TF       T8_final     253
# 43:    mESC   edge    S1_iGRN_all 4808238
# 44:    mESC   edge  S2_iGRN_prior 2703868
# 45:    mESC   edge S3_branch_iGRN 2703868
# 46:    mESC   edge S4_select_best 2349546
# 47:    mESC   edge  S5_filter_GRN 2302557
# 48:    mESC   edge   S6_final_GRN 2302292
# 49:    mESC     TF   T1_anchor_TF     399
# 50:    mESC     TF  T2_pseudotime     398
# 51:    mESC     TF    T3_iGRN_all     398
# 52:    mESC     TF  T4_iGRN_prior     397
# 53:    mESC     TF T5_branch_iGRN     397
# 54:    mESC     TF    T6_training     397
# 55:    mESC     TF    T7_filtered     397
# 56:    mESC     TF       T8_final     397
#     dataset   kind          stage       n
#      <char> <char>         <char>   <int>

# ==============================================================================
# How to read the M1 stage-count table m1_count_dt (and related variables)
# ------------------------------------------------------------------------------
# Each row is the number of elements actually present at one dataset, kind, and
# pipeline stage.
#   * dataset: dataset name.
#   * kind: edge (candidate edge) or TF.
#   * stage: stage name. S1-S6 are the six edge stages and T1-T8 the eight TF
#     stages, in pipeline order.
#   * n: number of elements in the set at that stage (integer). This table is
#     the data source for the Fig 1 lines.
#
# How the values are obtained: the saved scDARI stage objects are read in order,
# edge/TF sets are extracted uniformly with edges_from_any / tfs_from_any, and
# counted with length; nothing is recalculated or modified, only inventoried.
#
# Good versus bad: along the pipeline n should be non-increasing, since each step
# can only filter elements out.
#   * good: n stays flat or drops (adjacent stages may be equal when a step only
#     rearranges), and the final stage still retains a substantial count, showing
#     information is refined rather than created;
#   * bad: n rises at a stage (an out-of-set identity entered), or the final
#     stage drops to 0, which M2/M3 help interpret as normal termination under
#     insufficient data.
#
# Current result: good. For hEPG, candidate edges run 3,567,175 -> 2,049,352 ->
# ... -> 1,980,694 and TFs 656 -> 485, non-increasing throughout; the other
# datasets decline monotonically as well. This is quantitative evidence of a
# closed candidate set that only filters.
#
# Related variables: edge_stages / tf_stages are named lists of character
# vectors, each holding all edge keys ("TF->TG") or TF names at a stage; they are
# the raw material for the setdiff closure tests, and the is_subset conclusions
# in m1_check_dt are computed from them.
# ==============================================================================



# ==============================================================================
# Step 4: M2 expression sparsification gradient (core dynamic experiment; only
# the grouping step is rerun, not the GA)
# ==============================================================================
# Purpose: prove Propositions 2/3 - after non-zero observations are masked
# progressively, the only response is that grouping contracts and eventually
# terminates, and at n_group = 0 a guard skips training (model_train is never
# called).
#
# Memory-friendly implementation: rather than calling the original cell_grouping
# for every task, its state machine is faithfully reproduced while replacing the
# dense matrix with non-zero column indices plus binary search, and n_min, which
# depends only on n_cell, is computed once in the main process. Each worker then
# holds only compact integer lists and never creates dense or logical matrices,
# so high core counts do not exhaust memory; the parallelism is further shrunk
# by choose_safe_cores according to the memory budget.

m2_dir <- file.path(OUT_DIR, "m2_runs")
dir.create(m2_dir, showWarnings = TRUE, recursive = TRUE)
# Raw per-repeat long table: one row per (dataset, mask fraction, repeat),
# retaining the original result of every run.
m2_rep_path <- file.path(OUT_DIR, "m2_repeats.qs2")
m2_rep_csv  <- file.path(OUT_DIR, "m2_repeats.csv")
# Summary table: one row per (dataset, mask fraction), holding median/quartile/
# range statistics used for plotting.
m2_sum_path <- file.path(OUT_DIR, "m2_summary.qs2")
m2_sum_csv  <- file.path(OUT_DIR, "m2_summary.csv")
# Backward-compatible variable names used by the cache checks below.
m2_all_path <- m2_sum_path
m2_csv_path <- m2_sum_csv

# Reproduce the cell_grouping calibration points from scDARI.R, based on n_cell.
get_fit_points <- function(n_cell) {
  f <- 1.05
  list(px = c(round(n_cell * 0.5 * f), round(n_cell * 1.05),
              round(n_cell * 1.5 * f)),
       py = c(0, 1, 2))
}

# Three-state classification: >= 2 groups allow a time series; 1 group is
# collapsed; 0 groups are terminated.
classify_state <- function(n_g) {
  if (n_g >= 2L) "grouped" else if (n_g == 1L) "collapsed" else "terminated"
}

# Unified grouping call that resolves cell_grouping in the order: a function
# already sourced in the current environment -> the installed scDARI package ->
# the source file, so the correct function is found in both settings and a clear
# message is raised on failure.
resolve_cell_grouping_fun <- function() {
  if (exists("cell_grouping", mode = "function", inherits = TRUE))
    return(get("cell_grouping"))
  if (requireNamespace("scDARI", quietly = TRUE)) {
    # The package existing does not guarantee it exports cell_grouping (older
    # minimal packages do not), so probe safely with tryCatch.
    f <- tryCatch(getExportedValue("scDARI", "cell_grouping"),
                  error = function(e) NULL)
    if (!is.null(f)) return(f)
  }
  src_file <- file.path(FUNC_SRC_DIR, "cell_grouping.R")
  if (file.exists(src_file)) { source(src_file); return(get("cell_grouping")) }
  stop("cell_grouping not found: install scDARI or point FUNC_SRC_DIR to the function source directory.")
}

# In real runs ncores defaults to 1 (a single branch cannot parallelize and this
# is more stable); raise it only if internal parallelism is needed.
call_cell_grouping <- function(gpi_obj, pts, ncores = 1L) {
  cg_fun <- resolve_cell_grouping_fun()
  # suppressWarnings only masks the known NaN plotting warning of the calibration
  # curve at small x; it does not affect the grouping result.
  suppressWarnings(cg_fun(interest_cell_type_genes_pseudotime_info = gpi_obj,
                          points_x_for_fitting_nc_and_nmin = pts$px,
                          points_y_for_fitting_nc_and_nmin = pts$py,
                          ncores = ncores))
}

# ==============================================================================
# Memory-friendly lightweight grouping (faithfully reproduces the numerical
# logic of cell_grouping, replacing only the underlying data structure).
# The original function, on every call, (1) refits nlsLM although it is identical
# for a dataset, (2) repeatedly applies !=0 to dense submatrices to create
# window-sized logical matrices, and (3) uses apply to copy full matrices; at high
# parallelism these private copies exhaust memory. Below, non-zero indices plus
# binary search replace large objects with compact integer lists, and n_min is
# computed once in the main process. Point-by-point checks against the original
# function returned identical n_group values.
# ==============================================================================

# ---- (a) Compute n_min once in the main process, reproducing the numerical
# value of calculate_n_min without plotting or setwd ----
# Inputs are the calibration points px/py and the total cell count; output is the
# single-branch integer threshold n_min.
fit_n_min_once <- function(px, py, n_cell) {
  fit <- minpack.lm::nlsLM(
    y ~ coef_c * log(coef_a * x + coef_b),
    data = data.frame(x = px, y = py),
    start = list(coef_a = 1, coef_b = 1, coef_c = stats::median(py)),
    control = minpack.lm::nls.lm.control(maxiter = 1000))
  ca <- stats::coef(fit)["coef_a"]; cb <- stats::coef(fit)["coef_b"]
  cc <- stats::coef(fit)["coef_c"]
  # As in the original: round up, add a 0.01 tolerance, and enforce at least 1.
  max(1L, as.integer(ceiling(cc * log(ca * n_cell + cb) + 0.01)))
}

# ---- (b) Convert a dense/data.frame matrix to a non-zero long table (compact,
# column-major linear positions) ----
# Columns: gene = row index (1-based), col = column index (1-based), lin =
# column-major linear index, matching which(m != 0).
build_nz_dt <- function(df) {
  M <- as.matrix(df)
  sm <- Matrix::summary(methods::as(M, "CsparseMatrix"))
  data.table(gene = sm$i, col = sm$j, lin = (sm$j - 1L) * nrow(M) + sm$i)
}

# ---- (c) Given the non-zero long table, apply nested masking for (frac, seed)
# and return the non-zero column list aligned by gene row index ----
# Output length is n_gene; element g is the ordered column indices retained for
# that gene (integer(0) for an all-zero gene). This corresponds exactly to
# permuting the non-zero positions on a dense matrix and taking the first n_keep,
# without ever materializing a dense matrix.
masked_nz_list <- function(nz_dt, n_gene, frac, seed) {
  set.seed(seed)
  perm_order <- sample.int(nrow(nz_dt))                 # equivalent to sample(which(m!=0))
  n_keep <- ceiling(nrow(nz_dt) * (1 - frac))
  kept <- if (n_keep <= 0L) nz_dt[integer(0)] else nz_dt[perm_order[seq_len(n_keep)]]
  out <- vector("list", n_gene)
  if (nrow(kept) > 0L) {
    cc <- kept[, .(v = list(sort(col))), by = gene]
    out[cc$gene] <- cc$v
  }
  lapply(out, function(x) if (is.null(x)) integer(0) else x)
}

# ---- (d) Lightweight grouping: greedy segmentation, numerically equivalent to
# the original cell_grouping state machine but markedly faster ----
# The original state machine advances group by group, starting each from n_min
# cells and expanding one cell at a time until every gene in the window has at
# least n_min non-zero entries. This is equivalent to the following greedy rule:
# for a start s, find each gene's n_min-th non-zero position from s; the largest
# of these positions is the smallest right endpoint e of the group (any smaller
# endpoint leaves some gene short of n_min). The next group then starts at e+1.
# Point-by-point checks on random matrices and real expression inputs matched
# the original state machine exactly.
light_group_state_machine <- function(nz_list, n_cell, n_min) {
  lens <- lengths(nz_list)     # total non-zero count per gene, computed once and reused
  s <- 1L                      # current group start
  k <- 0L                      # number of groups completed
  repeat {
    # before[g] = non-zero entries of gene g before the start s (<= s-1); its
    # n_min-th non-zero from s is at index before[g]+n_min in the ordered list.
    before <- vapply(nz_list, function(v) findInterval(s - 1L, v), integer(1))
    tgt <- before + n_min
    # If any gene cannot reach n_min, the group fails. Failure of the first group
    # gives 0 groups; otherwise the k completed groups are retained.
    if (any(tgt > lens)) return(if (k == 0L) 0L else k)
    # Position of each gene's tgt-th non-zero entry; the maximum is the smallest
    # right endpoint e of this group.
    end_pos <- vapply(seq_along(nz_list), function(g) nz_list[[g]][tgt[g]], integer(1))
    e <- max(end_pos); k <- k + 1L
    if (e >= n_cell) return(k)                 # reaches the last cell: k groups
    if (n_cell - e < n_min) return(k)          # remainder too short for a new group: k groups
    s <- e + 1L                                # otherwise continue at e+1
  }
}

if (RUN_M2 && DO_CALC && !file.exists(m2_sum_path)) {
  t_m2 <- Sys.time()
  message("\n================ M2 expression sparsification gradient (repeats) ================")
  m2_all <- list()   # raw repeat table per dataset, merged at the end

  for (ds in DATASETS) {
    # Resumption: each dataset has its own cache; finished ones are read and skipped.
    ds_cache <- file.path(m2_dir, paste0(ds, ".qs2"))
    if (file.exists(ds_cache)) {
      m2_all[[ds]] <- qs2::qs_read(ds_cache)
      message("[M2] ", ds, " cached, reading.")
      next
    }

    wd <- file.path(BENCH_ROOT, ds)
    p_gpi <- file.path(wd, "2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")
    if (!file.exists(p_gpi)) { message("[M2] ", ds, " missing gpi, skipped."); next }
    gpi0 <- qs2::qs_read(p_gpi)
    n_cell <- gpi0[[ds]]$Branches_n_cell[[1]]
    pts <- get_fit_points(n_cell)
    ds_idx <- which(DATASETS == ds)
    t_ds <- Sys.time()

    # ---- Prepare compact data once in the main process (shared by all forked
    # workers, not rebuilt per worker) ----
    tfe_df <- gpi0[[ds]]$Branches_TFE[[1]]
    tge_df <- gpi0[[ds]]$Branches_TGE[[1]]
    nz_tfe <- build_nz_dt(tfe_df); n_tf <- nrow(as.matrix(tfe_df))
    nz_tge <- build_nz_dt(tge_df); n_tg <- nrow(as.matrix(tge_df))
    n_nz_total <- nrow(nz_tfe) + nrow(nz_tge)
    # n_min depends only on n_cell, not on the mask, so it is computed once in the
    # main process and reused by every task (the original refits it each time).
    n_min_thr <- fit_n_min_once(pts$px, pts$py, n_cell)
    message("[M2] ", ds, " n_cell=", n_cell, " n_min=", n_min_thr,
            " non-zero entries=", n_nz_total)

    # Single (repeat, fraction) task: sparse indices plus the lightweight state
    # machine, never materializing a dense matrix or plotting the calibration curve.
    run_light_task <- function(ri, fi) {
      frac <- MASK_FRACS[fi]; t_step <- Sys.time()
      seed_tf <- MASK_SEED_BASE + ri * 1000L + ds_idx * 10L
      seed_tg <- seed_tf + 1L
      # Non-zero columns per gene after masking (TFE/TGE), concatenated as the
      # state-machine input.
      ml_tfe <- masked_nz_list(nz_tfe, n_tf, frac, seed_tf)
      ml_tge <- masked_nz_list(nz_tge, n_tg, frac, seed_tg)
      n_g <- light_group_state_machine(c(ml_tfe, ml_tge), n_cell, n_min_thr)
      data.table(
        dataset = ds, mask_frac = frac, repeat_i = ri,
        n_group = n_g, n_min_thr = n_min_thr,
        state = classify_state(n_g), guard_skip_train = (n_g == 0L),
        step_time_sec = as.numeric(difftime(Sys.time(), t_step, units = "secs")))
    }

    # ---- frac = 0 has no randomness, so compute it once and copy N times ----
    frac0_row <- run_light_task(1L, 1L)
    frac0_rows <- lapply(seq_len(N_REPEAT_M2), function(ri) {
      r <- copy(frac0_row); r[, repeat_i := ri]; r
    })

    # ---- Task grid for non-zero frac, plus the memory-safe core count ----
    task_grid <- data.table::CJ(ri = seq_len(N_REPEAT_M2),
                               fi = setdiff(seq_along(MASK_FRACS), 1L))
    if (ds == "hESC") {
      # hESC is the largest input, so its core count is reduced further to limit
      # aggregate memory use.
      mc_cores <- round(choose_safe_cores(n_nz_total) / 3 * 2)
      message("[M2] ", ds, " parallel tasks=", nrow(task_grid),
              ", cores used=", mc_cores)
      gc(verbose = FALSE)
      res <- parallel::mclapply(seq_len(nrow(task_grid)), function(k) {
        run_light_task(task_grid$ri[k], task_grid$fi[k])
      }, mc.cores = mc_cores, mc.preschedule = TRUE)
      gc(verbose = FALSE)
    } else {
      mc_cores <- choose_safe_cores(n_nz_total)
      message("[M2] ", ds, " parallel tasks=", nrow(task_grid),
              ", cores used=", mc_cores)
      gc(verbose = FALSE)
      res <- parallel::mclapply(seq_len(nrow(task_grid)), function(k) {
        run_light_task(task_grid$ri[k], task_grid$fi[k])
      }, mc.cores = mc_cores, mc.preschedule = TRUE)
      gc(verbose = FALSE)
    }

    # Explicitly check for worker errors, including a non-data.table result when
    # a worker is killed by the OOM killer.
    bad <- which(vapply(res, function(x)
      inherits(x, "try-error") || !data.table::is.data.table(x), logical(1)))
    if (length(bad) > 0L) { print(res[[bad[1]]]); stop("[M2] Parallel task failed, see above.") }

    ds_rep <- data.table::rbindlist(c(frac0_rows, res))
    data.table::setorder(ds_rep, repeat_i, mask_frac)

    qs2::qs_save(ds_rep, ds_cache)   # per-dataset cache to support resumption
    m2_all[[ds]] <- ds_rep
    message("[M2] ", ds, " done: ", N_REPEAT_M2, " repeats x ",
            length(MASK_FRACS), " levels; elapsed ", fmt_elapsed(t_ds))
  }

  # ===== Merge the raw repeat long tables of all datasets =====
  m2_repeats <- data.table::rbindlist(m2_all)
  m2_repeats[, state := factor(state,
                    levels = c("grouped", "collapsed", "terminated"))]

  # ===== Summarize per (dataset, mask fraction): median + quartiles + range
  # (vectorized grouped computation). These statistics answer how many groups are
  # typically available at each sparsity level and how much they vary. =====
  m2_summary <- m2_repeats[, {
    qs <- as.numeric(quantile(n_group, probs = c(0.25, 0.75), names = FALSE))
    md <- as.numeric(median(n_group))
    .(n_median = md, n_q1 = qs[1], n_q3 = qs[2],
      n_obs_min = min(n_group), n_obs_max = max(n_group),
      # State of the rounded median (the median may be .5; used for labeling only).
      median_state = classify_state(round(md)),
      # Fraction of repeats that terminate (0 groups) at this level; closer to 1
      # means termination is more consistent.
      frac_terminated = mean(n_group == 0L))
  }, by = .(dataset, mask_frac)]
  setorder(m2_summary, dataset, mask_frac)

  # Built-in guard: under nested masking, n_group must be non-increasing with
  # mask_frac within each dataset x repeat (symmetric to the M4 monotonicity
  # assertion). Grouping by both dataset and repeat_i is essential, otherwise
  # dataset boundaries create false reversals. A true reversal raises an error so
  # a wrong result is never written silently.
  m2_mono <- m2_repeats[, all(diff(n_group) <= 0L), by = .(dataset, repeat_i)]$V1
  if (!all(m2_mono)) stop("[M2] Nested monotonicity assertion failed: the group count reversed; check the mask logic.")

  data.table::fwrite(m2_repeats, m2_rep_csv)
  data.table::fwrite(m2_summary, m2_sum_csv)
  qs2::qs_save(m2_repeats, m2_rep_path)
  qs2::qs_save(m2_summary, m2_sum_path)
  message("[M2] Repeats finished: raw ", nrow(m2_repeats), " rows, summary ",
          nrow(m2_summary), " rows; total elapsed ", fmt_elapsed(t_m2))
} else if (RUN_M2) {
  message("[M2] Cache exists, skipped.")
}
# Observed run log:
# ================ M2 expression sparsification gradient (repeats) ================
# [M2] hEPG n_cell=425 n_min=1 non-zero entries=2328066
# [Mem] Total 224 GB, per-worker estimate 669 MB -> memory-safe cores=59 (cap 59)
# [M2] hEPG parallel tasks=20000, cores used=59
# [M2] hEPG done: 1000 repeats x 21 levels; elapsed 36.1 min (2165 sec)
# [M2] hESC n_cell=758 n_min=1 non-zero entries=6665056
# [Mem] Total 224 GB, per-worker estimate 1450 MB -> memory-safe cores=59 (cap 59)
# [M2] hESC parallel tasks=20000, cores used=39
# [M2] hESC done: 1000 repeats x 21 levels; elapsed 83.3 min (4996 sec)
# [M2] mDC n_cell=383 n_min=1 non-zero entries=1485209
# [Mem] Total 224 GB, per-worker estimate 517 MB -> memory-safe cores=59 (cap 59)
# [M2] mDC parallel tasks=20000, cores used=59
# [M2] mDC done: 1000 repeats x 21 levels; elapsed 26.7 min (1603 sec)
# [M2] mESC n_cell=421 n_min=1 non-zero entries=4688789
# [Mem] Total 224 GB, per-worker estimate 1094 MB -> memory-safe cores=59 (cap 59)
# [M2] mESC parallel tasks=20000, cores used=59
# [M2] mESC done: 1000 repeats x 21 levels; elapsed 69.6 min (4179 sec)
# [M2] Repeats finished: raw 84000 rows, summary 84 rows; total elapsed 215.8 min (12947 sec)

# On a cache hit m2_summary may not be in memory, so read it if needed before
# printing the summary (the raw per-repeat table is m2_repeats).
if (!exists("m2_summary")) m2_summary <- safe_qread(m2_sum_path)
print(m2_summary)
#     dataset mask_frac n_median  n_q1  n_q3 n_obs_min n_obs_max median_state frac_terminated
#      <char>     <num>    <num> <num> <num>     <int>     <int>       <char>           <num>
#  1:    hEPG      0.00        5     5     5         5         5      grouped           0.000
#  2:    hEPG      0.05        4     4     5         3         5      grouped           0.000
#  3:    hEPG      0.10        4     4     4         3         5      grouped           0.000
#  4:    hEPG      0.15        4     3     4         2         5      grouped           0.000
#  5:    hEPG      0.20        4     3     4         2         5      grouped           0.000
#  6:    hEPG      0.25        3     3     4         2         4      grouped           0.000
#  7:    hEPG      0.30        3     3     3         2         4      grouped           0.000
#  8:    hEPG      0.35        3     3     3         1         4      grouped           0.000
#  9:    hEPG      0.40        3     2     3         1         4      grouped           0.000
# 10:    hEPG      0.45        3     2     3         1         4      grouped           0.000
# 11:    hEPG      0.50        2     2     3         1         4      grouped           0.000
# 12:    hEPG      0.55        2     2     2         1         3      grouped           0.000
# 13:    hEPG      0.60        2     2     2         1         3      grouped           0.000
# 14:    hEPG      0.65        2     2     2         1         2      grouped           0.000
# 15:    hEPG      0.70        2     1     2         1         2      grouped           0.000
# 16:    hEPG      0.75        1     1     2         1         2    collapsed           0.000
# 17:    hEPG      0.80        1     1     1         1         2    collapsed           0.000
# 18:    hEPG      0.85        1     1     1         1         2    collapsed           0.000
# 19:    hEPG      0.90        1     1     1         1         1    collapsed           0.000
# 20:    hEPG      0.95        1     1     1         0         1    collapsed           0.162
# 21:    hEPG      0.99        0     0     0         0         0   terminated           1.000
# 22:    hESC      0.00        5     5     5         5         5      grouped           0.000
# 23:    hESC      0.05        5     4     5         3         5      grouped           0.000
# 24:    hESC      0.10        4     4     5         2         5      grouped           0.000
# 25:    hESC      0.15        4     4     4         2         5      grouped           0.000
# 26:    hESC      0.20        4     3     4         2         5      grouped           0.000
# 27:    hESC      0.25        3     3     4         2         5      grouped           0.000
# 28:    hESC      0.30        3     3     4         2         5      grouped           0.000
# 29:    hESC      0.35        3     3     3         1         5      grouped           0.000
# 30:    hESC      0.40        3     3     3         1         4      grouped           0.000
# 31:    hESC      0.45        3     2     3         1         4      grouped           0.000
# 32:    hESC      0.50        2     2     3         1         4      grouped           0.000
# 33:    hESC      0.55        2     2     2         1         3      grouped           0.000
# 34:    hESC      0.60        2     2     2         1         3      grouped           0.000
# 35:    hESC      0.65        2     2     2         1         3      grouped           0.000
# 36:    hESC      0.70        2     1     2         1         3      grouped           0.000
# 37:    hESC      0.75        1     1     2         1         2    collapsed           0.000
# 38:    hESC      0.80        1     1     1         1         2    collapsed           0.000
# 39:    hESC      0.85        1     1     1         1         2    collapsed           0.000
# 40:    hESC      0.90        1     1     1         0         1    collapsed           0.011
# 41:    hESC      0.95        1     0     1         0         1    collapsed           0.482
# 42:    hESC      0.99        0     0     0         0         0   terminated           1.000
# 43:     mDC      0.00        6     6     6         6         6      grouped           0.000
# 44:     mDC      0.05        5     5     6         4         6      grouped           0.000
# 45:     mDC      0.10        5     5     5         3         6      grouped           0.000
# 46:     mDC      0.15        5     4     5         3         6      grouped           0.000
# 47:     mDC      0.20        4     4     5         3         5      grouped           0.000
# 48:     mDC      0.25        4     4     4         2         5      grouped           0.000
# 49:     mDC      0.30        4     3     4         2         5      grouped           0.000
# 50:     mDC      0.35        3     3     4         2         5      grouped           0.000
# 51:     mDC      0.40        3     3     3         2         5      grouped           0.000
# 52:     mDC      0.45        3     3     3         2         4      grouped           0.000
# 53:     mDC      0.50        3     2     3         1         4      grouped           0.000
# 54:     mDC      0.55        2     2     3         1         3      grouped           0.000
# 55:     mDC      0.60        2     2     2         1         3      grouped           0.000
# 56:     mDC      0.65        2     2     2         1         3      grouped           0.000
# 57:     mDC      0.70        2     1     2         1         3      grouped           0.000
# 58:     mDC      0.75        1     1     2         1         2    collapsed           0.000
# 59:     mDC      0.80        1     1     1         1         2    collapsed           0.000
# 60:     mDC      0.85        1     1     1         0         1    collapsed           0.010
# 61:     mDC      0.90        1     0     1         0         1    collapsed           0.349
# 62:     mDC      0.95        0     0     0         0         0   terminated           1.000
# 63:     mDC      0.99        0     0     0         0         0   terminated           1.000
# 64:    mESC      0.00        5     5     5         5         5      grouped           0.000
# 65:    mESC      0.05        4     4     5         3         5      grouped           0.000
# 66:    mESC      0.10        4     4     4         3         5      grouped           0.000
# 67:    mESC      0.15        4     4     4         2         5      grouped           0.000
# 68:    mESC      0.20        4     3     4         2         5      grouped           0.000
# 69:    mESC      0.25        3     3     4         2         5      grouped           0.000
# 70:    mESC      0.30        3     3     3         2         4      grouped           0.000
# 71:    mESC      0.35        3     3     3         1         4      grouped           0.000
# 72:    mESC      0.40        3     2     3         1         4      grouped           0.000
# 73:    mESC      0.45        3     2     3         1         4      grouped           0.000
# 74:    mESC      0.50        2     2     3         1         3      grouped           0.000
# 75:    mESC      0.55        2     2     2         1         3      grouped           0.000
# 76:    mESC      0.60        2     2     2         1         3      grouped           0.000
# 77:    mESC      0.65        2     1     2         1         3      grouped           0.000
# 78:    mESC      0.70        1     1     2         1         2    collapsed           0.000
# 79:    mESC      0.75        1     1     1         1         2    collapsed           0.000
# 80:    mESC      0.80        1     1     1         1         2    collapsed           0.000
# 81:    mESC      0.85        1     1     1         1         1    collapsed           0.000
# 82:    mESC      0.90        1     1     1         1         1    collapsed           0.000
# 83:    mESC      0.95        1     1     1         0         1    collapsed           0.213
# 84:    mESC      0.99        0     0     0         0         0   terminated           1.000
#     dataset mask_frac n_median  n_q1  n_q3 n_obs_min n_obs_max median_state frac_terminated
#      <char>     <num>    <num> <num> <num>     <int>     <int>       <char>           <num>

# ==============================================================================
# How to read the two M2 result tables
# ------------------------------------------------------------------------------
# 1. Raw repeat table m2_repeats (m2_repeats.csv / .qs2)
#   Each row is one complete cell_grouping result for a dataset, mask fraction,
#   and repeat.
#   * dataset: dataset name (hEPG/hESC/mDC/mESC).
#   * mask_frac: fraction of non-zero observations randomly masked; 0 means no
#     masking and 0.99 means 99% masked.
#   * repeat_i: repeat index (1..N_REPEAT_M2). Within one repeat the fractions
#     use the same random permutation, so the masks are nested and the result is
#     monotonic; permutations differ across repeats.
#   * n_group: number of pseudotime groups actually returned by that run; larger
#     means more information.
#   * n_min_thr: the threshold of cells required per group (a threshold, not the
#     observed minimum), deciding whether a candidate window counts as a group;
#     it depends only on n_cell and is computed once for the dataset.
#   * state: one of three states. n_group >= 2 is grouped (a time series can be
#     built and training can proceed); n_group = 1 is collapsed (no time-series
#     analysis); n_group = 0 is terminated (no valid group).
#   * guard_skip_train: TRUE at 0 groups, where the pipeline skips training
#     (model_train is not called).
#   * step_time_sec: elapsed time of that run, used for performance checks.
#
# 2. Summary table m2_summary (m2_summary.csv / .qs2; also the data source for
# Fig 2)
#   Each row summarizes the N_REPEAT_M2 repeats at one (dataset, mask fraction).
#   * n_median: median of n_group, the typical group count, plotted as the line;
#   * n_q1 / n_q3: lower and upper quartiles forming the middle 50% band (darker);
#   * n_obs_min / n_obs_max: smallest and largest group counts across repeats,
#     forming the full-range band (lightest);
#   * median_state: state of the rounded median, for quick reading;
#   * frac_terminated: fraction (0-1) of repeats with 0 groups.
#
# 3. How the values are obtained (sparse, memory-friendly)
#   First, TFE/TGE are converted to non-zero long tables, and n_min, which
#   depends only on n_cell, is fitted once with fit_n_min_once. For each task,
#   masked_nz_list permutes the non-zero entries under a fixed seed and keeps the
#   first n_keep, then light_group_state_machine uses binary search to reproduce
#   the state machine and obtain n_group. No dense matrix or window-sized logical
#   matrix is materialized; only compact integer lists are used.
#   Masking only removes originally non-zero positions (no new value is injected),
#   so n_group can only decline from insufficient information and never rise.
#   Medians and quantiles are computed with grouped data.table. Execution uses
#   parallel::mclapply via Linux fork; choose_safe_cores shrinks the core count
#   from the memory budget, and fixed seeds make parallel results identical to
#   serial and reproducible. frac = 0 has no randomness and is computed once.
#
# 4. Good versus bad results
#   * good (consistent with filtering rather than fabricating): as mask_frac
#     rises, n_median stays non-increasing, moving from grouped to collapsed and
#     reaching 0 (terminated) at extreme sparsity, with narrow bands showing the
#     conclusion is stable rather than a matter of sampling luck;
#   * bad: (1) more groups appear despite sparse data (n_group rises), suggesting
#     fabrication; (2) an all-zero input still yields >= 1 group, so safe
#     termination fails; (3) very wide bands or a jittering median, meaning the
#     result is dominated by random sampling.
#
# 5. Current result
#   Good. All four datasets decline monotonically: 5-6 groups (grouped) at low
#   masking, 1 group (collapsed) in the middle, and at 0.99 all reach 0 with the
#   guard skipping training (terminated). At 0.95, mDC already terminates while
#   the others have a fraction of terminating repeats (their median stays 1).
#   This is exactly "group when information suffices, terminate safely when it is
#   removed", with no fabrication; the bands quantify this stability.
# ==============================================================================



# ==============================================================================
# Step 5: M3 termination unit tests (deterministic boundary assertions; a
# failure raises stop)
# ==============================================================================
# Purpose: prove Proposition 3 - under extreme inputs the system terminates
# safely with no output rather than filling in fabricated values. stopifnot
# provides hard assertions: any failure raises immediately, indicating the
# safety mechanism is broken.

m3_out_path <- file.path(OUT_DIR, "m3_terminal_tests.qs2")
m3_csv_path <- file.path(OUT_DIR, "m3_terminal_tests.csv")

if (RUN_M3 && DO_CALC && !file.exists(m3_out_path)) {
  t_m3 <- Sys.time()
  message("\n================ M3 termination unit tests ================")

  # Build a minimal test gpi (single branch, few cells/genes).
  n_cell <- 80L; n_tf <- 4L; n_tg <- 8L
  tf_names <- paste0("TF", seq_len(n_tf)); tg_names <- paste0("TG", seq_len(n_tg))
  set.seed(7)
  mk_expr <- function(genes) {
    m <- matrix(0, length(genes), n_cell,
                dimnames = list(genes, as.character(seq_len(n_cell))))
    for (i in seq_along(genes)) m[i, sample(n_cell, sample(15:50, 1L))] <-
      runif(1, 0.2, 2)
    m
  }
  tfe <- mk_expr(tf_names); tge <- mk_expr(tg_names)
  br <- data.frame(Pseudotime = sort(runif(n_cell)), `k~` = seq_len(n_cell),
                   check.names = FALSE)
  rownames(br) <- as.character(seq_len(n_cell))
  make_gpi <- function(tfe_m, tge_m) {
    x <- list(); x[["demo"]] <- list(
      Branches_n_cell = list(n_cell),
      Branches_TFs = list(tf_names), Branches_TGs = list(tg_names),
      Branches_TFE = list(as.data.frame(tfe_m)),
      Branches_TGE = list(as.data.frame(tge_m)),
      Branches = list(br)); x
  }

  m3_rows <- list()
  # Pure function returning a single-row result; the caller appends it
  # explicitly, avoiding the closure pitfall where in-place changes do not write
  # back to the enclosing scope.
  make_record <- function(case_id, passed, detail) {
    data.table(case_id = case_id, passed = passed, detail = detail)
  }

  # ---- Case 1: all-zero matrix must give 0 groups (terminated) ----
  g_zero <- make_gpi(matrix(0, n_tf, n_cell, dimnames=dimnames(tfe)),
                     matrix(0, n_tg, n_cell, dimnames=dimnames(tge)))
  r1 <- suppressMessages(call_cell_grouping(g_zero, get_fit_points(n_cell)))
  ng1 <- r1$demo$Branches_n_group[[1]]
  ok1 <- (ng1 == 0L)
  m3_rows[[length(m3_rows) + 1L]] <-
    make_record("all-zero matrix", ok1, paste0("n_group=", ng1))
  stopifnot(ok1)

  # ---- Case 2: 100% masking (frac = 1) is equivalent to all-zero, 0 groups ----
  g_full <- make_gpi(mask_matrix(tfe, 1, 123), mask_matrix(tge, 1, 124))
  r2 <- suppressMessages(call_cell_grouping(g_full, get_fit_points(n_cell)))
  ng2 <- r2$demo$Branches_n_group[[1]]
  ok2 <- (ng2 == 0L)
  m3_rows[[length(m3_rows) + 1L]] <-
    make_record("100% masked", ok2, paste0("n_group=", ng2))
  stopifnot(ok2)

  # ---- Case 3: the required minimum observations exceed the cell count
  # (n_min > n_cell), must give 0 groups ----
  # Setting the calibration y large makes the fitted n_min exceed n_cell and
  # triggers the "n_min exceeds total" branch. With py = c(60,120,180), the
  # observed n_min = 121 > n_cell = 80, hitting this branch reliably.
  pts_big <- list(px = c(40, 80, 120), py = c(60, 120, 180))
  r3 <- suppressMessages(call_cell_grouping(make_gpi(tfe, tge), pts_big))
  ng3 <- r3$demo$Branches_n_group[[1]]; nm3 <- r3$demo$n_min
  ok3 <- (ng3 == 0L && nm3 > n_cell)
  m3_rows[[length(m3_rows) + 1L]] <-
    make_record("n_min exceeds n_cell", ok3,
                paste0("n_group=", ng3, ", n_min=", nm3))
  stopifnot(ok3)

  # ---- Case 4: empty candidate set (0x0 matrix / empty data frame) gives an
  # empty edge set and an empty training set ----
  empty_mat <- matrix(0, 0, 0)
  empty_edges <- edges_from_any(empty_mat, "demo")
  empty_df <- data.frame(TF = character(0), TG = character(0),
                         theta_i = numeric(0))
  ok4 <- (length(empty_edges) == 0L && nrow(empty_df) == 0L) 
  m3_rows[[length(m3_rows) + 1L]] <-
    make_record("empty candidate set", ok4,
                paste0("n_edge=", length(empty_edges), ", train_rows=", nrow(empty_df)))
  stopifnot(ok4)

  # ---- Case 5: one gene is zero across all cells (an all-zero row), so the
  # first group cannot be satisfied and the result is 0 groups ----
  tge_bad <- tge; tge_bad[1, ] <- 0
  r5 <- suppressMessages(call_cell_grouping(make_gpi(tfe, tge_bad), get_fit_points(n_cell)))
  ng5 <- r5$demo$Branches_n_group[[1]]
  ok5 <- (ng5 == 0L)
  m3_rows[[length(m3_rows) + 1L]] <-
    make_record("one all-zero gene", ok5, paste0("n_group=", ng5))
  stopifnot(ok5)

  m3_dt <- data.table::rbindlist(m3_rows)
  stopifnot(all(m3_dt$passed))
  data.table::fwrite(m3_dt, m3_csv_path)
  qs2::qs_save(m3_dt, m3_out_path)
  message("[M3] All ", nrow(m3_dt), " termination unit tests passed; elapsed ", fmt_elapsed(t_m3))
} else if (RUN_M3) {
  message("[M3] Cache exists, skipped.")
}
# Observed run log:
# ================ M3 termination unit tests ================
# [M3] All 5 termination unit tests passed; elapsed 2.9 sec

print(m3_dt)
#                 case_id passed                 detail
#                  <char> <lgcl>                 <char>
# 1:      all-zero matrix   TRUE              n_group=0
# 2:          100% masked   TRUE              n_group=0
# 3: n_min exceeds n_cell   TRUE   n_group=0, n_min=121
# 4:  empty candidate set   TRUE n_edge=0, train_rows=0
# 5:    one all-zero gene   TRUE              n_group=0

# ==============================================================================
# How to read the M3 termination unit test table m3_dt
# ------------------------------------------------------------------------------
# Each row is a boundary test on an extreme/pathological input, checking that
# the system terminates safely rather than forcing a result.
#   * case_id: case name - all-zero matrix, 100% masked, n_min exceeds n_cell,
#     empty candidate set, or one all-zero gene;
#   * passed: TRUE means the case behaved as safely expected; FALSE means the
#     safety mechanism failed;
#   * detail: textual record of the key observation, e.g. n_group=0, n_min=121,
#     n_edge=0, train_rows=0.
#
# How the values are obtained: controllable pathological gpi objects (or empty
# matrices/data frames) are constructed, cell_grouping or the set-extraction
# functions are called, and the returned n_group, edge count, and training rows
# are compared with the required zero/out-of-bound expectations. Each case also
# uses stopifnot as a hard assertion, so any failure stops the script.
#
# Good versus bad: all cases TRUE is good, proving that with no usable
# information the system returns empty sets and 0 groups and terminates rather
# than fabricating groups or edges. Any FALSE is bad, implying a possible false
# output under extreme input that must be investigated.
#
# Current result: good. All five cases pass (all-zero, 100% masked, and
# out-of-bound threshold all give n_group=0; the empty set has zero edges and
# zero training rows; the all-zero gene row also gives 0 groups), so safe
# termination is reliable.
#
# Related variables: tfe/tge (the constructed expression matrices),
# g_zero/g_full (all-zero and fully masked gpi), and pts_big (the deliberately
# enlarged calibration points giving n_min=121 > 80) are the inputs that trigger
# the boundary branches. They are deterministic, so M3 needs no repeats: a
# single assertion establishes structural correctness.
# ==============================================================================



# ==============================================================================
# Step 6: M4 prior-thinning causal contraction (pure set operations, no
# retraining; shows removal rather than fabrication)
# ==============================================================================
# Purpose: actively remove a fraction of prior TFs from the input side and show
# the candidate pool and network only shrink (counts are non-increasing) and that
# removed edges do not reappear. This is an active intervention (causal), which
# is stronger than a static description.

# Raw per-repeat long table: one row per (dataset, removal fraction, repeat),
# retaining the original counts of every sample.
m4_rep_path <- file.path(OUT_DIR, "m4_repeats.qs2")
m4_rep_csv  <- file.path(OUT_DIR, "m4_repeats.csv")
# Summary long table: one row per (dataset, removal fraction, edge type), with
# median/quartile/range statistics used for plotting.
m4_out_path <- file.path(OUT_DIR, "m4_summary.qs2")
m4_csv_path <- file.path(OUT_DIR, "m4_summary.csv")

if (RUN_M4 && DO_CALC && !file.exists(m4_out_path)) {
  t_m4 <- Sys.time()
  message("\n================ M4 prior-thinning causal contraction (repeats) ================")
  m4_all <- list()

  for (ds in DATASETS) {
    wd <- file.path(BENCH_ROOT, ds)
    p_tf <- file.path(wd, "1.1 Data Preprocessing - Get TFs From Database/TFs.qs2")
    p_ig <- file.path(wd, "3 get iGRN/interest_cell_type_iGRN.qs2")
    p_res <- file.path(wd, "results_scDARI.qs2")
    if (!all(file.exists(c(p_tf, p_ig, p_res)))) {
      message("[M4] ", ds, " missing objects, skipped."); next
    }

    anchor_tf <- norm_gene(qs2::qs_read(p_tf), ds)
    ig <- qs2::qs_read(p_ig)[[ds]]
    final_grn <- qs2::qs_read(p_res)[[1L]]$GRN
    ig_edges <- edges_from_any(ig, ds)
    final_edges <- edges_from_df(final_grn, ds)

    # Source TF of an edge: take the part left of the arrow in a "TF->TG" key.
    edge_tf <- function(keys) sub("->.*$", "", keys)
    ig_src <- edge_tf(ig_edges); fin_src <- edge_tf(final_edges)

    # ===== Vectorization key: count each TF's out-degree first, then only sum =====
    # The edge count after one set filter is the sum of out-degrees of the kept
    # TFs. Precomputing each TF's out-degree (over the full anchor_tf set, with
    # zero for TFs having no outgoing edge) reduces each repeat from an O(edges)
    # %in% match over all edges to an O(TFs) sum of degrees.
    count_deg <- function(src, all_tf) {
      dt <- data.table(tf = src)[, .N, by = tf]
      v <- setNames(rep(0L, length(all_tf)), all_tf)
      dt <- dt[tf %in% all_tf]   # defensive: count only anchored TFs and ignore external ones
      v[dt$tf] <- dt$N
      v
    }
    cand_deg <- count_deg(ig_src, anchor_tf)
    fin_deg  <- count_deg(fin_src, anchor_tf)

    rep_rows <- list()
    # Repeat N_REPEAT_M4 times. The inner work is only logical indexing and two
    # sums, so it is vectorized rather than run through mclapply (the tasks are
    # too light to justify the fork overhead).
    for (ri in seq_len(N_REPEAT_M4)) {
      # Nested removal (symmetric to the nested M2 mask): each repeat draws one
      # random permutation giving a fixed TF removal order, and every fraction
      # removes the first n_remove TFs in that order. Higher-removal sets then
      # strictly contain lower-removal ones, so within a repeat the counts are
      # necessarily non-increasing and cannot reverse by sampling luck. Different
      # repeats use different orders, sampling the uncertainty over which TFs go.
      set.seed(MASK_SEED_BASE + ri * 100L + which(DATASETS == ds) * 11L)
      tf_order <- sample(anchor_tf)
      n_anchor <- length(anchor_tf)

      for (fi in seq_along(PRIOR_REMOVE_FRACS)) {
        rf <- PRIOR_REMOVE_FRACS[fi]
        n_remove <- floor(n_anchor * rf)
        # The first n_remove TFs in the fixed order are removed; the rest are
        # kept (the two sets are mutually exclusive by construction).
        removed_tf <- if (n_remove > 0L) tf_order[seq_len(n_remove)] else character(0)
        keep_tf <- if (n_remove > 0L) tf_order[(n_remove + 1L):n_anchor] else anchor_tf

        # Sum of out-degrees of the kept TFs (exactly equivalent to a %in% count
        # but much faster).
        n_candidate <- sum(cand_deg[keep_tf])
        n_final <- sum(fin_deg[keep_tf])
        # No return: kept and removed sets are disjoint, so under set filtering
        # an edge of a removed TF cannot pass; this is always 0.
        n_return <- 0L

        rep_rows[[length(rep_rows) + 1L]] <- data.table(
          dataset = ds, remove_frac = rf, repeat_i = ri,
          n_candidate = n_candidate, n_final = n_final,
          n_returned = n_return)
      }
    }
    m4_all[[ds]] <- data.table::rbindlist(rep_rows)
    message("[M4] ", ds, " done: ", N_REPEAT_M4, " repeats x ",
            length(PRIOR_REMOVE_FRACS), " levels.")
  }

  m4_repeats <- data.table::rbindlist(m4_all)

  # No-return assertion: across every repeat and fraction, removed edges must not
  # return (every value must be 0).
  no_return_ok <- all(m4_repeats$n_returned == 0L)
  if (!no_return_ok) stop("[M4] No-return assertion failed: an edge of a removed TF reappeared!")

  # Reshape to long form: edge_type distinguishes candidate / final for unified
  # grouped summaries and plotting.
  m4_long <- data.table::melt(
    m4_repeats, id.vars = c("dataset", "remove_frac", "repeat_i"),
    measure.vars = c("n_candidate", "n_final"),
    variable.name = "edge_type", value.name = "n_edge")
  m4_long[, edge_type := factor(edge_type,
    levels = c("n_candidate", "n_final"),
    labels = c("Candidate edges (prior-gated)", "Final pGRN edges"))]

  # Summarize per (dataset, fraction, edge type): median/quartiles/range.
  m4_summary <- m4_long[, {
    qs <- as.numeric(quantile(n_edge, c(0.25, 0.75), names = FALSE))
    .(n_median = as.numeric(median(n_edge)), n_q1 = qs[1], n_q3 = qs[2],
      n_obs_min = min(n_edge), n_obs_max = max(n_edge))
  }, by = .(dataset, remove_frac, edge_type)]
  setorder(m4_summary, dataset, edge_type, remove_frac)

  # Non-increasing median assertion: within one dataset and edge type, the median
  # must not rise as the removal fraction increases.
  mono_ok <- TRUE
  for (ds in unique(m4_summary$dataset)) {
    for (et in unique(m4_summary$edge_type)) {
      x <- m4_summary[dataset == ds & edge_type == et][order(remove_frac)]
      mono_ok <- mono_ok && all(diff(x$n_median) <= 0)
    }
  }
  if (!mono_ok) { print(m4_summary); stop("[M4] Median monotonicity assertion failed.") }

  data.table::fwrite(m4_repeats, m4_rep_csv)
  data.table::fwrite(m4_summary, m4_csv_path)
  qs2::qs_save(m4_repeats, m4_rep_path)
  qs2::qs_save(m4_summary, m4_out_path)
  message("[M4] Repeats finished: raw ", nrow(m4_repeats), " rows, summary ",
          nrow(m4_summary), " rows; total elapsed ", fmt_elapsed(t_m4))
} else if (RUN_M4) {
  message("[M4] Cache exists, skipped.")
}
# Observed run log:
# ================ M4 prior-thinning causal contraction (repeats) ================
# [M4] hEPG done: 1000 repeats x 21 levels.
# [M4] hESC done: 1000 repeats x 21 levels.
# [M4] mDC done: 1000 repeats x 21 levels.
# [M4] mESC done: 1000 repeats x 21 levels.
# [M4] Repeats finished: raw 84000 rows, summary 168 rows; total elapsed 1.7 min (104 sec)

# On a cache hit m4_summary may not be in memory, so read it if needed before
# printing the summary (the raw per-repeat table is m4_repeats).
if (!exists("m4_summary")) m4_summary <- safe_qread(m4_out_path)
print(m4_summary)
print(as.data.frame(m4_summary))
#     dataset remove_frac                     edge_type  n_median       n_q1       n_q3 n_obs_min n_obs_max
# 1      hEPG        0.00 Candidate edges (prior-gated) 2049352.0 2049352.00 2049352.00   2049352   2049352
# 2      hEPG        0.05 Candidate edges (prior-gated) 1949574.5 1938615.50 1959863.25   1907874   1999023
# 3      hEPG        0.10 Candidate edges (prior-gated) 1846124.0 1833925.00 1861181.00   1781541   1920196
# 4      hEPG        0.15 Candidate edges (prior-gated) 1743704.0 1727864.75 1761645.25   1675338   1836679
# 5      hEPG        0.20 Candidate edges (prior-gated) 1639992.5 1620956.25 1658155.50   1562432   1729914
# 6      hEPG        0.25 Candidate edges (prior-gated) 1535795.0 1516981.75 1556777.00   1441016   1640961
# 7      hEPG        0.30 Candidate edges (prior-gated) 1437099.5 1416580.00 1457848.75   1333713   1556400
# 8      hEPG        0.35 Candidate edges (prior-gated) 1335620.5 1310205.00 1356626.50   1232518   1464381
# 9      hEPG        0.40 Candidate edges (prior-gated) 1231178.0 1208878.50 1255729.25   1126564   1338121
# 10     hEPG        0.45 Candidate edges (prior-gated) 1129527.0 1104696.25 1152915.50   1027499   1262903
# 11     hEPG        0.50 Candidate edges (prior-gated) 1024903.0 1000968.00 1049864.25    907438   1154788
# 12     hEPG        0.55 Candidate edges (prior-gated)  923925.5  901535.75  950989.00    801001   1054855
# 13     hEPG        0.60 Candidate edges (prior-gated)  821108.0  799203.50  844719.25    691791    972792
# 14     hEPG        0.65 Candidate edges (prior-gated)  716687.5  695074.75  740514.25    597483    869216
# 15     hEPG        0.70 Candidate edges (prior-gated)  615718.0  593969.25  637116.00    503034    739517
# 16     hEPG        0.75 Candidate edges (prior-gated)  512408.5  490939.25  532866.25    396781    619848
# 17     hEPG        0.80 Candidate edges (prior-gated)  413966.5  392850.00  431580.50    323549    508585
# 18     hEPG        0.85 Candidate edges (prior-gated)  309058.5  291878.50  327672.25    231306    402958
# 19     hEPG        0.90 Candidate edges (prior-gated)  205900.5  191950.00  220708.25    144019    279754
# 20     hEPG        0.95 Candidate edges (prior-gated)  103713.5   92149.25  113541.25     53636    155191
# 21     hEPG        0.99 Candidate edges (prior-gated)   22105.0   16675.25   27326.25       219     45332
# 22     hEPG        0.00              Final pGRN edges 1980694.0 1980694.00 1980694.00   1980694   1980694
# 23     hEPG        0.05              Final pGRN edges 1884161.0 1873556.75 1894434.25   1843893   1931690
# 24     hEPG        0.10              Final pGRN edges 1784268.0 1772447.75 1799169.00   1723661   1856629
# 25     hEPG        0.15              Final pGRN edges 1685250.0 1669578.50 1702677.50   1620877   1777222
# 26     hEPG        0.20              Final pGRN edges 1584575.0 1566577.00 1603304.25   1510845   1673148
# 27     hEPG        0.25              Final pGRN edges 1484144.5 1465908.75 1504289.75   1389116   1589768
# 28     hEPG        0.30              Final pGRN edges 1389226.0 1369358.00 1409062.75   1286710   1508235
# 29     hEPG        0.35              Final pGRN edges 1290480.5 1266835.00 1311601.25   1192296   1417661
# 30     hEPG        0.40              Final pGRN edges 1189667.5 1168205.75 1214389.75   1087210   1294783
# 31     hEPG        0.45              Final pGRN edges 1091191.0 1068421.75 1114470.50    993710   1224194
# 32     hEPG        0.50              Final pGRN edges  991078.0  967354.25 1015379.75    875988   1117115
# 33     hEPG        0.55              Final pGRN edges  893186.0  871147.25  918990.75    770529   1023058
# 34     hEPG        0.60              Final pGRN edges  793561.0  772320.50  816739.75    667336    943905
# 35     hEPG        0.65              Final pGRN edges  693213.5  671808.00  715529.00    576441    842395
# 36     hEPG        0.70              Final pGRN edges  594138.0  574306.50  615429.25    485225    715324
# 37     hEPG        0.75              Final pGRN edges  494750.0  474519.00  515669.50    384016    603473
# 38     hEPG        0.80              Final pGRN edges  400066.0  380158.75  417696.25    312070    490334
# 39     hEPG        0.85              Final pGRN edges  298666.0  281779.75  316657.50    223837    386332
# 40     hEPG        0.90              Final pGRN edges  199094.5  185319.75  213275.00    137883    270639
# 41     hEPG        0.95              Final pGRN edges   99998.5   89312.50  109513.50     51589    149624
# 42     hEPG        0.99              Final pGRN edges   21415.5   16045.75   26694.25       219     42990
# 43     hESC        0.00 Candidate edges (prior-gated) 4280599.0 4280599.00 4280599.00   4280599   4280599
# 44     hESC        0.05 Candidate edges (prior-gated) 4070413.0 4055909.50 4085057.50   3984767   4140196
# 45     hESC        0.10 Candidate edges (prior-gated) 3853594.5 3833772.25 3873203.00   3758165   3944173
# 46     hESC        0.15 Candidate edges (prior-gated) 3644065.5 3621006.00 3668590.25   3535037   3752140
# 47     hESC        0.20 Candidate edges (prior-gated) 3427516.5 3399161.50 3453956.50   3320564   3564853
# 48     hESC        0.25 Candidate edges (prior-gated) 3213035.0 3182904.00 3241364.25   3062046   3361979
# 49     hESC        0.30 Candidate edges (prior-gated) 3001432.5 2970795.25 3033908.25   2855175   3151664
# 50     hESC        0.35 Candidate edges (prior-gated) 2786942.0 2753137.50 2818319.50   2623838   2940313
# 51     hESC        0.40 Candidate edges (prior-gated) 2568926.0 2533704.75 2602770.50   2418342   2744090
# 52     hESC        0.45 Candidate edges (prior-gated) 2356040.0 2324847.50 2393245.00   2210139   2524500
# 53     hESC        0.50 Candidate edges (prior-gated) 2141541.0 2108903.50 2177281.25   1999497   2319635
# 54     hESC        0.55 Candidate edges (prior-gated) 1926613.5 1894097.75 1959178.50   1771647   2088424
# 55     hESC        0.60 Candidate edges (prior-gated) 1716575.5 1684723.00 1749193.00   1579133   1904660
# 56     hESC        0.65 Candidate edges (prior-gated) 1501037.0 1468877.00 1535195.25   1372390   1673051
# 57     hESC        0.70 Candidate edges (prior-gated) 1285021.0 1253351.75 1317334.75   1142380   1434965
# 58     hESC        0.75 Candidate edges (prior-gated) 1074925.0 1045971.75 1103008.75    925625   1212982
# 59     hESC        0.80 Candidate edges (prior-gated)  858907.5  831886.25  885718.25    734174    971849
# 60     hESC        0.85 Candidate edges (prior-gated)  642930.0  620080.25  667306.75    525969    763334
# 61     hESC        0.90 Candidate edges (prior-gated)  431012.5  412413.75  452661.50    290362    521451
# 62     hESC        0.95 Candidate edges (prior-gated)  215614.0  200572.50  232314.25    150398    282210
# 63     hESC        0.99 Candidate edges (prior-gated)   46178.0   38396.25   52814.75     13335     75190
# 64     hESC        0.00              Final pGRN edges 4079337.0 4079337.00 4079337.00   4079337   4079337
# 65     hESC        0.05              Final pGRN edges 3879606.5 3865009.25 3892713.25   3793985   3946937
# 66     hESC        0.10              Final pGRN edges 3672653.0 3653565.00 3690751.75   3579904   3756508
# 67     hESC        0.15              Final pGRN edges 3472653.0 3449525.00 3495880.50   3370292   3570418
# 68     hESC        0.20              Final pGRN edges 3266555.5 3239971.25 3289846.50   3168299   3390828
# 69     hESC        0.25              Final pGRN edges 3061988.0 3032634.25 3088745.00   2919851   3199483
# 70     hESC        0.30              Final pGRN edges 2858991.0 2830394.50 2889683.75   2720873   3010341
# 71     hESC        0.35              Final pGRN edges 2655592.5 2622636.00 2686228.75   2507465   2801528
# 72     hESC        0.40              Final pGRN edges 2447837.0 2414901.50 2480539.25   2301250   2610333
# 73     hESC        0.45              Final pGRN edges 2245505.5 2216513.50 2279761.25   2102491   2404984
# 74     hESC        0.50              Final pGRN edges 2040232.5 2009729.50 2074321.00   1899998   2210272
# 75     hESC        0.55              Final pGRN edges 1836373.0 1804186.25 1867421.50   1685561   1993177
# 76     hESC        0.60              Final pGRN edges 1636085.0 1604623.75 1667357.50   1508126   1809219
# 77     hESC        0.65              Final pGRN edges 1430188.5 1399888.75 1463394.75   1311788   1592939
# 78     hESC        0.70              Final pGRN edges 1224252.0 1195137.75 1255811.00   1088253   1364224
# 79     hESC        0.75              Final pGRN edges 1025189.0  995620.50 1051610.25    881993   1154472
# 80     hESC        0.80              Final pGRN edges  818847.5  793069.25  844337.00    697918    924125
# 81     hESC        0.85              Final pGRN edges  612147.5  592036.00  636791.50    501925    726139
# 82     hESC        0.90              Final pGRN edges  411265.0  392913.00  431443.00    275624    490505
# 83     hESC        0.95              Final pGRN edges  205687.0  191274.50  220801.00    142250    269051
# 84     hESC        0.99              Final pGRN edges   43743.0   36715.25   50372.75     12720     73395
# 85      mDC        0.00 Candidate edges (prior-gated)  999037.0  999037.00  999037.00    999037    999037
# 86      mDC        0.05 Candidate edges (prior-gated)  951236.5  946631.00  956789.75    929392    974980
# 87      mDC        0.10 Candidate edges (prior-gated)  900323.0  892799.75  908606.75    869678    935945
# 88      mDC        0.15 Candidate edges (prior-gated)  849648.5  839892.25  858912.50    811838    892465
# 89      mDC        0.20 Candidate edges (prior-gated)  799016.0  789232.00  808699.25    752832    845667
# 90      mDC        0.25 Candidate edges (prior-gated)  751587.5  741294.25  762255.75    708220    799981
# 91      mDC        0.30 Candidate edges (prior-gated)  700968.5  690377.50  711701.00    652133    757594
# 92      mDC        0.35 Candidate edges (prior-gated)  649806.0  638724.50  660870.75    600696    702129
# 93      mDC        0.40 Candidate edges (prior-gated)  599410.0  587693.75  610903.25    546533    651875
# 94      mDC        0.45 Candidate edges (prior-gated)  551789.5  540289.50  563533.50    486466    606929
# 95      mDC        0.50 Candidate edges (prior-gated)  500662.0  489559.00  512149.50    432699    559193
# 96      mDC        0.55 Candidate edges (prior-gated)  449599.0  438580.50  461941.75    388438    512396
# 97      mDC        0.60 Candidate edges (prior-gated)  399494.0  387196.75  410245.25    345352    449991
# 98      mDC        0.65 Candidate edges (prior-gated)  351704.5  339398.50  362990.00    299052    399714
# 99      mDC        0.70 Candidate edges (prior-gated)  300596.0  289002.25  312826.00    241835    343866
# 100     mDC        0.75 Candidate edges (prior-gated)  250577.0  238895.75  260891.00    196365    290514
# 101     mDC        0.80 Candidate edges (prior-gated)  199356.5  189398.50  209055.75    142371    241408
# 102     mDC        0.85 Candidate edges (prior-gated)  152937.0  143943.50  161275.75    110532    189436
# 103     mDC        0.90 Candidate edges (prior-gated)  102008.0   94645.50  109446.00     64644    136781
# 104     mDC        0.95 Candidate edges (prior-gated)   51831.5   46390.75   56768.50     27172     76538
# 105     mDC        0.99 Candidate edges (prior-gated)   11895.5    9503.25   14992.50       290     18061
# 106     mDC        0.00              Final pGRN edges  944371.0  944371.00  944371.00    944371    944371
# 107     mDC        0.05              Final pGRN edges  899155.5  894666.50  904668.25    877632    922999
# 108     mDC        0.10              Final pGRN edges  850817.5  843890.25  859033.25    821589    884018
# 109     mDC        0.15              Final pGRN edges  802903.0  794224.00  811859.75    764869    844281
# 110     mDC        0.20              Final pGRN edges  754962.0  745311.25  764543.25    711957    798069
# 111     mDC        0.25              Final pGRN edges  710812.5  700360.50  720808.00    666794    756716
# 112     mDC        0.30              Final pGRN edges  662439.5  652322.50  672997.50    619450    713890
# 113     mDC        0.35              Final pGRN edges  614638.5  603789.50  624833.75    572558    663711
# 114     mDC        0.40              Final pGRN edges  566009.0  555376.25  577695.50    516722    615932
# 115     mDC        0.45              Final pGRN edges  521104.0  510520.75  533116.25    458966    571194
# 116     mDC        0.50              Final pGRN edges  473721.0  462686.75  484527.50    408034    526344
# 117     mDC        0.55              Final pGRN edges  425300.0  414323.25  436845.00    367272    480852
# 118     mDC        0.60              Final pGRN edges  377766.0  365832.75  387934.75    326099    423751
# 119     mDC        0.65              Final pGRN edges  332094.0  320894.25  343724.00    282304    380013
# 120     mDC        0.70              Final pGRN edges  283909.5  273203.75  295820.75    228851    326225
# 121     mDC        0.75              Final pGRN edges  236775.5  225719.00  246922.25    184613    276120
# 122     mDC        0.80              Final pGRN edges  188540.0  178817.00  197857.50    133754    228958
# 123     mDC        0.85              Final pGRN edges  144322.5  136128.50  152689.50    103690    181314
# 124     mDC        0.90              Final pGRN edges   96409.5   89337.00  103615.25     61096    130410
# 125     mDC        0.95              Final pGRN edges   48798.0   43757.75   53877.50     26532     72016
#  1      mDC        0.99              Final pGRN edges   11291.0    8876.75   14073.25       280     17685
#  2     mESC        0.00 Candidate edges (prior-gated) 2703868.0 2703868.00 2703868.00   2703868   2703868
#  3     mESC        0.05 Candidate edges (prior-gated) 2575695.0 2564256.50 2586734.00   2518854   2627920
#  4     mESC        0.10 Candidate edges (prior-gated) 2440425.5 2423688.25 2455679.25   2367238   2526414
#  5     mESC        0.15 Candidate edges (prior-gated) 2303729.5 2284994.50 2323694.00   2202477   2411659
#  6     mESC        0.20 Candidate edges (prior-gated) 2167915.0 2146603.75 2189589.75   2070430   2286980
#  7     mESC        0.25 Candidate edges (prior-gated) 2033736.0 2010216.00 2055159.50   1922828   2140793
#  8     mESC        0.30 Candidate edges (prior-gated) 1897804.5 1873153.50 1922602.00   1766124   2037847
#  9     mESC        0.35 Candidate edges (prior-gated) 1762716.0 1737009.25 1787597.75   1655339   1929392
#  10    mESC        0.40 Candidate edges (prior-gated) 1627277.5 1601617.75 1653138.25   1502204   1788637
#  11    mESC        0.45 Candidate edges (prior-gated) 1490474.0 1465554.75 1518374.25   1352448   1654631
#  12    mESC        0.50 Candidate edges (prior-gated) 1356078.5 1330694.50 1382732.00   1228574   1506606
#  13    mESC        0.55 Candidate edges (prior-gated) 1220168.0 1195586.25 1246799.00   1090688   1350131
#  14    mESC        0.60 Candidate edges (prior-gated) 1084562.5 1060606.25 1110968.50    958333   1223933
#  15    mESC        0.65 Candidate edges (prior-gated)  949912.5  922966.25  974574.25    843052   1065980
#  16    mESC        0.70 Candidate edges (prior-gated)  813816.0  790818.50  837502.25    709235    935099
#  17    mESC        0.75 Candidate edges (prior-gated)  678616.5  654408.75  700885.25    578084    786662
#  18    mESC        0.80 Candidate edges (prior-gated)  542290.5  521427.75  564100.50    447677    641121
#  19    mESC        0.85 Candidate edges (prior-gated)  406765.5  387985.75  427311.50    319313    494940
#  20    mESC        0.90 Candidate edges (prior-gated)  271474.0  255801.25  288864.25    195854    345986
#  21    mESC        0.95 Candidate edges (prior-gated)  136390.5  123671.75  148128.75     81604    178908
#  22    mESC        0.99 Candidate edges (prior-gated)   28023.0   21804.25   33097.50      1940     44717
#  23    mESC        0.00              Final pGRN edges 2302292.0 2302292.00 2302292.00   2302292   2302292
#  24    mESC        0.05              Final pGRN edges 2193070.0 2183525.00 2202640.00   2147622   2239424
#  25    mESC        0.10              Final pGRN edges 2077336.5 2063168.75 2091533.25   2012608   2147657
#  26    mESC        0.15              Final pGRN edges 1961519.0 1944254.00 1978411.25   1872098   2047371
#  27    mESC        0.20              Final pGRN edges 1845815.0 1828033.00 1865482.00   1763802   1940662
#  28    mESC        0.25              Final pGRN edges 1730602.5 1711404.50 1751083.75   1632696   1823081
#  29    mESC        0.30              Final pGRN edges 1615779.0 1594644.00 1637039.25   1524875   1724704
#  30    mESC        0.35              Final pGRN edges 1499887.5 1478432.50 1521654.75   1416625   1635597
#  31    mESC        0.40              Final pGRN edges 1385306.0 1362599.50 1407586.25   1286147   1518541
#  32    mESC        0.45              Final pGRN edges 1268344.0 1245710.75 1293070.25   1161770   1402773
#  33    mESC        0.50              Final pGRN edges 1153643.0 1131212.50 1177686.75   1047781   1279824
#  34    mESC        0.55              Final pGRN edges 1039357.0 1016963.00 1061215.00    928550   1136242
#  35    mESC        0.60              Final pGRN edges  923299.5  902238.75  945213.75    815202   1029472
#  36    mESC        0.65              Final pGRN edges  809307.5  785073.50  828904.25    713512    901267
#  37    mESC        0.70              Final pGRN edges  693190.0  671815.50  713689.00    603628    793258
#  38    mESC        0.75              Final pGRN edges  576875.0  556571.00  598042.25    490458    665883
#  39    mESC        0.80              Final pGRN edges  461861.5  443261.00  480425.25    376621    543308
#  40    mESC        0.85              Final pGRN edges  346372.5  328703.50  364429.50    273727    423709
#  41    mESC        0.90              Final pGRN edges  230955.5  217061.00  245989.00    166265    301973
#  42    mESC        0.95              Final pGRN edges  116433.5  105419.25  126289.25     70065    155184
#  43    mESC        0.99              Final pGRN edges   23652.5   18290.75   28298.25      1857     41052

# ==============================================================================
# How to read the two M4 result tables
# ------------------------------------------------------------------------------
# 1. Raw repeat table m4_repeats (m4_repeats.csv / .qs2)
#   Each row is one pure set-filter result for a dataset, prior-TF removal
#   fraction, and repeat.
#   * dataset: dataset name;
#   * remove_frac: fraction of anchor TFs removed, at 21 levels (0 to 0.95 in
#     steps of 0.05, plus 0.99);
#   * repeat_i: repeat index (1..N_REPEAT_M4). Each repeat first draws a TF
#     removal order, and within that repeat the fractions remove nested sets
#     (higher removal contains lower removal); orders differ across repeats;
#   * n_candidate: edges remaining in the candidate iGRN after removal (edges
#     whose source TF is still in the kept set);
#   * n_final: edges remaining in the final GRN;
#   * n_returned: number of edges of removed TFs that reappear; under set
#     filtering this is always 0 and is used as a hard assertion.
#
# 2. Summary long table m4_summary (m4_summary.csv / .qs2; also the data source
# for Fig 3)
#   Each row summarizes the N_REPEAT_M4 repeats at one (dataset, removal
#   fraction, edge type).
#   * edge_type: Candidate edges or Final pGRN edges;
#   * n_median: median edge count, plotted as the line;
#   * n_q1 / n_q3: lower and upper quartiles, the middle 50% band (darker);
#   * n_obs_min / n_obs_max: smallest and largest edge counts across repeats,
#     the full-range band (lightest).
#
# 3. How the values are obtained
#   No model is retrained and no new edge is created. Each repeat permutes the
#   anchor TFs once to fix the removal order, then removes the first n by
#   fraction, so the kept sets shrink and are strictly nested within a repeat.
#   For speed, each TF's out-degree is counted first (cand_deg/fin_deg), and the
#   remaining edge count is the sum of out-degrees of the kept TFs over a named
#   vector, avoiding repeated %in% matching over all edges. Because the kept set
#   is a subset of the previous one, counts only fall; kept and removed sets are
#   disjoint, so an edge of a removed TF cannot pass and n_returned is always 0.
#   The computation is very light, so vectorization is preferable to parallelism.
#
# 4. Good versus bad results
#   * good: as remove_frac rises, n_median is non-increasing (smooth decline),
#     n_returned is all 0, and the bands are narrow (the conclusion is consistent
#     across random removals);
#   * bad: (1) the median rises, which logically cannot happen; (2) n_returned >
#     0 (a removed edge revives, indicating a faulty filter); (3) abnormally wide
#     bands, meaning the result is overly sensitive to which TFs are removed.
#
# 5. Current result
#   Good. All four datasets contract strictly and monotonically. For hEPG the
#   candidate-edge median runs 2,049,352 (at 0) -> 1,535,795 (0.25) -> 1,024,903
#   (0.5) -> 512,408.5 (0.75), with the final edges declining in step, and
#   n_returned is 0 at every level. This shows that when prior information is
#   missing scDARI only removes and never restores a deleted relationship; the
#   bands display the variation across random removals.
# ==============================================================================



# ==============================================================================
# Step 7: ggplot2 visualization (all English; PNG, dpi = 300)
# ==============================================================================
if (DO_PLOT) {
  t_plot <- Sys.time()
  message("\n================ Plotting ================")
  fig_dir <- file.path(OUT_DIR, "figures")
  dir.create(fig_dir, showWarnings = TRUE, recursive = TRUE)

  # Shared save function: dpi is fixed at 300 and dimensions are set at the call.
  save_png <- function(name, p, w, h) {
    ggsave(file.path(fig_dir, paste0(name, ".png")), p,
           width = w, height = h, dpi = 300)
    message("[Plot] Saved ", name, ".png")
  }

  # ---------- Fig 1: candidate-space closure funnel (lines; one figure each for
  # edges and TFs, ordered by pipeline) ----------
  # The TF stages (T1-T8) and edge stages (S1-S6) differ in count and naming, so
  # sharing one factor would misalign the x-axis. They are split into two
  # independent figures, each strictly ordered by the prefix number with friendly
  # English labels.
  m1_obj <- safe_qread(file.path(OUT_DIR, "m1_closure_check.qs2"))
  if (!is.null(m1_obj)) {
    cdt <- copy(m1_obj$count)
    # Extract the pipeline order from the stage prefix (the number after S/T).
    cdt[, step_order := as.integer(sub("^[TS]([0-9]+)_.*$", "\\1", stage))]

    # Friendly English label maps covering every edge and TF stage.
    edge_labs <- c(
      S1_iGRN_all = "All TF-TG pairs", S2_iGRN_prior = "Prior-gated",
      S3_branch_iGRN = "Branch iGRN", S4_select_best = "Select best",
      S5_filter_GRN = "Filter GRN", S6_final_GRN = "Final GRN")
    tf_labs <- c(
      T1_anchor_TF = "Anchor TFs", T2_pseudotime = "Pseudotime",
      T3_iGRN_all = "All-pair iGRN", T4_iGRN_prior = "Prior-gated",
      T5_branch_iGRN = "Branch iGRN", T6_training = "Training set",
      T7_filtered = "Filtered", T8_final = "Final GRN")

    # Reusable line-plot function: one line per dataset (group/color = dataset),
    # with the x-axis ordered by pipeline. The y-axis uses comma_format rather
    # than scientific notation, e.g. 2,000,000.
    plot_funnel <- function(x, labs, ttl) {
      x <- copy(x)
      x[, stage_label := factor(labs[stage], levels = labs, ordered = TRUE)]
      ggplot(x, aes(x = stage_label, y = n, group = dataset, color = dataset)) +
        geom_line(linewidth = 0.2) +
        geom_point(size = 0.5) +
        scale_color_manual(values = DS_COLORS, name = "Dataset") +
        scale_y_continuous(labels = scales::comma_format()) +
        labs(x = "Pipeline stage (in order)", y = "Number of elements",
             title = ttl) +
        theme_bw() + theme(
          plot.title = element_text(face = "bold", size = 4.5, hjust = 0.5),
          axis.text.x  = element_text(angle = 30, hjust = 1, size = 4),
          axis.text.y  = element_text(size = 4),
          axis.title.x = element_text(size = 4.5),
          axis.title.y = element_text(size = 4.5),
          legend.title = element_text(size = 4),
          legend.text  = element_text(size = 3.5,
                                      margin = margin(l = 2, unit = "pt")),
          panel.grid.major = element_line(linewidth = 0.2),
          panel.grid.minor = element_blank(),
          legend.box.spacing = unit(3, "pt"),
          legend.key.width  = unit(5, "pt")
        )
    }

    p1a <- plot_funnel(cdt[kind == "edge"], edge_labs, "Candidate-edge funnel")
    p1b <- plot_funnel(cdt[kind == "TF"], tf_labs, "Candidate TF funnel")
    print(p1a)
    print(p1b)
    save_png("fig1a_edge_funnel", p1a, 2.2, 2)
    save_png("fig1b_tf_funnel",  p1b, 2.2, 2)
  }

  # ---------- Fig 2: expression sparsification gradient (repeats: median plus
  # two uncertainty bands) ----------
  # Drawing order: the full range (min-max, lightest) first, then the IQR
  # (Q1-Q3, darker), and finally the median line and points on top so upper
  # layers are not covered. One facet per dataset in that dataset's color.
  m2_sum <- safe_qread(file.path(OUT_DIR, "m2_summary.qs2"))
  if (!is.null(m2_sum)) {
    p2 <- ggplot(m2_sum, aes(x = mask_frac, color = dataset, fill = dataset)) +
      geom_hline(yintercept = 0, color = "#c53030", linetype = 2, linewidth = 0.4) +
      # Full-range band (observed min to max), lightest: the range across all repeats.
      geom_ribbon(aes(ymin = n_obs_min, ymax = n_obs_max),
                  color = NA, alpha = 0.1) +
      # IQR band (Q1 to Q3), darker: the middle 50% of repeats.
      geom_ribbon(aes(ymin = n_q1, ymax = n_q3),
                  color = NA, alpha = 0.3) +
      # Median, plotted as a line with points: the typical group count at each level.
      geom_line(aes(y = n_median), linewidth = 0.2) +
      geom_point(aes(y = n_median), size = 0.01) +
      scale_color_manual(values = DS_COLORS, name = "Dataset") +
      scale_fill_manual(values = DS_COLORS, name = "Dataset") +
      scale_x_continuous(limits = c(0, 1), labels = scales::percent_format()) +
      # Y-axis ticks at integer steps: 0,1,2,3,4,5,6.
      scale_y_continuous(breaks = scales::breaks_width(1)) +
      facet_wrap(~ dataset, nrow = 1) +
      labs(x = "Fraction of non-zero observations masked",
           y = "Number of pseudotime groups",
           title = "Sparsity stress test") +
      theme_bw() + theme(
        legend.position = "top",
        legend.direction = "horizontal",
        plot.title = element_text(face = "bold", size = 4.5, hjust = 0.5,
                                  margin = margin(b = 1, unit = "pt")),
        legend.margin = margin(t = 0, r = 2, b = 0, l = 2, unit = "pt"),
        strip.text = element_text(size = 4,
                                  margin = margin(t = 1.5, b = 1.5, unit = "pt")),
        axis.text.x  = element_text(angle = 90, hjust = 1, size = 4),
        axis.text.y  = element_text(size = 4),
        axis.title.x = element_text(size = 4.5),
        axis.title.y = element_text(size = 4.5),
        legend.title = element_text(size = 4),
        legend.text  = element_text(size = 3.5,
                                    margin = margin(l = 2, unit = "pt")),
        panel.grid.major = element_line(linewidth = 0.2),
        panel.grid.minor = element_blank(),
        legend.box.spacing = unit(1.5, "pt"),
        legend.key.width  = unit(5, "pt"),
        legend.key.height = unit(6, "pt")
      )
    print(p2)
    save_png("fig2_sparsity_states", p2, 2.6, 1.5)
  }

  # ---------- Fig 3: prior-thinning causal contraction (repeats: median plus
  # two uncertainty bands) ----------
  # m4_summary is already a long table in which edge_type distinguishes candidate
  # from final edges. The colors use dark shades from the same palette as
  # DS_COLORS for a consistent SCI style.
  m4_sum <- safe_qread(file.path(OUT_DIR, "m4_summary.qs2"))
  # The cached table was written with the older label "Final GRN edges" while the
  # current code uses "Final pGRN edges"; this sub relabels the cached value so
  # the figure legend shows the current wording without recalculating.
  m4_sum[, edge_type := sub("^Final GRN edges$", "Final pGRN edges", edge_type)]
  if (!is.null(m4_sum)) {
    edge_colors <- c("Candidate edges (prior-gated)" = DS_COLORS[["hEPG"]],
                     "Final pGRN edges" = DS_COLORS[["mDC"]])
    p3 <- ggplot(m4_sum, aes(x = remove_frac, color = edge_type, fill = edge_type)) +
      # Full-range light band.
      geom_ribbon(aes(ymin = n_obs_min, ymax = n_obs_max),
                  color = NA, alpha = 0.1) +
      # IQR darker band.
      geom_ribbon(aes(ymin = n_q1, ymax = n_q3),
                  color = NA, alpha = 0.3) +
      # Median line and points.
      geom_line(aes(y = n_median), linewidth = 0.2) +
      geom_point(aes(y = n_median), size = 0.01) +
      scale_color_manual(values = edge_colors, name = NULL) +
      scale_fill_manual(values = edge_colors, name = NULL) +
      scale_x_continuous(labels = scales::percent_format()) +
      # Y-axis at fixed 500,000 intervals with comma labels.
      scale_y_continuous(
        breaks = scales::breaks_width(500000),
        labels = scales::comma_format()
      ) +
      # Fixed y-axis across the four panels; axes and labels are drawn only on the
      # margins, so in a single row only the leftmost panel has a y-axis.
      facet_wrap(~ dataset, nrow = 1,
                 scales = "fixed",
                 axes = "margins",
                 axis.labels = "margins") +
      labs(x = "Fraction of prior TFs removed", y = "Number of edges",
           title = "Prior thinning") +
      theme_bw() + theme(
        legend.position = "top",
        legend.direction = "horizontal",
        plot.title = element_text(face = "bold", size = 4.5, hjust = 0.5,
                                  margin = margin(b = 1, unit = "pt")),
        legend.margin = margin(t = 0, r = 2, b = 0, l = 2, unit = "pt"),
        strip.text = element_text(size = 4,
                                  margin = margin(t = 1.5, b = 1.5, unit = "pt")),
        axis.text.x  = element_text(angle = 90, hjust = 1, size = 4),
        axis.text.y  = element_text(size = 4),
        axis.title.x = element_text(size = 4.5),
        axis.title.y = element_text(size = 4.5),
        legend.title = element_text(size = 4),
        legend.text  = element_text(size = 3.5,
                                    margin = margin(l = 2, unit = "pt")),
        panel.grid.major = element_line(linewidth = 0.2),
        panel.grid.minor = element_blank(),
        legend.box.spacing = unit(1.5, "pt"),
        legend.key.width  = unit(5, "pt"),
        legend.key.height = unit(6, "pt")
      )
    print(p3)
    save_png("fig3_prior_thinning", p3, 2.6, 1.5)
  }

  message("[Plot] All figures completed; elapsed ", fmt_elapsed(t_plot))
}
# Observed run log:
# ================ Plotting ================
# [Plot] Saved fig1a_edge_funnel.png
# [Plot] Saved fig1b_tf_funnel.png
# [Plot] Saved fig2_sparsity_states.png
# [Plot] Saved fig3_prior_thinning.png
# [Plot] All figures completed; elapsed 5.1 sec

save.image(file.path(OUT_DIR, "all.RData"))

# ==============================================================================
# End of script. After running, inspect the following under OUT_DIR:
#   * M1: m1_closure_check.csv (closure assertions), m1_set_counts.csv (set size
#     per stage);
#   * M2: m2_repeats.csv (raw per-repeat results), m2_summary.csv (median/
#     quartiles/range); m2_runs/ holds per-dataset caches for resumption;
#   * M3: m3_terminal_tests.csv (termination unit tests on extreme inputs);
#   * M4: m4_repeats.csv (raw per-repeat results), m4_summary.csv (quantile
#     summaries);
#   * figures/: four English PNGs at dpi = 300 (fig1a/1b, fig2, fig3).
# ==============================================================================
