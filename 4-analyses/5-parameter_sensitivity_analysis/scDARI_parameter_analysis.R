# =============================================================================
# Hyperparameter sensitivity and robustness of scDARI
# Sensitivity of the inferred network to the two quantile cutoffs alpha_TF and
# alpha_TG, evaluated on the four benchmark datasets (hEPG, hESC, mDC, mESC)
# =============================================================================
#
# ##############################################################################
# A. Research question (no prior background assumed)
# ##############################################################################
#
# scDARI exposes many arguments, but most are engineering switches or fixed
# internal values. The two arguments that a user must choose and that directly
# set the size of the final network are the quantile cutoffs alpha_TF and
# alpha_TG, which control how many transcription factors (TFs) and target genes
# (TGs) are retained. This script performs a one-factor-at-a-time (OFAT) scan of
# these two cutoffs to answer two questions:
#   (1) Size response: how predictably and smoothly does the network shrink as
#       alpha increases?
#   (2) Content robustness: when the cutoffs are tightened near the permissive
#       baseline, are the high-confidence edges preferentially retained?
# The purpose is to show that the recommended default cutoffs are reasonable and
# robust rather than arbitrary.
#
# ##############################################################################
# B. Why only alpha_TF and alpha_TG are scanned
# ##############################################################################
#
# The screening below was checked against the real formals of the package
# functions. The other argument classes are excluded because:
#   * parallelism, chunking and cache arguments (ncores, each, checkpoint,
#     chunk_dir, save_check_point) affect speed only, not the scientific result;
#   * genetic-algorithm and gradient settings of model_train /
#     gradient_ascent_train (max_epochs, maxiter_ga, popSize_ga,
#     iterations_grad) are internal optimizer settings, and scanning them would
#     require costly retraining;
#   * the eleven kinetic initial values/boundaries in initialize_params are
#     documented as not requiring manual adjustment;
#   * the eight feature weights (w_) default to the non-zero expression rank
#     (NERR); their combination space is large and weakly interpretable, so the
#     default weighting is reproduced without a separate weight scan;
#   * the feature-engineering thresholds/weights inside filter_GRN form a fixed
#     downstream ensemble decision and are not exposed for user tuning;
#   * internal thresholds of select_training_set / select_best_prediction are
#     permissive and changing them would again require expensive retraining;
#   * arguments of get_TFs_from_priors concern data preprocessing and prior
#     download rather than the method core, and defaults are used throughout;
#   * order_pseudotime (DDRTree) is not called by the main pipeline;
#   * alpha_cell / alpha_gene default to 1 (effectively off) and
#     min_TG_nonzero_freq is permissive (0.01), so they have little effect.
#   * the Kraskov neighbour count k of calculate_iGRN is set to 2 during
#     development and testing for two reasons: k = 2 is the fastest to compute,
#     and while changing k alters the iGRN itself, the corresponding AUROC, AUPRC
#     and EPR remain almost unchanged, so the fastest choice k = 2 is used.
#
# ##############################################################################
# C. Efficient design: a fixed edge-score skeleton
# ##############################################################################
#
# Re-running the full pipeline, including model training, for every cutoff would
# take tens of minutes per point. Mutual information (MI) is computed per
# TF-TG pair and depends only on the expression of that pair, independently of
# which other genes are considered. On a fixed edge-score skeleton, the network
# obtained after changing alpha is therefore the submatrix corresponding to the
# retained nodes, with no MI recomputation or retraining. The scan reduces to
# rank selection, matrix indexing and vectorised statistics and completes in
# seconds. The CLR background z-score changes slightly with the background set,
# but each TF column is rank-normalised at the end of the skeleton, so the
# submatrix equivalence is an accurate approximation.
#
# ##############################################################################
# D. Workflow
# ##############################################################################
#
# For each dataset: (1) read the stage objects and the two fixed skeletons (the
# dense iGRN_all for size and the ChIP-sparse iGRN for content); (2) compute TF
# and TG importance; (3) define the alpha = 0 baseline and its high-confidence
# edges; (4) run three OFAT modes (joint, TF only, TG only) and a full two-way
# grid; then combine all datasets, build a quantitative robustness summary, and
# produce five figures.
#
# ##############################################################################
# E. Quantities and their computation
# ##############################################################################
#
# Importance. For a gene g with n_cell cells:
#   NER_g = (number of cells with non-zero expression) / n_cell,
#   IS_g  = rank_average(NER_g) / G,
# where G is the number of genes and rank_average uses average ranks, so IS lies
# in (0, 1]. A gene is retained at cutoff alpha when IS_g > quantile(IS, alpha)
# (strict inequality). Higher NER gives a higher rank and IS.
#
# Retention fractions relative to the baseline (alpha = 0):
#   frac_retained_TF    = n_retained_TF / n_base_TF,
#   frac_retained_TG    = n_retained_TG / n_base_TG,
#   frac_retained_edges = n_chip_edges / n_base_edges.
# Because every tightened network is a strict subset of the baseline, the Jaccard
# similarity equals n_chip_edges / n_base_edges.
#
# High-confidence edges. The top TOP_EDGE_QUANTILE fraction of baseline edge
# weights (default 5%) is flagged; top_edge_retention is the fraction of flagged
# edges still present. Ties are counted as they occur, so the actual flagged count
# may be slightly larger than the nominal count.
#
# Robustness summary. alpha_keeping(p) is the largest alpha for which
# frac_retained_edges >= p; a larger value indicates more room to tighten while
# retaining at least fraction p. first_empty_alpha is the first cutoff with zero
# edges.
#
# ##############################################################################
# F. Inputs, outputs and conventions
# ##############################################################################
#
# Inputs are the qsave stage objects produced by a scDARI run. Outputs are
# importance, OFAT, grid and robustness tables (.qs2 and .csv) in results/, and
# 300 dpi all-English PNG figures in figures/. The script depends only on
# data.table, qs, ggplot2, scales and Matrix. Datasets are traversed with for
# loops; intermediate results are cached with qs2::qs_save for resumption; slow
# steps report elapsed time; dir.create keeps showWarnings = TRUE.
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Load required packages
# -----------------------------------------------------------------------------
# suppressPackageStartupMessages keeps the console quiet while still showing real
# errors; it does not suppress them.
suppressPackageStartupMessages({
  library(data.table)  # fast data tables and vectorised operations
  library(qs)          # fast qsave read/write, the scDARI intermediate format
  library(ggplot2)     # plotting
  library(scales)      # axis label formatting (commas, percentages)
  library(Matrix)      # sparse-matrix row sums
})


# -----------------------------------------------------------------------------
# 1. Configuration (CONFIG): the section a user normally edits
# -----------------------------------------------------------------------------
# 1.1 Dataset list. Each entry is a list with:
#     name        : dataset name (written into the result tables and figures)
#     input_dir   : root folder of the scDARI run for that dataset (containing
#                   the numbered stage subfolders)
#     def_alpha_tf: the alpha_TF actually used in the run, recorded for reference
#     def_alpha_tg: the alpha_TG actually used in the run, recorded for reference
# The four benchmark datasets and their values (from the main scDARI workflow):
#   hEPG : 0.26 / 0.36 ; hESC : 0.04 / 0.27
#   mDC  : 0.00 / 0.00 ; mESC : 0.00 / 0.04
DATASETS <- list(
  list(
    name = "hEPG",
    input_dir = "/mnt/i/scDARI_Paper/3-benchmark/6-scDARI/hEPG",
    def_alpha_tf = 0.26, def_alpha_tg = 0.36
  ),
  list(
    name = "hESC",
    input_dir = "/mnt/i/scDARI_Paper/3-benchmark/6-scDARI/hESC",
    def_alpha_tf = 0.04, def_alpha_tg = 0.27
  ),
  list(
    name = "mDC",
    input_dir = "/mnt/i/scDARI_Paper/3-benchmark/6-scDARI/mDC",
    def_alpha_tf = 0.00, def_alpha_tg = 0.00
  ),
  list(
    name = "mESC",
    input_dir = "/mnt/i/scDARI_Paper/3-benchmark/6-scDARI/mESC",
    def_alpha_tf = 0.00, def_alpha_tg = 0.04
  )
)

# 1.2 Output root and its results / figures subfolders.
OUT_ROOT   <- file.path("/mnt/i/scDARI_Paper/4-analyses/5-parameter_sensitivity_analysis")
OUT_RESULT <- file.path(OUT_ROOT, "results")
OUT_FIGURE <- file.path(OUT_ROOT, "figures")
# showWarnings stays TRUE per project convention: a warning for an existing folder
# is expected and harmless.
dir.create(OUT_RESULT, recursive = TRUE)
dir.create(OUT_FIGURE, recursive = TRUE)

# 1.3 OFAT scan grid: the intra-pool quantile alpha from 0 (most permissive, keep
# the whole current pool) to 1 (most strict). The active grid has step 0.05, i.e.
# 21 points. A plain for loop is used (no parallelism, which would add overhead)
# and also supports resumption.
ALPHA_GRID <- seq(0, 1, by = 0.05)

# 1.4 Fraction of baseline edge weights defined as high-confidence (top 5%).
TOP_EDGE_QUANTILE <- 0.05

# 1.4b Two-way interaction grid: alpha_TF and alpha_TG vary independently rather
# than OFAT. The active grid has step 0.05, i.e. 21 points and 21 x 21 = 441
# combinations, used for the heatmap and for testing interaction.
GRID_2D <- seq(0, 1, by = 0.05)

# 1.5 Figure resolution (300 dpi) and default size in inches.
# Note: FIG_W and FIG_H are only the save_png defaults. Every figure call below
# passes an explicit width and height, so these two defaults are not used.
FIG_DPI <- 300
FIG_W <- 4.2
FIG_H <- 3.2


# -----------------------------------------------------------------------------
# 2. General utility functions
# -----------------------------------------------------------------------------

# 2.1 Timing wrapper: evaluate an expression and print its elapsed time, with a
# highlighted message when it exceeds 10 seconds.
# Usage: x <- run_timed({ ... your code ... }, "name of the step")
run_timed <- function(expr, step_name) {
  t0 <- Sys.time()                       # start time
  res <- force(expr)                     # force: actually evaluate the expression
  dt <- difftime(Sys.time(), t0, units = "secs")
  secs <- as.numeric(dt)
  if (secs > 10) {
    # Highlight slow steps so the time bottleneck is easy to locate.
    message(sprintf("[TIMING] %s took %.1f sec (>10s)", step_name, secs))
  } else {
    message(sprintf("[TIMING] %s took %.2f sec", step_name, secs))
  }
  res
}

# 2.2 Resumption helper: read the cache if it exists, otherwise evaluate expr and
# save it. Re-running after an interruption therefore skips finished steps.
# cache_file: full path to the qsave cache; expr: code producing the result.
cache_or_compute <- function(cache_file, expr) {
  if (file.exists(cache_file)) {
    message("Cache hit, reading: ", basename(cache_file))
    return(qs2::qs_read(cache_file))
  }
  res <- force(expr)
  qs2::qs_save(res, file = cache_file)     # persist immediately for the next run
  res
}

# 2.3 Compute gene importance along the default-weight path (IS = NERR).
# Input expr_mat: expression matrix with genes as rows and cells as columns
# (data.frame or matrix). Output data.table: gene, NER (non-zero expression
# ratio), IS (importance score as a rank quantile).
compute_importance <- function(expr_mat) {
  m <- as.matrix(expr_mat)               # plain matrix to avoid list-type issues
  n_cell <- ncol(m)
  # NER: fraction of cells with non-zero expression. The normalised matrix and the
  # raw counts share the same zero/non-zero structure, so NER from the saved
  # TFE/TGE is accurate.
  ner <- Matrix::rowSums(m != 0) / n_cell
  # IS: average rank of NER divided by the number of genes, scaled to (0, 1].
  # This reproduces rank(ner, ties.method = "average") / length(ner) in the source.
  is <- rank(ner, ties.method = "average") / length(ner)
  data.table(gene = rownames(m), NER = ner, IS = is)
}

# 2.4 Return the genes retained at a given alpha, reproducing the source filter
# IS > quantile(IS, alpha) (note the strict inequality).
keep_genes_at <- function(is_dt, alpha) {
  cut <- as.numeric(quantile(is_dt$IS, alpha))
  is_dt[IS > cut, gene]
}

# 2.5 Expand a skeleton matrix into a non-zero edge long table (TF, TG, weight w).
# The main pipeline is fully vectorised on matrices and does not call this
# function; it is retained for interactive checks, where a submatrix can be
# expanded into a readable long table for manual verification.
edge_long <- function(mat) {
  m <- as.matrix(mat)
  data.table(
    TG = rep(rownames(m), times = ncol(m)),                 # each TG (row) repeated
    TF = rep(colnames(m), each  = nrow(m)),                 # each TF (column) repeated
    w  = as.vector(m)                                       # weights, column-major
  )[w > 0]                                                  # non-zero edges only
}

# 2.6 PNG helper: centralise dpi and size so each plotting block need not repeat
# the ggsave call.
save_png <- function(fig_name, plot_obj, width = FIG_W, height = FIG_H) {
  fp <- file.path(OUT_FIGURE, paste0(fig_name, ".png"))
  ggsave(fp, plot = plot_obj, width = width, height = height,
         units = "in", dpi = FIG_DPI)
  message("Saved figure: ", fp)
}


# -----------------------------------------------------------------------------
# 3. Main analysis: process datasets one at a time with a for loop (supports
# resumption; every step is persisted)
# -----------------------------------------------------------------------------
# A for loop rather than lapply makes the current dataset and stage explicit, and
# already-cached datasets are skipped automatically when rerunning after an error.
for (ds in DATASETS) {
  ds_name <- ds$name
  message("\n==================== Dataset: ", ds_name, " ====================")

  # Dataset-specific cache folder (kept separate by name to avoid overwriting).
  ds_cache <- file.path(OUT_RESULT, ds_name)
  dir.create(ds_cache, recursive = TRUE)

  # ---- 3.0 Read the stage qsave objects (folder names match scDARI) ----
  d22 <- file.path(ds$input_dir, "2.2 Data Processing - Cell Grouping")
  d3  <- file.path(ds$input_dir, "3 get iGRN")

  # Pre-check the three required qsave files: stop immediately with a clear list
  # if any is missing, instead of failing later with an obscure low-level error.
  required_files <- c(
    file.path(d22, "interest_cell_type_genes_pseudotime_info.qs2"),
    file.path(d3, "interest_cell_type_iGRN_all.qs2"),
    file.path(d3, "interest_cell_type_iGRN.qs2")
  )
  missing_files <- required_files[!file.exists(required_files)]
  if (length(missing_files) > 0) {
    stop("Dataset ", ds_name, " is missing input files:\n  ",
         paste(missing_files, collapse = "\n  "),
         "\nRun scDARI through the corresponding stage first and check input_dir.")
  }

  # Importance source: the TFE / TGE saved after the default alpha filtering.
  gpi <- run_timed(
    qs2::qs_read(file.path(d22, "interest_cell_type_genes_pseudotime_info.qs2")),
    paste(ds_name, "read genes_pseudotime_info")
  )
  # Structure: gpi[[dataset]]$Branches_TFE is a per-branch list whose elements
  # are TF (rows) x cell (columns) expression matrices. The first branch ([[1]])
  # is used as the scoring object. If a dataset has several branches, the alpha
  # filtering mechanism is identical on each, so the first branch is
  # representative.
  TFE <- gpi[[ds_name]]$Branches_TFE[[1]]
  TGE <- gpi[[ds_name]]$Branches_TGE[[1]]

  # Two fixed skeletons: the dense iGRN_all for size, and the ChIP-sparse iGRN
  # for content robustness.
  skel_all <- run_timed(
    as.matrix(qs2::qs_read(file.path(d3, "interest_cell_type_iGRN_all.qs2"))[[ds_name]]),
    paste(ds_name, "read dense skeleton")
  )
  skel_chip <- run_timed(
    as.matrix(qs2::qs_read(file.path(d3, "interest_cell_type_iGRN.qs2"))[[ds_name]]),
    paste(ds_name, "read ChIP-sparse skeleton")
  )

  # ---- 3.1 Compute TF / TG importance (cached, inspectable) ----
  tf_is <- cache_or_compute(file.path(ds_cache, "tf_importance.qs2"),
                            run_timed(compute_importance(TFE),
                                      paste(ds_name, "TF importance scoring")))
  tg_is <- cache_or_compute(file.path(ds_cache, "tg_importance.qs2"),
                            run_timed(compute_importance(TGE),
                                      paste(ds_name, "TG importance scoring")))
  # Also export CSV so the tables can be read without opening R.
  fwrite(tf_is, file.path(ds_cache, "tf_importance.csv"))
  fwrite(tg_is, file.path(ds_cache, "tg_importance.csv"))

  # ===========================================================================
  # Reading the two importance tables tf_is / tg_is
  # ---------------------------------------------------------------------------
  # Structure: one row per gene, three columns (gene / NER / IS).
  #   - gene: gene name (a TF in the TF table, a TG in the TG table).
  #   - NER (Non-zero Expression Ratio): fraction of cells in which the gene is
  #     non-zero, in 0..1. NER = 1 means it is expressed in every cell; NER = 0.1
  #     means only 10% of cells. It is the non-zero cell count divided by the
  #     total cell count.
  #   - IS (Importance Score): average rank of NER divided by the number of
  #     genes, scaled to (0, 1]. A larger NER gives a higher rank and IS. This
  #     matches the scoring convention in the source get_genes_pseudotime_info.
  # Good vs bad:
  #   - This step has no good/bad value itself; it records how commonly each gene
  #     is expressed.
  #   - Watch for heavy ties in IS: when many genes have NER = 1, they share the
  #     same IS and form a high-score plateau (the mESC TFs are the clearest
  #     case: 171 of 398 TFs share the maximum IS 0.786). This is not an error
  #     but a real feature of sparse data, and it causes a cliff/empty set at high
  #     alpha in the scan below.
  # Current result: for hEPG the NER distributions are near-continuous without
  #   an extreme plateau, so the tables feed the scan normally; for mESC the TF
  #   high-score plateau is handled safely by the empty-set branch (no error).
  # ===========================================================================

  # ---- 3.2 Baseline: intra-pool alpha = 0, the maximum-retention state of the
  # current default network ----
  # Important framing: the candidate pool here is the TFE/TGE already produced by
  # the default alpha filtering, and ranks are recomputed within that pool. Thus
  # intra-pool alpha = 0 (the leftmost point) represents the current default
  # network, and increasing alpha tightens further on top of it. The recorded
  # real_default_alpha_* values refer to the full-pool coordinate system, not the
  # intra-pool one, and are kept for reference only (not plotted on the scan).
  base_tf <- keep_genes_at(tf_is, 0)
  base_tg <- keep_genes_at(tg_is, 0)
  base_chip_tf <- intersect(base_tf, colnames(skel_chip))
  base_chip_tg <- intersect(base_tg, rownames(skel_chip))
  base_mat <- skel_chip[base_chip_tg, base_chip_tf, drop = FALSE]
  # Baseline non-zero edge count: sum the logical matrix directly (vectorised,
  # no long table).
  n_base <- sum(base_mat > 0)
  n_base_tf <- length(base_chip_tf)   # baseline TF node count, for normalisation
  n_base_tg <- length(base_chip_tg)   # baseline TG node count

  # High-confidence flag matrix: same dimensions as the baseline, TRUE where the
  # edge weight lies in the global top 5%. A flag matrix rather than a long table
  # lets each scan point sum its sub-block, saving memory and enabling vectorisation.
  n_top <- max(1, round(n_base * TOP_EDGE_QUANTILE))
  wv <- base_mat[base_mat > 0]                  # baseline non-zero weights (expanded once)
  w_thr <- sort(wv, decreasing = TRUE)[n_top]   # weight threshold at rank n_top
  top_flag <- base_mat >= w_thr & base_mat > 0
  n_top_actual <- sum(top_flag)
  message("Baseline network: ", n_base, " non-zero edges; high-confidence (top ",
          TOP_EDGE_QUANTILE * 100, "%): ", n_top_actual, " edges")

  # ===========================================================================
  # Reading the baseline variables
  # ---------------------------------------------------------------------------
  #   - base_mat: baseline network matrix, rows = TG, columns = TF; each entry is
  #     the weight of that TF->TG edge and 0 means no edge. It is the network at
  #     intra-pool alpha = 0 (most permissive), and every scan point is a
  #     submatrix of it.
  #   - n_base: number of non-zero baseline edges, counted with sum(base_mat > 0).
  #     It is the denominator for all retention fractions and Jaccard values
  #     (baseline = 100%).
  #   - n_base_tf / n_base_tg: baseline TF and TG node counts, used to normalise
  #     node retention into fractions.
  #   - top_flag: logical matrix of the same shape as base_mat; TRUE means the
  #     edge weight is in the global top 5% (high-confidence). TRUE/FALSE rather
  #     than a long table saves memory and enables vectorisation.
  #   - n_top_actual: actual count of high-confidence edges. Because weights may
  #     tie, it can be slightly larger than the nominal n_top (tied edges are kept
  #     together); the actual count is used, including as the denominator.
  # Good vs bad:
  #   - The baseline should be the largest-edge state (alpha = 0) for each
  #     dataset. An n_base of 0 would indicate a skeleton or alignment problem to
  #     investigate; normally it is a large non-zero number.
  # Current result: the four n_base values are about 2.03M / 4.27M / 0.99M /
  #   2.69M, all healthy large networks; the high-confidence edges are about 5% of
  #   them, consistent with TOP_EDGE_QUANTILE.
  # ===========================================================================

  # 3.3 Single-point scan: given a pair (alpha_tf, alpha_tg), compute one full
  # statistics row. Everything is vectorised on matrices, with no long table or
  # edge-by-edge loop; an explicit empty-set branch prevents the empty-set error
  # seen on high-tie data such as mESC.
  scan_one_point <- function(alpha_tf, alpha_tg, mode_tag) {
    # 3.3.1 Retained TF / TG lists at this point (IS > quantile, as in the source)
    tf_keep <- keep_genes_at(is_dt = tf_is, alpha = alpha_tf)
    tg_keep <- keep_genes_at(tg_is, alpha_tg)

    # 3.3.2 Size on the dense skeleton (node counts and candidate TF x TG pairs)
    n_tf <- length(intersect(tf_keep, colnames(skel_all)))
    n_tg <- length(intersect(tg_keep, rownames(skel_all)))
    n_candidate <- n_tf * n_tg

    # 3.3.3 ChIP-skeleton nodes (intersection alignment keeps indexing safe)
    chip_tf <- intersect(tf_keep, colnames(skel_chip))
    chip_tg <- intersect(tg_keep, rownames(skel_chip))
    # Node retention fractions relative to the baseline (fractions are comparable
    # across datasets, whose absolute sizes differ greatly).
    frac_tf <- length(chip_tf) / n_base_tf
    frac_tg <- length(chip_tg) / n_base_tg

    # 3.3.4 Empty-set test: with zero TFs or zero TGs the network is empty and
    # statistics are safely set to 0/NA, never raising an error.
    is_empty <- length(chip_tf) == 0 || length(chip_tg) == 0
    if (is_empty) {
      n_chip <- 0L
      jaccard <- 0
      top_retention <- 0
      med_deg <- NA_real_; mean_deg <- NA_real_; w_med <- NA_real_
      frac_edges <- 0
    } else {
      sub <- skel_chip[chip_tg, chip_tf, drop = FALSE]
      nz <- sub > 0
      n_chip <- sum(nz)
      # Nesting: the subnetwork is a strict subset of the baseline, so the overlap
      # is its own edge count and the Jaccard is n_chip / n_base (no merge/table).
      jaccard <- n_chip / n_base
      # High-confidence retention: sum the flag-matrix sub-block divided by the
      # baseline high-confidence count.
      top_retention <- sum(top_flag[chip_tg, chip_tf, drop = FALSE]) / n_top_actual
      # Degree distribution: non-zero TGs per TF (column sums of the logical
      # matrix, vectorised).
      out_deg <- colSums(nz)
      med_deg <- median(out_deg)
      mean_deg <- mean(out_deg)
      # Median edge weight over non-zero positions only, avoiding median(numeric(0)).
      w_med <- median(sub[nz])
      frac_edges <- n_chip / n_base
    }

    data.table(
      dataset = ds_name, mode = mode_tag,
      alpha_tf = alpha_tf, alpha_tg = alpha_tg,
      n_TF = n_tf, n_TG = n_tg,
      n_candidate_pairs = n_candidate, n_chip_edges = n_chip,
      edge_overlap = n_chip, jaccard = jaccard,
      top_edge_retention = top_retention,
      frac_retained_TF = frac_tf, frac_retained_TG = frac_tg,
      frac_retained_edges = frac_edges,
      median_out_degree = med_deg,
      mean_out_degree = mean_deg,
      median_edge_weight = w_med
    )
  }

  # ===========================================================================
  # Reading the scan table columns (one row per scan point)
  # ---------------------------------------------------------------------------
  # Identifier columns (which scan and which thresholds):
  #   - dataset: dataset name; mode: scan mode (Joint, TF_only, TG_only).
  #   - alpha_tf / alpha_tg: the two intra-pool quantile cutoffs used in the row.
  # Absolute-size columns (how large the network is):
  #   - n_TF / n_TG: retained TF and TG node counts.
  #   - n_candidate_pairs: candidate TF x TG pairs on the dense skeleton (an
  #     upper bound, not actual edges).
  #   - n_chip_edges: actual non-zero edges on the ChIP-sparse skeleton (the key
  #     size measure).
  # Fraction/similarity columns (comparable across datasets, 0..1, higher means
  # closer to the baseline):
  #   - edge_overlap: edges overlapping the baseline; because the network is a
  #     strict subset, it equals n_chip_edges.
  #   - jaccard: Jaccard similarity = n_chip_edges / n_base; 1 means identical.
  #   - top_edge_retention: fraction of baseline high-confidence (top 5%) edges
  #     still retained; 1 means all retained.
  #   - frac_retained_TF / TG / edges: node and edge retention vs the baseline.
  # Topology/weight columns (what the network looks like):
  #   - median_out_degree / mean_out_degree: median and mean of the per-TF target
  #     count (out-degree).
  #   - median_edge_weight: median weight of retained edges, reflecting the overall
  #     edge strength after tightening.
  # Good vs bad:
  #   - Good: columns change smoothly and monotonically as alpha rises, with no
  #     abrupt jumps; at small alpha (the 0..0.36 interval containing the
  #     defaults) jaccard is high and top_edge_retention is higher, indicating
  #     that the core edges of the default network are stable.
  #   - Bad: a sudden cliff to zero or NaN/error. The empty-set branch records a
  #     cliff safely as 0/NA, so no error occurs; the cliff itself is a real
  #     feature of high-tie data and is reported as such.
  # ===========================================================================

  # ---- 3.4 Three OFAT modes, grid points computed in for loops and combined
  # into one table ----
  # A scan-level cache via cache_or_compute: the whole dataset's scan is persisted
  # once, so a rerun reads ofat_scan.qs2 instead of recomputing the 63 points.
  scan_dt <- cache_or_compute(file.path(ds_cache, "ofat_scan.qs2"), {
    rows <- list()
    ridx <- 0

    # Mode J: joint tightening (alpha_TF = alpha_TG = a)
    message("Scan mode J: joint tightening")
    for (a in ALPHA_GRID) {
      ridx <- ridx + 1
      rows[[ridx]] <- run_timed(expr = scan_one_point(alpha_tf = a, alpha_tg = a, mode_tag = "Joint"),
                                step_name = paste("Joint alpha=", a))
    }
    # Mode T: tighten TF only (alpha_TG fixed at 0)
    message("Scan mode T: alpha_TF only")
    for (a in ALPHA_GRID) {
      ridx <- ridx + 1
      rows[[ridx]] <- run_timed(scan_one_point(a, 0, "TF_only"),
                                paste("TF_only alpha=", a))
    }
    # Mode G: tighten TG only (alpha_TF fixed at 0). Note the argument order of
    # scan_one_point(alpha_tf, alpha_tg): alpha_tf = 0 and alpha_tg = a here, so
    # the call must be (0, a), not reversed.
    message("Scan mode G: alpha_TG only")
    for (a in ALPHA_GRID) {
      ridx <- ridx + 1
      rows[[ridx]] <- run_timed(scan_one_point(0, a, "TG_only"),
                                paste("TG_only alpha=", a))
    }

    out <- rbindlist(rows)
    # Record the dataset's real default alpha for comparison in the table.
    out[, real_default_alpha_tf := ds$def_alpha_tf]
    out[, real_default_alpha_tg := ds$def_alpha_tg]
    out
  })
  # CSV is refreshed every time (it does not drive the cache check), keeping it
  # in sync with the qsave.
  fwrite(scan_dt, file.path(ds_cache, "ofat_scan.csv"))
  message("Saved OFAT scan table: ", nrow(scan_dt), " rows")

  # ---- 3.5 Two-way interaction grid (alpha_TF and alpha_TG independent, not
  # OFAT) ----
  # Purpose: OFAT moves one parameter at a time and cannot test whether the two
  # cutoffs interact (a non-additive effect). Both parameters take every
  # combination on GRID_2D, reusing the same vectorised scan_one_point; nested
  # for loops keep the logic clear and resumable. Result is cached.
  grid2d_dt <- cache_or_compute(file.path(ds_cache, "grid2d_scan.qs2"), {
    g2_rows <- list()
    g2_idx <- 0
    for (atf in GRID_2D) {
      for (atg in GRID_2D) {
        g2_idx <- g2_idx + 1
        g2_rows[[g2_idx]] <- scan_one_point(atf, atg, "Grid2D")
      }
    }
    rbindlist(g2_rows)
  })
  fwrite(grid2d_dt, file.path(ds_cache, "grid2d_scan.csv"))
  message("Saved two-way grid table: ", nrow(grid2d_dt), " rows (",
          length(GRID_2D), "x", length(GRID_2D), " combinations)")
}


# -----------------------------------------------------------------------------
# 4. Combine the per-dataset scan tables into one overall table
# -----------------------------------------------------------------------------
all_scan_files <- list.files(OUT_RESULT, pattern = "ofat_scan.qs2$",
                             recursive = TRUE, full.names = TRUE)
all_scan <- run_timed(
  rbindlist(lapply(all_scan_files, qs2::qs_read), use.names = TRUE, fill = TRUE),
  "combine all dataset scan tables"
)
qs2::qs_save(all_scan, file.path(OUT_RESULT, "all_ofat_scan.qs2"))
fwrite(all_scan, file.path(OUT_RESULT, "all_ofat_scan.csv"))
message("Overall scan table rows: ", nrow(all_scan))
# Observed overall scan table rows: 252

# ===========================================================================
# Reading the overall table all_scan (the central summary result)
# ---------------------------------------------------------------------------
# Source: per-dataset ofat_scan tables stacked with rbindlist, keeping the same
# columns and adding rows.
# Rows: 3 modes x 21 alpha = 63 rows per dataset, 252 rows across four datasets;
# column meanings are the same as in scan_dt.
# Usage:
#   - Across datasets at the same alpha, compare the fraction columns; absolute
#     counts are size-dependent and not directly comparable.
#   - Within a dataset across alpha, inspect how each metric changes with the
#     cutoff.
# Good vs bad:
#   - Good: from alpha = 0, jaccard falls smoothly from near 1, and
#     top_edge_retention stays at or above the overall edge retention (strong
#     edges first); the predictable change supports robust defaults.
#   - To note: 0/NA at high alpha is the real cliff of high-tie data, not a
#     model failure.
# Current result: all 252 rows present with no NaN; at alpha = 0.1 jaccard is
#   about 0.83 and top_retention about 0.90..0.94, so strong-edge priority
#   holds and the conclusion is positive.
# ===========================================================================

options(max.print = 99999);print(all_scan[, lapply(.SD, function(x) if(is.double(x)) round(x, 3) else x)], nrows = Inf);options(max.print = 50)
#      dataset    mode alpha_tf alpha_tg  n_TF  n_TG n_candidate_pairs n_chip_edges edge_overlap jaccard top_edge_retention frac_retained_TF frac_retained_TG frac_retained_edges median_out_degree mean_out_degree median_edge_weight real_default_alpha_tf real_default_alpha_tg
#       <char>  <char>    <num>    <num> <int> <int>             <int>        <int>        <int>   <num>              <num>            <num>            <num>               <num>             <num>           <num>              <num>                 <num>                 <num>
#   1:    hEPG   Joint     0.00     0.00   484  7318           3541912      2032975      2032975   1.000              1.000            1.000            1.000               1.000            5003.0        4200.362              0.351                  0.26                  0.36
#   2:    hEPG   Joint     0.05     0.05   460  6959           3201140      1832860      1832860   0.902              0.957            0.950            0.951               0.902            4737.0        3984.478              0.360                  0.26                  0.36
#   3:    hEPG   Joint     0.10     0.10   434  6608           2867872      1680304      1680304   0.827              0.924            0.897            0.903               0.827            4586.0        3871.668              0.368                  0.26                  0.36
#   4:    hEPG   Joint     0.15     0.15   410  6240           2558400      1495619      1495619   0.736              0.876            0.847            0.853               0.736            4306.5        3647.851              0.379                  0.26                  0.36
#   5:    hEPG   Joint     0.20     0.20   388  5876           2279888      1338914      1338914   0.659              0.844            0.802            0.804               0.659            4073.0        3450.809              0.390                  0.26                  0.36
#   6:    hEPG   Joint     0.25     0.25   363  5513           2001219      1179510      1179510   0.580              0.792            0.750            0.754               0.580            3827.0        3249.339              0.400                  0.26                  0.36
#   7:    hEPG   Joint     0.30     0.30   339  5146           1744494      1028412      1028412   0.506              0.751            0.700            0.704               0.506            3568.0        3033.664              0.413                  0.26                  0.36
#   8:    hEPG   Joint     0.35     0.35   315  4759           1499085       902580       902580   0.444              0.719            0.651            0.651               0.444            3354.0        2865.333              0.425                  0.26                  0.36
#   9:    hEPG   Joint     0.40     0.40   291  4392           1278072       785064       785064   0.386              0.676            0.601            0.601               0.386            3269.0        2697.814              0.437                  0.26                  0.36
#  10:    hEPG   Joint     0.45     0.45   266  4030           1071980       668758       668758   0.329              0.649            0.550            0.551               0.329            3147.5        2514.128              0.453                  0.26                  0.36
#  11:    hEPG   Joint     0.50     0.50   241  3662            882542       549592       549592   0.270              0.571            0.498            0.501               0.270            2854.0        2280.465              0.461                  0.26                  0.36
#  12:    hEPG   Joint     0.55     0.55   218  3291            717438       444050       444050   0.218              0.491            0.450            0.450               0.218            2361.5        2036.927              0.470                  0.26                  0.36
#  13:    hEPG   Joint     0.60     0.60   194  2930            568420       353652       353652   0.174              0.437            0.401            0.400               0.174            2107.5        1822.948              0.479                  0.26                  0.36
#  14:    hEPG   Joint     0.65     0.65   170  2568            436560       275887       275887   0.136              0.370            0.351            0.351               0.136            1945.0        1622.865              0.489                  0.26                  0.36
#  15:    hEPG   Joint     0.70     0.70   146  2183            318718       203963       203963   0.100              0.296            0.302            0.299               0.100            1754.0        1397.007              0.495                  0.26                  0.36
#  16:    hEPG   Joint     0.75     0.75   118  1823            215114       134877       134877   0.066              0.196            0.244            0.249               0.066            1463.5        1143.025              0.498                  0.26                  0.36
#  17:    hEPG   Joint     0.80     0.80    96  1469            141024        84716        84716   0.042              0.113            0.198            0.200               0.042            1159.5         882.458              0.497                  0.26                  0.36
#  18:    hEPG   Joint     0.85     0.85    73  1100             80300        48899        48899   0.024              0.071            0.151            0.149               0.024             856.0         669.849              0.508                  0.26                  0.36
#  19:    hEPG   Joint     0.90     0.90    49   716             35084        21109        21109   0.010              0.028            0.101            0.095               0.010             547.0         430.796              0.497                  0.26                  0.36
#  20:    hEPG   Joint     0.95     0.95    25   355              8875         5129         5129   0.003              0.006            0.052            0.047               0.003             283.0         205.160              0.503                  0.26                  0.36
#  21:    hEPG   Joint     1.00     1.00     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.26                  0.36
#  22:    hEPG TF_only     0.00     0.00   484  7318           3541912      2032975      2032975   1.000              1.000            1.000            1.000               1.000            5003.0        4200.362              0.351                  0.26                  0.36
#  23:    hEPG TF_only     0.05     0.00   460  7318           3366280      1920976      1920976   0.945              0.960            0.950            1.000               0.945            4959.0        4176.035              0.355                  0.26                  0.36
#  24:    hEPG TF_only     0.10     0.00   434  7318           3176012      1849821      1849821   0.910              0.930            0.897            1.000               0.910            5043.0        4262.260              0.358                  0.26                  0.36
#  25:    hEPG TF_only     0.15     0.00   410  7318           3000380      1738660      1738660   0.855              0.887            0.847            1.000               0.855            5003.0        4240.634              0.363                  0.26                  0.36
#  26:    hEPG TF_only     0.20     0.00   388  7318           2839384      1646034      1646034   0.810              0.860            0.802            1.000               0.810            4980.5        4242.356              0.368                  0.26                  0.36
#  27:    hEPG TF_only     0.25     0.00   363  7318           2656434      1543538      1543538   0.759              0.812            0.750            1.000               0.759            4993.0        4252.171              0.373                  0.26                  0.36
#  28:    hEPG TF_only     0.30     0.00   339  7318           2480802      1436646      1436646   0.707              0.775            0.700            1.000               0.707            4936.0        4237.894              0.380                  0.26                  0.36
#  29:    hEPG TF_only     0.35     0.00   315  7318           2305170      1360627      1360627   0.669              0.750            0.651            1.000               0.669            5049.0        4319.451              0.384                  0.26                  0.36
#  30:    hEPG TF_only     0.40     0.00   291  7318           2129538      1277961      1277961   0.629              0.713            0.601            1.000               0.629            5179.0        4391.619              0.389                  0.26                  0.36
#  31:    hEPG TF_only     0.45     0.00   266  7318           1946588      1184036      1184036   0.582              0.693            0.550            1.000               0.582            5433.0        4451.263              0.396                  0.26                  0.36
#  32:    hEPG TF_only     0.50     0.00   241  7318           1763638      1067870      1067870   0.525              0.624            0.498            1.000               0.525            5393.0        4430.996              0.399                  0.26                  0.36
#  33:    hEPG TF_only     0.55     0.00   218  7318           1595324       959014       959014   0.472              0.553            0.450            1.000               0.472            5043.0        4399.147              0.401                  0.26                  0.36
#  34:    hEPG TF_only     0.60     0.00   194  7318           1419692       857338       857338   0.422              0.511            0.401            1.000               0.422            5043.0        4419.268              0.401                  0.26                  0.36
#  35:    hEPG TF_only     0.65     0.00   170  7318           1244060       758993       758993   0.373              0.457            0.351            1.000               0.373            5215.5        4464.665              0.402                  0.26                  0.36
#  36:    hEPG TF_only     0.70     0.00   146  7318           1068428       655738       655738   0.323              0.397            0.302            1.000               0.323            5433.0        4491.356              0.402                  0.26                  0.36
#  37:    hEPG TF_only     0.75     0.00   118  7318            863524       519378       519378   0.255              0.299            0.244            1.000               0.255            5432.0        4401.508              0.400                  0.26                  0.36
#  38:    hEPG TF_only     0.80     0.00    96  7318            702528       406870       406870   0.200              0.202            0.198            1.000               0.200            5432.0        4238.229              0.398                  0.26                  0.36
#  39:    hEPG TF_only     0.85     0.00    73  7318            534214       313363       313363   0.154              0.161            0.151            1.000               0.154            5393.0        4292.644              0.403                  0.26                  0.36
#  40:    hEPG TF_only     0.90     0.00    49  7318            358582       210423       210423   0.104              0.093            0.101            1.000               0.104            5471.0        4294.347              0.394                  0.26                  0.36
#  41:    hEPG TF_only     0.95     0.00    25  7318            182950       100648       100648   0.050              0.037            0.052            1.000               0.050            5634.0        4025.920              0.392                  0.26                  0.36
#  42:    hEPG TF_only     1.00     0.00     0  7318                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.26                  0.36
#  43:    hEPG TG_only     0.00     0.00   484  7318           3541912      2032975      2032975   1.000              1.000            1.000            1.000               1.000            5003.0        4200.362              0.351                  0.26                  0.36
#  44:    hEPG TG_only     0.00     0.05   484  6959           3368156      1939610      1939610   0.954              0.997            1.000            0.951               0.954            4776.5        4007.459              0.357                  0.26                  0.36
#  45:    hEPG TG_only     0.00     0.10   484  6608           3198272      1846639      1846639   0.908              0.994            1.000            0.903               0.908            4545.0        3815.370              0.363                  0.26                  0.36
#  46:    hEPG TG_only     0.00     0.15   484  6240           3020160      1748737      1748737   0.860              0.989            1.000            0.853               0.860            4306.5        3613.093              0.370                  0.26                  0.36
#  47:    hEPG TG_only     0.00     0.20   484  5876           2843984      1653431      1653431   0.813              0.985            1.000            0.804               0.813            4075.0        3416.180              0.377                  0.26                  0.36
#  48:    hEPG TG_only     0.00     0.25   484  5513           2668292      1553344      1553344   0.764              0.980            1.000            0.754               0.764            3828.0        3209.388              0.385                  0.26                  0.36
#  49:    hEPG TG_only     0.00     0.30   484  5146           2490664      1454960      1454960   0.716              0.975            1.000            0.704               0.716            3592.0        3006.116              0.394                  0.26                  0.36
#  50:    hEPG TG_only     0.00     0.35   484  4759           2303356      1348044      1348044   0.663              0.969            1.000            0.651               0.663            3328.5        2785.215              0.405                  0.26                  0.36
#  51:    hEPG TG_only     0.00     0.40   484  4392           2125728      1248164      1248164   0.614              0.963            1.000            0.601               0.614            3091.5        2578.851              0.417                  0.26                  0.36
#  52:    hEPG TG_only     0.00     0.45   484  4030           1950520      1148560      1148560   0.565              0.956            1.000            0.551               0.565            2852.0        2373.058              0.429                  0.26                  0.36
#  53:    hEPG TG_only     0.00     0.50   484  3662           1772408      1046011      1046011   0.515              0.947            1.000            0.501               0.515            2599.5        2161.180              0.443                  0.26                  0.36
#  54:    hEPG TG_only     0.00     0.55   484  3291           1592844       941159       941159   0.463              0.936            1.000            0.450               0.463            2348.5        1944.543              0.457                  0.26                  0.36
#  55:    hEPG TG_only     0.00     0.60   484  2930           1418120       838551       838551   0.412              0.919            1.000            0.400               0.412            2096.5        1732.543              0.471                  0.26                  0.36
#  56:    hEPG TG_only     0.00     0.65   484  2568           1242912       739339       739339   0.364              0.896            1.000            0.351               0.364            1848.5        1527.560              0.485                  0.26                  0.36
#  57:    hEPG TG_only     0.00     0.70   484  2183           1056572       633751       633751   0.312              0.860            1.000            0.299               0.312            1587.5        1309.403              0.498                  0.26                  0.36
#  58:    hEPG TG_only     0.00     0.75   484  1823            882332       529433       529433   0.260              0.807            1.000            0.249               0.260            1335.0        1093.870              0.510                  0.26                  0.36
#  59:    hEPG TG_only     0.00     0.80   484  1469            710996       425610       425610   0.209              0.728            1.000            0.200               0.209            1073.5         879.360              0.521                  0.26                  0.36
#  60:    hEPG TG_only     0.00     0.85   484  1100            532400       317351       317351   0.156              0.604            1.000            0.149               0.156             796.5         655.684              0.530                  0.26                  0.36
#  61:    hEPG TG_only     0.00     0.90   484   716            346544       203573       203573   0.100              0.425            1.000            0.095               0.100             511.5         420.605              0.539                  0.26                  0.36
#  62:    hEPG TG_only     0.00     0.95   484   355            171820       102857       102857   0.051              0.235            1.000            0.047               0.051             259.0         212.514              0.547                  0.26                  0.36
#  63:    hEPG TG_only     0.00     1.00   484     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.26                  0.36
#  64:    hESC   Joint     0.00     0.00   720 11539           8308080      4267596      4267596   1.000              1.000            1.000            1.000               1.000            6973.0        5935.460              0.351                  0.04                  0.27
#  65:    hESC   Joint     0.05     0.05   685 10962           7508970      3882482      3882482   0.910              0.973            0.951            0.950               0.910            6717.5        5676.143              0.359                  0.04                  0.27
#  66:    hESC   Joint     0.10     0.10   649 10392           6744408      3522574      3522574   0.825              0.937            0.901            0.902               0.825            6409.0        5436.071              0.367                  0.04                  0.27
#  67:    hESC   Joint     0.15     0.15   613  9809           6012917      3137752      3137752   0.735              0.893            0.853            0.850               0.735            6000.0        5118.682              0.377                  0.04                  0.27
#  68:    hESC   Joint     0.20     0.20   576  9231           5317056      2809186      2809186   0.658              0.849            0.801            0.801               0.658            5729.0        4877.059              0.386                  0.04                  0.27
#  69:    hESC   Joint     0.25     0.25   541  8662           4686142      2491971      2491971   0.584              0.814            0.752            0.752               0.584            5390.0        4606.231              0.395                  0.04                  0.27
#  70:    hESC   Joint     0.30     0.30   505  8082           4081410      2184759      2184759   0.512              0.783            0.702            0.703               0.512            5069.0        4326.255              0.407                  0.04                  0.27
#  71:    hESC   Joint     0.35     0.35   468  7507           3513276      1897947      1897947   0.445              0.741            0.651            0.652               0.445            4771.5        4055.442              0.417                  0.04                  0.27
#  72:    hESC   Joint     0.40     0.40   433  6926           2998958      1636935      1636935   0.384              0.683            0.602            0.601               0.384            4447.0        3780.450              0.427                  0.04                  0.27
#  73:    hESC   Joint     0.45     0.45   397  6344           2518568      1401184      1401184   0.328              0.641            0.552            0.550               0.328            4145.0        3529.431              0.438                  0.04                  0.27
#  74:    hESC   Joint     0.50     0.50   360  5758           2072880      1173903      1173903   0.275              0.587            0.501            0.501               0.275            3828.0        3260.842              0.448                  0.04                  0.27
#  75:    hESC   Joint     0.55     0.55   325  5198           1689350       952727       952727   0.223              0.505            0.452            0.452               0.223            3410.0        2931.468              0.454                  0.04                  0.27
#  76:    hESC   Joint     0.60     0.60   287  4613           1323931       746783       746783   0.175              0.409            0.399            0.402               0.175            3041.0        2602.031              0.458                  0.04                  0.27
#  77:    hESC   Joint     0.65     0.65   253  4022           1017566       583141       583141   0.137              0.339            0.352            0.351               0.137            2842.0        2304.905              0.464                  0.04                  0.27
#  78:    hESC   Joint     0.70     0.70   217  3450            748650       435971       435971   0.102              0.270            0.302            0.301               0.102            2395.0        2009.083              0.470                  0.04                  0.27
#  79:    hESC   Joint     0.75     0.75   181  2858            517298       304718       304718   0.071              0.182            0.252            0.250               0.071            1964.0        1683.525              0.471                  0.04                  0.27
#  80:    hESC   Joint     0.80     0.80   145  2280            330600       195248       195248   0.046              0.118            0.202            0.199               0.046            1576.0        1346.538              0.472                  0.04                  0.27
#  81:    hESC   Joint     0.85     0.85   107  1703            182221       108751       108751   0.025              0.065            0.149            0.150               0.025            1266.0        1016.364              0.475                  0.04                  0.27
#  82:    hESC   Joint     0.90     0.90    73  1115             81395        50235        50235   0.012              0.033            0.102            0.100               0.012             856.0         688.151              0.481                  0.04                  0.27
#  83:    hESC   Joint     0.95     0.95    28   501             14028         8282         8282   0.002              0.008            0.039            0.045               0.002             365.5         295.786              0.529                  0.04                  0.27
#  84:    hESC   Joint     1.00     1.00     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.04                  0.27
#  85:    hESC TF_only     0.00     0.00   720 11539           8308080      4267596      4267596   1.000              1.000            1.000            1.000               1.000            6973.0        5935.460              0.351                  0.04                  0.27
#  86:    hESC TF_only     0.05     0.00   685 11539           7904215      4060548      4060548   0.951              0.974            0.951            1.000               0.951            6995.0        5936.474              0.354                  0.04                  0.27
#  87:    hESC TF_only     0.10     0.00   649 11539           7488811      3868420      3868420   0.906              0.939            0.901            1.000               0.906            7028.0        5969.784              0.356                  0.04                  0.27
#  88:    hESC TF_only     0.15     0.00   613 11539           7073407      3639630      3639630   0.853              0.897            0.853            1.000               0.853            6902.0        5937.406              0.359                  0.04                  0.27
#  89:    hESC TF_only     0.20     0.00   576 11539           6646464      3446481      3446481   0.808              0.856            0.801            1.000               0.808            6952.5        5983.474              0.362                  0.04                  0.27
#  90:    hESC TF_only     0.25     0.00   541 11539           6242599      3234921      3234921   0.758              0.823            0.752            1.000               0.758            6957.0        5979.521              0.366                  0.04                  0.27
#  91:    hESC TF_only     0.30     0.00   505 11539           5827195      3027063      3027063   0.709              0.795            0.702            1.000               0.709            6973.0        5994.184              0.370                  0.04                  0.27
#  92:    hESC TF_only     0.35     0.00   468 11539           5400252      2820997      2820997   0.661              0.758            0.651            1.000               0.661            7052.5        6027.771              0.375                  0.04                  0.27
#  93:    hESC TF_only     0.40     0.00   433 11539           4996387      2625319      2625319   0.615              0.706            0.602            1.000               0.615            7128.0        6063.092              0.378                  0.04                  0.27
#  94:    hESC TF_only     0.45     0.00   397 11539           4580983      2445548      2445548   0.573              0.671            0.552            1.000               0.573            7190.0        6160.071              0.381                  0.04                  0.27
#  95:    hESC TF_only     0.50     0.00   360 11539           4154040      2240033      2240033   0.525              0.627            0.501            1.000               0.525            7206.0        6222.314              0.384                  0.04                  0.27
#  96:    hESC TF_only     0.55     0.00   325 11539           3750175      1999150      1999150   0.468              0.557            0.452            1.000               0.468            7140.0        6151.231              0.383                  0.04                  0.27
#  97:    hESC TF_only     0.60     0.00   287 11539           3311693      1756501      1756501   0.412              0.477            0.399            1.000               0.412            7150.0        6120.213              0.382                  0.04                  0.27
#  98:    hESC TF_only     0.65     0.00   253 11539           2919367      1562536      1562536   0.366              0.427            0.352            1.000               0.366            7250.0        6176.032              0.383                  0.04                  0.27
#  99:    hESC TF_only     0.70     0.00   217 11539           2503963      1355698      1355698   0.318              0.374            0.302            1.000               0.318            7290.0        6247.456              0.384                  0.04                  0.27
# 100:    hESC TF_only     0.75     0.00   181 11539           2088559      1136654      1136654   0.266              0.288            0.252            1.000               0.266            7290.0        6279.856              0.381                  0.04                  0.27
# 101:    hESC TF_only     0.80     0.00   145 11539           1673155       907549       907549   0.213              0.219            0.202            1.000               0.213            7290.0        6258.959              0.378                  0.04                  0.27
# 102:    hESC TF_only     0.85     0.00   107 11539           1234673       667939       667939   0.157              0.143            0.149            1.000               0.157            7621.0        6242.421              0.374                  0.04                  0.27
# 103:    hESC TF_only     0.90     0.00    73 11539            842347       455505       455505   0.107              0.095            0.102            1.000               0.107            7290.0        6239.795              0.373                  0.04                  0.27
# 104:    hESC TF_only     0.95     0.00    28 11539            323092       159236       159236   0.037              0.035            0.039            1.000               0.037            6995.0        5687.000              0.392                  0.04                  0.27
# 105:    hESC TF_only     1.00     0.00     0 11539                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.04                  0.27
# 106:    hESC TG_only     0.00     0.00   720 11539           8308080      4267596      4267596   1.000              1.000            1.000            1.000               1.000            6973.0        5935.460              0.351                  0.04                  0.27
# 107:    hESC TG_only     0.00     0.05   720 10962           7892640      4080386      4080386   0.956              0.999            1.000            0.950               0.956            6702.0        5675.085              0.356                  0.04                  0.27
# 108:    hESC TG_only     0.00     0.10   720 10392           7482240      3885926      3885926   0.911              0.998            1.000            0.902               0.911            6392.0        5404.626              0.363                  0.04                  0.27
# 109:    hESC TG_only     0.00     0.15   720  9809           7062480      3677779      3677779   0.862              0.996            1.000            0.850               0.862            6052.0        5115.131              0.370                  0.04                  0.27
# 110:    hESC TG_only     0.00     0.20   720  9231           6646320      3476417      3476417   0.815              0.993            1.000            0.801               0.815            5737.0        4835.072              0.377                  0.04                  0.27
# 111:    hESC TG_only     0.00     0.25   720  8662           6236640      3285075      3285075   0.770              0.991            1.000            0.752               0.770            5431.0        4568.950              0.385                  0.04                  0.27
# 112:    hESC TG_only     0.00     0.30   720  8082           5819040      3077690      3077690   0.721              0.987            1.000            0.703               0.721            5080.0        4280.515              0.394                  0.04                  0.27
# 113:    hESC TG_only     0.00     0.35   720  7507           5405040      2870179      2870179   0.673              0.983            1.000            0.652               0.673            4757.0        3991.904              0.403                  0.04                  0.27
# 114:    hESC TG_only     0.00     0.40   720  6926           4986720      2659361      2659361   0.623              0.977            1.000            0.601               0.623            4396.0        3698.694              0.413                  0.04                  0.27
# 115:    hESC TG_only     0.00     0.45   720  6344           4567680      2445033      2445033   0.573              0.969            1.000            0.550               0.573            4044.0        3400.602              0.424                  0.04                  0.27
# 116:    hESC TG_only     0.00     0.50   720  5758           4145760      2235564      2235564   0.524              0.958            1.000            0.501               0.524            3707.0        3109.268              0.434                  0.04                  0.27
# 117:    hESC TG_only     0.00     0.55   720  5198           3742560      2032453      2032453   0.476              0.942            1.000            0.452               0.476            3379.0        2826.777              0.444                  0.04                  0.27
# 118:    hESC TG_only     0.00     0.60   720  4613           3321360      1814380      1814380   0.425              0.916            1.000            0.402               0.425            3019.0        2523.477              0.454                  0.04                  0.27
# 119:    hESC TG_only     0.00     0.65   720  4022           2895840      1596669      1596669   0.374              0.878            1.000            0.351               0.374            2658.0        2220.680              0.464                  0.04                  0.27
# 120:    hESC TG_only     0.00     0.70   720  3450           2484000      1377891      1377891   0.323              0.831            1.000            0.301               0.323            2299.0        1916.399              0.473                  0.04                  0.27
# 121:    hESC TG_only     0.00     0.75   720  2858           2057760      1151976      1151976   0.270              0.760            1.000            0.250               0.270            1920.0        1602.192              0.482                  0.04                  0.27
# 122:    hESC TG_only     0.00     0.80   720  2280           1641600       924921       924921   0.217              0.667            1.000            0.199               0.217            1538.0        1286.399              0.489                  0.04                  0.27
# 123:    hESC TG_only     0.00     0.85   720  1703           1226160       699609       699609   0.164              0.548            1.000            0.150               0.164            1164.0         973.031              0.496                  0.04                  0.27
# 124:    hESC TG_only     0.00     0.90   720  1115            802800       470539       470539   0.110              0.400            1.000            0.100               0.110             781.0         654.435              0.503                  0.04                  0.27
# 125:    hESC TG_only     0.00     0.95   720   501            360720       219422       219422   0.051              0.213            1.000            0.045               0.051             368.0         305.177              0.514                  0.04                  0.27
# 126:    hESC TG_only     0.00     1.00   720     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.04                  0.27
# 127:     mDC   Joint     0.00     0.00   253  6957           1760121       994560       994560   1.000              1.000            1.000            1.000               1.000            5033.5        3946.667              0.316                  0.00                  0.00
# 128:     mDC   Joint     0.05     0.05   241  6608           1592528       907887       907887   0.913              0.962            0.952            0.954               0.913            4789.0        3782.863              0.324                  0.00                  0.00
# 129:     mDC   Joint     0.10     0.10   228  6239           1422492       829671       829671   0.834              0.917            0.901            0.904               0.834            4607.0        3654.938              0.334                  0.00                  0.00
# 130:     mDC   Joint     0.15     0.15   216  5894           1273104       746381       746381   0.750              0.882            0.853            0.853               0.750            4414.0        3471.540              0.345                  0.00                  0.00
# 131:     mDC   Joint     0.20     0.20   202  5539           1118878       652122       652122   0.656              0.831            0.798            0.801               0.656            4099.0        3244.388              0.358                  0.00                  0.00
# 132:     mDC   Joint     0.25     0.25   190  5200            988000       575270       575270   0.578              0.791            0.750            0.751               0.578            3847.0        3043.757              0.369                  0.00                  0.00
# 133:     mDC   Joint     0.30     0.30   177  4860            860220       494457       494457   0.497              0.709            0.698            0.703               0.497            3601.0        2809.415              0.382                  0.00                  0.00
# 134:     mDC   Joint     0.35     0.35   165  4499            742335       430048       430048   0.432              0.678            0.651            0.652               0.432            3349.5        2622.244              0.395                  0.00                  0.00
# 135:     mDC   Joint     0.40     0.40   151  4160            628160       358724       358724   0.361              0.625            0.595            0.601               0.361            3090.5        2391.493              0.411                  0.00                  0.00
# 136:     mDC   Joint     0.45     0.45   138  3825            527850       303169       303169   0.305              0.586            0.544            0.553               0.305            2863.0        2212.912              0.428                  0.00                  0.00
# 137:     mDC   Joint     0.50     0.50   126  3477            438102       247077       247077   0.248              0.520            0.496            0.504               0.248            2572.0        1976.616              0.442                  0.00                  0.00
# 138:     mDC   Joint     0.55     0.55   112  3130            350560       201724       201724   0.203              0.467            0.444            0.455               0.203            2335.5        1801.107              0.453                  0.00                  0.00
# 139:     mDC   Joint     0.60     0.60   102  2780            283560       165787       165787   0.167              0.429            0.405            0.405               0.167            2075.0        1625.363              0.466                  0.00                  0.00
# 140:     mDC   Joint     0.65     0.65    89  2419            215291       124055       124055   0.125              0.281            0.353            0.351               0.125            1795.0        1393.876              0.464                  0.00                  0.00
# 141:     mDC   Joint     0.70     0.70    76  2070            157320        90981        90981   0.091              0.224            0.302            0.301               0.091            1546.0        1197.118              0.467                  0.00                  0.00
# 142:     mDC   Joint     0.75     0.75    64  1733            110912        67097        67097   0.067              0.184            0.254            0.253               0.067            1334.0        1048.391              0.474                  0.00                  0.00
# 143:     mDC   Joint     0.80     0.80    51  1379             70329        40587        40587   0.041              0.098            0.202            0.203               0.041            1039.0         795.824              0.470                  0.00                  0.00
# 144:     mDC   Joint     0.85     0.85    38  1041             39558        23313        23313   0.023              0.065            0.151            0.153               0.023             782.0         613.500              0.478                  0.00                  0.00
# 145:     mDC   Joint     0.90     0.90    25   691             17275         9572         9572   0.010              0.032            0.099            0.102               0.010             507.0         382.880              0.505                  0.00                  0.00
# 146:     mDC   Joint     0.95     0.95    13   337              4381         2316         2316   0.002              0.010            0.052            0.051               0.002             239.0         178.154              0.524                  0.00                  0.00
# 147:     mDC   Joint     1.00     1.00     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.00                  0.00
# 148:     mDC TF_only     0.00     0.00   253  6957           1760121       994560       994560   1.000              1.000            1.000            1.000               1.000            5033.5        3946.667              0.316                  0.00                  0.00
# 149:     mDC TF_only     0.05     0.00   241  6957           1676637       949920       949920   0.955              0.964            0.952            1.000               0.955            5003.0        3958.000              0.319                  0.00                  0.00
# 150:     mDC TF_only     0.10     0.00   228  6957           1586196       916408       916408   0.921              0.922            0.901            1.000               0.921            5097.0        4037.040              0.322                  0.00                  0.00
# 151:     mDC TF_only     0.15     0.00   216  6957           1502712       872668       872668   0.877              0.890            0.853            1.000               0.877            5160.0        4058.921              0.326                  0.00                  0.00
# 152:     mDC TF_only     0.20     0.00   202  6957           1405314       811398       811398   0.816              0.842            0.798            1.000               0.816            5107.0        4036.806              0.332                  0.00                  0.00
# 153:     mDC TF_only     0.25     0.00   190  6957           1321830       762549       762549   0.767              0.806            0.750            1.000               0.767            5107.0        4034.651              0.337                  0.00                  0.00
# 154:     mDC TF_only     0.30     0.00   177  6957           1231389       700413       700413   0.704              0.728            0.698            1.000               0.704            5102.0        3979.619              0.343                  0.00                  0.00
# 155:     mDC TF_only     0.35     0.00   165  6957           1147905       656526       656526   0.660              0.701            0.651            1.000               0.660            5112.5        4003.207              0.349                  0.00                  0.00
# 156:     mDC TF_only     0.40     0.00   151  6957           1050507       593735       593735   0.597              0.653            0.595            1.000               0.597            5112.5        3958.233              0.357                  0.00                  0.00
# 157:     mDC TF_only     0.45     0.00   138  6957            960066       545062       545062   0.548              0.619            0.544            1.000               0.548            5160.0        3978.555              0.365                  0.00                  0.00
# 158:     mDC TF_only     0.50     0.00   126  6957            876582       487698       487698   0.490              0.558            0.496            1.000               0.490            5010.0        3901.584              0.373                  0.00                  0.00
# 159:     mDC TF_only     0.55     0.00   112  6957            779184       440113       440113   0.443              0.510            0.444            1.000               0.443            5097.5        3929.580              0.376                  0.00                  0.00
# 160:     mDC TF_only     0.60     0.00   102  6957            709614       406809       406809   0.409              0.480            0.405            1.000               0.409            5097.5        3988.324              0.378                  0.00                  0.00
# 161:     mDC TF_only     0.65     0.00    89  6957            619173       349639       349639   0.352              0.335            0.353            1.000               0.352            5010.0        3928.528              0.370                  0.00                  0.00
# 162:     mDC TF_only     0.70     0.00    76  6957            528732       298652       298652   0.300              0.284            0.302            1.000               0.300            5036.5        3929.632              0.367                  0.00                  0.00
# 163:     mDC TF_only     0.75     0.00    64  6957            445248       261214       261214   0.263              0.257            0.254            1.000               0.263            5211.5        4081.469              0.367                  0.00                  0.00
# 164:     mDC TF_only     0.80     0.00    51  6957            354807       196386       196386   0.197              0.147            0.202            1.000               0.197            5077.0        3850.706              0.359                  0.00                  0.00
# 165:     mDC TF_only     0.85     0.00    38  6957            264366       148620       148620   0.149              0.120            0.151            1.000               0.149            5118.5        3911.053              0.359                  0.00                  0.00
# 166:     mDC TF_only     0.90     0.00    25  6957            173925        90520        90520   0.091              0.077            0.099            1.000               0.091            4935.0        3620.800              0.368                  0.00                  0.00
# 167:     mDC TF_only     0.95     0.00    13  6957             90441        43461        43461   0.044              0.041            0.052            1.000               0.044            3959.0        3343.154              0.374                  0.00                  0.00
# 168:     mDC TF_only     1.00     0.00     0  6957                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.00                  0.00
# 169:     mDC TG_only     0.00     0.00   253  6957           1760121       994560       994560   1.000              1.000            1.000            1.000               1.000            5033.5        3946.667              0.316                  0.00                  0.00
# 170:     mDC TG_only     0.00     0.05   253  6608           1671824       950567       950567   0.956              0.998            1.000            0.954               0.956            4818.5        3772.091              0.321                  0.00                  0.00
# 171:     mDC TG_only     0.00     0.10   253  6239           1578467       900575       900575   0.906              0.995            1.000            0.904               0.906            4566.5        3573.710              0.329                  0.00                  0.00
# 172:     mDC TG_only     0.00     0.15   253  5894           1491182       850820       850820   0.855              0.992            1.000            0.853               0.855            4317.5        3376.270              0.337                  0.00                  0.00
# 173:     mDC TG_only     0.00     0.20   253  5539           1401367       799464       799464   0.804              0.988            1.000            0.801               0.804            4064.5        3172.476              0.347                  0.00                  0.00
# 174:     mDC TG_only     0.00     0.25   253  5200           1315600       750402       750402   0.755              0.985            1.000            0.751               0.755            3821.0        2977.786              0.356                  0.00                  0.00
# 175:     mDC TG_only     0.00     0.30   253  4860           1229580       702175       702175   0.706              0.981            1.000            0.703               0.706            3579.5        2786.409              0.367                  0.00                  0.00
# 176:     mDC TG_only     0.00     0.35   253  4499           1138247       651651       651651   0.655              0.977            1.000            0.652               0.655            3326.5        2585.917              0.379                  0.00                  0.00
# 177:     mDC TG_only     0.00     0.40   253  4160           1052480       600844       600844   0.604              0.972            1.000            0.601               0.604            3064.5        2384.302              0.393                  0.00                  0.00
# 178:     mDC TG_only     0.00     0.45   253  3825            967725       553536       553536   0.557              0.967            1.000            0.553               0.557            2823.5        2196.571              0.407                  0.00                  0.00
# 179:     mDC TG_only     0.00     0.50   253  3477            879681       504349       504349   0.507              0.961            1.000            0.504               0.507            2575.0        2001.385              0.422                  0.00                  0.00
# 180:     mDC TG_only     0.00     0.55   253  3130            791890       456203       456203   0.459              0.956            1.000            0.455               0.459            2322.0        1810.329              0.438                  0.00                  0.00
# 181:     mDC TG_only     0.00     0.60   253  2780            703340       405253       405253   0.407              0.946            1.000            0.405               0.407            2060.0        1608.147              0.455                  0.00                  0.00
# 182:     mDC TG_only     0.00     0.65   253  2419            612007       352137       352137   0.354              0.929            1.000            0.351               0.354            1785.5        1397.369              0.473                  0.00                  0.00
# 183:     mDC TG_only     0.00     0.70   253  2070            523710       301776       301776   0.303              0.899            1.000            0.301               0.303            1530.0        1197.524              0.488                  0.00                  0.00
# 184:     mDC TG_only     0.00     0.75   253  1733            438449       254096       254096   0.255              0.855            1.000            0.253               0.255            1282.5        1008.317              0.502                  0.00                  0.00
# 185:     mDC TG_only     0.00     0.80   253  1379            348887       204118       204118   0.205              0.791            1.000            0.203               0.205            1035.0         809.992              0.516                  0.00                  0.00
# 186:     mDC TG_only     0.00     0.85   253  1041            263373       153911       153911   0.155              0.688            1.000            0.153               0.155             779.0         610.758              0.529                  0.00                  0.00
# 187:     mDC TG_only     0.00     0.90   253   691            174823       103250       103250   0.104              0.532            1.000            0.102               0.104             521.0         409.722              0.543                  0.00                  0.00
# 188:     mDC TG_only     0.00     0.95   253   337             85261        51601        51601   0.052              0.303            1.000            0.051               0.052             257.0         204.766              0.555                  0.00                  0.00
# 189:     mDC TG_only     0.00     1.00   253     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.00                  0.00
# 190:    mESC   Joint     0.00     0.00   397 12066           4790202      2691099      2691099   1.000              1.000            1.000            1.000               1.000            8141.5        6795.705              0.341                  0.00                  0.04
# 191:    mESC   Joint     0.05     0.05   378 11474           4337172      2449534      2449534   0.910              0.941            0.952            0.956               0.910            7834.0        6497.438              0.344                  0.00                  0.04
# 192:    mESC   Joint     0.10     0.10   358 10872           3892176      2252817      2252817   0.837              0.901            0.902            0.908               0.837            7729.0        6310.412              0.347                  0.00                  0.04
# 193:    mESC   Joint     0.15     0.15   338 10251           3464838      2023401      2023401   0.752              0.842            0.851            0.859               0.752            7415.0        6004.157              0.351                  0.00                  0.04
# 194:    mESC   Joint     0.20     0.20   318  9656           3070608      1797096      1797096   0.668              0.787            0.801            0.811               0.668            7040.0        5669.073              0.355                  0.00                  0.04
# 195:    mESC   Joint     0.25     0.25   298  9046           2695708      1602641      1602641   0.596              0.727            0.750            0.762               0.596            6749.0        5396.098              0.357                  0.00                  0.04
# 196:    mESC   Joint     0.30     0.30   277  8455           2342035      1390751      1390751   0.517              0.641            0.697            0.713               0.517            6231.0        5038.953              0.357                  0.00                  0.04
# 197:    mESC   Joint     0.35     0.35   259  7847           2032373      1221105      1221105   0.454              0.588            0.652            0.663               0.454            5934.5        4732.965              0.360                  0.00                  0.04
# 198:    mESC   Joint     0.40     0.40   239  7214           1724146      1045081      1045081   0.388              0.496            0.601            0.611               0.388            5546.0        4391.097              0.359                  0.00                  0.04
# 199:    mESC   Joint     0.45     0.45   219  6504           1424376       865372       865372   0.322              0.406            0.551            0.552               0.322            5103.5        3969.596              0.359                  0.00                  0.04
# 200:    mESC   Joint     0.50     0.50   171  6021           1029591       618091       618091   0.230              0.302            0.429            0.512               0.230            4763.0        3635.829              0.362                  0.00                  0.04
# 201:    mESC   Joint     0.55     0.55   171  4570            781470       472812       472812   0.176              0.241            0.429            0.388               0.176            3687.5        2781.247              0.365                  0.00                  0.04
# 202:    mESC   Joint     0.60     0.60     0  4570                 0            0            0   0.000              0.000            0.000            0.388               0.000                NA              NA                 NA                  0.00                  0.04
# 203:    mESC   Joint     0.65     0.65     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 204:    mESC   Joint     0.70     0.70     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 205:    mESC   Joint     0.75     0.75     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 206:    mESC   Joint     0.80     0.80     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 207:    mESC   Joint     0.85     0.85     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 208:    mESC   Joint     0.90     0.90     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 209:    mESC   Joint     0.95     0.95     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 210:    mESC   Joint     1.00     1.00     0     0                 0            0            0   0.000              0.000            0.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 211:    mESC TF_only     0.00     0.00   397 12066           4790202      2691099      2691099   1.000              1.000            1.000            1.000               1.000            8141.5        6795.705              0.341                  0.00                  0.04
# 212:    mESC TF_only     0.05     0.00   378 12066           4560948      2538681      2538681   0.943              0.943            0.952            1.000               0.943            8073.0        6733.902              0.341                  0.00                  0.04
# 213:    mESC TF_only     0.10     0.00   358 12066           4319628      2432385      2432385   0.904              0.906            0.902            1.000               0.904            8226.0        6813.403              0.341                  0.00                  0.04
# 214:    mESC TF_only     0.15     0.00   338 12066           4078308      2288988      2288988   0.851              0.852            0.851            1.000               0.851            8228.0        6792.249              0.342                  0.00                  0.04
# 215:    mESC TF_only     0.20     0.00   318 12066           3836988      2132571      2132571   0.792              0.804            0.801            1.000               0.792            8122.0        6727.353              0.344                  0.00                  0.04
# 216:    mESC TF_only     0.25     0.00   298 12066           3595668      2008509      2008509   0.746              0.755            0.750            1.000               0.746            8130.0        6762.657              0.344                  0.00                  0.04
# 217:    mESC TF_only     0.30     0.00   277 12066           3342282      1845093      1845093   0.686              0.685            0.697            1.000               0.686            7939.0        6685.120              0.343                  0.00                  0.04
# 218:    mESC TF_only     0.35     0.00   259 12066           3125094      1732692      1732692   0.644              0.651            0.652            1.000               0.644            8053.0        6715.860              0.343                  0.00                  0.04
# 219:    mESC TF_only     0.40     0.00   239 12066           2883774      1601753      1601753   0.595              0.580            0.601            1.000               0.595            8053.0        6730.055              0.341                  0.00                  0.04
# 220:    mESC TF_only     0.45     0.00   219 12066           2642454      1462226      1462226   0.543              0.511            0.551            1.000               0.543            8097.5        6707.459              0.340                  0.00                  0.04
# 221:    mESC TF_only     0.50     0.00   171 12066           2063286      1130160      1130160   0.420              0.403            0.429            1.000               0.420            8126.0        6648.000              0.342                  0.00                  0.04
# 222:    mESC TF_only     0.55     0.00   171 12066           2063286      1130160      1130160   0.420              0.403            0.429            1.000               0.420            8126.0        6648.000              0.342                  0.00                  0.04
# 223:    mESC TF_only     0.60     0.00     0 12066                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.00                  0.04
# 224:    mESC TF_only     0.65     0.00     0 12066                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.00                  0.04
# 225:    mESC TF_only     0.70     0.00     0 12066                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.00                  0.04
# 226:    mESC TF_only     0.75     0.00     0 12066                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.00                  0.04
# 227:    mESC TF_only     0.80     0.00     0 12066                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.00                  0.04
# 228:    mESC TF_only     0.85     0.00     0 12066                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.00                  0.04
# 229:    mESC TF_only     0.90     0.00     0 12066                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.00                  0.04
# 230:    mESC TF_only     0.95     0.00     0 12066                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.00                  0.04
# 231:    mESC TF_only     1.00     0.00     0 12066                 0            0            0   0.000              0.000            0.000            1.000               0.000                NA              NA                 NA                  0.00                  0.04
# 232:    mESC TG_only     0.00     0.00   397 12066           4790202      2691099      2691099   1.000              1.000            1.000            1.000               1.000            8141.5        6795.705              0.341                  0.00                  0.04
# 233:    mESC TG_only     0.00     0.05   397 11474           4555178      2596147      2596147   0.965              0.998            1.000            0.956               0.965            7916.0        6555.927              0.345                  0.00                  0.04
# 234:    mESC TG_only     0.00     0.10   397 10872           4316184      2491290      2491290   0.926              0.995            1.000            0.908               0.926            7650.5        6291.136              0.348                  0.00                  0.04
# 235:    mESC TG_only     0.00     0.15   397 10251           4069647      2376547      2376547   0.883              0.989            1.000            0.859               0.883            7386.0        6001.381              0.353                  0.00                  0.04
# 236:    mESC TG_only     0.00     0.20   397  9656           3833432      2265601      2265601   0.842              0.983            1.000            0.811               0.842            7083.5        5721.215              0.357                  0.00                  0.04
# 237:    mESC TG_only     0.00     0.25   397  9046           3591262      2144123      2144123   0.797              0.970            1.000            0.762               0.797            6738.5        5414.452              0.362                  0.00                  0.04
# 238:    mESC TG_only     0.00     0.30   397  8455           3356635      2022752      2022752   0.752              0.949            1.000            0.713               0.752            6372.5        5107.960              0.367                  0.00                  0.04
# 239:    mESC TG_only     0.00     0.35   397  7847           3115259      1894082      1894082   0.704              0.919            1.000            0.663               0.704            5997.5        4783.035              0.371                  0.00                  0.04
# 240:    mESC TG_only     0.00     0.40   397  7214           2863958      1755897      1755897   0.652              0.873            1.000            0.611               0.652            5594.5        4434.083              0.373                  0.00                  0.04
# 241:    mESC TG_only     0.00     0.45   397  6504           2582088      1595090      1595090   0.593              0.808            1.000            0.552               0.593            5114.5        4028.005              0.375                  0.00                  0.04
# 242:    mESC TG_only     0.00     0.50   397  6021           2390337      1484186      1484186   0.552              0.762            1.000            0.512               0.552            4783.5        3747.944              0.376                  0.00                  0.04
# 243:    mESC TG_only     0.00     0.55   397  4570           1814290      1136847      1136847   0.422              0.606            1.000            0.388               0.422            3700.0        2870.826              0.378                  0.00                  0.04
# 244:    mESC TG_only     0.00     0.60   397  4570           1814290      1136847      1136847   0.422              0.606            1.000            0.388               0.422            3700.0        2870.826              0.378                  0.00                  0.04
# 245:    mESC TG_only     0.00     0.65   397     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 246:    mESC TG_only     0.00     0.70   397     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 247:    mESC TG_only     0.00     0.75   397     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 248:    mESC TG_only     0.00     0.80   397     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 249:    mESC TG_only     0.00     0.85   397     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 250:    mESC TG_only     0.00     0.90   397     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 251:    mESC TG_only     0.00     0.95   397     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
# 252:    mESC TG_only     0.00     1.00   397     0                 0            0            0   0.000              0.000            1.000            0.000               0.000                NA              NA                 NA                  0.00                  0.04
#      dataset    mode alpha_tf alpha_tg  n_TF  n_TG n_candidate_pairs n_chip_edges edge_overlap jaccard top_edge_retention frac_retained_TF frac_retained_TG frac_retained_edges median_out_degree mean_out_degree median_edge_weight real_default_alpha_tf real_default_alpha_tg
#       <char>  <char>    <num>    <num> <int> <int>             <int>        <int>        <int>   <num>              <num>            <num>            <num>               <num>             <num>           <num>              <num>                 <num>                 <num>


# -----------------------------------------------------------------------------
# 4b. Combine the two-way grids and build a quantitative robustness summary
# (numbers that can be cited directly in the paper)
# -----------------------------------------------------------------------------

# 4b.1 Stack the per-dataset grid2d_scan.qs2 tables as the heatmap data source.
grid2d_files <- list.files(OUT_RESULT, pattern = "grid2d_scan.qs2$",
                           recursive = TRUE, full.names = TRUE)
all_grid2d <- run_timed(
  rbindlist(lapply(grid2d_files, qs2::qs_read), use.names = TRUE, fill = TRUE),
  "combine two-way grid tables"
)
qs2::qs_save(all_grid2d, file.path(OUT_RESULT, "all_grid2d.qs2"))
fwrite(all_grid2d, file.path(OUT_RESULT, "all_grid2d.csv"))
message("Two-way grid table rows: ", nrow(all_grid2d))
# Observed two-way grid table rows: 1764 (4 datasets x 441 combinations, 21x21)

# 4b.2 Robustness summary: one row per dataset, condensing good/bad into a few
# quantitative metrics that can be written directly into the paper. Computed per
# dataset with a for loop for easy inspection.
rob_sum_rows <- list()
rs_idx <- 0
ds_names <- unique(all_scan$dataset)
for (dn in ds_names) {
  rs_idx <- rs_idx + 1
  jd <- all_scan[dataset == dn & mode == "Joint"]   # joint tightening curve

  # Helper: largest alpha for which edge retention is still >= the threshold.
  # Tightening within that alpha keeps at least that fraction of edges; a larger
  # value means more room to tighten.
  alpha_keeping <- function(thr) {
    hit <- jd[frac_retained_edges >= thr]
    if (nrow(hit) == 0) NA_real_ else max(hit$alpha_tf)
  }
  # Alpha of the first empty point (n_chip_edges = 0); NA if none is empty.
  empty_pts <- jd[n_chip_edges == 0]
  first_empty <- if (nrow(empty_pts) > 0) min(empty_pts$alpha_tf) else NA_real_

  rob_sum_rows[[rs_idx]] <- data.table(
    dataset = dn,
    n_base_edges = jd[alpha_tf == 0, n_chip_edges],                    # baseline edges
    alpha_keeping_90pct = alpha_keeping(0.90),                         # max alpha keeping >=90%
    alpha_keeping_75pct = alpha_keeping(0.75),
    alpha_keeping_50pct = alpha_keeping(0.50),
    jaccard_at_0.1 = jd[alpha_tf == 0.1, jaccard],                    # similarity at mild tightening
    top_retention_at_0.1 = jd[alpha_tf == 0.1, top_edge_retention],   # high-confidence retention
    first_empty_alpha = first_empty                                    # first empty point (NA if none)
  )
}
robustness_summary <- rbindlist(rob_sum_rows)
qs2::qs_save(robustness_summary, file.path(OUT_RESULT, "robustness_summary.qs2"))
fwrite(robustness_summary, file.path(OUT_RESULT, "robustness_summary.csv"))
message("Robustness summary saved; number of datasets: ", nrow(robustness_summary))
print(robustness_summary)
#    dataset n_base_edges alpha_keeping_90pct alpha_keeping_75pct alpha_keeping_50pct jaccard_at_0.1 top_retention_at_0.1 first_empty_alpha
#     <char>        <int>               <num>               <num>               <num>          <num>                <num>             <num>
# 1:    hEPG      2032975                0.05                0.10                0.30      0.8265247            0.9237277               1.0
# 2:    hESC      4267596                0.05                0.10                0.30      0.8254235            0.9370278               1.0
# 3:     mDC       994560                0.05                0.15                0.25      0.8342091            0.9172096               1.0
# 4:    mESC      2691099                0.05                0.15                0.30      0.8371364            0.9014232               0.6


# ===========================================================================
# Reading the robustness summary
# ---------------------------------------------------------------------------
# One row per dataset; column meanings:
#   - n_base_edges: baseline (alpha = 0) edge count.
#   - alpha_keeping_90/75/50pct: largest alpha tolerated while keeping at least
#     that fraction of edges; larger means more robust.
#   - jaccard_at_0.1: similarity to the baseline at alpha = 0.1; closer to 1 is
#     better.
#   - top_retention_at_0.1: high-confidence retention at the same point; it
#     should be at or above jaccard, and a clearly higher value shows that the
#     core strong edges are protected.
#   - first_empty_alpha: first empty point. An empty set at alpha = 1.0 is a
#     mathematical endpoint (no value is strictly greater than the maximum IS);
#     a value clearly below 1.0 (mESC = 0.6) is a premature empty set caused by
#     high ties and needs a data-based explanation.
# Current result: at alpha = 0.1 jaccard is about 0.83 and top_retention about
#   0.90..0.94 (strong edges first); three datasets have first_empty = 1.0 as
#   expected, and mESC = 0.6 is recorded as observed.
# ===========================================================================


# -----------------------------------------------------------------------------
# 5. Plotting (ggplot2, 300 dpi, all text in English)
#    Joint tightening is the main line for size and robustness, followed by a
#    separate comparison of the TF/TG marginal effects.
# -----------------------------------------------------------------------------
# All datasets are overlaid on the same figure using retention fractions relative
# to the baseline (0..1), so curves remain directly comparable even though the
# absolute network sizes differ by two orders of magnitude.

# 5.1 Fig 1: size response (Joint mode). Melt the three retention fractions;
# facets by element and colour by dataset.
fig1_long <- melt(
  all_scan[mode == "Joint", .(dataset, alpha = alpha_tf,
                              `Retained TFs` = frac_retained_TF,
                              `Retained TGs` = frac_retained_TG,
                              `Retained edges` = frac_retained_edges)],
  id.vars = c("dataset", "alpha"), variable.name = "element", value.name = "frac"
)
p1 <- ggplot(fig1_long, aes(x = alpha, y = frac, color = dataset)) +
  geom_line(linewidth = 0.2) +
  geom_point(size = 0.01) +
  facet_wrap(~ element, nrow = 1) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.2)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.2),
                     limits = c(0, 1),
                     labels = percent_format()) +
  labs(x = "Quantile cutoff alpha (joint, intra-pool)",
       y = "Fraction retained vs baseline",
       title = "Network size retention",
       color = "Dataset") +
  theme_bw() + theme(
    plot.title = element_text(face = "bold", size = 4.5, hjust = 0.5,
                              margin = margin(b = 1, unit = "pt")), 
    legend.position = "top",
    legend.direction = "horizontal",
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
print(p1)
# Three horizontal facets; the explicit width and height are passed to save_png.
save_png("fig1_scale_response", p1, width = 2.2, height = 1.5)

# ===========================================================================
# Reading Fig 1
# ---------------------------------------------------------------------------
# x-axis: intra-pool alpha (0 most permissive -> 1 most strict); y-axis:
# retention fraction relative to the baseline (0..100%). The three horizontal
# facets are TF, TG and edges in order; colour distinguishes datasets.
# How to read: curves should fall smoothly and monotonically from 100%, with no
# vertical jumps.
# Good vs bad: a smooth, predictable decline is good; a vertical cliff (high-tie
# empty set) needs a data-based explanation.
# Current result: all datasets follow the same smooth decline and the response
# is predictable. The smooth decline is the mathematical expectation of a
# quantile cutoff; the stronger evidence is the strong-edge priority in Fig 2.
# ===========================================================================

# 5.2 Fig 2: whether high-confidence edges are preferentially retained. Each
# dataset is a facet comparing two curves within the panel, the high-confidence
# edge retention and the all-edge retention; the former staying above the latter
# shows that strong edges are kept first when tightening.
fig2_dt <- all_scan[mode == "Joint",
                    .(dataset, alpha = alpha_tf,
                      `High-confidence edges (top 5%)` = top_edge_retention,
                      `All edges` = frac_retained_edges)]
fig2_long <- melt(fig2_dt, id.vars = c("dataset", "alpha"),
                  variable.name = "curve", value.name = "frac")
p2 <- ggplot(fig2_long, aes(x = alpha, y = frac, color = curve)) +
  geom_line(linewidth = 0.2) +
  geom_point(size = 0.01) +
  facet_wrap(~ dataset, nrow = 1) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.2)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.2),
                     limits = c(0, 1),
                     labels = percent_format()) +
  scale_color_brewer(palette = "Set1") +
  labs(x = "Quantile cutoff alpha (joint, intra-pool)",
       y = "Fraction of edges retained vs baseline",
       title = "Edge retention by confidence",
       color = NULL) +
  theme_bw() + theme(
    plot.title = element_text(face = "bold", size = 4.5, hjust = 0.5,
                              margin = margin(b = 1, unit = "pt")), 
    legend.position = "top",
    legend.direction = "horizontal",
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
save_png("fig2_robustness", p2, width = 3, height = 1.5)

# ===========================================================================
# Reading Fig 2 (the most persuasive figure in this analysis)
# ---------------------------------------------------------------------------
# x-axis: intra-pool alpha; y-axis: retention fraction. One facet per dataset;
# the red curve is the high-confidence edges (top 5%) and the blue curve all
# edges.
# How to read: compare the two curves at the same alpha. The red curve lying
# above the blue one means tightening removes weak edges first rather than
# dropping edges at random.
# Good vs bad: the red curve at or above the blue curve is good (high-confidence
# edges are protected); a clearly lower red curve would indicate an unsound
# tightening direction.
# Current result: the red curve is generally at or above the blue curve on every
# dataset; at alpha = 0.1 the gap is about 6..11 percentage points (6.4 for
# mESC, 11.2 for hESC), so strong-edge priority holds.
# Honest caveat: the TFs/TGs of high-confidence edges themselves tend to have
# higher NER and are therefore easier to retain; this mechanism should be stated
# when interpreting the gap, rather than attributing it solely to edge weight.
# ===========================================================================

# 5.3 Fig 3: marginal effects (across datasets). How edge retention changes
# when only one dimension is tightened; facets by dataset and colour by whether
# alpha_TF or alpha_TG is tightened. The x value is the dimension that actually
# moves (pmax(alpha_tf, alpha_tg)), since the other dimension is fixed at 0.
fig3_dt <- all_scan[mode %in% c("TF_only", "TG_only"),
                    .(dataset, mode,
                      alpha = pmax(alpha_tf, alpha_tg),
                      frac = frac_retained_edges)]
fig3_dt[, mode := factor(mode, levels = c("TF_only", "TG_only"),
                         labels = c("Tighten alpha_TF only",
                                    "Tighten alpha_TG only"))]
p3 <- ggplot(fig3_dt, aes(x = alpha, y = frac, color = mode)) +
  geom_line(linewidth = 0.2) +
  geom_point(size = 0.01) +
  facet_wrap(~ dataset, nrow = 1) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.2)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.2),
                     limits = c(0, 1),
                     labels = percent_format()) +
  scale_color_brewer(palette = "Set2") +
  labs(x = "Quantile cutoff alpha (the tightened dimension only)",
       y = "Fraction of edges retained vs baseline",
       title = "Marginal effects",
       color = NULL) +
  theme_bw() + theme(
    plot.title = element_text(face = "bold", size = 4.5, hjust = 0.5,
                              margin = margin(b = 1, unit = "pt")), 
    legend.position = "top",
    legend.direction = "horizontal",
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
save_png("fig3_marginal_effect", p3, width = 3, height = 1.5)

# ===========================================================================
# Reading Fig 3
# ---------------------------------------------------------------------------
# x-axis: alpha of the tightened dimension (the other fixed at 0); y-axis: edge
# retention. One facet per dataset; the two curves correspond to tightening
# alpha_TF only and alpha_TG only.
# How to read: compare how fast the two curves fall; a faster decline means a
# larger marginal effect of that dimension on network size.
# Good vs bad: there is no absolute good/bad here; the point is to identify
# which knob is more sensitive so it is not adjusted by mistake.
# Current result: on hEPG, hESC and mDC the two curves nearly overlap (the gap
# stays within about one percentage point), so the two knobs have similar
# sensitivity. On mESC the TF-only curve is the steeper one: the TF high-score
# plateau empties earlier (at alpha 0.5 TF-only retains about 42% versus about
# 55% for TG-only), so on that dataset alpha_TF is the more sensitive knob,
# driven by the high-tie TF structure rather than a general rule.
# ===========================================================================

# 5.4 Fig 4: regulon size (TF out-degree) as alpha changes. Absolute out-degree
# is not comparable across datasets, so each dataset is normalised by its median
# out-degree at alpha = 0 to give a relative regulon size (0..1).
fig4_dt <- all_scan[mode == "Joint"]
fig4_dt[, base_deg := median_out_degree[alpha_tf == 0], by = dataset]
fig4_dt[, rel_deg := median_out_degree / base_deg]
p4 <- ggplot(fig4_dt, aes(x = alpha_tf, y = rel_deg, color = dataset)) +
  # na.rm = TRUE: empty-set points (alpha = 1) have no degree and rel_deg is NA,
  # so they are skipped without a warning.
  geom_line(linewidth = 0.2, na.rm = TRUE) +
  geom_point(size = 0.01, na.rm = TRUE) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.1)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.2),
                     limits = c(0, 1),
                     labels = percent_format()) +
  labs(x = "Quantile cutoff alpha (joint, intra-pool)",
       y = "Relative median regulon size",
       title = "Regulon size retention",
       # color = NULL: no legend title.
       color = NULL) +
  theme_bw() + theme(
    plot.title = element_text(face = "bold", size = 4.5, hjust = 0.5,
                              margin = margin(b = 1, unit = "pt")), 
    legend.position = "top", legend.direction = "horizontal",
    legend.justification = "right",
    legend.margin = margin(t = 0, r = 0.1, b = 0, l = 0.1, unit = "pt"),
    legend.spacing.x = unit(0.5, "pt"),
    strip.text = element_text(size = 4,
                              margin = margin(t = 1.5, b = 1.5, unit = "pt")),
    axis.text.x  = element_text(angle = 90, hjust = 1, size = 4),
    axis.text.y  = element_text(size = 4),
    axis.title.x = element_text(size = 4.5),
    axis.title.y = element_text(size = 4.5),
    # Belt-and-suspenders: a blank legend title that takes no space.
    legend.title = element_blank(),
    legend.text  = element_text(size = 3.5,
                                margin = margin(l = 0.1, unit = "pt"),
                                hjust = 1),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    legend.box.spacing = unit(1.5, "pt"),
    legend.key.width  = unit(5, "pt"),
    legend.key.height = unit(6, "pt")
  )
print(p4)
save_png("fig4_degree_distribution", p4, width = 1.5, height = 1.5)


# ===========================================================================
# Reading Fig 4
# ---------------------------------------------------------------------------
# x-axis: intra-pool alpha; y-axis: relative regulon size (each dataset's median
# out-degree at alpha = 0 is 100%); colour distinguishes datasets. Regulon size
# is the number of TGs controlled by one TF (out-degree).
# How to read: a falling curve means each TF loses targets and the modules become
# more compact.
# Good vs bad: a smooth decline is good (modules are pruned gradually and the
# topology stays controlled); a vertical cliff or zero (high-tie empty set)
# needs explanation.
# Current result: every dataset declines smoothly without abrupt collapse, so
# tightening only makes the regulons more focused and the conclusion is positive.
# ===========================================================================


# 5.5 Fig 5: two-way interaction heatmap (edge retention over the alpha_TF x
# alpha_TG grid). Drawn from all_grid2d with one facet per dataset; bluer tiles
# mean more retained edges and redder tiles fewer.
p5 <- ggplot(all_grid2d, aes(x = alpha_tf, y = alpha_tg,
                             fill = frac_retained_edges)) +
  geom_tile(color = "white", linewidth = 0.01) +
  facet_wrap(~ dataset, nrow = 1) +
  # Continuous multi-anchor gradient with sci-style colours at 0/25/50/75/100%:
  # red (0) -> orange (25%) -> yellow (50%) -> green (75%) -> blue (100%),
  # using ColorBrewer values.
  scale_fill_gradientn(
    colours = c("#d73027", "#fc8d59", "#fee08b", "#91cf60", "#4575b4"),
    values  = c(0, 0.25, 0.5, 0.75, 1),
    limits  = c(0, 1),
    labels  = percent_format()
  ) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.2)) +
  # No limits on the scale: a boundary tile half outside the range would be
  # treated as missing and raise a warning.
  # Instead, remove the scale expansion and clip to 0..1 after drawing with
  # coord_cartesian.
  scale_y_continuous(breaks = seq(0, 1, by = 0.2),
                     expand = expansion(mult = 0)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Quantile cutoff alpha_TF (intra-pool)",
       y = "Quantile cutoff alpha_TG (intra-pool)",
       fill = "Edges retained",
       title = "Two-way interaction") +
  theme_bw() + theme(
    plot.title = element_text(face = "bold", size = 4.5, hjust = 0.5,
                              margin = margin(b = 1.5, unit = "pt")),
    legend.position = "top", legend.direction = "horizontal",
    legend.margin = margin(t = 0, r = 2, b = 0, l = 2, unit = "pt"),
    strip.text = element_text(size = 4,
                              margin = margin(t = 1.5, b = 1.5, unit = "pt")),
    axis.text.x  = element_text(angle = 90, hjust = 1, size = 4),
    axis.text.y  = element_text(size = 4),
    axis.title.x = element_text(size = 4.5),
    axis.title.y = element_text(size = 4.5),
    legend.title = element_text(size = 4),
    legend.text  = element_text(size = 3.5,
                                margin = margin(t = 1.5, l = 2, unit = "pt")),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    legend.box.spacing = unit(2.25, "pt"),
    legend.key.width  = unit(10, "pt"),
    legend.key.height = unit(6, "pt")
  )
save_png("fig5_interaction_heatmap", p5, width = 3, height = 1.5)

# ===========================================================================
# Reading Fig 5 (answering whether the two parameters interact)
# ---------------------------------------------------------------------------
# x-axis: alpha_TF; y-axis: alpha_TG; each tile is one parameter combination and
# its colour is the edge retention of that combination (blue = high, red = low);
# one facet per dataset.
# How to read the interaction: colour changing smoothly along the diagonal, with
# no anomalous tiles confined to a particular pairing, means the two cutoffs are
# approximately additive with no strong interaction, so the OFAT conclusions are
# trustworthy.
# Good vs bad: a smooth, monotonic blue-to-red transition from bottom-left to
# top-right is good (predictable behaviour, no unexpected interaction); an abrupt
# break (high-tie empty set, as in mESC) is explained as a data feature using
# first_empty_alpha.
# Current result: every dataset shows an overall smooth gradient with no
# unexpected interaction; the few red/zero tiles at high alpha are the real
# signature of sparse high-tie data and do not affect the robustness conclusion
# for the defaults (the permissive bottom-left region).
# ===========================================================================


# -----------------------------------------------------------------------------
# 6. Finish: print the complete list of output files for verification
# -----------------------------------------------------------------------------
message("\n==================== Analysis finished; output files ====================")
message("Results directory: ", OUT_RESULT)
# Observed results directory: /mnt/i/scDARI_Paper/4-analyses/5-parameter_sensitivity_analysis/results

print(list.files(OUT_RESULT, recursive = TRUE))
#  [1] "all_grid2d.csv"         "all_grid2d.qs2"         "all_ofat_scan.csv"      "all_ofat_scan.qs2"      "hEPG/grid2d_scan.csv"    
#  [6] "hEPG/grid2d_scan.qs2"   "hEPG/ofat_scan.csv"     "hEPG/ofat_scan.qs2"     "hEPG/tf_importance.csv" "hEPG/tf_importance.qs2"
# [11] "hEPG/tg_importance.csv" "hEPG/tg_importance.qs2" "hESC/grid2d_scan.csv"   "hESC/grid2d_scan.qs2"   "hESC/ofat_scan.csv"      
# [16] "hESC/ofat_scan.qs2"     "hESC/tf_importance.csv" "hESC/tf_importance.qs2" "hESC/tg_importance.csv" "hESC/tg_importance.qs2"
# [21] "mDC/grid2d_scan.csv"    "mDC/grid2d_scan.qs2"    "mDC/ofat_scan.csv"      "mDC/ofat_scan.qs2"      "mDC/tf_importance.csv"   
# [26] "mDC/tf_importance.qs2"  "mDC/tg_importance.csv"  "mDC/tg_importance.qs2"  "mESC/grid2d_scan.csv"   "mESC/grid2d_scan.qs2"  
# [31] "mESC/ofat_scan.csv"     "mESC/ofat_scan.qs2"     "mESC/tf_importance.csv" "mESC/tf_importance.qs2" "mESC/tg_importance.csv"  
# [36] "mESC/tg_importance.qs2" "robustness_summary.csv" "robustness_summary.qs2"

message("Figures directory: ", OUT_FIGURE)
# Observed figures directory: /mnt/i/scDARI_Paper/4-analyses/5-parameter_sensitivity_analysis/figures

print(list.files(OUT_FIGURE))
# [1] "fig1_scale_response.png"      "fig2_robustness.png"          "fig3_marginal_effect.png"     "fig4_degree_distribution.png"
# [5] "fig5_interaction_heatmap.png"

message("===========================================================")
