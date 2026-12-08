# ==============================================================================
# Grouped permutation importance of the terminal filtering features
# ------------------------------------------------------------------------------
# PURPOSE
#   Quantify how strongly each feature group used by the terminal filter
#   (filter_GRN) affects the final edge decision. For one group at a time, the
#   group is perturbed across candidate TF-TG pairs WITHOUT retraining the
#   model; only the terminal filter is re-run, and the resulting edge set and
#   importance score (IS) are compared with the unperturbed baseline. A larger
#   change means that the group is more decisive.
#
# WHY NOT PCA
#   PCA summarises covariance/collinearity among features but is blind to the
#   final decision. Perturbing the decision itself directly answers which data
#   source drives edge acceptance.
#
# FEATURE GROUPS (by biological source)
#   1. iGRN      FG.theta_i.R
#      Combined evidence from Kraskov mutual information (with CLR background
#      correction and within-TF rank normalisation) and the ChIP-Atlas prior,
#      sparsified by global/per-TF thresholds. The ChIP information is embedded
#      in this group and is evaluated as one indivisible block.
#   2. dynamics  FG.theta_p_norm.R, FG.Loss_norm.R
#   3. TF_expr   F.NZER.R, F.NZEA.R, F.EA.R
#   4. TG_expr   G.NZER.R, G.NZEA.R, G.EA.R
#
# TREATMENTS (no model retraining)
#   - permute: shuffle each raw column over all candidate pairs; the marginal
#              distribution is preserved while the feature-to-edge association
#              is destroyed.
#   - block:   for TF/TG groups only, reshuffle whole TF/TG blocks so the
#              within-block constant structure is preserved.
#   - neutral: deterministically set the group's contribution to zero.
#
# METRICS (E0 = baseline edge set, E1 = perturbed edge set)
#   Jaccard     = |E0 intersect E1| / |E0 union E1|                       in [0,1]
#   kept_frac   = |E0 intersect E1| / |E0|                               in [0,1]
#   added       = |E1 setdiff E0|  (new edges introduced)
#   n_edge      = |E1|
#   IS_spearman = Spearman correlation of baseline vs perturbed IS (rank agreement)
#   IS_nrmse    = sqrt(mean((IS1 - IS0)^2)) / (max(IS0) - min(IS0))
#   For the three similarity metrics, a LOWER value means a more decisive group;
#   for IS_nrmse, a HIGHER value means a more decisive group.
#
# SCOPE AND HONEST LIMITATIONS
#   - These are marginal effects of perturbing one group at a time. Groups may
#     share information, so the effects are not additive and must not be turned
#     into percentage shares.
#   - iGRN is a single MI+ChIP block and cannot be split within this framework.
#   - The terminal filter is permissive (a low 2% quantile plus TF rescue), so
#     edge-set changes are small; the IS-level metrics are the more sensitive
#     readout.
#
# OUTPUTS
#   - baseline_<ds>_<ct>.csv
#   - permutation_importance_long.csv, permutation_importance_summary.csv
#   - importance_ranking.csv, cross_dataset_rank.csv
#   - permutation_jaccard.png, permutation_kept_frac.png,
#     permutation_IS_spearman.png
# ==============================================================================


# ------------------------------------------------------------------------------
# 0. Configuration
# ------------------------------------------------------------------------------
# Four benchmark datasets used in the paper.
DATASETS <- c("hEPG", "hESC", "mDC", "mESC")

# %s is replaced by the dataset name; note the space inside "5 Infer GRN".
QS_TEMPLATE <- "/mnt/i/scDARI_Paper/3-benchmark/6-scDARI/%s/5 Infer GRN/interest_cell_type_pGRN.qs2"
OUT_DIR     <- "/mnt/i/scDARI_Paper/4-analyses/1-feature_contribution_analysis"

B          <- 100     # number of random permutations per group
DO_NEUTRAL <- TRUE    # include the deterministic zero-contribution control
DO_BLOCK   <- TRUE    # include block permutation for the TF/TG groups
NCORES     <- parallel::detectCores() - 1   # worker cores; use 1 on Windows
SEED_BASE  <- 1234

IS_QUAN_CUTOFF <- 0.02   # identical to the filter_GRN default
MIN_TG_PER_TF  <- 1
RESCUE_Q       <- 0.00


# ------------------------------------------------------------------------------
# 1. Packages and output directory
# ------------------------------------------------------------------------------
suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE))
    install.packages("data.table", repos = "https://cloud.r-project.org")
  if (!requireNamespace("qs2", quietly = TRUE))
    install.packages("qs2", repos = "https://cloud.r-project.org")
  if (!requireNamespace("ggplot2", quietly = TRUE))
    install.packages("ggplot2", repos = "https://cloud.r-project.org")
  library(data.table)
  library(ggplot2)
})
# showWarnings is kept TRUE: an existing directory gives an informative warning.
dir.create(OUT_DIR, recursive = TRUE, showWarnings = TRUE)


# ------------------------------------------------------------------------------
# 2. Feature definitions: nine terminal features, four source groups
# ------------------------------------------------------------------------------
FEAT_NAMES <- c(
  "FG.theta_p_norm.R", "FG.Loss_norm.R", "FG.theta_i.R",
  "F.NZER.R", "F.NZEA.R", "F.EA.R",
  "G.NZER.R", "G.NZEA.R", "G.EA.R")

# Raw (pre-rank) column corresponding to each ranked .R feature.
RAW_OF_RANK <- c(
  "FG.theta_p_norm.R" = "FG.theta_p_norm",
  "FG.Loss_norm.R"    = "FG.Loss_norm",
  "FG.theta_i.R"      = "FG.theta_i",
  "F.NZER.R" = "F.NZER", "F.NZEA.R" = "F.NZEA", "F.EA.R" = "F.EA",
  "G.NZER.R" = "G.NZER", "G.NZEA.R" = "G.NZEA", "G.EA.R" = "G.EA")

# Each group lists its raw columns and its ranked .R columns.
GROUPS <- list(
  iGRN = list(raw = "FG.theta_i", rnk = "FG.theta_i.R"),
  dynamics = list(raw = c("FG.theta_p_norm", "FG.Loss_norm"),
                  rnk = c("FG.theta_p_norm.R", "FG.Loss_norm.R")),
  TF_expr = list(raw = c("F.NZER", "F.NZEA", "F.EA"),
                 rnk = c("F.NZER.R", "F.NZEA.R", "F.EA.R")),
  TG_expr = list(raw = c("G.NZER", "G.NZEA", "G.EA"),
                 rnk = c("G.NZER.R", "G.NZEA.R", "G.EA.R"))
)
GROUP_ORDER <- names(GROUPS)

# Block permutation is meaningful only for the block-constant TF/TG groups.
BLOCK_GROUPS <- c("TF_expr", "TG_expr")

# filter_GRN defaults, copied verbatim so the terminal filter is reproduced exactly.
CUT_LIST <- list(
  "FG.theta_p_norm.R" = 0.48, "FG.Loss_norm.R" = 0.63, "FG.theta_i.R" = 0.67,
  "F.NZER.R" = 0.24, "F.NZEA.R" = 0.32, "F.EA.R" = 0.77,
  "G.NZER.R" = 0.23, "G.NZEA.R" = 0.33, "G.EA.R" = 0.21)
SCALE_LIST <- list(
  "FG.theta_p_norm.R" = 0.22, "FG.Loss_norm.R" = 0.55, "FG.theta_i.R" = 0.26,
  "F.NZER.R" = 0.64, "F.NZEA.R" = 0.75, "F.EA.R" = 0.39,
  "G.NZER.R" = 0.56, "G.NZEA.R" = 0.43, "G.EA.R" = 0.31)
WEIGHT_LIST <- list(
  "FG.theta_p_norm.R" = 0.25, "FG.Loss_norm.R" = 0.00, "FG.theta_i.R" = 0.26,
  "F.NZER.R" = 0.15, "F.NZEA.R" = 0.11, "F.EA.R" = 0.09,
  "G.NZER.R" = 0.03, "G.NZEA.R" = 0.07, "G.EA.R" = 0.04)


# ------------------------------------------------------------------------------
# 3. Helper functions
# ------------------------------------------------------------------------------

# Rank-normalise onto (0,1] using all values (including zeros); for F/G features.
rank01 <- function(x) {
  r <- rank(x, ties.method = "min", na.last = "keep")
  r / max(r, na.rm = TRUE)
}

# Rank only positive values for theta_p/loss/theta_i; non-positive values get
# zero_rank.
rank_over_positive <- function(x, zero_rank = 0) {
  out <- rep(NA_real_, length(x))
  pos <- !is.na(x) & x > 0
  if (any(pos)) out[pos] <- rank(x[pos], ties.method = "min") / sum(pos)
  if (!is.na(zero_rank)) out[!pos] <- zero_rank
  out
}

# 3.1 Feature preparation: nine .R columns -> orientation alignment, quantile
# truncation, positive rescaling -> the .C matrix.
prepare_C <- function(df) {
  X <- as.matrix(df[, FEAT_NAMES, drop = FALSE])
  for (j in seq_along(FEAT_NAMES)) {
    feat <- FEAT_NAMES[j]
    v <- if (feat == "FG.Loss_norm.R") 1 - X[, j] else X[, j]  # only reversed feature
    cut_value <- stats::quantile(v, probs = CUT_LIST[[feat]])
    v[v < cut_value] <- 0                                       # strict "<" set to zero
    smin <- SCALE_LIST[[feat]]
    pos <- v > 0
    pv <- v[pos]; rng <- range(pv)
    pv <- (pv - rng[1]) / (rng[2] - rng[1] + 1e-10) * (1 - smin) + smin
    v[pos] <- pv
    X[, j] <- v
  }
  colnames(X) <- paste0(FEAT_NAMES, ".C")
  X
}

# 3.2 Given the raw df (needed for rescue) and the prepared .C matrix, compute IS,
# the quantile filter, and the TF rescue.
apply_filter <- function(df, X) {
  n <- nrow(df)
  w <- unlist(WEIGHT_LIST)[FEAT_NAMES]
  IS <- as.numeric(X %*% w)
  IS_cutoff <- unname(stats::quantile(IS, probs = IS_QUAN_CUTOFF))
  filter_keep <- IS >= IS_cutoff

  rescue_keep <- logical(n)
  ord <- order(   # nine priority keys, identical to filter_GRN
    -df$FG.theta_p_norm.R, -df$FG.theta_i, df$FG.Loss_norm.R,
    -df$G.EA, -df$F.EA, -df$G.NZEA, -df$F.NZEA,
    -df$G.NZER, -df$F.NZER)
  tf_id <- as.integer(as.factor(df$TF))
  tftg_rank <- integer(n)
  tftg_rank[ord] <- stats::ave(seq_len(n), tf_id[ord], FUN = seq_along)
  cand_idx <- which(tftg_rank <= MIN_TG_PER_TF)
  q_thresh <- stats::quantile(df$FG.theta_p_norm.R[cand_idx],
                              RESCUE_Q, names = FALSE)
  cand_idx <- cand_idx[df$FG.theta_p_norm.R[cand_idx] >= q_thresh]
  per_tf_count <- tabulate(tf_id[filter_keep], max(tf_id))
  cand_keep_count <- per_tf_count[tf_id[cand_idx]]
  cand_keep_count[is.na(cand_keep_count)] <- 0
  need_idx <- cand_idx[
    cand_keep_count < MIN_TG_PER_TF &
      tftg_rank[cand_idx] <= (MIN_TG_PER_TF - cand_keep_count)]
  rescue_keep[need_idx] <- TRUE

  list(keep = filter_keep | rescue_keep, IS = IS)
}
# Full pipeline: prepare features and apply the filter.
run_full <- function(df) apply_filter(df, prepare_C(df))

# Edge-set and IS scoring (keep1/IS1 = perturbed, keep0/IS0 = baseline).
score_all <- function(keep1, IS1, keep0, IS0) {
  e1 <- which(keep1); e0 <- which(keep0)
  inter <- sum(e1 %in% e0)
  is_range <- max(IS0) - min(IS0) + .Machine$double.eps
  data.frame(
    jaccard   = inter / length(union(e0, e1)),
    kept_frac = inter / length(e0),
    added     = sum(!e1 %in% e0),
    n_edge    = length(e1),
    IS_spearman = suppressWarnings(cor(IS0, IS1, method = "spearman")),
    IS_nrmse    = sqrt(mean((IS1 - IS0)^2)) / is_range)
}

# Recompute a group's .R columns after perturbation so raw and ranked columns
# stay consistent.
rerank_group <- function(d2, group) {
  for (rc in GROUPS[[group]]$rnk) {
    raw <- RAW_OF_RANK[rc]
    d2[[rc]] <- if (rc == "FG.Loss_norm.R")
      rank_over_positive(d2[[raw]], NA)
    else if (rc %in% c("FG.theta_p_norm.R", "FG.theta_i.R"))
      rank_over_positive(d2[[raw]], 0)
    else rank01(d2[[raw]])
  }
  d2
}

# Block permutation: reshuffle whole TF/TG blocks, preserving the within-block
# constant structure; for TF/TG groups only.
block_permute <- function(d2, group) {
  idcol <- if (group == "TF_expr") d2$TF else d2$TG
  uids <- unique(idcol)
  id_map <- setNames(sample(uids), uids)     # old block -> random block
  new_id <- unname(id_map[idcol])
  for (rc in GROUPS[[group]]$raw) {
    lut <- tapply(d2[[rc]], idcol, function(x) x[1])  # one representative per block
    d2[[rc]] <- lut[new_id]
  }
  rerank_group(d2, group)
}


# ------------------------------------------------------------------------------
# 4. Outer loop over datasets; inner parallel execution
# ------------------------------------------------------------------------------
t_all <- Sys.time()
all_RES <- list()          # per-dataset long tables, combined at the end

for (ds in DATASETS) {
  t_ds <- Sys.time()
  qs_file <- sprintf(QS_TEMPLATE, ds)
  message("\n================ Dataset: ", ds, " ================")
  pGRN <- qs2::qs_read(qs_file)                 # qs2 rather than readRDS
  use_ct <- names(pGRN)                      # all cell types in this object

  # 4.1 Build the baseline per cell type (with a replication check) and assemble
  # cell_data.
  cell_data <- list()
  for (ct in use_ct) {
    t0 <- Sys.time()
    df <- as.data.frame(pGRN[[ct]][["pred_summary"]])
    need_cols <- unique(c("TF", FEAT_NAMES, unname(RAW_OF_RANK)))
    miss <- setdiff(need_cols, names(df))
    if (length(miss) > 0)
      stop("Dataset ", ds, " cell type ", ct, " missing columns: ",
           paste(miss, collapse = ", "))

    base <- run_full(df)
    if ("keep" %in% names(df)) {
      if (!identical(base$keep, as.logical(df$keep)))
        stop("Baseline replication does not match the stored keep; check filter_GRN parameters.")
      message("[", ct, "] Terminal filter replication matches the stored keep.")
    }
    message("[", ct, "] Baseline edges = ", sum(base$keep),
            "; baseline preparation time ", format(Sys.time() - t0))

    data.table::fwrite(
      data.frame(TF = df$TF, TG = df$TG, IS = base$IS, keep = base$keep),
      file.path(OUT_DIR, paste0("baseline_", ds, "_", ct, ".csv")))

    keep_cols <- unique(c("TF", "TG", FEAT_NAMES, unname(RAW_OF_RANK)))
    cell_data[[ct]] <- list(df = df[, keep_cols, drop = FALSE],
                            keep0 = base$keep, IS0 = base$IS, C0 = prepare_C(df))
  }

  # 4.2 Task grid: global permutation + block permutation + neutral.
  perm_grid <- expand.grid(ct = use_ct, group = GROUP_ORDER, b = seq_len(B),
                           type = "permute", stringsAsFactors = FALSE)
  block_grid <- if (DO_BLOCK)
    expand.grid(ct = use_ct, group = BLOCK_GROUPS, b = seq_len(B),
                type = "block", stringsAsFactors = FALSE) else NULL
  neu_grid <- if (DO_NEUTRAL)
    expand.grid(ct = use_ct, group = GROUP_ORDER, b = 0L,
                type = "neutral", stringsAsFactors = FALSE) else NULL
  task_grid <- data.table::rbindlist(
    list(perm_grid, block_grid, neu_grid), fill = TRUE)
  n_task <- nrow(task_grid)
  message(n_task, " tasks (permute ", nrow(perm_grid),
          " + block ", nrow(block_grid), " + neutral ", nrow(neu_grid),
          ") using ", NCORES, " cores.")

  # 4.3 Worker: branch on treatment type.
  worker <- function(k) {
    ct <- task_grid$ct[k]; group <- task_grid$group[k]
    typ <- task_grid$type[k]; b <- task_grid$b[k]
    cd <- cell_data[[ct]]

    if (typ == "neutral") {
      Xn <- cd$C0
      Xn[, paste0(GROUPS[[group]]$rnk, ".C")] <- 0
      out <- apply_filter(cd$df, Xn)
    } else {
      set.seed(SEED_BASE + (k - 1L) * 97L + b)
      if (typ == "block") {
        d2 <- block_permute(cd$df, group)
      } else {
        d2 <- cd$df; N <- nrow(d2)
        for (rc in GROUPS[[group]]$raw)
          d2[[rc]] <- d2[[rc]][sample.int(N)]
        d2 <- rerank_group(d2, group)
      }
      out <- run_full(d2)
    }
    s <- score_all(out$keep, out$IS, cd$keep0, cd$IS0)
    data.frame(dataset = ds, cell_type = ct, group = group, type = typ, b = b, s)
  }

  # 4.4 Parallel execution. hESC uses half the cores; it has the largest
  # candidate table of the four datasets.
  t_perm <- Sys.time()
  if (NCORES > 1 && .Platform$OS.type == "unix") {
    if (ds == "hESC") {
      results <- parallel::mclapply(seq_len(n_task), worker,
                                   mc.cores = min(round(NCORES / 2), n_task))
    } else {
      results <- parallel::mclapply(seq_len(n_task), worker,
                                   mc.cores = min(NCORES, n_task))
    }
  } else {
    results <- lapply(seq_len(n_task), worker)
  }
  RES_ds <- data.table::rbindlist(results)

  all_RES[[ds]] <- RES_ds
  qs2::qs_save(all_RES, file.path(OUT_DIR, "all_RES.qs2"))

  rm(pGRN, cell_data, results); gc(verbose = FALSE)
  message("Dataset ", ds, " finished in ", format(Sys.time() - t_perm))
}

# Observed run log (B = 100, four datasets):
#   hEPG: baseline 1,980,986 edges; 604 tasks (400 permute + 200 block + 4 neutral); 20.11 min
#   hESC: baseline 4,079,757 edges; 604 tasks; 42.53 min
#   mDC:  baseline   944,542 edges; 604 tasks; 11.38 min
#   mESC: baseline 2,302,557 edges; 604 tasks; 24.31 min


# ------------------------------------------------------------------------------
# 5. Long table and summary table
# ------------------------------------------------------------------------------
RES <- data.table::rbindlist(all_RES)
RES$group <- factor(RES$group, levels = GROUP_ORDER)
RES$type <- factor(RES$type, levels = c("permute", "block", "neutral"))
data.table::fwrite(RES, file.path(OUT_DIR, "permutation_importance_long.csv"))
message("\nLong table written, total rows: ", nrow(RES))
# Long table written, total rows: 2416  (= 4 datasets x 604 tasks)

# ===========================================================================
# How to read the long table (permutation_importance_long)
# ---------------------------------------------------------------------------
# One row = one treatment on one cell type / feature group / replicate.
#   dataset, cell_type : data source
#   group              : perturbed feature group
#   type               : permute / block / neutral
#   b                  : replicate index (0 for neutral)
#   jaccard, kept_frac, added, n_edge : edge-set outcomes
#   IS_spearman, IS_nrmse            : IS-level outcomes
# Lower jaccard / kept_frac / IS_spearman and higher IS_nrmse mean a more
# decisive group.
# ===========================================================================

# Summary: median + IQR for permute/block; a single point for neutral.
summarize_one <- function(d) {
  qj <- quantile(d$jaccard, c(.25, .5, .75), na.rm = TRUE)
  qk <- quantile(d$kept_frac, c(.25, .5, .75), na.rm = TRUE)
  qs <- quantile(d$IS_spearman, c(.25, .5, .75), na.rm = TRUE)
  data.frame(dataset = d$dataset[1], cell_type = d$cell_type[1],
             group = as.character(d$group[1]), type = as.character(d$type[1]),
             n = nrow(d),
             jaccard_median = qj[2], jaccard_Q1 = qj[1], jaccard_Q3 = qj[3],
             kept_frac_median = qk[2], kept_frac_Q1 = qk[1], kept_frac_Q3 = qk[3],
             IS_spearman_median = qs[2], IS_spearman_Q1 = qs[1], IS_spearman_Q3 = qs[3],
             IS_nrmse_median = median(d$IS_nrmse, na.rm = TRUE))
}
summ <- do.call(rbind, lapply(
  split(RES, list(RES$dataset, RES$cell_type, RES$group, RES$type), drop = TRUE),
  summarize_one))
summ <- summ[order(summ$dataset, summ$cell_type,
                   match(summ$group, GROUP_ORDER),
                   factor(summ$type, c("permute", "block", "neutral"))), ]
data.table::fwrite(summ, file.path(OUT_DIR, "permutation_importance_summary.csv"))
print(data.frame(lapply(summ, function(x) if (is.numeric(x)) round(x, 3) else x)))

# ===========================================================================
# How to read the summary table (permutation_importance_summary)
# ---------------------------------------------------------------------------
# One row = one dataset / cell type / feature group / treatment.
#   n                 : number of replicates (B for permute/block, 1 for neutral)
#   *_median          : median across replicates (the typical level)
#   *_Q1, *_Q3        : 25th and 75th percentiles; Q3 - Q1 (IQR) measures
#                       spread. A narrow IQR means a stable result.
#   IS_nrmse_median   : median normalised IS error
# Reading rule: for the similarity metrics, a smaller median means a more
# decisive group; for IS_nrmse, a larger median means a more decisive group.
# Use the IQR to judge stability and the neutral row to see the deterministic
# boundary.
#
# Objective reading of the current results
#   - Jaccard stays high (about 0.96-1.00) and kept_frac above about 0.98 for
#     every group, so the edge set is not controlled by any single group; it is
#     jointly and redundantly supported, consistent with the permissive filter.
#   - IS_spearman provides the clearest separation: dynamics and TF_expr show
#     the lowest values (most rank disruption) and TG_expr the highest (least
#     disruption).
# ===========================================================================


# ------------------------------------------------------------------------------
# 6. Importance ranking and cross-dataset rank
# ------------------------------------------------------------------------------
# Main ranking uses permute only; block is a robustness check and neutral is the
# deterministic boundary.
view <- summ[summ$type == "permute",
             c("dataset", "cell_type", "group", "jaccard_median", "kept_frac_median",
               "IS_spearman_median", "IS_nrmse_median")]
# Importance index: a monotone re-expression of IS_spearman with the direction
# reversed for readability. It is NOT an additive share; values must not be summed.
view$importance_score <- 1 - view$IS_spearman_median
view <- view[order(view$dataset, view$IS_spearman_median), ]
data.table::fwrite(view, file.path(OUT_DIR, "importance_ranking.csv"))
print(view)

# ===========================================================================
# How to read the importance ranking (importance_ranking)
# ---------------------------------------------------------------------------
# One row = one feature group within a dataset. Rows are ordered within each
# dataset by IS_spearman ascending, so the top row is the most decisive group
# and the bottom row the least decisive.
#   importance_score = 1 - IS_spearman in [0,1]; larger means more decisive.
# It only reverses the similarity direction; it is not a percentage and cannot
# be used for share decomposition.
# Current ranks (1 = most decisive):
#   hEPG: dynamics, TF_expr, iGRN, TG_expr
#   hESC: dynamics, TF_expr, iGRN, TG_expr
#   mDC:  TF_expr, iGRN, TG_expr, dynamics        (dynamics is the exception)
#   mESC: dynamics, TF_expr, iGRN, TG_expr
# ===========================================================================

# Within-dataset rank (1 = most decisive) from the IS_spearman ordering.
rank_view <- do.call(rbind, lapply(split(view, view$dataset), function(d) {
  d <- d[order(d$IS_spearman_median), ]
  data.frame(dataset = d$dataset, group = d$group,
             rank_in_dataset = seq_len(nrow(d)))
}))
print(rank_view, row.names = FALSE)

# Cross-dataset summary: mean rank and the per-dataset rank string.
cross_rank <- do.call(rbind, lapply(split(rank_view, rank_view$group), function(d)
  data.frame(group = d$group[1],
             mean_rank = mean(d$rank_in_dataset),
             ranks = paste(d$rank_in_dataset, collapse = ","))))
cross_rank <- cross_rank[order(cross_rank$mean_rank), ]
data.table::fwrite(cross_rank, file.path(OUT_DIR, "cross_dataset_rank.csv"))

message("\n==== Cross-dataset mean rank (smaller = more decisive) ====")
print(cross_rank, row.names = FALSE)
# Current output:
#   TF_expr  mean 1.75  ranks 2,2,1,2
#   dynamics mean 1.75  ranks 1,1,4,1
#   iGRN     mean 2.75  ranks 3,3,2,3
#   TG_expr  mean 3.75  ranks 4,4,3,4

# ===========================================================================
# How to read the cross-dataset rank (cross_dataset_rank)
# ---------------------------------------------------------------------------
#   mean_rank : average within-dataset rank; smaller means overall more decisive.
#   ranks     : the rank in each dataset, in DATASETS order.
# Objective reading:
#   - TF_expr and dynamics tie for the smallest mean rank (1.75), iGRN is middle
#     (2.75), and TG_expr is consistently the least decisive (3.75).
#   - The ranks are largely stable across datasets. The clear exception is
#     dynamics on mDC (rank 4); this should be reported as a dataset-specific
#     result rather than hidden.
# ===========================================================================


# ------------------------------------------------------------------------------
# 7. Plots: one PNG per similarity metric, faceted by dataset, dpi = 300
# ------------------------------------------------------------------------------
# All appearance settings are centralised in PLOT; edit this single list.
# PLOT <- list(
#   # Text sizes
#   title_size        = 12,
#   strip_size        = 9,
#   axis_title_size   = 9,
#   axis_text_size    = 7,
#   legend_title_size = 8,
#   legend_text_size  = 7,
#   caption_size      = 5,
#   # Raw per-replicate points (geom_jitter)
#   dot_shape    = 16,
#   dot_size     = 0.5,
#   dot_alpha    = 0.35,
#   jitter_width = 0.18,
#   # Median + IQR pointrange
#   point_shape  = 16,
#   point_size   = 0.25,
#   line_width   = 0.5,
#   line_type    = "solid",
#   dodge_width  = 0.4,
#   # Neutral marker
#   neutral_shape = 23,
#   neutral_size  = 1,
#   # Distinct, publication-ready colours
#   color_permute = "#2b6cb0",  # blue
#   color_block   = "#c53030",  # red
#   color_neutral = "#2f855a",  # green
#   # Figure size in inches
#   fig_width  = 6,
#   fig_height = 4
# )
PLOT <- list(
  # Text sizes
  title_size        = 4.5,
  strip_size        = 4.5,
  axis_title_size   = 4.5,
  axis_text_size    = 4,
  legend_title_size = 4,
  legend_text_size  = 3.5,
  caption_size      = 3.5,
  # Raw per-replicate points (geom_jitter)
  dot_shape    = 16,
  dot_size     = 0.01,
  dot_alpha    = 0.35,
  jitter_width = 0.09,
  # Median + IQR pointrange
  point_shape  = 16,
  point_size   = 0.01,
  line_width   = 0.2,
  line_type    = "solid",
  dodge_width  = 0.2,
  # Neutral marker
  neutral_shape = 23,
  neutral_size  = 0.5,
  # Distinct, publication-ready colours
  color_permute = "#2b6cb0",  # blue
  color_block   = "#c53030",  # red
  color_neutral = "#2f855a",  # green
  # Figure size in inches
  fig_width  = 2.5,
  fig_height = 1.8,
  # Spacing and height controls (all in points; absolute, theme-independent)
  title_legend_gap    = 1, # Gap between the plot title and the legend
  legend_panel_gap    = 2, # Gap between the legend and the panel below
  legend_margin       = c(0.1, 0.2, 0.1, 0.2), # Legend outer margin in TRBL order (top, right, bottom, left)
  legend_key_height   = 10, # Legend key height
  legend_item_spacing = 5, # Horizontal gap between legend items
  legend_key_width    = 5, # Legend key width; controls the horizontal gap between each icon and its text label
  strip_margin_v      = 2 # Top/bottom margin of each strip (dataset) label
)

# Plot data: raw permute/block points, the pointrange summary, and neutral.
p_perm <- RES[RES$type %in% c("permute", "block"), ]
p_summ <- summ[summ$type != "neutral", ]
p_neu  <- summ[summ$type == "neutral", ]
p_summ$group <- factor(p_summ$group, levels = GROUP_ORDER)
p_summ$type  <- factor(p_summ$type,  levels = c("permute", "block"))
p_neu$group  <- factor(p_neu$group,  levels = GROUP_ORDER)

# Internal metric name -> display name in the title.
pretty_name <- c(jaccard = "Jaccard",
                 kept_frac = "kept fraction",
                 IS_spearman = "IS Spearman")

for (metric in c("jaccard", "kept_frac", "IS_spearman")) {
  med_col <- paste0(metric, "_median")
  q1_col  <- paste0(metric, "_Q1")
  q3_col  <- paste0(metric, "_Q3")

  # Y range from every value actually drawn (raw points, pointrange, neutral).
  all_y <- c(p_perm[[metric]],
             p_summ[[med_col]], p_summ[[q1_col]], p_summ[[q3_col]],
             p_neu[[med_col]])
  y_min <- min(all_y, na.rm = TRUE)
  y_max <- max(all_y, na.rm = TRUE)
  y_lower <- y_min * 0.99                 # lower bound = 0.99 x minimum
  y_upper <- min(y_max * 1.1, 1)          # upper bound = min(1.1 x max, 1)

  g <- ggplot() +
    # 1) Raw per-replicate points, jittered horizontally, semi-transparent.
    geom_jitter(data = p_perm,
                aes(x = group, y = .data[[metric]], color = type),
                shape = PLOT$dot_shape, size = PLOT$dot_size,
                alpha = PLOT$dot_alpha, width = PLOT$jitter_width,
                na.rm = TRUE) +
    # 2) Median point + IQR bar; permute and block are dodged apart.
    geom_pointrange(data = p_summ,
                    aes(x = group, y = .data[[med_col]],
                        ymin = .data[[q1_col]], ymax = .data[[q3_col]],
                        color = type), shape = PLOT$point_shape,
                    size = PLOT$point_size, linewidth = PLOT$line_width,
                    linetype = PLOT$line_type,
                    position = position_dodge(PLOT$dodge_width),
                    na.rm = TRUE) +
    # 3) Neutral control as a diamond; mapped to "neutral" so it joins the legend.
    geom_point(data = p_neu,
               aes(x = group, y = .data[[med_col]], color = "neutral"),
               shape = PLOT$neutral_shape, size = PLOT$neutral_size,
               fill = PLOT$color_neutral,
               na.rm = TRUE) +
    scale_color_manual(
      values = c(permute = PLOT$color_permute,
                 block   = PLOT$color_block,
                 neutral = PLOT$color_neutral),
      name = "treatment") +
    # Legend markers: circle for permute/block, diamond for neutral.
    guides(color = guide_legend(
      override.aes = list(
        shape = c(PLOT$point_shape, PLOT$point_shape, PLOT$neutral_shape),
        fill  = c(PLOT$color_permute, PLOT$color_block, PLOT$color_neutral)))) +
    facet_wrap(~ dataset, nrow = 1) +
    scale_y_continuous(limits = c(y_lower, y_upper)) +
    labs(x = "Feature group", 
         y = sub("^([a-z])", "\\U\\1", unname(pretty_name[metric]), perl = TRUE),
         title = paste("Grouped permutation importance:", pretty_name[metric]),
         caption = "faint dots = each permutation; pointrange = median + IQR; diamond = neutral") +
    theme_bw() +
    theme(
      plot.title   = element_text(size = PLOT$title_size, face = "bold", hjust = 0.5,
                                  margin = margin(b = PLOT$title_legend_gap, unit = "pt")),
      plot.caption = element_text(size = PLOT$caption_size),
      strip.text   = element_text(size = PLOT$strip_size, face = "bold",
                                  margin = margin(t = PLOT$strip_margin_v,
                                                  b = PLOT$strip_margin_v, unit = "pt")),
      axis.title   = element_text(size = PLOT$axis_title_size),
      axis.text    = element_text(size = PLOT$axis_text_size),
      axis.text.x  = element_text(angle = 45, hjust = 1),
      legend.title = element_text(size = PLOT$legend_title_size),
      legend.text  = element_text(size = PLOT$legend_text_size),
      legend.position = "top",
      legend.margin = margin(t = PLOT$legend_margin[1], r = PLOT$legend_margin[2],
                             b = PLOT$legend_margin[3], l = PLOT$legend_margin[4],
                             unit = "pt"),
      legend.key.height = unit(PLOT$legend_key_height, "pt"),
      legend.key.width  = unit(PLOT$legend_key_width, "pt"),
      legend.box.spacing = unit(PLOT$legend_panel_gap, "pt"),
      legend.key.spacing.x = unit(PLOT$legend_item_spacing, "pt"))

  print(g)
  ggsave(file.path(OUT_DIR, paste0("permutation_", metric, ".png")),
         plot = g, width = PLOT$fig_width, height = PLOT$fig_height, dpi = 300)
}
message("ggplot2 figures (PNG, dpi = 300) written to: ", OUT_DIR)

# ===========================================================================
# How to read the three figures
# ---------------------------------------------------------------------------
# Layout: one panel per dataset; x = the four feature groups; y = the similarity
# metric (higher = more similar to baseline).
# Elements:
#   faint dots  : individual replicates (horizontal jitter only avoids overlap)
#   pointrange  : median (point) with Q1-Q3 (vertical bar); a short bar means a
#                 stable result
#   diamond     : neutral deterministic control
# Colours: blue = permute, red = block, green = neutral.
# Reading: within a panel, a lower median means a more decisive group. If blue
# and red sit at similar heights, the conclusion does not depend on the
# permutation granularity.
# The three figures differ only in the y metric (edge-set overlap, baseline
# retention, rank agreement); consistent group ordering across all three makes
# the conclusion robust.
#
# Objective reading of the current figures
#   - Jaccard and kept-fraction panels are compressed near the top with little
#     separation, confirming that edge-set decisions are robust to any single
#     group being perturbed.
#   - The IS Spearman panels separate the groups most clearly: dynamics and
#     TF_expr medians are lower, while TG_expr stays highest. Blue and red are
#     close, so the finding is not an artefact of permutation granularity.
#   - The neutral diamond is not systematically lower than the permute median.
#     This is expected: zeroing a group is a deterministic, monotone change,
#     whereas permutation adds random noise; together with the quantile cutoff
#     and rescue rule, the edge set can change less under neutral than under
#     permutation. Neutral should therefore be read as a deterministic
#     reference, not automatically as a stronger disruption.
# ===========================================================================


# ------------------------------------------------------------------------------
# 8. Final console summary
# ------------------------------------------------------------------------------
message("\n==== Per-dataset importance ranking (permute, ordered by IS_spearman) ====")
print(view, row.names = FALSE)
message("\nTotal elapsed time: ", format(Sys.time() - t_all))
# Total elapsed time: 45.34 min

save.image(file.path(OUT_DIR, "final.RData"))
