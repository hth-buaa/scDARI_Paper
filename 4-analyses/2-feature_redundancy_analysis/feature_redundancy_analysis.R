# ==============================================================================
# Terminal-feature redundancy and unique-information analysis
# ------------------------------------------------------------------------------
# PURPOSE
#   The terminal filter of scDARI (filter_GRN) combines nine per-edge features
#   into one score and applies a threshold to decide which TF -> TG edges are
#   retained. This script does not retrain any model. It asks a single, focused
#   question about those nine features:
#     "Are they redundant, so that one can be reconstructed from the others,
#      or does each feature carry information that the rest cannot provide?"
#
# INPUT
#   For each benchmark dataset, one qsave file holds, per cell type, a
#   `pred_summary` table with one row per candidate edge. The nine analysed
#   columns are the normalised rank features actually consumed by filter_GRN,
#   grouped by their biological source:
#     dynamics : FG.theta_p_norm.R, FG.Loss_norm.R   (pseudotime / fit dynamics)
#     iGRN     : FG.theta_i.R                        (inferred prior GRN)
#     TF_expr  : F.NZER.R, F.NZEA.R, F.EA.R         (TF expression summaries)
#     TG_expr  : G.NZER.R, G.NZEA.R, G.EA.R         (TG expression summaries)
#
# WHY ONE CORRELATION IS NOT ENOUGH
#   A marginal correlation mixes (a) the direct relationship between two
#   features with (b) indirect co-movement that is merely driven by a third
#   feature. Counting the indirect part as redundancy overstates how
#   interchangeable the features are. We therefore use several principled,
#   independently computed views that progress from superficial to controlled
#   and cross-check one another. If views with different blind spots converge,
#   the conclusion is trustworthy; if they disagree, we report the tension.
#
# ANALYSIS PIPELINE (five layers plus a PCA cross-check)
#   Layer 1 Marginal Spearman correlation ...... surface, monotone association
#   Layer 2 Partial correlation ................ direct association after
#                                                controlling every other feature
#   Layer 3 SMC, uniqueness and VIF ............ how well each feature can be
#                                                linearly reconstructed
#   Layer 4 Hierarchical clustering ............ do features cluster by source
#   Layer 5 Within-group vs between-group ...... one-number summary of the
#                                                redundancy / complementarity
#   Plus    PCA and effective dimensionality ... overall number of independent
#                                                directions in the feature space
#
# NOTATION
#   X is the n x p feature matrix (n = complete-case edges, p = 9), R its
#   correlation matrix, and I the identity. All six analyses are computed for
#   every cell type; each dataset here contains one cell type.
#
# MATHEMATICAL DEFINITIONS
#   (1) Spearman correlation. Replace each feature by its across-edge ranks
#       r_a, r_b, then compute the Pearson correlation of the ranks:
#         rho_ab = sum_i (r_ai - mean(r_a))(r_bi - mean(r_b)) /
#                  sqrt(sum_i (r_ai - mean(r_a))^2 sum_i (r_bi - mean(r_b))^2)
#       rho_ab in [-1, 1]. |rho| near 1 means strong monotone association;
#       0 means no monotone association. Ranks are used because the features
#       are themselves ranks with many ties and are non-Gaussian.
#   (2) Ridge shrinkage. Strong collinearity makes R nearly singular, so before
#       inversion apply
#         R_reg = (1 - lambda) R + lambda I,            lambda = RIDGE,
#       which gently inflates the diagonal toward one and guarantees a stable
#       inverse. P = R_reg^-1 is the precision matrix.
#   (3) Partial correlation. The direct association between a and b after
#       controlling all remaining features is
#         pcor_ab = -P_ab / sqrt(P_aa P_bb), with the diagonal set to one.
#       A large marginal correlation that collapses to near zero here signals
#       that the surface association was indirect rather than genuine overlap.
#   (4) Squared multiple correlation. The R^2 of regressing feature j on the
#       other eight features is obtained directly from the precision matrix:
#         SMC_j = 1 - 1 / P_jj in [0, 1].
#       SMC_j is the share of feature j's variance linearly explained by the
#       rest: high SMC means easily replaced, i.e. redundant.
#   (5) Uniqueness and VIF.
#         uniqueness_j = 1 - SMC_j = 1 / P_jj in [0, 1],
#         VIF_j        = P_jj = 1 / (1 - SMC_j).
#       uniqueness near 1 means irreplaceable; near 0 means redundant. VIF is
#       the standard collinearity diagnostic (VIF = 1 means no collinearity;
#       values well above one indicate the feature is linearly expressible).
#   (6) Clustering distance. Convert similarity to distance and apply average
#       linkage hierarchical clustering:
#         d_ab = 1 - rho_ab in [0, 2].
#   (7) Within-group and between-group strength. Set the diagonal to NA and
#       average absolute correlations over non-redundant pairs (a < b):
#         within  = mean over same-group pairs of |rho_ab|,
#         between = mean over different-group pairs of |rho_ab|.
#       The expected, informative pattern is within >> between.
#   (8) PCA on standardised features. With eigenvalues lambda_k = sdev_k^2,
#         variance_pct_k = lambda_k / sum_j lambda_j,
#         effective dimensionality ED = (sum_j lambda_j)^2 / sum_j lambda_j^2.
#       ED is the equivalent number of independent directions: ED near 1 means
#       all information lies on one axis (high redundancy); ED near p = 9 means
#       nine equally weighted, independent directions.
#
# OUTPUT
#   Per dataset and cell type, six CSV tables and six PNG figures (300 dpi),
#   plus two cross-dataset summary tables. Timing and progress are emitted as
#   messages. Effect sizes, not p-values, are reported: with millions of edges
#   even tiny correlations would be "significant", so significance testing is
#   uninformative here.
# ==============================================================================


## ---------------------------------------------------------------------------
## Step 0. User configuration: edit this section only.
## ---------------------------------------------------------------------------
# Four benchmark datasets; each name is substituted into QS_TEMPLATE below.
DATASETS <- c("hEPG", "hESC", "mDC", "mESC")

# Path on the analysis server. The directory name "5 Infer GRN" contains a space.
QS_TEMPLATE <- "/mnt/i/scDARI_Paper/3-benchmark/6-scDARI/%s/5 Infer GRN/interest_cell_type_pGRN.qs2"
OUT_DIR     <- "/mnt/i/scDARI_Paper/4-analyses/2-feature_redundancy_analysis"

CELL_TYPES <- NULL      # NULL = analyse every cell type in the qsave;
                        # otherwise a character vector of cell types to keep.
RIDGE <- 1e-04          # Ridge shrinkage lambda used before matrix inversion;
                        # smaller is closer to the raw matrix, larger is safer.


## ---------------------------------------------------------------------------
## Step 1. Load dependencies and define the feature / source-group mapping.
## ---------------------------------------------------------------------------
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

# Create the output folder; showWarnings = TRUE keeps the harmless "already
# exists" notice when the folder is present.
dir.create(OUT_DIR, recursive = TRUE, showWarnings = TRUE)

# Fixed column order of the nine terminal features; every matrix below uses it.
FEAT_NAMES <- c(
  "FG.theta_p_norm.R", "FG.Loss_norm.R", "FG.theta_i.R",
  "F.NZER.R", "F.NZEA.R", "F.EA.R",
  "G.NZER.R", "G.NZEA.R", "G.EA.R")

# Source group of each feature, used for clustering, colouring and the
# within/between contrast.
GROUP_OF_FEAT <- c(
  "FG.theta_p_norm.R" = "dynamics", "FG.Loss_norm.R" = "dynamics",
  "FG.theta_i.R" = "iGRN",
  "F.NZER.R" = "TF_expr", "F.NZEA.R" = "TF_expr", "F.EA.R" = "TF_expr",
  "G.NZER.R" = "TG_expr", "G.NZEA.R" = "TG_expr", "G.EA.R" = "TG_expr")
GROUP_ORDER <- c("iGRN", "dynamics", "TF_expr", "TG_expr")


## ---------------------------------------------------------------------------
## Step 2. Small utility functions: reshape a square matrix and draw a dendrogram.
## ---------------------------------------------------------------------------
# Reshape a square matrix into the long form expected by ggplot2: three columns
# Var1 (row), Var2 (column) and value.
melt_square <- function(M) {
  rn <- rownames(M); cn <- colnames(M)
  data.frame(
    Var1  = factor(rep(rn, each = length(cn)), levels = rn),
    Var2  = factor(rep(cn, times = length(rn)), levels = cn),
    value = as.vector(M), stringsAsFactors = FALSE)
}

# Convert an hclust result into a segment table plus a leaf table so the tree can
# be drawn with geom_segment. Each merge is rendered as an inverted-U (left
# vertical, top horizontal, right vertical).
hclust_to_segments <- function(hc) {
  n <- length(hc$order)
  lab <- if (is.null(hc$labels)) as.character(seq_len(n)) else hc$labels
  # Horizontal leaf positions: 1..n from left to right in hc$order.
  leaf_pos <- setNames(seq_len(n), lab[hc$order])
  # Node convention: 1..n are leaves; n+1..2n-1 are the internal merge nodes.
  nx <- numeric(2 * n - 1)   # horizontal coordinate of each node
  nh <- numeric(2 * n - 1)   # height of each node (leaves sit at zero)
  for (i in seq_len(n)) { nx[i] <- leaf_pos[[lab[i]]]; nh[i] <- 0 }

  seg_list <- list()
  for (j in seq_len(nrow(hc$merge))) {
    a <- hc$merge[j, 1]; b <- hc$merge[j, 2]
    # A negative merge entry -k points to leaf k; a positive entry k points to
    # the internal node created at merge k (node n + k).
    ia <- if (a < 0) -a else n + a
    ib <- if (b < 0) -b else n + b
    ic <- n + j
    nx[ic] <- (nx[ia] + nx[ib]) / 2     # internal node sits between its children
    nh[ic] <- hc$height[j]
    # One inverted-U: left rise, top bar, right descent.
    seg_list[[j]] <- data.frame(
      x    = c(nx[ia], nx[ia], nx[ib]),
      xend = c(nx[ia], nx[ib], nx[ib]),
      y    = c(nh[ia], hc$height[j], hc$height[j]),
      yend = c(hc$height[j], hc$height[j], nh[ib]))
  }
  segs <- data.table::rbindlist(seg_list)
  # Leaf table: position, label and source group (used to colour the labels).
  leaves <- data.frame(x = seq_len(n), label = lab[hc$order],
                       group = factor(GROUP_OF_FEAT[lab[hc$order]],
                                      levels = GROUP_ORDER),
                       stringsAsFactors = FALSE)
  list(segments = segs, leaves = leaves)
}


## ---------------------------------------------------------------------------
## Step 3. Outer loop over datasets; inner loop over cell types. For each cell
## type, compute the five layers and the PCA, then render the six figures.
## ---------------------------------------------------------------------------
# The layers are deliberately layered rather than reduced to a single number.
# Layer 1 shows surface association but cannot separate direct from indirect;
# Layer 2 removes every other feature's influence to expose the net relation;
# Layer 3 directly quantifies reconstructability; Layer 4 lets the features
# group themselves; Layer 5 summarises the evidence into two averages; the PCA
# cross-checks the overall number of independent directions. Agreement across
# these independent views is what makes the conclusion defensible.

t_all <- Sys.time()
# Collect per-cell-type results across datasets for the final summary tables.
collect_uniq <- list()
collect_wb   <- list()

# ---- Outer loop: process each dataset in turn. ----
for (ds in DATASETS) {
  t_ds <- Sys.time()
  qs_file <- sprintf(QS_TEMPLATE, ds)
  message("\n================ Dataset: ", ds, " ================")
  pGRN <- qs2::qs_read(qs_file)                 # qs2 is faster and more compact than RDS
  all_ct <- names(pGRN)
  use_ct <- if (is.null(CELL_TYPES)) all_ct else intersect(CELL_TYPES, all_ct)
  message("Cell types to analyse: ", paste(use_ct, collapse = ", "))

  # ---- Inner loop: run the five layers for each cell type. ----
  for (ct in use_ct) {
    t0 <- Sys.time()
    message("\n---------------- Cell type: ", ct, " ----------------")
    df <- as.data.frame(pGRN[[ct]][["pred_summary"]])
    miss <- setdiff(FEAT_NAMES, names(df))
    if (length(miss) > 0)
      stop("Dataset ", ds, " cell type ", ct, " missing columns: ",
           paste(miss, collapse = ", "))

    Xraw <- as.matrix(df[, FEAT_NAMES, drop = FALSE])
    # Inversion and PCA need complete observations; drop rows with any missing
    # value and report the count so the matrix stays interpretable.
    ok <- complete.cases(Xraw)
    X <- Xraw[ok, , drop = FALSE]
    n <- nrow(X)
    message("Complete observations: ", n, " (of ", nrow(Xraw), "; dropped ",
            nrow(Xraw) - n, " with missing values)")

    ## =====================================================================
    ## Layer 1. Marginal Spearman correlation matrix.
    ## =====================================================================
    # Each feature is converted to its across-edge ranks and the rank vectors
    # are correlated (see formula 1 in the header). R holds the surface
    # associations: large |R| means the two features look alike on the surface,
    # without yet separating direct from indirect co-movement.
    t1 <- Sys.time()
    R <- cor(X, method = "spearman")
    data.table::fwrite(as.data.frame(R),
      file.path(OUT_DIR, paste0(ds, "_", ct, "_1_marginal_correlation.csv")),
      row.names = TRUE)
    message("Layer 1 marginal correlation done in ", format(Sys.time() - t1))

    ## =====================================================================
    ## Layers 2 and 3. Ridge-invert the correlation matrix, then derive the
    ## partial correlation, SMC, uniqueness and VIF.
    ## =====================================================================
    # The inverse of the correlation matrix (the precision matrix) encodes the
    # relationships after other variables are accounted for. Under strong
    # collinearity R is nearly singular, so invert the ridge-shrunken matrix
    # R_reg from formula (2) instead of the raw matrix.
    t2 <- Sys.time()
    kappa0 <- kappa(R, exact = TRUE)          # condition number: larger = more collinear
    Rreg <- (1 - RIDGE) * R + RIDGE * diag(ncol(R))
    P <- solve(Rreg)                          # symmetric precision matrix

    # ---- Layer 2: partial correlation (formula 3). ----
    # Direct association after removing all indirect co-movement. If a pair is
    # strongly marginally correlated but its partial correlation is near zero,
    # the surface association was driven by the remaining features rather than
    # reflecting genuine shared information.
    pcor <- -P / sqrt(diag(P) %o% diag(P))
    diag(pcor) <- 1

    # ---- Layer 3: SMC, uniqueness and VIF (formulas 4-5). ----
    # SMC is the share of each feature linearly explained by the other eight.
    SMC <- 1 - 1 / diag(P)
    SMC[SMC < 0] <- 0                        # clamp tiny negative values from numeric error

    # Share that cannot be reconstructed: the unique information of the feature.
    uniqueness <- 1 - SMC

    # Standard collinearity diagnostic; VIF and SMC describe the same fact.
    VIF <- diag(P)

    uniq_df <- data.frame(
      dataset = ds, cell_type = ct,
      feature = FEAT_NAMES,
      group = GROUP_OF_FEAT[FEAT_NAMES],
      SMC_redundancy = SMC, uniqueness = uniqueness, VIF = VIF)
    data.table::fwrite(as.data.frame(pcor),
      file.path(OUT_DIR, paste0(ds, "_", ct, "_2_partial_correlation.csv")),
      row.names = TRUE)
    data.table::fwrite(uniq_df,
      file.path(OUT_DIR, paste0(ds, "_", ct, "_3_uniqueness.csv")),
      row.names = FALSE)
    message("Layers 2/3 partial correlation and uniqueness done (condition number=",
            round(kappa0, 1), ", ridge=", RIDGE, ") in ", format(Sys.time() - t2))

    ## =====================================================================
    ## Layer 4. Hierarchical clustering on distance d = 1 - correlation.
    ## =====================================================================
    # More correlated features are closer (formula 6). Average linkage merges
    # pairs bottom-up. If features from the same source join low on the tree and
    # different sources stay apart, the source grouping is supported by the
    # observed similarity structure rather than imposed by construction.
    t3 <- Sys.time()
    d <- as.dist(1 - R)
    hc <- hclust(d, method = "average")
    message("Layer 4 hierarchical clustering done in ", format(Sys.time() - t3))

    ## =====================================================================
    ## Layer 5. Within-group vs between-group mean absolute correlation.
    ## =====================================================================
    # Keep only the strength of association (absolute value), remove the
    # diagonal, then average same-group and different-group pairs separately
    # (formula 7). A high within value means information overlaps inside a
    # source; a low between value means different sources stay independent.
    t4 <- Sys.time()
    absR <- abs(R); diag(absR) <- NA
    gid <- as.integer(factor(GROUP_OF_FEAT[colnames(R)], levels = GROUP_ORDER))
    same_mat <- outer(gid, gid, "==")
    within_vals  <- absR[upper.tri(absR) & same_mat]
    between_vals <- absR[upper.tri(absR) & !same_mat]
    wb <- data.frame(
      dataset = ds, cell_type = ct,
      within_group_mean_abs_cor  = mean(within_vals, na.rm = TRUE),
      between_group_mean_abs_cor = mean(between_vals, na.rm = TRUE))
    data.table::fwrite(wb,
      file.path(OUT_DIR, paste0(ds, "_", ct, "_5_within_between.csv")),
      row.names = FALSE)
    message("Layer 5 within/between contrast done: within mean |r|=",
            round(wb$within_group_mean_abs_cor, 3),
            ", between mean |r|=", round(wb$between_group_mean_abs_cor, 3),
            ", in ", format(Sys.time() - t4))

    ## =====================================================================
    ## PCA cross-check. Effective dimensionality on standardised features.
    ## =====================================================================
    # Decompose the standardised matrix and express each component's share of
    # variance (formula 8). ED summarises how many independent directions the
    # nine features effectively span, which is more informative than PC1 alone.
    t5 <- Sys.time()
    pca <- prcomp(X, scale. = TRUE)
    ve <- pca$sdev^2
    ve_pct <- ve / sum(ve)
    eff_dim <- sum(ve)^2 / sum(ve^2)
    pca_df <- data.frame(PC = seq_along(ve), variance_pct = ve_pct,
                         cumulative = cumsum(ve_pct))
    data.table::fwrite(pca_df,
      file.path(OUT_DIR, paste0(ds, "_", ct, "_6_pca_variance.csv")),
      row.names = FALSE)
    message("PCA done: PC1 explains ", round(100 * ve_pct[1], 1),
            "%, first three PCs cumulatively ", round(100 * sum(ve_pct[1:3]), 1),
            "%, effective dimensionality ED=", round(eff_dim, 2),
            ", in ", format(Sys.time() - t5))

    # Retain this cell type's results for the cross-dataset summary tables.
    collect_uniq[[length(collect_uniq) + 1]] <- uniq_df
    collect_wb[[length(collect_wb) + 1]] <- wb

    # ===================================================================
    # Figures. All visual styling is set inline below; outputs are 300 dpi.
    # Each figure is the visual counterpart of the table with the same number.
    # ===================================================================

    # ---- Figure 1: marginal correlation heat map. ----
    # Purpose: show the surface association at a glance. Both axes list the
    # nine features and each tile is a pair; colour encodes direction and
    # strength (blue = negative, red = positive, white = near zero; deeper
    # colour = larger |r|), with the numeric value printed in the tile.
    # Reading: scan the distribution of deep-coloured tiles; the strongest
    # blocks are the most superficially redundant feature groups.
    mm1 <- melt_square(R)
    g1 <- ggplot(mm1, aes(x = Var2, y = Var1, fill = value)) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(aes(label = round(value, 2)), size = 1.1) +
      scale_fill_gradient2(
        low = "#2166ac", mid = "white", high = "#b2182b",
        midpoint = 0, limits = c(-1, 1), name = NULL
      ) +
      guides(fill = guide_colorbar(barwidth = 0.5, barheight = 3)) +
      scale_y_discrete(limits = rev) +
      labs(x = NULL, y = NULL,
           title = paste(ct, "marginal Spearman correlation")) +
      theme_bw() + theme(
        plot.title = element_text(size = 4.5, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 4.5),
        axis.text  = element_text(size = 4),
        legend.title = element_text(size = 4),
        legend.text  = element_text(size = 3.5, margin = margin(l = 0.05, unit = "cm")),
        legend.key.spacing.x = grid::unit(0.05, "cm"),
        legend.box.spacing = grid::unit(0.2, "cm"),
        legend.margin = margin(t = 0, r = 0, b = 0, l = -0.05, unit = "cm"),
        axis.text.x = element_text(angle = 30, hjust = 1)
      )
    print(g1)
    ggsave(file.path(OUT_DIR, paste0(ds, "_", ct, "_1_marginal_heat.png")),
           g1, width = 2.4, height = 2.0, dpi = 300)

    # ---- Figure 2: partial correlation heat map. ----
    # Same layout as Figure 1, but colour now encodes the direct association
    # after controlling every other feature. Reading: compare the same tile
    # across Figures 1 and 2. A tile that is deep in Figure 1 but near white
    # here was an indirect, not genuine, association.
    mm2 <- melt_square(pcor)
    g2 <- ggplot(mm2, aes(x = Var2, y = Var1, fill = value)) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(aes(label = round(value, 2)), size = 1.1) +
      scale_fill_gradient2(
        low = "#2166ac", mid = "white", high = "#b2182b",
        midpoint = 0, limits = c(-1, 1), name = NULL
      ) +
      guides(fill = guide_colorbar(barwidth = 0.5, barheight = 3)) +
      scale_y_discrete(limits = rev) +
      labs(x = NULL, y = NULL,
           title = paste(ct, "partial correlation")) +
      theme_bw() + theme(
        plot.title = element_text(size = 4.5, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 4.5),
        axis.text  = element_text(size = 4),
        legend.title = element_text(size = 4),
        legend.text  = element_text(size = 3.5, margin = margin(l = 0.05, unit = "cm")),
        legend.key.spacing.x = grid::unit(0.05, "cm"),
        legend.box.spacing = grid::unit(0.2, "cm"),
        legend.margin = margin(t = 0, r = 0, b = 0, l = -0.05, unit = "cm"),
        axis.text.x = element_text(angle = 30, hjust = 1)
      )
    print(g2)
    ggsave(file.path(OUT_DIR, paste0(ds, "_", ct, "_2_partial_heat.png")),
           g2, width = 2.4, height = 2.0, dpi = 300)

    # ---- Figure 3: uniqueness bar chart, coloured by source group. ----
    # Purpose: rank the nine features by how much information they alone
    # provide. The x axis lists features, the y axis is uniqueness in [0, 1],
    # bar height is the unique-information share and the label above each bar
    # gives the exact value; the legend maps colour to the source class.
    # Reading: a tall bar is hard to replace; a bar near zero is largely
    # redundant with the rest of its group.
    g3_data <- uniq_df
    g3_data[c("FG.theta_p_norm.R", "FG.Loss_norm.R"), "group"] = "Dynamics"
    g3_data[c("F.NZER.R", "F.NZEA.R", "F.EA.R"), "group"] = "TF expression"
    g3_data[c("G.NZER.R", "G.NZEA.R", "G.EA.R"), "group"] = "TG expression"
    g3_data$feature <- factor(g3_data$feature, levels = c("F.NZER.R", "F.NZEA.R", "F.EA.R", "G.NZER.R", "G.NZEA.R", "G.EA.R", "FG.theta_p_norm.R", "FG.Loss_norm.R", "FG.theta_i.R"))
    group_colors = c("#2f855a", "#2b6cb0", "#c53030", "#6b46c1")
    names(group_colors) = c("iGRN", "Dynamics", "TF expression", "TG expression")
    g3 <- ggplot(g3_data, aes(x = feature, y = uniqueness, fill = group)) +
      geom_col(width = 0.72, alpha = 0.85) +
      geom_text(aes(label = round(uniqueness, 2)), vjust = -0.4, size = 1.1) +
      scale_fill_manual(values = group_colors, name = "Feature class") +
      scale_y_continuous(limits = c(0, 1)) +
      labs(x = NULL, y = "Uniqueness",
           title = paste(ct, "unique information share")) +
      theme_bw() + theme(
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        legend.key.width  = grid::unit(2, "mm"),
        legend.key.height = grid::unit(2, "mm"),
        plot.title = element_text(size = 4.5, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 4.5),
        axis.text  = element_text(size = 4),
        legend.title = element_text(size = 4),
        legend.text  = element_text(size = 3.5,
                                    margin = margin(l = 0.05, unit = "cm")),
        legend.key.spacing.x = grid::unit(0.05, "cm"),
        legend.box.spacing = grid::unit(0.2, "cm"),
        legend.margin = margin(t = 0, r = 0, b = 0, l = -0.05, unit = "cm"),
        axis.text.x = element_text(angle = 30, hjust = 1)
      )
    print(g3)
    ggsave(file.path(OUT_DIR, paste0(ds, "_", ct, "_3_uniqueness.png")),
           g3, width = 2.4, height = 2.0, dpi = 300)

    # ---- Figure 4: hierarchical clustering dendrogram. ----
    # Purpose: inspect the natural grouping without looking at pairwise numbers.
    # The y axis is the clustering distance (1 - correlation; higher means less
    # alike); the bottom leaves are features and their label colour gives the
    # source group. Reading: features that join low on the tree are most alike;
    # check whether leaves of the same colour merge into one low cluster.
    hd <- hclust_to_segments(hc)
    levels(hd[["leaves"]][["group"]]) <- c("iGRN", "Dynamics", "TF expression", "TG expression")
    g4 <- ggplot() +
      geom_segment(data = hd$segments,
                   aes(x = x, y = y, xend = xend, yend = yend),
                   color = "black", linewidth = 0.4) +
      # Leaf feature names, drawn vertically below the plotting area.
      geom_text(data = hd$leaves,
                aes(x = x, y = -0.05, label = label, color = group),
                angle = 90, hjust = 1, vjust = 0.4,
                size = 1.5, show.legend = FALSE) +
      # Transparent point layer (invisible on the plot) solely to expose a
      # solid-point colour legend.
      geom_point(data = hd$leaves, aes(x = x, y = 0, color = group),
                 shape = 16, alpha = 0) +
      scale_color_manual(values = group_colors, name = "Feature class") +
      guides(color = guide_legend(override.aes = list(alpha = 1, shape = 16))) +
      scale_y_continuous(
        limits = c(-0.75, 2), expand = c(0, 0),
        breaks = function(x) { p <- pretty(x); p[p >= 0] }) +
      coord_cartesian(ylim = c(-0.75, 1.25), clip = "off") +
      labs(x = NULL, y = "Distance",
           title = paste(ct, "hierarchical clustering")) +
      theme_bw() + theme(
        panel.border = element_rect(color = "gray80", fill = NA),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        plot.title = element_text(size = 4.5, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 4.5),
        axis.text.y  = element_text(size = 4, color = "black"),
        axis.ticks.y = element_line(color = "gray80"),
        axis.text.x  = element_blank(),
        axis.ticks.x = element_blank(),
        legend.key.size = grid::unit(0.5, "lines"),
        legend.key.spacing.y = grid::unit(0, "pt"),
        legend.title = element_text(size = 4,
                                    margin = margin(l = 1, b = 3, unit = "pt")),
        legend.text  = element_text(size = 3.5,
                                    margin = margin(l = 0, unit = "pt")),
        legend.key.spacing.x = grid::unit(0, "pt"),
        legend.box.spacing = grid::unit(0.2, "cm"),
        legend.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "cm")
      )
    print(g4)
    ggsave(file.path(OUT_DIR, paste0(ds, "_", ct, "_4_hclust.png")),
           g4, width = 2.4, height = 2.0, dpi = 300)

    # ---- Figure 5: within-group vs between-group bar comparison. ----
    # Purpose: present the central redundancy/complementarity evidence as two
    # bars. The x axis gives the two contrasts and the y axis is the mean
    # absolute correlation. Reading: a within bar clearly above the between
    # bar is the one-glance signature of within-group redundancy and
    # between-group independence.
    wb_long <- data.frame(
      contrast = factor(c("within group", "between group"),
                        levels = c("within group", "between group")),
      value = c(wb$within_group_mean_abs_cor,
                wb$between_group_mean_abs_cor))
    levels(wb_long$contrast) <- c("within group" = "Within group", "between group" = "Between group")[levels(wb_long$contrast)]
    g5 <- ggplot(wb_long, aes(x = contrast, y = value, fill = contrast)) +
      geom_col(width = 0.72, alpha = 0.85) +
      geom_text(aes(label = round(value, 3)),
                vjust = -0.4, size = 1.1) +
      scale_fill_manual(values = c("Within group" = "#c53030",
                                   "Between group" = "#2b6cb0"),
                        name = NULL) +
      scale_y_continuous(limits = c(0, 1)) +
      labs(x = NULL, y = "Mean absolute correlation",
           title = paste(ct, "within-group vs between-group")) +
      theme_bw() + theme(
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        plot.title = element_text(size = 4.5, face = "bold", hjust = 0.5),
        axis.text.x = element_text(size = 4, angle = 30, hjust = 1),
        axis.text.y = element_text(size = 4),
        axis.title.x = element_text(size = 4),
        axis.title.y = element_text(size = 4.5),
        legend.key.size = grid::unit(0.5, "lines"),
        legend.key.spacing.y = grid::unit(3, "pt"),
        legend.title = element_text(size = 4,
                                    margin = margin(l = 1, b = 3, unit = "pt")),
        legend.text  = element_text(size = 3.5,
                                    margin = margin(l = 0, unit = "pt")),
        legend.key.spacing.x = grid::unit(0, "pt"),
        legend.box.spacing = grid::unit(0.2, "cm"),
        legend.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "cm")
      )
    print(g5)
    ggsave(file.path(OUT_DIR, paste0(ds, "_", ct, "_5_within_between.png")),
           g5, width = 2.4 * 0.7, height = 2.0, dpi = 300)

    # ---- Figure 6: PCA scree plot. ----
    # Purpose: show how quickly the independent directions saturate. The x
    # axis is the principal component, the y axis is variance explained; grey
    # bars give each component's own share and the red line with points gives
    # the cumulative share. Reading: a cumulative line that rises to near 100%
    # after only a few components means the information is concentrated on few
    # directions; a slow rise means more independent information is retained.
    g6 <- ggplot(pca_df) +
      geom_col(aes(x = PC, y = variance_pct),
               fill = "#718096", width = 0.72, alpha = 0.85) +
      geom_line(aes(x = PC, y = cumulative), color = "#c53030",
                linetype = "solid", linewidth = 0.6) +
      geom_point(aes(x = PC, y = cumulative),
                 shape = 16, size = 1.5, color = "#c53030") +
      # Per-bar labels just above each bar, horizontally centred.
      geom_text(aes(x = PC, y = variance_pct,
                    label = scales::percent(variance_pct, accuracy = 1)),
                vjust = -0.4, hjust = 0.5, size = 1.2) +
      # Cumulative labels; PC1 is omitted, the rest sit right-below each point.
      geom_text(data = pca_df[pca_df$PC != 1, ],
                aes(x = PC, y = cumulative,
                    label = scales::percent(cumulative, accuracy = 1)),
                hjust = -0.3, vjust = 1.4, size = 1.2) +
      # Extra space on the right for the final point label.
      scale_x_continuous(breaks = seq_len(nrow(pca_df)),
                         expand = expansion(add = c(0.5, 0.8))) +
      scale_y_continuous(limits = c(0, 1.06), expand = c(0, 0),
                         labels = scales::percent_format()) +
      labs(x = "Principal component", y = "Variance explained",
           title = paste(ct, "PCA scree"),
           subtitle = "bar = per PC, line = cumulative") +
      theme_bw() + theme(
        panel.border = element_rect(color = "black", fill = NA),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        plot.title = element_text(size = 4.5, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 3.5),
        axis.title = element_text(size = 4.5),
        axis.text.x = element_text(size = 4),
        axis.text.y = element_text(size = 4, color = "black"),
        axis.ticks.y = element_line(color = "black")
      )
    print(g6)
    ggsave(file.path(OUT_DIR, paste0(ds, "_", ct, "_6_pca_scree.png")),
           g6, width = 2.4, height = 2.0, dpi = 300)

    message("Cell type ", ct, " fully completed in ", format(Sys.time() - t0))
  }   # end of inner cell-type loop
  message("Dataset ", ds, " completed in ", format(Sys.time() - t_ds))
}     # end of outer dataset loop

# Recorded run log from the four-dataset execution (kept for reproducibility).
# ================ Dataset: hEPG ================
# Cell types to analyse: hEPG
# ---------------- Cell type: hEPG ----------------
# Complete observations: 2021407 (of 2021407; dropped 0)
# Layer 1 marginal correlation done in 11.81007 secs
# Layers 2/3 partial correlation and uniqueness done (condition number=612.2,
#   ridge=1e-04) in 0.06948209 secs
# Layer 4 hierarchical clustering done in 0.0004808903 secs
# Layer 5 within/between contrast done: within mean |r|=0.729, between mean
#   |r|=0.14, in 0.01381326 secs
# PCA done: PC1 explains 35.7%, first three PCs cumulatively 77.1%, effective
#   dimensionality ED=4.06, in 5.774438 secs
# Cell type hEPG fully completed in 24.84607 secs
# Dataset hEPG completed in 55.5877 secs
#
# ================ Dataset: hESC ================
# Cell types to analyse: hESC
# ---------------- Cell type: hESC ----------------
# Complete observations: 4162986 (of 4162986; dropped 0)
# Layer 1 marginal correlation done in 30.35533 secs
# Layers 2/3 partial correlation and uniqueness done (condition number=644.2,
#   ridge=1e-04) in 0.02371144 secs
# Layer 4 hierarchical clustering done in 0.0005178452 secs
# Layer 5 within/between contrast done: within mean |r|=0.774, between mean
#   |r|=0.166, in 0.01119826 secs
# PCA done: PC1 explains 38.1%, first three PCs cumulatively 80.8%, effective
#   dimensionality ED=3.72, in 10.28138 secs
# Cell type hESC fully completed in 48.94959 secs
# Dataset hESC completed in 1.652673 mins
#
# ================ Dataset: mDC ================
# Cell types to analyse: mDC
# ---------------- Cell type: mDC ----------------
# Complete observations: 963818 (of 963818; dropped 0)
# Layer 1 marginal correlation done in 4.689234 secs
# Layers 2/3 partial correlation and uniqueness done (condition number=200.1,
#   ridge=1e-04) in 0.02399421 secs
# Layer 4 hierarchical clustering done in 0.0006790161 secs
# Layer 5 within/between contrast done: within mean |r|=0.633, between mean
#   |r|=0.145, in 0.01107836 secs
# PCA done: PC1 explains 34.2%, first three PCs cumulatively 75.3%, effective
#   dimensionality ED=4.36, in 2.712604 secs
# Cell type mDC fully completed in 14.62077 secs
# Dataset mDC completed in 22.56527 secs
#
# ================ Dataset: mESC ================
# Cell types to analyse: mESC
# ---------------- Cell type: mESC ----------------
# Complete observations: 2349546 (of 2349546; dropped 0)
# Layer 1 marginal correlation done in 15.07218 secs
# Layers 2/3 partial correlation and uniqueness done (condition number=695.1,
#   ridge=1e-04) in 0.01989913 secs
# Layer 4 hierarchical clustering done in 0.0002515316 secs
# Layer 5 within/between contrast done: within mean |r|=0.757, between mean
#   |r|=0.058, in 0.008837223 secs
# PCA done: PC1 explains 31.9%, first three PCs cumulatively 74.1%, effective
#   dimensionality ED=4.32, in 5.503658 secs
# Cell type mESC fully completed in 27.77994 secs
# Dataset mESC completed in 46.21111 secs


## ---------------------------------------------------------------------------
## Step 4. Cross-dataset summary: combine the per-cell-type results into two
## tables so the stability of the conclusion can be checked directly.
## ---------------------------------------------------------------------------
uniq_all <- data.table::rbindlist(collect_uniq)
wb_all   <- data.table::rbindlist(collect_wb)
data.table::fwrite(uniq_all, file.path(OUT_DIR, "uniqueness_all.csv"), row.names = FALSE)
data.table::fwrite(wb_all,   file.path(OUT_DIR, "within_between_all.csv"), row.names = FALSE)
message("Wrote cross-dataset summaries: uniqueness_all.csv (", nrow(uniq_all),
        " rows) ", "and within_between_all.csv (", nrow(wb_all), " rows)")
# Wrote cross-dataset summaries: uniqueness_all.csv (36 rows) and
# within_between_all.csv (4 rows)


## ---------------------------------------------------------------------------
## Step 5. How to read the key tables and figures (a non-specialist guide).
## ---------------------------------------------------------------------------

print(wb_all)
#    dataset cell_type within_group_mean_abs_cor between_group_mean_abs_cor
#     <char>    <char>                     <num>                      <num>
# 1:    hEPG      hEPG                 0.7292843                 0.14023339
# 2:    hESC      hESC                 0.7735080                 0.16615803
# 3:     mDC       mDC                 0.6326797                 0.14513604
# 4:    mESC      mESC                 0.7572835                 0.05830833

# Reading the uniqueness table (*_3_uniqueness.csv; the core table of the
# analysis). One row describes one feature:
#   dataset / cell_type: where the feature comes from.
#   feature: one of the nine terminal features.
#   group: its source group (iGRN / dynamics / TF_expr / TG_expr).
#   SMC_redundancy in [0,1]: the share of this feature's variance that the
#     other eight can linearly reconstruct. Larger means more replaceable and
#     more redundant; smaller means more independent.
#   uniqueness in [0,1] = 1 - SMC: the share that the other features cannot
#     provide. Near one means irreplaceable; near zero means redundant.
#   VIF = 1 / (1 - SMC): the standard collinearity diagnostic. VIF = 1 means
#     no collinearity; larger values indicate the feature is linearly
#     expressible by the others, stating the same fact as SMC.
# How to draw a conclusion from it:
#   Sort by uniqueness; features at the top are irreplaceable contributors,
#   while those near zero largely duplicate others. Combined with group, a
#   pattern of low uniqueness within a group and staggered values across
#   groups is the signature of within-group redundancy and between-group
#   complementarity.

print(uniq_all)
#     dataset cell_type           feature    group SMC_redundancy  uniqueness        VIF
#      <char>    <char>            <char>   <char>          <num>       <num>      <num>
#  1:    hEPG      hEPG FG.theta_p_norm.R dynamics     0.02020241 0.979797589   1.020619
#  2:    hEPG      hEPG    FG.Loss_norm.R dynamics     0.12036347 0.879636529   1.136833
#  3:    hEPG      hEPG      FG.theta_i.R     iGRN     0.47763801 0.522361988   1.914381
#  4:    hEPG      hEPG          F.NZER.R  TF_expr     0.98111644 0.018883564  52.956106
#  5:    hEPG      hEPG          F.NZEA.R  TF_expr     0.95207939 0.047920612  20.867847
#  6:    hEPG      hEPG            F.EA.R  TF_expr     0.99121666 0.008783336 113.851962
#  7:    hEPG      hEPG          G.NZER.R  TG_expr     0.95592740 0.044072602  22.689834
#  8:    hEPG      hEPG          G.NZEA.R  TG_expr     0.92251886 0.077481138  12.906367
#  9:    hEPG      hEPG            G.EA.R  TG_expr     0.98061234 0.019387661  51.579198
# 10:    hESC      hESC FG.theta_p_norm.R dynamics     0.02228884 0.977711162   1.022797
# 11:    hESC      hESC    FG.Loss_norm.R dynamics     0.23608073 0.763919275   1.309039
# 12:    hESC      hESC      FG.theta_i.R     iGRN     0.47399673 0.526003273   1.901129
# 13:    hESC      hESC          F.NZER.R  TF_expr     0.98162758 0.018372421  54.429408
# 14:    hESC      hESC          F.NZEA.R  TF_expr     0.94734206 0.052657938  18.990489
# 15:    hESC      hESC            F.EA.R  TF_expr     0.99131636 0.008683637 115.159123
# 16:    hESC      hESC          G.NZER.R  TG_expr     0.97425147 0.025748526  38.837174
# 17:    hESC      hESC          G.NZEA.R  TG_expr     0.95748514 0.042514856  23.521189
# 18:    hESC      hESC            G.EA.R  TG_expr     0.98989002 0.010109980  98.912163
# 19:     mDC       mDC FG.theta_p_norm.R dynamics     0.12341327 0.876586726   1.140788
# 20:     mDC       mDC    FG.Loss_norm.R dynamics     0.24998855 0.750011454   1.333313
# 21:     mDC       mDC      FG.theta_i.R     iGRN     0.54372720 0.456272800   2.191671
# 22:     mDC       mDC          F.NZER.R  TF_expr     0.93070631 0.069293694  14.431328
# 23:     mDC       mDC          F.NZEA.R  TF_expr     0.92092487 0.079075131  12.6462009
# 24:     mDC       mDC            F.EA.R  TF_expr     0.97104729 0.028952710  34.539081
# 25:     mDC       mDC          G.NZER.R  TG_expr     0.94322117 0.056778832  17.612198
# 26:     mDC       mDC          G.NZEA.R  TG_expr     0.91707787 0.082922126  12.059508
# 27:     mDC       mDC            G.EA.R  TG_expr     0.97327257 0.026727429  37.414747
# 28:    mESC      mESC FG.theta_p_norm.R dynamics     0.03309627 0.966903730   1.034229
# 29:    mESC      mESC    FG.Loss_norm.R dynamics     0.10286360 0.897136403   1.114658
# 30:    mESC      mESC      FG.theta_i.R     iGRN     0.07216018 0.927839822   1.077772
# 31:    mESC      mESC          F.NZER.R  TF_expr     0.80134157 0.198658425   5.033766
# 32:    mESC      mESC          F.NZEA.R  TF_expr     0.98667464 0.013325361  75.044872
# 33:    mESC      mESC            F.EA.R  TF_expr     0.98954423 0.010455767  95.641001
# 34:    mESC      mESC          G.NZER.R  TG_expr     0.78140541 0.218594587   4.574679
# 35:    mESC      mESC          G.NZEA.R  TG_expr     0.99073383 0.009266165 107.919507
# 36:    mESC      mESC            G.EA.R  TG_expr     0.99222238 0.007777620 128.574038

# The other tables, in brief:
#   *_1_marginal_correlation.csv (R): rows and columns are the nine features
#     and each cell holds Spearman rho in [-1,1]. The deepest-coloured cells
#     mark the most superficially similar pairs.
#   *_2_partial_correlation.csv (pcor): same layout, but the net association
#     after controlling the rest. A cell that is deep in R but pale here marks
#     an indirect, not genuine, association.
#   *_5_within_between.csv (merged into within_between_all.csv): the two key
#     numbers within_group_mean_abs_cor and between_group_mean_abs_cor.
#     "within high, between low" is the concise, paper-ready evidence.
#   *_6_pca_variance.csv: PC is the component index, variance_pct its own
#     share and cumulative the running total. A cumulative value near one
#     after only a few PCs indicates a low effective dimensionality; ED gives
#     the equivalent number of independent directions (1 = all redundant,
#     9 = all independent).


## ---------------------------------------------------------------------------
## Step 6. Console summary: print uniqueness and the within/between contrast
## for every cell type so the results can be checked quickly.
## ---------------------------------------------------------------------------
message("\n==== Uniqueness and within/between summary by dataset and cell type ====")
for (i in seq_len(nrow(wb_all))) {
  r <- wb_all[i, ]
  cat("\n[", r$dataset, "/", r$cell_type, "] within mean |r|=",
      round(r$within_group_mean_abs_cor, 3),
      " between mean |r|=", round(r$between_group_mean_abs_cor, 3), "\n")
  print(uniq_all[uniq_all$dataset == r$dataset &
                   uniq_all$cell_type == r$cell_type,
                 c("feature","group","SMC_redundancy","uniqueness","VIF")])
}
# [ hEPG / hEPG ] within mean |r|= 0.729  between mean |r|= 0.14
#              feature    group SMC_redundancy  uniqueness        VIF
#               <char>   <char>          <num>       <num>      <num>
# 1: FG.theta_p_norm.R dynamics     0.02020241 0.979797589   1.020619
# 2:    FG.Loss_norm.R dynamics     0.12036347 0.879636529   1.136833
# 3:      FG.theta_i.R     iGRN     0.47763801 0.522361988   1.914381
# 4:          F.NZER.R  TF_expr     0.98111644 0.018883564  52.956106
# 5:          F.NZEA.R  TF_expr     0.95207939 0.047920612  20.867847
# 6:            F.EA.R  TF_expr     0.99121666 0.008783336 113.851962
# 7:          G.NZER.R  TG_expr     0.95592740 0.044072602  22.689834
# 8:          G.NZEA.R  TG_expr     0.92251886 0.077481138  12.906367
# 9:            G.EA.R  TG_expr     0.98061234 0.019387661  51.579198
#
# [ hESC / hESC ] within mean |r|= 0.774  between mean |r|= 0.166
#              feature    group SMC_redundancy  uniqueness        VIF
#               <char>   <char>          <num>       <num>      <num>
# 1: FG.theta_p_norm.R dynamics     0.02228884 0.977711162   1.022797
# 2:    FG.Loss_norm.R dynamics     0.23608073 0.763919275   1.309039
# 3:      FG.theta_i.R     iGRN     0.47399673 0.526003273   1.901129
# 4:          F.NZER.R  TF_expr     0.98162758 0.018372421  54.429408
# 5:          F.NZEA.R  TF_expr     0.94734206 0.052657938  18.990489
# 6:            F.EA.R  TF_expr     0.99131636 0.008683637 115.159123
# 7:          G.NZER.R  TG_expr     0.97425147 0.025748526  38.837174
# 8:          G.NZEA.R  TG_expr     0.95748514 0.042514856  23.521189
# 9:            G.EA.R  TG_expr     0.98989002 0.010109980  98.912163
#
# [ mDC / mDC ] within mean |r|= 0.633  between mean |r|= 0.145
#              feature    group SMC_redundancy uniqueness       VIF
#               <char>   <char>          <num>      <num>     <num>
# 1: FG.theta_p_norm.R dynamics      0.1234133 0.87658673  1.140788
# 2:    FG.Loss_norm.R dynamics      0.2499885 0.75001145  1.333313
# 3:      FG.theta_i.R     iGRN      0.5437272 0.45627280  2.191671
# 4:          F.NZER.R  TF_expr      0.9307063 0.06929369 14.431328
# 5:          F.NZEA.R  TF_expr      0.9209249 0.07907513 12.646201
# 6:            F.EA.R  TF_expr      0.9710473 0.02895271 34.539081
# 7:          G.NZER.R  TG_expr      0.9432212 0.05677883 17.612198
# 8:          G.NZEA.R  TG_expr      0.9170779 0.08292213 12.059508
# 9:            G.EA.R  TG_expr      0.9732725 0.02672743 37.414747
#
# [ mESC / mESC ] within mean |r|= 0.757  between mean |r|= 0.058
#              feature    group SMC_redundancy  uniqueness        VIF
#               <char>   <char>          <num>       <num>      <num>
# 1: FG.theta_p_norm.R dynamics     0.03309627 0.966903730   1.034229
# 2:    FG.Loss_norm.R dynamics     0.10286360 0.897136403   1.114658
# 3:      FG.theta_i.R     iGRN     0.07216018 0.927839822   1.077772
# 4:          F.NZER.R  TF_expr     0.80134157 0.198658425   5.033766
# 5:          F.NZEA.R  TF_expr     0.98667464 0.013325361  75.044872
# 6:            F.EA.R  TF_expr     0.98954423 0.010455767  95.641001
# 7:          G.NZER.R  TG_expr     0.78140541 0.218594587   4.574679
# 8:          G.NZEA.R  TG_expr     0.99073383 0.009266165 107.919507
# 9:            G.EA.R  TG_expr     0.99222238 0.007777620 128.574038

message("\nTotal elapsed: ", format(Sys.time() - t_all))
# Total elapsed: 3.152102 mins

message("All results written to: ", OUT_DIR)
# All results written to:
# /mnt/i/scDARI_Paper/4-analyses/2-feature_redundancy_analysis


# ==============================================================================
# Honest limitations and possible refinements.
# ------------------------------------------------------------------------------
# 1) (Most important) Statistical redundancy is not decision redundancy.
#    This script measures whether the feature vectors are statistically
#    dependent, whereas the terminal decision is a weighted sum followed by a
#    threshold. Two statistically correlated features need not be redundant
#    for the final edge set if one has a small weight or if its role is
#    compensated at decision time. The most direct refinement is to move the
#    question to the decision layer with joint versus single permutation: if
#    permuting A and B together is no more disruptive than permuting either
#    alone, they are decision-replaceable; if the joint perturbation is
#    clearly more damaging, they are genuinely complementary. This connects
#    naturally to the permutation framework and could use Shapley-style
#    allocation for a fair split of contributions.
#
# 2) Partial correlation, SMC and VIF are linear (Gaussian) summaries.
#    Spearman ranks accommodate monotone non-linearity, but matrix inversion
#    still characterises conditional dependence in a linear way and cannot
#    capture non-monotone relationships. A graphical lasso with sparse L1
#    regularisation, or a non-parametric conditional-independence test, would
#    be more general if such relationships become a concern.
#
# 3) Thresholding creates zero inflation that can inflate correlation.
#    The nine features are set to zero below a cut, so many edges are jointly
#    zero across features; this shared zero structure reflects the threshold
#    rather than genuine overlap and can push correlations upward. Recomputing
#    on the positive-value subset, or reporting the pairwise joint-zero rate,
#    would separate the thresholding effect from real dependence.
#
# 4) The ridge parameter RIDGE is a fixed empirical value.
#    Data-driven covariance shrinkage, or an adaptive choice based on the
#    condition number, would be more principled than the fixed 1e-4, although
#    the current value is stable across the four datasets (condition numbers
#    of roughly 200-700).
#
# 5) Effect sizes are reported rather than p-values, by design.
#    With millions of edges, even a negligible correlation is "significant",
#    so p-values carry no information. Bootstrap stability for the clusters
#    and eigenvalues could be added if the single-run estimates need to be
#    treated more cautiously.
# ==============================================================================


# ==============================================================================
# Some conclusion.
#   A high within-group mean |r| together with a low between-group mean |r|,
#   and partial correlations that shrink relative to the marginal values,
#   indicate that features within a source group overlap (redundancy) while
#   different source groups stay relatively independent and each supplies a
#   distinct angle: quantitative evidence for complementary multi-source
#   information.
#   A feature with uniqueness near one is irreplaceable; near zero it is
#   redundant. An effective dimensionality around four rather than one or
#   nine indicates that the nine features span roughly four independent
#   directions, close to the number of source groups, rather than being
#   either fully redundant or fully independent.
# ==============================================================================
