##################################################
#                                                #
#       Run SILGGM on benchmarking dataset       #
#                                                #
##################################################

# SILGGM benchmark, fast R port of method D-S_NW_SL.

# Statistical core (Gaussian graphical model, GGM):
#   1. Fit a nodewise scaled Lasso for every gene (regress each gene on all others).
#   2. Turn the nodewise coefficients into a sparse precision-matrix estimate.
#   3. De-sparsify (de-bias) that estimate to obtain a z-score for every gene pair.
#   4. Apply global FDR control to select edges, then orient TF -> target pairs.
# Two genes are linked when they stay correlated after conditioning on all other
# genes, i.e. when the corresponding precision-matrix entry is nonzero.

# Why the R package SILGGM port was slow, and how this version accelerates it:
#   - coordinate descent is compiled through Rcpp (a pure-R active-set fallback
#     is kept for systems where compilation fails);
#   - each variable returns only its nonzero coefficients, not a length-p vector;
#   - nodewise coefficients and the precision matrix are stored as sparse matrices;
#   - de-sparsification factors through the n x p expression matrix (rank n),
#     replacing dense p x p (p^3) products by n-wide products;
#   - Omega / partial correlation / z / p-values are evaluated in row blocks, so no
#     dense p x p result matrix is ever held;
#   - edges are extracted block by block without a dense p x p adjacency matrix.
# The D-S_NW_SL math and results are preserved; only storage and evaluation order change.

# Flow: load expression and the TF list -> clean / normalize / transpose / scale
# -> per-variable scaled Lasso (parallel) -> sparse precision -> blockwise
# de-sparsified z and FDR threshold -> upper-triangle edges -> TF orientation.

# Test mode toggle (TRUE = reduced scale for quick debugging)
# test = TRUE
test = FALSE

# Benchmark correlation method identifier
method = "SILGGM"
message("[Benchmark] Method is ", method, ".")

# Root working directory path
od = "/mnt/i/scDARI_Paper/"
setwd(od)
dir.create(paste0(od, "3-benchmark/4-", method), showWarnings = TRUE)


##### 1. Package Installation & Version Check #####
# if (!requireNamespace("SILGGM", quietly = TRUE)) {
#   install.packages("SILGGM")
# }
# library(SILGGM)
# message("The version of package [SILGGM] is ", packageVersion("SILGGM"), ".")
# The version of package [SILGGM] is 1.0.0.

packages = c("data.table", "parallel", "MASS", "Matrix", "Rcpp")
for (pac in packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    install.packages(pac, dependencies = TRUE)
  }
  message("The version of package [", pac, "] is ", packageVersion(pac), ".")
  library(pac, character.only = TRUE)
}
# The version of package [data.table] is 1.18.6.1.
# The version of package [parallel] is 4.4.1.
# The version of package [MASS] is 7.3.66.
# The version of package [Matrix] is 1.7.6.
# The version of package [Rcpp] is 1.1.0.


##### 2. Benchmark Configuration #####
# Datasets to process (a smaller subset in test mode); demo must stay first,
# because its two-run reproducibility check sets the run count for later sets.
if (test) {
  datasets = c("demo", "hEPG")
} else {
  datasets = c("demo", "hEPG", "hESC", "mDC", "mESC")
}
message("[Benchmark - ", method, "] Datasets include: ", paste(datasets, collapse = ", "), ".")

# Number of repeated runs per dataset (reduced in test mode)
repeated_times = if (test) 2 else 10
message("[Benchmark - ", method, "] Repeated time for each dataset is: ", repeated_times, ".\n")

# Number of cores for the per-variable scaled Lasso (variables are independent).
if (Sys.info()["sysname"] == "Linux") {
  mc.cores = max(1, parallel::detectCores(logical = FALSE) - 1)
} else {
  mc.cores = 1
}


##### 3. Scaled Lasso solvers and blockwise D-S_NW_SL implementation #####
# The per-variable scaled Lasso is the compute hotspot. Two solvers implement the
# same math and return the same sparse result:
#   j     : 1-based indices of the nonzero (standardized) coefficients;
#   x     : the corresponding coefficient values;
#   sigma : fitted noise scale.
# solve_variable_cpp is the compiled Rcpp coordinate descent (preferred);
# solve_variable_R is a pure-R active-set fallback used if compilation fails.

# C++ header includes. Comments are intentionally kept outside the C++ source.
cpp_includes = '
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
using namespace Rcpp;
'

# C++ solver source. It runs coordinate descent directly on the global p x p Gram
# matrix (coordinate i is skipped), alternating Lasso updates with sigma updates,
# and returns only the nonzero coefficients.
cpp_code = '
List solve_variable_cpp(
    int i,
    NumericMatrix G,
    NumericVector pred_scale,
    NumericVector yty,
    double rcpp_lambda,
    int n,
    int p,
    double tol,
    int iter_min
) {
  int rr = i - 1;
  double sigma = 1.0;
  NumericVector beta(p, 0.0);
  NumericVector beta_prev(p, 0.0);
  NumericVector gc(p, 0.0);
  int iter = 0;

  while (true) {
    double reg = sigma * rcpp_lambda;
    std::fill(beta.begin(), beta.end(), 0.0);
    std::fill(gc.begin(), gc.end(), 0.0);
    double dbm = 0.0;

    while (true) {
      dbm = 0.0;
      for (int j = 0; j < p; ++j) {
        if (j == rr) continue;
        double yx_j = G(rr, j) * pred_scale[j];
        double z = (yx_j - gc[j]) / (double)n + beta[j];
        double beta_tmp = std::max(0.0, z - reg) -
                          std::max(0.0, -z - reg);
        double d = beta_tmp - beta[j];

        if (std::abs(d) > 0.0) {
          beta[j] = beta_tmp;
          double col_factor = pred_scale[j] * d;
          for (int k = 0; k < p; ++k) {
            gc[k] += G(k, j) * pred_scale[k] * col_factor;
          }
          double ad = std::abs(d);
          if (ad > dbm) dbm = ad;
        }
      }
      if (dbm < tol) break;
    }

    double diff_beta = 0.0;
    for (int j = 0; j < p; ++j) {
      double ad = std::abs(beta[j] - beta_prev[j]);
      if (ad > diff_beta) diff_beta = ad;
    }

    double cross_yx = 0.0;
    double beta_gc = 0.0;
    for (int j = 0; j < p; ++j) {
      cross_yx += beta[j] * G(rr, j) * pred_scale[j];
      beta_gc += beta[j] * gc[j];
    }

    double sse = yty[rr] - 2.0 * cross_yx + beta_gc;
    if (sse < 0.0) sse = 0.0;
    double sigma_tmp = std::sqrt(sse / (double)n);
    double diff_sigma = std::abs(sigma_tmp - sigma);
    sigma = sigma_tmp;
    beta_prev = clone(beta);
    ++iter;

    if (!((diff_sigma >= tol || diff_beta >= tol) && iter < iter_min)) break;
  }

  IntegerVector selected_j(0);
  NumericVector selected_x(0);
  for (int j = 0; j < p; ++j) {
    if (beta[j] != 0.0) {
      selected_j.push_back(j + 1);
      selected_x.push_back(beta[j]);
    }
  }

  return List::create(
    Named("j") = selected_j,
    Named("x") = selected_x,
    Named("sigma") = sigma
  );
}
'

# Compile the C++ solver. On failure, emit a message and return NULL so that the
# pure-R fallback is selected automatically.
solve_variable_cpp = tryCatch(
  Rcpp::cppFunction(
    code = cpp_code,
    includes = cpp_includes,
    verbose = FALSE
  ),
  error = function(e) {
    message("Rcpp solver unavailable, using pure R fallback: ",
            conditionMessage(e))
    NULL
  }
)

# Pure-R fallback. It uses an active set so the R-level loops iterate only over
# active / violating coordinates instead of scanning all p coordinates each sweep.
#
# Arguments:
#   i           : index of the response gene (1-based).
#   G           : p x p centered Gram matrix, crossprod(x_cent).
#   pred_scale  : per-predictor standardization factor sqrt(n) / L2 norm.
#   yty         : diagonal of G (squared centered norm of each gene).
#   rcpp_lambda : base L1 penalty parameter.
#   n           : number of cells (samples).
#   p           : number of genes (variables).
#   tol         : coordinate-descent convergence tolerance.
#   iter_min    : maximum number of outer scaled-Lasso iterations.
#
# Value: list(j = nonzero predictor indices, x = standardized coefficients,
#             sigma = fitted noise scale).
solve_variable_R = function(
    i, G, pred_scale, yty, rcpp_lambda, n, p,
    tol = 1e-3, iter_min = 10
) {
  sigma = 1
  beta_prev = rep(0, p)
  iter = 0
  yx = G[i, ] * pred_scale
  
  repeat {
    reg = sigma * rcpp_lambda
    beta = rep(0, p)
    gc = rep(0, p)
    
    # Initial active set from the first soft-thresholded gradient.
    z = yx / n
    z[i] = 0
    proposal = pmax(0, z - reg) - pmax(0, -z - reg)
    active = which(proposal != 0)
    
    repeat {
      dbm = 0
      for (j in active) {
        z = (yx[j] - gc[j]) / n + beta[j]
        beta_tmp = max(0, z - reg) - max(0, -z - reg)
        d = beta_tmp - beta[j]
        
        if (d != 0) {
          beta[j] = beta_tmp
          ipxx_col = G[, j] * pred_scale * pred_scale[j]
          gc[] = gc + ipxx_col * d
          ad = abs(d)
          if (ad > dbm) dbm = ad
        }
      }
      
      # KKT check over all coordinates; add any that must enter the active set.
      z = (yx - gc) / n + beta
      z[i] = 0
      proposal = pmax(0, z - reg) - pmax(0, -z - reg)
      d_all = proposal - beta
      max_d = max(abs(d_all))
      new = which(abs(d_all) > 1e-12)
      new = new[new != i]
      
      if (length(new) == 0L || (dbm < tol && max_d < tol / 100)) break
      active = unique(c(active, new))
    }
    
    # Residual sum of squares via inner products (no n x p refit).
    diff_beta = max(abs(beta - beta_prev))
    sse = yty[i] - 2 * sum(beta * yx) + sum(beta * gc)
    if (sse < 0) sse = 0
    sigma_tmp = sqrt(sse / n)
    diff_sigma = abs(sigma_tmp - sigma)
    sigma = sigma_tmp
    beta_prev = beta
    iter = iter + 1
    
    if (!((diff_sigma >= tol || diff_beta >= tol) && iter < iter_min)) break
  }
  
  selected = which(beta != 0)
  list(j = selected, x = beta[selected], sigma = sigma)
}

# Fast blockwise D-S_NW_SL.
#
# Logic:
#   1. Center x and build the centered Gram G; standardized inner products are
#      recovered inside the solver via pred_scale, so no extra p x p matrices
#      are materialized.
#   2. Solve the scaled Lasso for every gene in parallel; collect only nonzero
#      coefficients into a sparse matrix, plus each gene's noise scale.
#   3. Build the sparse nodewise precision matrix and its transpose.
#   4. Factor de-sparsification through Cmat = x_cent / sqrt(n) (rank n), using
#      n-wide factors instead of dense p x p products.
#   5. First block pass: gather lower-triangular z-scores for the global FDP curve.
#   6. Second block pass: extract upper-triangle selected edges, partial-correlation
#      weights and p-values, directly as a long table and a sparse adjacency matrix.
#
# Arguments:
#   x          : n x p expression matrix (cells x genes), already scaled upstream.
#   method     : must be "D-S_NW_SL".
#   lambda     : optional user-supplied penalty; otherwise the D-S_NW_SL default.
#   global     : must be TRUE; this fast port performs global inference only.
#   alpha      : FDR level(s); the default is c(0.05, 0.1).
#   tol        : coordinate-descent convergence tolerance.
#   iter_min   : maximum outer scaled-Lasso iterations.
#   mc.cores   : cores for the per-variable parallel Lasso.
#   use.Rcpp   : if TRUE, use the compiled solver when available.
#   block.size : number of gene rows processed per block.
#
# Value: list(threshold, FDR, global_pairs, global_decision), where global_pairs
# is one long data.frame per alpha (unique upper-triangle edges) and
# global_decision is one sparse symmetric adjacency matrix per alpha.
SILGGM_R = function(
    x, method = NULL, lambda = NULL, global = TRUE, alpha = NULL,
    tol = 1e-3, iter_min = 10, mc.cores = 1,
    use.Rcpp = TRUE, block.size = 256L
) {
  message(Sys.time())
  n = nrow(x)
  p = ncol(x)
  
  if (is.null(method)) method = "D-S_NW_SL"
  message("Use method '", method, "'.")
  if (method != "D-S_NW_SL") {
    stop("This R port only implements 'D-S_NW_SL'.")
  }
  if (!isTRUE(global)) stop("This fast block port requires global = TRUE.")
  
  level = if (is.null(alpha)) c(0.05, 0.1) else alpha
  alpha_size = length(level)
  
  rcpp_lambda = if (is.null(lambda)) {
    sqrt(2 * log(p / sqrt(n)) / n)
  } else {
    lambda
  }
  message("In this case, lambda = ", rcpp_lambda)
  
  solver_fun = if (use.Rcpp && !is.null(solve_variable_cpp)) {
    solve_variable_cpp
  } else {
    solve_variable_R
  }
  
  # Center columns; reject zero-variance genes.
  x_cent = sweep(x, 2, colMeans(x), "-")
  x_l2norm = sqrt(colSums(x_cent ^ 2))
  if (any(x_l2norm == 0)) {
    stop("some variables have 0 variance, please remove them at first.")
  }
  
  # Centered Gram G, predictor standardization factors, and diagonal y'y norms.
  G = crossprod(x_cent)
  pred_scale = sqrt(n) / x_l2norm
  yty = diag(G)
  
  # Solve the scaled Lasso for every variable in parallel.
  message(Sys.time())
  message("Calculate scaled Lasso for each variable.")
  sol = parallel::mclapply(
    seq_len(p), solver_fun,
    G = G, pred_scale = pred_scale, yty = yty,
    rcpp_lambda = rcpp_lambda, n = n, p = p,
    tol = tol, iter_min = iter_min,
    mc.cores = mc.cores
  )
  message(Sys.time())
  
  if (any(vapply(sol, is.null, logical(1)))) {
    stop("one or more parallel scaled-Lasso jobs failed")
  }
  rm(G)
  invisible(gc(FALSE))
  
  # Assemble standardized coefficients into a sparse p x p matrix.
  j_list = lapply(sol, `[[`, "j")
  x_list = lapply(sol, `[[`, "x")
  nn = lengths(j_list)
  
  BETA_STD = as(sparseMatrix(
    i = rep(seq_len(p), nn),
    j = unlist(j_list, use.names = FALSE),
    x = unlist(x_list, use.names = FALSE),
    dims = c(p, p)
  ), "CsparseMatrix")
  sig_vec = vapply(sol, `[[`, numeric(1), "sigma")
  rm(sol, j_list, x_list)
  
  # Map standardized coefficients to the centered scale; nodewise diagonal stays 0.
  beta_initial = BETA_STD %*% Diagonal(x = pred_scale)
  row_abs = Matrix::rowSums(abs(beta_initial))
  homega = 1 / (sig_vec ^ 2 + rcpp_lambda * sig_vec * row_abs)
  
  # Sparse precision matrix (diagonal homega, off-diagonal -homega * coef) and its transpose.
  bs = summary(beta_initial)
  off = bs$i != bs$j
  precision = as(sparseMatrix(
    i = c(seq_len(p), bs$i[off]),
    j = c(seq_len(p), bs$j[off]),
    x = c(homega, -homega[bs$i[off]] * bs$x[off]),
    dims = c(p, p)
  ), "CsparseMatrix")
  precision1 = t(precision)
  sparse_sum = precision + precision1
  rm(BETA_STD, beta_initial, bs, off)
  
  # Rank-n factors of the de-sparsified product precision %*% (G/n) %*% precision1.
  Cmat = x_cent / sqrt(n)
  right_factor = as.matrix(Cmat %*% precision1)
  left_factor = as.matrix(precision %*% t(Cmat))
  dO = diag(sparse_sum) -
    Matrix::rowSums(left_factor * t(right_factor))
  rm(Cmat, x_cent, precision, precision1)
  
  blocks = split(seq_len(p), ceiling(seq_len(p) / block.size))
  
  # First pass: lower-triangular z-scores feeding the global FDP curve.
  off_count = p * (p - 1L) / 2L
  off_z = numeric(off_count)
  pos = 1L
  
  for (rows0 in blocks) {
    rows = as.integer(rows0)
    sparse_block = as.matrix(sparse_sum[rows, , drop = FALSE])
    Omega_block = sparse_block -
      left_factor[rows, , drop = FALSE] %*% right_factor
    av_block = sparse_block / 2
    std_block = sqrt((outer(homega[rows], homega) + av_block ^ 2) / n)
    z_block = Omega_block / std_block
    
    vals = unlist(lapply(seq_along(rows), function(k) {
      i = rows[k]
      if (i > 1L) z_block[k, seq_len(i - 1L)]
    }), use.names = FALSE)
    
    fill_n = length(vals)
    if (fill_n > 0L) {
      off_z[pos:(pos + fill_n - 1L)] = vals
      pos = pos + fill_n
    }
  }
  
  # FDP curve; the denominator uses sorted order statistics (no repeated full scans).
  a_abs = sort(abs(off_z))
  rm(off_z)
  
  zgrid = (1:2000) / 2000 * 2 * sqrt(log(p))
  numerator = 2 * (1 - pnorm(zgrid)) * p * (p - 1) / 2
  count_ge = length(a_abs) -
    findInterval(zgrid, a_abs, left.open = TRUE)
  FDP = numerator / pmax(1, count_ge)
  
  threshold = numeric(alpha_size)
  FDR = numeric(alpha_size)
  for (a in seq_len(alpha_size)) {
    hit = which(FDP <= level[a])
    k = if (length(hit)) hit[1] else 2000
    threshold[a] = zgrid[k]
    FDR[a] = FDP[k]
  }
  rm(a_abs, zgrid, numerator, count_ge, FDP)
  
  # Second pass: upper-triangle selected edges, weights (|partial correlation|), p-values.
  pi_list = replicate(alpha_size, integer(), simplify = FALSE)
  pj_list = replicate(alpha_size, integer(), simplify = FALSE)
  pw_list = replicate(alpha_size, numeric(), simplify = FALSE)
  pp_list = replicate(alpha_size, numeric(), simplify = FALSE)
  
  for (rows0 in blocks) {
    rows = as.integer(rows0)
    sparse_block = as.matrix(sparse_sum[rows, , drop = FALSE])
    Omega_block = sparse_block -
      left_factor[rows, , drop = FALSE] %*% right_factor
    partial_block = -Omega_block / sqrt(outer(dO[rows], dO))
    av_block = sparse_block / 2
    std_block = sqrt((outer(homega[rows], homega) + av_block ^ 2) / n)
    z_block = Omega_block / std_block
    p_block = 2 * pnorm(-abs(z_block))
    
    for (a in seq_len(alpha_size)) {
      bi = integer(); bj = integer(); bw = numeric(); bp = numeric()
      
      for (k in seq_along(rows)) {
        i = rows[k]
        if (i == p) next
        cols = (i + 1L):p
        hit = abs(z_block[k, cols]) >= threshold[a]
        if (any(hit)) {
          cc = cols[hit]
          bi = c(bi, rep(i, length(cc)))
          bj = c(bj, cc)
          bw = c(bw, abs(partial_block[k, cc]))
          bp = c(bp, p_block[k, cc])
        }
      }
      
      pi_list[[a]] = c(pi_list[[a]], bi)
      pj_list[[a]] = c(pj_list[[a]], bj)
      pw_list[[a]] = c(pw_list[[a]], bw)
      pp_list[[a]] = c(pp_list[[a]], bp)
    }
  }
  
  # Build the long edge tables and sparse symmetric adjacency matrices.
  genes = colnames(x)
  global_pairs = vector("list", alpha_size)
  global_decision = vector("list", alpha_size)
  
  for (a in seq_len(alpha_size)) {
    ii = pi_list[[a]]
    jj = pj_list[[a]]
    global_pairs[[a]] = data.frame(
      gene_i = if (is.null(genes)) ii else genes[ii],
      gene_j = if (is.null(genes)) jj else genes[jj],
      weight = pw_list[[a]],
      pValue = pp_list[[a]],
      stringsAsFactors = FALSE
    )
    
    edge_i = c(ii, jj)
    edge_j = c(jj, ii)
    global_decision[[a]] = sparseMatrix(
      i = edge_i,
      j = edge_j,
      x = rep(1, length(edge_i)),
      dims = c(p, p),
      dimnames = if (is.null(genes)) NULL else list(genes, genes)
    )
  }
  
  message(Sys.time())
  list(
    threshold = threshold,
    FDR = FDR,
    global_pairs = global_pairs,
    global_decision = global_decision
  )
}


##### 4. Benchmark Execution Loop #####
# Default.
tol = 1e-3
iter_min = 10

# Faster; slightly less precise, but changes in most weights stay within 0.01.
# tol = 0.005
# iter_min = 5

for (dataset in datasets) {
  message("[Benchmark - ", method, "] Dataset is ", dataset, ".")
  
  # --- Set up per-dataset working directory ---
  wd = paste0(od, "3-benchmark/4-", method, "/", dataset)
  dir.create(wd, showWarnings = TRUE)
  setwd(wd)
  message("[Benchmark - ", method, " - ", dataset, "] Working path is ", wd, ".")
  
  # --- Infer species from dataset name prefix (m = mouse, h = human) ---
  org = ifelse(substr(dataset, 1, 1) == "m", "mouse", "human")
  message("[Benchmark - ", method, " - ", dataset, "] Species is ", org, ".")
  
  # --- Load gene expression matrix ---
  inFile = paste0(od, "2-scRNA-seq_data/", dataset, "/ExpressionData.csv")
  message("[Benchmark - ", method, " - ", dataset, "] The reading path of gene expression data is ", inFile, ".")
  
  # Read CSV file, set row names to gene IDs, and remove the first ID column
  expr_dt = data.table::fread(inFile, sep = ",", header = TRUE)
  inputExpr = as.matrix(expr_dt[, -1L, with = FALSE])
  rownames(inputExpr) = expr_dt[[1L]]
  genes = rownames(inputExpr)
  rm(expr_dt)
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(genes), " genes and ", ncol(inputExpr), " cells in the gene expression data.")

  # --- Load transcription factor reference list ---
  tfFile = paste0(od, "1-ground_truth/", org, "-tfs.csv")
  message("[Benchmark - ", method, " - ", dataset, "] The reading path of transcription factor priors is ", tfFile, ".")
  
  # Keep only TFs that are present in the current expression dataset
  tf_dt = data.table::fread(tfFile, sep = ",", header = TRUE)
  TFs = sort(intersect(tf_dt[["TF"]], genes))
  rm(tf_dt)
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(TFs), " TFs in the gene expression data.")
  
  # --- Run SILGGM ---
  message("[Benchmark - ", method, " - ", dataset, "] Run SILGGM.")
  results_SILGGM = list()
  
  # Run demo twice to verify reproducibility; run other datasets repeated_times times.
  rt = if (dataset == "demo") 2 else repeated_times
  
  for (rep_time in seq_len(rt)) {
    start_time = Sys.time()
    
    # 1) Clean: cast to numeric, then drop zero-variance genes and genes detected in fewer than 3 cells.
    expr = inputExpr
    storage.mode(expr) = "double"
    expr = expr[
      apply(expr, 1, function(v) stats::sd(v, na.rm = TRUE) > 0), 
      , drop = FALSE
    ]
    expr = expr[rowSums(expr > 0, na.rm = TRUE) >= 3, , drop = FALSE]

    # 2) Normalize raw integer counts (library-size scaling + log1p); already normalized decimal values are used as-is.
    if (all(expr == floor(expr), na.rm = TRUE)) {
      libsize = colSums(expr)
      expr = log1p(sweep(expr, 2, libsize, "/") * 1e4)
    }
    
    # 3) Transpose to n (cells) x p (genes), z-score each gene, drop NA columns.
    X = scale(t(expr))
    X = X[, colSums(is.na(X)) == 0L, drop = FALSE]
    net_genes = colnames(X)
    net_TFs = sort(intersect(TFs, net_genes))
    
    # 4) Global GGM inference at FDR = 0.05.
    # fit = SILGGM::SILGGM(X, method = "D-S_NW_SL", global = TRUE, alpha = 0.05)
    fit = SILGGM_R(
      X, method = "D-S_NW_SL", global = TRUE, alpha = 0.05,
      tol = tol, iter_min = iter_min, mc.cores = mc.cores,
      block.size = 256L
    )
    
    # global_pairs already holds the unique upper-triangle (i < j) edges.
    DF = fit$global_pairs[[1]]
    
    # 5) Orient edges: TF-to-non-TF gives one row, TF-TF gives two rows, and non-TF pairs are dropped.
    isTFi = DF$gene_i %in% net_TFs
    isTFj = DF$gene_j %in% net_TFs
    dfA = DF[isTFi, c("gene_i", "gene_j", "weight", "pValue")]
    colnames(dfA)[1:2] = c("TF", "TG")
    dfB = DF[isTFj, c("gene_j", "gene_i", "weight", "pValue")]
    colnames(dfB)[1:2] = c("TF", "TG")
    outDF = rbind(dfA, dfB)
    
    # 6) Keep TF-sourced edges, sort by strength then p-value, finalize columns.
    outDF = outDF[outDF$TF %in% net_TFs, ]
    outDF = outDF[with(outDF, order(-weight, pValue)), ]
    outDF = outDF[, c("TF", "TG", "weight")]
    outDF = outDF[!is.na(outDF$weight), ]
    outDF = outDF[outDF$TF != outDF$TG, ]
    
    end_time = Sys.time()
    runtime = format(end_time - start_time)
    message("[Benchmark - ", method, " - ", dataset, "] Run count: ", rep_time, "/", repeated_times, ", run time: ", runtime, ".")

    # Store GRN results and runtime for this replicate.
    results_SILGGM[[rep_time]] = list(GRN = outDF, time = runtime)
  }
  
  # --- Runtime statistics calculation ---
  # Time unit conversion factors (base unit: seconds)
  u = c(secs = 1, mins = 60, hours = 3600, days = 86400)
  s = sapply(results_SILGGM, `[[`, "time")
  t = as.numeric(sub(" .*", "", s)) * u[sub(".* ", "", s)]
  
  # Compute quantiles of the runtime distribution
  q = quantile(t, c(0, 0.25, 0.5, 0.75, 1), FALSE)
  
  # Print formatted runtime summary with appropriate units
  message("[Benchmark - ", method, " - ", dataset, "] Runtime Statistics:\n", paste(
    c("Minimum       ", "Lower Quartile", "Median        ", 
      "Mean          ", "Upper Quartile", "Maximum       "), ": ",
    sapply(c(q[1:3], mean(t), q[4:5]), function(s) {
      if (s < 60) sprintf("%.6f secs",s)
      else if (s < 3600) sprintf("%.6f mins", s / 60)
      else if (s < 86400) sprintf("%.6f hours", s / 3600)
      else sprintf("%.6f days", s / 86400)
    }),
    sep = "", collapse = "\n"
  ), "\n")
  
  # Save all benchmark results to file using qs2 serialization
  qs2::qs_save(results_SILGGM, "results_SILGGM.qs2")
  
  # On demo, compare the two runs. Agreement indicates a stable solution, 
  # so later datasets need only one run; otherwise keep repeated runs. 
  if (dataset == "demo") {
    GRN1 = results_SILGGM[[1]][["GRN"]]
    GRN2 = results_SILGGM[[2]][["GRN"]]
    GRN1$weight = round(GRN1$weight, digits = 3)
    GRN2$weight = round(GRN2$weight, digits = 3)
    if (identical(GRN1, GRN2)) {
      message("The two demo runs of ", method, " agree, so the method is stable and later datasets are run once.")
      repeated_times = 1
    } else {
      message("The two demo runs of ", method, " differ, so later datasets are run multiple times.")
    }
  }
}


##### 6.Check results #####
results_SILGGM_all = list()
for (dataset in datasets) {
  wd = paste0(od, "3-benchmark/4-", method, "/", dataset)
  results_SILGGM_all[[dataset]] = qs2::qs_read(paste0(wd, "/results_SILGGM.qs2"))
}
