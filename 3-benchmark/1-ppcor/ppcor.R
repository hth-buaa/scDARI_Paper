#################################################
#                                               #
#       Run ppcor on benchmarking dataset       #
#                                               #
#################################################

# Partial correlation (ppcor) benchmark.

# Method idea: partial correlation is the association between two genes after
# removing the linear effect of all other genes; it equals the scaled
# off-diagonal entries of the precision matrix. ppcor::pcor builds the full
# gene x gene precision matrix, whose bottleneck is inverting a p x p matrix
# (O(p^3)), which becomes prohibitive for 10k+ genes.

# Improvement: the GRN only needs TF-to-gene edges. This port works through the
# cell x cell matrix (n x n, small when p >> n) using a generalized inverse and
# extracts only the TF x all-genes submatrix, replacing the dominant O(p^3)
# inversion with an n x n inversion plus a TF x genes product, while keeping the
# same Spearman partial-correlation values.

# Flow: load expression and the TF list -> rank each gene and standardize ranks
# -> generalized inverse of the cell-cell Gram matrix -> TF precision submatrix
# -> partial correlations -> reshape into a long TF / target / weight table.

# Test mode toggle (TRUE = reduced scale for quick debugging)
# test = TRUE
test = FALSE

# Benchmark correlation method identifier
method = "ppcor"
message("[Benchmark] Method is ", method, ".")

# Root working directory path
od = "/mnt/i/scDARI_Paper/"
setwd(od)
dir.create(paste0(od, "3-benchmark/1-", method), showWarnings = TRUE)


##### 1. Package Installation & Version Check #####
# if (!requireNamespace("ppcor", quietly = TRUE)) {
#   install.packages('https://cran.r-project.org/src/contrib/ppcor_1.1.tar.gz', type = 'source')
# }
# library(ppcor)
# message("The version of package [ppcor] is ", packageVersion("ppcor"), ".")
# The version of package [ppcor] is 1.1.

packages = c("MASS", "data.table")
for (pac in packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    install.packages(pac, dependencies = TRUE)
  }
  message("The version of package [", pac, "] is ", packageVersion(pac), ".")
  library(pac, character.only = TRUE)
}
# The version of package [MASS] is 7.3.66.
# The version of package [data.table] is 1.18.6.1.


##### 2. Optimized TF-Focused Partial Correlation Function #####
# Fast implementation of partial correlation between transcription factors (TFs) and all genes. 
# More efficient than ppcor::pcor because it only computes the TF-by-all-genes submatrix instead of the full gene-by-gene matrix.
#
# Arguments:
#   x:        Numeric matrix with cells as rows and genes as columns (i.e., transposed expression matrix). 
#             Columns must be named with gene symbols.
#   tf_genes: Character vector of TF gene names. Must be a subset of column names of x.
#   method:   Correlation method. Only "spearman" is currently implemented.
#
# Returns:
#   estimate: Numeric matrix (TFs x genes) of partial correlation coefficients
#   tf:       Gene names of TFs (row labels of the estimate matrix)
#   genes:    Gene names of all genes (column labels of the estimate matrix)
pcor_tf = function(x, tf_genes, method = "spearman") {
  # Validate input correlation method
  if (method != "spearman") stop("pcor_tf currently implements only 'spearman'.")
  # Coerce input to matrix class if needed
  if (!is.matrix(x)) x = as.matrix(x)
  
  n = nrow(x)  # Total number of cells
  p = ncol(x)  # Total number of genes
  
  # Map TF gene names to corresponding column indices in x
  tf_idx = match(tf_genes, colnames(x))
  if (any(is.na(tf_idx))) stop("Some tf_genes are not columns of x.")
  
  # --- Step 1: Compute rank-based Z-scores for Spearman correlation ---
  Ranks = apply(x, 2, rank) # Rank each gene column; ties use average rank
  Z = scale(Ranks) # Center and scale ranks to standard Z-scores
  if (any(is.na(Z))) stop("Constant (zero-variance) columns are not allowed.")

  # --- Step 2: Cell-cell Gram matrix and Moore-Penrose generalized inverse ---
  S = tcrossprod(Z) / (n - 1) # Cell-cell covariance matrix (n x n)
  S_inv = ginv(S) # Generalized inverse (tolerance matches ppcor)
  B = (S_inv %*% S_inv) %*% Z # Precomputed matrix for precision calculation (n x p)
  
  # --- Step 3: Precision submatrix for TFs and diagonal precision values ---
  Z_tf = Z[, tf_idx, drop = FALSE]
  P_tf = crossprod(Z_tf, B) / (n - 1) # Precision submatrix: TFs x all genes (ntf x p)
  diag_precision = colSums(Z * B) / (n - 1) # Diagonal elements of full precision matrix (length p)
  
  # --- Step 4: Calculate partial correlation coefficients ---
  # Formula: partial_cor = -P_ij / sqrt(P_ii * P_jj)
  estimate = -P_tf / sqrt(outer(diag_precision[tf_idx], diag_precision))

  # Set self-correlations (TF = target gene) to 1 (matches ppcor default behavior)
  for (a in seq_along(tf_idx)) estimate[a, tf_idx[a]] = 1
  
  # Return results as a named list
  list(estimate = estimate, tf = colnames(Z_tf), genes = colnames(Z))
}


##### 3. Benchmark Configuration #####
# Datasets to process (smaller subset when test mode is enabled)
if (test) {
  datasets = c("demo", "hEPG")
} else {
  datasets = c("demo", "hEPG", "hESC", "mDC", "mESC")
}
message("[Benchmark - ", method, "] Datasets include: ", paste(datasets, collapse = ", "), ".")

# Number of repeated runs per dataset (reduced in test mode)
repeated_times = if (test) 2 else 10
message("[Benchmark - ", method, "] Repeated time for each dataset is: ", repeated_times, ".\n")


##### 4.Benchmark Execution Loop #####
for (dataset in datasets) {
  message("[Benchmark - ", method, "] Dataset is ", dataset, ".")

  # --- Set up per-dataset working directory ---
  wd = paste0(od, "3-benchmark/1-", method, "/", dataset)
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
  inputExpr = as.data.frame(data.table::fread(inFile, sep = ",", header = TRUE))
  rownames(inputExpr) = inputExpr[[1]]
  inputExpr = inputExpr[, -1]
  genes = rownames(inputExpr)
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(genes), " genes and ", ncol(inputExpr), " cells in the gene expression data.")

  # --- Load transcription factor reference list ---
  tfFile = paste0(od, "1-ground_truth/", org, "-tfs.csv")
  message("[Benchmark - ", method, " - ", dataset, "] The reading path of transcription factor priors is ", tfFile, ".")
  
  # Keep only TFs that are present in the current expression dataset
  TFs = sort(intersect(as.data.frame(data.table::fread(tfFile, sep = ",", header = TRUE))[, "TF"], genes))
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(TFs), " TFs in the gene expression data.")
  
  # --- Run partial correlation computation ---
  message("[Benchmark - ", method, " - ", dataset, "] Run pcor using spearman's correlation.")
  results_ppcor = list()

  # Run demo twice to verify reproducibility; run other datasets repeated_times times.
  rt = if (dataset == "demo") 2 else repeated_times
  
  for (rep_time in seq_len(rt)) {
    start_time = Sys.time()
    
    # Compute TF-gene partial correlations using the optimized function
    pcorResults = pcor_tf(
      x = t(as.matrix(inputExpr)),
      tf_genes = TFs,
      method = "spearman"
    )

    # Convert matrix to long-format data frame with TF, target gene, and correlation weight
    DF = data.frame(TF = pcorResults$tf[c(row(pcorResults$estimate))],
                    TG = pcorResults$genes[c(col(pcorResults$estimate))],
                    weight = c(pcorResults$estimate))

    # Sort by weight descending; remove invalid values and self-loops
    outDF = DF[with(DF, order(-weight)), ]
    outDF = outDF[is.finite(outDF$weight), ] # Remove NA/Inf values (undefined edges)
    outDF = outDF[outDF$TF != outDF$TG, ] # Remove self-regulatory loops
    
    end_time = Sys.time()
    runtime = format(end_time - start_time)
    message("[Benchmark - ", method, " - ", dataset, "] Run count: ", rep_time, "/", repeated_times, ", run time: ", runtime, ".")
    
    # Store GRN results and runtime for this replicate
    results_ppcor[[rep_time]] = list(GRN = outDF, time = runtime)
  }
  
  # --- Runtime statistics calculation ---
  # Time unit conversion factors (base unit: seconds)
  u = c(secs = 1, mins = 60, hours = 3600, days = 86400)
  s = sapply(results_ppcor, `[[`, "time")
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
  qs2::qs_save(results_ppcor, "results_ppcor.qs2")
  
  # On demo, compare the two runs. Agreement indicates a stable solution, 
  # so later datasets need only one run; otherwise keep repeated runs. 
  if (dataset == "demo") {
    GRN1 = results_ppcor[[1]][["GRN"]]
    GRN2 = results_ppcor[[2]][["GRN"]]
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


##### 5.Check results #####
results_ppcor_all = list()
for (dataset in datasets) {
  wd = paste0(od, "3-benchmark/1-", method, "/", dataset)
  results_ppcor_all[[dataset]] = qs2::qs_read(paste0(wd, "/results_ppcor.qs2"))
}

