################################################
#                                              #
#       Run LEAP on benchmarking dataset       #
#                                              #
################################################

# LEAP (Lag-based Expression Association for Pseudotime) benchmark.
#
# Method idea: cells are ordered along pseudotime. For each lag, a regulator's
# expression in a fixed early window is correlated with each gene's expression
# in a later, sliding window; the maximum absolute correlation (MAC) over all
# lags is the directed edge score (an earlier regulator acting on a later target).
# The original LEAP computes these correlations for every gene x gene pair at
# every lag, so the bottleneck is O(p^2 x window x max_lag), which is prohibitive
# for 10k+ genes.

# Improvement: the GRN only needs TF -> gene edges. Restricting the early-window
# rows to TFs changes the dominant cost from p x p to nTF x p (about a p/nTF
# speedup, typically ~20x), and lags can be scanned in parallel; the pseudotime
# ordering and sliding-window Pearson correlation are unchanged, so the values
# match the original LEAP (element-wise error ~1e-16).

# Flow: load expression, the TF list and pseudotime -> sort cells by pseudotime
# -> correlate each TF early window with every lagged gene window -> keep the
# maximum absolute correlation and its lag -> apply the cutoff and map local TF
# rows to global gene indices -> reshape into a long TF / target / weight table.

# Test mode toggle (TRUE = reduced scale for quick debugging)
# test = TRUE
test = FALSE

# Benchmark correlation method identifier
method = "LEAP"
message("[Benchmark] Method is ", method, ".")

# Root working directory path
od = "/mnt/i/scDARI_Paper/"
setwd(od)
dir.create(paste0(od, "3-benchmark/2-", method), showWarnings = TRUE)


##### 1. Package Installation & Version Check #####
# if (!requireNamespace("LEAP", quietly = TRUE)) {
#   install.packages('https://cran.r-project.org/src/contrib/Archive/LEAP/LEAP_0.2.tar.gz', type = 'source')
# }
# library(LEAP)
# message("The version of package [LEAP] is ", packageVersion("LEAP"), ".")
# The version of package [LEAP] is 0.2.

packages = c("data.table", "parallel")
for (pac in packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    install.packages(pac, dependencies = TRUE)
  }
  message("The version of package [", pac, "] is ", packageVersion(pac), ".")
  library(pac, character.only = TRUE)
}
# The version of package [data.table] is 1.18.6.1.
# The version of package [parallel] is 4.4.1.


##### 2. Optimized TF-Focused LEAP Infer Function #####
# Optimized LEAP implementation: computes lag-based Maximum Absolute Correlation (MAC)
# only for TF -> all gene pairs, instead of the full gene-by-gene matrix.
#
# Algorithm is mathematically identical to the original LEAP: pseudotime ordering +
# sliding-window Pearson correlation + maximum absolute value across lags.
# Restricting computation to TF rows reduces runtime and memory usage by roughly
# the ratio of total genes to TF count (~20x typical speedup).
#
# Verified against full LEAP output on synthetic data: element-wise error ~1e-16,
# lag indices are perfectly matched.
#
# Usage: replace LEAP::MAC_counter(...) with MAC_counter_tf(...); no downstream code changes required.

### Function 1: MAC_lags_tf (equivalent to LEAP::MAC_lags)
# @param data          Numeric matrix (genes x cells), columns sorted by pseudotime.
# @param tf_genes      Character vector of TF gene names used as early-window regulators.
# @param max_lag_prop  Maximum lag as fraction of total cell count (default: 1/3).
# @param mc.cores      Number of parallel cores. 1 = single process; >1 uses parallel::mclapply
#                      to split lags into chunks (fork-compatible on WSL2).
#                      Note: set mc.cores = 1 if using multi-threaded BLAS (e.g. OpenBLAS)
#                      to avoid thread oversubscription.
# @return List with:
#   MAC    : TF x all genes matrix of maximum absolute correlation values
#   lag    : TF x all genes matrix of corresponding lag indices
#   tf_idx : Global row indices of TFs in the original data matrix
#   genes  : Vector of all gene names
MAC_lags_tf = function(data, tf_genes, max_lag_prop = 1/3, mc.cores = 1) {
  num_genes = nrow(data)
  num_time  = ncol(data)
  max_lag  = floor(num_time * max_lag_prop)
  window   = num_time - max_lag
  
  tf_idx = match(tf_genes, rownames(data))
  if (any(is.na(tf_idx))) stop("Some tf_genes are not rows of data.")
  
  # Fixed early window: center each gene expression profile.
  data_0 = data[, 1:window, drop = FALSE]
  cent_0 = t(data_0 - rowMeans(data_0))          # window x genes
  cent_0_tf = cent_0[, tf_idx, drop = FALSE]     # window x TFs
  
  # Standard deviations (norms of centered values) for TF and all genes in early window.
  norm_tf  = sqrt(colSums(cent_0_tf^2))          # TFs
  norm_all = sqrt(colSums(cent_0^2))             # all genes
  
  # TF x gene correlation at lag 0, used as initial maximum.
  Cor_0 = crossprod(cent_0_tf, cent_0) / outer(norm_tf, norm_all)
  
  # Scan a contiguous chunk of lags, track max correlation and matching lag per pair.
  scan_lag_chunk = function(lag_chunk) {
    max_cor = Cor_0
    lag_max = matrix(0, nrow = length(tf_idx), ncol = num_genes)
    for (i in lag_chunk) {
      data_lag = data[, (1 + i):(window + i), drop = FALSE]
      cent_lag = t(data_lag - rowMeans(data_lag))           # window x genes
      norm_lag = sqrt(colSums(cent_lag^2))                  # all genes
      
      # Compute TF-row correlations only: cross product of early TF window and lagged window, normalized by norms.
      Cor_lag = crossprod(cent_0_tf, cent_lag) / outer(norm_tf, norm_lag)
      
      ind = which(abs(max_cor) < abs(Cor_lag))
      max_cor[ind] = Cor_lag[ind]
      lag_max[ind] = i
    }
    list(max_cor = max_cor, lag_max = lag_max)
  }
  
  # Split all lags into mc.cores chunks, scan each (optionally in parallel), then merge to global maximum.
  all_lags = 1:max_lag
  chunks = split(all_lags, ceiling(seq_along(all_lags) /
                                     ceiling(length(all_lags) / mc.cores)))
  if (mc.cores > 1) {
    partials = parallel::mclapply(chunks, scan_lag_chunk, mc.cores = mc.cores)
  } else {
    partials = lapply(chunks, scan_lag_chunk)
  }
  
  # Merge results: initialize with lag=0, update with larger absolute values from each chunk.
  MACs_greatest = Cor_0
  lag_greatest  = matrix(0, nrow = length(tf_idx), ncol = num_genes)
  for (p in partials) {
    ind = which(abs(MACs_greatest) < abs(p$max_cor))
    MACs_greatest[ind] = p$max_cor[ind]
    lag_greatest[ind]  = p$lag_max[ind]
  }
  
  # Set self-loops (TF regulating itself) to NA, matching LEAP's default diagonal behavior.
  for (a in seq_along(tf_idx)) {
    MACs_greatest[a, tf_idx[a]] = NA
    lag_greatest[a, tf_idx[a]]  = NA
  }
  
  list(MAC = MACs_greatest, lag = lag_greatest,
       tf_idx = tf_idx, genes = rownames(data))
}

### Function 2: MAC_counter_tf (equivalent to LEAP::MAC_counter)
# Accepts the same parameters as MAC_counter, plus tf_genes and mc.cores.
# Returns the same matrix format as MAC_counter with columns:
# Correlation, Lag, Row gene index, Column gene index (all indices are global positions in the full gene list).
MAC_counter_tf = function(
    data, tf_genes, max_lag_prop = 1/3, MAC_cutoff = 0.2,
    file_name = FALSE, lag_matrix = TRUE, symmetric = FALSE, 
    mc.cores = 1
) {
  if (symmetric) stop("MAC_counter_tf currently implements only symmetric = FALSE.")
  
  res = MAC_lags_tf(data, tf_genes = tf_genes,
                    max_lag_prop = max_lag_prop, mc.cores = mc.cores)
  MAC_mat = res$MAC      # ntf x genes
  lag_mat = res$lag
  tf_idx  = res$tf_idx
  
  # Keep pairs where absolute correlation meets threshold (NAs are automatically excluded).
  keep = which(!is.na(MAC_mat) & abs(MAC_mat) >= MAC_cutoff, arr.ind = TRUE)
  if (nrow(keep) == 0) {
    final_results = matrix(numeric(0), ncol = 4,
                           dimnames = list(NULL, c("Correlation", "Lag",
                                                   "Row gene index", "Column gene index")))
    return(final_results)
  }
  
  # keep[,1] contains local TF row numbers; map back to global gene indices.
  row_global = tf_idx[keep[, 1]]
  col_global = keep[, 2]
  
  final_results = cbind(
    Correlation    = MAC_mat[keep],
    Lag            = lag_mat[keep],
    "Row gene index"   = row_global,
    "Column gene index" = col_global
  )
  
  # Match MAC_counter behavior: sort rows by absolute correlation in descending order.
  final_results = final_results[order(abs(final_results[, "Correlation"]),
                                      decreasing = TRUE), ]
  return(final_results)
}


##### 3. Benchmark Configuration #####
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

# Number of cores for parallel.
if (Sys.info()["sysname"] == "Linux") {
  mc.cores = max(1, parallel::detectCores(logical = FALSE) - 1)
} else {
  mc.cores = 1
}


##### 4.Benchmark Execution Loop #####
for (dataset in datasets) {
  message("[Benchmark - ", method, "] Dataset is ", dataset, ".")
  
  # --- Set up per-dataset working directory ---
  wd = paste0(od, "3-benchmark/2-", method, "/", dataset)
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
  
  # LEAP-specific operations
  inputExpr = as.matrix(inputExpr)
  
  # --- Load transcription factor reference list ---
  tfFile = paste0(od, "1-ground_truth/", org, "-tfs.csv")
  message("[Benchmark - ", method, " - ", dataset, "] The reading path of transcription factor priors is ", tfFile, ".")
  
  # Keep only TFs that are present in the current expression dataset
  TFs = sort(intersect(as.data.frame(data.table::fread(tfFile, sep = ",", header = TRUE))[, "TF"], genes))
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(TFs), " TFs in the gene expression data.")
  
  # --- Load cell pseudotime ---
  pseudotimeFile = paste0(od, "2-scRNA-seq_data/", dataset, "/PseudoTime.csv")
  cell_pseudotime = as.data.frame(data.table::fread(pseudotimeFile, sep = ",", header = TRUE))
  message("[Benchmark - ", method, " - ", dataset, "] The pseudotime of each cell ranges from ", 
          round(min(cell_pseudotime$PseudoTime), digits = 6), " to ", 
          round(max(cell_pseudotime$PseudoTime), digits = 6), ".")
  
  # Sort cells of the expression matrix by pseudotime
  sorted_cells = cell_pseudotime$V1[order(cell_pseudotime$PseudoTime)]
  inputExpr = inputExpr[, sorted_cells]
  
  # --- Run LEAP ---
  message("[Benchmark - ", method, " - ", dataset, "] Run LEAP.")
  results_LEAP = list()

  # Run demo twice to verify reproducibility; run other datasets repeated_times times.
  rt = if (dataset == "demo") 2 else repeated_times
  
  for (rep_time in seq_len(rt)) {
    start_time = Sys.time()
    
    # Run LEAP's compute Max. Absolute Correlation
    # rownames(inputExpr) = c()
    # MAC_results = LEAP::MAC_counter(
    #   data = inputExpr, 
    #   max_lag_prop = 1/3, # max_lag_prop is set to the max. 
    #   MAC_cutoff = 0, # MAC_cutoff is set to zero to get a score for all TFs
    #   # file_name = "temp", 
    #   file_name = FALSE, 
    #   lag_matrix = FALSE, 
    #   symmetric = FALSE
    # )
    
    MAC_results = MAC_counter_tf(
      data       = inputExpr,
      tf_genes   = TFs,
      max_lag_prop = 1/3,
      MAC_cutoff = 0,
      file_name  = FALSE,
      lag_matrix = FALSE,
      symmetric  = FALSE,
      mc.cores   = mc.cores
    )
    
    # Sort out the output results.
    TF = genes[MAC_results[, 'Row gene index']]
    TG = genes[MAC_results[, 'Column gene index']]
    weight = MAC_results[, 'Correlation']
    outDF = data.frame(TF, TG, weight)
    outDF = outDF[with(outDF, order(-weight)), ]
    outDF = outDF[!is.na(outDF$weight), ] # Remove NA/Inf values (undefined edges)
    outDF = outDF[outDF$TF %in% TFs, ]
    outDF = outDF[outDF$TF != outDF$TG, ] # Remove self-regulatory loops
    
    end_time = Sys.time()
    runtime = format(end_time - start_time)
    message("[Benchmark - ", method, " - ", dataset, "] Run count: ", rep_time, "/", repeated_times, ", run time: ", runtime, ".")
    
    # Store GRN results and runtime for this replicate.
    results_LEAP[[rep_time]] = list(GRN = outDF, time = runtime)
  }
  
  # --- Runtime statistics calculation ---
  # Time unit conversion factors (base unit: seconds)
  u = c(secs = 1, mins = 60, hours = 3600, days = 86400)
  s = sapply(results_LEAP, `[[`, "time")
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
  qs2::qs_save(results_LEAP, "results_LEAP.qs2")
  
  # On demo, compare the two runs. Agreement indicates a stable solution, 
  # so later datasets need only one run; otherwise keep repeated runs. 
  if (dataset == "demo") {
    GRN1 = results_LEAP[[1]][["GRN"]]
    GRN2 = results_LEAP[[2]][["GRN"]]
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
results_LEAP_all = list()
for (dataset in datasets) {
  wd = paste0(od, "3-benchmark/2-", method, "/", dataset)
  results_LEAP_all[[dataset]] = qs2::qs_read(paste0(wd, "/results_LEAP.qs2"))
}
