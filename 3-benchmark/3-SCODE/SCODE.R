#################################################
#                                               #
#       Run SCODE on benchmarking dataset       #
#                                               #
#################################################

# SCODE benchmark.

# Method idea: SCODE summarizes expression dynamics with a small number D of
# latent factors that evolve over pseudotime, z(t) = exp(B t). For a given B,
# a linear map W projects the latent dynamics onto observed expression (a linear
# regression of X on Z), and a regulatory matrix A = W B W^+ links genes; the TF
# columns of A give directed TF -> gene scores. B is fitted by random-coordinate
# search that minimizes the reconstruction error, and several independent
# restarts are averaged for stability.
# The original implementation fits a separate lm for every gene on every
# iteration (G QR decompositions) and builds Z with R loops, so the bottleneck
# is O(iterations x G x N D^2).

# Improvement: all genes share the same design t(Z), so a single QR of t(Z)
# (with the thin Q applied to all genes at once) replaces the G per-gene lm
# calls; Z is built vectorized; the regulatory product is computed only for the
# TF columns (G x nTF, avoiding a G x G pseudoinverse product); restarts run in
# parallel. The math and the optimization trajectory are unchanged for the same
# random draws.

# Flow: load expression, the TF list and pseudotime -> per restart optimize B
# (propose a coordinate, build Z, one QR for W, accept by RSS) -> TF columns of
# A -> average the restarts -> reshape into a long TF / target / weight table.

# Note: SCODE is stochastic. Parallel restarts use independent worker random
# streams, so the demo two-run check reflects stability, not bit identity.

# Test mode toggle (TRUE = reduced scale for quick debugging)
# test = TRUE
test = FALSE

# Benchmark correlation method identifier
method = "SCODE"
message("[Benchmark] Method is ", method, ".")

# Root working directory path
od = "/mnt/i/scDARI_Paper/"
setwd(od)
dir.create(paste0(od, "3-benchmark/3-", method), showWarnings = TRUE)


##### 1. Package Installation & Version Check #####
if (!requireNamespace("MASS", quietly = TRUE)) {
  install.packages('https://cran.r-project.org/src/contrib/MASS_7.3-66.tar.gz', type = 'source')
}
library(MASS)
message("The version of package [MASS] is ", packageVersion("MASS"), ".")
# The version of package [MASS] is 7.3.66.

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

# Cores for parallelizing the independent restarts (repnum).
# Keep 1 if your BLAS already multi-threads; raise it (e.g. detectCores-1) if single-threaded.
if (Sys.info()["sysname"] == "Linux") {
  mc.cores = max(1, parallel::detectCores(logical = FALSE) - 1)
} else {
  mc.cores = 1
}


##### 3. SCODE parameters #####
# repnum : independent optimization restarts averaged per replicate; more
#          restarts stabilize the stochastic solution (2 in test, 10 in full).
# minB, maxB : bounds of the uniform proposals for the diagonal dynamics B.
#          Test sets both to 0 for a deterministic fast check (B stays 0); the
#          full run uses [-10, 2].
# pnum   : number D of latent factors.
# maxite : number of random-coordinate optimization iterations.
if (test) {
  repnum = 2
  maxB = 0
  # maxB = 2.0
  minB = 0
  # minB = -10.0
} else {
  repnum = 10
  maxB = 2.0
  minB = -10.0
}
pnum = 10
maxite = 100


##### 4. Vectorized SCODE core (same math, no per-gene lm / R loops) #####
# One SCODE optimization run. Returns W (G x D) and the accepted diagonal B vector.
# X          : G genes x N cells expression matrix.
# pseudotime : length-N normalized pseudotime.
# D          : number of latent variables.
scode_single_fit = function(X, pseudotime, D, maxite, minB, maxB) {
  G = nrow(X); N = ncol(X)
  
  new_B = runif(D, min = minB, max = maxB)
  old_B = new_B
  RSS = Inf
  
  for (ite in seq_len(maxite)) {
    # Propose one B coordinate (random-coordinate optimization).
    target = floor(runif(1, min = 1, max = D + 1))
    new_B[target] = runif(1, min = minB, max = maxB)
    
    # On the last iteration, evaluate the accepted best B.
    if (ite == maxite) new_B[seq_len(D)] = old_B
    
    # Sample Z vectorized: Z[i,j] = exp(B_i * t_j) + uniform noise.
    # Noise filled by row to match the original i-outer / j-inner draw order.
    Z = exp(outer(new_B, pseudotime)) +
      matrix(runif(D * N, min = -0.001, max = 0.001), nrow = D, ncol = N,
             byrow = TRUE)
    
    # All genes share the same design t(Z); one QR gives every regression.
    qrfit = qr(t(Z))
    QtX = crossprod(qr.Q(qrfit), t(X)) # D x G (thin Q' times response)
    W = t(solve(qr.R(qrfit), QtX)) # G x D coefficients
    WZ = W %*% Z
    
    tmp_RSS = sum((X - WZ) ^ 2)
    if (is.finite(tmp_RSS) && tmp_RSS < RSS) {
      RSS = tmp_RSS
      old_B[target] = new_B[target]
    } else {
      new_B[target] = old_B[target]
    }
  }
  
  list(W = W, Bvec = new_B)
}

# One restart: build the TF-restricted regulatory matrix (G x nTF), avoiding G x G.
run_scode_restart = function(X, pseudotime, D, maxite, minB, maxB, tf_idx) {
  fit = scode_single_fit(X, pseudotime, D, maxite, minB, maxB)
  
  B = matrix(0, D, D)
  diag(B) = fit$Bvec
  
  invW = MASS::ginv(fit$W) # D x G pseudoinverse
  fit$W %*% B %*% invW[, tf_idx, drop = FALSE] # G x nTF (A columns for TFs)
}


##### 5. Benchmark Execution Loop #####
for (dataset in datasets) {
  message("[Benchmark - ", method, "] Dataset is ", dataset, ".")
  
  # --- Set up per-dataset working directory ---
  wd = paste0(od, "3-benchmark/3-", method, "/", dataset)
  dir.create(wd, showWarnings = TRUE)
  setwd(wd)
  message("[Benchmark - ", method, " - ", dataset, "] Working path is ", wd, ".")
  
  # --- Infer species from dataset name prefix (m = mouse, h = human) ---
  org = ifelse(substr(dataset, 1, 1) == "m", "mouse", "human")
  message("[Benchmark - ", method, " - ", dataset, "] Species is ", org, ".")
  
  # --- Load gene expression matrix ---
  inFile = paste0(od, "2-scRNA-seq_data/", dataset, "/ExpressionData.csv")
  message("[Benchmark - ", method, " - ", dataset, "] The reading path of gene expression data is ", inFile, ".")
  
  inputExpr = as.data.frame(data.table::fread(inFile, sep = ",", header = TRUE))
  rownames(inputExpr) = inputExpr[[1]]
  inputExpr = inputExpr[, -1]
  genes = rownames(inputExpr)
  gene_num = nrow(inputExpr)
  cell_num = ncol(inputExpr)
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(genes), " genes and ", ncol(inputExpr), " cells in the gene expression data.")
  
  # --- Load transcription factor reference list ---
  tfFile = paste0(od, "1-ground_truth/", org, "-tfs.csv")
  message("[Benchmark - ", method, " - ", dataset, "] The reading path of transcription factor priors is ", tfFile, ".")
  
  TFs = sort(intersect(as.data.frame(data.table::fread(tfFile, sep = ",", header = TRUE))[, "TF"], genes))
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(TFs), " TFs in the gene expression data.")
  
  # --- Load and normalize cell pseudotime ---
  pseudotimeFile = paste0(od, "2-scRNA-seq_data/", dataset, "/PseudoTime.csv")
  pseudotime = as.data.frame(data.table::fread(pseudotimeFile, sep = ",", header = TRUE))[, "PseudoTime"]
  pseudotime = pseudotime / max(pseudotime)
  message("[Benchmark - ", method, " - ", dataset, "] The pseudotime of each cell ranges from ",
          round(min(pseudotime), digits = 6), " to ",
          round(max(pseudotime), digits = 6), ".")
  
  # Expression matrix and TF column indices computed once for all replicates.
  Xmat = as.matrix(inputExpr)
  tf_idx = match(TFs, genes)
  
  message("[Benchmark - ", method, " - ", dataset, "] Run SCODE optimization.")
  results_SCODE = list()
  
  # Run demo twice to verify reproducibility; run other datasets repeated_times times.
  rt = if (dataset == "demo") 2 else repeated_times
  
  for (rep_time in seq_len(rt)) {
    start_time = Sys.time()
    
    # Independent restarts (parallel over mc.cores), each returns G x nTF.
    t1 = Sys.time()
    A_tf_rep = parallel::mclapply(seq_len(repnum), function(repn) {
      run_scode_restart(X = Xmat, pseudotime = pseudotime, D = pnum,
                        maxite = maxite, minB = minB, maxB = maxB,
                        tf_idx = tf_idx)
    }, mc.cores = mc.cores)
    t2 = Sys.time()
    message("Optimization over ", repnum, " restarts: ", format(t2 - t1))
    
    # Average the restarts (equivalent to averaging full A then subsetting TFs).
    A_tf = Reduce("+", A_tf_rep) / length(A_tf_rep)
    rownames(A_tf) = genes
    colnames(A_tf) = TFs
    
    # Write output.
    outDF = data.frame(
      TF     = rep(TFs, each = gene_num),
      TG     = rep(genes, length(TFs)),
      weight = as.vector(A_tf)
    )
    outDF = outDF[with(outDF, order(-weight)), ]
    outDF = outDF[!is.na(outDF$weight), ]
    outDF = outDF[outDF$TF != outDF$TG, ]
    
    end_time = Sys.time()
    runtime = format(end_time - start_time)
    message("[Benchmark - ", method, " - ", dataset, "] Run count: ", rep_time, "/", repeated_times, ", run time: ", runtime, ".")

    # Store GRN results and runtime for this replicate.
    results_SCODE[[rep_time]] = list(GRN = outDF, time = runtime)
  }
  
  # --- Runtime statistics calculation ---
  # Time unit conversion factors (base unit: seconds)
  u = c(secs = 1, mins = 60, hours = 3600, days = 86400)
  s = sapply(results_SCODE, `[[`, "time")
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
  qs2::qs_save(results_SCODE, "results_SCODE.qs2")
  
  # On demo, compare the two runs. Agreement indicates a stable solution, 
  # so later datasets need only one run; otherwise keep repeated runs. 
  # SCODE is stochastic, so the rounded weights need not be bit-identical.
  if (dataset == "demo") {
    GRN1 = results_SCODE[[1]][["GRN"]]
    GRN2 = results_SCODE[[2]][["GRN"]]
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
results_SCODE_all = list()
for (dataset in datasets) {
  wd = paste0(od, "3-benchmark/3-", method, "/", dataset)
  results_SCODE_all[[dataset]] = qs2::qs_read(paste0(wd, "/results_SCODE.qs2"))
}
