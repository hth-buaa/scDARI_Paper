##################################################
#                                                #
#       Run SCENIC on benchmarking dataset       #
#                                                #
##################################################

# SCENIC benchmark.

# Method idea: SCENIC builds a gene regulatory network in three stages.
#   1. Co-expression: GENIE3 (plus correlation) infers TF-to-gene modules.
#   2. Motif filtering: RcisTarget tests TF-motif enrichment near the targets
#      using cis-regulatory motif-ranking databases and keeps only motif-supported
#      modules (regulons).
#   3. Scoring: AUCell scores regulon activity in each cell.
# The benchmark uses stages 1-2 and exports high-confidence TF -> target edges.
# The bottlenecks are the GENIE3 tree ensemble over all TF x gene pairs and the
# RcisTarget motif enrichment over large databases; both are compute-heavy.

# This wrapper keeps the official SCENIC pipeline and outputs unchanged while
# running it over all datasets: GENIE3 and RcisTarget use multiple cores, the
# motif databases are downloaded and cached once, and each step is timed. Mouse
# gene symbols are converted to the capitalization the motif database expects
# and converted back for evaluation.

# Flow: install/load packages -> download motif-ranking databases -> per dataset
# load expression and the TF list, harmonize mouse symbols -> initialize SCENIC
# -> co-expression (filter, correlation, GENIE3) -> build motif-supported regulons
# -> export high-confidence edges and restore mouse symbols.

# Test mode toggle (TRUE = reduced scale for quick debugging)
# test = TRUE
test = FALSE

# Benchmark correlation method identifier
method = "SCENIC"
message("[Benchmark] Method is ", method, ".")

# Root working directory path
od = "/mnt/i/scDARI_Paper/"
setwd(od)
dir.create(paste0(od, "3-benchmark/5-", method), showWarnings = TRUE)


##### 1. Package Installation & Version Check #####
if (!requireNamespace("BiocManager")) install.packages("BiocManager")
message("The version of package [BiocManager] is ", BiocManager::version(), ".")
# The version of package [BiocManager] is 3.20.

Bioc_packages = c("AUCell", "RcisTarget", "GENIE3", "zoo", "mixtools", 
                  "rbokeh", "DT", "NMF", "ComplexHeatmap", "R2HTML", 
                  "Rtsne", "doMC", "doRNG")
for (pac in Bioc_packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    BiocManager::install(pac)
  }
  message("The version of package [", pac, "] is ", packageVersion(pac), ".")
}
# The version of package [AUCell] is 1.28.0.
# The version of package [RcisTarget] is 1.26.0.
# The version of package [GENIE3] is 1.28.0.
# The version of package [zoo] is 1.8.14.
# The version of package [mixtools] is 2.0.0.1.
# The version of package [rbokeh] is 0.5.1.
# The version of package [DT] is 0.33.
# The version of package [NMF] is 0.28.
# The version of package [ComplexHeatmap] is 2.25.2.
# The version of package [R2HTML] is 2.3.4.
# The version of package [Rtsne] is 0.17.
# The version of package [doMC] is 1.3.8.
# The version of package [doRNG] is 1.8.6.2.

if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
message("The version of package [devtools] is ", packageVersion("devtools"), ".")
# The version of package [devtools] is 2.5.2.

if (!requireNamespace("SCopeLoomR", quietly = TRUE)) {
  devtools::install_github("aertslab/SCopeLoomR", build_vignettes = TRUE)
}
message("The version of package [SCopeLoomR] is ", packageVersion("SCopeLoomR"), ".")
# The version of package [SCopeLoomR] is 0.13.0.

if (!requireNamespace("SCENIC", quietly = TRUE)) {
  devtools::install_github("aertslab/SCENIC")
}
message("The version of package [SCENIC] is ", packageVersion("SCENIC"), ".")
# The version of package [SCENIC] is 1.3.1.

library(SCENIC)

packages = c("data.table", "parallel", "stringr")
for (pac in packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    install.packages(pac, dependencies = TRUE)
  }
  message("The version of package [", pac, "] is ", packageVersion(pac), ".")
  library(pac, character.only = TRUE)
}
# The version of package [data.table] is 1.18.6.1.
# The version of package [parallel] is 4.4.1.
# The version of package [stringr] is 1.6.0.


##### 2. Species-specific motif-ranking databases #####
for (org in c("human", "mouse")) {
  if (org == "human") {
    dbFiles = c(
      "https://resources.aertslab.org/cistarget/databases/old/homo_sapiens/hg19/refseq_r45/mc9nr/gene_based/hg19-500bp-upstream-7species.mc9nr.feather",
      "https://resources.aertslab.org/cistarget/databases/old/homo_sapiens/hg19/refseq_r45/mc9nr/gene_based/hg19-tss-centered-10kb-7species.mc9nr.feather"
    )
  } else {
    dbFiles = c(
      "https://resources.aertslab.org/cistarget/databases/old/mus_musculus/mm9/refseq_r45/mc9nr/gene_based/mm9-500bp-upstream-7species.mc9nr.feather",
      "https://resources.aertslab.org/cistarget/databases/old/mus_musculus/mm9/refseq_r45/mc9nr/gene_based/mm9-tss-centered-10kb-7species.mc9nr.feather"
    )
  }
  
  cisTarget_databases_File = paste0(od, "3-benchmark/5-SCENIC/cisTarget_", org, "/")
  dir.create(cisTarget_databases_File, recursive = TRUE, showWarnings = TRUE)
  
  for(featherURL in dbFiles) {
    destfile = paste0(cisTarget_databases_File, basename(featherURL))
    if (!file.exists(destfile)) {
      message("Downloading file [", destfile, ".")
      download.file(featherURL, destfile = destfile)
    } else {
      message("File [", destfile, "] already exists.")
    }
  }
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
n_cores = max(1, parallel::detectCores(logical = FALSE) - 1)


##### 4.Benchmark Execution Loop #####
for (dataset in datasets) {
  message("[Benchmark - ", method, "] Dataset is ", dataset, ".")
  
  # --- Set up per-dataset working directory ---
  wd = paste0(od, "3-benchmark/5-", method, "/", dataset)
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
  exprMat = as.matrix(inputExpr)
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(genes), " genes and ", ncol(inputExpr), " cells in the gene expression data.")

  # --- Load transcription factor reference list ---
  tfFile = paste0(od, "1-ground_truth/", org, "-tfs.csv")
  message("[Benchmark - ", method, " - ", dataset, "] The reading path of transcription factor priors is ", tfFile, ".")
  
  # Keep only TFs that are present in the current expression dataset
  TFs = sort(intersect(as.data.frame(data.table::fread(tfFile, sep = ",", header = TRUE))[, "TF"], genes))
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(TFs), " TFs in the gene expression data.")
  
  # The mouse motif database (mgi) expects standard mouse symbols with only the
  # first letter capitalized (e.g. Stat3, Irf4, Actb); the input symbols are
  # uppercase, so convert them before running SCENIC.
  if (org == "mouse") {
    rownames(exprMat) = str_to_title(tolower(rownames(exprMat)))
    TFs = str_to_title(tolower(TFs))
  }
  
  # --- Run SCENIC ---
  message("[Benchmark - ", method, " - ", dataset, "] Run SCENIC.")
  results_SCENIC = list()
  
  # Run demo twice to verify reproducibility; run other datasets repeated_times times.
  rt = if (dataset == "demo") 2 else repeated_times
  
  for (rep_time in seq_len(rt)) {
    start_time = Sys.time()
    
    # Run SCENIC
    
    # Step 1: initialize SCENIC options.
    # The first call errors because the motif annotation table is not loaded yet;
    # this is expected, and execution continues.
    try({
      scenicOptions = initializeScenic(
        org = ifelse(org == "human", "hgnc", "mgi"),
        dbDir = paste0(od, "/3-benchmark/5-SCENIC/cisTarget_", org), 
        nCores = n_cores,
        dbIndexCol = "genes"
      )
    }, silent = FALSE)
    
    # Provide the motif annotation object under the name initializeScenic expects.
    if (org == "human") {
      motifAnnotations_hgnc = motifAnnotations
    } else {
      motifAnnotations_mgi = motifAnnotations
    }
    
    scenicOptions = initializeScenic(
      org = ifelse(org == "human", "hgnc", "mgi"),
      dbDir = paste0(od, "/3-benchmark/5-SCENIC/cisTarget_", org), 
      nCores = n_cores,
      dbIndexCol = "genes"
    )
    
    # Step 2: co-expression network.
    time1 = Sys.time()
    genesKept = geneFiltering(exprMat, scenicOptions)
    time2 = Sys.time(); time_geneFiltering = format(time2 - time1)
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", repeated_times, "] Run time of geneFiltering is ", time_geneFiltering, ".")

    exprMat_filtered = exprMat[genesKept, ]
    
    time1 = Sys.time()
    runCorrelation(exprMat_filtered, scenicOptions)
    time2 = Sys.time(); time_runCorrelation = format(time2 - time1)
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", repeated_times, "] Run time of runCorrelation is ", time_runCorrelation, ".")

    exprMat_filtered_log = log2(exprMat_filtered + 1)
    
    time1 = Sys.time()
    runGenie3(exprMat_filtered_log, scenicOptions)
    time2 = Sys.time(); time_runGenie3 = format(time2 - time1)
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", repeated_times, "] Run time of runGenie3 is ", time_runGenie3, ".")

    # Step 3: build motif-supported regulons and score the GRN.
    exprMat_log = log2(exprMat+1)
    scenicOptions@settings$dbs = scenicOptions@settings$dbs["10kb"]
    
    time1 = Sys.time()
    scenicOptions = runSCENIC_1_coexNetwork2modules(scenicOptions)
    time2 = Sys.time(); time_runSCENIC_1 = format(time2 - time1)
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", repeated_times, "] Run time of runSCENIC_1_coexNetwork2modules is ", time_runSCENIC_1, ".")

    time1 = Sys.time()
    scenicOptions = runSCENIC_2_createRegulons(scenicOptions, coexMethod = c("top5perTarget"))
    time2 = Sys.time(); time_runSCENIC_2 = format(time2 - time1)
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", repeated_times, "] Run time of runSCENIC_2_createRegulons is ", time_runSCENIC_2, ".")

    # Read the high-confidence regulon targets.
    outDF = as.data.frame(data.table::fread("./output/Step2_regulonTargetsInfo.tsv", stringsAsFactors = FALSE, check.names = FALSE))
    outDF = unique(outDF[, c("TF", "gene", "highConfAnnot", "CoexWeight")])
    outDF = outDF[outDF$highConfAnnot == TRUE, c("TF", "gene", "CoexWeight")]
    colnames(outDF) = c("TF", "TG", "weight")
    outDF = outDF[with(outDF, order(-weight)), ]
    outDF = outDF[!is.na(outDF$weight), ]
    outDF = outDF[outDF$TF %in% TFs, ]
    outDF = outDF[outDF$TF != outDF$TG, ]
    
    # The mouse ground truth uses uppercase symbols; restore that capitalization.
    if (org == "mouse") {
      outDF$TF = toupper(outDF$TF)
      outDF$TG = toupper(outDF$TG)
    }
    
    end_time = Sys.time()
    runtime = format(end_time - start_time)
    message("[Benchmark - ", method, " - ", dataset, "] Run count: ", rep_time, "/", repeated_times, ", run time: ", runtime, ".")
    
    # Store GRN results and runtime for this replicate
    results_SCENIC[[rep_time]] = list(GRN = outDF, time = runtime)
  }
  
  # --- Runtime statistics calculation ---
  # Time unit conversion factors (base unit: seconds)
  u = c(secs = 1, mins = 60, hours = 3600, days = 86400)
  s = sapply(results_SCENIC, `[[`, "time")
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
  qs2::qs_save(results_SCENIC, "results_SCENIC.qs2")
  
  # On demo, compare the two runs. Agreement indicates a stable solution, 
  # so later datasets need only one run; otherwise keep repeated runs. 
  if (dataset == "demo") {
    GRN1 = results_SCENIC[[1]][["GRN"]]
    GRN2 = results_SCENIC[[2]][["GRN"]]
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
results_SCENIC_all = list()
for (dataset in datasets) {
  wd = paste0(od, "3-benchmark/5-", method, "/", dataset)
  results_SCENIC_all[[dataset]] = qs2::qs_read(paste0(wd, "/results_SCENIC.qs2"))
}
