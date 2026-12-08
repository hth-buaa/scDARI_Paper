##################################################
#                                                #
#  GRN Benchmark Evaluation & Visualization      #
#  (scDARI paper; revised, vectorized, parallel) #
#                                                #
##################################################

# Metrics at a glance:
#   AUPRC/AUROC - edge ranking quality against the ground truth (higher = better).
#   EPR         - enrichment of true edges among the top-K predictions vs random.
#   Motif/path  - network structure and shortest-path distance of false positives.
#   Jaccard/Spearman - across-run stability of edge sets and weights.

# R implementation of evaluator and visualizer based on BEELINE for multiple GRN
# inference methods, across multiple datasets and replicate runs.

# Workflow:
#   A. Environment setup & path configuration
#   B. Generic utility functions (standardization, AUC metrics,
#      vectorized sparse motif counting, Borda aggregation)
#   C. Ground truth construction/caching + per-dataset evaluation
#   D. Loop over datasets and aggregate cross-dataset results
#   E. Visualization: per-dataset boxplots + summary heatmaps

# Inputs:
#   - Qsave files of GRN inference results from each method/dataset
#   - Ground truth ChIP-seq network CSV files
# Outputs:
#   - Evaluation result tables (CSV) and serialized data (qsave / rds)
#   - Boxplots and summary heatmaps (PNG)



# ==============================================================================
# A. Environment Setup & Path Configuration
# ==============================================================================
options(stringsAsFactors = FALSE)

library(data.table)
library(igraph)
library(ggplot2)

# Single-thread data.table: parallelism is handled by multi-process mclapply,
# so OpenMP threads are disabled to avoid over-subscription.
data.table::setDTthreads(1L)

# Prefer qs2 for serialization; fall back to base readRDS/saveRDS if unavailable.
# Results are identical; only compression and I/O speed differ.
has_qs = requireNamespace("qs2", quietly = TRUE)
load_obj = function(path) if (has_qs) qs2::qs_read(path) else readRDS(path)
save_obj = function(obj, path) if (has_qs) qs2::qs_save(obj, path) else saveRDS(obj, path)
if (!has_qs) message("[Setup] qs2 not found; using base::readRDS/saveRDS.")

# Root project directory; override with the SCDARI_OD environment variable.
od = Sys.getenv("SCDARI_OD", "")
if (!nzchar(od)) od = "/mnt/i/scDARI_Paper/"
if (!endsWith(od, "/")) od = paste0(od, "/")
message("[Setup] Root directory od = ", od)
# [Setup] Root directory od = /mnt/i/scDARI_Paper/

# Methods and datasets to evaluate
methods = c("ppcor", "LEAP", "SCODE", "SILGGM", "SCENIC", "scDARI")
methods_seq = c("1-ppcor", "2-LEAP", "3-SCODE", "4-SILGGM", "5-SCENIC", "6-scDARI")

# Uncomment to restrict the run for quick testing.
# methods = c("scDARI"); methods_seq = c("6-scDARI")

names(methods) = methods_seq
# Lookup table: method name -> numbered folder prefix (e.g. ppcor -> 1-ppcor).
method_folder = setNames(methods_seq, methods)

datasets = c("hEPG", "hESC", "mDC", "mESC")

# Uncomment to restrict datasets for quick testing.
# datasets = c("demo", "hEPG")

# Build the result file path for a method/dataset.
# m: method name; ms: method -> folder prefix lookup.
method_result_path = function(m, ds, od, ms) {
  paste0(od, "3-benchmark/", ms[[m]], "/", ds, "/results_", m, if (has_qs) ".qs2" else ".rds")
}

# List the GRN result paths for all method/dataset combinations.
GRN_files = with(expand.grid(ds = datasets, m = methods, stringsAsFactors = FALSE),
                 paste0(od, "3-benchmark/", method_folder[m], "/", ds, "/results_", m,
                        if (has_qs) ".qs2" else ".rds"))
message(
  "GRN infer result files:\n",
  paste0(GRN_files, ifelse(seq_along(GRN_files) < length(GRN_files), ",\n", "."), collapse = "")
)
# GRN infer result files:
# /mnt/i/scDARI_Paper/3-benchmark/1-ppcor/hEPG/results_ppcor.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/1-ppcor/hESC/results_ppcor.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/1-ppcor/mDC/results_ppcor.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/1-ppcor/mESC/results_ppcor.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/2-LEAP/hEPG/results_LEAP.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/2-LEAP/hESC/results_LEAP.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/2-LEAP/mDC/results_LEAP.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/2-LEAP/mESC/results_LEAP.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/3-SCODE/hEPG/results_SCODE.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/3-SCODE/hESC/results_SCODE.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/3-SCODE/mDC/results_SCODE.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/3-SCODE/mESC/results_SCODE.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/4-SILGGM/hEPG/results_SILGGM.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/4-SILGGM/hESC/results_SILGGM.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/4-SILGGM/mDC/results_SILGGM.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/4-SILGGM/mESC/results_SILGGM.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/5-SCENIC/hEPG/results_SCENIC.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/5-SCENIC/hESC/results_SCENIC.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/5-SCENIC/mDC/results_SCENIC.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/5-SCENIC/mESC/results_SCENIC.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/6-scDARI/hEPG/results_scDARI.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/6-scDARI/hESC/results_scDARI.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/6-scDARI/mDC/results_scDARI.qs2,
# /mnt/i/scDARI_Paper/3-benchmark/6-scDARI/mESC/results_scDARI.qs2.

# Ground truth file paths, named by dataset
gt_files = setNames(
  paste0(od, "1-ground_truth/", datasets, "-ChIP-seq-network.csv"),
  datasets
)
message(
  "Ground truth files:\n",
  paste0(gt_files, c(rep(",\n", length(gt_files)-1), "."), collapse = "")
)
# Ground truth files:
# /mnt/i/scDARI_Paper/1-ground_truth/hEPG-ChIP-seq-network.csv,
# /mnt/i/scDARI_Paper/1-ground_truth/hESC-ChIP-seq-network.csv,
# /mnt/i/scDARI_Paper/1-ground_truth/mDC-ChIP-seq-network.csv,
# /mnt/i/scDARI_Paper/1-ground_truth/mESC-ChIP-seq-network.csv.

# If TRUE, keep only positive-weight edges for evaluation
# (required for rank-based metrics where un-predicted edges = score 0)
keep_positive_only = TRUE

# Toggle Borda consensus aggregation (does not affect core evaluation)
run_borda = FALSE

# Ground truth cache directory and overwrite flag
eval_dir = paste0(od, "3-benchmark/7-evaluation/")
message("Evaluation file: ", eval_dir, ".")
# Evaluation file: /mnt/i/scDARI_Paper/3-benchmark/7-evaluation/.

dir.create(eval_dir, showWarnings = TRUE, recursive = TRUE)
overwrite_gt = FALSE # TRUE: recompute and overwrite cache; FALSE: reuse existing cache if available

# Worker count: physical cores minus one by default; override with SCDARI_CORES.
# Motif self-joins can be memory-heavy, so lower this value (e.g. 32) if needed.
mc_cores = suppressWarnings(as.integer(Sys.getenv("SCDARI_CORES", "")))
if (is.na(mc_cores) || mc_cores <= 0) {
  mc_cores = max(1L, parallel::detectCores(logical = FALSE) - 1L)
}
message("[Setup] Workers mc_cores = ", mc_cores,
        " (physical cores = ", parallel::detectCores(logical = FALSE), ")")
# [Setup] Workers mc_cores = 78 (physical cores = 79)

# Above this G, skip the GxG all-pairs distance matrix (G^2 memory) and compute
# distances only for the unique endpoints of false-positive edges.
full_dist_maxG = 6000L

# Output directory for plots
plot_dir = paste0(eval_dir, "plots")
message("Evaluation plot directory: ", plot_dir, ".")
dir.create(plot_dir, showWarnings = TRUE, recursive = TRUE)

# Parallel lapply with serial fallback and child-error capture.
mclapply_safe = function(X, FUN, mc_cores, ...) {
  if (is.null(mc_cores) || mc_cores <= 1L || length(X) <= 1L) {
    res = lapply(X, FUN, ...)
  } else {
    res = parallel::mclapply(X, FUN, ..., mc.cores = min(mc_cores, length(X)),
                             mc.preschedule = TRUE)
  }
  for (i in seq_along(res)) {
    if (inherits(res[[i]], "try-error") || inherits(res[[i]], "error")) {
      stop("Parallel task ", i, " failed: ", as.character(res[[i]]), call. = FALSE)
    }
  }
  res
}



# ==============================================================================
# B. Generic Utility Functions (dataset-independent)
# ==============================================================================
# ---- Input: auto-detect GRN column names ----
# Accepts TF/TG or Gene1/Gene2 naming plus common weight-column names.
# Returns c(TF, TG, weight) holding the actual column names.
resolve_grn_columns = function(df) {
  cn = names(df)
  pick = function(cands) {
    hit = cands[cands %in% cn]
    if (length(hit)) hit[1] else NA_character_
  }
  tf = pick(c("TF", "tf", "Gene1", "gene1", "Regulator", "regulator",
              "Source", "source", "from"))
  tg = pick(c("TG", "tg", "Gene2", "gene2", "Target", "target", "to"))
  w  = pick(c("weight", "Weight", "EdgeWeight", "edgeWeight", "edge_weight",
              "score", "Score", "cor", "corr", "correlation", "importance", "value"))
  if (is.na(tf) || is.na(tg) || is.na(w)) {
    stop("Unrecognized GRN columns (need TF/target/weight); got: ",
         paste(cn, collapse = ", "))
  }
  c(TF = tf, TG = tg, weight = w)
}

# Read audit for one result file: columns, rows, weight range, sign/NA counts,
# self-loops and duplicate edges.
audit_grn = function(m, ds, rp, raw_df) {
  cc = resolve_grn_columns(raw_df)
  g1 = as.character(raw_df[[cc["TF"]]])
  g2 = as.character(raw_df[[cc["TG"]]])
  w  = suppressWarnings(as.numeric(raw_df[[cc["weight"]]]))
  sprintf("[Read] %-7s %-4s run%-2d cols=[%s,%s,%s] rows=%d | weight[min=%g,max=%g] >0:%d =0:%d <0:%d NA:%d | self-loop:%d dup:%d",
          m, ds, rp, cc["TF"], cc["TG"], cc["weight"], length(w),
          if (all(is.na(w))) NA_real_ else min(w, na.rm = TRUE),
          if (all(is.na(w))) NA_real_ else max(w, na.rm = TRUE),
          sum(w > 0,  na.rm = TRUE), sum(w == 0, na.rm = TRUE),
          sum(w < 0,  na.rm = TRUE), sum(is.na(w)),
          sum(g1 == g2, na.rm = TRUE),
          sum(duplicated(paste(g1, g2, sep = "->"))))
}

# Standardize raw GRN output to a common format:
#   - Columns: Gene1 (regulator), Gene2 (target), weight
#   - Drop self-loops (Gene1 != Gene2), keep positive weights only, order by
#     abs(weight) descending, and keep the strongest edge per gene pair.
#   - Robustness extras (auto column names, NA removal, empty-table return) do
#     not change this definition.
standardize_grn = function(df, keep_positive_only) {
  empty = data.table(Gene1 = character(0), Gene2 = character(0), weight = numeric(0))
  if (is.null(df) || NROW(df) == 0) return(empty)
  cc = resolve_grn_columns(df)
  d = data.table(Gene1 = as.character(df[[cc["TF"]]]),
                 Gene2 = as.character(df[[cc["TG"]]]),
                 weight = suppressWarnings(as.numeric(df[[cc["weight"]]])))
  d = d[!is.na(Gene1) & !is.na(Gene2) & !is.na(weight)]
  d = d[Gene1 != Gene2]                       # drop self-loops
  if (keep_positive_only) d = d[weight > 0]
  if (nrow(d) == 0) return(empty)
  d[, abs_w := abs(weight)]
  setorder(d, -abs_w)
  d = d[!duplicated(d, by = c("Gene1", "Gene2"))]  # keep strongest per pair
  d[, abs_w := NULL]
  setcolorder(d, c("Gene1", "Gene2", "weight"))
  d[]
}

# Load and standardize all results for a method across datasets.
# On-disk structure: list(rep1 = list(GRN, time), rep2 = ...); deterministic
# methods have length 1, SCODE has length 10.
load_method_results = function(m, datasets, method_result_path, keep_positive_only, od, ms) {
  out = list()
  for (ds in datasets) {
    pth = method_result_path(m, ds, od, ms)
    if (!file.exists(pth)) stop("Method result file not found: ", pth)
    raw = load_obj(pth)
    # Wrap into a replicate list if a single run is not already nested.
    if (!is.null(raw$GRN)) raw = list(raw)
    if (!is.list(raw)) stop("Unexpected result structure (replicate list): ", pth)
    out[[ds]] = lapply(seq_along(raw), function(rp) {
      rep = raw[[rp]]
      if (is.null(rep$GRN)) stop("Missing $GRN field: ", pth, " run", rp)
      message(audit_grn(m, ds, rp, rep$GRN))
      list(GRN = standardize_grn(rep$GRN, keep_positive_only),
           time = rep$time)
    })
  }
  out
}

# Load all results for all methods into a nested list: method -> dataset -> replicate
t1 = Sys.time()
all_results = setNames(
  lapply(
    as.character(methods), load_method_results,
    datasets = datasets,
    method_result_path = method_result_path,
    keep_positive_only = keep_positive_only,
    od = od,
    ms = method_folder
  ),
  as.character(methods)
)
t2 = Sys.time(); message("Load GRN result time: ", format(t2 - t1), ".")
# [Read] ppcor   hEPG run1  cols=[TF,TG,weight] rows=12824730 | weight[min=-0.736349,max=0.28466] >0:6413096 =0:0 <0:6411634 NA:0 | self-loop:0 dup:0
# [Read] ppcor   hESC run1  cols=[TF,TG,weight] rows=26461129 | weight[min=-1,max=0.594857] >0:13416466 =0:0 <0:13044663 NA:0 | self-loop:0 dup:0
# [Read] ppcor   mDC  run1  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.903253,max=0.657687] >0:2416935 =0:0 <0:2176005 NA:0 | self-loop:0 dup:0
# [Read] ppcor   mESC run1  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.737311,max=0.405613] >0:6761862 =0:0 <0:6787130 NA:0 | self-loop:0 dup:0
# [Read] LEAP    hEPG run1  cols=[TF,TG,weight] rows=12819155 | weight[min=-0.911975,max=0.961537] >0:7024016 =0:0 <0:5795139 NA:0 | self-loop:0 dup:0
# [Read] LEAP    hESC run1  cols=[TF,TG,weight] rows=25884141 | weight[min=-0.844506,max=1] >0:15164592 =0:0 <0:10719549 NA:0 | self-loop:0 dup:0
# [Read] LEAP    mDC  run1  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.659271,max=0.841553] >0:3799210 =0:0 <0:793730 NA:0 | self-loop:0 dup:0
# [Read] LEAP    mESC run1  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.941733,max=0.955458] >0:7339842 =0:0 <0:6209150 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hEPG run1  cols=[TF,TG,weight] rows=12824730 | weight[min=-0.139548,max=0.202087] >0:6475717 =0:0 <0:6349013 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hEPG run2  cols=[TF,TG,weight] rows=12824730 | weight[min=-0.149798,max=0.206644] >0:6492451 =0:0 <0:6332279 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hEPG run3  cols=[TF,TG,weight] rows=12824730 | weight[min=-0.152817,max=0.201395] >0:6483631 =0:0 <0:6341099 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hEPG run4  cols=[TF,TG,weight] rows=12824730 | weight[min=-0.145248,max=0.203554] >0:6492420 =0:0 <0:6332310 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hEPG run5  cols=[TF,TG,weight] rows=12824730 | weight[min=-0.149381,max=0.210692] >0:6490285 =0:0 <0:6334445 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hEPG run6  cols=[TF,TG,weight] rows=12824730 | weight[min=-0.144602,max=0.203682] >0:6495969 =0:0 <0:6328761 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hEPG run7  cols=[TF,TG,weight] rows=12824730 | weight[min=-0.144954,max=0.20669] >0:6494034 =0:0 <0:6330696 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hEPG run8  cols=[TF,TG,weight] rows=12824730 | weight[min=-0.145193,max=0.201251] >0:6493265 =0:0 <0:6331465 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hEPG run9  cols=[TF,TG,weight] rows=12824730 | weight[min=-0.14522,max=0.200816] >0:6503232 =0:0 <0:6321498 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hEPG run10 cols=[TF,TG,weight] rows=12824730 | weight[min=-0.13518,max=0.193402] >0:6488679 =0:0 <0:6336051 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hESC run1  cols=[TF,TG,weight] rows=26461129 | weight[min=-0.0462041,max=0.0438651] >0:13573410 =0:0 <0:12887719 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hESC run2  cols=[TF,TG,weight] rows=26461129 | weight[min=-0.0445776,max=0.0423463] >0:13572595 =0:0 <0:12888534 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hESC run3  cols=[TF,TG,weight] rows=26461129 | weight[min=-0.0448953,max=0.0423694] >0:13610186 =0:0 <0:12850943 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hESC run4  cols=[TF,TG,weight] rows=26461129 | weight[min=-0.0412077,max=0.04098] >0:13638882 =0:0 <0:12822247 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hESC run5  cols=[TF,TG,weight] rows=26461129 | weight[min=-0.0457312,max=0.0435379] >0:13555645 =0:0 <0:12905484 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hESC run6  cols=[TF,TG,weight] rows=26461129 | weight[min=-0.0441271,max=0.0409896] >0:13599764 =0:0 <0:12861365 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hESC run7  cols=[TF,TG,weight] rows=26461129 | weight[min=-0.0420793,max=0.0413798] >0:13636322 =0:0 <0:12824807 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hESC run8  cols=[TF,TG,weight] rows=26461129 | weight[min=-0.0412639,max=0.0415574] >0:13573152 =0:0 <0:12887977 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hESC run9  cols=[TF,TG,weight] rows=26461129 | weight[min=-0.0460025,max=0.0468547] >0:13591982 =0:0 <0:12869147 NA:0 | self-loop:0 dup:0
# [Read] SCODE   hESC run10 cols=[TF,TG,weight] rows=26461129 | weight[min=-0.04398,max=0.0403439] >0:13567189 =0:0 <0:12893940 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mDC  run1  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.213738,max=0.2532] >0:2295428 =0:0 <0:2297512 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mDC  run2  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.197298,max=0.229391] >0:2289282 =0:0 <0:2303658 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mDC  run3  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.191673,max=0.24119] >0:2288444 =0:0 <0:2304496 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mDC  run4  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.186774,max=0.227272] >0:2285443 =0:0 <0:2307497 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mDC  run5  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.195069,max=0.24649] >0:2287931 =0:0 <0:2305009 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mDC  run6  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.215595,max=0.294816] >0:2299976 =0:0 <0:2292964 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mDC  run7  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.213614,max=0.254733] >0:2290186 =0:0 <0:2302754 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mDC  run8  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.201827,max=0.263825] >0:2287875 =0:0 <0:2305065 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mDC  run9  cols=[TF,TG,weight] rows=4592940 | weight[min=-0.210306,max=0.253137] >0:2299792 =0:0 <0:2293148 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mDC  run10 cols=[TF,TG,weight] rows=4592940 | weight[min=-0.189125,max=0.24482] >0:2290684 =0:0 <0:2302256 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mESC run1  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.193226,max=0.183832] >0:5783513 =0:0 <0:7765479 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mESC run2  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.193148,max=0.177199] >0:5711535 =0:0 <0:7837457 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mESC run3  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.1894,max=0.181523] >0:5587351 =0:0 <0:7961641 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mESC run4  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.194009,max=0.165523] >0:5725810 =0:0 <0:7823182 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mESC run5  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.190272,max=0.178566] >0:5740517 =0:0 <0:7808475 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mESC run6  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.190587,max=0.177238] >0:5704113 =0:0 <0:7844879 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mESC run7  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.198752,max=0.191742] >0:5677563 =0:0 <0:7871429 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mESC run8  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.191872,max=0.171214] >0:5711939 =0:0 <0:7837053 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mESC run9  cols=[TF,TG,weight] rows=13548992 | weight[min=-0.184373,max=0.175637] >0:5742882 =0:0 <0:7806110 NA:0 | self-loop:0 dup:0
# [Read] SCODE   mESC run10 cols=[TF,TG,weight] rows=13548992 | weight[min=-0.186184,max=0.161796] >0:5692733 =0:0 <0:7856259 NA:0 | self-loop:0 dup:0
# [Read] SILGGM  hEPG run1  cols=[TF,TG,weight] rows=159 | weight[min=0.177497,max=0.8248] >0:159 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] SILGGM  hESC run1  cols=[TF,TG,weight] rows=2797 | weight[min=0.105652,max=0.860548] >0:2797 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] SILGGM  mDC  run1  cols=[TF,TG,weight] rows=658 | weight[min=0.172735,max=0.427816] >0:658 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] SILGGM  mESC run1  cols=[TF,TG,weight] rows=236 | weight[min=0.163983,max=0.598937] >0:236 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] SCENIC  hEPG run1  cols=[TF,TG,weight] rows=161 | weight[min=0.00356008,max=0.0674301] >0:161 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] SCENIC  hESC run1  cols=[TF,TG,weight] rows=329 | weight[min=0.00244418,max=0.0600029] >0:329 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] SCENIC  mDC  run1  cols=[TF,TG,weight] rows=677 | weight[min=0.00769669,max=0.100495] >0:677 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] SCENIC  mESC run1  cols=[TF,TG,weight] rows=655 | weight[min=0.00353858,max=0.0530246] >0:655 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] scDARI  hEPG run1  cols=[TF,TG,weight] rows=1980694 | weight[min=0.0373683,max=0.994998] >0:1980694 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] scDARI  hESC run1  cols=[TF,TG,weight] rows=4079337 | weight[min=0.0191198,max=0.999331] >0:4079337 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] scDARI  mDC  run1  cols=[TF,TG,weight] rows=944371 | weight[min=0.0655687,max=0.798234] >0:944371 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# [Read] scDARI  mESC run1  cols=[TF,TG,weight] rows=2302292 | weight[min=0.0341808,max=0.990526] >0:2302292 =0:0 <0:0 NA:0 | self-loop:0 dup:0
# Load GRN result time: 26.35812 mins.

# Verify replicate counts: deterministic methods = 1, SCODE = 10.
for (m in as.character(methods)) {
  reps = lengths(all_results[[m]])
  message(sprintf("[Structure] %-7s replicates: %s", m,
                  paste(sprintf("%s=%d", datasets, reps[datasets]), collapse = ", ")))
}
# [Structure] ppcor   replicates: hEPG=1, hESC=1, mDC=1, mESC=1
# [Structure] LEAP    replicates: hEPG=1, hESC=1, mDC=1, mESC=1
# [Structure] SCODE   replicates: hEPG=10, hESC=10, mDC=10, mESC=10
# [Structure] SILGGM  replicates: hEPG=1, hESC=1, mDC=1, mESC=1
# [Structure] SCENIC  replicates: hEPG=1, hESC=1, mDC=1, mESC=1
# [Structure] scDARI  replicates: hEPG=1, hESC=1, mDC=1, mESC=1

# Parse runtime into numeric seconds. Accepts difftime, numeric seconds, or a
# "X secs/mins/..." string.
parse_time_sec = function(x) {
  if (is.null(x)) return(NA_real_)
  if (inherits(x, "difftime")) return(as.numeric(x, units = "secs"))
  if (is.numeric(x)) return(as.numeric(x))
  s = as.character(x)
  v = suppressWarnings(as.numeric(sub("\\s+.*$", "", s)))
  u = sub("^.*\\s+", "", s)
  mult = c(secs = 1, sec = 1, second = 1, seconds = 1,
           mins = 60, min = 60, minute = 60, minutes = 60,
           hours = 3600, hour = 3600,
           days = 86400, day = 86400,
           weeks = 604800, week = 604800)
  key = tolower(u)
  if (!(key %in% names(mult))) return(NA_real_)
  as.numeric(v * mult[[key]])
}

# Compute Area Under Curve using the trapezoidal rule
trap_auc = function(x, y) {
  o = order(x); x = x[o]; y = y[o]
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}


# ---- B.1 AUPRC / AUROC (reduced-point; one ranking yields both) ----
# Values are taken only at score change points, which is identical to scoring all
# N possible edges with unpredicted edges at score 0.
#   lab   : 0/1 labels (1 = true edge), positive-weight edges only
#   score : predicted weights, same order as lab
#   P     : number of true edges (k_ref)
#   N     : total possible directed edges G*(G-1)
# All unpredicted edges form a final score-0 tie block, ending at
# (recall=1, precision=P/N) and (fpr=1, tpr=1).
# Returns c(AUPRC, AUROC).
calc_pr_roc = function(lab, score, P, N) {
  o = order(score, decreasing = TRUE)
  so = score[o]; lo = lab[o]

  ge = which(c(diff(so), -1) != 0)        # last index of each score tie block
  tp = cumsum(lo)[ge]; fp = ge - tp
  Neg = N - P

  recall = c(0, tp / P, 1)
  precision = c(1, tp / (tp + fp), P / N)
  fpr = c(0, fp / Neg, 1)
  tpr = c(0, tp / P, 1)

  c(AUPRC = trap_auc(recall, precision),
    AUROC = trap_auc(fpr, tpr))
}


# ---- B.2 Vectorized Sparse Motif Counting ----
# Counts three directed motifs via integer edge keys and a self-join that
# enumerates 2-step paths. from_idx/to_idx are 1-based vertex indices.
# Returns c(MI, FBL, FFL):
#   MI : mutual edges (i<->j), one per pair (reverse hits / 2)
#   FBL: 3-node feedback loop i->j->k->i, one per loop (closures / 3)
#   FFL: feed-forward loop i->j->k with i->k, one per directed triple
motif_counts_sparse = function(from_idx, to_idx, G) {
  k = length(from_idx)
  if (k == 0) return(c(MI = 0, FBL = 0, FFL = 0))

  f = as.integer(from_idx); t = as.integer(to_idx)
  # Treat as a simple directed graph: drop self-loops and keep one edge per gene
  # pair so duplicate weights cannot inflate the counts.
  off = f != t
  edg = unique(data.table(i = f[off], j = t[off]))
  f = edg$i; t = edg$j
  if (length(f) == 0) return(c(MI = 0, FBL = 0, FFL = 0))

  # Use double keys so (f-1)*G+t does not overflow 32-bit integers for large G.
  keys = (f - 1) * G + t
  rev_keys = (t - 1) * G + f
  MI = sum(rev_keys %in% keys) / 2

  # Enumerate 2-step paths i->j->k by self-joining on the middle node j.
  E1 = edg
  E2 = data.table(j = f, k = t)
  W = merge(E1, E2, by = "j", allow.cartesian = TRUE)

  # FBL: k->i closes the loop; each triangle is hit by 3 paths, hence /3.
  close_fbl = (W$k - 1) * G + W$i
  FBL = sum(close_fbl %in% keys) / 3

  # FFL: i->k closes the feed-forward loop; each triple is counted once.
  close_ffl = (W$i - 1) * G + W$k
  FFL = sum(close_ffl %in% keys)

  c(MI = MI, FBL = FBL, FFL = FFL)
}


# ---- B.3 Borda Consensus Aggregation (optional) ----
calc_borda = function(run) {
  all_edges = sort(unique(unlist(lapply(run, function(d) {
    paste(d$Gene1, d$Gene2, sep = "->")
  }))))
  n_total = length(all_edges)
  if (n_total == 0) return(NULL)

  score_mat = matrix(0, n_total, length(run),
                     dimnames = list(all_edges, names(run)))

  for (algo in names(run)) {
    d = run[[algo]]
    d$edge = paste(d$Gene1, d$Gene2, sep = "->")
    d = d[order(-d$weight, d$edge)]
    n_algo = nrow(d)
    ranks = setNames(seq_len(n_algo), d$edge)
    score_mat[names(ranks), algo] = n_total - ranks + 1
    absent = setdiff(all_edges, d$edge)
    score_mat[absent, algo] = n_total - n_algo
  }

  agg = list(BORDA = rowMeans(score_mat),
             mBORDA = apply(score_mat, 1, median),
             sBORDA = apply(score_mat, 1, min),
             smBORDA = apply(score_mat, 1, max))

  normalize = function(x) {
    if (max(x) == min(x)) {
      rep(0, length(x))
    } else {
      (x - min(x)) / (max(x) - min(x))
    }
  }

  out = data.frame(edge = all_edges, lapply(agg, normalize))
  out[order(-out$BORDA), ]
}



# ==============================================================================
# C. Ground Truth Construction / Caching & Per-Dataset Evaluation
# ==============================================================================
# ---- C.1 Ground Truth Cache Path & Builder ----
gt_cache_path = function(eval_dir, ds) {
  paste0(eval_dir, "ground_truth_", ds, if (has_qs) ".qs2" else ".rds")
}

# Add derived fields needed here (integer edge keys, TF indices, all-pairs
# distance matrix) to new or older cached ground-truth objects.
augment_gt = function(gt) {
  augmented = FALSE
  if (is.null(gt$true_keys) || is.null(gt$tf_idx)) {
    gi = match(gt$gt_df$Gene1, gt$gt_genes)
    gj = match(gt$gt_df$Gene2, gt$gt_genes)
    gt$true_keys = (gi - 1) * gt$G + gj
    gt$tf_idx = match(gt$tf_gene_set, gt$gt_genes)
    augmented = TRUE
  }
  if (is.null(gt$dist_full)) {
    if (gt$G <= full_dist_maxG) {
      # Rows/columns follow gt_genes, so index directly by (fi, ti) positions.
      gt$dist_full = distances(gt$ref_graph, mode = "out")
    } else {
      gt$dist_full = NULL
    }
    augmented = TRUE
  }
  attr(gt, "augmented") = augmented
  gt
}

# Build ground truth data structure for a dataset and cache to disk.
build_ground_truth = function(ds, eval_dir, overwrite = FALSE, gt_files) {
  path = gt_cache_path(eval_dir, ds)
  if (!overwrite && file.exists(path)) {
    message("[GroundTruth] ", ds, ": cache found, loading from file.")
    gt = load_obj(path)
    gt0 = gt
    gt = augment_gt(gt)
    if (isTRUE(attr(gt, "augmented"))) {
      attr(gt, "augmented") = NULL
      save_obj(gt, path)
      message("[GroundTruth] ", ds, ": derived fields added and cache updated.")
    }
    return(gt)
  }
  message("[GroundTruth] ", ds, ": building ground truth (run once).")

  gt_raw = fread(gt_files[ds])
  gt_df = unique(gt_raw[Gene1 != Gene2, .(Gene1, Gene2)])

  gt_genes = sort(unique(c(gt_df$Gene1, gt_df$Gene2)))
  G = length(gt_genes)

  gi = match(gt_df$Gene1, gt_genes)
  gj = match(gt_df$Gene2, gt_genes)
  true_edge_set = paste(gt_df$Gene1, gt_df$Gene2, sep = "->")
  true_keys = (gi - 1) * G + gj
  k_ref = length(true_edge_set)

  N = G * (G - 1)
  random_baseline = k_ref / N

  tf_gene_set = unique(gt_df$Gene1)
  n_tf_gt = length(tf_gene_set)
  tf_idx = match(tf_gene_set, gt_genes)
  epr_random_precision = k_ref / (n_tf_gt * (G - 1))

  ref_motifs = motif_counts_sparse(gi, gj, G)
  ref_graph = graph_from_data_frame(gt_df, directed = TRUE, vertices = gt_genes)
  dist_full = if (G <= full_dist_maxG) distances(ref_graph, mode = "out") else NULL

  cache = list(
    dataset = ds,
    gt_df = gt_df,
    gt_genes = gt_genes,
    G = G,
    true_edge_set = true_edge_set,
    true_keys = true_keys,
    k_ref = k_ref,
    N = N,
    random_baseline = random_baseline,
    tf_gene_set = tf_gene_set,
    tf_idx = tf_idx,
    n_tf_gt = n_tf_gt,
    epr_random_precision = epr_random_precision,
    ref_motifs = ref_motifs,
    ref_graph = ref_graph,
    dist_full = dist_full
  )

  save_obj(cache, path)
  message("[GroundTruth] ", ds, ": cache saved to ", path,
          " (G=", G, ", k_ref=", k_ref, ")")
  cache
}

ensure_gt_cache = function(ds, eval_dir, gt_files) {
  have = exists("GT_CACHE", envir = .GlobalEnv) &&
    !is.null(get0("GT_CACHE", envir = .GlobalEnv)[[ds]])
  if (have) {
    gt = get0("GT_CACHE", envir = .GlobalEnv)[[ds]]
    return(augment_gt(gt))
  }
  path = gt_cache_path(eval_dir, ds)
  if (!file.exists(path)) {
    stop("Ground truth cache not found: ", path, ". Run build_ground_truth first.")
  }
  message("[GroundTruth] ", ds, ": loading from cache ", path)
  augment_gt(load_obj(path))
}

# Build (or load) ground truth cache for all datasets
t1 = Sys.time()
GT_CACHE = setNames(
  lapply(datasets, build_ground_truth,
         eval_dir = eval_dir, overwrite = overwrite_gt,
         gt_files = gt_files),
  datasets
)
t2 = Sys.time(); message("Load ground truth GRN time: ", format(t2 - t1), ".")
# [GroundTruth] hEPG: cache found, loading from file.
# [GroundTruth] hEPG: derived fields added and cache updated.
# [GroundTruth] hESC: cache found, loading from file.
# [GroundTruth] hESC: derived fields added and cache updated.
# [GroundTruth] mDC: cache found, loading from file.
# [GroundTruth] mDC: derived fields added and cache updated.
# [GroundTruth] mESC: cache found, loading from file.
# [GroundTruth] mESC: derived fields added and cache updated.
# Load ground truth GRN time: 2.714795 secs.


# ---- C.2 Per-Dataset Evaluation ----
# Restrict a standardized GRN to the ground-truth gene universe and encode it as
# integer edge keys, ordered by descending weight.
# Columns: fi = TF index, ti = target index, w = weight, key = (fi-1)*G+ti
prepare_run = function(grn, gt) {
  fi = match(grn$Gene1, gt$gt_genes)
  ti = match(grn$Gene2, gt$gt_genes)
  keep = !is.na(fi) & !is.na(ti)
  pr = data.table(fi = fi[keep], ti = ti[keep], w = as.numeric(grn$weight[keep]))
  if (nrow(pr) == 0) {
    pr[, key := numeric(0)]
    return(pr)
  }
  pr[, key := (fi - 1) * gt$G + ti]
  setorder(pr, -w)
  pr
}

# Edge keys of the top K ranked edges, including ties at K.
topk_keys = function(pr, K) {
  if (nrow(pr) == 0) return(numeric(0))
  k = min(nrow(pr), K)
  cutoff = pr$w[k]
  pr[w >= cutoff, key]
}

# EPR: among edges whose regulator is a ground-truth TF, take the top K (with
# ties) and divide their true-edge fraction by the random expected precision.
calc_epr = function(pr, gt) {
  tf_rows = which(pr$fi %in% gt$tf_idx)
  if (length(tf_rows) == 0) return(0)
  k = min(length(tf_rows), gt$k_ref)
  cutoff = pr$w[tf_rows[k]]
  sel = tf_rows[pr$w[tf_rows] >= cutoff]
  early = sum(pr$key[sel] %in% gt$true_keys) / length(sel)
  early / gt$epr_random_precision
}

# Shortest-path length distribution of false-positive edges in the ground-truth
# graph (2/3/4/5 steps, plus unreachable). Uses the precomputed all-pairs
# distance matrix; falls back to unique endpoints if the matrix is absent.
path_stats_for = function(top_fi, top_ti, top_key, gt) {
  n_pred = length(top_key)
  is_tp = top_key %in% gt$true_keys
  n_tp = sum(is_tp)
  fi = top_fi[!is_tp]; ti = top_ti[!is_tp]

  P2 = P3 = P4 = P5 = nopath = 0
  if (length(fi) > 0) {
    if (!is.null(gt$dist_full)) {
      plen = gt$dist_full[cbind(fi, ti)]
    } else {
      us = unique(fi); vs = unique(ti)
      dm = distances(gt$ref_graph, v = us, to = vs, mode = "out")
      plen = dm[cbind(match(fi, us), match(ti, vs))]
    }
    P2 = sum(plen == 2); P3 = sum(plen == 3)
    P4 = sum(plen == 4); P5 = sum(plen == 5)
    nopath = sum(is.infinite(plen))
  }

  # Convert to numeric first: as.numeric() on an integer vector drops names.
  out = as.numeric(c(n_pred, n_tp, P2 + P3 + P4 + P5, nopath,
                     P2, P3, P4, P5))
  names(out) = c("numPred", "numTP", "numFP_withPath", "numFP_noPath",
                 "Path2", "Path3", "Path4", "Path5")
  out
}

# All metrics for one (method x replicate).
metrics_one = function(pr, m, rp, seconds, gt) {
  k_ref = gt$k_ref; N = gt$N
  ratio = function(mc) ifelse(gt$ref_motifs == 0, NA_real_, mc / gt$ref_motifs)

  # Empty prediction: PR reduces to random precision P/N, ROC to 0.5, others 0.
  if (nrow(pr) == 0) {
    mr = ratio(c(MI = 0, FBL = 0, FFL = 0))
    return(data.table(
      Run = paste0("run", rp), Algorithm = m,
      AUPRC = k_ref / N, AUROC = 0.5, EPR = 0,
      Motif_MI = mr["MI"], Motif_FBL = mr["FBL"], Motif_FFL = mr["FFL"],
      numTP = 0, numFP_withPath = 0, numFP_noPath = 0,
      Path2 = 0, Path3 = 0, Path4 = 0, Path5 = 0,
      seconds = seconds))
  }

  lab = as.integer(pr$key %in% gt$true_keys)
  auc = calc_pr_roc(lab, pr$w, k_ref, N)

  # Top-K subnetwork (with ties) for motif and path statistics.
  maxk = min(nrow(pr), k_ref)
  cutoff = pr$w[maxk]
  top = pr[w >= cutoff]

  mc = motif_counts_sparse(top$fi, top$ti, gt$G)
  mr = ratio(mc)
  ps = path_stats_for(top$fi, top$ti, top$key, gt)
  epr = calc_epr(pr, gt)

  data.table(
    Run = paste0("run", rp), Algorithm = m,
    AUPRC = auc["AUPRC"], AUROC = auc["AUROC"], EPR = epr,
    Motif_MI = mr["MI"], Motif_FBL = mr["FBL"], Motif_FFL = mr["FFL"],
    numTP = ps["numTP"], numFP_withPath = ps["numFP_withPath"],
    numFP_noPath = ps["numFP_noPath"],
    Path2 = ps["Path2"], Path3 = ps["Path3"], Path4 = ps["Path4"], Path5 = ps["Path5"],
    seconds = seconds
  )
}

# Jaccard index of two edge-key sets.
jaccard_num = function(x, y) {
  u = union(x, y)
  if (length(u) == 0) NA_real_ else length(intersect(x, y)) / length(u)
}

# Build a global-union, zero-filled wide matrix: rows are the union of edge keys
# across all runs, columns are runs, missing entries are 0. A pairwise union
# would add zero ties to both columns and change the rank constant of the zero
# block, so the global union is required for identical Spearman results.
build_wide_weights = function(prs) {
  key_lists = lapply(prs, `[[`, "key")
  w_lists = lapply(prs, `[[`, "w")
  u = sort(unique(unlist(key_lists)))
  M = matrix(0, length(u), length(prs))
  for (r in seq_along(prs)) M[match(key_lists[[r]], u), r] = w_lists[[r]]
  M
}

# Spearman correlation of two runs (two columns of the global-union matrix).
spearman_pair = function(M, i, j) {
  x = M[, i]; y = M[, j]
  if (max(x) == min(x) || max(y) == min(y)) return(NA_real_)
  suppressWarnings(cor(x, y, method = "spearman"))
}

# Summarize pairwise values into median and MAD, where MAD is the mean absolute
# deviation from the mean.
summarize_pairs = function(v) {
  v = v[!is.na(v)]
  if (length(v) == 0) return(c(Median = NA_real_, MAD = NA_real_))
  c(Median = median(v), MAD = mean(abs(v - mean(v))))
}

evaluate_dataset = function(ds, all_results, methods, mc_cores) {
  gt = ensure_gt_cache(ds, eval_dir, gt_files)
  message("[Eval] === Dataset ", ds, " (G=", gt$G, ", k_ref=", gt$k_ref,
          ", N=", gt$N, ") ===")

  # ---- Compress each method's own replicates into the GT gene universe ----
  n_rep = setNames(sapply(as.character(methods), function(m) length(all_results[[m]][[ds]])),
                   as.character(methods))
  message("[Eval] ", ds, " replicate counts: ",
          paste(sprintf("%s=%d", names(n_rep), n_rep), collapse = ", "))

  prep = setNames(lapply(as.character(methods), function(m) {
    lapply(all_results[[m]][[ds]], function(rep) prepare_run(rep$GRN, gt))
  }), as.character(methods))

  # ---- C.2.1 Parallel metrics for every (method x replicate) ----
  metric_jobs = unlist(lapply(as.character(methods), function(m) {
    lapply(seq_len(n_rep[[m]]), function(rp) {
      list(m = m, rp = rp,
           seconds = parse_time_sec(all_results[[m]][[ds]][[rp]]$time))
    })
  }), recursive = FALSE)

  metric_res = mclapply_safe(metric_jobs, function(j) {
    metrics_one(prep[[j$m]][[j$rp]], j$m, j$rp, j$seconds, gt)
  }, mc_cores = mc_cores)
  run_rows = rbindlist(metric_res)

  # ---- C.2.2 Across-replicate stability (replicates >= 2, e.g. SCODE; else NA) ----
  stab_methods = names(n_rep)[n_rep >= 2]

  # Top-K edge-key sets per run (for Jaccard).
  topk_sets = lapply(prep, function(reps) lapply(reps, topk_keys, K = gt$k_ref))
  # Global-union wide matrices for multi-replicate methods (for Spearman).
  wide_M = list()
  for (m in stab_methods) wide_M[[m]] = build_wide_weights(prep[[m]])

  stab_jobs = list()
  for (m in stab_methods) {
    prs = combn(n_rep[[m]], 2, simplify = FALSE)
    for (p in prs) stab_jobs[[length(stab_jobs) + 1]] =
      list(type = "jaccard", m = m, i = p[1], j = p[2])
    for (p in prs) stab_jobs[[length(stab_jobs) + 1]] =
      list(type = "spearman", m = m, i = p[1], j = p[2])
  }

  stability_table = data.table(
    Algorithm = as.character(methods),
    Jaccard_median = NA_real_, Jaccard_MAD = NA_real_,
    Spearman_median = NA_real_, Spearman_MAD = NA_real_
  )

  if (length(stab_jobs) > 0) {
    stab_res = mclapply_safe(stab_jobs, function(j) {
      v = if (j$type == "jaccard") {
        jaccard_num(topk_sets[[j$m]][[j$i]], topk_sets[[j$m]][[j$j]])
      } else {
        spearman_pair(wide_M[[j$m]], j$i, j$j)
      }
      data.table(Algorithm = j$m, type = j$type, value = v)
    }, mc_cores = mc_cores)
    stab_dt = rbindlist(stab_res)

    for (m in stab_methods) {
      jj = summarize_pairs(stab_dt[Algorithm == m & type == "jaccard", value])
      ss = summarize_pairs(stab_dt[Algorithm == m & type == "spearman", value])
      stability_table[Algorithm == m, `:=`(
        Jaccard_median = jj["Median"], Jaccard_MAD = jj["MAD"],
        Spearman_median = ss["Median"], Spearman_MAD = ss["MAD"])]
    }
  }

  run_rows = merge(run_rows, stability_table, by = "Algorithm", all.x = TRUE)

  # ---- C.2.3 Across-replicate median summary row ----
  numeric_cols = setdiff(names(run_rows), c("Run", "Algorithm"))
  median_rows = run_rows[, c(list(Run = "median"), lapply(.SD, median)),
                         by = Algorithm, .SDcols = numeric_cols]

  run_table = rbind(run_rows, median_rows, fill = TRUE)
  setorder(run_table, Algorithm, Run)

  # Optional Borda aggregation using each method's first replicate.
  Borda = if (run_borda) {
    consensus = setNames(lapply(as.character(methods), function(m) {
      all_results[[m]][[ds]][[1]]$GRN
    }), as.character(methods))
    calc_borda(consensus)
  } else NULL

  list(dataset = ds, random_baseline = gt$random_baseline,
       run_table = run_table, Borda = Borda)
}



# ==============================================================================
# D. Run Evaluation Across All Datasets & Aggregate Results
# ==============================================================================
# Two-level parallelism: datasets on the outer level, metric/stability tasks on
# the inner level. With one core it falls back to serial execution unchanged.
parallel_datasets = mc_cores > 1
n_ds_workers = if (parallel_datasets) min(length(datasets), mc_cores) else 1
inner_cores = max(1, floor(mc_cores / n_ds_workers))
message("[Eval] Topology: dataset workers = ", n_ds_workers,
        "; inner workers per dataset = ", inner_cores,
        " (core limit = ", mc_cores, ").")
# [Eval] Topology: dataset workers = 4; inner workers per dataset = 19 (core limit = 78).

t1 = Sys.time()
if (n_ds_workers > 1) {
  EVAL = mclapply_safe(datasets, function(ds)
    evaluate_dataset(ds, all_results = all_results, methods = methods,
                     mc_cores = inner_cores),
    n_ds_workers)
} else {
  EVAL = setNames(
    lapply(datasets, evaluate_dataset,
           all_results = all_results, methods = methods,
           mc_cores = inner_cores),
    datasets)
}
names(EVAL) = datasets
t2 = Sys.time(); message("[Eval] Evaluation time across datasets: ", format(t2 - t1))
# [Eval] Evaluation time across datasets: 9.210523 mins

# Stability self-check: SCODE must have non-NA stability; deterministic methods NA.
for (ds in datasets) {
  med = EVAL[[ds]]$run_table[Run == "median"]
  for (m in as.character(methods)) {
    row = med[Algorithm == m]
    nrep = length(all_results[[m]][[ds]])
    j = row$Jaccard_median; s = row$Spearman_median
    if (nrep >= 2 && (is.na(j) || is.na(s))) {
      warning("[Check] ", ds, "/", m, " has ", nrep, " replicates but stability is NA.")
    }
    if (nrep < 2 && (!is.na(j) || !is.na(s))) {
      warning("[Check] ", ds, "/", m, " has ", nrep, " replicates; stability should be NA.")
    }
  }
}

# Deterministic methods run once, so pairwise stability cannot be computed and
# stays NA. By definition two identical runs would agree perfectly: Jaccard and
# Spearman equal 1 (same edge set and weights), and MAD equals 0 (no deviation).
# Fill these NAs so the stability plots have a value for every method. The check
# above already guarantees that multi-run methods (SCODE) contain no NA here.
for (ds in datasets) {
  rt = EVAL[[ds]]$run_table
  rt[is.na(Jaccard_median),  `:=`(Jaccard_median = 1, Jaccard_MAD = 0)]
  rt[is.na(Spearman_median), `:=`(Spearman_median = 1, Spearman_MAD = 0)]
}

# Save full evaluation object
save_obj(EVAL, paste0(eval_dir, "EVAL", if (has_qs) ".qs2" else ".rds"))

# Combine all per-dataset run tables into one master table
run_table_all = rbindlist(lapply(datasets, function(ds) {
  cbind(Dataset = ds, EVAL[[ds]]$run_table)
}), fill = TRUE)

fwrite(run_table_all, paste0(eval_dir, "Run_table_all.csv"))

# Extract median-only summary across all datasets
summary_all = run_table_all[Run == "median"]
options(scipen = 999)
print(summary_all[, lapply(.SD, function(x) if(is.numeric(x)) round(x, 4) else x)][])
#     Dataset Algorithm    Run  AUPRC  AUROC    EPR Motif_MI Motif_FBL Motif_FFL    numTP numFP_withPath numFP_noPath  Path2  Path3  Path4 Path5    seconds Jaccard_median Jaccard_MAD Spearman_median Spearman_MAD
#      <char>    <char> <char>  <num>  <num>  <num>    <num>     <num>     <num>    <num>          <num>        <num>  <num>  <num>  <num> <num>      <num>          <num>       <num>           <num>        <num>
#  1:    hEPG      LEAP median 0.0140 0.6810 1.1895  28.3244   94.7435    3.5315   6078.0        10079.0     295616.0   8778 1286.0   15.0   0.0   155.3047         1.0000      0.0000          1.0000       0.0000
#  2:    hEPG    SCENIC median 0.0716 0.5000 1.6573   0.0060    0.0002    0.0000     21.0           28.0         99.0     20    8.0    0.0   0.0  4273.1352         1.0000      0.0000          1.0000       0.0000
#  3:    hEPG     SCODE median 0.0131 0.6696 1.2082   2.4077    3.2209    0.4588   4111.0         8324.0     299411.5   6900 1385.0   53.0   0.0   106.8832         0.8114      0.0065          0.9281       0.0042
#  4:    hEPG    SILGGM median 0.0006 0.5000 0.0000   0.0298    0.0000    0.0000      0.0            7.0        117.0      7    0.0    0.0   0.0   432.6244         1.0000      0.0000          1.0000       0.0000
#  5:    hEPG     ppcor median 0.0144 0.6736 1.2149  47.2083    0.7754    0.0257   6542.0        11054.0     294177.0   9488 1504.0   62.0   0.0    28.5262         1.0000      0.0000          1.0000       0.0000
#  6:    hEPG    scDARI median 0.0434 0.6743 1.4237   4.9048    8.7713    1.3130  23302.0        16728.0     271743.0  15193 1501.0   34.0   0.0  1862.6100         1.0000      0.0000          1.0000       0.0000
#  7:    hESC      LEAP median 0.0099 0.7195 0.8633  26.0218   59.7643    2.9943   2787.0        19193.0     336656.0  10562 5463.0 2340.0 828.0   417.4058         1.0000      0.0000          1.0000       0.0000
#  8:    hESC    SCENIC median 0.0457 0.5000 2.5480   0.0000    0.0000    0.0000     27.0           13.0        259.0      6    2.0    5.0   0.0 12884.2020         1.0000      0.0000          1.0000       0.0000
#  9:    hESC     SCODE median 0.0148 0.7195 1.3020  12.1153    9.0497    0.1983  10251.0        23800.5     324544.5  18982 4427.0  399.5   4.0   204.2012         0.7327      0.0084          0.8559       0.0036
# 10:    hESC    SILGGM median 0.0045 0.5000 0.5703   0.3053    0.0000    0.0000     15.0          102.0       1795.0     71   13.0   10.0   8.0  2913.8808         1.0000      0.0000          1.0000       0.0000
# 11:    hESC     ppcor median 0.0115 0.7097 1.0672  55.0748    0.5379    0.0175   6123.0        18300.0     334258.0  13809 3886.0  569.0  36.0    80.3962         1.0000      0.0000          1.0000       0.0000
# 12:    hESC    scDARI median 0.0553 0.7951 1.7721   4.7165    8.0148    1.3691  31971.0        34281.0     292430.0  31606 2582.0   90.0   3.0  3759.5376         1.0000      0.0000          1.0000       0.0000
# 13:     mDC      LEAP median 0.0021 0.6118 0.7354  48.0000  240.6364    5.7865    242.0          277.0      28331.0    161   59.0   57.0   0.0    51.9208         1.0000      0.0000          1.0000       0.0000
# 14:     mDC    SCENIC median 0.0398 0.5007 2.5584   0.1250    0.0000    0.0015     43.0           29.0        471.0     23    6.0    0.0   0.0  1939.0158         1.0000      0.0000          1.0000       0.0000
# 15:     mDC     SCODE median 0.0026 0.5945 0.9520  18.0000   83.3636    0.7943    161.0          416.5      28249.5    233  116.5   56.5   5.5    49.6702         0.7032      0.0120          0.8063       0.0070
# 16:     mDC    SILGGM median 0.0001 0.5000 0.0000   4.2500    0.0000    0.0000      0.0            6.0        407.0      3    2.0    1.0   0.0   166.0481         1.0000      0.0000          1.0000       0.0000
# 17:     mDC     ppcor median 0.0026 0.5980 0.9100 171.0000   24.7273    0.3714    188.0          765.0      27888.0    323  246.0  189.0   7.0     8.9441         1.0000      0.0000          1.0000       0.0000
# 18:     mDC    scDARI median 0.0168 0.6684 1.5179   5.0000   15.7273    3.4334   1631.0         1958.0      25201.0    955  592.0  336.0  75.0   841.7052         1.0000      0.0000          1.0000       0.0000
# 19:    mESC      LEAP median 0.0311 0.7253 1.7327  14.2177   28.7406    2.8992  28590.0        59241.0     467871.0  54890 4303.0   48.0   0.0   169.2031         1.0000      0.0000          1.0000       0.0000
# 20:    mESC    SCENIC median 0.0357 0.5000 1.3220   0.0000    0.0000    0.0000     46.0          169.0        439.0    167    2.0    0.0   0.0  4465.4184         1.0000      0.0000          1.0000       0.0000
# 21:    mESC     SCODE median 0.0336 0.6818 1.6654   4.3675    9.3511    0.5059  37445.5        65629.0     452752.0  62998 2583.5   53.0   1.0   110.7989         0.7877      0.0070          0.8187       0.0074
# 22:    mESC    SILGGM median 0.0314 0.5000 2.0597   0.0270    0.0000    0.0000     14.0           21.0        192.0     17    4.0    0.0   0.0  1157.6136         1.0000      0.0000          1.0000       0.0000
# 23:    mESC     ppcor median 0.0252 0.6965 1.6301  23.7996    0.6178    0.0427  19942.0        41316.0     494444.0  36586 4403.0  325.0   2.0    27.1431         1.0000      0.0000          1.0000       0.0000
# 24:    mESC    scDARI median 0.1660 0.8170 2.5533   2.6744    3.6566    0.9926 122917.0       115421.0     317364.0 110156 5215.0   50.0   0.0  1736.6520         1.0000      0.0000          1.0000       0.0000
#     Dataset Algorithm    Run  AUPRC  AUROC    EPR Motif_MI Motif_FBL Motif_FFL    numTP numFP_withPath numFP_noPath  Path2  Path3  Path4 Path5    seconds Jaccard_median Jaccard_MAD Spearman_median Spearman_MAD
#      <char>    <char> <char>  <num>  <num>  <num>    <num>     <num>     <num>    <num>          <num>        <num>  <num>  <num>  <num> <num>      <num>          <num>       <num>           <num>        <num>

# Column guide (run_table):
#   AUPRC, AUROC: edge-ranking quality against ground truth; higher is better.
#   EPR: early precision divided by random expectation; 1 is the random level.
#   Motif_MI/FBL/FFL: motif counts relative to the ground-truth reference.
#   numTP: true edges in the top-K. 
#   numFP_withPath/noPath: false positives that are reachable in the GT 
#     graph (2-5 steps, broken into Path2-5) or not.
#   seconds: runtime. Jaccard/Spearman median + MAD: across-replicate stability.

fwrite(summary_all, paste0(eval_dir, "Evaluation_summary_multi.csv"))

# Save Borda results if enabled
for (ds in datasets) {
  if (!is.null(EVAL[[ds]]$Borda)) {
    fwrite(EVAL[[ds]]$Borda, paste0(eval_dir, "Borda_", ds, ".csv"))
  }
}



# ==============================================================================
# E. Visualization (all based on run_table)
# ==============================================================================
# ---- E.1 Per-dataset boxplots and edge-count heatmaps ----
# Green log-scale palette shared by all heatmaps: fill = log1p(value), so the
# smallest value maps to light green and the largest to dark green.
# GREEN_LO = "#D9F0D3"
GREEN_LO = "white"
GREEN_HI = "#006D2C"

# Replicate-level boxplot specs. ref = "baseline" uses the dataset's own random
# AUPRC baseline; "seconds" is divided by 60 and relabelled in minutes.
BOX_SPECS = list(
  list(metric = "AUPRC",     ref = "baseline", divisor = 1,  ylab = "AUPRC"),
  list(metric = "AUROC",     ref = 0.5,        divisor = 1,  ylab = "AUROC"),
  list(metric = "EPR",       ref = 1.0,        divisor = 1,  ylab = "EPR"),
  list(metric = "Motif_MI",  ref = NA_real_,   divisor = 1,  ylab = "Motif_MI"),
  list(metric = "Motif_FBL", ref = NA_real_,   divisor = 1,  ylab = "Motif_FBL"),
  list(metric = "Motif_FFL", ref = NA_real_,   divisor = 1,  ylab = "Motif_FFL"),
  list(metric = "seconds",   ref = NA_real_,   divisor = 60, ylab = "minutes")
)

# Count columns used by the per-dataset edge-count heatmap.
COUNT_COLS = c("numTP", "numFP_withPath", "numFP_noPath",
               "Path2", "Path3", "Path4", "Path5")

# Compute AUPRC ratio (AUPRC / random baseline) for method ranking.
ratio_tbl = rbindlist(lapply(datasets, function(ds) {
  e = EVAL[[ds]]; mm = e$run_table[Run == "median"]
  data.table(Dataset = ds, Algorithm = mm$Algorithm,
             ratio = mm$AUPRC / e$random_baseline)
}))

# Sort methods by median AUPRC ratio across datasets (for consistent x-axis order)
algo_sorted = ratio_tbl[, stats::median(ratio), by = Algorithm][order(-V1)]$Algorithm

# Bar chart (mean +/- SE) for one dataset and metric.
#   ref_line       : optional reference line (NA = none)
#   divisor        : divide raw values (60 converts seconds to minutes)
#   use_median     : TRUE for method-level scalars (Jaccard/Spearman) from the
#                    median row; FALSE for replicate-level metrics.
#   bar_label_size : font size of the value label above each bar.
# Bars are filled by Algorithm with black outlines; error bars show mean +/- SE.
# A dark-grey label above each bar gives the mean (4 sig digits or 4 decimals,
# whichever is shorter); the seconds title is displayed as "runtime". The fill
# legend is redundant because methods are on the x-axis, so it is removed.
plot_dist_bar = function(ds, metric, ref_line = NA_real_, divisor = 1,
                         ylab = metric, use_median = FALSE,
                         bar_label_size = 2) {
  # Pick the shorter of 4 significant digits vs 4 decimal places.
  fmt_bar = function(v) {
    s_sig = format(v, digits = 4, scientific = FALSE, trim = TRUE)
    s_dec = sprintf("%.4f", v)
    if (nchar(s_sig) <= nchar(s_dec)) s_sig else s_dec
  }
  # Place the label at the error-bar cap; the printed value is the bar mean.
  # mean_se returns NA for a single observation, so fall back to the mean.
  bar_label_data = function(x) {
    ms = mean_se(x)
    ypos = ms$ymax
    if (is.na(ypos)) ypos = ms$y
    data.frame(y = ypos, label = fmt_bar(ms$y))
  }
  
  rows = if (use_median) EVAL[[ds]]$run_table[Run == "median"]
  else EVAL[[ds]]$run_table[Run != "median"]
  d = rows[, .(Algorithm, Value = as.numeric(get(metric)) / divisor)]
  # seconds is labelled "runtime"; all other titles use the metric name.
  display = if (metric == "seconds") "runtime" else metric
  g = ggplot(d, aes(Algorithm, Value)) +
    stat_summary(aes(fill = Algorithm), 
                 geom = "bar", fun = "mean",
                 color = "black", linewidth = 0.25, 
                 width = 0.4, show.legend = FALSE, alpha = 0.8) +
    stat_summary(fun.data = "mean_se", geom = "errorbar", 
                 width = 0.2, linewidth = 0.3, color = "black", alpha = 0.5) +
    stat_summary(fun.data = bar_label_data, geom = "text",
                 vjust = -0.4, color = "grey25", size = bar_label_size) +
    scale_fill_manual(values = c(
      "LEAP"    = "#B22222",
      "SCENIC"  = "#1F4E79",
      "SCODE"   = "#0B6E4F",
      "SILGGM"  = "#4A235A",
      "ppcor"   = "#B7950B",
      "scDARI"  = "#6E2C00"
    )) +
    scale_x_discrete(limits = algo_sorted) +
    # Extra headroom above the tallest bar so the label clears the top frame.
    # scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
    labs(title = paste0(display, " - ", ds), x = NULL, y = ylab) +
    theme_bw(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          plot.title = element_text(size = 8),
          plot.subtitle = element_text(size = 5))
  
  if (is.finite(ref_line)) {
    g = g +
      geom_hline(yintercept = ref_line, linetype = "dashed", color = "grey30") +
      labs(subtitle = sprintf("Dashed: random predictor (%.3f)", ref_line))
  }
  g
}

# Helper: save plot to file with standard dimensions
save_plot = function(plot, subdir, filename, w = 7, h = 5) {
  d = file.path(plot_dir, subdir)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  ggsave(filename = file.path(d, paste0(filename, ".png")),
         plot = plot, width = w, height = h, units = "in", dpi = 300)
}

# Cross-dataset summary heatmap: fill = log1p(value), green scale, with the raw
# value printed in each tile. Used for the AUPRC ratio and EPR summaries.
make_summary_heatmap = function(dt, value_col, title, digits = 2) {
  d = as.data.table(dt)
  d[, Fill := log1p(as.numeric(get(value_col)))]
  d[, Algorithm := factor(Algorithm, levels = rev(algo_sorted))]
  br = unique(range(d$Fill, finite = TRUE))
  lab = if (length(br) == 2) c("min", "max") else "min=max"
  ggplot(d, aes(Dataset, Algorithm, fill = Fill)) +
    geom_tile(color = "white", linewidth = 1) +
    geom_text(aes(label = sprintf(paste0("%.", digits, "f"), get(value_col))),
              size = 4) +
    scale_fill_gradient(low = GREEN_LO, high = GREEN_HI,
                        breaks = br, labels = lab, name = NULL) +
    labs(title = title) +
    theme_bw(base_size = 13) +
    theme(axis.title = element_blank())
}

# Per-dataset edge-count heatmap over COUNT_COLS, using median values. Tiles are
# coloured by log1p(value); the raw count is shown in black inside each tile.
fmt_count = function(x) ifelse(x == floor(x), sprintf("%.0f", x), sprintf("%.1f", x))

# Per-dataset edge-composition heatmap from median counts. Every fill is a
# direct ratio in [0,1] (no log/sqrt), so all columns share one scale:
# 0 = white, 1 = dark green. Each cell shows the ratio as a bold percent on
# the first line and the raw count (integer, grey) on the second.
#   Precision = nTP / nPred, nPred = nTP + nFP (predicted positives)
#   rFP_wp    = nFP_wp / nFP (with-path share of all false positives)
#   rPathk    = Pathk / nFP_wp (path-length-k share of with-path FPs), k=2..5
# Prefix r = ratio, n = count; wp = with path. numFP_noPath is not shown.
plot_count_heatmap = function(ds, legend_size = 11, x_size = 11,
                              x_angle = 30, x_hjust = 1, y_size = 11,
                              ratio_size = 3.2, count_size = 3.2,
                              title_size = 13) {
  med = EVAL[[ds]]$run_table[Run == "median"]
  nTP = as.numeric(med$numTP)
  nFP_wp = as.numeric(med$numFP_withPath)
  nFP_np = as.numeric(med$numFP_noPath)
  nPred = nTP + nFP_wp + nFP_np
  nFP = nFP_wp + nFP_np

  # a/b with 0/0 defined as 0 (missing denominator -> lightest fill).
  rdiv = function(a, b) ifelse(b > 0, a / b, 0)

  # Displayed columns: (name, ratio fill, raw count); numFP_noPath is dropped.
  spec = list(
    list("Precision & nTP", rdiv(nTP, nPred), nTP),
    list("rFP_wp & nFP_wp", rdiv(nFP_wp, nFP), nFP_wp),
    list("rPath2 & nPath2", rdiv(as.numeric(med$Path2), nFP_wp), as.numeric(med$Path2)),
    list("rPath3 & nPath3", rdiv(as.numeric(med$Path3), nFP_wp), as.numeric(med$Path3)),
    list("rPath4 & nPath4", rdiv(as.numeric(med$Path4), nFP_wp), as.numeric(med$Path4)),
    list("rPath5 & nPath5", rdiv(as.numeric(med$Path5), nFP_wp), as.numeric(med$Path5))
  )
  long = rbindlist(lapply(spec, function(z) data.table(
    Algorithm = med$Algorithm, Metric = z[[1]], Fill = z[[2]],
    Pct = sprintf("%.1f%%", 100 * z[[2]]),
    N = sprintf("%.0f", round(z[[3]])))))

  long[, Algorithm := factor(Algorithm, levels = rev(algo_sorted))]
  long[, Metric := factor(Metric, levels = vapply(spec, `[[`, character(1), 1))]

  # Vertical offset splitting the two labels above/below the tile center.
  dy = 0.18

  ggplot(long, aes(Metric, Algorithm, fill = Fill)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = Pct), color = "black", fontface = "bold",
              size = ratio_size, nudge_y = dy) +
    geom_text(aes(label = N), color = "grey40",
              size = count_size, nudge_y = -dy) +
    scale_fill_gradient(low = "white", high = "#4c9568",
                        limits = c(0, 1), breaks = c(0, 1),
                        labels = c("0", "1"), name = "ratio") +
    labs(title = paste0("Edge-composition heatmap - ", ds), x = NULL, y = NULL) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(size = title_size),
          axis.text.x = element_text(size = x_size, angle = x_angle,
                                     hjust = x_hjust),
          axis.text.y = element_text(size = y_size),
          legend.text = element_text(size = legend_size),
          legend.title = element_text(size = legend_size))
}

# Generate all per-dataset plots.
for (ds in datasets) {
  e = EVAL[[ds]]

  # Replicate-level boxplots (one PNG per dataset x metric).
  for (spec in BOX_SPECS) {
    ref = if (identical(spec$ref, "baseline")) e$random_baseline else spec$ref
    save_plot(
      plot = plot_dist_bar(ds, spec$metric, ref, divisor = spec$divisor, 
                           ylab = spec$ylab, bar_label_size = 1.3),
      subdir = spec$metric, 
      filename = paste0(ds, "-", spec$metric),
      w = 2, 
      h = 2
    )
  }

  # Method-level stability scalars (one value per method, read from median row).
  save_plot(
    plot = plot_dist_bar(ds, "Jaccard_median", use_median = TRUE, 
                         ylab = "Jaccard stability", bar_label_size = 1.3) + 
      labs(title = paste0("Jaccard stability - ", ds)),
    subdir = "Jaccard_median", 
    filename = paste0(ds, "-Jaccard stability"),
    w = 2,
    h = 2
  )
  save_plot(
    plot = plot_dist_bar(ds, "Spearman_median", use_median = TRUE, 
                         ylab = "Spearman stability", bar_label_size = 1.3) + 
      labs(title = paste0("Spearman stability - ", ds)),
    subdir = "Spearman_median", 
    filename = paste0(ds, "-Spearman stability"),
    w = 2,
    h = 2
  )

  # Edge-count heatmap.
  save_plot(
    plot = plot_count_heatmap(ds, legend_size = 8, x_size = 8,
                              x_angle = 30, x_hjust = 1, y_size = 8,
                              ratio_size = 2, count_size = 1.8,
                              title_size = 8), 
    subdir = "count_heatmap",
    filename = paste0(ds, "-count-heatmap"), 
    w = 4, 
    h = 3
  )
}


# ---- E.2 Cross-dataset AUPRC ratio heatmap ----
# auprc_ratio_heatmap = make_summary_heatmap(
#   ratio_tbl, "ratio", "AUPRC ratio to random baseline")
# print(auprc_ratio_heatmap)
# ggsave(filename = file.path(plot_dir, "Summary_AUPRC_ratio.png"),
#        plot = auprc_ratio_heatmap, width = 8, height = 5,
#        units = "in", dpi = 300)


# ---- E.3 Standalone EPR heatmap ----
# epr_tbl = rbindlist(lapply(datasets, function(ds) {
#   mm = EVAL[[ds]]$run_table[Run == "median"]
#   data.table(Dataset = ds, Algorithm = mm$Algorithm, EPR = mm$EPR)
# }))
# epr_heatmap = make_summary_heatmap(epr_tbl, "EPR", "EPR summary")
# print(epr_heatmap)
# ggsave(filename = file.path(plot_dir, "Summary_EPR.png"),
#        plot = epr_heatmap, width = 8, height = 5,
#        units = "in", dpi = 300)

message("Evaluation and plotting completed. Plots saved to: ", plot_dir)
# Evaluation and plotting completed. Plots saved to: /mnt/i/scDARI_Paper/3-benchmark/7-evaluation/plots

# save.image(file.path(eval_dir, "all.RData"))
