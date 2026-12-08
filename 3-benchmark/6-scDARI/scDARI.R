##################################################
#                                                #
#       Run scDARI on benchmarking dataset       #
#                                                #
##################################################

# scDARI benchmark. 

# Method (scDARI): infer a directed TF -> target gene regulatory network (GRN)
# from single-cell RNA sequencing (scRNA-seq) alone.
#   1. Anchor candidate TFs with external priors (ChIP-Atlas), then filter genes
#      and cells and order the cells along pseudotime.
#   2. Adaptively aggregate ordered cells into metacells so sparse expression is
#      pooled without losing branch resolution.
#   3. Build an initial GRN (iGRN), refine it with the priors, and set the
#      significance threshold tau.
#   4. Fit the branch-wise dynamical regression model on a small training set,
#      then score every candidate edge and keep the best prediction per edge.
#   5. Apply the final QC filter (loose/strict) and orient retained edges as
#      TF -> target.

# This script runs the pipeline on several benchmark datasets, repeats each run,
# records runtime and peak memory, checks stability on the demo dataset, and
# saves one ranked edge table per replicate.

# Test mode toggle (TRUE = reduced scale for quick debugging)
# test = TRUE
test = FALSE

# Benchmark correlation method identifier
method = "scDARI"
message("[Benchmark] Method is ", method, ".")

# Root working directory path
od = "/mnt/i/scDARI_Paper/"
setwd(od)
dir.create(paste0(od, "3-benchmark/6-", method), showWarnings = TRUE)





##### 1. Package Installation & Version Check #####
# Most dependencies work with 2024-2026 releases; pinned versions below are for reference only.

# Install igraph 2.0.3 and dplyr 1.1.4 from the CRAN archive.
if (!requireNamespace("igraph", quietly = TRUE) || packageVersion("igraph") != "2.0.3") {
  install.packages("https://cran.r-project.org/src/contrib/Archive/igraph/igraph_2.0.3.tar.gz", repos = NULL, type = "source")
}
if (!requireNamespace("dplyr", quietly = TRUE) || packageVersion("dplyr") != "1.1.4") {
  install.packages("https://cran.r-project.org/src/contrib/Archive/dplyr/dplyr_1.1.4.tar.gz", repos = NULL, type = "source")
}

# Install CRAN packages.
CRAN_packages = c("Seurat", "Matrix", "utils", "SeuratObject", "parallel", 
                  "minpack.lm", "stats", "ggplot2", "ggrepel", "methods", 
                  "VGAM", "parmigene", "data.table", "GA", "DDRTree", 
                  "BiocManager", "devtools", "peakRAM", "qs2", "stringr")
for (pac in CRAN_packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    install.packages(pac, dependencies = TRUE)
  }
  message("The version of CRAN package [", pac, "] is ", packageVersion(pac))
}; rm(CRAN_packages)
# Reference versions: Seurat 5.5.1, Matrix 1.7.6, SeuratObject 5.4.0,
# minpack.lm 1.2.4, ggplot2 4.0.3, VGAM 1.1.14, parmigene 1.1.1,
# data.table 1.18.6.1, GA 3.2.5, DDRTree 0.1.6, BiocManager 1.30.27,
# devtools 2.5.2, peakRAM 1.0.2, qs2 0.5.0 and stringr 1.6.0 from CRAN.

# Install Bioconductor packages.
Bioconductor_packages = c("Biobase", "BiocGenerics", "monocle", "S4Vectors")
for (pac in Bioconductor_packages) {
  if (!requireNamespace(pac, quietly = TRUE)) {
    BiocManager::install(pac)
  }
  message("The version of Bioconductor package [", pac, "] is ", packageVersion(pac))
}; rm(Bioconductor_packages, pac)
# Reference versions: Biobase 2.66.0, BiocGenerics 0.52.0, monocle 2.34.0, S4Vectors 0.44.0.

# Install scDARI package from GitHub repository.
if (!requireNamespace("scDARI", quietly = TRUE)) {
  devtools::install_github("hth-buaa/scDARI")
}
message("The version of scDARI is ", packageVersion("scDARI")) # 1.0

# Load required packages.
library(scDARI)





##### 2. Benchmark Configuration #####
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

# Number of cores for parallel.
if (Sys.info()["sysname"] == "Linux") {
  ncores = max(1, parallel::detectCores(logical = FALSE) - 1)
} else {
  ncores = 1
}





##### 3. Benchmark Execution Loop #####
for (dataset in datasets) {
  message("[Benchmark - ", method, "] Dataset is ", dataset, ".")
  
  
  
  
  ### --- Part 0: Data Preparation ---
  # --- 0.1 Setting Up Per-dataset Working Directory ---
  wd = paste0(od, "3-benchmark/6-", method, "/", dataset)
  dir.create(wd, showWarnings = TRUE)
  setwd(wd)
  message("[Benchmark - ", method, " - ", dataset, "] Working path is ", wd, ".")
  # [Benchmark - scDARI - demo] Working path is /mnt/i/scDARI_Paper/3-benchmark/6-scDARI/demo.
  # [Benchmark - scDARI - hEPG] Working path is /mnt/i/scDARI_Paper/3-benchmark/6-scDARI/hEPG.
  # [Benchmark - scDARI - hESC] Working path is /mnt/i/scDARI_Paper/3-benchmark/6-scDARI/hESC.
  # [Benchmark - scDARI - mDC] Working path is /mnt/i/scDARI_Paper/3-benchmark/6-scDARI/mDC.
  # [Benchmark - scDARI - mESC] Working path is /mnt/i/scDARI_Paper/3-benchmark/6-scDARI/mESC.
  
  
  
  # --- 0.2 Infer Species From Dataset Name Prefix ---
  # m = mouse, h = human
  org = ifelse(substr(dataset, 1, 1) == "m", "mouse", "human")
  message("[Benchmark - ", method, " - ", dataset, "] Species is ", org, ".")
  # [Benchmark - scDARI - demo] Species is human.
  # [Benchmark - scDARI - hEPG] Species is human.
  # [Benchmark - scDARI - hESC] Species is human.
  # [Benchmark - scDARI - mDC] Species is mouse.
  # [Benchmark - scDARI - mESC] Species is mouse.
  
  
  
  # --- 0.3 Loading Gene Expression Matrix ---
  inFile = paste0(od, "2-scRNA-seq_data/", dataset, "/ExpressionData.csv")
  message("[Benchmark - ", method, " - ", dataset, "] The reading path of gene expression data is ", inFile, ".")
  # [Benchmark - scDARI - demo] The reading path of gene expression data is /mnt/i/scDARI_Paper/2-scRNA-seq_data/demo/ExpressionData.csv.
  # [Benchmark - scDARI - hEPG] The reading path of gene expression data is /mnt/i/scDARI_Paper/2-scRNA-seq_data/hEPG/ExpressionData.csv.
  # [Benchmark - scDARI - hESC] The reading path of gene expression data is /mnt/i/scDARI_Paper/2-scRNA-seq_data/hESC/ExpressionData.csv.
  # [Benchmark - scDARI - mDC] The reading path of gene expression data is /mnt/i/scDARI_Paper/2-scRNA-seq_data/mDC/ExpressionData.csv.
  # [Benchmark - scDARI - mESC] The reading path of gene expression data is /mnt/i/scDARI_Paper/2-scRNA-seq_data/mESC/ExpressionData.csv.
  
  # Read CSV file, set row names to gene IDs, and remove the first ID column
  inputExpr = as.data.frame(data.table::fread(inFile, sep = ",", header = TRUE))
  rm(inFile)
  rownames(inputExpr) = inputExpr[[1]]
  inputExpr = inputExpr[, -1]
  genes = rownames(inputExpr)
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(genes), " genes and ", ncol(inputExpr), " cells in the gene expression data.")
  # [Benchmark - scDARI - demo] There are 541 genes and 100 cells in the gene expression data.
  # [Benchmark - scDARI - hEPG] There are 11503 genes and 425 cells in the gene expression data.
  # [Benchmark - scDARI - hESC] There are 17630 genes and 758 cells in the gene expression data.
  # [Benchmark - scDARI - mDC] There are 6960 genes and 383 cells in the gene expression data.
  # [Benchmark - scDARI - mESC] There are 12593 genes and 421 cells in the gene expression data.
  
  
  
  # --- 0.4 Loading Transcription Factor Reference List ---
  tfFile = paste0(od, "1-ground_truth/", org, "-tfs.csv")
  message("[Benchmark - ", method, " - ", dataset, "] The reading path of transcription factor priors is ", tfFile, ".")
  # [Benchmark - scDARI - demo] The reading path of transcription factor priors is /mnt/i/scDARI_Paper/1-ground_truth/human-tfs.csv.
  # [Benchmark - scDARI - hEPG] The reading path of transcription factor priors is /mnt/i/scDARI_Paper/1-ground_truth/human-tfs.csv.
  # [Benchmark - scDARI - hESC] The reading path of transcription factor priors is /mnt/i/scDARI_Paper/1-ground_truth/human-tfs.csv.
  # [Benchmark - scDARI - mDC] The reading path of transcription factor priors is /mnt/i/scDARI_Paper/1-ground_truth/mouse-tfs.csv.
  # [Benchmark - scDARI - mESC] The reading path of transcription factor priors is /mnt/i/scDARI_Paper/1-ground_truth/mouse-tfs.csv.
  
  # Keep only TFs that are present in the current expression dataset
  TFs = sort(intersect(as.data.frame(data.table::fread(tfFile, sep = ",", header = TRUE))[, "TF"], genes))
  rm(tfFile, genes)
  message("[Benchmark - ", method, " - ", dataset, "] There are ", length(TFs), " TFs in the gene expression data.")
  # [Benchmark - scDARI - demo] There are 83 TFs in the gene expression data.
  # [Benchmark - scDARI - hEPG] There are 1115 TFs in the gene expression data.
  # [Benchmark - scDARI - hESC] There are 1501 TFs in the gene expression data.
  # [Benchmark - scDARI - mDC] There are 660 TFs in the gene expression data.
  # [Benchmark - scDARI - mESC] There are 1076 TFs in the gene expression data.
  
  
  
  # --- 0.5 Loading Cell Pseudotime ---
  pseudotimeFile = paste0(od, "2-scRNA-seq_data/", dataset, "/PseudoTime.csv")
  cell_pseudotime = as.data.frame(data.table::fread(pseudotimeFile, sep = ",", header = TRUE))
  rownames(cell_pseudotime) = cell_pseudotime$V1
  rm(pseudotimeFile)
  message("[Benchmark - ", method, " - ", dataset, "] The pseudotime of each cell ranges from ", 
          round(min(cell_pseudotime$PseudoTime), digits = 6), " to ", 
          round(max(cell_pseudotime$PseudoTime), digits = 6), ".")
  # [Benchmark - scDARI - demo] The pseudotime of each cell ranges from 0.000146 to 0.25841.
  # [Benchmark - scDARI - hEPG] The pseudotime of each cell ranges from 0 to 0.478596.
  # [Benchmark - scDARI - hESC] The pseudotime of each cell ranges from 0 to 0.260051.
  # [Benchmark - scDARI - mDC] The pseudotime of each cell ranges from 0 to 171.039028.
  # [Benchmark - scDARI - mESC] The pseudotime of each cell ranges from 0 to 158.788876.
  
  
  
  # --- 0.6 Processing Gene Name Of Mouse Data ---
  # The mouse ChIP-Atlas prior database expects standard mouse symbols with only
  # the first letter capitalized (e.g. Stat3, Irf4, Actb); the input symbols are
  # uppercase, so convert them before running scDARI.
  if (org == "mouse") {
    rownames(inputExpr) = stringr::str_to_title(tolower(rownames(inputExpr)))
    TFs = stringr::str_to_title(tolower(TFs))
  }
  
  
  
  # --- 0.7 Processing The Expression Matrix As A Seurat Object ---
  scRNAseq = Seurat::CreateSeuratObject(as.matrix(inputExpr))
  rm(inputExpr)
  
  # Upgrading the Seurat v4 Object to a Seurat v5 Object
  # scDARI expects the Seurat v5 Assay5 format; convert a legacy v4 Assay if present.
  if (class(scRNAseq[["RNA"]]) == "Assay") {
    scRNAseq[["RNA"]] = SeuratObject::CreateAssay5Object(counts = scRNAseq[["RNA"]]@counts)
  }
  
  
  
  # --- 0.8 Adding Cell Labels ---
  scRNAseq@meta.data$seurat_annotations = dataset
  
  
  
  # --- 0.9 Saving The Prepared Object ---
  qs2::qs_save(scRNAseq, file = "./scRNAseq.qs2")
  
  
  
  # --- 0.10 Filtering TFs ---
  monitor = suppressMessages(peakRAM::peakRAM({
    TFs_prior = get_TFs_from_priors(
      scRNAseq = scRNAseq,
      genome_assembly = if (org == "mouse") "mm10" else "hg38",
      excluded_cell_types_in_priors = dataset
    )
  }))
  message("[Benchmark - ", method, " - ", dataset, "] Get ", length(TFs), " TFs with priors, ", print_run_stats(monitor))
  # [Benchmark - scDARI - demo] Get 83 TFs with priors, running: 0 hours 1 mins 26 secs, peak RAM: 0 GB 808 MB
  # [Benchmark - scDARI - hEPG] Get 1115 TFs with priors, running: 0 hours 6 mins 41 secs, peak RAM: 1 GB 926 MB
  # [Benchmark - scDARI - hESC] Get 1501 TFs with priors, running: 0 hours 7 mins 17 secs, peak RAM: 1 GB 946 MB
  # [Benchmark - scDARI - mDC] Get 660 TFs with priors, running: 0 hours 3 mins 1 secs, peak RAM: 1 GB 152 MB
  # [Benchmark - scDARI - mESC] Get 1076 TFs with priors, running: 0 hours 4 mins 8 secs, peak RAM: 1 GB 570 MB
  
  # Check failed downloads.
  download_information = readRDS("./1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/download_information.rds")
  download_information_fail = download_information[download_information$status == "URL not found or download error", ]
  TFs_fail = rownames(download_information_fail)
  if (length(TFs_fail) > 0) {
    message("[Benchmark - ", method, " - ", dataset, "] TFs with failed prior download: ", paste(TFs_fail, collapse = ", "), ".")
    if (interactive()) View(download_information_fail)
    stop("For each failed TF, manually download the file listed in $url to the path in $destination. Re-run this code until all TF priors are successfully downloaded.")
  }
  
  # If all TF priors are downloaded successfully, run the remaining code
  TFs = sort(intersect(TFs, TFs_prior))
  qs2::qs_save(TFs, file = "./1.1 Data Preprocessing - Get TFs From Database/TFs.qs2")
  rm(download_information, download_information_fail, TFs_prior, TFs_fail)
  
  
  
  # --- 0.11 Initialization Of Running scDARI ---
  message("[Benchmark - ", method, " - ", dataset, "] Run scDERI.")
  results_scDARI = list()
  
  # Run demo twice to verify reproducibility; run other datasets repeated_times times.
  rt = if (dataset == "demo") 2 else repeated_times
  
  for (rep_time in seq_len(rt)) {
    start_time = Sys.time()
    
    
    
    
    ### --- Part 1: Data Preprocessing ---
    # --- 1.1 Identifying TFs ---
    setwd(wd)
    TFs = qs2::qs_read("./1.1 Data Preprocessing - Get TFs From Database/TFs.qs2")
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 1.1] Get ", length(TFs), " TFs.")
    # [Benchmark - scDARI - demo - rep 1/2 - 1.1] Get 66 TFs.
    # [Benchmark - scDARI - demo - rep 2/2 - 1.1] Get 66 TFs.
    # [Benchmark - scDARI - hEPG - rep 1/1 - 1.1] Get 656 TFs.
    # [Benchmark - scDARI - hESC - rep 1/1 - 1.1] Get 753 TFs.
    # [Benchmark - scDARI - mDC - rep 1/1 - 1.1] Get 255 TFs.
    # [Benchmark - scDARI - mESC - rep 1/1 - 1.1] Get 399 TFs.
    
    
    
    # --- 1.2 Filtering TGs ---
    setwd(wd)
    if (!exists("scRNAseq", inherits = FALSE)) scRNAseq = qs2::qs_read("./scRNAseq.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      TGs = filter_TGs(
        scRNAseq = scRNAseq, forced_feature_calculation = TRUE
      )
    }))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 1.2] Get ", length(TGs), " TGs, ", print_run_stats(monitor))
    qs2::qs_save(TGs, file = "./1.2 Data Preprocessing - Filter TGs/TGs.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 1.2] Get 541 TGs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 1 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 1.2] Get 541 TGs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 1 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 1.2] Get 11503 TGs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 56 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 1.2] Get 15836 TGs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 135 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 1.2] Get 6960 TGs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 31 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 1.2] Get 12593 TGs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 94 MB
    
    
    
    # --- 1.3 Generating Counts Matrices for TFs/TGs Expression ---
    setwd(wd)
    if (!exists("TFs", inherits = FALSE)) TFs = qs2::qs_read("./1.1 Data Preprocessing - Get TFs From Database/TFs.qs2")
    if (!exists("TGs", inherits = FALSE)) TGs = qs2::qs_read("./1.2 Data Preprocessing - Filter TGs/TGs.qs2")
    if (!exists("scRNAseq", inherits = FALSE)) scRNAseq = qs2::qs_read("./scRNAseq.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      Basic_Info = get_expression_matrix(TFs = TFs, TGs = TGs, scRNAseq = scRNAseq)
    }))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 1.3] ", 
            length(Basic_Info[["TFs"]]), " TFs, ",
            length(Basic_Info[["TGs"]]), " TGs, ",
            ncol(Basic_Info[["scRNAseq_for_GRN"]]), " cells, ",
            print_run_stats(monitor))
    qs2::qs_save(Basic_Info, file = "./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 1.3] 66 TFs, 541 TGs, 100 cells, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 2 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 1.3] 66 TFs, 541 TGs, 100 cells, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 2 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 1.3] 656 TFs, 11503 TGs, 425 cells, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 69 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 1.3] 753 TFs, 15836 TGs, 758 cells, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 167 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 1.3] 255 TFs, 6960 TGs, 383 cells, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 39 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 1.3] 399 TFs, 12593 TGs, 421 cells, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 115 MB
    
    
    
    
    ### --- Part 2: Inferring Pseudotime, Branching, and Grouping Cells ---
    # --- 2.1 Pseudotime Analysis and Cell Branch Partitioning ---
    # - 2.1.1 Obtaining Relevant Data of Cell Types of Interest -
    setwd(wd)
    if (!exists("Basic_Info", inherits = FALSE)) Basic_Info = qs2::qs_read("./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_data = get_interest_cell_type_data(
        Basic_Info = Basic_Info, interest_cell_type = dataset, ncores = ncores
      )
    }))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 2.1.1] ", print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_data, file = "./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 2.1.1] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 8 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 2.1.1] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 8 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 2.1.1] running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 317 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 2.1.1] running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 897 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 2.1.1] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 207 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 2.1.1] running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 632 MB
    
    
    # - 2.1.2 Pseudotemporal Ordering and Branching Analysis of Cell Types of Interest -
    # Although scDARI has built-in Monocle for pseudotime analysis, 
    # we directly use the dataset-provided per-cell pseudotime instead of calling order_pseudotime_and_divide_branches.
    monitor = suppressMessages(peakRAM::peakRAM({
      cells = colnames(Basic_Info[["scRNAseq_for_GRN"]])
      num_cells = length(cells)
      Branches_pseudotime = data.frame(
        Pseudotime = rep(NA_real_, num_cells), 
        State = factor(rep(1L, length(cells)), levels = 1L),
        row.names = cells, check.names = FALSE
      )
      for (cell in cells) {
        Branches_pseudotime[cell, "Pseudotime"] = cell_pseudotime[rownames(cell_pseudotime) == cell, "PseudoTime"]
      }
      Branches_pseudotime = na.omit(Branches_pseudotime)
      Branches_pseudotime = Branches_pseudotime[order(Branches_pseudotime$Pseudotime), ]
      interest_cell_type_Branches = list()
      interest_cell_type_Branches[[dataset]] = list()
      interest_cell_type_Branches[[dataset]][[1]] = Branches_pseudotime
      rm(cell, cells, num_cells, Branches_pseudotime)
    }))

    # Alternatives for data without pseudotime
    # monitor = suppressMessages(peakRAM::peakRAM({
    #   interest_cell_type_Branches = order_pseudotime_and_divide_branches(
    #     interest_cell_type_data = interest_cell_type_data,
    #     auto_param_selection = FALSE, ncenter = 4
    #   )
    # }))
    
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 2.1.2] ", print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_Branches, file = "./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_Branches.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 2.1.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 2.1.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 2.1.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 5 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 2.1.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 14 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 2.1.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 4 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 2.1.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 5 MB
    
    
    
    # --- 2.2 Cell Grouping and Group-Wise Information Specification ---
    # - 2.2.1 Retrieving Pseudotemporal Expression Vectors for Each Gene -
    setwd(wd)
    if (!exists("interest_cell_type_Branches", inherits = FALSE)) interest_cell_type_Branches = qs2::qs_read("./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_Branches.qs2")
    if (!exists("interest_cell_type_data", inherits = FALSE)) interest_cell_type_data = qs2::qs_read("./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2")
    
    # Dataset-specific alpha_TF and alpha_TG (gene-level quantile cutoffs; a
    # smaller value keeps more genes). First, with alpha_TG at its default, lower
    # alpha_TF as far as possible while section 2.2.2 still yields at least 5
    # groups; then, with alpha_TF fixed, lower alpha_TG under the same 5-group
    # constraint.
    if (dataset == "hEPG") {
      # Default setting
      # alpha_TF = 0.28; alpha_TG = 0.36 # 5 groups; baseline for adding more genes
      
      # Lower alpha_TF to keep more TFs
      # alpha_TF = 0.25; alpha_TG = 0.36 # 4 groups; raise alpha_TF back to reach 5
      # alpha_TF = 0.26; alpha_TG = 0.36 # 5 groups
      
      # Lower alpha_TG to keep more TGs
      # alpha_TF = 0.26; alpha_TG = 0.35 # 4 groups; raise alpha_TG back to reach 5
      alpha_TF = 0.26; alpha_TG = 0.36 # 5 groups
    } else if (dataset == "hESC") {
      # Default setting
      # alpha_TF = 0.28; alpha_TG = 0.36 # 19 groups; baseline for adding more genes
      
      # Lower alpha_TF to keep more TFs
      # alpha_TF = 0.03; alpha_TG = 0.36 # 4 groups; raise alpha_TF back to reach 5
      # alpha_TF = 0.04; alpha_TG = 0.36 # 6 groups
      
      # Lower alpha_TG to keep more TGs
      # alpha_TF = 0.04; alpha_TG = 0.26 # 4 groups; raise alpha_TG back to reach 5
      alpha_TF = 0.04; alpha_TG = 0.27 # 5 groups
    } else if (dataset == "mDC") {
      # Default setting
      # alpha_TF = 0.28; alpha_TG = 0.36 # 15 groups; baseline for adding more genes
      
      # Lower alpha_TF to keep more TFs
      # alpha_TF = 0.00; alpha_TG = 0.36 # 11 groups
      
      # Lower alpha_TG to keep more TGs
      alpha_TF = 0.00; alpha_TG = 0.00 # 6 groups
    } else if (dataset == "mESC") {
      # Default setting
      # alpha_TF = 0.28; alpha_TG = 0.36 # 137 groups; baseline for adding more genes
      
      # Lower alpha_TF to keep more TFs
      # alpha_TF = 0.00; alpha_TG = 0.36 # 8 groups
      
      # Lower alpha_TG to keep more TGs
      # alpha_TF = 0.00; alpha_TG = 0.03 # 1 group; raise alpha_TG back to reach 5
      alpha_TF = 0.00; alpha_TG = 0.04 # 5 groups
    } else {
      # Default settings
      alpha_TF = 0.28
      alpha_TG = 0.36
    }
    
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_genes_pseudotime_info = get_genes_pseudotime_info(
        interest_cell_type_Branches = interest_cell_type_Branches,
        interest_cell_type_data = interest_cell_type_data,
        alpha_TF = alpha_TF, alpha_TG = alpha_TG, alpha_cell = 1, 
        ncores = ncores, sparsity_cut = NULL
      )
    }))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 2.2.1] ", 
            length(interest_cell_type_genes_pseudotime_info[[dataset]][["Branches_TFs"]][[1]]), " TFs, ",
            length(interest_cell_type_genes_pseudotime_info[[dataset]][["Branches_TGs"]][[1]]), " TGs, ",
            print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_genes_pseudotime_info, file = "./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 2.2.1] 46 TFs, 345 TGs, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 11 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 2.2.1] 46 TFs, 345 TGs, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 9 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 2.2.1] 485 TFs, 7355 TGs, running: 0 hours 0 mins 2 secs, peak RAM: 0 GB 287 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 2.2.1] 722 TFs, 11550 TGs, running: 0 hours 0 mins 3 secs, peak RAM: 1 GB 379 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 2.2.1] 254 TFs, 6959 TGs, running: 0 hours 0 mins 2 secs, peak RAM: 0 GB 330 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 2.2.1] 398 TFs, 12081 TGs, running: 0 hours 0 mins 2 secs, peak RAM: 0 GB 900 MB
    
    
    # - 2.2.2 Grouping Cells and Calculating Valid (Non-Zero) Expression Values per Group -
    setwd(wd)
    if (!exists("interest_cell_type_genes_pseudotime_info", inherits = FALSE)) interest_cell_type_genes_pseudotime_info = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")
    
    n_cell = round(mean(unlist(
      interest_cell_type_genes_pseudotime_info[[1]][["Branches_n_cell"]]
    )))
    fit_scale_factor = 1.05
    points_x_for_fitting_nc_and_nmin = c(
      round(n_cell * 0.5 * fit_scale_factor),
      round(n_cell * 1.05),
      round(n_cell * 1.5 * fit_scale_factor)
    )
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, 
            " - 2.2.2] points_x_for_fitting_nc_and_nmin = c(", 
            paste(points_x_for_fitting_nc_and_nmin, collapse = ", "), ").")
    # [Benchmark - scDARI - demo - rep 1/2 - 2.2.2] points_x_for_fitting_nc_and_nmin = c(52, 105, 158).
    # [Benchmark - scDARI - demo - rep 2/2 - 2.2.2] points_x_for_fitting_nc_and_nmin = c(52, 105, 158).
    # [Benchmark - scDARI - hEPG - rep 1/1 - 2.2.2] points_x_for_fitting_nc_and_nmin = c(223, 446, 669).
    # [Benchmark - scDARI - hESC - rep 1/1 - 2.2.2] points_x_for_fitting_nc_and_nmin = c(398, 796, 1194).
    # [Benchmark - scDARI - mDC - rep 1/1 - 2.2.2] points_x_for_fitting_nc_and_nmin = c(201, 402, 603).
    # [Benchmark - scDARI - mESC - rep 1/1 - 2.2.2] points_x_for_fitting_nc_and_nmin = c(221, 442, 663).
    
    n_min_expected = 1
    points_y_for_fitting_nc_and_nmin = c(
      n_min_expected - 1, n_min_expected, n_min_expected + 1
    )
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, 
            " - 2.2.2] points_y_for_fitting_nc_and_nmin = c(", 
            paste(points_y_for_fitting_nc_and_nmin, collapse = ", "), ").")
    # [Benchmark - scDARI - demo - rep 1/2 - 2.2.2] points_y_for_fitting_nc_and_nmin = c(0, 1, 2).
    # [Benchmark - scDARI - demo - rep 2/2 - 2.2.2] points_y_for_fitting_nc_and_nmin = c(0, 1, 2).
    # [Benchmark - scDARI - hEPG - rep 1/1 - 2.2.2] points_y_for_fitting_nc_and_nmin = c(0, 1, 2).
    # [Benchmark - scDARI - hESC - rep 1/1 - 2.2.2] points_y_for_fitting_nc_and_nmin = c(0, 1, 2).
    # [Benchmark - scDARI - mDC - rep 1/1 - 2.2.2] points_y_for_fitting_nc_and_nmin = c(0, 1, 2).
    # [Benchmark - scDARI - mESC - rep 1/1 - 2.2.2] points_y_for_fitting_nc_and_nmin = c(0, 1, 2).
    
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_group = cell_grouping(
        interest_cell_type_genes_pseudotime_info = interest_cell_type_genes_pseudotime_info,
        points_x_for_fitting_nc_and_nmin = points_x_for_fitting_nc_and_nmin,
        points_y_for_fitting_nc_and_nmin = points_y_for_fitting_nc_and_nmin,
        ncores = ncores
      )
    }))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 2.2.2] Get ", 
            interest_cell_type_group[[1]][["Branches_n_group"]][[1]], " groups, n_min is ", 
            interest_cell_type_group[[1]][["n_min"]], ", ", print_run_stats(monitor))
    rm(n_cell, fit_scale_factor, points_x_for_fitting_nc_and_nmin, n_min_expected, points_y_for_fitting_nc_and_nmin)
    qs2::qs_save(interest_cell_type_group, file = "./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 2.2.2] Get 12 groups, n_min is 1, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 29 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 2.2.2] Get 12 groups, n_min is 1, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 14 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 2.2.2] Get 5 groups, n_min is 1, running: 0 hours 0 mins 3 secs, peak RAM: 0 GB 355 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 2.2.2] Get 5 groups, n_min is 1, running: 0 hours 0 mins 12 secs, peak RAM: 3 GB 65 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 2.2.2] Get 6 groups, n_min is 1, running: 0 hours 0 mins 2 secs, peak RAM: 1 GB 163 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 2.2.2] Get 5 groups, n_min is 1, running: 0 hours 0 mins 5 secs, peak RAM: 1 GB 504 MB
    
    
    
    
    ### --- Part 3: Constructing Initial GRNs ---
    # --- 3.1 Constructing an Initial GRN for Comprehensive TG-TF Pairs ---
    # - 3.1.1  Constructing an Initial GRN for Comprehensive Pairs -
    setwd(wd)
    if (!exists("interest_cell_type_data", inherits = FALSE)) interest_cell_type_data = qs2::qs_read("./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2")
    if (!exists("interest_cell_type_genes_pseudotime_info", inherits = FALSE)) interest_cell_type_genes_pseudotime_info = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_iGRN_all = calculate_iGRN(
        interest_cell_type_data = interest_cell_type_data,
        interest_cell_type_genes_pseudotime_info = interest_cell_type_genes_pseudotime_info
      )
    }))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 3.1.1] ", 
            ncol(interest_cell_type_iGRN_all[[1]]), " TFs, ",
            nrow(interest_cell_type_iGRN_all[[1]]), " TGs, ",
            sum(interest_cell_type_iGRN_all[[1]] > 0), " pairs, ",
            print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_iGRN_all, file = "./3 get iGRN/interest_cell_type_iGRN_all.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 3.1.1] 46 TFs, 345 TGs, 15870 pairs, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 12 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 3.1.1] 46 TFs, 345 TGs, 15870 pairs, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 12 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 3.1.1] 485 TFs, 7355 TGs, 3567175 pairs, running: 0 hours 0 mins 41 secs, peak RAM: 0 GB 466 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 3.1.1] 722 TFs, 11550 TGs, 8339100 pairs, running: 0 hours 3 mins 27 secs, peak RAM: 3 GB 33 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 3.1.1] 254 TFs, 6959 TGs, 1767586 pairs, running: 0 hours 0 mins 23 secs, peak RAM: 1 GB 121 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 3.1.1] 398 TFs, 12081 TGs, 4808238 pairs, running: 0 hours 0 mins 52 secs, peak RAM: 1 GB 525 MB
    
    
    # - 3.1.2 Filtering the Initial GRN by ChIP-Atlas Priors -
    setwd(wd)
    if (!exists("interest_cell_type_iGRN_all", inherits = FALSE)) interest_cell_type_iGRN_all = qs2::qs_read("./3 get iGRN/interest_cell_type_iGRN_all.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_iGRN = filter_iGRN_by_ChIP_Atlas_priors(
        interest_cell_type_iGRN = interest_cell_type_iGRN_all
      )
    }))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 3.1.2] ", 
            ncol(interest_cell_type_iGRN[[1]]), " TFs, ",
            nrow(interest_cell_type_iGRN[[1]]), " TGs, ",
            sum(interest_cell_type_iGRN[[1]] > 0), " pairs, ",
            print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_iGRN, file = "./3 get iGRN/interest_cell_type_iGRN.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 3.1.2] 46 TFs, 300 TGs, 9308 pairs, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 30 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 3.1.2] 46 TFs, 300 TGs, 9308 pairs, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 30 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 3.1.2] 485 TFs, 6814 TGs, 2049352 pairs, running: 0 hours 1 mins 18 secs, peak RAM: 0 GB 573 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 3.1.2] 721 TFs, 10372 TGs, 4280599 pairs, running: 0 hours 3 mins 38 secs, peak RAM: 2 GB 1016 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 3.1.2] 253 TFs, 6080 TGs, 999037 pairs, running: 0 hours 0 mins 42 secs, peak RAM: 0 GB 958 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 3.1.2] 397 TFs, 11371 TGs, 2703868 pairs, running: 0 hours 1 mins 38 secs, peak RAM: 1 GB 484 MB
    
    
    
    # --- 3.2 Setting the Regulatory Threshold tau ---
    setwd(wd)
    if (!exists("interest_cell_type_iGRN", inherits = FALSE)) interest_cell_type_iGRN = qs2::qs_read("./3 get iGRN/interest_cell_type_iGRN.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_tau = get_cell_type_tau(
        interest_cell_type_iGRN = interest_cell_type_iGRN
      )
    }))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 3.2] tau is ", 
            round(interest_cell_type_tau[1], 4), ", ",
            print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_tau, file = "./3 get iGRN/interest_cell_type_tau.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 3.2] tau is 0.095, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 3.2] tau is 0.095, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 3.2] tau is 0.095, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 112 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 3.2] tau is 0.095, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 249 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 3.2] tau is 0.095, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 52 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 3.2] tau is 0.095, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 152 MB
    
    
    
    # --- 3.3 Constructing the Branch iGRN ---
    setwd(wd)
    if (!exists("interest_cell_type_iGRN", inherits = FALSE)) interest_cell_type_iGRN = qs2::qs_read("./3 get iGRN/interest_cell_type_iGRN.qs2")
    if (!exists("interest_cell_type_group", inherits = FALSE)) interest_cell_type_group = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_branch_iGRN = get_branch_iGRN(
        interest_cell_type_iGRN = interest_cell_type_iGRN,
        interest_cell_type_group = interest_cell_type_group,
        ncores = ncores
      )
    }))
    message(
      "[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 3.3] ", 
      paste(unlist(lapply(interest_cell_type_branch_iGRN[[1]], ncol)), collapse = "/"), " TFs, ",
      paste(unlist(lapply(interest_cell_type_branch_iGRN[[1]], nrow)), collapse = "/"), " TGs, ",
      paste(sapply(
        interest_cell_type_branch_iGRN[[1]],
        function(df) sum(df > 0, na.rm = TRUE)
      ), collapse = "/"),
      " pairs, ", print_run_stats(monitor)
    )
    qs2::qs_save(interest_cell_type_branch_iGRN, file = "./3 get iGRN/interest_cell_type_branch_iGRN.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 3.3] 46 TFs, 300 TGs, 9308 pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 2 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 3.3] 46 TFs, 300 TGs, 9308 pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 2 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 3.3] 485 TFs, 6814 TGs, 2049352 pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 521 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 3.3] 721 TFs, 10372 TGs, 4280599 pairs, running: 0 hours 0 mins 1 secs, peak RAM: 1 GB 164 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 3.3] 253 TFs, 6080 TGs, 999037 pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 252 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 3.3] 397 TFs, 11371 TGs, 2703868 pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 726 MB
    
    
    
    
    ### --- Part 4: Developing DARI-Based GRN Regression Predictive Models for Each Branch ---
    # --- 4.1 Partitioning Training Sets ---
    setwd(wd)
    if (!exists("interest_cell_type_branch_iGRN", inherits = FALSE)) interest_cell_type_branch_iGRN = qs2::qs_read("./3 get iGRN/interest_cell_type_branch_iGRN.qs2")
    if (!exists("interest_cell_type_tau", inherits = FALSE)) interest_cell_type_tau = qs2::qs_read("./3 get iGRN/interest_cell_type_tau.qs2")
    if (!exists("interest_cell_type_group", inherits = FALSE)) interest_cell_type_group = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_branch_training_set = select_training_set(
        interest_cell_type_branch_iGRN = interest_cell_type_branch_iGRN,
        interest_cell_type_tau = interest_cell_type_tau,
        interest_cell_type_group = interest_cell_type_group,
        ncores = ncores
      )
    }))
    message(
      "[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 4.1] ", 
      paste(lapply(
        interest_cell_type_branch_training_set[[1]], nrow
      ), collapse = ","),
      " training pairs, ", print_run_stats(monitor)
    )
    qs2::qs_save(interest_cell_type_branch_training_set, file = "./4 Build Prediction Model/interest_cell_type_branch_training_set.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 4.1] 46,46 training pairs, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 78 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 4.1] 46,46 training pairs, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 73 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 4.1] 486,486 training pairs, running: 0 hours 3 mins 52 secs, peak RAM: 0 GB 684 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 4.1] 721,721 training pairs, running: 0 hours 11 mins 10 secs, peak RAM: 2 GB 1014 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 4.1] 254,254 training pairs, running: 0 hours 1 mins 37 secs, peak RAM: 2 GB 698 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 4.1] 397,397 training pairs, running: 0 hours 8 mins 20 secs, peak RAM: 1 GB 456 MB
    
    
    
    # --- 4.2 Initializing Parameters ---
    setwd(wd)
    monitor = suppressMessages(peakRAM::peakRAM({initial_params = initialize_params()}))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 4.2] ", print_run_stats(monitor))
    qs2::qs_save(initial_params, file = "./4 Build Prediction Model/initial_params.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 4.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 4.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 4.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 4.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 4.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 4.2] running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 0 MB
    
    
    
    # --- 4.3 Training Models for Each Branch ---
    setwd(wd)
    if (!exists("interest_cell_type_branch_training_set", inherits = FALSE)) interest_cell_type_branch_training_set = qs2::qs_read("./4 Build Prediction Model/interest_cell_type_branch_training_set.qs2")
    if (!exists("initial_params", inherits = FALSE)) initial_params = qs2::qs_read("./4 Build Prediction Model/initial_params.qs2")
    if (!exists("interest_cell_type_group", inherits = FALSE)) interest_cell_type_group = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
    if (!exists("interest_cell_type_tau", inherits = FALSE)) interest_cell_type_tau = qs2::qs_read("./3 get iGRN/interest_cell_type_tau.qs2")
    if (!exists("interest_cell_type_genes_pseudotime_info", inherits = FALSE)) interest_cell_type_genes_pseudotime_info = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_branch_model_train_all = model_train(
        interest_cell_type_branch_training_set = interest_cell_type_branch_training_set,
        initial_params = initial_params, interest_cell_type_group = interest_cell_type_group,
        interest_cell_type_tau = interest_cell_type_tau,
        interest_cell_type_genes_pseudotime_info = interest_cell_type_genes_pseudotime_info,
        ncores = ncores
      )
    }))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 4.3] ", print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_branch_model_train_all, file = "./4 Build Prediction Model/interest_cell_type_branch_model_train_all.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 4.3] running: 0 hours 5 mins 2 secs, peak RAM: 0 GB 6 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 4.3] running: 0 hours 4 mins 54 secs, peak RAM: 0 GB 5 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 4.3] running: 0 hours 12 mins 28 secs, peak RAM: 0 GB 84 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 4.3] running: 0 hours 9 mins 23 secs, peak RAM: 0 GB 148 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 4.3] running: 0 hours 4 mins 1 secs, peak RAM: 0 GB 36 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 4.3] running: 0 hours 4 mins 22 secs, peak RAM: 0 GB 64 MB
    
    interest_cell_type_branch_model_train = interest_cell_type_branch_model_train_all
    for (cell_type in names(interest_cell_type_branch_model_train)) {
      df = interest_cell_type_branch_model_train[[cell_type]][["best_pred_result"]]
      bad_flag = with(df, theta_p < interest_cell_type_tau[cell_type] | theta_difference > 0.1)
      rownames_filtered = rownames(df)[bad_flag]
      interest_cell_type_branch_model_train[[cell_type]][["best_pred_result"]] = df[!bad_flag, ]
      for (n in seq_len(length(interest_cell_type_branch_model_train[[cell_type]]) - 1)) {
        lst = interest_cell_type_branch_model_train[[cell_type]][[paste0("branch", n)]]
        interest_cell_type_branch_model_train[[cell_type]][[paste0("branch", n)]] =
          lst[!names(lst) %in% rownames_filtered]
      }
    }
    qs2::qs_save(interest_cell_type_branch_model_train, file = "./4 Build Prediction Model/interest_cell_type_branch_model_train.qs2")
    
    
    
    
    ### --- Part 5: Predicting GRN ---
    # --- 5.1 Getting Data for Inferring GRN ---
    setwd(wd)
    if (!exists("interest_cell_type_branch_iGRN", inherits = FALSE)) interest_cell_type_branch_iGRN = qs2::qs_read("./3 get iGRN/interest_cell_type_branch_iGRN.qs2")
    if (!exists("interest_cell_type_group", inherits = FALSE)) interest_cell_type_group = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_branch_data_for_GRN_infer = get_data_for_inferring_GRN(
        interest_cell_type_branch_iGRN = interest_cell_type_branch_iGRN,
        interest_cell_type_group = interest_cell_type_group,
        n_part = ncores, ncores = ncores
      )
    }))
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 5.1] ", print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_branch_data_for_GRN_infer, file = "./5 Infer GRN/interest_cell_type_branch_data_for_GRN_infer.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 5.1] running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 39 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 5.1] running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 39 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 5.1] running: 0 hours 0 mins 21 secs, peak RAM: 1 GB 39 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 5.1] running: 0 hours 0 mins 46 secs, peak RAM: 2 GB 952 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 5.1] running: 0 hours 0 mins 23 secs, peak RAM: 2 GB 384 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 5.1] running: 0 hours 0 mins 40 secs, peak RAM: 1 GB 448 MB
    
    
    
    # --- 5.2 Inferring the Branch GRN ---
    setwd(wd)
    if (!exists("interest_cell_type_branch_data_for_GRN_infer", inherits = FALSE)) interest_cell_type_branch_data_for_GRN_infer = qs2::qs_read("./5 Infer GRN/interest_cell_type_branch_data_for_GRN_infer.qs2")
    if (!exists("interest_cell_type_tau", inherits = FALSE)) interest_cell_type_tau = qs2::qs_read("./3 get iGRN/interest_cell_type_tau.qs2")
    if (!exists("interest_cell_type_branch_model_train", inherits = FALSE)) interest_cell_type_branch_model_train = qs2::qs_read("./4 Build Prediction Model/interest_cell_type_branch_model_train.qs2")
    if (!exists("interest_cell_type_group", inherits = FALSE)) interest_cell_type_group = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")
    ncores_5.2 = if (dataset == "hESC") max(1, round(ncores / 4)) else ncores 
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_pGRN = infer_GRN(
        interest_cell_type_branch_data_for_GRN_infer = interest_cell_type_branch_data_for_GRN_infer,
        interest_cell_type_tau = interest_cell_type_tau,
        interest_cell_type_branch_model_train = interest_cell_type_branch_model_train,
        interest_cell_type_group = interest_cell_type_group,
        select_cell_type = NULL, select_branch = NULL,
        each = ceiling(max(sapply(
          interest_cell_type_branch_data_for_GRN_infer[[1]][
            -length(interest_cell_type_branch_data_for_GRN_infer[[1]])
          ], nrow
        )) / ncores_5.2), 
        ncores = ncores_5.2
      )
    })); gc()
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 5.2] ncores = ", ncores_5.2, 
            " | object size is ", round(object.size(interest_cell_type_pGRN)/1024^3, digits = 1), " GB | ", print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_pGRN, file = "./5 Infer GRN/interest_cell_type_pGRN.qs2") 
    rm(ncores_5.2)
    # [Benchmark - scDARI - demo - rep 1/2 - 5.2] ncores = 78 | object size is 0 GB | running: 0 hours 0 mins 2 secs, peak RAM: 0 GB 11 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 5.2] ncores = 78 | object size is 0 GB | running: 0 hours 0 mins 2 secs, peak RAM: 0 GB 11 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 5.2] ncores = 78 | object size is 0 GB | running: 0 hours 6 mins 38 secs, peak RAM: 0 GB 611 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 5.2] ncores = 20 | object size is 0 GB | running: 0 hours 19 mins 31 secs, peak RAM: 1 GB 222 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 5.2] ncores = 78 | object size is 0 GB | running: 0 hours 2 mins 2 secs, peak RAM: 0 GB 354 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 5.2] ncores = 78 | object size is 0 GB | running: 0 hours 7 mins 40 secs, peak RAM: 0 GB 783 MB
    
    
    
    # --- 5.3 Selecting Best Prediction for Each TF-TG ---
    setwd(wd)
    if (!exists("interest_cell_type_pGRN", inherits = FALSE)) interest_cell_type_pGRN = qs2::qs_read("./5 Infer GRN/interest_cell_type_pGRN.qs2"); gc()
    if (!exists("interest_cell_type_genes_pseudotime_info", inherits = FALSE)) interest_cell_type_genes_pseudotime_info = qs2::qs_read("./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2")
    if (!exists("interest_cell_type_iGRN", inherits = FALSE)) interest_cell_type_iGRN = qs2::qs_read("./3 get iGRN/interest_cell_type_iGRN.qs2")
    if (!exists("Basic_Info", inherits = FALSE)) Basic_Info = qs2::qs_read("./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2")
    if (!exists("interest_cell_type_tau", inherits = FALSE)) interest_cell_type_tau = qs2::qs_read("./3 get iGRN/interest_cell_type_tau.qs2")
    if (!exists("interest_cell_type_branch_data_for_GRN_infer", inherits = FALSE)) interest_cell_type_branch_data_for_GRN_infer = qs2::qs_read("./5 Infer GRN/interest_cell_type_branch_data_for_GRN_infer.qs2")
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_pGRN = select_best_prediction(
        interest_cell_type_pGRN = interest_cell_type_pGRN,
        interest_cell_type_genes_pseudotime_info = interest_cell_type_genes_pseudotime_info,
        interest_cell_type_iGRN = interest_cell_type_iGRN, Basic_Info = Basic_Info,
        interest_cell_type_tau = interest_cell_type_tau,
        each = ceiling(max(sapply(
          interest_cell_type_branch_data_for_GRN_infer[[1]][
            -length(interest_cell_type_branch_data_for_GRN_infer[[1]])
          ], nrow
        )) / ncores), ncores = ncores
      )
    })); gc()
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 5.3] ", 
            nrow(interest_cell_type_pGRN[[1]][["pred_summary"]]), " pairs remaining, ", print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_pGRN, file = "./5 Infer GRN/interest_cell_type_pGRN.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 5.3] 9177 pairs remaining, running: 0 hours 0 mins 10 secs, peak RAM: 0 GB 26 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 5.3] 9177 pairs remaining, running: 0 hours 0 mins 11 secs, peak RAM: 0 GB 26 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 5.3] 2021407 pairs remaining, running: 0 hours 4 mins 43 secs, peak RAM: 1 GB 341 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 5.3] 4162986 pairs remaining, running: 0 hours 13 mins 46 secs, peak RAM: 8 GB 59 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 5.3] 963818 pairs remaining, running: 0 hours 2 mins 4 secs, peak RAM: 1 GB 781 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 5.3] 2349546 pairs remaining, running: 0 hours 4 mins 50 secs, peak RAM: 2 GB 57 MB
    
    
    
    # --- 5.4 Filtering GRN ---
    setwd(wd)
    if (!exists("interest_cell_type_pGRN", inherits = FALSE)) interest_cell_type_pGRN = qs2::qs_read("./5 Infer GRN/interest_cell_type_pGRN.qs2"); gc()
    monitor = suppressMessages(peakRAM::peakRAM({
      interest_cell_type_pGRN = filter_GRN(
        interest_cell_type_pGRN = interest_cell_type_pGRN
      )
    })); gc()
    message("[Benchmark - ", method, " - ", dataset, " - rep ", rep_time, "/", rt, " - 5.4] ", 
            nrow(interest_cell_type_pGRN[[1]][["pred_summary_loose"]]), " loose pairs, ",
            nrow(interest_cell_type_pGRN[[1]][["pred_summary_strict"]]), " strict pairs, ", print_run_stats(monitor))
    qs2::qs_save(interest_cell_type_pGRN, file = "./5 Infer GRN/interest_cell_type_pGRN.qs2")
    # [Benchmark - scDARI - demo - rep 1/2 - 5.4] 8993 loose pairs, 8993 strict pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 28 MB
    # [Benchmark - scDARI - demo - rep 2/2 - 5.4] 8993 loose pairs, 8993 strict pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 28 MB
    # [Benchmark - scDARI - hEPG - rep 1/1 - 5.4] 1980986 loose pairs, 1980986 strict pairs, running: 0 hours 0 mins 10 secs, peak RAM: 2 GB 123 MB
    # [Benchmark - scDARI - hESC - rep 1/1 - 5.4] 4079757 loose pairs, 4079757 strict pairs, running: 0 hours 0 mins 16 secs, peak RAM: 3 GB 636 MB
    # [Benchmark - scDARI - mDC - rep 1/1 - 5.4] 944542 loose pairs, 944542 strict pairs, running: 0 hours 0 mins 3 secs, peak RAM: 1 GB 471 MB
    # [Benchmark - scDARI - mESC - rep 1/1 - 5.4] 2302557 loose pairs, 2302557 strict pairs, running: 0 hours 0 mins 11 secs, peak RAM: 1 GB 937 MB
    
    
    
    
    ### --- Part 6: Build the GRN for Benchmark Evaluation ---
    DF = interest_cell_type_pGRN[[dataset]][["pred_summary_loose"]][, c("TF", "TG", "IS")]
    colnames(DF)[3] = "weight"
    
    # Sort by weight descending; remove invalid values and self-loops
    outDF = DF[with(DF, order(-weight)), ]
    outDF = outDF[is.finite(outDF$weight), ] # Remove NA/Inf values (undefined edges)
    outDF = outDF[outDF$TF != outDF$TG, ] # Remove self-regulatory loops
    
    # The mouse ground truth uses uppercase symbols; restore that capitalization.
    if (org == "mouse") {
      outDF$TF = toupper(outDF$TF)
      outDF$TG = toupper(outDF$TG)
      rownames(outDF) = paste0(outDF$TF, "_to_", outDF$TG)
    }
    
    
    
    
    ### --- Part 7: Save Results ---
    end_time = Sys.time()
    runtime = format(end_time - start_time)
    message("[Benchmark - ", method, " - ", dataset, "] Run count: ", rep_time, "/", rt, ", run time: ", runtime, ".")
    # [Benchmark - scDARI - demo] Run count: 1/2, run time: 5.759934 mins.
    # [Benchmark - scDARI - demo] Run count: 2/2, run time: 5.631988 mins.
    # [Benchmark - scDARI - hEPG] Run count: 1/1, run time: 31.39887 mins.
    # [Benchmark - scDARI - hESC] Run count: 1/1, run time: 1.077832 hours.
    # [Benchmark - scDARI - mDC] Run count: 1/1, run time: 13.44934 mins.
    # [Benchmark - scDARI - mESC] Run count: 1/1, run time: 30.60979 mins.
    
    # Store GRN results and runtime for this replicate
    results_scDARI[[rep_time]] = list(GRN = outDF, time = runtime)
  }
  
  
  
  
  ### --- Part 8: Runtime Statistics Calculation ---
  # Time unit conversion factors (base unit: seconds)
  u = c(secs = 1, mins = 60, hours = 3600, days = 86400)
  s = sapply(results_scDARI, `[[`, "time")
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
  # [Benchmark - scDARI - demo] Runtime Statistics:
  # Minimum       : 5.631988 mins
  # Lower Quartile: 5.663974 mins
  # Median        : 5.695961 mins
  # Mean          : 5.695961 mins
  # Upper Quartile: 5.727948 mins
  # Maximum       : 5.759934 mins
  
  # [Benchmark - scDARI - hEPG] Runtime Statistics:
  # Minimum       : 31.398870 mins
  # Lower Quartile: 31.398870 mins
  # Median        : 31.398870 mins
  # Mean          : 31.398870 mins
  # Upper Quartile: 31.398870 mins
  # Maximum       : 31.398870 mins
  
  # [Benchmark - scDARI - hESC] Runtime Statistics:
  # Minimum       : 1.077832 hours
  # Lower Quartile: 1.077832 hours
  # Median        : 1.077832 hours
  # Mean          : 1.077832 hours
  # Upper Quartile: 1.077832 hours
  # Maximum       : 1.077832 hours
  
  # [Benchmark - scDARI - mDC] Runtime Statistics:
  # Minimum       : 13.449340 mins
  # Lower Quartile: 13.449340 mins
  # Median        : 13.449340 mins
  # Mean          : 13.449340 mins
  # Upper Quartile: 13.449340 mins
  # Maximum       : 13.449340 mins
  
  # [Benchmark - scDARI - mESC] Runtime Statistics:
  # Minimum       : 30.609790 mins
  # Lower Quartile: 30.609790 mins
  # Median        : 30.609790 mins
  # Mean          : 30.609790 mins
  # Upper Quartile: 30.609790 mins
  # Maximum       : 30.609790 mins
  
  # Save all benchmark results to file using qs2 serialization
  qs2::qs_save(results_scDARI, "results_scDARI.qs2")
  
  
  
  
  ### --- Part 9: Check Stability of the Results ---
  # On demo, compare the two runs. Agreement indicates a stable solution, 
  # so later datasets need only one run; otherwise keep repeated runs. 
  if (dataset == "demo") {
    GRN1 = results_scDARI[[1]][["GRN"]]
    GRN2 = results_scDARI[[2]][["GRN"]]
    GRN1$weight = round(GRN1$weight, digits = 3)
    GRN2$weight = round(GRN2$weight, digits = 3)
    if (identical(GRN1, GRN2)) {
      message("The two demo runs of ", method, " agree, so the method is stable and later datasets are run once.")
      repeated_times = 1
    } else {
      message("The two demo runs of ", method, " differ, so later datasets are run multiple times.")
    }
  }
  # The two demo runs of scDARI agree, so the method is stable and later datasets are run once.
}





##### 4. Check Results #####
results_scDARI_all = list()
for (dataset in datasets) {
  wd = paste0(od, "3-benchmark/6-", method, "/", dataset)
  results_scDARI_all[[dataset]] = qs2::qs_read(paste0(wd, "/results_scDARI.qs2"))
}
