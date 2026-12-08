##################################################
#                                                #
#       Apply scDARI on human LUAD dataset       #
#                                                #
##################################################

# Environment used during development: R 4.4.1.

# scDARI application on LUAD scRNA-seq data.
dataset = "LUAD"


### Root working directory path.
wd <- "/mnt/i/scDARI_Paper/5-apply"
dir.create(wd, recursive = TRUE, showWarnings = TRUE)
setwd(wd)


### Install packages.
# Install BiocManager if it is missing, then use it for Bioconductor packages.
if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
# Bioconductor version 3.20 (BiocManager 1.30.27), R 4.4.1 (2024-06-14).
# Bioconductor version '3.20' is out-of-date; the current release '3.23' is
# available with R 4.6; see https://bioconductor/install.

# Install celldex if it is missing; V8 is a celldEX dependency.
if (!requireNamespace("celldex", quietly = TRUE)) {
  if (!requireNamespace("V8", quietly = TRUE)) {
    install.packages("V8")
  }
  BiocManager::install("celldex")
}
message("The version of Bioconductor package [V8] is ", packageVersion("V8"))
# The version of Bioconductor package [V8] is 8.2.1
message("The version of Bioconductor package [celldex] is ", packageVersion("celldex"))
# The version of Bioconductor package [celldex] is 1.16.0.

# Install SingleR if it is missing.
if (!requireNamespace("SingleR", quietly = TRUE)) {
  BiocManager::install("SingleR")
}
message("The version of Bioconductor package [SingleR] is ", packageVersion("SingleR"))
# The version of Bioconductor package [SingleR] is 2.8.0.

# Install SCEVAN if it is missing, together with its yaGST dependency.
if (!requireNamespace("SCEVAN", quietly = TRUE)) {
  if (!requireNamespace("scran", quietly = TRUE)) {
    BiocManager::install("scran")
  }
  if (!requireNamespace("yaGST", quietly = TRUE)) {
    # remotes::install_github("miccec/yaGST", upgrade = "never")
    devtools::install_github("miccec/yaGST")
  }
  devtools::install_github("AntonioDeFalco/SCEVAN")
  # Fallback if the GitHub install fails: download
  # https://github.com/AntonioDeFalco/SCEVAN/archive/refs/heads/main.zip into wd
  # and install locally, e.g.
  # remotes::install_local("SCEVAN-main.zip", dependencies = TRUE).
}
message("The version of Bioconductor package [scran] is ", packageVersion("scran"))
# The version of Bioconductor package [scran] is 1.30.2
message("The version of Bioconductor package [yaGST] is ", packageVersion("yaGST"))
# The version of Bioconductor package [yaGST] is 2017.8.25
message("The version of Bioconductor package [SCEVAN] is ", packageVersion("SCEVAN"))
# The version of Bioconductor package [SCEVAN] is 1.0.3.

library(scDARI)


### Use one fewer than the number of physical cores so the machine stays responsive.
ncores <- max(1, parallel::detectCores(logical = FALSE) - 1)
message("Number of available parallel cores: ncores = ", ncores, ".")
# Number of available parallel cores: ncores = 78.





########## Part 0: Data Preparation ##########
# Goal of Part 0: turn the raw GEO sample into a clean Seurat object that holds
# the malignant LUAD cells, ready for scDARI. The pipeline combines:
#   1) standard quality control and Seurat preprocessing (normalization, HVG,
#      PCA, clustering, UMAP);
#   2) reference-based annotation with SingleR and celldex, which is reliable
#      for normal immune, stromal, and endothelial cells;
#   3) copy-number variation (CNV) analysis with SCEVAN to detect malignant
#      cells;
#   4) marker-based lineage scoring as an independent third line of evidence;
#   5) a conservative integration of the three lines into the final labels,
#      stored in scRNAseq@meta.data$annotations;
#   6) saved intermediate objects and tables for stepwise checks and resuming.




##### 0.1 Download data #####
setwd(wd)


### Create the raw-data directory
raw_data_path <- file.path(wd, "raw_data")
dir.create(raw_data_path, recursive = TRUE, showWarnings = TRUE)
message("The path to raw data is: ", raw_data_path, ".")
# The path to raw data is: /mnt/i/scDARI_Paper/5-apply/raw_data.


### Record the data source and the submitter's description
# Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10173944
# Made public on 2026-11-06.
# The submitter reports the following processing and quality control:
# Raw 10X reads were aligned to GRCh38 with Cell Ranger 7.1.0, which also called
# barcodes and counted UMIs. CellBender removed ambient RNA. Counts were merged
# in scanpy 1.8.2 and filtered with: minimum counts per cell 1000; minimum genes
# per cell 200; maximum mitochondrial percentage 20%; minimum complexity
# log10(nGenes/nUMI) 0.8. Scrublet (RRID:SCR_018098) removed doublets with
# default settings, and genes detected in fewer than 10 cells were removed.
# Assembly: hg38.


### Define the three GEO source files
# The sample ships three standard 10X files: barcodes, features, and the matrix.
base <- "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10173nnn/GSM10173944/suppl/GSM10173944%5FLung%2Dtumor%2D10"
urls <- c(
  "GSM10173944_Lung-tumor-10.barcodes.tsv.gz" = paste0(base, "%2Ebarcodes%2Etsv%2Egz"),
  "GSM10173944_Lung-tumor-10.features.tsv.gz" = paste0(base, "%2Efeatures%2Etsv%2Egz"),
  "GSM10173944_Lung-tumor-10.matrix.mtx.gz"   = paste0(base, "%2Ematrix%2Emtx%2Egz")
)

# Allow the large matrix download to run without a timeout.
options(timeout = 99999)

# Expected byte sizes verify each download and support resuming.
expected_sizes <- c(
  "GSM10173944_Lung-tumor-10.barcodes.tsv.gz" = 25716,
  "GSM10173944_Lung-tumor-10.features.tsv.gz" = 304728,
  "GSM10173944_Lung-tumor-10.matrix.mtx.gz"   = 33514341
)


### Download with size verification and resume support
# Re-download a file only when it is missing or its size differs from expected;
# otherwise skip it. This makes the loop safe to re-run after interruption.
for (nm in names(urls)) {
  fp <- file.path(raw_data_path, nm)
  if (!file.exists(fp) || file.size(fp) != expected_sizes[nm]) {
    t0 <- Sys.time()
    download.file(urls[[nm]], fp, mode = "wb", quiet = FALSE)
    message(sprintf("Downloaded %s in %s", nm, format(Sys.time() - t0)))
  } else {
    message(sprintf("Skipping %s (exists, size OK)", nm))
  }
}
# Example run log from the original download.
# trying URL 'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10173nnn/GSM10173944/suppl/GSM10173944%5FLung%2Dtumor%2D10%2Ebarcodes%2Etsv%2Egz'
# Content type 'application/x-gzip' length 25716 bytes (25 KB)
# downloaded 25 KB
# Download time: 1.201873 secs
#
# trying URL 'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10173nnn/GSM10173944/suppl/GSM10173944%5FLung%2Dtumor%2D10%2Efeatures%2Etsv%2Egz'
# Content type 'application/x-gzip' length 304728 bytes (297 KB)
# downloaded 297 KB
# Download time: 12.85422 secs
#
# trying URL 'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10173nnn/GSM10173944/suppl/GSM10173944%5FLung%2Dtumor%2D10%2Ematrix%2Emtx%2Egz'
# Content type 'application/x-gzip' length 33514341 bytes (32.0 MB)
# downloaded 32.0 MB
# Download time: 31.45909 mins

# List the files present after the download.
list.files(raw_data_path)
# [1] "GSM10173944_Lung-tumor-10.barcodes.tsv.gz" "GSM10173944_Lung-tumor-10.features.tsv.gz" "GSM10173944_Lung-tumor-10.matrix.mtx.gz"




##### 0.2 Load data #####
setwd(wd)


### Build a standard 10X directory with symbolic links
std_dir <- file.path(raw_data_path, "std_10x")
dir.create(std_dir, recursive = TRUE, showWarnings = TRUE)

# Link the three files to the standard 10X names without moving the originals.
file.symlink(
  list.files(raw_data_path, pattern = "\\.gz$", full.names = TRUE),
  file.path(std_dir, c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"))
)
# [1] TRUE TRUE TRUE


### Read the 10X data into a Seurat object
# Read10X parses the three linked files; CreateSeuratObject stores them together.
t0 <- Sys.time()
scRNAseq <- Seurat::Read10X(std_dir) |>
  Seurat::CreateSeuratObject(project = "LUAD")
message("Running time: ", format(Sys.time() - t0), ".")
# Running time: 8.472568 secs.


### Ensure the Assay5 (v5) format required by scDARI
# Current Seurat versions already create an Assay5 object; convert a legacy v4
# Assay only when the active assay is still of class "Assay".
if (class(scRNAseq[["RNA"]]) == "Assay") {
  scRNAseq[["RNA"]] <- SeuratObject::CreateAssay5Object(
    counts = scRNAseq[["RNA"]]@counts
  )
}

# Inspect the resulting object.
print(scRNAseq)
# An object of class Seurat
# 33538 features across 4833 samples within 1 assay
# Active assay: RNA (33538 features, 0 variable features)
#  1 layer present: counts

rm(raw_data_path, std_dir, base, urls, expected_sizes, nm, fp, t0)
qs2::qs_save(scRNAseq, file = "./scRNAseq_0.2.qs2")




##### 0.3 Quality control and cell filtering #####
setwd(wd)
scRNAseq <- qs2::qs_read("./scRNAseq_0.2.qs2")


### Compute the mitochondrial UMI percentage
# Human mitochondrial genes use the "MT-" prefix. PercentageFeatureSet returns
# the share of each cell's UMIs coming from those genes as percent.mt. A high
# value commonly indicates a broken membrane or an apoptotic cell.
scRNAseq[["percent.mt"]] <- Seurat::PercentageFeatureSet(
  object = scRNAseq, pattern = "^MT-"
)

print(head(scRNAseq@meta.data))
#                    orig.ident nCount_RNA nFeature_RNA percent.mt
# AAACCCAAGGTCACCC-1       LUAD      41685         5924   5.512774
# AAACCCATCTAATTCC-1       LUAD       3300         1157  11.454545
# AAACCCATCTGCATAG-1       LUAD       3469         1241   8.359758
# AAACGAACACTCTAGA-1       LUAD       4806         1197   6.034124
# AAACGCTAGAGCAAGA-1       LUAD       3057         1076   2.028132
# AAACGCTAGGAAGTCC-1       LUAD       3624         1155   8.112583

print(summary(scRNAseq[["percent.mt"]]))
#   percent.mt
# Min.   : 0.000
# 1st Qu.: 5.413
# Median : 7.305
# Mean   :12.191
# 3rd Qu.: 9.934
# Max.   :98.767


### Visualize the three quality-control metrics
# VlnPlot shows the distribution of gene count, UMI count, and percent.mt.
p_qc_before <- Seurat::VlnPlot(
  object = scRNAseq,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  pt.size = 0.01, alpha = 0.01, ncol = 3
) & ggplot2::theme(
  plot.title   = ggplot2::element_text(size = 7, hjust = 0.5),
  axis.title   = ggplot2::element_text(size = 6),
  axis.title.x = ggplot2::element_blank(),
  axis.text    = ggplot2::element_text(size = 6),
  axis.text.x  = ggplot2::element_text(angle = 0, hjust = 0.5)
)
# print(p_qc_before)
ggplot2::ggsave(
  filename = file.path(wd, "0.3_QC_violin_before.png"), plot = p_qc_before,
  width = 4, height = 2.5, dpi = 300
)


### Filter low-quality cells
n_before <- ncol(scRNAseq) # Keep the pre-filter count for the removed-cell tally.
scRNAseq <- subset(
  scRNAseq, subset =
    nFeature_RNA >= 200 &  # Remove empty droplets or debris with too few genes.
    nFeature_RNA <= 5000 & # Remove likely doublets with an abnormally high gene count.
    nCount_RNA   >= 500 &  # Remove cells with very low total UMI.
    percent.mt < 20        # Remove damaged or apoptotic cells (same 20% cutoff as the submitter).
)
message("QC filtering done: ", n_before, " -> ", ncol(scRNAseq),
        " cells (removed ", n_before - ncol(scRNAseq), ").")
# QC filtering done: 4833 -> 4105 cells (removed 728).

rm(n_before, p_qc_before)
qs2::qs_save(scRNAseq, file = "./scRNAseq_0.3.qs2")




##### 0.4 Normalization, variable features, scaling, and PCA #####
setwd(wd)
scRNAseq <- qs2::qs_read("./scRNAseq_0.3.qs2")


### Normalize the counts
# LogNormalize first scales each cell to a library size of 1e4 and then applies
# log1p, producing comparable log-normalized values in the data layer.
scRNAseq <- Seurat::NormalizeData(
  object = scRNAseq, normalization.method = "LogNormalize",
  scale.factor = 1e4, verbose = FALSE
)


### Select highly variable features
# Keep the 2000 most variable genes (HVGs); PCA is run on these to focus on
# biological signal and reduce computation.
scRNAseq <- Seurat::FindVariableFeatures(
  object = scRNAseq, selection.method = "vst",
  nfeatures = 2000, verbose = FALSE
)


### Scale the data
# Center and scale the HVGs (mean 0, variance 1), which is required before PCA.
scRNAseq <- Seurat::ScaleData(object = scRNAseq, verbose = FALSE)


### Run principal component analysis
# Linear dimensionality reduction on the HVGs; 30 PCs suffice for clustering and
# UMAP in the next section.
scRNAseq <- Seurat::RunPCA(object = scRNAseq, npcs = 30, verbose = FALSE)

qs2::qs_save(scRNAseq, file = "./scRNAseq_0.4.qs2")




##### 0.5 Clustering and dimensionality-reduction visualization #####
setwd(wd)
scRNAseq <- qs2::qs_read("./scRNAseq_0.4.qs2")


### Build the neighbor graph
# Construct the KNN/SNN graph from the first 20 PCs.
scRNAseq <- Seurat::FindNeighbors(
  object = scRNAseq, dims = 1:20, verbose = FALSE
)


### Cluster the cells
# Louvain community detection on the SNN graph at resolution 0.5.
scRNAseq <- Seurat::FindClusters(
  object = scRNAseq, resolution = 0.5, verbose = FALSE
)


### Compute the UMAP embedding
# Nonlinear two-dimensional embedding from the first 20 PCs, used for plotting.
scRNAseq <- Seurat::RunUMAP(
  object = scRNAseq, dims = 1:20, verbose = FALSE
)


### Plot clusters before annotation
# Baseline UMAP colored only by unsupervised cluster, with cluster numbers.
p_umap_cluster <- Seurat::DimPlot(
  object = scRNAseq, label = TRUE, repel = TRUE, label.size = 2.5
) + ggplot2::ggtitle("Seurat clusters (before annotation)") &
  ggplot2::theme(
    plot.title = ggplot2::element_text(size = 7, hjust = 0.5),
    axis.title = ggplot2::element_blank(),
    axis.text  = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    axis.line  = ggplot2::element_blank(),
    legend.text        = ggplot2::element_text(size = 6),
    legend.key.height  = grid::unit(0.06, "cm"),
    legend.key.width   = grid::unit(0.06, "cm"),
    legend.spacing.y   = grid::unit(1, "cm"),
    legend.box.spacing = grid::unit(0.05, "cm")
  )
# print(p_umap_cluster)
ggplot2::ggsave(
  filename = file.path(wd, "0.5_UMAP_clusters.png"), plot = p_umap_cluster,
  width = 3, height = 2.5, dpi = 300
)

rm(p_umap_cluster)
qs2::qs_save(scRNAseq, file = "./scRNAseq_0.5.qs2")




##### 0.6 Reference-based annotation with SingleR and celldex #####
# SingleR assigns labels by correlating each cell's expression profile with a
# labeled reference supplied by celldex, which is maintained on Bioconductor.
# Two complementary references are used:
#   - HumanPrimaryCellAtlasData (HPCA): broad primary-cell coverage, suitable
#     for major lineages;
#   - MonacoImmuneData: sorted bulk immune reference, giving finer immune labels.

setwd(wd)
scRNAseq <- qs2::qs_read("./scRNAseq_0.5.qs2")


### Set up local storage for annotation
ca_dir     <- file.path(wd, "0 Cell Annotation")
fig_dir    <- file.path(ca_dir, "figures")       # Figures.
res_dir    <- file.path(ca_dir, "results")       # Intermediate results.
ref_dir    <- file.path(ca_dir, "reference")     # celldex reference databases.
scevan_dir <- file.path(ca_dir, "SCEVAN_output") # SCEVAN output files.
for (d in c(ca_dir, fig_dir, res_dir, ref_dir, scevan_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = TRUE)
}



##### 0.6.1 Prepare and cache the reference databases
# The first run downloads the references from ExperimentHub; later runs read the
# cached copies, avoiding repeated downloads.
hpca_ref_path <- file.path(ref_dir, "celldex_HPCA.qs2")
monaco_ref_path <- file.path(ref_dir, "celldex_Monaco.qs2")

t0 <- Sys.time()
if (!file.exists(hpca_ref_path)) {
  ref_hpca <- celldex::HumanPrimaryCellAtlasData(ensembl = FALSE)
  qs2::qs_save(ref_hpca, hpca_ref_path)
} else {
  ref_hpca <- qs2::qs_read(hpca_ref_path)
}
message("HPCA reference ready (", ncol(ref_hpca), " reference samples), elapsed: ",
        format(Sys.time() - t0), ".")
# HPCA reference ready (713 reference samples), elapsed: 6.358266 mins.

t0 <- Sys.time()
if (!file.exists(monaco_ref_path)) {
  ref_monaco <- celldex::MonacoImmuneData(ensembl = FALSE)
  qs2::qs_save(ref_monaco, monaco_ref_path)
} else {
  ref_monaco <- qs2::qs_read(monaco_ref_path)
}
message("Monaco reference ready (", ncol(ref_monaco), " reference samples), elapsed: ",
        format(Sys.time() - t0), ".")
# Monaco reference ready (114 reference samples), elapsed: 1.403796 mins.



##### 0.6.2 Convert the Seurat object and run SingleR
# SingleR accepts a SingleCellExperiment; as.SingleCellExperiment carries the
# log-normalized expression (data layer) into the object.
sce_query <- Seurat::as.SingleCellExperiment(scRNAseq)

# Annotate with HPCA using the broad labels (label.main).
t0 <- Sys.time()
singler_hpca <- SingleR::SingleR(
  test = sce_query, ref = ref_hpca, labels = ref_hpca$label.main,
  assay.type.test = "logcounts", de.method = "wilcox",
  BPPARAM = BiocParallel::MulticoreParam(workers = ncores)
)
message("SingleR (HPCA) done, elapsed: ", format(Sys.time() - t0), ".")
# SingleR (HPCA) done, elapsed: 44.09699 secs.

# Annotate with Monaco, mainly to refine immune-cell labels.
t0 <- Sys.time()
singler_monaco <- SingleR::SingleR(
  test = sce_query, ref = ref_monaco, labels = ref_monaco$label.fine,
  assay.type.test = "logcounts", de.method = "wilcox",
  BPPARAM = BiocParallel::MulticoreParam(workers = ncores)
)
message("SingleR (Monaco) done, elapsed: ", format(Sys.time() - t0), ".")
# SingleR (Monaco) done, elapsed: 33.5095 secs.

# Save the raw SingleR results so delta.next (confidence) and pruned.labels
# (low-quality flags) can be inspected.
qs2::qs_save(singler_hpca, file.path(res_dir, "singler_hpca.qs2"))
qs2::qs_save(singler_monaco, file.path(res_dir, "singler_monaco.qs2"))



##### 0.6.3 Write the SingleR labels back to meta.data
# SingleR rows follow the input cell order, but matching by cell name is safer.
scRNAseq <- SeuratObject::AddMetaData(
  object = scRNAseq,
  metadata = setNames(singler_hpca$labels, rownames(singler_hpca)),
  col.name = "SingleR_HPCA"
)
print(table(scRNAseq@meta.data$SingleR_HPCA))
#         Astrocyte                   BM           BM & Prog.               B_cell                  CMP         Chondrocytes                   DC Embryonic_stem_cells 
#                 5                   87                    2                  333                   44                   12                  148                    2 
# Endothelial_cells     Epithelial_cells          Fibroblasts                  GMP           HSC_-G-CSF            HSC_CD34+          Hepatocytes        Keratinocytes 
#               183                  401                  173                   65                  160                   18                    6                   14 
#               MEP                  MSC           Macrophage             Monocyte              NK_cell              Neurons          Neutrophils          Osteoblasts 
#                 1                    1                  182                   92                  290                    4                    7                    8 
#         Platelets     Pre-B_cell_CD34-     Pro-B_cell_CD34+        Pro-Myelocyte  Smooth_muscle_cells              T_cells    Tissue_stem_cells            iPS_cells 
#                22                  177                   22                   15                   35                 1552                   39                    5 

scRNAseq <- SeuratObject::AddMetaData(
  object = scRNAseq,
  metadata = setNames(singler_monaco$labels, rownames(singler_monaco)),
  col.name = "SingleR_Monaco"
)
print(table(scRNAseq@meta.data$SingleR_Monaco))
#   Central memory CD8 T cells          Classical monocytes  Effector memory CD8 T cells            Exhausted B cells    Follicular helper T cells
#                          200                          116                            4                         3118                            4
#       Intermediate monocytes        Low-density basophils      Low-density neutrophils                   MAIT cells      Myeloid dendritic cells
#                            5                            1                           13                            1                            2
#                Naive B cells            Naive CD8 T cells           Non-Vd2 gd T cells  Non-switched memory B cells                 Plasmablasts
#                            9                           22                            1                            7                          575
# Plasmacytoid dendritic cells             Progenitor cells
#                            2                           25

# pruned.labels mark low-confidence assignments as NA; store them separately
# for conservative handling later.
scRNAseq <- SeuratObject::AddMetaData(
  object = scRNAseq,
  metadata = setNames(singler_hpca$pruned.labels, rownames(singler_hpca)),
  col.name = "SingleR_HPCA_pruned"
)
print(table(scRNAseq@meta.data$SingleR_HPCA_pruned))
#         Astrocyte                   BM           BM & Prog.               B_cell                  CMP         Chondrocytes                   DC Embryonic_stem_cells 
#                 5                   86                    2                  332                   44                   12                  148                    2 
# Endothelial_cells     Epithelial_cells          Fibroblasts                  GMP           HSC_-G-CSF            HSC_CD34+          Hepatocytes        Keratinocytes 
#               183                  377                  172                   65                  160                   17                    6                   14 
#               MEP                  MSC           Macrophage             Monocyte              NK_cell              Neurons          Neutrophils          Osteoblasts 
#                 1                    1                  149                   92                  289                    4                    7                    8 
#         Platelets     Pre-B_cell_CD34-     Pro-B_cell_CD34+        Pro-Myelocyte  Smooth_muscle_cells              T_cells    Tissue_stem_cells            iPS_cells 
#                22                  177                   22                   15                   35                 1545                   39                    5

# UMAP of the HPCA labels to inspect the reference-based annotation.
p_singler <- Seurat::DimPlot(
  object = scRNAseq, group.by = "SingleR_HPCA", label = TRUE, repel = TRUE,
  label.size = 2.5
) + ggplot2::ggtitle("SingleR annotation (celldex HPCA)") & ggplot2::theme(
  plot.title = ggplot2::element_text(size = 7, hjust = 0.5),
  axis.title = ggplot2::element_blank(),
  axis.text  = ggplot2::element_blank(),
  axis.ticks = ggplot2::element_blank(),
  axis.line  = ggplot2::element_blank(),
  legend.text        = ggplot2::element_text(size = 6),
  legend.key.height  = grid::unit(0.06, "cm"),
  legend.key.width   = grid::unit(0.06, "cm"),
  legend.spacing.y   = grid::unit(1, "cm"),
  legend.box.spacing = grid::unit(0.05, "cm")
)
# print(p_singler)
ggplot2::ggsave(
  filename = file.path(fig_dir, "0.6.3_UMAP_singleR_HPCA.png"),
  plot = p_singler, width = 6, height = 4, dpi = 300
)

rm(d, hpca_ref_path, monaco_ref_path, ca_dir, sce_query, singler_hpca,
   singler_monaco, ref_hpca, ref_monaco, t0, p_singler)
qs2::qs_save(scRNAseq, file = "./scRNAseq_0.6.3.qs2")




##### 0.7 SCEVAN copy-number analysis to identify malignant cells #####
# SCEVAN works directly from raw counts and unsupervised separates tumor from
# normal cells, with parallel support and a reported F1 near 0.90 across 106
# samples and 93,332 cells. Input: a raw-count matrix with genes in rows and
# cells in columns.

setwd(wd)
scRNAseq <- qs2::qs_read("./scRNAseq_0.6.3.qs2")


### Extract the raw count matrix
# Use the counts layer (un-normalized UMIs), as CNV analysis requires raw counts.
count_mtx <- SeuratObject::GetAssayData(
  object = scRNAseq, assay = "RNA", layer = "counts"
)
message("Raw count matrix extracted (", nrow(count_mtx), " genes x ",
        ncol(count_mtx), " cells).")
# Raw count matrix extracted (33538 genes x 4105 cells).


### Convert the sparse matrix to a dense matrix
# The underlying segmentation needs a base (dense) matrix. Run gc first to free
# memory from earlier steps and keep the peak as low as possible.
gc(verbose = FALSE)
count_dense <- as.matrix(count_mtx)
message("Sparse-to-dense conversion done (", nrow(count_dense), " x ",
        ncol(count_dense), ").")
rm(count_mtx); gc(verbose = FALSE)
# Sparse-to-dense conversion done (33538 x 4105).


### Run the SCEVAN pipeline
t0 <- Sys.time()
# Comment out the plotting code (function SCEVAN:::plotCNA, SCEVAN:::plotSubclones, 
# SCEVAN:::plotConsensusCNA, SCEVAN:::plotOncoHeatSubclones, SCEVAN:::plotTSNE,
# SCEVAN:::plotCloneTree, SCEVAN:::genesDE, SCEVAN:::pathwayAnalysis, SCEVAN:::plotCNclonal).
pipelineCNA = function(
    count_mtx, sample = "", par_cores = 20, norm_cell = NULL, 
    SUBCLONES = TRUE, beta_vega = 0.5, ClonalCN = TRUE, plotTree = TRUE, 
    AdditionalGeneSets = NULL, SCEVANsignatures = TRUE, organism = "human", 
    ngenes_chr = 5, perc_genes = 10, FIXED_NORMAL_CELLS = FALSE, 
    output_dir = "./output"
) {
  dir.create(file.path(output_dir), showWarnings = FALSE, recursive = TRUE)
  start_time <- Sys.time()
  normalNotKnown <- length(norm_cell) == 0
  res_proc <- SCEVAN:::preprocessingMtx(
    count_mtx, sample, par_cores = par_cores, findConfident = normalNotKnown, 
    AdditionalGeneSets = AdditionalGeneSets, 
    SCEVANsignatures = SCEVANsignatures, organism = organism, 
    ngenes_chr = ngenes_chr, perc_genes = (perc_genes/100), 
    output_dir = output_dir
  )
  if (normalNotKnown) norm_cell <- names(res_proc$norm_cell)
  # Comment out the plotting code (function SCEVAN:::plotCNA).
  classifyTumorCells = function(
    count_mtx, annot_mtx, sample = "", distance = "euclidean", par_cores = 20, 
    ground_truth = NULL, norm_cell_names = NULL, SEGMENTATION_CLASS = TRUE, 
    SMOOTH = TRUE, beta_vega = 0.5, FIXED_NORMAL_CELLS = FALSE, 
    output_dir = "./output"
  ) {
    set.seed(1)
    if (length(norm_cell_names) < 1) {
      print("7) Measuring baselines (pure tumor - synthetic normal cells)")
      count_mtx_relat <- SCEVAN:::removeSyntheticBaseline(
        count_mtx, par_cores = par_cores
      )
    } else {
      print("7) Measuring baselines (confident normal cells)")
      if (length(norm_cell_names) == 1) {
        basel <- count_mtx[, which(colnames(count_mtx) %in% norm_cell_names)]
      } else {
        basel <- apply(
          count_mtx[, which(colnames(count_mtx) %in% norm_cell_names)], 1, median
        )
      }
      count_mtx_relat <- count_mtx - basel
    }
    if (SMOOTH) {
      print("8) Smoothing data")
      niters = 100
      alpha = 0.5
      DeltaT = 0.2
      nonLinSmooth <- function(c) {
        y <- count_mtx_relat[, c]
        y <- append(0, y)
        for (i in 1:niters) {
          DeltaP = (y[2:length(y)] - y[1:(length(y) - 1)])/alpha
          DeltaP <- c(DeltaP, 0)
          tD <- tanh(DeltaP)
          DeltaM <- tD[2:length(y)] - tD[1:(length(y) - 1)]
          DeltaM <- c(0, DeltaM)
          y <- y + DeltaT * DeltaM
        }
        y <- y[2:length(y)]
        return(y)
      }
      if (Sys.info()["sysname"] == "Windows") {
        cl <- parallel::makeCluster(getOption("cl.cores", par_cores))
        test.mc <- parallel::parLapply(cl, 1:ncol(count_mtx_relat), nonLinSmooth)
        parallel::stopCluster(cl)
      } else {
        test.mc <- parallel::mclapply(
          1:ncol(count_mtx_relat), nonLinSmooth, mc.cores = par_cores
        )
      }
      count_mtx_smooth <- matrix(
        unlist(test.mc), ncol = ncol(count_mtx_relat), byrow = FALSE
      )
      rm(test.mc)
      colnames(count_mtx_smooth) <- colnames(count_mtx_relat)
      rownames(count_mtx_smooth) <- rownames(count_mtx_relat)
      count_mtx_relat <- count_mtx_smooth
    }
    if (SEGMENTATION_CLASS & length(norm_cell_names) > 0) {
      print("9) Segmentation (VegaMC)")
      mtx_vega <- cbind(annot_mtx[, c(4, 1, 3)], count_mtx_relat)
      colnames(mtx_vega)[1:3] <- c("Name", "Chr", "Position")
      breaks <- SCEVAN::getBreaksVegaMC(
        mtx_vega, annot_mtx[, 3], sample, beta_vega, output_dir = output_dir
      )
      subSegm <- read.csv(
        file.path(output_dir, paste0(sample, "vega_output")), sep = "\t"
      )
      segmAlt <- abs(subSegm$Mean) > 0.05 | 
        (subSegm$G.pv < 0.01 | subSegm$L.pv < 0.01)
      CNA_mtx <- SCEVAN:::computeCNAmtx(
        count_mtx_relat, breaks, par_cores, segmAlt
      )
      SEGM <- TRUE
    } else {
      SEGM <- FALSE
      CNA_mtx <- count_mtx_relat
    }
    colnames(CNA_mtx) <- colnames(count_mtx_relat)
    CNA_mtx <- apply(CNA_mtx, 2, function(x) (x <- x - mean(x)))
    print("10) Adjust baseline")
    if (length(norm_cell_names) < 1) {
      if (distance == "euclidean") {
        hcc <- hclust(
          parallelDist::parDist(
            t(CNA_mtx), threads = par_cores, method = distance
          ),
          method = "ward.D"
        )
      } else {
        hcc <- hclust(
          as.dist(1 - cor(CNA_mtx, method = distance)), method = "ward.D"
        )
      }
      print("11) plot heatmap")
      # SCEVAN:::plotCNA(
      #   chr_lab = annot_mtx$seqnames, mtx_CNA = CNA_mtx, hcc = hcc, 
      #   samp = sample, output_dir = output_dir
      # )
      save(CNA_mtx, file = file.path(output_dir, paste0(sample, "_CNAmtx.RData")))
    } else {
      if (distance == "euclidean") {
        hcc <- hclust(
          parallelDist::parDist(
            t(CNA_mtx), threads = par_cores, method = distance
          ), 
          method = "ward.D"
        )
      } else {
        hcc <- hclust(as.dist(1 - cor(CNA_mtx, method = distance)), method = "ward.D")
      }
      hcc2 <- cutree(hcc, 2)
      names(hcc2) <- colnames(CNA_mtx)
      if (FIXED_NORMAL_CELLS) {
        cellType_pred <- names(hcc2)
        cellType_pred[!cellType_pred %in% norm_cell_names] <- "malignant"
        cellType_pred[cellType_pred %in% norm_cell_names] <- "non malignant"
        names(cellType_pred) <- names(hcc2)
      } else {
        cellType_pred <- SCEVAN:::classifyCluster(hcc2, norm_cell_names)
      }
      CNA_mtx_relat <- CNA_mtx - apply(
        CNA_mtx[, which(cellType_pred == "non malignant")], 1, mean
      )
      CNA_mtx_relat <- apply(CNA_mtx_relat, 2, function(x) (x <- x - mean(x)))
      CNA_mtx_relat <- CNA_mtx_relat /
        (0.5 * (max(CNA_mtx_relat) - min(CNA_mtx_relat)))
      if (SEGM) {
        count_mtx_relat <- count_mtx_relat - apply(
          count_mtx_relat[, which(cellType_pred == "non malignant")], 1, mean
        )
        count_mtx_relat <- apply(
          count_mtx_relat, 2, function(x) (x <- x - mean(x))
        )
        count_mtx_relat <- count_mtx_relat /
          (0.5 * (max(count_mtx_relat) - min(count_mtx_relat)))
      }
      if (distance == "euclidean") {
        hcc <- hclust(
          parallelDist::parDist(
            t(CNA_mtx_relat), threads = par_cores, method = distance
          ), 
          method = "ward.D"
        )
      } else {
        hcc <- hclust(
          as.dist(1 - cor(CNA_mtx_relat, method = distance)), method = "ward.D"
        )
      }
      hcc2 <- cutree(hcc, 2)
      names(hcc2) <- colnames(CNA_mtx_relat)
      if (!FIXED_NORMAL_CELLS) {
        cellType_pred <- SCEVAN:::classifyCluster(hcc2, norm_cell_names)
      }
      res <- cbind(names(cellType_pred), cellType_pred)
      colnames(res) <- c("cell.names", "pred")
      print("11) plot heatmap")
      # SCEVAN:::plotCNA(
      #   chr_lab = annot_mtx$seqnames, mtx_CNA = CNA_mtx_relat, hcc = hcc, 
      #   samp = sample, pred = cellType_pred, ground_truth = ground_truth, 
      #   output_dir = output_dir, name = ""
      # )
      save(
        CNA_mtx_relat, 
        file = file.path(output_dir, paste0(sample, "_CNAmtx.RData"))
      )
    }
    if (length(norm_cell_names) < 1) {
      tum_cells <- colnames(CNA_mtx)
      tum_cells <- gsub("\\.", "-", tum_cells)
    } else {
      tum_cells <- names(res[, 2][res[, 2] == "malignant"])
    }
    if (SEGM) {
      ress <- list(
        tum_cells, 
        cbind(annot_mtx[, c(4, 1, 3)], count_mtx_relat), 
        norm_cell_names
      )
    } else if (length(norm_cell_names) < 1) {
      ress <- list(
        tum_cells, 
        cbind(annot_mtx[, c(4, 1, 3)], CNA_mtx), 
        norm_cell_names
      )
    } else {
      ress <- list(
        tum_cells, 
        cbind(annot_mtx[, c(4, 1, 3)], CNA_mtx_relat), 
        norm_cell_names
      )
    }
    names(ress) <- c("tum_cells", "CNAmat", "confidentNormal")
    return(ress)
  }
  res_class <- classifyTumorCells(
    count_mtx = res_proc$count_mtx_norm, annot_mtx = res_proc$count_mtx_annot, 
    sample = sample, distance = "euclidean", 
    par_cores = par_cores, ground_truth = NULL, norm_cell_names = norm_cell, 
    SEGMENTATION_CLASS = TRUE, SMOOTH = TRUE, beta_vega = beta_vega, 
    FIXED_NORMAL_CELLS = FIXED_NORMAL_CELLS, output_dir = output_dir
  )
  print(paste("found", length(res_class$tum_cells), "tumor cells"))
  classDf <- data.frame(
    class = rep("filtered", length(colnames(res_proc$count_mtx))), 
    row.names = colnames(res_proc$count_mtx)
  )
  classDf[colnames(res_class$CNAmat)[-(1:3)], "class"] <- "normal"
  classDf[res_class$tum_cells, "class"] <- "tumor"
  classDf[res_class$confidentNormal, "confidentNormal"] <- "yes"
  end_time <- Sys.time()
  print(paste("time classify tumor cells: ", format(end_time - start_time)))
  if (ClonalCN) {
    SCEVAN:::getClonalCNProfile(
      res_class, res_proc, sample, par_cores, organism = organism, 
      output_dir = output_dir
    )
  }
  # Comment out the heatmap plotting code (function SCEVAN:::plotCNA).
  segmTumorMatrix = function (
    res_proc, res_class, sample, par_cores, beta_vega = 0.5, 
    output_dir = "./output"
  ) {
    mtx_vega <- cbind(
      res_class$CNAmat[, 1:3], res_class$CNAmat[, res_class$tum_cells]
    )
    colnames(mtx_vega)[1:3] <- c("Name", "Chr", "Position")
    breaks_tumor <- SCEVAN::getBreaksVegaMC(
      mtx_vega, res_proc$count_mtx_annot[, 3], paste0(sample, "onlytumor"), 
      beta_vega = beta_vega, output_dir = output_dir
    )
    subSegm <- read.csv(file.path(
      output_dir, paste0(sample, "onlytumor", "vega_output")
    ), sep = "\t")
    segmAlt <- (subSegm$G.pv <= 0.5 | subSegm$L.pv <= 0.5)
    mtx_vega <- SCEVAN:::computeCNAmtx(
      res_class$CNAmat[, res_class$tum_cells], breaks_tumor, par_cores, segmAlt
    )
    colnames(mtx_vega) <- colnames(res_class$CNAmat[, res_class$tum_cells])
    rownames(mtx_vega) <- rownames(res_class$CNAmat[, res_class$tum_cells])
    hcc <- hclust(parallelDist::parDist(
      t(mtx_vega), threads = par_cores, method = "euclidean"
    ), method = "ward.D")
    # plotCNA(res_proc$count_mtx_annot$seqnames, mtx_vega, hcc, 
    #         samp = sample, output_dir = output_dir, name = "onlytumor")
    return(mtx_vega)
  }
  mtx_vega <- segmTumorMatrix(
    res_proc, res_class, sample, par_cores, beta_vega, output_dir = output_dir
  )
  if (SUBCLONES) {
    # Comment out the plotting code (function SCEVAN:::plotSubclones, 
    # SCEVAN:::plotConsensusCNA, SCEVAN:::plotOncoHeatSubclones, SCEVAN:::plotTSNE,
    # SCEVAN:::plotCloneTree, SCEVAN:::genesDE, SCEVAN:::pathwayAnalysis).
    subcloneAnalysisPipeline = function (
    count_mtx, res_class, res_proc, mtx_vega, sample, par_cores, classDf, 
    beta_vega, plotTree = FALSE, organism = "human", output_dir = "./output"
    ) {
      start_time <- Sys.time()
      FOUND_SUBCLONES <- FALSE
      # Comment out the plotting code (function SCEVAN:::plotSubclones).
      subclonesTumorCells = function (
    tum_cells, CNAmat, samp, n.cores, beta_vega, res_proc, hc.clus = NULL, 
    relativeSmoothMtx = NULL, organism = "human", output_dir = "./output"
      ) {
        library(scran)
        norm.mat.relat <- CNAmat[, -c(1:3)]
        info_mat <- CNAmat[, c(1:3)]
        if (isTRUE(grep("\\.", (tum_cells)[1]) == 1) & 
            isTRUE(grep("-", colnames(norm.mat.relat)[1]) == 1)) {
          tum_cells <- gsub("\\.", "-", tum_cells)
        } else if (isTRUE(grep("-", (tum_cells)[1]) == 1) & 
                   isTRUE(grep("\\.", colnames(norm.mat.relat)[1]) == 1)) {
          tum_cells <- gsub("-", "\\.", tum_cells)
        }
        norm.mat.relat <- norm.mat.relat[, tum_cells]
        if (is.null(hc.clus)) {
          library(igraph)
          dd <- 30
          if (dim(relativeSmoothMtx)[2] <= 50) dd <- 5
          set.seed(1)
          graph <- scran::buildSNNGraph(
            relativeSmoothMtx, k = 10, type = "number", d = dd
          )
          lc <- igraph::cluster_louvain(graph)
          hc.clus <- igraph::membership(lc)
          names(hc.clus) <- colnames(relativeSmoothMtx)
          perc_cells_subclones <- table(hc.clus)/length(hc.clus)
          removeSubcl <- as.numeric(names(
            perc_cells_subclones[perc_cells_subclones < 0.02]
          ))
          if (length(removeSubcl) > 0) {
            hc.clus <- hc.clus[!hc.clus %in% removeSubcl]
            for (remIdx in removeSubcl) {
              hc.clus[hc.clus > remIdx] <- hc.clus[hc.clus > remIdx] - 1
            }
          }
          unique_ids <- sort(unique(hc.clus))
          for (i in seq_along(unique_ids)) {
            hc.clus[hc.clus == unique_ids[i]] <- i
          }
          modular_lc <- igraph::modularity(lc)
        } else {
          modular_lc <- 0.2
        }
        n_subclones <- length(unique(hc.clus))
        results.com <- NULL
        breaks_subclones <- NULL
        if (n_subclones > 1 & modular_lc > 0.13) {
          perc_cells_subclones <- table(hc.clus)/length(hc.clus)
          print(paste("found", n_subclones, "subclones", sep = " "))
          names(perc_cells_subclones) <- paste0(
            "percentage_cells_subclone_", names(perc_cells_subclones)
          )
          print(perc_cells_subclones)
          breaks_subclones <- list()
          logCNAl <- list()
          CNV <- list()
          colName <- c()
          falseSub <- c()
          for (i in 1:n_subclones) {
            print(paste("Segmentation of subclone : ", i))
            tum_cells_sub1 <- names(hc.clus[hc.clus == i])
            mtx_vega <- cbind(info_mat, norm.mat.relat[, tum_cells_sub1])
            colnames(mtx_vega)[1:3] <- c("Name", "Chr", "Position")
            i <- i - length(falseSub)
            breaks_subclones[[i]] <- SCEVAN::getBreaksVegaMC(
              mtx_vega, CNAmat[, 3], paste0(samp, "_subclone", i), beta_vega = 0.5, 
              output_dir = output_dir
            )
            CNV[[i]] <- SCEVAN:::getCNcall(
              norm.mat.relat[, tum_cells_sub1], res_proc$count_mtx_annot, 
              breaks_subclones[[i]], sample = samp, subclone = i, 
              par_cores = n.cores, organism = organism
            )
            if (any(CNV[[i]]$CN != 2)) {
              segm.mean <- SCEVAN:::getScevanCNV(
                paste0(samp, "_subclone", i), path = output_dir
              )$Mean
              CNV[[i]] <- cbind(CNV[[i]], segm.mean)
              write.table(
                CNV[[i]], 
                file = file.path(
                  output_dir, paste0(samp, "_subclone", i, "_CN.seg")
                ), 
                sep = "\t", quote = FALSE
              )
              file.remove(
                file.path(output_dir, paste0(samp, "_subclone", i, "vega_output"))
              )
              mtx_CNA3 <- SCEVAN:::computeCNAmtx(
                norm.mat.relat[, tum_cells_sub1], breaks_subclones[[i]], n.cores, 
                CNV[[i]]$CN != 2
              )
              logCNAl[[i]] <- mtx_CNA3
              colName <- append(colName, tum_cells_sub1)
            } else {
              print("falseSubclone")
              falseSub <- c(falseSub, i)
            }
          }
          if (length(falseSub) > 0) {
            n_subclones <- n_subclones - length(falseSub)
            for (falseInd in falseSub) {
              hc.clus <- hc.clus[
                !names(hc.clus) %in% names(hc.clus[hc.clus == falseInd])
              ]
              hc.clus[hc.clus > falseInd] <- hc.clus[hc.clus > falseInd] - 1
            }
          }
          BR <- c()
          BR <- sort(unique(unlist(breaks_subclones)))
          paste0(samp, "_subclone", i)
          logCNA <- do.call(cbind, logCNAl)
          results <- list(logCNA, BR)
          names(results) <- c("logCNA", "breaks")
          colnames(results$logCNA) <- colName
          results.com <- apply(results$logCNA, 2, function(x) (x <- x - mean(x)))
          hcc <- hclust(
            parallelDist::parDist(t(results.com), threads = 20, method = "euclidean"), 
            method = "ward.D"
          )
          # SCEVAN:::plotSubclones(
          #   CNAmat[, 2], results.com, hcc, n_subclones, samp, output_dir = output_dir
          # )
          save(
            results.com, 
            file = file.path(output_dir, paste0(samp, "_CNAmtxSubclones.RData"))
          )
        } else {
          n_subclones <- 0
          hc.clus <- 0
          print(paste("found", n_subclones, "subclones", sep = " "))
        }
        ress <- list(n_subclones, breaks_subclones, results.com, hc.clus)
        names(ress) <- c("n_subclones", "breaks_subclones", "logCNA", "clustersSub")
        return(ress)
      }
      res_subclones <- subclonesTumorCells(
        res_class$tum_cells, res_class$CNAmat, sample, par_cores, beta_vega, 
        res_proc, NULL, mtx_vega, organism = organism, output_dir = output_dir
      )
      if (length(setdiff(res_class$tum_cells, 
                         names(res_subclones$clustersSub))) > 0) {
        classDf[setdiff(res_class$tum_cells, names(res_subclones$clustersSub)), 
        ]$class <- "normal"
        res_class$tum_cells <- names(res_subclones$clustersSub)
      }
      tum_cells <- res_class$tum_cells
      clustersSub <- res_subclones$clustersSub
      if (res_subclones$n_subclones > 1) {
        sampleAlter <- SCEVAN:::analyzeSegm(
          sample, nSub = res_subclones$n_subclones, output_dir = output_dir
        )
        if (length(sampleAlter) > 1) {
          diffSubcl <- SCEVAN:::diffSubclones(
            sampleAlter, sample, nSub = res_subclones$n_subclones
          )
          diffSubcl <- SCEVAN:::testSpecificAlteration(
            diffSubcl, res_subclones$n_subclones, sample
          )
          print(diffSubcl)
          oncoHeat <- SCEVAN::annoteBandOncoHeat(
            res_proc$count_mtx_annot, diffSubcl, res_subclones$n_subclones, 
            organism
          )
          res <- list()
          for (sub in 1:nrow(oncoHeat)) {
            res[[sub]] <- apply(
              oncoHeat[-sub, ], 1, 
              function(x) sum(oncoHeat[sub, ] == x) == ncol(oncoHeat)
            )
          }
          if (any(unlist(lapply(res, function(x) any(x))))) {
            shInd <- unlist(lapply(res, function(x) any(x)))
            removInd <- c()
            for (ind in which(shInd)) {
              shNam <- names(res[[ind]][res[[ind]] > 0])
              indSh <- as.numeric(substr(shNam, nchar(shNam[1]), nchar(shNam[1])))
              for (ind2 in indSh) {
                if (ind2 > ind) {
                  res_subclones$clustersSub[
                    res_subclones$clustersSub == ind2
                  ] <- ind
                  removInd <- append(removInd, ind2)
                }
              }
            }
            unique(res_subclones$clustersSub)
            for (i in 1:length(removInd)) {
              res_subclones$clustersSub[
                res_subclones$clustersSub > (removInd[i] - (i - 1))
              ] <- res_subclones$clustersSub[
                res_subclones$clustersSub > (removInd[i] - (i - 1))
              ] - 1
            }
            res_subclones$n_subclones <- length(unique(res_subclones$clustersSub))
            mtx_vega_files <- list.files(path = output_dir, pattern = "vega")
            mtx_vega_files <- mtx_vega_files[grep(sample, mtx_vega_files)]
            mtx_vega_files <- mtx_vega_files[grep("subclone", mtx_vega_files)]
            sapply(
              mtx_vega_files, 
              function(x) file.remove(file.path(output_dir, x))
            )
            if (res_subclones$n_subclones > 1) {
              res_subclones <- subclonesTumorCells(
                res_class$tum_cells, res_class$CNAmat, sample, par_cores, 
                beta_vega, res_proc, res_subclones$clustersSub, 
                organism = organism, output_dir = output_dir
              )
              sampleAlter <- SCEVAN:::analyzeSegm(
                sample, nSub = res_subclones$n_subclones, output_dir = output_dir
              )
              if (length(sampleAlter) > 1) {
                diffSubcl <- SCEVAN:::diffSubclones(
                  sampleAlter, sample, nSub = res_subclones$n_subclones
                )
                diffSubcl <- SCEVAN:::testSpecificAlteration(
                  diffSubcl, res_subclones$n_subclones, sample
                )
              }
            }
          }
          if (res_subclones$n_subclones > 1) {
            # SCEVAN:::plotConsensusCNA(
            #   samp = sample, nSub = res_subclones$n_subclones, 
            #   pathOutput = output_dir, organism = organism
            # )
            perc_cells_subclones <- table(res_subclones$clustersSub) /
              length(res_subclones$clustersSub)
            oncoHeat <- SCEVAN::annoteBandOncoHeat(
              res_proc$count_mtx_annot, diffSubcl, res_subclones$n_subclones, 
              organism
            )
            # SCEVAN:::plotOncoHeatSubclones(
            #   oncoHeat, res_subclones$n_subclones, sample, perc_cells_subclones, 
            #   organism, output_dir = output_dir
            # )
            # SCEVAN:::plotTSNE(
            #   count_mtx, res_class$CNAmat, rownames(res_proc$count_mtx_norm), 
            #   res_class$tum_cells, res_subclones$clustersSub, sample, 
            #   output_dir = output_dir
            # )
            classDf[names(res_subclones$clustersSub), "subclone"] <- 
              res_subclones$clustersSub
            if (res_subclones$n_subclones > 2 & plotTree) {
              # SCEVAN:::plotCloneTree(
              #   sample, res_subclones, output_dir = output_dir
              # )
            }
            if (length(grep("subclone", names(diffSubcl))) > 0) {
              # SCEVAN:::genesDE(
              #   res_proc$count_mtx_norm, res_proc$count_mtx_annot, 
              #   res_subclones$clustersSub, sample, 
              #   diffSubcl[grep("subclone", names(diffSubcl))], 
              #   output_dir = output_dir
              # )
            }
            # SCEVAN:::pathwayAnalysis(
            #   res_proc$count_mtx_norm, res_proc$count_mtx_annot, 
            #   res_subclones$clustersSub, sample, organism = organism, 
            #   output_dir = output_dir
            # )
            save(
              diffSubcl, 
              file = file.path(output_dir, paste0(sample, "_SubcloneDiffAnalysis.RData"))
            )
            FOUND_SUBCLONES <- TRUE
          } else {
            print("no significant subclones")
          }
        } else {
          print("no significant subclones")
        }
      }
      end_time <- Sys.time()
      print(paste("time subclones: ", end_time - start_time))
      res <- list(FOUND_SUBCLONES, classDf)
      names(res) <- c("FOUND_SUBCLONES", "classDf")
      return(res)
    }
    res_subclones <- subcloneAnalysisPipeline(
      res_proc$count_mtx, res_class, res_proc, mtx_vega, sample, par_cores, 
      classDf, beta_vega, plotTree, organism, output_dir
    )
    FOUND_SUBCLONES <- res_subclones$FOUND_SUBCLONES
    classDf <- res_subclones$classDf
  } else {
    FOUND_SUBCLONES <- FALSE
  }
  if (!FOUND_SUBCLONES) {
    # SCEVAN:::plotCNclonal(
    #   sample, ClonalCN, organism, output_dir = output_dir
    # ) 
  }
  count_mtx_annot <- res_proc$count_mtx_annot
  save(count_mtx_annot, file = file.path(
    output_dir, paste0(sample, "_count_mtx_annot.RData")
  ))
  mtx_vega_files <- list.files(path = output_dir, pattern = "_mtx_vega")
  sapply(mtx_vega_files, function(x) file.remove(file.path(output_dir, x)))
  return(classDf)
}
scevan_classDf <- pipelineCNA(
  count_mtx = count_dense, sample = "LUAD_GSM10173944", par_cores = ncores, 
  SUBCLONES = TRUE, ClonalCN = TRUE, beta_vega = 0.5, plotTree = FALSE,
  organism = "human", output_dir = scevan_dir
)
message("SCEVAN pipeline done, elapsed: ", format(Sys.time() - t0), ".")
rm(count_dense); gc(verbose = FALSE)
# SCEVAN pipeline done, elapsed: 15.4778 mins.

# Save the returned classification table (row name = cell; class = tumor, normal,
# or filtered).
qs2::qs_save(scevan_classDf, file.path(res_dir, "scevan_classDf.qs2"))


### Write the SCEVAN classification back to meta.data
# Preprocessing may remove a few cells, so align by cell name: matched cells get
# their class while unmatched cells are marked "not_in_SCEVAN" and handled later.
all_cells <- colnames(scRNAseq)
scevan_vec <- rep("not_in_SCEVAN", length(all_cells))
names(scevan_vec) <- all_cells
matched <- intersect(rownames(scevan_classDf), all_cells)
scevan_vec[matched] <- scevan_classDf[matched, "class"]
scRNAseq <- SeuratObject::AddMetaData(
  object = scRNAseq, metadata = scevan_vec, col.name = "SCEVAN_class"
)
print(table(scRNAseq@meta.data$SCEVAN_class))
# filtered   normal    tumor
#      274     3450      381

# UMAP of the SCEVAN classes to show where malignant (tumor) cells cluster.
p_scevan <- Seurat::DimPlot(
  object = scRNAseq, group.by = "SCEVAN_class"
) + ggplot2::ggtitle("SCEVAN malignant-cell classification") & ggplot2::theme(
  plot.title = ggplot2::element_text(size = 4.5, hjust = 0.5),
  # Hide both axes: titles, tick labels, ticks, and axis lines.
  axis.title = ggplot2::element_blank(),
  axis.text  = ggplot2::element_blank(),
  axis.ticks = ggplot2::element_blank(),
  axis.line  = ggplot2::element_blank(),
  # Legend text and icon size.
  legend.text        = ggplot2::element_text(size = 4),
  legend.key.height  = grid::unit(0.06, "cm"),
  legend.key.width   = grid::unit(0.06, "cm"),
  legend.spacing.y   = grid::unit(1, "cm"),
  legend.box.spacing = grid::unit(0.05, "cm")
)
# print(p_scevan)
ggplot2::ggsave(
  filename = file.path(fig_dir, "0.7_UMAP_SCEVAN.png"),
  plot = p_scevan, width = 2.5, height = 2, dpi = 300
)

rm(scevan_classDf, scevan_vec, all_cells, matched, t0, p_scevan, pipelineCNA)
gc(verbose = FALSE)
qs2::qs_save(scRNAseq, file = "./scRNAseq_0.7.qs2")




##### 0.8 Marker-based lineage scoring #####
# For each major lineage, score a cell by the mean log-normalized expression of
# that lineage's markers; the highest-scoring lineage is the marker prediction.

setwd(wd)
scRNAseq <- qs2::qs_read("./scRNAseq_0.7.qs2")



##### 0.8.1 Obtain lineage markers from PanglaoDB
# PanglaoDB: Franzen et al., "PanglaoDB: a web server for exploration of mouse
# and human single-cell RNA sequencing data", Database, 2019,
# doi:10.1093/database/baz046. It is a widely used marker resource, and its
# complete table is a fixed-version, script-downloadable TSV. Canonical markers,
# sensitivity, and specificity are objective fields provided by the database.
panglao_url <- "https://panglaodb.se/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz"
panglao_gz  <- file.path(ref_dir, "PanglaoDB_markers_27_Mar_2020.tsv.gz")
panglao_tsv <- file.path(ref_dir, "PanglaoDB_markers_27_Mar_2020.tsv")

# Central switch: use only database canonical markers (canonical column = 1).
# TRUE gives a smaller, lower-false-positive set (default); FALSE takes every
# marker of a cell type. The rule is applied identically to all lineages and
# declared up front, so it is not gene-level cherry-picking.
use_canonical_only <- TRUE

# Resume: use the unzipped TSV if it already exists.
t0 <- Sys.time()
if (!file.exists(panglao_tsv)) {
  # The site blocks default script user agents, so set a browser UA temporarily.
  if (!file.exists(panglao_gz)) {
    old_ua <- getOption("HTTPUserAgent")
    options(HTTPUserAgent = paste0("Mozilla/5.0 (Windows NT 10.0; Win64; x64) ",
                                   "AppleWebKit/537.36 (KHTML, like Gecko) ",
                                   "Chrome/120.0.0.0 Safari/537.36"))
    download.file(panglao_url, panglao_gz, mode = "wb", quiet = FALSE)
    options(HTTPUserAgent = old_ua)
  }
  
  # Unzip with base R (no R.utils needed) so fread can read the TSV directly.
  in_con <- gzfile(panglao_gz, open = "rt")
  writeLines(readLines(in_con), panglao_tsv)
  close(in_con)
}
# trying URL 'https://panglaodb.se/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz'
# Content type 'application/octet-stream' length 311558 bytes (304 KB)
# downloaded 304 KB

# Read and standardize the column names (see the PanglaoDB documentation), then
# keep human (Hs) associations.
pang <- data.table::fread(panglao_tsv)
data.table::setnames(pang, c(
  "species", "gene", "cell_type", "nicknames", "ubiquitousness_index",
  "product_description", "gene_type", "canonical", "germ_layer", "organ",
  "sensitivity_human", "sensitivity_mouse", "specificity_human",
  "specificity_mouse"
))
pang <- pang[grepl("Hs", species)]

# Public mapping from target lineages to database cell types.
# This merges cell-type names that objectively exist in the database; it does
# not select genes. The epithelial group includes lung type I/II alveolar and
# airway cells to match LUAD, and every entry can be looked up in the database.
type_map_list <- list(
  Epithelial  = c("Epithelial cells", "Pulmonary alveolar type I cells",
                  "Pulmonary alveolar type II cells", "Airway epithelial cells"),
  T_cells     = c("T cells"),
  NK_cells    = c("NK cells"),
  B_cells     = c("B cells"),
  Plasma      = c("Plasma cells"),
  Myeloid     = c("Macrophages", "Monocytes", "Alveolar macrophages"),
  DC          = c("Dendritic cells"),
  pDC         = c("Plasmacytoid dendritic cells"),
  Mast        = c("Mast cells"),
  Endothelial = c("Endothelial cells"),
  Fibroblast  = c("Fibroblasts"),
  Neutrophil  = c("Neutrophils")
)

# Build the mapping as a data.table for the vectorized join below.
map_dt <- data.table::data.table(lineage = character(), cell_type = character())
for (ln in names(type_map_list)) {
  map_dt <- data.table::rbindlist(list(
    map_dt, data.table::data.table(lineage = ln, cell_type = type_map_list[[ln]])))
}

# Vectorized join keeps only mapped cell types; no gene-level subjective choice.
pang <- merge(pang, map_dt, by = "cell_type", allow.cartesian = TRUE)
if (use_canonical_only) pang <- pang[canonical == 1]

# Summarize unique genes per lineage into marker_list; the loop preserves order.
lineage_names <- names(type_map_list)
marker_list <- vector("list", length(lineage_names))
names(marker_list) <- lineage_names
for (ln in lineage_names) {
  marker_list[[ln]] <- unique(pang[lineage == ln, gene])
}
message("PanglaoDB marker construction done (canonical_only=", use_canonical_only,
        "), elapsed: ", format(Sys.time() - t0), ".")
# PanglaoDB marker construction done (canonical_only=TRUE), elapsed: 2.253737 mins.

# Save two traceable artifacts: the full human association table and the
# lineage-gene long table used in this run.
data.table::fwrite(pang, file.path(res_dir, "PanglaoDB_human_used_long_table.csv"))
for (ln in lineage_names) {
  message(sprintf("%-12s marker count: %d", ln, length(marker_list[[ln]])))
}
# Epithelial   marker count: 81
# T_cells      marker count: 49
# NK_cells     marker count: 77
# B_cells      marker count: 47
# Plasma       marker count: 86
# Myeloid      marker count: 175
# DC           marker count: 116
# pDC          marker count: 50
# Mast         marker count: 127
# Endothelial  marker count: 184
# Fibroblast   marker count: 127
# Neutrophil   marker count: 62

rm(in_con, panglao_url, panglao_gz, panglao_tsv, use_canonical_only, t0, pang,
   type_map_list, map_dt, ln, lineage_names)



##### 0.8.2 Compute per-cell lineage scores
# Use the log-normalized matrix (data layer), since marker scoring is more
# meaningful on normalized values.
expr_log <- SeuratObject::GetAssayData(
  object = scRNAseq, assay = "RNA", layer = "data"
)
gene_universe <- rownames(expr_log)

# score_mat: rows = lineages, columns = cells, holding mean marker expression.
lineage_names <- names(marker_list)
score_mat <- matrix(NA_real_, nrow = length(lineage_names),
                    ncol = ncol(expr_log),
                    dimnames = list(lineage_names, colnames(expr_log)))

# Per lineage, vectorized column means avoid an explicit loop over cells.
for (ln in lineage_names) {
  genes_present <- intersect(marker_list[[ln]], gene_universe)
  if (length(genes_present) == 0) next # Skip if no marker is present; keep NA.
  score_mat[ln, ] <- Matrix::colMeans(expr_log[genes_present, , drop = FALSE])
}

# Take the highest-scoring lineage (argmax) for the marker prediction. Guard
# against cells where every lineage is NA, which would break max.col.
has_any <- colSums(!is.na(score_mat)) > 0
marker_pred <- rep("Unknown", ncol(score_mat))
names(marker_pred) <- colnames(score_mat)
marker_pred[has_any] <- rownames(score_mat)[max.col(t(score_mat[, has_any, drop = FALSE]))]

# Save the full score table (CSV) and the marker prediction for inspection.
write.csv(as.data.frame(score_mat), file.path(res_dir, "marker_lineage_scores.csv"))
scRNAseq <- SeuratObject::AddMetaData(
  object = scRNAseq, metadata = marker_pred, col.name = "Marker_pred"
)
print(table(scRNAseq@meta.data$Marker_pred))
# B_cells          DC Endothelial  Epithelial  Fibroblast        Mast     Myeloid    NK_cells  Neutrophil      Plasma     T_cells         pDC
#     453         321         169         439         279          50           5          26          33         123        2196          11

# Use a few present markers per lineage in a DotPlot to confirm high expression
# in the matching cell groups.
dot_genes <- lapply(marker_list, function(g) head(intersect(g, gene_universe), 4))
dot_genes <- unlist(dot_genes[sapply(dot_genes, length) > 0])

p_dot <- Seurat::DotPlot(scRNAseq, features = unique(dot_genes)) +
  ggplot2::coord_flip() +
  ggplot2::scale_size(range = c(0, 3.2), limits = c(0, 100)) +
  ggplot2::guides(
    size  = ggplot2::guide_legend(title = "Percent\nExpressed"),
    color = ggplot2::guide_colorbar(title = "Average\nExpression")
  ) &
  ggplot2::ggtitle("Canonical marker expression across cells") &
  ggplot2::theme(
    plot.title  = ggplot2::element_text(size = 9, hjust = 0.5),
    axis.title  = ggplot2::element_text(size = 7),
    axis.text   = ggplot2::element_text(size = 6),
    axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5),
    legend.title       = ggplot2::element_text(size = 6),
    legend.text        = ggplot2::element_text(size = 6),
    legend.key.height  = grid::unit(0.4, "cm"),
    legend.key.width   = grid::unit(0.25, "cm"),
    legend.spacing.y   = grid::unit(1, "cm"),
    legend.box.spacing = grid::unit(0.05, "cm")
  )
# print(p_dot)
ggplot2::ggsave(
  filename = file.path(fig_dir, "0.8.2_DotPlot_markers.png"),
  plot = p_dot, width = 4, height = 6, dpi = 300
)

rm(expr_log, gene_universe, lineage_names, score_mat, ln, genes_present,
   marker_pred, has_any, dot_genes, p_dot)
qs2::qs_save(scRNAseq, file = "./scRNAseq_0.8.3.qs2")




##### 0.9 Integrate the three lines into the final annotation #####
# This is the key step. Design principle: conservative, interpretable, and
# traceable rule by rule.

setwd(wd)
scRNAseq <- qs2::qs_read("./scRNAseq_0.8.3.qs2")



##### 0.9.1 Map fine SingleR labels to unified broad lineages
# A regex-based function collapses the HPCA and Monaco labels into broad
# lineages.
map_singleR_broad <- function(x) {
  # The input is a whole column (one vector per cell), so the function must be
  # vectorized. A scalar test such as if (is.na(x)) would raise "the condition
  # has length > 1".
  x <- as.character(x)
  out <- rep("Other", length(x))
  # Match by keyword (case-insensitive); more specific patterns come first.
  out[grepl("epith", x, ignore.case = TRUE)] <- "Epithelial"
  out[grepl("t.cell|t cell|cd[48]|treg|naive t|memory t|t_helper|t_cells", x, ignore.case = TRUE)] <- "T cells"
  out[grepl("nk", x, ignore.case = TRUE)] <- "NK cells"
  out[grepl("b.cell|b cell|b_cell|naive b|memory b", x, ignore.case = TRUE)] <- "B cells"
  out[grepl("plasma", x, ignore.case = TRUE)] <- "Plasma"
  out[grepl("mono|macro|myeloid|neutro|granuloc", x, ignore.case = TRUE)] <- "Myeloid"
  out[grepl("dendritic|dc$|_dc| dc", x, ignore.case = TRUE)] <- "DC"
  out[grepl("mast", x, ignore.case = TRUE)] <- "Mast"
  out[grepl("endoth", x, ignore.case = TRUE)] <- "Endothelial"
  out[grepl("fibro|stromal|mesench", x, ignore.case = TRUE)] <- "Fibroblast"
  # Cells with NA input (low confidence or missing) stay NA rather than Other.
  out[is.na(x)] <- NA_character_
  return(out)
}

meta <- data.table::as.data.table(scRNAseq@meta.data, keep.rownames = "cell_id")

# Map both the HPCA broad labels and the Monaco fine labels.
meta[, SingleR_broad_HPCA   := map_singleR_broad(SingleR_HPCA)]
meta[, SingleR_broad_Monaco := map_singleR_broad(SingleR_Monaco)]



##### 0.9.2 Define the final labeling rules
# Priority order, applied conservatively:
#  (R1) SCEVAN "tumor" cells become "LUAD epithelial", the malignant cells
#       scDARI targets. SCEVAN is the dedicated malignancy tool and its tumor
#       call combines CNV evidence with the normal reference, so it is primary.
#  (R2) Other cells first take the HPCA broad label; if HPCA is NA or Other and
#       Monaco gives a clear immune lineage, use Monaco.
#  (R3) If SingleR gives no valid broad label, fall back to the marker
#       prediction (Marker_pred).
#  (R4) If all three are inconclusive, keep "Unknown" rather than guessing.
meta[, annotations := "Unknown"]

# (R1) Malignant cells.
meta[SCEVAN_class == "tumor", annotations := "LUAD epithelial"]

# (R2) Non-malignant cells: fill with the HPCA broad label first (exclude Other).
meta[annotations == "Unknown" &
       !is.na(SingleR_broad_HPCA) & SingleR_broad_HPCA != "Other",
     annotations := SingleR_broad_HPCA]

# (R2 cont.) If HPCA is missing, use the Monaco broad immune label.
meta[annotations == "Unknown" &
       !is.na(SingleR_broad_Monaco) & SingleR_broad_Monaco != "Other",
     annotations := SingleR_broad_Monaco]

# (R3) If still unknown, fall back to the marker prediction (exclude Unknown).
meta[annotations == "Unknown" &
       !is.na(Marker_pred) & Marker_pred != "Unknown",
     annotations := Marker_pred]

# (R4) Everything left remains "Unknown".



##### 0.9.3 Write back to the Seurat object and verify
### Add final annotation labels
final_vec <- meta$annotations
names(final_vec) <- meta$cell_id
# Reorder to match the cells in the object exactly before writing.
final_vec <- final_vec[colnames(scRNAseq)]
scRNAseq@meta.data$annotations <- as.character(final_vec)

# Final per-type counts, the core result column.
print(table(scRNAseq@meta.data$annotations))
# B cells              DC     Endothelial      Epithelial      Fibroblast LUAD epithelial         Myeloid        NK cells          Plasma         T cells
#     941             149             179              50             172             381             287             290              94            1562

# Save the evidence table (CSV), retaining the three raw lines and final label.
data.table::fwrite(meta, file.path(res_dir, "annotation_evidence_table.csv"))


### Final annotation UMAP.
p_final <- Seurat::DimPlot(
  object = scRNAseq, group.by = "annotations", label = TRUE,
  repel = TRUE, label.size = 2 
) + ggplot2::ggtitle("Cell annotation") & ggplot2::theme(
  plot.title = ggplot2::element_text(size = 7, hjust = 0.5),
  axis.title = ggplot2::element_blank(),
  axis.text  = ggplot2::element_blank(),
  axis.ticks = ggplot2::element_blank(),
  axis.line  = ggplot2::element_blank(),
  legend.text        = ggplot2::element_text(size = 5.5),
  legend.key.height  = grid::unit(0.06, "cm"),
  legend.key.width   = grid::unit(0.06, "cm"),
  legend.spacing.y   = grid::unit(1, "cm"),
  legend.box.spacing = grid::unit(0.05, "cm")
)
# print(p_final)
ggplot2::ggsave(
  filename = file.path(fig_dir, "0.9.3_UMAP_final_annotation.png"),
  plot = p_final, width = 3, height = 2.5, dpi = 300
)


### The bar-chart version is kept here as commented reference code.
# prop_dt <- as.data.frame(table(scRNAseq@meta.data$annotations))
# colnames(prop_dt) <- c("cell_type", "n_cells")
# prop_dt$fraction <- prop_dt$n_cells / sum(prop_dt$n_cells)
# p_prop <- ggplot2::ggplot(
#   prop_dt, ggplot2::aes(x = reorder(cell_type, -n_cells),
#                         y = n_cells, fill = cell_type)
# ) + ggplot2::geom_col(show.legend = FALSE) +
#   ggplot2::labs(x = "Cell type", y = "Number of cells",
#                 title = "Cell type composition") +
#   ggplot2::theme_bw() +
#   ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
# ggplot2::ggsave(
#   filename = file.path(fig_dir, "0.9.3_Bar_cell_type_composition.png"),
#   plot = p_prop, width = 3, height = 2.5, dpi = 300
# )


### Cell-type composition pie chart
# The whole circle is all cells and each wedge angle is the type fraction.
# Large wedges carry the cell name inside; counts and percentages are in the
# legend.
prop_dt <- as.data.frame(table(scRNAseq@meta.data$annotations))
colnames(prop_dt) <- c("cell_type", "n_cells")
prop_dt$fraction  <- prop_dt$n_cells / sum(prop_dt$n_cells)
prop_dt$pct       <- prop_dt$fraction * 100
prop_dt$cell_type <- factor(
  prop_dt$cell_type,
  levels = prop_dt$cell_type[order(-prop_dt$n_cells)]
)
prop_dt <- prop_dt[order(prop_dt$cell_type), ]
# Inside label: write the name only for wedges above 5%; others get an empty label.
prop_dt$lab <- ifelse(prop_dt$pct > 5, as.character(prop_dt$cell_type), "")

# Enlarge the pie outer radius: copy the official transform and change only
# the r_rescale outer radius from 0.4 to 0.5.
CoordPolarBig <- ggplot2::ggproto(
  "CoordPolarBig", ggplot2::CoordPolar,
  transform = function(self, data, panel_params) {
    arc <- self$start + c(0, 2 * pi)
    dir <- self$direction
    data <- ggplot2:::rename_data(self, data)
    data$r <- ggplot2:::r_rescale(data$r, panel_params$r.range, c(0, 0.5))
    data$theta <- ggplot2:::theta_rescale(data$theta, panel_params$theta.range,
                                          arc, dir)
    data$x <- data$r * sin(data$theta) + 0.5
    data$y <- data$r * cos(data$theta) + 0.5
    data
  })
coord_polar_big <- function(theta = "y", start = 0, direction = 1, clip = "on") {
  ggplot2::ggproto(NULL, CoordPolarBig, theta = theta,
                   r = if (theta == "x") "y" else "x",
                   start = start, direction = sign(direction), clip = clip)
}

legend_lab <- setNames(
  sprintf("%s: %d, %.1f%%", prop_dt$cell_type, prop_dt$n_cells, prop_dt$pct),
  prop_dt$cell_type
)

p_prop <- ggplot2::ggplot(
  prop_dt, ggplot2::aes(x = factor(1), y = n_cells, fill = cell_type)
) + ggplot2::geom_col(width = 1, color = "white", linewidth = 0.3) +
  coord_polar_big(theta = "y", start = 0) +
  ggplot2::geom_text(ggplot2::aes(x = 1, label = lab),
                     position = ggplot2::position_stack(vjust = 0.5),
                     color = "white", fontface = "bold", size = 1.5) +
  ggplot2::scale_fill_discrete(labels = legend_lab) +
  ggplot2::labs(title = "Cell type composition", x = NULL, y = NULL) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    axis.text   = ggplot2::element_blank(),
    axis.ticks  = ggplot2::element_blank(),
    axis.line   = ggplot2::element_blank(),
    axis.title  = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    panel.border     = ggplot2::element_blank(),
    plot.title  = ggplot2::element_text(size = 7, hjust = 0.5),
    legend.position = "right",
    legend.title = ggplot2::element_blank(),
    legend.text  = ggplot2::element_text(size = 5),
    legend.key.height = grid::unit(0.25, "cm"),
    legend.key.width  = grid::unit(0.25, "cm"),
    legend.box.spacing = grid::unit(0.1, "cm"),
    plot.margin = ggplot2::margin(0, 0, 0, 0)
  )
# print(p_prop)
ggplot2::ggsave(
  filename = file.path(fig_dir, "0.9.3_Pie_cell_type_composition.png"),
  plot = p_prop, width = 3, height = 2.5, dpi = 300
)

rm(meta, final_vec, prop_dt, CoordPolarBig, marker_list, legend_lab,
   p_final, p_prop, coord_polar_big, map_singleR_broad)
qs2::qs_save(scRNAseq, file = "./scRNAseq_0.9.3.qs2")




##### 0.10 Cell and gene filtering #####
setwd(wd)
scRNAseq <- qs2::qs_read("./scRNAseq_0.9.3.qs2")


### Cell filtering
# Keep the "LUAD epithelial" and "Epithelial" cells for the downstream GRN.
scRNAseq <- subset(
  scRNAseq, 
  subset = annotations %in% c("LUAD epithelial", "Epithelial")
)

# Rebuild a fresh object from the count layer and add the unified lineage label.
scRNAseq <- SeuratObject::CreateSeuratObject(SeuratObject::LayerData(
  object = scRNAseq, assay = "RNA", layer = "counts"
))
scRNAseq[["seurat_annotations"]] <- "LUAD"


### Gene filtering: focus on protein-coding genes
# Recompute percent.mt so mitochondrial genes can be removed safely.
scRNAseq[["percent.mt"]] <- Seurat::PercentageFeatureSet(scRNAseq, pattern = "^MT-")

genes <- rownames(scRNAseq)
n_before <- length(genes)

# A. Clone or uncharacterized symbols: HGNC official names have no ".number"
#    version, so names ending in .number (e.g. AL627309.1) are GenBank clones.
is_clone <- grepl("\\.[0-9]+$", genes)
# B. Explicit non-coding RNA: LOC/LINC/MIR/SNORD/SNORA and antisense -AS names.
is_noncoding <- grepl("^(LOC|LINC|MIR|SNORD|SNORA)|-AS\\d*$", genes)
# C. Mitochondrial genes; percent.mt is already computed above.
is_mt <- grepl("^MT-", genes)

genes_to_drop <- is_clone | is_noncoding | is_mt
genes_to_keep <- genes[!genes_to_drop]

message("Gene filtering: removed ", sum(genes_to_drop), ", kept ",
        length(genes_to_keep), " (before ", n_before, ").")
# Gene filtering: removed 13145, kept 20393 (before 33538).

scRNAseq <- subset(scRNAseq, features = genes_to_keep)
print(scRNAseq)
# An object of class Seurat 
# 20393 features across 431 samples within 1 assay 
# Active assay: RNA (20393 features, 0 variable features)
#  1 layer present: counts

rm(genes, n_before, is_clone, is_noncoding, is_mt, genes_to_drop, genes_to_keep,
   fig_dir, ref_dir, res_dir, scevan_dir)
qs2::qs_save(scRNAseq, file = "./scRNAseq.qs2")





########## Part 1: Data Preprocessing ##########
##### 1.1 Identifying TFs #####
setwd(wd)
scRNAseq <- qs2::qs_read("./scRNAseq.qs2")
monitor <- suppressMessages(peakRAM::peakRAM({
  TFs <- get_TFs_from_priors(
    scRNAseq = scRNAseq, timeout = 99999, delay_time = 0
  )
}))
message("Get ", length(TFs), " TFs with priors, ", print_run_stats(monitor))
# Get 1089 TFs with priors, running: 12 hours 49 mins 12 secs, peak RAM: 1 GB 968 MB

# Check for failed downloads.
download_information <- readRDS(
  "./1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/download_information.rds"
)
download_information_fail <- download_information[
  download_information$status == "URL not found or download error", 
]
TFs_fail <- rownames(download_information_fail)
if (length(TFs_fail) > 0) {
  message("TFs with failed prior download: ", 
          paste(TFs_fail, collapse = ", "), ".")
  message("Related download information:")
  print(download_information_fail)
  if (interactive()) View(download_information_fail)
  stop(
    "For each failed TF, manually download the file listed in $url to the path in $destination. Re-run this code until all TF priors are successfully downloaded."
  )
}
# TFs with failed prior download: AR, CTCF, FOXA1.
# Related download information:
#                                                           url                                                                                           destination                             status          time
# AR       https://chip-atlas.dbcls.jp/data/hg38/target/AR.10.tsv    /mnt/i/scDARI_Paper/5-apply/1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/AR.tsv URL not found or download error  22.5978 mins
# CTCF   https://chip-atlas.dbcls.jp/data/hg38/target/CTCF.10.tsv  /mnt/i/scDARI_Paper/5-apply/1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/CTCF.tsv URL not found or download error 11.29276 mins
# FOXA1 https://chip-atlas.dbcls.jp/data/hg38/target/FOXA1.10.tsv /mnt/i/scDARI_Paper/5-apply/1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/FOXA1.tsv URL not found or download error  18.4205 mins
# Error: For each failed TF, manually download the file listed in $url to the path in $destination. Re-run this code until all TF priors are successfully downloaded.

# Manually download 
# https://chip-atlas.dbcls.jp/data/hg38/target/AR.10.tsv    to ./1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/AR.tsv,
# https://chip-atlas.dbcls.jp/data/hg38/target/CTCF.10.tsv  to ./1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/CTCF.tsv,
# https://chip-atlas.dbcls.jp/data/hg38/target/FOXA1.10.tsv to ./1.1 Data Preprocessing - Get TFs From Database/ChIP_Atlas_Priors/FOXA1.tsv,
# then continue with the code below.

setwd(wd)
monitor <- suppressMessages(peakRAM::peakRAM({
  TFs <- get_TFs_from_priors(scRNAseq = scRNAseq, delay_time = 0)
}))
message("[1.1] Get ", length(TFs), " TFs with priors, ", print_run_stats(monitor))
# [1.1] Get 1092 TFs with priors, running: 0 hours 5 mins 57 secs, peak RAM: 2 GB 72 MB

qs2::qs_save(TFs, file = "./1.1 Data Preprocessing - Get TFs From Database/TFs.qs2")
rm(download_information, download_information_fail, TFs_fail)




##### 1.2 Filtering TGs #####
setwd(wd)
if (!exists("scRNAseq", inherits = FALSE)) 
  scRNAseq = qs2::qs_read("./scRNAseq.qs2")
monitor = suppressMessages(peakRAM::peakRAM({
  TGs = filter_TGs(
    scRNAseq = scRNAseq, forced_feature_calculation = TRUE
  )
}))
message("[1.2] Get ", length(TGs), " TGs, ", print_run_stats(monitor))
# [1.2] Get 12840 TGs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 39 MB

qs2::qs_save(TGs, file = "./1.2 Data Preprocessing - Filter TGs/TGs.qs2")




##### 1.3 Generating Counts Matrices for TFs/TGs Expression #####
setwd(wd)
if (!exists("TFs", inherits = FALSE)) 
  TFs = qs2::qs_read("./1.1 Data Preprocessing - Get TFs From Database/TFs.qs2")
if (!exists("TGs", inherits = FALSE)) 
  TGs = qs2::qs_read("./1.2 Data Preprocessing - Filter TGs/TGs.qs2")
if (!exists("scRNAseq", inherits = FALSE)) 
  scRNAseq = qs2::qs_read("./scRNAseq.qs2")
monitor = suppressMessages(peakRAM::peakRAM({
  Basic_Info = get_expression_matrix(TFs = TFs, TGs = TGs, scRNAseq = scRNAseq)
}))
message(
  "[1.3] ", length(Basic_Info[["TFs"]]), " TFs, ", 
  length(Basic_Info[["TGs"]]), " TGs, ", 
  ncol(Basic_Info[["scRNAseq_for_GRN"]]), " cells, ", print_run_stats(monitor)
)
# [1.3] 1092 TFs, 12840 TGs, 431 cells, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 51 MB

qs2::qs_save(Basic_Info, file = "./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2")





########## Part 2: Inferring Pseudotime, Branching, and Grouping Cells ##########
##### 2.1 Pseudotime Analysis and Cell Branch Partitioning #####
##### 2.1.1 Obtaining Relevant Data of Cell Types of Interest
setwd(wd)
if (!exists("Basic_Info", inherits = FALSE)) 
  Basic_Info = qs2::qs_read(
    "./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2"
  )
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_data = get_interest_cell_type_data(
    Basic_Info = Basic_Info, interest_cell_type = dataset, ncores = ncores
  )
}))
message("[2.1.1] ", print_run_stats(monitor))
# [2.1.1] running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 196 MB

qs2::qs_save(
  interest_cell_type_data, 
  file = "./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2"
)



##### 2.1.2 Pseudotemporal Ordering and Branching Analysis of Cell Types of Interest
setwd(wd)
if (!exists("interest_cell_type_data", inherits = FALSE)) 
  interest_cell_type_data = qs2::qs_read(
    "./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2"
  )
library(DDRTree)
monitor = peakRAM::peakRAM({
  interest_cell_type_Branches = order_pseudotime_and_divide_branches(
    interest_cell_type_data = interest_cell_type_data,
    auto_param_selection = FALSE, 
    ncenter = 4 # Ensure that only one group is identified.
  )
})
# Run: Performing pseudotime ordering and branch partitioning for cell types of interest. Time: 2026-11-18 19:11:10.55178.
# Folder already exists: 2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment.
# The current working directory has been switched to: /mnt/i/scDARI_Paper/5-apply/2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment.
# Pseudotime ordering and branch partitioning for cell type: LUAD.
# Folder already exists: 2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment.
# The current working directory has been switched to: /mnt/i/scDARI_Paper/5-apply/2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/LUAD.
# Building the Monocle CellDataSet from counts.
# Estimating size factors and dispersions.
# It is recommended to use dplyr R package version 1.1.4, as later versions are not compatible with monocle.
# Removing 54 outliers
# Setting the ordering genes for trajectory inference.
# Reducing dimensions with DDRTree.
# Found more than one class "dist" in cache; using the first, from namespace 'spam'
# Also defined by ‘BiocGenerics’
# Found more than one class "dist" in cache; using the first, from namespace 'spam'
# Also defined by ‘BiocGenerics’
# Ordering cells along the trajectory.
# It is recommended to use igraph R package version 2.0.3, as later versions are not compatible with monocle.
# Saving the CellDataSet as interest_cds.rds.
# Generating 2D visualizations by pseudotime and cell states saved in: 2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment.
# Valid states in this cell type: 1.
# Interactively input the number of branches (based on visualization results in: 2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/cell_type/).
# Please enter the number of branches based on the trajectory plots (a positive integer, e.g., 3): 1
# Interactively input the integer vector of cell state order for each branch (based on visualization results in: 2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/cell_type/).
# Please enter the space-separated state IDs for branch 1 (e.g. 1 2 3): 1
# Extracting and ordering cells for each branch.
# The current working directory has been switched to: /mnt/i/scDARI_Paper/5-apply/2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment.
# The current working directory has been switched to: /mnt/i/scDARI_Paper/5-apply.
# Finish: Performing pseudotime ordering and branch partitioning for cell types of interest. Time: 2026-11-18 19:15:12.102883.
# Running time: 
#   Time difference of 4.025852 mins
# Warning messages:
#   1: glm.fit: algorithm did not converge 
# 2: In log(ifelse(y == 0, 1, y/mu)) : NaNs produced
# 3: step size truncated due to divergence 
# 4: In dfs(graph = graph, root = root, mode = mode, unreachable = unreachable,  :
#             Argument `neimode' is deprecated; use `mode' instead
# 5: In dfs(graph = graph, root = root, mode = mode, unreachable = unreachable,  :
#   Argument `neimode' is deprecated; use `mode' instead
# 6: `aes_string()` was deprecated in ggplot2 3.0.0.
# ℹ Please use tidy evaluation idioms with `aes()`.
# ℹ See also `vignette("ggplot2-in-packages")` for more information.
# ℹ The deprecated feature was likely used in the monocle package.
#   Please report the issue to the authors.
# This warning is displayed once per session.
# Call warnings()lifecycle::last_lifecycle_warnings() to see where this warning was generated. 
# 7: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
# ℹ Please use `linewidth` instead.
# ℹ The deprecated feature was likely used in the monocle package.
#   Please report the issue to the authors.
# This warning is displayed once per session.
# Call warnings()lifecycle::last_lifecycle_warnings() to see where this warning was generated. 
# 8: The `size` argument of `element_line()` is deprecated as of ggplot2 3.4.0.
# ℹ Please use the `linewidth` argument instead.
# ℹ The deprecated feature was likely used in the monocle package.
#   Please report the issue to the authors.
# This warning is displayed once per session.
# Call warnings()lifecycle::last_lifecycle_warnings() to see where this warning was generated.

message("[2.1.2] ", print_run_stats(monitor))
# [2.1.2] running: 0 hours 4 mins 2 secs, peak RAM: 1 GB 412 MB

qs2::qs_save(
  interest_cell_type_Branches, 
  file = "./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_Branches.qs2"
)




##### 2.2 Cell Grouping and Group-Wise Information Specification #####
# One objective of this application experiment is to verify the adequacy of the 
# dynamics model in characterizing TF–TG regulation. We therefore favor a larger 
# number of groups, each supported by reliable data aggregation. Rather than 
# pursuing high coverage of the inferred GRN or detecting regulation among weakly 
# expressed genes, the experiment aims to demonstrate the plausibility and 
# practical utility of the scDARI kinetic model through clear regulatory 
# relationships among robustly expressed genes. Accordingly, the grouping 
# criteria are stricter than those used in the benchmark experiments: with 
# n_min = 5, at least 15 groups are required, and as many TGs as possible should 
# be included subject to a minimum of 300 TFs. 

# Therefore, only these three parameters are specified explicitly, while all 
# other settings remain identical to those in the benchmark experiments:
alpha_TF = 0.72
alpha_TG = 0.78
n_min_expected = 5



##### 2.2.1 Retrieving Pseudotemporal Expression Vectors for Each Gene
setwd(wd)
if (!exists("interest_cell_type_Branches", inherits = FALSE)) 
  interest_cell_type_Branches = qs2::qs_read(
    "./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_Branches.qs2"
  )
if (!exists("interest_cell_type_data", inherits = FALSE)) 
  interest_cell_type_data = qs2::qs_read(
    "./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2"
  )
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_genes_pseudotime_info = get_genes_pseudotime_info(
    interest_cell_type_Branches = interest_cell_type_Branches,
    interest_cell_type_data = interest_cell_type_data,
    alpha_TF = alpha_TF, alpha_TG = alpha_TG, alpha_cell = 1, 
    ncores = ncores, sparsity_cut = NULL
  )
}))
message(
  "[2.2.1] ", 
  length(interest_cell_type_genes_pseudotime_info[[dataset]][["Branches_TFs"]][[1]]), 
  " TFs, ",
  length(interest_cell_type_genes_pseudotime_info[[dataset]][["Branches_TGs"]][[1]]), 
  " TGs, ", print_run_stats(monitor)
)
# [2.2.1] 305 TFs, 2820 TGs, running: 0 hours 0 mins 2 secs, peak RAM: 0 GB 180 MB

qs2::qs_save(
  interest_cell_type_genes_pseudotime_info, 
  file = "./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2"
)



##### 2.2.2 Grouping Cells and Calculating Valid (Non-Zero) Expression Values per Group
setwd(wd)
if (!exists("interest_cell_type_genes_pseudotime_info", inherits = FALSE)) 
  interest_cell_type_genes_pseudotime_info = qs2::qs_read(
    "./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2"
  )

n_cell = round(mean(unlist(
  interest_cell_type_genes_pseudotime_info[[1]][["Branches_n_cell"]]
)))
fit_scale_factor = 1.05
points_x_for_fitting_nc_and_nmin = c(
  round(n_cell * 0.5 * fit_scale_factor),
  round(n_cell * 1.05),
  round(n_cell * 1.5 * fit_scale_factor)
)
message(
  "[2.2.2] points_x_for_fitting_nc_and_nmin = c(", 
  paste(points_x_for_fitting_nc_and_nmin, collapse = ", "), ")."
)
# [2.2.2] points_x_for_fitting_nc_and_nmin = c(226, 453, 679).

points_y_for_fitting_nc_and_nmin = c(
  n_min_expected - 1, n_min_expected, n_min_expected + 1
)
message(
  "[2.2.2] points_y_for_fitting_nc_and_nmin = c(", 
  paste(points_y_for_fitting_nc_and_nmin, collapse = ", "), ")."
)
# [2.2.2] points_y_for_fitting_nc_and_nmin = c(4, 5, 6).

monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_group = cell_grouping(
    interest_cell_type_genes_pseudotime_info = interest_cell_type_genes_pseudotime_info,
    points_x_for_fitting_nc_and_nmin = points_x_for_fitting_nc_and_nmin,
    points_y_for_fitting_nc_and_nmin = points_y_for_fitting_nc_and_nmin,
    ncores = ncores
  )
}))
message(
  "[2.2.2] Get ", interest_cell_type_group[[1]][["Branches_n_group"]][[1]], 
  " groups, n_min is ", interest_cell_type_group[[1]][["n_min"]], ", ", 
  print_run_stats(monitor)
)
# [2.2.2] Get 15 groups, n_min is 5, running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 176 MB

rm(alpha_TF, alpha_TG, n_cell, fit_scale_factor, 
   points_x_for_fitting_nc_and_nmin, n_min_expected, 
   points_y_for_fitting_nc_and_nmin)
qs2::qs_save(interest_cell_type_group, file = "./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2")





########## Part 3: Constructing Initial GRNs ##########
##### 3.1 Constructing an Initial GRN for Comprehensive TG-TF Pairs #####
##### 3.1.1  Constructing an Initial GRN for Comprehensive Pairs
setwd(wd)
if (!exists("interest_cell_type_data", inherits = FALSE)) 
  interest_cell_type_data = qs2::qs_read(
    "./2.1 Data Processing - Pseudotime Analysis And Cell Branching Assignment/interest_cell_type_data.qs2"
  )
if (!exists("interest_cell_type_genes_pseudotime_info", inherits = FALSE)) 
  interest_cell_type_genes_pseudotime_info = qs2::qs_read(
    "./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2"
  )
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_iGRN_all = calculate_iGRN(
    interest_cell_type_data = interest_cell_type_data,
    interest_cell_type_genes_pseudotime_info = 
      interest_cell_type_genes_pseudotime_info
  )
}))
message(
  "[3.1.1] ", ncol(interest_cell_type_iGRN_all[[1]]), " TFs, ",
  nrow(interest_cell_type_iGRN_all[[1]]), " TGs, ",
  sum(interest_cell_type_iGRN_all[[1]] > 0), " pairs, ", 
  print_run_stats(monitor)
)
# [3.1.1] 305 TFs, 2820 TGs, 860100 pairs, running: 0 hours 0 mins 11 secs, peak RAM: 0 GB 186 MB

qs2::qs_save(
  interest_cell_type_iGRN_all, 
  file = "./3 get iGRN/interest_cell_type_iGRN_all.qs2"
)



##### 3.1.2 Filtering the Initial GRN by ChIP-Atlas Priors
setwd(wd)
if (!exists("interest_cell_type_iGRN_all", inherits = FALSE)) 
  interest_cell_type_iGRN_all = qs2::qs_read(
    "./3 get iGRN/interest_cell_type_iGRN_all.qs2"
  )
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_iGRN = filter_iGRN_by_ChIP_Atlas_priors(
    interest_cell_type_iGRN = interest_cell_type_iGRN_all
  )
}))
message(
  "[3.1.2] ", ncol(interest_cell_type_iGRN[[1]]), " TFs, ",
  nrow(interest_cell_type_iGRN[[1]]), " TGs, ",
  sum(interest_cell_type_iGRN[[1]] > 0), " pairs, ", print_run_stats(monitor)
)
# [3.1.2] 304 TFs, 2712 TGs, 533710 pairs, running: 0 hours 0 mins 23 secs, peak RAM: 0 GB 301 MB

qs2::qs_save(
  interest_cell_type_iGRN, file = "./3 get iGRN/interest_cell_type_iGRN.qs2"
)




##### 3.2 Setting the Regulatory Threshold tau #####
setwd(wd)
if (!exists("interest_cell_type_iGRN", inherits = FALSE)) 
  interest_cell_type_iGRN = qs2::qs_read(
    "./3 get iGRN/interest_cell_type_iGRN.qs2"
  )
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_tau = get_cell_type_tau(
    interest_cell_type_iGRN = interest_cell_type_iGRN
  )
}))
message(
  "[3.2] tau is ", round(interest_cell_type_tau[1], 4), ", ",
  print_run_stats(monitor)
)
# [3.2] tau is 0.095, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 28 MB

qs2::qs_save(
  interest_cell_type_tau, 
  file = "./3 get iGRN/interest_cell_type_tau.qs2"
)




##### 3.3 Constructing the Branch iGRN #####
setwd(wd)
if (!exists("interest_cell_type_iGRN", inherits = FALSE)) 
  interest_cell_type_iGRN = qs2::qs_read(
    "./3 get iGRN/interest_cell_type_iGRN.qs2"
  )
if (!exists("interest_cell_type_group", inherits = FALSE)) 
  interest_cell_type_group = qs2::qs_read(
    "./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2"
  )
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_branch_iGRN = get_branch_iGRN(
    interest_cell_type_iGRN = interest_cell_type_iGRN,
    interest_cell_type_group = interest_cell_type_group,
    ncores = ncores
  )
}))
message(
  "[3.3] ", paste(unlist(lapply(interest_cell_type_branch_iGRN[[1]], ncol)), 
                  collapse = "/"), " TFs, ", 
  paste(unlist(lapply(interest_cell_type_branch_iGRN[[1]], nrow)), 
        collapse = "/"), " TGs, ",
  paste(sapply(
    interest_cell_type_branch_iGRN[[1]], function(df) sum(df > 0, na.rm = TRUE)
  ), collapse = "/"), " pairs, ", print_run_stats(monitor)
)
# [3.3] 304 TFs, 2712 TGs, 533710 pairs, running: 0 hours 0 mins 0 secs, peak RAM: 0 GB 128 MB

qs2::qs_save(
  interest_cell_type_branch_iGRN, 
  file = "./3 get iGRN/interest_cell_type_branch_iGRN.qs2"
)





########## Part 4: Developing DARI-Based GRN Regression Predictive Models for Each Branch ##########
##### 4.1 Partitioning Training Sets #####
setwd(wd)
if (!exists("interest_cell_type_branch_iGRN", inherits = FALSE)) 
  interest_cell_type_branch_iGRN = qs2::qs_read(
    "./3 get iGRN/interest_cell_type_branch_iGRN.qs2"
  )
if (!exists("interest_cell_type_tau", inherits = FALSE)) 
  interest_cell_type_tau = qs2::qs_read(
    "./3 get iGRN/interest_cell_type_tau.qs2"
  )
if (!exists("interest_cell_type_group", inherits = FALSE)) 
  interest_cell_type_group = qs2::qs_read(
    "./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2"
  )

# The underlying objective is the same as in Section 2.2: to achieve a more 
# fine-grained dynamics model. To this end, the refine parameter is changed 
# from its default TRUE to FALSE so as to enlarge the training set.
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_branch_training_set = select_training_set(
    interest_cell_type_branch_iGRN = interest_cell_type_branch_iGRN,
    interest_cell_type_tau = interest_cell_type_tau,
    interest_cell_type_group = interest_cell_type_group,
    refine = FALSE,
    ncores = ncores
  )
}))
message(
  "[4.1] ", paste(lapply(interest_cell_type_branch_training_set[[1]], nrow), 
                  collapse = ","), " training pairs, ", print_run_stats(monitor)
)
# [4.1] 2849,2849 training pairs, running: 0 hours 0 mins 36 secs, peak RAM: 0 GB 210 MB

qs2::qs_save(
  interest_cell_type_branch_training_set, 
  file = "./4 Build Prediction Model/interest_cell_type_branch_training_set.qs2"
)




##### 4.2 Initializing Parameters #####
setwd(wd)
monitor = suppressMessages(peakRAM::peakRAM({
  initial_params = initialize_params()
}))
message("[4.2] ", print_run_stats(monitor))
# [4.2] running: 0 hours 0 mins 1 secs, peak RAM: 0 GB 0 MB

qs2::qs_save(
  initial_params, 
  file = "./4 Build Prediction Model/initial_params.qs2"
)




##### 4.3 Training Models for Each Branch #####
setwd(wd)
if (!exists("interest_cell_type_branch_training_set", inherits = FALSE)) 
  interest_cell_type_branch_training_set = qs2::qs_read(
    "./4 Build Prediction Model/interest_cell_type_branch_training_set.qs2"
  )
if (!exists("initial_params", inherits = FALSE)) 
  initial_params = qs2::qs_read("./4 Build Prediction Model/initial_params.qs2")
if (!exists("interest_cell_type_group", inherits = FALSE)) 
  interest_cell_type_group = qs2::qs_read(
    "./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2"
  )
if (!exists("interest_cell_type_tau", inherits = FALSE)) 
  interest_cell_type_tau = qs2::qs_read(
    "./3 get iGRN/interest_cell_type_tau.qs2"
  )
if (!exists("interest_cell_type_genes_pseudotime_info", inherits = FALSE)) 
  interest_cell_type_genes_pseudotime_info = qs2::qs_read(
    "./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2"
  )

# The underlying objective is the same as in Section 2.2: to achieve a more 
# fine-grained dymamics model. To this end, max_epochs is increased from its 
# default 500 to 1000 and early_stop from its default 10 to 15, allowing more 
# thorough training.
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_branch_model_train_all = model_train(
    interest_cell_type_branch_training_set = 
      interest_cell_type_branch_training_set,
    initial_params = initial_params, 
    interest_cell_type_group = interest_cell_type_group,
    interest_cell_type_tau = interest_cell_type_tau,
    interest_cell_type_genes_pseudotime_info = 
      interest_cell_type_genes_pseudotime_info,
    max_epochs = 1000, early_stop = 15,
    ncores = ncores
  )
}))
message("[4.3] ", print_run_stats(monitor))
# [4.3] running: 1 hours 6 mins 7 secs, peak RAM: 0 GB 445 MB

qs2::qs_save(
  interest_cell_type_branch_model_train_all, 
  file = "./4 Build Prediction Model/interest_cell_type_branch_model_train_all.qs2"
)


interest_cell_type_branch_model_train = interest_cell_type_branch_model_train_all
for (cell_type in names(interest_cell_type_branch_model_train)) {
  df = interest_cell_type_branch_model_train[[cell_type]][["best_pred_result"]]
  bad_flag = with(
    df, theta_p < interest_cell_type_tau[cell_type] | theta_difference > 0.1
  )
  rownames_filtered = rownames(df)[bad_flag]
  interest_cell_type_branch_model_train[[cell_type]][["best_pred_result"]] = 
    df[!bad_flag, ]
  for (n in seq_len(
    length(interest_cell_type_branch_model_train[[cell_type]]) - 1
  )) {
    lst = 
      interest_cell_type_branch_model_train[[cell_type]][[paste0("branch", n)]]
    interest_cell_type_branch_model_train[[cell_type]][[paste0("branch", n)]] =
      lst[!names(lst) %in% rownames_filtered]
  }
}
qs2::qs_save(
  interest_cell_type_branch_model_train, 
  file = "./4 Build Prediction Model/interest_cell_type_branch_model_train.qs2"
)





########## Part 5: Predicting GRN ##########
##### 5.1 Getting Data for Inferring GRN #####
setwd(wd)
if (!exists("interest_cell_type_branch_iGRN", inherits = FALSE)) 
  interest_cell_type_branch_iGRN = qs2::qs_read(
    "./3 get iGRN/interest_cell_type_branch_iGRN.qs2"
  )
if (!exists("interest_cell_type_group", inherits = FALSE)) 
  interest_cell_type_group = qs2::qs_read(
    "./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2"
  )
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_branch_data_for_GRN_infer = get_data_for_inferring_GRN(
    interest_cell_type_branch_iGRN = interest_cell_type_branch_iGRN,
    interest_cell_type_group = interest_cell_type_group,
    n_part = ncores, ncores = ncores
  )
}))
message("[5.1] ", print_run_stats(monitor))
# [5.1] running: 0 hours 0 mins 9 secs, peak RAM: 0 GB 548 MB

qs2::qs_save(
  interest_cell_type_branch_data_for_GRN_infer, 
  file = "./5 Infer GRN/interest_cell_type_branch_data_for_GRN_infer.qs2"
)




##### 5.2 Inferring the Branch GRN #####
setwd(wd)
if (!exists("interest_cell_type_branch_data_for_GRN_infer", inherits = FALSE)) 
  interest_cell_type_branch_data_for_GRN_infer = qs2::qs_read(
    "./5 Infer GRN/interest_cell_type_branch_data_for_GRN_infer.qs2"
  )
if (!exists("interest_cell_type_tau", inherits = FALSE)) 
  interest_cell_type_tau = qs2::qs_read(
    "./3 get iGRN/interest_cell_type_tau.qs2"
  )
if (!exists("interest_cell_type_branch_model_train", inherits = FALSE)) 
  interest_cell_type_branch_model_train = qs2::qs_read(
    "./4 Build Prediction Model/interest_cell_type_branch_model_train.qs2"
  )
if (!exists("interest_cell_type_group", inherits = FALSE)) 
  interest_cell_type_group = qs2::qs_read(
    "./2.2 Data Processing - Cell Grouping/interest_cell_type_group.qs2"
  )
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_pGRN = infer_GRN(
    interest_cell_type_branch_data_for_GRN_infer = 
      interest_cell_type_branch_data_for_GRN_infer,
    interest_cell_type_tau = interest_cell_type_tau,
    interest_cell_type_branch_model_train = 
      interest_cell_type_branch_model_train,
    interest_cell_type_group = interest_cell_type_group,
    select_cell_type = NULL, select_branch = NULL,
    each = ceiling(max(sapply(
      interest_cell_type_branch_data_for_GRN_infer[[1]][
        -length(interest_cell_type_branch_data_for_GRN_infer[[1]])
      ], nrow
    )) / ncores), 
    ncores = ncores
  )
})); gc()
message(
  "[5.2] ncores = ", ncores, " | object size is ", 
  round(object.size(interest_cell_type_pGRN)/1024^3, digits = 1), " GB | ", 
  print_run_stats(monitor)
)
# [5.2] ncores = 78 | object size is 0 GB | running: 0 hours 9 mins 41 secs, peak RAM: 0 GB 545 MB

qs2::qs_save(
  interest_cell_type_pGRN, 
  file = "./5 Infer GRN/interest_cell_type_pGRN.qs2"
) 
rm(ncores_5.2)




##### 5.3 Selecting Best Prediction for Each TF-TG #####
setwd(wd)
if (!exists("interest_cell_type_pGRN", inherits = FALSE)) 
  interest_cell_type_pGRN = qs2::qs_read(
    "./5 Infer GRN/interest_cell_type_pGRN.qs2"
  ); gc()
if (!exists("interest_cell_type_genes_pseudotime_info", inherits = FALSE)) 
  interest_cell_type_genes_pseudotime_info = qs2::qs_read(
    "./2.2 Data Processing - Cell Grouping/interest_cell_type_genes_pseudotime_info.qs2"
  )
if (!exists("interest_cell_type_iGRN", inherits = FALSE)) 
  interest_cell_type_iGRN = qs2::qs_read(
    "./3 get iGRN/interest_cell_type_iGRN.qs2"
  )
if (!exists("Basic_Info", inherits = FALSE)) 
  Basic_Info = qs2::qs_read(
    "./1.3 Data Preprocessing - Filter Expression Matrix/Basic_Info.qs2"
  )
if (!exists("interest_cell_type_tau", inherits = FALSE)) 
  interest_cell_type_tau = qs2::qs_read(
    "./3 get iGRN/interest_cell_type_tau.qs2"
  )
if (!exists("interest_cell_type_branch_data_for_GRN_infer", inherits = FALSE)) 
  interest_cell_type_branch_data_for_GRN_infer = qs2::qs_read(
    "./5 Infer GRN/interest_cell_type_branch_data_for_GRN_infer.qs2"
  )
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_pGRN = select_best_prediction(
    interest_cell_type_pGRN = interest_cell_type_pGRN,
    interest_cell_type_genes_pseudotime_info = 
      interest_cell_type_genes_pseudotime_info,
    interest_cell_type_iGRN = interest_cell_type_iGRN, Basic_Info = Basic_Info,
    interest_cell_type_tau = interest_cell_type_tau,
    each = ceiling(max(sapply(
      interest_cell_type_branch_data_for_GRN_infer[[1]][
        -length(interest_cell_type_branch_data_for_GRN_infer[[1]])
      ], nrow
    )) / ncores), ncores = ncores
  )
})); gc()
message(
  "[5.3] ", nrow(interest_cell_type_pGRN[[1]][["pred_summary"]]), 
  " pairs remaining, ", print_run_stats(monitor)
)
# [5.3] 532510 pairs remaining, running: 0 hours 2 mins 58 secs, peak RAM: 0 GB 627 MB

qs2::qs_save(interest_cell_type_pGRN, file = "./5 Infer GRN/interest_cell_type_pGRN.qs2")




##### 5.4 Filtering GRN #####
setwd(wd)
if (!exists("interest_cell_type_pGRN", inherits = FALSE)) 
  interest_cell_type_pGRN = qs2::qs_read(
    "./5 Infer GRN/interest_cell_type_pGRN.qs2"
  ); gc()
monitor = suppressMessages(peakRAM::peakRAM({
  interest_cell_type_pGRN = filter_GRN(
    interest_cell_type_pGRN = interest_cell_type_pGRN
  )
})); gc()
message(
  "[5.4] ", nrow(interest_cell_type_pGRN[[1]][["pred_summary_loose"]]), 
  " loose pairs, ", nrow(interest_cell_type_pGRN[[1]][["pred_summary_strict"]]), 
  " strict pairs, ", print_run_stats(monitor)
)
# [5.4] 521878 loose pairs, 521878 strict pairs, running: 0 hours 0 mins 2 secs, peak RAM: 0 GB 456 MB

qs2::qs_save(interest_cell_type_pGRN, file = "./5 Infer GRN/interest_cell_type_pGRN.qs2")
