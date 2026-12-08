#####################################################
#                                                   #
#   Generation of Demo Dataset with Ground Truth    #
#                                                   #
#####################################################


# ---- 1. Path configuration ----
work_dir     = "/mnt/i/scDARI_Paper/"
src_expr_dir = "./2-scRNA-seq_data/hESC"
dst_expr_dir = "./2-scRNA-seq_data/demo"
src_grn      = "./1-ground_truth/hESC-ChIP-seq-network.csv"
dst_grn      = "./1-ground_truth/demo-ChIP-seq-network.csv"
tf_file      = "./1-ground_truth/human-tfs.csv"

setwd(work_dir)


# ---- 2. Helper: unified I/O with first-column row names ----
# Read CSV: use first column as row names, drop first column
read_rownames = function(file) {
  df = as.data.frame(data.table::fread(file, header = TRUE))
  rownames(df) = df[[1]]
  df[, -1, drop = FALSE]
}

# Write CSV: restore row names as first column (matches input format)
write_rownames = function(df, file) {
  out = data.frame(.tmp = rownames(df), df, check.names = FALSE)
  colnames(out)[1] = ""
  data.table::fwrite(out, file = file, sep = ",", col.names = TRUE)
}


# ---- 3. Copy source data to demo directory ----
dir.create(dst_expr_dir, recursive = TRUE, showWarnings = TRUE)
file.copy(list.files(src_expr_dir, full.names = TRUE), dst_expr_dir, recursive = TRUE, overwrite = TRUE)
file.copy(src_grn, dst_grn, overwrite = TRUE)
file.remove(list.files(dst_expr_dir, pattern = "_original", full.names = TRUE))


# ---- 4. Load all input datasets ----
exp              = read_rownames(file.path(dst_expr_dir, "ExpressionData.csv"))
GeneOrdering     = read_rownames(file.path(dst_expr_dir, "GeneOrdering.csv"))
PseudoTime       = read_rownames(file.path(dst_expr_dir, "PseudoTime.csv"))
ground_truth_GRN = as.data.frame(data.table::fread(dst_grn, header = TRUE))
tf_all           = data.table::fread(tf_file, header = TRUE)[[1]]


# ---- 5. Gene filtering ----
genes = rownames(exp)
length(genes); head(genes)
# [1] 17630
# [1] "A1BG"   "A1CF"   "A2LD1"  "A2M"    "A2ML1"  "A4GALT"

# Valid TFs: overlap of TF list, expressed genes, and GRN regulators
TFs = intersect(intersect(tf_all, genes), ground_truth_GRN$Gene1)
length(TFs); head(TFs)
# [1] 109
# [1] "AR"     "ATF2"   "ATF3"   "BACH1"  "BCL11A" "BCOR"  

# Subset ranking table to expressed genes
go_common = GeneOrdering[intersect(rownames(GeneOrdering), genes), ]
dim(go_common); head(go_common, n = 3)
# [1] 17630     2
#           VGAMpValue Variance
# HAPLN1 7.194297e-313 29.41067
# CER1   2.845685e-304 31.44485
# LHX1   5.326455e-262 16.01516

# Top 500 genes + top 50 TFs by variance; merge, deduplicate, sort
TFs_keep   = sort(rownames(go_common[TFs, ][order(-go_common[TFs, ]$Variance), ])[1:50])
length(TFs_keep); head(TFs_keep)
# [1] 50
# [1] "ATF2"   "BACH1"  "BCL11A" "BCOR"   "BRCA1"  "BRD1" 

genes_keep = sort(rownames(go_common[order(-go_common$Variance), ])[1:500])
genes_keep = sort(unique(c(genes_keep, TFs_keep)))
length(genes_keep); head(genes_keep)
# [1] 541
# [1] "ABCA1" "ABI1"  "ACOX3" "ACTC1" "ACTR6" "AGL"


# ---- 6. Cell filtering ----
# Top 100 cells by expression variance
cell_var   = apply(exp, 2, var)
cells_keep = names(sort(cell_var, decreasing = TRUE))[1:100]
length(cells_keep); head(cells_keep)
# [1] 100
# [1] "H9_96h_115" "H9_72h_016" "H9_36h_051" "H9_36h_170" "H9_96h_015" "H9_36h_004"


# ---- 7. Subset all datasets ----
exp_keep = exp[genes_keep, cells_keep]
dim(exp_keep); exp_keep[1:3, 1:3]
# [1] 541 100
#       H9_96h_115 H9_72h_016 H9_36h_051
# ABCA1   3.694437   8.398471   3.662065
# ABI1    0.000000   6.197663  10.285899
# ACOX3   7.540425   8.618274   0.000000

GeneOrdering_keep = GeneOrdering[genes_keep, ]
dim(GeneOrdering_keep); head(GeneOrdering_keep, n = 3)
# [1] 541   2
#          VGAMpValue  Variance
# ABCA1  1.638943e-08 15.506374
# ABI1   6.558425e-01  9.358766
# ACOX3 1.559647e-114 10.905541

PseudoTime_keep = PseudoTime[cells_keep, , drop = FALSE]
dim(PseudoTime_keep); head(PseudoTime_keep, n = 3)
# [1] 100   1
#            PseudoTime
# H9_96h_115  0.2532786
# H9_72h_016  0.2511700
# H9_36h_051  0.2402285

ground_truth_GRN_keep = ground_truth_GRN[
  ground_truth_GRN$Gene1 %in% TFs_keep & ground_truth_GRN$Gene2 %in% genes_keep,
]
dim(ground_truth_GRN_keep); head(ground_truth_GRN_keep, n = 3)
# [1] 6085    2
#     Gene1   Gene2
# 49   ATF2    E2F6
# 84   ATF2 RPS6KB1
# 165  ATF2  CAMK2D


# ---- 8. Save processed demo data (overwrite original) ----
write_rownames(exp_keep,          file.path(dst_expr_dir, "ExpressionData.csv"))
write_rownames(GeneOrdering_keep, file.path(dst_expr_dir, "GeneOrdering.csv"))
write_rownames(PseudoTime_keep,   file.path(dst_expr_dir, "PseudoTime.csv"))
data.table::fwrite(ground_truth_GRN_keep, file = dst_grn, sep = ",", col.names = TRUE)
