##############################################################
#                                                            #
#   scRNA-seq Data Preparation and Ground Truth Filtering    #
#                                                            #
##############################################################

# Root working directory for ground truth data
work_dir = "/mnt/i/scDARI_Paper/2-scRNA-seq_data"
setwd(work_dir)


##### 1. Data Download #####
# Create directory to store raw downloaded data
dir.create("raw_data", showWarnings = TRUE)

# Download BEELINE scRNA-seq data archive from Zenodo in binary mode
raw_data_dest = file.path(work_dir, "raw_data/BEELINE-data.zip")
options(timeout = 99999)
download.file(
  "https://zenodo.org/records/19009603/files/BEELINE-data.zip?download=1",
  raw_data_dest, 
  mode = "wb"
)

# Extract archive contents into the raw_data directory
unzip(raw_data_dest, exdir = dirname(raw_data_dest))

# Base path of extracted raw data files
base_src = file.path(work_dir, "raw_data")

# Source file paths inside the nested archive structure
src = file.path(base_src, c(
  "BEELINE-data/inputs/scRNA-Seq/hHep",
  "BEELINE-data/inputs/scRNA-Seq/hESC",
  "BEELINE-data/inputs/scRNA-Seq/mDC",
  "BEELINE-data/inputs/scRNA-Seq/mESC"
))

# Dataset names used as target directory names (flattened structure)
datasets = c(
  "hEPG",
  "hESC",
  "mDC",
  "mESC"
)

# Target file paths in working directory root
dest = file.path(work_dir, datasets)
dest
# [1] "/mnt/i/scDARI_Paper/2-scRNA-seq_data/hEPG" "/mnt/i/scDARI_Paper/2-scRNA-seq_data/hESC"
# [3] "/mnt/i/scDARI_Paper/2-scRNA-seq_data/mDC"  "/mnt/i/scDARI_Paper/2-scRNA-seq_data/mESC"

# Move dataset folders from nested archive structure to working directory root
file.rename(src, dest)

# Load package for fast CSV reading and writing
library(data.table)


##### 2. Special Preprocessing for mESC Dataset #####
# The mESC dataset uses mixed-case gene symbols, while the TF reference list
# and ground truth networks use uppercase symbols. This mismatch would cause
# zero overlapping TFs. We convert all mESC gene names to uppercase to match.

# Load mESC expression matrix (genes as rows, cells as columns)
mESC_exp = data.frame(fread("mESC/ExpressionData.csv"), row.names = 1)
dim(mESC_exp); mESC_exp[1:3, 1:3]
# [1] 18385   421
#               RamDA_mESC_00h_A04 RamDA_mESC_00h_A05 RamDA_mESC_00h_A06
# 0610009B22Rik          0.7193904          0.7267420         0.75042572
# 0610009E02Rik          0.0000000          0.0000000         0.07819611
# 0610009L18Rik          0.0000000          0.1108533         0.00000000

# Load mESC gene ordering / variance statistics file
mESC_go = data.frame(fread("mESC/GeneOrdering.csv"), row.names = 1)
dim(mESC_go); head(mESC_go, n = 3)
# [1] 18385     2
#           VGAMpValue Variance
# Sparc  1.699765e-270 3.597728
# Col4a2 2.149207e-260 3.808155
# Col4a1 1.101461e-257 4.991122

# Verify gene identity between expression matrix and gene ordering file
# (sanity check: both files should contain the same set of genes)
table(sort(rownames(mESC_exp)) == sort(rownames(mESC_go)))
#  TRUE 
# 18385 

mESC_genes = sort(rownames(mESC_exp))

# Load mouse TF reference list and mESC ground truth network
mouse_TFs = unique(fread("../1-ground_truth/mouse-tfs.csv", select = "TF")[[1]])
length(mouse_TFs); head(mouse_TFs)
# [1] 1479
# [1] "AATF"  "ABL1"  "ABT1"  "ABTB1" "ADNP"  "AEBP1"

mESC_ground_truth = as.data.frame(fread("../1-ground_truth/mESC-ChIP-seq-network.csv"))
dim(mESC_ground_truth); head(mESC_ground_truth, n = 3)
# [1] 580141      2
#   Gene1    Gene2
# 1  ADNP MIS18BP1
# 2  ADNP     EXD1
# 3  ADNP     CHP1

length(unique(mESC_ground_truth$Gene1)) # TF count in mESC ground truth network
# [1] 156

# Check that all TFs of the mESC ground truth network are included in the mouse TF reference list
table(unique(mESC_ground_truth$Gene1) %in% mouse_TFs) 
# TRUE 
#  156

table(mESC_genes %in% mouse_TFs) # TF count in mESC genes
# FALSE 
# 18385
# count = 0 indicates that the matching between mESC_genes and mouse_TFs failed.

# Sample and output `mESC_genes`
head(mESC_genes, n = 50) 
#  [1] "0610009B22Rik" "0610009E02Rik" "0610009L18Rik" "0610010F05Rik" "0610010K14Rik" "0610012G03Rik" "0610030E20Rik" "0610038B21Rik" "0610040B10Rik" "0610040F04Rik"
# [11] "0610043K17Rik" "1010001B22Rik" "1010001N08Rik" "1110002L01Rik" "1110003F10Rik" "1110004F10Rik" "1110008L16Rik" "1110008P14Rik" "1110012L19Rik" "1110019D14Rik"
# [21] "1110032A03Rik" "1110038B12Rik" "1110038F14Rik" "1110046J04Rik" "1110051M20Rik" "1110059E24Rik" "1110059G10Rik" "1110065P20Rik" "1190005I06Rik" "1190007I07Rik"
# [31] "1300002E11Rik" "1300017J02Rik" "1500002C15Rik" "1500004A13Rik" "1500009L16Rik" "1500011B03Rik" "1500015A07Rik" "1600002K03Rik" "1600010M07Rik" "1600012H06Rik"
# [41] "1600014C10Rik" "1600020E01Rik" "1600025M17Rik" "1600029O15Rik" "1700001D01Rik" "1700001J11Rik" "1700001L05Rik" "1700001P01Rik" "1700003I16Rik" "1700006J14Rik"

mESC_genes[seq(1, 1 + 30 * 49, 30)]
#  [1] "0610009B22Rik" "1300002E11Rik" "1700015C17Rik" "1700029I15Rik" "1700067K01Rik" "1810008B01Rik" "2010110K18Rik" "2310057M21Rik" "2610028E06Rik" "2810408A11Rik"
# [11] "3300002I08Rik" "4930404N11Rik" "4930512J16Rik" "4930590J08Rik" "4933431E20Rik" "6030400A10Rik" "8430422M14Rik" "9530022L04Rik" "A2ml1"         "A930004J17Rik"
# [21] "AI838599"      "Aar2"          "Abcd4"         "Abitram"       "Acat1"         "Acp4"          "Actr3b"        "Adamts3"       "Adgrl1"        "Afap1"        
# [31] "Agpat4"        "Ajuba"         "Akr1c13"       "Alg1"          "Alyref"        "Anapc11"       "Ankra2"        "Ankrd9"        "Aopep"         "Apaf1"        
# [41] "Apod"          "Arf2"          "Arhgap32"      "Arhgef38"      "Arl4c"         "Arntl"         "Asb1"          "Aste1"         "Atg4a"         "Atp2a3"       

# Check whether each gene symbol in the mESC dataset contains lowercase letters
table(grepl("[a-z]", mESC_genes))
# FALSE  TRUE 
#   108 18277 
# Most gene symbols contain lowercase letters

# Check `mouse_TFs`
head(mouse_TFs, n = 10) 
# [1] "AATF"  "ABL1"  "ABT1"  "ABTB1" "ADNP"  "AEBP1" "AEBP2" "AES"   "AFF4"  "AGAP3"

# Check whether each gene symbol in mouse_TFs contains lowercase letters
table(grepl("[a-z]", mouse_TFs)) 
# FALSE 
#  1479 
# None contain lowercase letters

# Convert mESC gene names from mixed case to uppercase
head(rownames(mESC_exp)) # [1] "0610009B22Rik" "0610009E02Rik" "0610009L18Rik" "0610010F05Rik" "0610010K14Rik" "0610012G03Rik"
rownames(mESC_exp) = toupper(rownames(mESC_exp))
head(rownames(mESC_exp)) # [1] "0610009B22RIK" "0610009E02RIK" "0610009L18RIK" "0610010F05RIK" "0610010K14RIK" "0610012G03RIK"

head(rownames(mESC_go)) # [1] "Sparc"    "Col4a2"   "Col4a1"   "Lamb1"    "Serpinh1" "Lamc1"   
rownames(mESC_go) = toupper(rownames(mESC_go))
head(rownames(mESC_go)) # [1] "SPARC"    "COL4A2"   "COL4A1"   "LAMB1"    "SERPINH1" "LAMC1"   

# Backup original files with "_original" suffix
file.copy(
  c("mESC/ExpressionData.csv", "mESC/GeneOrdering.csv"),
  sub("\\.csv$", "_original.csv", c("mESC/ExpressionData.csv", "mESC/GeneOrdering.csv")),
  overwrite = FALSE
)

# Overwrite with processed data (preserves original file format structure)
fwrite(setnames(data.table(rownames(mESC_exp), mESC_exp), 1, ""), "mESC/ExpressionData.csv")
fwrite(data.table(rownames(mESC_go), mESC_go), "mESC/GeneOrdering.csv")


##### 3. Filter Unannotated / Non-coding Genes #####
# Remove poorly characterized genes (predicted genes, lncRNAs, miRNAs,
# pseudogenes, etc.) from expression data, gene ordering files, and
# ground truth networks to improve benchmark quality.

for (data in datasets) {
  # For test.
  # data = "hEPG"
  # data = "hESC"
  # data = "mDC"
  # data = "mESC"
  
  message("Dataset: ", data)
  
  # Define file paths for current dataset
  exp_file = file.path(work_dir, data, "ExpressionData.csv")
  go_file = file.path(work_dir, data, "GeneOrdering.csv")
  gt_file = file.path(work_dir, "..", "1-ground_truth", paste0(data, "-ChIP-seq-network.csv"))
  
  # Load expression matrix, gene ordering data, and ground truth network
  exp = data.frame(fread(exp_file), row.names = 1)
  go = data.frame(fread(go_file), row.names = 1)
  gt = fread(gt_file)
  
  # Collect all unique genes present across all three data sources
  genes = sort(unique(c(rownames(exp), rownames(go), unlist(gt[, .(Gene1, Gene2)]))))
  
  # Identify non-standard genes to remove based on naming patterns
  if (!startsWith(data, "m")) {
    # Human gene filters:
    # LOC/LINC: predicted genes and long intergenic non-coding RNAs
    # RP\d+-: BAC clone-based gene names (mostly lncRNA)
    # MT-: mitochondrial genes
    # SNORD/SNORA: small nucleolar RNAs
    # MIR: microRNA genes
    # -AS\d*$: antisense RNAs
    # AC\d+\./AL\d+\.: GenBank clone-based temporary symbols (uncharacterized)
    genes_standard = genes[grepl("^(LOC|LINC|RP\\d+-|MT-|SNORD|SNORA|MIR|AC\\d+\\.|AL\\d+\\.)|-AS\\d*$", genes)]
  } else {
    # Mouse gene filters (all human patterns + mouse-specific ones):
    # ^GM: mouse-specific Gene Model predicted genes
    # RIK$: RIKEN cDNA clone-based gene names
    genes_standard = genes[grepl("^(LOC|LINC|RP\\d+-|MT-|SNORD|SNORA|MIR|GM)|(-AS\\d*|RIK)$", genes)]
  }
  
  # Filter out non-standard genes from all three data objects
  exp_standard = exp[!(rownames(exp) %in% genes_standard), ]
  go_standard = go[!(rownames(go) %in% genes_standard), ]
  gt_standard = gt[!(gt$Gene1 %in% genes_standard) & !(gt$Gene2 %in% genes_standard), ]

  # Backup original files (skipped automatically if backups already exist)
  file.copy(c(exp_file, go_file, gt_file), sub("\\.csv$", "_original.csv", c(exp_file, go_file, gt_file)))
  
  # Save filtered files (original format preserved, fast write)
  fwrite(setnames(data.table(rownames(exp_standard), exp_standard), 1, ""), exp_file)
  fwrite(setnames(data.table(rownames(go_standard), go_standard), 1, ""), go_file)
  fwrite(gt_standard, gt_file)
}

