########################################
#                                      #
#   Ground Truth Network Preparation   #
#                                      #
########################################

# Root working directory for ground truth data
work_dir = "/mnt/i/scDARI_Paper/1-ground_truth"
setwd(work_dir)

# Create directory to store raw downloaded data
dir.create("raw_data", showWarnings = TRUE)

# Download BEELINE network archive from Zenodo in binary mode
raw_data_dest = file.path(work_dir, "raw_data/BEELINE-Networks.zip")
options(timeout = 99999)
download.file(
  "https://zenodo.org/records/19009603/files/BEELINE-Networks.zip?download=1", 
  raw_data_dest, 
  mode = "wb"
)

# Extract archive contents into the raw_data directory
unzip(raw_data_dest, exdir = dirname(raw_data_dest))

# Base path of extracted raw data files
base_src = file.path(work_dir, "raw_data")

# Source file paths inside the nested archive structure
src = file.path(base_src, c(
  "human-tfs.csv",
  "mouse-tfs.csv",
  "Networks/human/HepG2-ChIP-seq-network.csv",
  "Networks/human/hESC-ChIP-seq-network.csv",
  "Networks/mouse/mDC-ChIP-seq-network.csv",
  "Networks/mouse/mESC-ChIP-seq-network.csv"
))

# Target file paths in working directory root (flattened structure)
dest = file.path(work_dir, c(
  "human-tfs.csv",
  "mouse-tfs.csv",
  "hEPG-ChIP-seq-network.csv",
  "hESC-ChIP-seq-network.csv",
  "mDC-ChIP-seq-network.csv",
  "mESC-ChIP-seq-network.csv"
))

# Move files from nested archive folders to working directory root
file.rename(src, dest)

# Load package for fast CSV reading and writing
library(data.table)


### Process human ChIP-seq reference networks
# List all human network files matching the naming pattern
human_net_files = list.files(pattern = "^h[A-Za-z]{3}-ChIP-seq-network\\.csv$")

# Read all networks into a named list; names are file names without extension
human_net_list = setNames(lapply(human_net_files, fread), tools::file_path_sans_ext(human_net_files))

# Load curated list of human transcription factors
human_TFs = fread("human-tfs.csv", select = "TF")[[1]]

# Filter edges: retain only rows where the regulator (Gene1) is a known TF
for (net_name in names(human_net_list)) {
  net = human_net_list[[net_name]][Gene1 %in% human_TFs]
  fwrite(net, paste0(net_name, ".csv"))
}


### Process mouse ChIP-seq reference networks
# List all mouse network files matching the naming pattern
mouse_net_files = list.files(pattern = "^m[A-Za-z]{2,3}-ChIP-seq-network\\.csv$")

# Read all networks into a named list; names are file names without extension
mouse_net_list = setNames(lapply(mouse_net_files, fread), tools::file_path_sans_ext(mouse_net_files))

# Load curated list of mouse transcription factors
mouse_TFs = fread("mouse-tfs.csv", select = "TF")[[1]]

# Filter edges: retain only rows where the regulator (Gene1) is a known TF
for (net_name in names(mouse_net_list)) {
  net = mouse_net_list[[net_name]][Gene1 %in% mouse_TFs]
  fwrite(net, paste0(net_name, ".csv"))
}
