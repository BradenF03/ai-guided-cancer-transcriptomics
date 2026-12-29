
# ============================================================
# PROJECT: Cancer Cell Line Transcriptomics
# DATASET: GSE114332
# SCRIPT 01: Data Acquisition and Inspection
# PURPOSE: Retrieve and inspect publicly available RNA-seq data
# ============================================================


# 1. Load required packages ----------------------------------

library(GEOquery)


# 2. Create project directories ------------------------------

folders <- c(
  "data/raw",
  "data/processed",
  "scripts",
  "figures",
  "results",
  "report"
)

for (folder in folders) {
  dir.create(
    folder,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# 3. Download the GEO dataset --------------------------------

file_path <- paste0(
  "data/raw/GSE114332/",
  "GSE114332_all_cell_lines_ordered.csv.gz"
)

# Only download if the file does not already exist

if (!file.exists(file_path)) {
  getGEOSuppFiles(
    "GSE114332",
    baseDir = "data/raw",
    makeDirectory = TRUE
  )
}


# 4. Import expression data ----------------------------------

expression_data <- read.csv(
  gzfile(file_path),
  header = TRUE,
  check.names = FALSE
)


# 5. Inspect the dataset -------------------------------------

dim(expression_data)
head(expression_data)
colnames(expression_data)
str(expression_data)
