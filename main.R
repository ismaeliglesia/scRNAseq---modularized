# main.R — run the full pipeline. Edit the `config` list below, then:
#   Rscript main.R                                  (uses the config below)
#   Rscript main.R /path/to/project                 (overrides project_dir)
#   Rscript main.R /path/to/project overrides.R     (overrides.R edits `config`, e.g. config$npcs <- 30)

# --- Configuration -------------------------------------------------------------
config <- list(
  project_dir  = ".",            # folder with count/, vdj/ and metadata.xlsx
  project_name = "scexp_2025",   # used for output file names
  output_dir   = "output",

  # Inputs (set to NULL to skip)
  h5_path       = "count/filtered_feature_bc_matrix.h5",
  aggr_csv      = "count/aggregation.csv",
  metadata_xlsx = "metadata.xlsx",
  contigs_csv   = "vdj/filtered_contig_annotations.csv",   # TCR; needs scRepertoire

  # Metadata matching
  sample_column    = "sample_id",
  hash_column      = "hash",
  hash_prefix      = "Sample",
  metadata_columns = c("patient_code"),

  # QC
  filter_singlets = TRUE,
  mito_pct_max    = 10,
  min_genes       = 500,
  max_genes       = 8000,
  mito_pattern    = "^MT-",

  # Normalisation / dimensionality reduction
  assay_name       = "ccSCT",
  cell_cycle_score = TRUE,
  cell_cycle_regress = TRUE,
  genes_to_mask    = NULL,
  npcs             = 50,
  automatic_npc    = TRUE,
  umap_min_dist    = 0.01,
  k_param          = 30,

  # Clustering
  resolutions = c(0.4, 0.8, 1.2),
  n_iter      = 10
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) config$project_dir <- args[1]
if (length(args) >= 2) source(args[2], local = TRUE)

# --- Setup -----------------------------------------------------------------------
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(readxl)
  library(RColorBrewer)
  library(ComplexHeatmap)
  library(grid)
})
if (!is.null(config$contigs_csv)) suppressPackageStartupMessages(library(scRepertoire))

# Source the toolkit from the folder this script lives in, wherever it is run from
script_dir <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))),
                       error = function(e) ".")
if (length(script_dir) == 0) script_dir <- "."
source(file.path(script_dir, "utils.R"))
source(file.path(script_dir, "modules.R"))

in_project <- function(p) if (is.null(p)) NULL else file.path(config$project_dir, p)
out_dir  <- in_project(config$output_dir)
plot_dir <- file.path(out_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(41224)

# --- 1. Load data ------------------------------------------------------------------
seurat_obj <- load_RNA_data(
  h5_path            = in_project(config$h5_path),
  filter_singlets    = config$filter_singlets,
  aggr_dir           = in_project(config$aggr_csv),
  metadata_file      = in_project(config$metadata_xlsx),
  sample_column_name = config$sample_column,
  hash_column_name   = config$hash_column,
  hash_prefix        = config$hash_prefix,
  metadata_columns   = config$metadata_columns,
  contig_list        = in_project(config$contigs_csv)
)

# --- 2. QC -----------------------------------------------------------------------
seurat_obj <- qc_filtering(
  seurat_obj,
  mito_percent_qc = config$mito_pct_max,
  min_genes_qc    = config$min_genes,
  max_genes_qc    = config$max_genes,
  mito_pattern    = config$mito_pattern,
  group_by        = config$metadata_columns[1],
  plot_dir        = plot_dir
)

# --- 3. Normalisation (+ cell cycle) and PCA ----------------------------------------
seurat_obj <- normalize_SCT(
  seurat_obj,
  genes_to_mask  = config$genes_to_mask,
  new_assay_name = config$assay_name,
  npcs           = config$npcs,
  cellcyclescore = config$cell_cycle_score,
  cellcyclenorm  = config$cell_cycle_regress
)

# --- 4. UMAP + neighbours ------------------------------------------------------------
seurat_obj <- create_UMAP(
  seurat_obj,
  automatic_npc  = config$automatic_npc,
  npcs           = config$npcs,
  min.dist       = config$umap_min_dist,
  k.param        = config$k_param,
  new_assay_name = config$assay_name
)

# --- 5. Clustering -----------------------------------------------------------------
seurat_obj <- findclusters_resolutions(
  seurat_obj,
  resolutions    = config$resolutions,
  n.iter         = config$n_iter,
  new_assay_name = config$assay_name,
  plot_dir       = plot_dir
)

# --- Save --------------------------------------------------------------------------
saveRDS(seurat_obj, file.path(out_dir, paste0(config$project_name, "_final.rds")))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done: ", ncol(seurat_obj), " cells saved to ", out_dir)
