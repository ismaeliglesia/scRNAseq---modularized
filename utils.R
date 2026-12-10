# utils.R — helpers used by modules.R

pb_save <- function(plot, name, width.numb, height.numb, filepath.name) {
  dir.create(filepath.name, showWarnings = FALSE, recursive = TRUE)
  plot.filename <- file.path(filepath.name, paste0(name, ".png"))
  ggsave(plot = plot, filename = plot.filename, width = width.numb, height = height.numb)
}

# Violin plots of the three QC metrics, overall (ident.1) and per group (ident.2).
# ident.2 is skipped if that column is not in the metadata.
plot_QC <- function(obj, mito_percent_qc = 10, min_genes_qc = 500, max_genes_qc = 8000,
                    title = "QC", ident.1 = "orig.ident", ident.2 = NULL, filepath = "./plots") {

  qc_panel <- function(obj, ident) {
    obj <- SetIdent(obj, value = ident)
    v1 <- VlnPlot(obj, features = "percent.mt", pt.size = 0, log = FALSE, raster = TRUE) +
      geom_hline(yintercept = mito_percent_qc)
    v2 <- VlnPlot(obj, features = "nFeature_RNA", pt.size = 0, log = TRUE, raster = TRUE) +
      geom_hline(yintercept = min_genes_qc) + geom_hline(yintercept = max_genes_qc)
    v3 <- VlnPlot(obj, features = "nCount_RNA", pt.size = 0, log = TRUE, raster = TRUE)
    (v1 / v2 / v3) +
      plot_annotation(title = title) & theme(plot.title = element_text(size = 18, face = "bold")) & NoLegend()
  }

  plots <- list(combined = qc_panel(obj, ident.1))
  pb_save(plots$combined, paste0("QCplot_", ident.1, "_", title), 3, 10, filepath)

  if (!is.null(ident.2) && ident.2 %in% colnames(obj@meta.data)) {
    plots$per_sample <- qc_panel(obj, ident.2)
    pb_save(plots$per_sample, paste0("QCplot_", ident.2, "_", title), 10, 10, filepath)
  }
  invisible(plots)
}

# Remove TCR V/J/C genes, sex-linked genes and any user-supplied genes from the
# variable features of `assay_name`, so they do not drive PCA/clustering.
# Returns the modified Seurat object (no global variables are created).
mask_var_genes <- function(seurat_obj, assay_name, add.mask = NULL,
                           sex_genes = c("XIST", "SRY", "RPS4Y1", "RPS4Y2"),
                           tcr_pattern = "^TR[AB][VJC]") {
  var.gene.names <- VariableFeatures(seurat_obj, assay = assay_name)
  all_genes <- rownames(seurat_obj[[assay_name]])

  rm_genes <- unique(c(grep(tcr_pattern, all_genes, value = TRUE),
                       intersect(sex_genes, all_genes),
                       add.mask))

  kept <- setdiff(var.gene.names, rm_genes)
  message("Masked ", length(var.gene.names) - length(kept), " variable genes; ",
          length(kept), " remain.")
  VariableFeatures(seurat_obj, assay = assay_name) <- kept
  seurat_obj
}

# Elbow of the PCA standard deviations: the point farthest from the line joining
# the first and last PCs.
find_elbow <- function(stdev) {
  n <- length(stdev)
  line_start <- c(1, stdev[1])
  line_end <- c(n, stdev[n])
  point_line_dist <- function(x, y, start, end) {
    num <- abs((end[2] - start[2]) * x - (end[1] - start[1]) * y + end[1] * start[2] - end[2] * start[1])
    den <- sqrt((end[2] - start[2])^2 + (end[1] - start[1])^2)
    num / den
  }
  distances <- vapply(seq_len(n), function(i) point_line_dist(i, stdev[i], line_start, line_end), numeric(1))
  which.max(distances)
}
