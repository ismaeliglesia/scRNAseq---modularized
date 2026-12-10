# modules.R — one function per analysis step. See README.md for the full pipeline.

# -----------------------------------------------------------------------------
# 1. Load 10x data (GEX, optional hashtags and TCR) and attach sample metadata
# -----------------------------------------------------------------------------
#' @param h5_path            filtered_feature_bc_matrix.h5 from cellranger (count or aggr)
#' @param filter_singlets    keep only HTODemux singlets (only if hashtags are present)
#' @param aggr_dir           aggregation.csv; adds `id_prov` (sample of each cell) from the barcode suffix
#' @param metadata_file      .xlsx with one row per sample (or per sample x hashtag)
#' @param sample_column_name column of the metadata file matching `id_prov`
#' @param hash_column_name   column of the metadata file with the hashtag number (hashtag data only)
#' @param hash_prefix        prefix that turns that number into the HTO name, e.g. 1 -> "Sample1"
#' @param metadata_columns   metadata columns to copy onto every cell
#' @param contig_list        filtered_contig_annotations.csv (TCR, needs scRepertoire)
load_RNA_data <- function(h5_path,
                          filter_singlets = TRUE,
                          aggr_dir = NULL,
                          metadata_file = NULL,
                          sample_column_name = "sample_id",
                          hash_column_name = "hash",
                          hash_prefix = "Sample",
                          metadata_columns = "patient_code",
                          contig_list = NULL,
                          hto_positive_quantile = 0.99) {
  RNA.data <- Read10X_h5(h5_path)
  # Read10X_h5 returns a plain matrix when the file has a single modality
  if (!is.list(RNA.data)) RNA.data <- list(`Gene Expression` = RNA.data)
  has_hto <- "Antibody Capture" %in% names(RNA.data)

  seurat_obj <- CreateSeuratObject(counts = RNA.data[["Gene Expression"]])

  if (has_hto) {
    seurat_obj[["ADT"]] <- CreateAssayObject(counts = RNA.data[["Antibody Capture"]])
    seurat_obj <- NormalizeData(seurat_obj, assay = "ADT", normalization.method = "CLR")
    seurat_obj <- HTODemux(seurat_obj, assay = "ADT", positive.quantile = hto_positive_quantile)
    message("HTODemux: ", paste(names(table(seurat_obj$ADT_classification.global)),
                                table(seurat_obj$ADT_classification.global), collapse = ", "))
    if (filter_singlets) {
      seurat_obj <- subset(seurat_obj, subset = ADT_classification.global == "Singlet")
    }
  }

  if (!is.null(aggr_dir)) {
    # cellranger aggr appends "-<n>" to each barcode, n = row of aggregation.csv
    libcodes <- as.integer(sub(".*-", "", colnames(seurat_obj)))
    samples <- read.csv(aggr_dir, stringsAsFactors = FALSE)
    if (max(libcodes) > nrow(samples)) stop("Barcode suffixes exceed the rows of ", aggr_dir)
    seurat_obj$id_prov <- samples$sample_id[libcodes]
  }

  if (!is.null(contig_list)) {
    if (!requireNamespace("scRepertoire", quietly = TRUE)) stop("TCR data needs the scRepertoire package")
    contigs <- read.csv(contig_list)
    contigs <- scRepertoire::createHTOContigList(contigs, seurat_obj, group.by = "id_prov")
    contigs <- scRepertoire::combineTCR(contigs)
    contigs <- lapply(contigs, function(df) {
      df$barcode <- sub("^[0-9]+_[A-Z]+[0-9]?_", "", df$barcode)
      df
    })
    seurat_obj <- scRepertoire::combineExpression(
      contigs, seurat_obj,
      cloneCall = "CTstrict",
      proportion = TRUE,
      cloneSize = c(Rare = 0.001, Medium = 0.01, Large = 0.1, Hyperexpanded = 1)
    )
    # "Large (0.01 < X <= 0.1)" -> "Large"; cells without a TCR -> "noTCR_data"
    clone <- sub(" \\(.*", "", as.character(seurat_obj$cloneSize))
    clone[is.na(clone)] <- "noTCR_data"
    seurat_obj$cloneSize <- factor(clone, levels = c("Hyperexpanded", "Large", "Medium", "Rare", "noTCR_data"))
  }

  if (!is.null(metadata_file)) {
    if (!"id_prov" %in% colnames(seurat_obj@meta.data)) {
      stop("metadata_file needs aggr_dir, which assigns each cell to a sample (id_prov).")
    }
    metadata <- readxl::read_xlsx(metadata_file)
    needed <- c(sample_column_name, metadata_columns, if (has_hto) hash_column_name)
    missing_cols <- setdiff(needed, colnames(metadata))
    if (length(missing_cols) > 0) {
      stop("Column(s) not in metadata file: ", paste(missing_cols, collapse = ", "))
    }

    if (has_hto) {
      meta_key <- paste0(metadata[[sample_column_name]], "_", hash_prefix, metadata[[hash_column_name]])
      cell_key <- paste0(seurat_obj$id_prov, "_", seurat_obj$hash.ID)
    } else {
      meta_key <- as.character(metadata[[sample_column_name]])
      cell_key <- seurat_obj$id_prov
    }
    seurat_obj$sample_id_full_prov <- cell_key

    idx <- match(cell_key, meta_key)
    if (all(is.na(idx))) {
      stop("No cell matched the metadata file. Example cell key: '", cell_key[1],
           "'; example metadata key: '", meta_key[1], "'.")
    }
    if (anyNA(idx)) warning(sum(is.na(idx)), " cells have no matching row in the metadata file")
    for (col in metadata_columns) seurat_obj[[col]] <- metadata[[col]][idx]
  }
  seurat_obj
}

# -----------------------------------------------------------------------------
# 2. QC filtering (mitochondrial %, genes per cell), with before/after plots
# -----------------------------------------------------------------------------
qc_filtering <- function(seurat_obj,
                         mito_percent_qc = 10,
                         min_genes_qc = 500,
                         max_genes_qc = 8000,
                         mito_pattern = "^MT-",       # "^mt-" for mouse
                         group_by = "patient_code",   # per-group QC plot; skipped if absent
                         plot_dir = "./plots") {
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = mito_pattern)
  n_before <- ncol(seurat_obj)
  plot_QC(seurat_obj, mito_percent_qc, min_genes_qc, max_genes_qc, "Unfiltered", "orig.ident", group_by, plot_dir)
  seurat_obj <- subset(seurat_obj, subset = percent.mt < mito_percent_qc &
                         nFeature_RNA > min_genes_qc & nFeature_RNA < max_genes_qc)
  plot_QC(seurat_obj, mito_percent_qc, min_genes_qc, max_genes_qc, "Filtered", "orig.ident", group_by, plot_dir)
  message("QC kept ", ncol(seurat_obj), " of ", n_before, " cells")
  seurat_obj
}

# -----------------------------------------------------------------------------
# 3. SCTransform v2, optional cell-cycle scoring / regression, masking, PCA
# -----------------------------------------------------------------------------
normalize_SCT <- function(seurat_obj,
                          genes_to_mask = NULL,
                          new_assay_name = "SCT",
                          npcs = 50,
                          cellcyclescore = FALSE,
                          cellcyclenorm = FALSE) {
  if (cellcyclenorm && !cellcyclescore) {
    message("cellcyclenorm = TRUE needs cell-cycle scores: scoring them first.")
    cellcyclescore <- TRUE
  }

  if (cellcyclescore) {
    cc <- Seurat::cc.genes.updated.2019
    seurat_obj <- SCTransform(seurat_obj, vst.flavor = "v2", assay = "RNA",
                              new.assay.name = "SCT_ccscore", conserve.memory = TRUE, verbose = FALSE)
    seurat_obj <- CellCycleScoring(seurat_obj, s.features = cc$s.genes, g2m.features = cc$g2m.genes,
                                   assay = "SCT_ccscore", set.ident = FALSE)
    DefaultAssay(seurat_obj) <- "RNA"
    seurat_obj[["SCT_ccscore"]] <- NULL  # only the scores are needed
  }

  vars_to_regress <- if (cellcyclenorm) c("S.Score", "G2M.Score") else NULL
  seurat_obj <- SCTransform(seurat_obj, vst.flavor = "v2", assay = "RNA", new.assay.name = new_assay_name,
                            vars.to.regress = vars_to_regress, conserve.memory = TRUE, verbose = FALSE)

  seurat_obj <- mask_var_genes(seurat_obj, assay_name = new_assay_name, add.mask = genes_to_mask)
  seurat_obj <- RunPCA(seurat_obj, assay = new_assay_name, npcs = npcs, verbose = FALSE,
                       reduction.name = paste0("pca_", new_assay_name),
                       features = VariableFeatures(seurat_obj, assay = new_assay_name))
  seurat_obj
}

# -----------------------------------------------------------------------------
# 4. UMAP + kNN graph, with the number of PCs chosen by the elbow or by hand
# -----------------------------------------------------------------------------
create_UMAP <- function(seurat_obj,
                        automatic_npc = TRUE,
                        npcs = NULL,
                        min.dist = 0.1,
                        k.param = 30,
                        new_assay_name = "SCT",
                        seed = 41224) {
  pca_name <- paste0("pca_", new_assay_name)
  if (automatic_npc) {
    elbow_point <- find_elbow(seurat_obj[[pca_name]]@stdev)
    dims_to_use <- seq_len(elbow_point)
    message("PCs used (elbow method): ", elbow_point)
  } else {
    if (is.null(npcs)) stop("Set npcs when automatic_npc = FALSE.")
    dims_to_use <- seq_len(npcs)
    message("PCs used (manual): ", npcs)
  }
  seurat_obj <- RunUMAP(seurat_obj, dims = dims_to_use, reduction = pca_name, min.dist = min.dist,
                        spread = 3, seed.use = seed, reduction.name = paste0("umap_", new_assay_name),
                        verbose = FALSE)
  seurat_obj <- FindNeighbors(seurat_obj, dims = dims_to_use, reduction = pca_name, k.param = k.param,
                              graph.name = paste0(new_assay_name, c("_nn", "_snn")), verbose = FALSE)
  seurat_obj
}

# -----------------------------------------------------------------------------
# 5. Leiden clustering at several resolutions, one UMAP per resolution
# -----------------------------------------------------------------------------
findclusters_resolutions <- function(seurat_obj,
                                     resolutions = c(0.2, 0.8, 1.0, 1.6),
                                     n.iter = 20,
                                     algorithm = 3,   # 3 = SLM, 1 = Louvain, 4 = Leiden
                                     save_plot = TRUE,
                                     new_assay_name = "SCT",
                                     plot_dir = "./plots") {
  for (res in resolutions) {
    cl_name <- paste0("clusters_", res)
    seurat_obj <- FindClusters(seurat_obj, graph.name = paste0(new_assay_name, "_snn"), resolution = res,
                               cluster.name = cl_name, algorithm = algorithm, n.start = 50,
                               n.iter = n.iter, verbose = FALSE)
    message("Resolution ", res, ": ", length(unique(seurat_obj[[cl_name, drop = TRUE]])), " clusters")
    if (save_plot) {
      dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
      p <- DimPlot(seurat_obj, group.by = cl_name, reduction = paste0("umap_", new_assay_name),
                   label = TRUE, shuffle = TRUE, raster = TRUE, repel = TRUE, label.box = TRUE) +
        NoLegend() + ggtitle(paste("UMAP - Resolution", res)) + theme_minimal() +
        theme(plot.title = element_text(size = 16, face = "bold"))
      ggsave(filename = file.path(plot_dir, paste0("UMAP_res", res, ".png")), plot = p, width = 7, height = 6)
    }
  }
  seurat_obj
}

# -----------------------------------------------------------------------------
# 6. Heatmap of top marker genes, split by a metadata column
# -----------------------------------------------------------------------------
#' @param markers_df output of FindMarkers() (genes as row names, pct.1 / pct.2 columns);
#'                   genes are ranked by |pct.1 - pct.2|
make_heatmap <- function(seurat_obj,
                         markers_df,
                         split_factor = "group",   # top-level split of the columns, e.g. response
                         annotation_cols = NULL,   # extra annotation bars
                         assay = "SCT",
                         slot = "data",
                         top_n = 100,
                         exclude_genes = NULL,
                         highlight_genes = NULL,
                         annotation_palettes = list(),
                         output_file = NULL) {
  group <- seurat_obj[[split_factor, drop = TRUE]]

  top_genes <- markers_df %>%
    mutate(diff = abs(pct.1 - pct.2), gene = rownames(markers_df)) %>%
    filter(!(gene %in% exclude_genes)) %>%
    arrange(desc(diff)) %>%
    slice_head(n = top_n) %>%
    pull(gene) %>%
    unique()

  expr_matrix <- GetAssayData(seurat_obj, assay = assay, slot = slot)[top_genes, , drop = FALSE]
  expr_matrix <- t(scale(t(as.matrix(expr_matrix))))

  all_genes <- rownames(expr_matrix)
  if (is.null(highlight_genes)) highlight_genes <- character(0)
  row_font_gp <- gpar(
    fontface = ifelse(all_genes %in% highlight_genes, "bold", "plain"),
    col = ifelse(all_genes %in% highlight_genes, "black", "grey60"),
    fontsize = 6
  )

  if (!is.null(annotation_cols) && length(annotation_cols) > 0) {
    annotation_data <- seurat_obj@meta.data[, annotation_cols, drop = FALSE]
    annotation_data[] <- lapply(annotation_data, function(x) if (!is.factor(x)) factor(x) else x)
    auto_pals <- lapply(annotation_data, function(x) {
      lvls <- levels(x)
      base_pal <- brewer.pal(max(3, min(length(lvls), brewer.pal.info["Dark2", "maxcolors"])), "Dark2")
      setNames(colorRampPalette(base_pal)(length(lvls)), lvls)
    })
    top_anno <- HeatmapAnnotation(
      df = annotation_data,
      col = modifyList(auto_pals, annotation_palettes),
      gap = unit(1, "mm"),
      simple_anno_size = unit(2, "mm"),
      annotation_name_gp = gpar(fontsize = 6)
    )
    order_vars <- unique(c(split_factor, annotation_cols))
    column_order <- do.call(order, seurat_obj@meta.data[, order_vars, drop = FALSE])
  } else {
    top_anno <- NULL
    column_order <- order(group)
  }

  ht <- Heatmap(
    matrix = expr_matrix,
    name = "Expression",
    column_split = factor(group),
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    column_order = column_order,
    column_title_rot = 0,
    show_column_names = FALSE,
    show_column_dend = FALSE,
    show_row_names = TRUE,
    show_row_dend = FALSE,
    cluster_column_slices = TRUE,
    column_title_gp = gpar(fontsize = 7),
    column_gap = unit(0.5, "mm"),
    row_names_gp = row_font_gp,
    top_annotation = top_anno,
    use_raster = FALSE
  )

  if (!is.null(output_file)) {
    png(filename = output_file, width = 2000, height = 1400, res = 200)
    draw(ht)
    dev.off()
  } else {
    draw(ht)
  }
  invisible(ht)
}
