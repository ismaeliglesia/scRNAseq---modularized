# Build a small synthetic 10x project to test the pipeline end to end:
#   count/filtered_feature_bc_matrix.h5  (Gene Expression + Antibody Capture hashtags)
#   count/aggregation.csv                (2 libraries)
#   metadata.xlsx                        (one row per library x hashtag)
#
# Usage: Rscript tests/make_test_data.R <output_dir>

suppressPackageStartupMessages({
  library(Matrix)
  library(hdf5r)
  library(writexl)
})

out <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(out)) out <- "test_project"
dir.create(file.path(out, "count"), recursive = TRUE, showWarnings = FALSE)
set.seed(1)

# ---- genes: background + markers + genes the pipeline treats specially ------------
cc <- Seurat::cc.genes.updated.2019
special <- c(paste0("MT-", c("CO1", "CO2", "ND1", "ND4", "ATP6")), cc$s.genes, cc$g2m.genes,
             "XIST", "RPS4Y1", "TRAV1-1", "TRBV2", "TRBC1")
genes <- unique(c(special, sprintf("GENE%04d", 1:1800)))
n_genes <- length(genes)

n_types <- 3
base <- rlnorm(n_genes, -1, 1)
type_means <- matrix(base, n_types, n_genes, byrow = TRUE)
for (t in 1:n_types) {
  idx <- sample(grep("^GENE", genes), 60)
  type_means[t, idx] <- type_means[t, idx] * runif(60, 5, 12)
}
type_means[, startsWith(genes, "MT-")] <- type_means[, startsWith(genes, "MT-")] * 20

# ---- cells: 2 libraries x 2 hashtags, plus some doublets --------------------------
libs <- c("libA", "libB")
n_per_lib <- 600
gex <- list(); hto <- list(); barcodes <- c()
for (l in seq_along(libs)) {
  type <- sample(1:n_types, n_per_lib, replace = TRUE)
  size <- rlnorm(n_per_lib, log(6000), 0.3)
  mu <- type_means[type, ] / rowSums(type_means[type, ]) * size
  counts <- matrix(rpois(length(mu), rgamma(length(mu), shape = 5, rate = 5 / mu)), n_per_lib)
  gex[[l]] <- t(counts)

  hash <- sample(1:2, n_per_lib, replace = TRUE)
  doublet <- runif(n_per_lib) < 0.08
  h <- matrix(rpois(2 * n_per_lib, 5), 2)
  h[cbind(hash, seq_len(n_per_lib))] <- rpois(n_per_lib, 300)
  h[, doublet] <- rpois(2 * sum(doublet), 300)
  hto[[l]] <- h
  barcodes <- c(barcodes, paste0(sprintf("AAACCTGA%08d", seq_len(n_per_lib)), "-", l))
}
mat <- rbind(do.call(cbind, gex), do.call(cbind, hto))
features <- c(genes, "Sample1", "Sample2")
types <- c(rep("Gene Expression", n_genes), rep("Antibody Capture", 2))
m <- as(Matrix(mat, sparse = TRUE), "CsparseMatrix")

# ---- write 10x HDF5 (cellranger v3 layout) -----------------------------------------
f <- H5File$new(file.path(out, "count", "filtered_feature_bc_matrix.h5"), mode = "w")
g <- f$create_group("matrix")
g[["barcodes"]] <- barcodes
g[["data"]] <- as.integer(m@x)
g[["indices"]] <- as.integer(m@i)
g[["indptr"]] <- as.integer(m@p)
g[["shape"]] <- as.integer(dim(m))
fg <- g$create_group("features")
fg[["id"]] <- features
fg[["name"]] <- features
fg[["feature_type"]] <- types
fg[["genome"]] <- rep("GRCh38", length(features))
f$close_all()

write.csv(data.frame(sample_id = libs, molecule_h5 = paste0(libs, "/molecule_info.h5")),
          file.path(out, "count", "aggregation.csv"), row.names = FALSE)
write_xlsx(data.frame(sample_id = rep(libs, each = 2), hash = rep(1:2, 2),
                      patient_code = c("P1", "P2", "P3", "P4")),
           file.path(out, "metadata.xlsx"))
message("Test project written to ", out)
