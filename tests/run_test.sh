#!/usr/bin/env bash
# End-to-end test on synthetic data: bash tests/run_test.sh
set -euo pipefail
here="$(cd "$(dirname "$0")/.." && pwd)"
tmp="$(mktemp -d)"
Rscript "$here/tests/make_test_data.R" "$tmp"
Rscript "$here/main.R" "$tmp" "$here/tests/test_overrides.R"
Rscript -e '
  suppressPackageStartupMessages(library(Seurat))
  o <- readRDS(file.path(commandArgs(TRUE)[1], "output", "scexp_2025_final.rds"))
  stopifnot(ncol(o) > 900,
            all(c("patient_code", "S.Score", "G2M.Score", "clusters_0.3", "id_prov") %in% colnames(o@meta.data)),
            !anyNA(o$patient_code),
            "umap_ccSCT" %in% Reductions(o),
            !any(grepl("^TR[AB][VJC]|^XIST$", VariableFeatures(o, assay = "ccSCT"))))
  print(table(o$patient_code)); print(table(o$clusters_0.3))
  cat("All checks passed\n")' "$tmp"
