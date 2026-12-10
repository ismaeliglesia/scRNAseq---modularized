# Single-cell RNA-seq toolkit (Seurat + hashtags + TCR)

[![test](https://github.com/ismaeliglesia/scRNAseq---modularized/actions/workflows/test.yml/badge.svg)](https://github.com/ismaeliglesia/scRNAseq---modularized/actions/workflows/test.yml)

A modular R toolkit for 10x Genomics single-cell experiments that combine **gene expression,
cell hashing (HTO) and TCR sequencing**, from the `cellranger aggr` output to a QC'd, normalised and
clustered Seurat object with per-cell clinical metadata and clonotype sizes.

Each step is one function in `modules.R`, so the steps can be reused, reordered or swapped in other
projects. `main.R` chains them together, with all settings in a single `config` list.

```
cellranger aggr output ──► load_RNA_data ──► qc_filtering ──► normalize_SCT ──► create_UMAP ──► findclusters_resolutions
   GEX + HTO + TCR           demultiplex       mito / genes     SCTransform v2     elbow-chosen      multi-resolution
   + metadata.xlsx           doublets, TCR      QC plots        cell-cycle regr.   PCs, UMAP, kNN    clustering + UMAPs
                             clones, metadata                   gene masking
```

## What each step does

| Function | Step | Key choices |
|---|---|---|
| `load_RNA_data()` | Reads the 10x `.h5`. If hashtags are present: CLR normalisation, `HTODemux`, keeps singlets. Assigns each cell to its library from the barcode suffix (`aggregation.csv`), adds TCR clonotypes (`scRepertoire`, `CTstrict`) and copies clinical metadata (e.g. `patient_code`) onto each cell. | Works with or without hashtags/TCR; stops with an explicit message if no cell matches the metadata file. |
| `qc_filtering()` | Mitochondrial %, min/max genes per cell; violin plots before and after, overall and per patient. | Mito pattern is a parameter (`^MT-` human, `^mt-` mouse). |
| `normalize_SCT()` | SCTransform v2; optional cell-cycle scoring and regression of S/G2M scores; removes TCR V(D)J and sex-linked genes from the variable genes; PCA. | Masking stops clonotype- and donor-sex-driven clusters, which would otherwise dominate in T-cell data. |
| `create_UMAP()` | Picks the number of PCs at the elbow of the PCA variance curve (or a fixed number), then UMAP and the kNN/SNN graph. | Elbow = PC farthest from the line joining the first and last PCs. |
| `findclusters_resolutions()` | Clusters at several resolutions and saves one labelled UMAP per resolution. | Compare resolutions before choosing one. |
| `make_heatmap()` | ComplexHeatmap of the top markers (ranked by \|pct.1 − pct.2\|), split by a condition, with metadata annotation bars. | Highlights selected genes in bold. |

## Installation

```r
install.packages(c("Seurat", "dplyr", "readxl", "ggplot2", "patchwork", "RColorBrewer", "hdf5r", "ggrastr"))
install.packages("BiocManager"); BiocManager::install(c("ComplexHeatmap", "glmGamPoi"))
remotes::install_github("ncborcherding/scRepertoire")  # only for TCR data
```

Tested with R 4.3 and Seurat 5.0.

## Usage

1. Lay out your project like this:

```
project_folder/
├── count/
│   ├── filtered_feature_bc_matrix.h5   # cellranger aggr (GEX + Antibody Capture)
│   └── aggregation.csv                 # column sample_id, one row per library
├── vdj/
│   └── filtered_contig_annotations.csv # optional, TCR
└── metadata.xlsx                       # sample_id, hash, patient_code, ...
```

`metadata.xlsx` has one row per library × hashtag. With `hash_prefix = "Sample"`, a row with
`sample_id = libA, hash = 1` matches the cells of library `libA` that `HTODemux` assigned to the
hashtag `Sample1`. Without hashtags, rows match on `sample_id` alone.

2. Edit the `config` list at the top of `main.R` (paths, QC thresholds, resolutions, which
   metadata columns to copy), then run:

```bash
Rscript main.R /path/to/project_folder
# or keep main.R untouched and put your changes in a small file:
Rscript main.R /path/to/project_folder my_overrides.R   # e.g. config$min_genes <- 300
```

The functions can also be used on their own after `source("utils.R"); source("modules.R")`.

## Outputs

```
project_folder/output/
├── <project_name>_final.rds   # Seurat object: SCT assay, PCA, UMAP, clusters, metadata, clonotypes
├── sessionInfo.txt            # package versions used for the run
└── plots/                     # QC violins (before/after, per patient) and one UMAP per resolution
```

## Testing

`tests/run_test.sh` builds a small synthetic 10x project (2 libraries × 2 hashtags with doublets,
3 cell types, mitochondrial, cell-cycle, TCR and sex genes) and runs the whole pipeline on it. It
then checks that doublets are removed, that every cell gets its patient, that TCR/sex genes are
masked and that clusters are produced. It runs on every push via GitHub Actions.

```bash
bash tests/run_test.sh
```

## Related work

A Python counterpart, which benchmarks batch integration (Harmony, scVI, scANVI) and label
transfer with `scib-metrics`, is in
[sc-integration-benchmark](https://github.com/ismaeliglesia/sc-integration-benchmark).
