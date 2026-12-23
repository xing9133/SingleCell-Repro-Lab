#!/usr/bin/env bash
# 仅用于公开 PBMC3k 的工程测试。不要在私有数据目录运行。
set -euo pipefail
mkdir -p data/pbmc3k results/v4
curl --fail --location --retry 2 https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz -o data/pbmc3k.tar.gz
sha256sum data/pbmc3k.tar.gz > results/v4/pbmc3k_sha256.txt
tar -xzf data/pbmc3k.tar.gz -C data/pbmc3k
cp scripts/R/Seurat_V4/samples.example.csv data/samples.csv

Rscript --vanilla scripts/R/Seurat_V4/00_Check_Environment.R
Rscript --vanilla scripts/R/Seurat_V4/01_Import.R
Rscript --vanilla scripts/R/Seurat_V4/02_QC.R
Rscript --vanilla scripts/R/Seurat_V4/03_Doublet_Detect.R
# CI 仅针对公共样例预先授权默认模型判定，正式科研脚本仍需人工确认。
sed 's/^confirm_remove <- FALSE$/confirm_remove <- TRUE/' scripts/R/Seurat_V4/04_Doublet_Filter.R > data/ci_filter.R
grep -q '^confirm_remove <- TRUE$' data/ci_filter.R
Rscript --vanilla data/ci_filter.R
Rscript --vanilla scripts/R/Seurat_V4/05_Clustering.R
Rscript --vanilla scripts/R/Seurat_V4/06_Markers.R
Rscript --vanilla tests/seurat_v4/verify_outputs.R
