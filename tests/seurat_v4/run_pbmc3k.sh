#!/usr/bin/env bash
# 仅用于公开 PBMC3k 的工程测试。不要在私有数据目录运行。
set -euo pipefail
mkdir -p data/pbmc3k results/v4
curl --fail --location --retry 2 https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz -o data/pbmc3k.tar.gz
sha256sum data/pbmc3k.tar.gz > results/v4/pbmc3k_sha256.txt
tar -xzf data/pbmc3k.tar.gz -C data/pbmc3k
cp scripts/R/Seurat_V4/samples.example.csv data/samples.csv

# CI 对公开样例预先授权去除预测 doublet；正式脚本仍默认人工确认。
sed 's/^confirm_remove <- FALSE$/confirm_remove <- TRUE/' scripts/R/Seurat_V4/Seurat_V4_Basic_Workflow.R > data/ci_workflow.R
grep -q '^confirm_remove <- TRUE$' data/ci_workflow.R
Rscript --vanilla data/ci_workflow.R
Rscript --vanilla tests/seurat_v4/verify_outputs.R
