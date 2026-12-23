#!/usr/bin/env bash
# 仅用于公开 PBMC3k 的工程测试。不要在私有数据目录运行。
set -euo pipefail
mkdir -p data/pbmc3k results/v4 data/r-v4-library
# CI-only ABI repair: old binary SeuratObject was built against Matrix before
# the mMatrix class change. Rebuild exactly 4.1.4 from CRAN archive in a private
# library; never change the user's actual R installation.
export R_LIBS_USER="$(pwd)/data/r-v4-library"
export MAKEFLAGS=-j1
curl --fail --location --retry 2 https://cloud.r-project.org/src/contrib/Archive/SeuratObject/SeuratObject_4.1.4.tar.gz -o data/SeuratObject_4.1.4.tar.gz
sha256sum data/SeuratObject_4.1.4.tar.gz > results/v4/seuratobject-source_sha256.txt
R CMD INSTALL --library="$R_LIBS_USER" data/SeuratObject_4.1.4.tar.gz
# Fail early if the expected Graph S4 class can still not be constructed.
Rscript --vanilla -e 'library(Seurat); stopifnot(packageVersion("SeuratObject") == "4.1.4", startsWith(find.package("SeuratObject"), Sys.getenv("R_LIBS_USER"))); m <- Matrix::sparseMatrix(i=1:2,j=1:2,x=1,dims=c(2,2),dimnames=list(c("a","b"),c("a","b"))); stopifnot(methods::validObject(SeuratObject::as.Graph(m))); print(sessionInfo())'
curl --fail --location --retry 2 https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz -o data/pbmc3k.tar.gz
sha256sum data/pbmc3k.tar.gz > results/v4/pbmc3k_sha256.txt
tar -xzf data/pbmc3k.tar.gz -C data/pbmc3k
cp scripts/R/Seurat_V4/samples.example.csv data/samples.csv

# CI 对公开样例预先授权去除预测 doublet；正式脚本仍默认人工确认。
sed 's/^confirm_remove <- FALSE$/confirm_remove <- TRUE/' scripts/R/Seurat_V4/Seurat_V4_Basic_Workflow.R > data/ci_workflow.R
grep -q '^confirm_remove <- TRUE$' data/ci_workflow.R
Rscript --vanilla data/ci_workflow.R
Rscript --vanilla tests/seurat_v4/verify_outputs.R
