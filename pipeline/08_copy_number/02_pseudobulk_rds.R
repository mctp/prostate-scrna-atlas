# Code release header: packs the output of 01_pseudobulks.py into one RDS, the input of 03_pseudobulk_cnv_pipeline.R.
# pseudobulk_all_cells.rds = list(counts = dgCMatrix genes x pseudobulks (raw UMI sums; rows = gene names made unique),
#                                 pseudobulks = one row per column of counts, genes = one row per row with Ensembl id and GRCh38 position).
# Usage: Rscript 02_pseudobulk_rds.R <folder written by 01_pseudobulks.py>
suppressPackageStartupMessages({ library(Matrix) })
d <- commandArgs(TRUE)[1]
pb <- read.csv(file.path(d, "pseudobulks.csv"), stringsAsFactors = FALSE, colClasses = c(pseudobulk_id = "character", patient_id = "character"))
stopifnot(is.logical(pb$cnv_reference), sum(pb$cnv_reference, na.rm = TRUE) == sum(pb$kind == "luminal_cluster" & pb$cnv_reference, na.rm = TRUE))
gn <- read.csv(file.path(d, "genes.csv"), stringsAsFactors = FALSE, colClasses = c(chr = "character"))
cnt <- as(readMM(file.path(d, "counts.mtx")), "CsparseMatrix")
stopifnot(nrow(cnt) == nrow(gn), ncol(cnt) == nrow(pb), !anyDuplicated(gn$row_name), !anyDuplicated(pb$pseudobulk_id))
stopifnot(identical(gn$row_name, make.unique(gn$gene_name)))
dimnames(cnt) <- list(gn$row_name, pb$pseudobulk_id)
stopifnot(all(colSums(cnt) == pb$n_umi), all(cnt@x == round(cnt@x)), all(cnt@x > 0))
pb$cnv_reference <- as.logical(pb$cnv_reference)
f <- file.path(d, "pseudobulk_all_cells.rds"); tmp <- paste0(f, ".tmp")
saveRDS(list(counts = cnt, pseudobulks = pb, genes = gn), tmp)
x <- readRDS(tmp); stopifnot(identical(x$counts, cnt), identical(x$pseudobulks, pb)); stopifnot(file.rename(tmp, f))
cat("rds:", ncol(cnt), "pseudobulks x", nrow(cnt), "genes;", sum(pb$kind == "luminal_cluster"), "luminal clusters,",
    sum(pb$kind == "cell_type"), "sample x cell type\n")
