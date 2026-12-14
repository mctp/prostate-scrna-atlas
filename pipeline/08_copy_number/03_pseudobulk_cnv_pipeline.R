#!/usr/bin/env Rscript
# Code release header: written by Yuping Zhang; computes cluster_cnv_score (cnv.burden in cnv_scores.csv) from pseudobulk_all_cells.rds.
# Run for the article with R 4.4.0, edgeR 4.2.1, limma 3.60.4, DNAcopy 1.78.0, MASS 7.3-60.2, Matrix 1.7-0, Biostrings 2.72.1 and BSgenome.Hsapiens.UCSC.hg38 1.4.5. Methods: Copy-number inference.
# =====================================================================================================================
# Copy-number inference from luminal-cluster pseudobulks across multiple scRNA-seq studies          (version 2)
# =====================================================================================================================
#
# Steps
#   1. Normalisation    TMM-normalised log2(CPM + 1) for all pseudobulks.
#   2. Batch effect     Per-gene study effects are estimated from NON-LUMINAL pseudobulks only (basal, club, stromal,
#                       immune, ...), which carry no tumour copy-number changes:
#                           log2(CPM + 1) ~ cell type + study      (sum-to-zero study contrasts, voom precision weights)
#                       The fitted study effect is subtracted from every pseudobulk of that study, luminal clusters
#                       included. A gene is used for a study only if it is expressed in that study's reference cells
#                       (some reference cell type with mean log2(CPM + 1) > expr.cut); otherwise it is set to NA there.
#   3. Benign reference Candidate benign luminal clusters (meta$cnv_reference) are pooled per sample (summed counts),
#                       so every sample has equal weight. Sample-level outlier removal (single pass): each sample is
#                       profiled against a reference built from all other candidate samples (leave-one-sample-out,
#                       LOSO); samples with CNV burden above median + loso.k * MAD across candidate samples are
#                       excluded. Reference = mean of the retained samples.
#   4. CNV profile      For each luminal cluster: d = cluster - reference over genes with log2(CPM + 1) > cnv.expr.cut
#                       in both. Two technical biases that vary between libraries are removed: gene length (variable
#                       capture of long, intron-rich pre-mRNA) and GC content (library amplification). d is regressed
#                       on log2 gene length and gene-body GC fraction (hg38) with a robust fit (MASS::rlm, Tukey
#                       bisquare) and the covariate terms are subtracted. The profile is smoothed and segmented
#                       with DNAcopy.
#   5. Baseline         Segment means are centred on the cluster's genome-wide baseline, the gene-weighted median of
#                       the segment means. (Segmentation is invariant to a constant shift, so no centring is needed
#                       before segmentation.)
#   6. Score            CNV burden = sum(n.genes * |segment mean|) / sum(n.genes) over chr1-22 and chrX.
#
# Input: an .rds list with three elements
#   [[1]] counts : genes x pseudobulks count matrix (dense or sparse); rownames = genes$row_name,
#                  colnames = meta$pseudobulk_id
#   [[2]] meta   : one row per pseudobulk; columns used:
#                  pseudobulk_id, study_id (study = text before the first "_"), library_id (sample),
#                  n_cells, kind ("cell_type" or "luminal_cluster"), cell_type ("Luminal" for luminal cells),
#                  cnv_reference (TRUE for candidate benign luminal clusters)
#   [[3]] genes  : gene annotation for all rows of counts; columns row_name, gene_name, chr ("chr1", ...), start, end
#                  (GRCh38 / hg38 coordinates; used for gene order, gene length and GC content)
#
# Output (in out.dir)
#   batch_correction.rds   log2(CPM + 1) before / after correction, study effects, correctable matrix, meta, genes
#   batch_validation.csv   held-out check: between-study variance of benign reference samples before / after
#   reference_qc.csv       per candidate sample: LOSO burden, cutoff, exclusion flag
#   reference.rds          benign reference profile, per-sample pools, retained samples
#   copyres.rds            DNAcopy output per luminal cluster (baseline-centred segment means)
#   cnv_scores.csv         per luminal cluster: CNV burden, baseline offset, gene-length and GC slopes,
#                          residual chromosome-level gene-density correlation (QC)
#
# Usage:  Rscript pseudobulk_cnv_pipeline_v2.R <pseudobulk.rds> <out.dir> [n.cores]
# Requires R >= 4.1; CRAN: Matrix, MASS; Bioconductor: edgeR, limma, DNAcopy, Biostrings, BSgenome.Hsapiens.UCSC.hg38
# =====================================================================================================================

suppressPackageStartupMessages({
  library(Matrix); library(MASS); library(edgeR); library(limma); library(DNAcopy); library(parallel)
  library(Biostrings); library(BSgenome.Hsapiens.UCSC.hg38)
})

args = commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript pseudobulk_cnv_pipeline_v2.R <pseudobulk.rds> <out.dir> [n.cores]")
pb.file = args[1]; out.dir = args[2]
n.cores = if (length(args) >= 3) as.integer(args[3]) else 1L
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)
out = function(f) file.path(out.dir, f)

# ---- parameters -----------------------------------------------------------------------------------------------------
min.cells       = 30      # minimum cells per pseudobulk (and per pooled reference sample)
min.lib         = 5e4     # minimum UMI per pseudobulk
min.gene.cpm    = 1       # gene kept if CPM > min.gene.cpm ...
min.gene.n      = 10      # ... in at least this many pseudobulks
min.ref.studies = 2       # a non-luminal cell type is used for the batch fit if present in >= this many studies
min.ref.samples = 3       # a study is corrected if it has >= this many non-luminal reference pseudobulks
expr.cut        = 2       # gene correctable in a study if a reference cell type there has mean log2(CPM + 1) > expr.cut
cnv.expr.cut    = 2       # gene used in a CNV profile if log2(CPM + 1) > cnv.expr.cut in the cluster and the reference
min.ref.frac    = 0.5     # reference gene value requires data in >= this fraction of reference samples
loso.k          = 3       # sample exclusion: LOSO burden > median + loso.k * MAD across candidate samples
min.genes       = 200     # minimum genes for a CNV profile
seed            = 1       # DNAcopy permutation seed (set per profile, so results do not depend on n.cores)
chr.levels      = paste0("chr", c(1:22, "X"))   # chrY and chrM are not used

log.con = file(out("pipeline.log"), open = "wt")
msg = function(...) { s = paste0(...); cat(s, "\n"); cat(s, "\n", file = log.con) }

# ---- 1. data and normalisation --------------------------------------------------------------------------------------
pb = readRDS(pb.file)
counts = pb[[1]]; meta = as.data.frame(pb[[2]]); genes = as.data.frame(pb[[3]]); rm(pb)
stopifnot(identical(colnames(counts), meta$pseudobulk_id), identical(rownames(counts), genes$row_name))
rownames(meta) = meta$pseudobulk_id
meta$study = sub("_.*", "", meta$study_id)

keep.s = meta$n_cells >= min.cells & colSums(counts) >= min.lib
counts = counts[, keep.s]; meta = meta[keep.s, ]
keep.g = rowSums(cpm(counts) > min.gene.cpm) >= min.gene.n
counts = counts[keep.g, ]; genes = genes[keep.g, ]
msg("pseudobulks: ", ncol(counts), "; genes: ", nrow(counts))

dge = calcNormFactors(DGEList(counts))
eff.lib = setNames(dge$samples$lib.size * dge$samples$norm.factors, colnames(dge))
logcpm = log2(cpm(dge) + 1)

# ---- 2. batch effect from non-luminal pseudobulks -------------------------------------------------------------------
is.ref = meta$kind == "cell_type" & meta$cell_type != "Luminal"
ct.n = tapply(meta$study[is.ref], meta$cell_type[is.ref], function(x) length(unique(x)))
ref.ct = names(ct.n)[ct.n >= min.ref.studies]
is.ref = is.ref & meta$cell_type %in% ref.ct
n.ref = table(meta$study[is.ref])
studies = sort(names(n.ref)[n.ref >= min.ref.samples])
is.ref = is.ref & meta$study %in% studies
msg("batch fit: cell types ", paste(ref.ct, collapse = ", "), "; ", sum(is.ref), " pseudobulks; ",
    length(studies), " studies corrected")
dropped = setdiff(unique(meta$study), studies)
if (length(dropped)) msg("studies without enough reference pseudobulks (excluded): ", paste(dropped, collapse = ", "))

rmeta = meta[is.ref, ]
rmeta$cell_type = factor(rmeta$cell_type); rmeta$study = factor(rmeta$study, levels = studies)
des = model.matrix(~ cell_type + study, rmeta, contrasts.arg = list(study = "contr.sum"))
w = voom(dge[, is.ref], des)$weights                         # precision weights only
fit = lmFit(logcpm[, is.ref], des, weights = w)
sc = grep("^study", colnames(des))
shift = cbind(fit$coefficients[, sc, drop = FALSE], -rowSums(fit$coefficients[, sc, drop = FALSE]))
colnames(shift) = studies; shift[is.na(shift)] = 0

ref.level = sapply(studies, function(s) { j = which(is.ref & meta$study == s)
  apply(sapply(split(j, meta$cell_type[j]), function(k) rowMeans(logcpm[, k, drop = FALSE])), 1, max) })
correctable = ref.level > expr.cut

logcpm.crt = matrix(NA_real_, nrow(logcpm), ncol(logcpm), dimnames = dimnames(logcpm))
for (s in studies) { j = meta$study == s
  logcpm.crt[, j] = logcpm[, j] - shift[, s]
  logcpm.crt[!correctable[, s], j] = NA }

# ---- CNV helpers ----------------------------------------------------------------------------------------------------
on.chr = genes$chr %in% chr.levels
glen = log2(genes$end - genes$start + 1)                     # log2 gene length (bp)
gc = rep(NA_real_, nrow(genes))                              # gene-body GC fraction (hg38), N bases ignored
sq = getSeq(BSgenome.Hsapiens.UCSC.hg38, GRanges(genes$chr[on.chr], IRanges(genes$start[on.chr], genes$end[on.chr])))
gc[on.chr] = letterFrequency(sq, "GC")[, 1] / (width(sq) - letterFrequency(sq, "N")[, 1]); rm(sq)
covar = cbind(length = glen, gc = gc)

wmedian = function(v, w) { o = order(v); cw = cumsum(w[o]) / sum(w); v[o][which(cw >= 0.5)[1]] }

# CNV profile of column s of x: gene-length and GC terms removed, CBS segmentation, segment means centred on baseline
copyfun = function(s, x, ref) {
  d = x[, s] - ref
  ok = on.chr & !is.na(d) & rowSums(is.na(covar)) == 0 & x[, s] > cnv.expr.cut & ref > cnv.expr.cut
  if (sum(ok) < min.genes) return(NULL)
  d = d[ok]; M = covar[ok, , drop = FALSE]
  f = tryCatch(rlm(d ~ M, psi = psi.bisquare, maxit = 50), error = function(e) lm(d ~ M))
  slope = setNames(coef(f)[-1], colnames(covar))
  d = d - drop(M %*% slope)                                  # covariate terms only; the constant is handled below
  set.seed(seed)
  cna = suppressWarnings(CNA(cbind(d), factor(genes$chr[ok], levels = chr.levels), genes$start[ok],
                             data.type = "logratio", sampleid = s))
  o = suppressWarnings(segment(smooth.CNA(cna), verbose = 0))
  offset = wmedian(o$output$seg.mean, o$output$num.mark)
  o$output$seg.mean = o$output$seg.mean - offset
  attr(o, "offset") = offset; attr(o, "slopes") = slope; attr(o, "n.genes") = sum(ok)
  o }
burden = function(o) if (is.null(o)) NA else with(o$output, sum(num.mark * abs(seg.mean)) / sum(num.mark))
ref.vec = function(r) { v = rowMeans(r, na.rm = TRUE); v[rowMeans(!is.na(r)) < min.ref.frac] = NA; v }

# ---- 3. benign reference: per-sample pools + sample-level LOSO QC (single pass) -------------------------------------
cand = meta$pseudobulk_id[meta$kind == "luminal_cluster" & meta$cnv_reference %in% TRUE & meta$study %in% studies]
cand.lib = meta[cand, "library_id"]
libs = unique(cand.lib)
libs = libs[sapply(libs, function(l) sum(meta[cand[cand.lib == l], "n_cells"]) >= min.cells)]
pool = function(l, corrected = TRUE) {                 # summed counts / summed effective library size
  ids = cand[cand.lib == l]
  y = log2(Matrix::rowSums(counts[, ids, drop = FALSE]) / sum(eff.lib[ids]) * 1e6 + 1)
  if (!corrected) return(y)
  st = meta[ids[1], "study"]; y = y - shift[, st]; y[!correctable[, st]] = NA; y }
S = sapply(libs, pool); colnames(S) = libs
msg("reference candidates: ", length(cand), " clusters pooled into ", length(libs), " samples")

loso = unlist(mclapply(libs, function(l) burden(copyfun(l, S, ref.vec(S[, libs != l, drop = FALSE]))), mc.cores = n.cores))
names(loso) = libs
loso.cut = median(loso, na.rm = TRUE) + loso.k * mad(loso, na.rm = TRUE)
retained = setNames(!is.na(loso) & loso <= loso.cut, libs)
msg("LOSO QC: median burden ", round(median(loso, na.rm = TRUE), 4), "; cutoff ", round(loso.cut, 4))
ref.libs = libs[retained]
msg("benign reference: ", length(ref.libs), " samples (", sum(cand.lib %in% ref.libs), " clusters); excluded samples: ",
    paste(libs[!retained], collapse = ", "))
write.csv(data.frame(library_id = libs, study = meta[match(libs, meta$library_id), "study"],
                     n.clusters = as.vector(table(factor(cand.lib, levels = libs))),
                     n.cells = sapply(libs, function(l) sum(meta[cand[cand.lib == l], "n_cells"])),
                     loso.burden = loso, loso.cutoff = loso.cut, excluded = !retained),
          out("reference_qc.csv"), row.names = FALSE)
R.crt = S[, ref.libs, drop = FALSE]; ref = ref.vec(R.crt)
saveRDS(list(reference = ref, sample.pools = R.crt, samples = ref.libs, excluded.samples = libs[!retained]), out("reference.rds"))

# held-out check of the batch correction: benign reference samples were not used in the batch fit
R.unc = sapply(ref.libs, pool, corrected = FALSE)
ref.study = meta[match(ref.libs, meta$library_id), "study"]
bs = names(which(table(ref.study) >= 2))
if (length(bs) >= 2) {
  btw = function(x) { m = sapply(bs, function(s) rowMeans(x[, ref.study == s, drop = FALSE])); apply(m, 1, var) }
  g.use = which(rowMeans(R.unc) > cnv.expr.cut & rowSums(is.na(R.crt[, ref.study %in% bs])) == 0)
  val = data.frame(gene = genes$gene_name[g.use], benign.mean = rowMeans(R.unc)[g.use],
                   between.study.var.uncorrected = btw(R.unc)[g.use], between.study.var.corrected = btw(R.crt)[g.use])
  write.csv(val, out("batch_validation.csv"), row.names = FALSE)
  msg("held-out benign samples (", length(bs), " studies, ", nrow(val), " genes): between-study variance reduced for ",
      round(100 * mean(val$between.study.var.corrected < val$between.study.var.uncorrected), 1), "% of genes; median ratio ",
      round(median(val$between.study.var.corrected / val$between.study.var.uncorrected), 2))
}
saveRDS(list(logcpm = logcpm, logcpm.corrected = logcpm.crt, study.shift = shift, correctable = correctable,
             ref.level = ref.level, batch.fit.ids = meta$pseudobulk_id[is.ref], meta = meta, genes = genes),
        out("batch_correction.rds"))

# ---- 4-6. CNV of all luminal clusters -------------------------------------------------------------------------------
cnv.ids = meta$pseudobulk_id[meta$kind == "luminal_cluster" & meta$study %in% studies]
msg("CNV profiles: ", length(cnv.ids), " luminal clusters")
copyres = setNames(mclapply(cnv.ids, copyfun, x = logcpm.crt, ref = ref, mc.cores = n.cores), cnv.ids)
saveRDS(copyres, out("copyres.rds"))

auto = paste0("chr", 1:22)
chr.density = sapply(auto, function(ch) sum(genes$chr == ch) / (max(genes$start[genes$chr == ch]) / 1e6))
gd.r = function(o) { if (is.null(o)) return(NA); sg = o$output
  v = tapply(sg$num.mark * sg$seg.mean, sg$chrom, sum) / tapply(sg$num.mark, sg$chrom, sum)
  cor(v[auto], chr.density, use = "pair") }
att = function(o, a, k = 1) if (is.null(o)) NA else attr(o, a)[k]

res = data.frame(pseudobulk_id = cnv.ids, meta[cnv.ids, intersect(c("study", "library_id", "n_cells"), names(meta))],
                 reference.candidate = cnv.ids %in% cand, in.reference = meta[cnv.ids, "library_id"] %in% ref.libs & cnv.ids %in% cand,
                 n.genes = sapply(copyres, att, "n.genes"), cnv.burden = sapply(copyres, burden),
                 baseline.offset = sapply(copyres, att, "offset"),
                 gene.length.slope = sapply(copyres, att, "slopes", 1), gc.slope = sapply(copyres, att, "slopes", 2),
                 residual.chr.gene.density.r = sapply(copyres, gd.r), check.names = FALSE)
write.csv(res, out("cnv_scores.csv"), row.names = FALSE)
msg("done; median CNV burden ", round(median(res$cnv.burden, na.rm = TRUE), 3))
writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
close(log.con)
