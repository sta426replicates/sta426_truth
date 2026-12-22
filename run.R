#!/usr/bin/env Rscript
# Truth stage: consensus reference DE calls from all replicates.
#
# Runs the four benchmarked methods on the full data. A gene is DE when at least
# 3 of the 4 have BH-adjusted p < 0.05; there is no fold-change cutoff.
#
# Inputs:  --data.counts (counts.tsv.gz), --data.coldata (coldata.tsv)
# Output (at --output truth.table=PATH, or in --output_dir):
#   truth.tsv  gene, is_DE, logFC, padj, n_called  (all input genes, input order)

suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
  library(edgeR)
  library(limma)
})

ALPHA <- 0.05
MIN_METHODS <- 3

opt <- parse_args(OptionParser(option_list = list(
  make_option("--data.counts", dest = "counts", type = "character"),
  make_option("--data.coldata", dest = "coldata", type = "character"),
  make_option("--output_dir", type = "character"),
  make_option("--output", type = "character", action = "append",
              help = "ID=PATH, one per stage output (omnibenchmark api >= 0.8.0)"),
  make_option("--name", type = "character", default = "full_comparison")
)))
for (a in c("counts", "coldata", "output_dir")) {
  if (is.null(opt[[a]])) stop("Missing required argument: ", a)
}

# Path for output `id`: the one given as --output id=path (api >= 0.8.0), else
# `file` in --output_dir. `--output` must stay declared: optparse would otherwise
# read it as an abbreviation of --output_dir.
output_path <- function(opt, id, file) {
  hit <- opt$output[startsWith(as.character(opt$output), paste0(id, "="))]
  if (length(hit) > 1) stop("--output given more than once for ", id)
  path <- if (length(hit)) substring(hit, nchar(id) + 2) else file.path(opt$output_dir, file)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

# --- inputs ------------------------------------------------------------------
tab <- read.delim(gzfile(opt$counts), check.names = FALSE)
stopifnot(identical(colnames(tab)[1], "gene"), !anyDuplicated(tab$gene))
counts <- as.matrix(tab[, -1, drop = FALSE])
rownames(counts) <- tab$gene
storage.mode(counts) <- "integer"

coldata <- read.delim(opt$coldata, colClasses = c(sample = "character", condition = "character"))
coldata <- coldata[match(colnames(counts), coldata$sample), , drop = FALSE]
if (anyNA(coldata$sample)) stop("Count columns and coldata samples do not match")
if (!all(coldata$condition %in% c("control", "case"))) stop("Unexpected condition labels")
coldata$condition <- factor(coldata$condition, levels = c("control", "case"))
rownames(coldata) <- coldata$sample
design <- model.matrix(~ condition, data = coldata)

# --- methods -----------------------------------------------------------------
# Same settings as the entrypoints in sta426_de; keep the two in step.
# Each returns a data.frame with gene, logFC (log2 case / control) and padj (BH).

run_deseq2 <- function() {
  dds <- DESeqDataSetFromMatrix(counts, coldata, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  r <- results(dds, contrast = c("condition", "case", "control"), alpha = 0.05)
  data.frame(gene = rownames(r), logFC = r$log2FoldChange, padj = r$padj)
}

# filterByExpr + TMM, shared by the other three methods
y <- DGEList(counts, group = coldata$condition)
y <- y[filterByExpr(y, design = design), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")

run_edger <- function() {
  fit <- glmQLFit(estimateDisp(y, design), design)
  tt <- topTags(glmQLFTest(fit, coef = 2), n = Inf, adjust.method = "BH", sort.by = "none")$table
  data.frame(gene = rownames(tt), logFC = tt$logFC, padj = tt$FDR)
}

run_limma_voom <- function() {
  fit <- eBayes(lmFit(voom(y, design), design))
  tt <- topTable(fit, coef = 2, number = Inf, adjust.method = "BH", sort.by = "none")
  data.frame(gene = rownames(tt), logFC = tt$logFC, padj = tt$adj.P.Val)
}

run_wilcoxon <- function() {
  lcpm <- cpm(y, log = TRUE, prior.count = 2)
  is_case <- coldata$condition == "case"
  p <- apply(lcpm, 1, function(x) suppressWarnings(wilcox.test(x[is_case], x[!is_case])$p.value))
  data.frame(gene = rownames(lcpm),
             logFC = rowMeans(lcpm[, is_case, drop = FALSE]) - rowMeans(lcpm[, !is_case, drop = FALSE]),
             padj = p.adjust(p, method = "BH"))
}

res <- list(DESeq2 = run_deseq2(), edgeR = run_edger(),
            `limma-voom` = run_limma_voom(), Wilcoxon = run_wilcoxon())

# --- consensus ---------------------------------------------------------------
genes <- rownames(counts)
padj <- sapply(res, function(r) r$padj[match(genes, r$gene)])
logfc <- sapply(res, function(r) r$logFC[match(genes, r$gene)])

n_called <- rowSums(padj < ALPHA, na.rm = TRUE)
truth <- data.frame(
  gene = genes,
  is_DE = n_called >= MIN_METHODS,
  logFC = apply(logfc, 1, median, na.rm = TRUE),
  # k-th smallest padj: below any cutoff exactly when k methods are below it
  padj = apply(padj, 1, function(p) sort(p)[MIN_METHODS]),
  n_called = n_called
)

write.table(truth, output_path(opt, "truth.table", "truth.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

message(sprintf("%s: %d control vs %d case; padj < %g per method: %s", opt$name,
                sum(coldata$condition == "control"), sum(coldata$condition == "case"), ALPHA,
                paste(names(res), colSums(padj < ALPHA, na.rm = TRUE), sep = " ", collapse = ", ")))
message(sprintf("reference set: %d of %d genes DE (>= %d of %d methods)",
                sum(truth$is_DE), nrow(truth), MIN_METHODS, length(res)))
