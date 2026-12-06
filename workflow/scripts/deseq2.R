#!/usr/bin/env Rscript
# Step 2: Salmon -> gene level (tximport) -> DESeq2 with a cultivar x stage design
#
# Usage (from the project root):
#   Rscript workflow/scripts/deseq2.R config/samples.tsv results/salmon \
#           results/reference/tx2gene.tsv results/deseq2
#
# Outputs in <outdir>:
#   txi.rds, dds.rds, vsd.rds
#   de_<contrast>.tsv        full results per contrast (MLE + ashr-shrunk LFC, group means)
#   de_summary.tsv           DEG counts, incl. comparison with Zhao et al. 2026
#   pca_variance.tsv
#   tpm_top_gene_share.tsv   share of TPM in the top 10/50 genes per sample
#   top_genes_d45.tsv        most highly expressed genes at 45 DAA
#   figures/                 PCA, sample-distance heatmap, volcanoes, TPM share
#   sessionInfo.txt

suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  args <- c("config/samples.tsv", "results/salmon",
            "results/reference/tx2gene.tsv", "results/deseq2")
}
if (length(args) != 4) stop("Expected 4 arguments: samples.tsv salmon_dir tx2gene.tsv outdir")
samples_file <- args[1]; salmon_dir <- args[2]; tx2gene_file <- args[3]; outdir <- args[4]
figdir <- file.path(outdir, "figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
set.seed(1)

# Thresholds used by the paper, kept for a like-for-like comparison
PADJ <- 0.05
LFC  <- 1
# Paper's pairwise DEG counts (45 vs 30 DAA), Zhao et al. 2026
PAPER <- list(QD = c(up = 2642, down = 3410), TCX = c(up = 2374, down = 3532))

msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

# ---------------------------------------------------------------- 1. samples
samples <- read.delim(samples_file, check.names = FALSE, stringsAsFactors = FALSE)
missing_cols <- setdiff(c("sample", "cultivar", "stage_daa"), names(samples))
if (length(missing_cols)) stop("samples.tsv lacks column(s): ", paste(missing_cols, collapse = ", "))

samples$cultivar <- factor(make.names(samples$cultivar))
if ("QD" %in% levels(samples$cultivar)) samples$cultivar <- relevel(samples$cultivar, "QD")
samples$stage <- factor(paste0("d", gsub("\\D", "", samples$stage_daa)))
if (!all(c("d30", "d45") %in% levels(samples$stage))) stop("Expected stages 30 and 45 in stage_daa")
samples$stage <- relevel(samples$stage, "d30")
samples$group <- factor(paste(samples$cultivar, samples$stage, sep = "_"))
rownames(samples) <- samples$sample
if (nlevels(samples$cultivar) != 2) stop("Expected exactly 2 cultivars")
ref_cv <- levels(samples$cultivar)[1]
alt_cv <- levels(samples$cultivar)[2]
msg("Samples per group: ", paste(names(table(samples$group)), table(samples$group), sep = "=", collapse = ", "))

# ---------------------------------------------------------------- 2. tximport
files <- file.path(salmon_dir, samples$sample, "quant.sf")
names(files) <- samples$sample
if (!all(file.exists(files))) stop("Missing quant.sf: ", paste(files[!file.exists(files)], collapse = ", "))

t2g <- read.delim(tx2gene_file, header = FALSE, stringsAsFactors = FALSE)
if (tolower(t2g[1, 1]) %in% c("transcript_id", "tx_id", "transcript", "tx")) t2g <- t2g[-1, ]
names(t2g)[1:2] <- c("tx", "gene")
gene_biotype <- if (ncol(t2g) >= 3) {
  b <- unique(t2g[, c(2, 3)]); setNames(b[[2]], b[[1]])
} else NULL

q1 <- read.delim(files[1], stringsAsFactors = FALSE)
frac <- mean(q1$Name %in% t2g$tx)
msg(sprintf("Transcripts in quant.sf found in tx2gene: %.1f%%", 100 * frac))
if (frac < 0.95) {
  stop("IDs do not match. quant.sf: ", paste(head(q1$Name, 3), collapse = ", "),
       " | tx2gene: ", paste(head(t2g$tx, 3), collapse = ", "))
}

txi <- tximport(files, type = "salmon", tx2gene = t2g[, c("tx", "gene")], dropInfReps = TRUE)
saveRDS(txi, file.path(outdir, "txi.rds"))
msg("Genes after tximport: ", nrow(txi$counts))

# ---------------------------------------------------------------- 3. DESeq2
dds <- DESeqDataSetFromTximport(txi, colData = samples,
                                design = ~ cultivar + stage + cultivar:stage)
keep <- rowSums(counts(dds) >= 10) >= 4   # >= 10 reads in at least one group's worth of samples
dds <- dds[keep, ]
msg("Genes kept after filtering (>=10 counts in >=4 samples): ", sum(keep))
dds <- DESeq(dds, quiet = TRUE)
saveRDS(dds, file.path(outdir, "dds.rds"))

# ---------------------------------------------------------------- 4. QC
vsd <- vst(dds, blind = TRUE)
saveRDS(vsd, file.path(outdir, "vsd.rds"))
mat <- assay(vsd)

top <- head(order(apply(mat, 1, var), decreasing = TRUE), 500)
pc <- prcomp(t(mat[top, ]))
pv <- 100 * pc$sdev^2 / sum(pc$sdev^2)
write.table(data.frame(PC = paste0("PC", seq_along(pv)), percent_variance = round(pv, 2)),
            file.path(outdir, "pca_variance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pcd <- data.frame(pc$x[, 1:4], samples[rownames(pc$x), c("sample", "cultivar", "stage")])

pca_plot <- function(x, y) {
  ggplot(pcd, aes(.data[[x]], .data[[y]], colour = cultivar, shape = stage)) +
    geom_point(size = 3) +
    geom_text(aes(label = sample), vjust = -0.9, size = 2.5, show.legend = FALSE) +
    labs(x = sprintf("%s (%.1f%%)", x, pv[as.integer(sub("PC", "", x))]),
         y = sprintf("%s (%.1f%%)", y, pv[as.integer(sub("PC", "", y))]),
         title = "VST, top 500 variable genes") +
    theme_bw()
}
ggsave(file.path(figdir, "pca_PC1_PC2.png"), pca_plot("PC1", "PC2"), width = 6.5, height = 5, dpi = 300)
ggsave(file.path(figdir, "pca_PC3_PC4.png"), pca_plot("PC3", "PC4"), width = 6.5, height = 5, dpi = 300)

d <- dist(t(mat))
ann <- samples[, c("cultivar", "stage")]
pheatmap(as.matrix(d), clustering_distance_rows = d, clustering_distance_cols = d,
         annotation_col = ann, annotation_row = ann,
         main = "Euclidean distance, VST (all filtered genes)",
         filename = file.path(figdir, "sample_distances.png"), width = 8, height = 7)
msg("QC figures written")

# ---------------------------------------------------------------- 5. contrasts
rn <- resultsNames(dds)
cv_coef  <- grep("^cultivar_", rn, value = TRUE)
st_coef  <- grep("^stage_", rn, value = TRUE)
int_coef <- grep("^cultivar.+\\.stage", rn, value = TRUE)
if (any(lengths(list(cv_coef, st_coef, int_coef)) != 1)) stop("Unexpected coefficients: ", paste(rn, collapse = ", "))
msg("Coefficients: ", paste(rn, collapse = ", "))

# Positive log2FC = higher in the first-named level (45 DAA / alt cultivar / larger change in alt cultivar)
contrasts <- list()
contrasts[[paste0("stage45v30_", ref_cv)]]  <- c(st_coef)
contrasts[[paste0("stage45v30_", alt_cv)]]  <- c(st_coef, int_coef)
contrasts[[paste0(alt_cv, "v", ref_cv, "_d30")]] <- c(cv_coef)
contrasts[[paste0(alt_cv, "v", ref_cv, "_d45")]] <- c(cv_coef, int_coef)
contrasts[["interaction"]] <- c(int_coef)

norm <- counts(dds, normalized = TRUE)
grp_means <- sapply(levels(samples$group), function(g)
  rowMeans(norm[, samples$sample[samples$group == g], drop = FALSE]))
colnames(grp_means) <- paste0("mean_", colnames(grp_means))

summ <- list(); volc <- list()
for (nm in names(contrasts)) {
  ct <- list(contrasts[[nm]])
  res <- results(dds, contrast = ct, alpha = PADJ)
  shr <- lfcShrink(dds, contrast = ct, res = res, type = "ashr", quiet = TRUE)
  out <- data.frame(gene_id = rownames(res),
                    biotype = if (is.null(gene_biotype)) NA else unname(gene_biotype[rownames(res)]),
                    baseMean = res$baseMean,
                    log2FC = res$log2FoldChange, lfcSE = res$lfcSE,
                    log2FC_shrunk = shr$log2FoldChange,
                    stat = res$stat, pvalue = res$pvalue, padj = res$padj,
                    round(grp_means[rownames(res), ], 2),
                    check.names = FALSE)
  out <- out[order(out$padj, -abs(out$log2FC), na.last = TRUE), ]
  write.table(out, file.path(outdir, paste0("de_", nm, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

  sig  <- !is.na(out$padj) & out$padj < PADJ
  sigl <- sig & abs(out$log2FC) >= LFC
  cv <- sub("^stage45v30_", "", nm)
  paper <- if (startsWith(nm, "stage45v30_") && cv %in% names(PAPER)) PAPER[[cv]] else c(up = NA, down = NA)
  summ[[nm]] <- data.frame(contrast = nm,
                           up_padj05 = sum(sig & out$log2FC > 0), down_padj05 = sum(sig & out$log2FC < 0),
                           up_padj05_lfc1 = sum(sigl & out$log2FC > 0), down_padj05_lfc1 = sum(sigl & out$log2FC < 0),
                           paper_up = paper[["up"]], paper_down = paper[["down"]])
  volc[[nm]] <- data.frame(contrast = nm, log2FC = out$log2FC_shrunk,
                           mlog10p = -log10(pmax(out$padj, 1e-300)),
                           sig = ifelse(sigl, ifelse(out$log2FC > 0, "up", "down"), "ns"))
  msg(sprintf("%-22s up %5d  down %5d  (padj<%.2f, |LFC|>=%g)", nm,
              summ[[nm]]$up_padj05_lfc1, summ[[nm]]$down_padj05_lfc1, PADJ, LFC))
}
summ <- do.call(rbind, summ)
write.table(summ, file.path(outdir, "de_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

vd <- do.call(rbind, volc)
vd <- vd[!is.na(vd$mlog10p), ]
vd$contrast <- factor(vd$contrast, levels = names(contrasts))
pv_plot <- ggplot(vd, aes(log2FC, mlog10p, colour = sig)) +
  geom_point(size = 0.4, alpha = 0.5) +
  scale_colour_manual(values = c(down = "#2166ac", ns = "grey70", up = "#b2182b")) +
  facet_wrap(~ contrast, nrow = 1) +
  labs(x = "log2 fold change (ashr-shrunk)", y = "-log10 adjusted p",
       caption = sprintf("Coloured: padj < %.2f and |MLE log2FC| >= %g", PADJ, LFC)) +
  theme_bw() + theme(legend.position = "none")
ggsave(file.path(figdir, "volcanoes.png"), pv_plot, width = 16, height = 4, dpi = 300)

# ---------------------------------------------------------------- 6. storage-gene check
# Does a handful of genes dominate the 45 DAA transcriptome? (would explain higher duplication)
tpm <- txi$abundance
share <- data.frame(sample = colnames(tpm),
                    samples[colnames(tpm), c("cultivar", "stage")],
                    top10_pct = apply(tpm, 2, function(x) 100 * sum(sort(x, decreasing = TRUE)[1:10]) / sum(x)),
                    top50_pct = apply(tpm, 2, function(x) 100 * sum(sort(x, decreasing = TRUE)[1:50]) / sum(x)))
write.table(share, file.path(outdir, "tpm_top_gene_share.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p_share <- ggplot(share, aes(stage, top50_pct, colour = cultivar)) +
  geom_point(size = 2.5, position = position_dodge(width = 0.4)) +
  labs(y = "% of TPM in top 50 genes", title = "Transcriptome dominance by top genes") +
  theme_bw()
ggsave(file.path(figdir, "tpm_top50_share.png"), p_share, width = 5, height = 4, dpi = 300)

d45 <- samples$sample[samples$stage == "d45"]
d30 <- samples$sample[samples$stage == "d30"]
top45 <- head(order(rowMeans(tpm[, d45]), decreasing = TRUE), 30)
top_tab <- data.frame(gene_id = rownames(tpm)[top45],
                      biotype = if (is.null(gene_biotype)) NA else unname(gene_biotype[rownames(tpm)[top45]]),
                      mean_TPM_d45 = round(rowMeans(tpm[top45, d45]), 1),
                      mean_TPM_d30 = round(rowMeans(tpm[top45, d30]), 1))
write.table(top_tab, file.path(outdir, "top_genes_d45.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
msg(sprintf("Top-50 TPM share: d30 mean %.1f%%, d45 mean %.1f%%",
            mean(share$top50_pct[share$stage == "d30"]), mean(share$top50_pct[share$stage == "d45"])))

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
msg("Done")
