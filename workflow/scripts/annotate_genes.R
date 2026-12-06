#!/usr/bin/env Rscript
# Step 3b: best Swiss-Prot hit per gene -> annotated DE tables + flavonoid pathway genes
#
# Usage (from the project root):
#   Rscript workflow/scripts/annotate_genes.R results/annotation results/deseq2
#
# Writes into results/annotation/:
#   gene_annotation.tsv           best hit per gene (description, species, identity, coverage)
#   de_<contrast>_annotated.tsv   DESeq2 tables with annotation columns added
#   top_genes_d45_annotated.tsv
#   flavonoid_genes.tsv           phenylpropanoid/flavonoid genes with 45 vs 30 DAA results
#   figures/flavonoid_log2fc.png

suppressPackageStartupMessages({ library(DESeq2); library(ggplot2) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) args <- c("results/annotation", "results/deseq2")
annot_dir <- args[1]; de_dir <- args[2]
figdir <- file.path(annot_dir, "figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

# Thresholds
PADJ <- 0.05; LFC <- 1
MIN_PIDENT <- 40; MIN_QCOV <- 50   # "confident" annotation

# ------------------------------------------------------------ 1. best hit per gene
hits <- read.delim(file.path(annot_dir, "hedin2_vs_sprot.tsv"), header = FALSE, quote = "",
                   stringsAsFactors = FALSE,
                   col.names = c("protein", "sseqid", "pident", "length", "qlen", "slen",
                                 "qcov", "evalue", "bitscore", "stitle"))
p2g <- read.delim(file.path(annot_dir, "protein2gene.tsv"), header = FALSE,
                  col.names = c("protein", "gene"), stringsAsFactors = FALSE)
p2g$gene[is.na(p2g$gene) | p2g$gene == ""] <- sub("\\.[0-9]+$", "", p2g$protein[is.na(p2g$gene) | p2g$gene == ""])
hits$gene_id <- p2g$gene[match(hits$protein, p2g$protein)]
hits$gene_id[is.na(hits$gene_id)] <- sub("\\.[0-9]+$", "", hits$protein[is.na(hits$gene_id)])

hits <- hits[order(hits$gene_id, -hits$bitscore), ]
best <- hits[!duplicated(hits$gene_id), ]

# Swiss-Prot title: "sp|P05190|LEGB4_VICFA Legumin type B OS=Vicia faba OX=3906 GN=LEB4 PE=1 SV=1"
acc_field <- sub("\\s.*$", "", best$stitle)
parts <- strsplit(acc_field, "|", fixed = TRUE)
ann <- data.frame(
  gene_id     = best$gene_id,
  sp_accession = vapply(parts, function(x) if (length(x) >= 2) x[2] else x[1], ""),
  sp_entry    = vapply(parts, function(x) if (length(x) >= 3) x[3] else NA_character_, ""),
  description = sub(" OS=.*$", "", sub("^\\S+\\s+", "", best$stitle)),
  sp_gene     = ifelse(grepl(" GN=", best$stitle), sub("^.* GN=(\\S+).*$", "\\1", best$stitle), NA),
  sp_species  = ifelse(grepl(" OS=", best$stitle), sub("^.* OS=(.*?) OX=.*$", "\\1", best$stitle, perl = TRUE), NA),
  pident = best$pident, qcov = best$qcov, evalue = best$evalue, bitscore = best$bitscore,
  stringsAsFactors = FALSE)
ann$confident <- ann$pident >= MIN_PIDENT & ann$qcov >= MIN_QCOV
write.table(ann, file.path(annot_dir, "gene_annotation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

n_genes <- length(unique(p2g$gene))
msg(sprintf("Protein-coding genes: %d | with a Swiss-Prot hit: %d (%.1f%%) | confident (>=%d%% id, >=%d%% cov): %d (%.1f%%)",
            n_genes, nrow(ann), 100 * nrow(ann) / n_genes, MIN_PIDENT, MIN_QCOV,
            sum(ann$confident), 100 * sum(ann$confident) / n_genes))

ann_cols <- c("description", "sp_species", "pident", "qcov", "confident", "sp_accession")
add_ann <- function(df) {
  m <- ann[match(df$gene_id, ann$gene_id), ann_cols]
  cbind(df[, 1, drop = FALSE], m, df[, -1, drop = FALSE])
}

# ------------------------------------------------------------ 2. annotate DE tables
de_files <- list.files(de_dir, pattern = "^de_.*\\.tsv$", full.names = TRUE)
de_files <- de_files[!grepl("de_summary", de_files)]
de <- list()
for (f in de_files) {
  nm <- sub("^de_(.*)\\.tsv$", "\\1", basename(f))
  d <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
  de[[nm]] <- d
  write.table(add_ann(d), file.path(annot_dir, paste0("de_", nm, "_annotated.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
msg("Annotated DE tables: ", paste(names(de), collapse = ", "))

top <- read.delim(file.path(de_dir, "top_genes_d45.tsv"), stringsAsFactors = FALSE)
top_a <- add_ann(top)
write.table(top_a, file.path(annot_dir, "top_genes_d45_annotated.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("\nTop 45 DAA genes:")
print(data.frame(gene = sub("^Vfaba\\.Hedin2\\.R1\\.", "", top_a$gene_id),
                 TPM45 = round(top_a$mean_TPM_d45), TPM30 = round(top_a$mean_TPM_d30),
                 id = round(top_a$pident), hit = substr(top_a$description, 1, 45),
                 species = substr(top_a$sp_species, 1, 20)), row.names = FALSE)

# ------------------------------------------------------------ 3. flavonoid pathway genes
# First matching pattern wins (FLS before F3H because of bifunctional "flavonol synthase/flavanone 3-hydroxylase")
enzymes <- c(
  PAL    = "phenylalanine ammonia-lyase",
  C4H    = "trans-cinnamate 4-monooxygenase",
  `4CL`  = "4-coumarate--coa ligase",
  CHS    = "^chalcone synthase",
  CHI    = "chalcone.{0,3}flavan?one isomerase|chalcone isomerase",
  FLS    = "flavonol synthase",
  F3H    = "naringenin,2-oxoglutarate 3-dioxygenase|flavanone 3-hydroxylase|flavanone 3-dioxygenase",
  `F3'5'H` = "3',5'-hydroxylase",
  `F3'H` = "flavonoid 3'-monooxygenase|flavonoid 3'-hydroxylase",
  DFR    = "dihydroflavonol.?4-reductase",
  ANS    = "leucoanthocyanidin dioxygenase|anthocyanidin synthase",
  ANR    = "^anthocyanidin reductase",   # anchored: LAR's name contains "anthocyanidin reductase"
  LAR    = "leucoanthocyanidin reductase")
ann$enzyme <- NA_character_
for (e in names(enzymes)) {
  hit <- is.na(ann$enzyme) & grepl(enzymes[[e]], ann$description, ignore.case = TRUE)
  ann$enzyme[hit] <- e
}
fl <- ann[!is.na(ann$enzyme), c("gene_id", "enzyme", "description", "sp_species", "pident", "qcov", "confident")]
fl$enzyme <- factor(fl$enzyme, levels = names(enzymes))

stage_nm <- grep("^stage45v30_", names(de), value = TRUE)
for (nm in c(stage_nm, "interaction")) {
  d <- de[[nm]]; i <- match(fl$gene_id, d$gene_id)
  fl[[paste0("log2FC_", nm)]] <- round(d$log2FC[i], 2)
  fl[[paste0("padj_", nm)]]   <- signif(d$padj[i], 3)
}
mean_cols <- grep("^mean_", names(de[[stage_nm[1]]]), value = TRUE)
fl <- cbind(fl, de[[stage_nm[1]]][match(fl$gene_id, de[[stage_nm[1]]]$gene_id), mean_cols])
fl$expressed <- !is.na(fl[[paste0("log2FC_", stage_nm[1])]])
fl <- fl[order(fl$enzyme, -rowSums(fl[, mean_cols], na.rm = TRUE)), ]
write.table(fl, file.path(annot_dir, "flavonoid_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# per-enzyme summary: is each enzyme family down 30 -> 45 DAA?
is_down <- function(nm) { l <- fl[[paste0("log2FC_", nm)]]; p <- fl[[paste0("padj_", nm)]]
  !is.na(p) & p < PADJ & l <= -LFC }
is_up <- function(nm) { l <- fl[[paste0("log2FC_", nm)]]; p <- fl[[paste0("padj_", nm)]]
  !is.na(p) & p < PADJ & l >= LFC }
summ <- do.call(rbind, lapply(levels(fl$enzyme), function(e) {
  k <- fl$enzyme == e
  r <- data.frame(enzyme = e, genes = sum(k), expressed = sum(k & fl$expressed))
  for (nm in stage_nm) {
    cv <- sub("^stage45v30_", "", nm)
    r[[paste0("down_", cv)]] <- sum(k & is_down(nm))
    r[[paste0("up_", cv)]]   <- sum(k & is_up(nm))
  }
  r
}))
write.table(summ, file.path(annot_dir, "flavonoid_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("\nFlavonoid pathway genes, 45 vs 30 DAA (padj < ", PADJ, ", |log2FC| >= ", LFC, "):")
print(summ, row.names = FALSE)

# figure: log2FC per expressed pathway gene, both cultivars
pd <- do.call(rbind, lapply(stage_nm, function(nm) {
  x <- fl[fl$expressed, ]
  data.frame(gene = sub("^Vfaba\\.Hedin2\\.R1\\.", "", x$gene_id), enzyme = x$enzyme,
             cultivar = sub("^stage45v30_", "", nm),
             log2FC = x[[paste0("log2FC_", nm)]],
             sig = !is.na(x[[paste0("padj_", nm)]]) & x[[paste0("padj_", nm)]] < PADJ)
}))
if (nrow(pd)) {
  p <- ggplot(pd, aes(log2FC, gene, colour = cultivar, shape = sig)) +
    geom_vline(xintercept = 0, colour = "grey50") +
    geom_vline(xintercept = c(-LFC, LFC), linetype = "dashed", colour = "grey70") +
    geom_point(size = 2.2) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = paste0("padj < ", PADJ)) +
    facet_grid(enzyme ~ ., scales = "free_y", space = "free_y") +
    labs(x = "log2 fold change, 45 vs 30 DAA", y = NULL,
         title = "Phenylpropanoid / flavonoid pathway genes") +
    theme_bw() + theme(strip.text.y = element_text(angle = 0), axis.text.y = element_text(size = 6))
  ggsave(file.path(figdir, "flavonoid_log2fc.png"), p, width = 7,
         height = max(4, 0.16 * length(unique(pd$gene)) + 1.5), dpi = 300, limitsize = FALSE)
}
msg("Done")
