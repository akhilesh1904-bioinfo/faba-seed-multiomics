options(width = 200)
suppressPackageStartupMessages(library(DESeq2))
dds <- readRDS("results/deseq2/dds.rds")
txi <- readRDS("results/deseq2/txi.rds")

# Hedin/2 VC1 copies + RIBA2-like (Ugwuanyi et al. 2025, Front Plant Sci 16:1565210)
targets <- c(VC1_copy_1g485480 = "1g485480", VC1_copy_1g485520 = "1g485520",
             VC1_copy_1g485560 = "1g485560", RIBA2_like_Ung108560 = "Ung108560")

cat("== 1. Are the genes in the quantification? ==\n")
find <- function(ids, k) ids[grepl(k, ids, fixed = TRUE)]
for (n in names(targets)) {
  cat(sprintf("%-22s txi: %-40s dds (after filter): %s\n", n,
              paste(find(rownames(txi$counts), targets[n]), collapse = ","),
              paste(find(rownames(dds), targets[n]), collapse = ",")))
}

cat("\n== 2. Other RIBA / GTP cyclohydrolase II genes from the Swiss-Prot annotation ==\n")
ann <- read.delim("results/annotation/gene_annotation.tsv", quote = "", check.names = FALSE)
hit <- apply(ann, 1, function(r) grepl("RIBA|GTP cyclohydrolase II|riboflavin biosynthesis protein", paste(r, collapse = " "), ignore.case = TRUE))
print(ann[hit, seq_len(min(ncol(ann), 8))], row.names = FALSE)
extra <- ann[[1]][hit]
genes <- unique(c(unlist(lapply(targets, function(k) find(rownames(txi$counts), k))), extra))
genes <- genes[genes %in% rownames(txi$counts)]

cd <- as.data.frame(colData(dds))
grp <- paste0(cd$cultivar, cd$stage)
cat("\nsample groups:", paste(unique(grp), collapse = ", "), "\n")

cat("\n== 3. TPM by group (mean; all quantified genes, incl. filtered) ==\n")
tpm <- txi$abundance[genes, rownames(cd), drop = FALSE]
print(round(t(apply(tpm, 1, function(v) tapply(v, grp, mean))), 1))

cat("\n== 4. DESeq2 normalised counts by group (mean) ==\n")
g2 <- genes[genes %in% rownames(dds)]
nc <- counts(dds, normalized = TRUE)[g2, , drop = FALSE]
print(round(t(apply(nc, 1, function(v) tapply(v, grp, mean))), 0))
cat("\nper-sample normalised counts:\n"); print(round(nc, 0))

cat("\n== 5. DESeq2 contrasts (log2FC / padj) ==\n")
rn <- resultsNames(dds); cat("coefficients:", paste(rn, collapse = ", "), "\n")
st <- grep("^stage", rn, value = TRUE); cv <- grep("^cultivar_", rn, value = TRUE)
it <- setdiff(grep("stage", rn, value = TRUE), st)
con <- list(Stage_QD = list(name = st), Stage_TCX = list(contrast = list(c(st, it))),
            Cultivar_30 = list(name = cv), Cultivar_45 = list(contrast = list(c(cv, it))),
            Interaction = list(name = it))
out <- do.call(rbind, lapply(names(con), function(k) {
  r <- do.call(results, c(list(object = dds), con[[k]]))[g2, ]
  data.frame(gene = g2, contrast = k, log2FC = round(r$log2FoldChange, 2), padj = signif(r$padj, 3))
}))
print(reshape(out, idvar = "gene", timevar = "contrast", direction = "wide"), row.names = FALSE)

cat("\n== 6. Metabolite side (group mean log10): vicine and putative convicine ==\n")
m <- read.delim("results/metabolomics/metabolite_matrix_log10.tsv", check.names = FALSE, quote = "")
s <- grep("^(QD|TCX)(30|45)_", names(m), value = TRUE); g <- sub("_.*$", "", s)
vm <- m[m$name %in% c("Vicine", "7-Methylinosine"), ]
print(data.frame(name = vm$name, round(t(apply(vm[, s], 1, function(v) tapply(v, g, mean))), 2)), row.names = FALSE)
