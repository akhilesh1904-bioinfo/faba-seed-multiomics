#!/usr/bin/env Rscript
# Step 6: group-level gene–metabolite integration figure
#   A  tannin (PA) branch: genes vs flavan-3-ol/PA metabolites, 45 vs 30 DAA
#   B  VC1 vs vicine / putative convicine across stages
#   C  cultivar effect (TCX vs QD) at 30 and 45 DAA: tannin genes, PA metabolites, flavonol glycosides
# Group-level only: RNA (n=4) and metabolite (n=6) samples are not paired.
# Usage: Rscript workflow/scripts/integration_figure.R

suppressPackageStartupMessages(library(DESeq2))
options(width = 200)
out_dir <- "results/integration"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
L2 <- log2(10)
TAB <- intToUtf8(9)

dds <- readRDS("results/deseq2/dds.rds")
ann <- read.delim("results/annotation/gene_annotation.tsv", quote = "", check.names = FALSE)
met <- read.delim("results/metabolomics/limma_all_contrasts.tsv", quote = "")
mm  <- read.delim("results/metabolomics/metabolite_matrix_log10.tsv", check.names = FALSE, quote = "")

# ---------------------------------------------------------------- gene contrasts
rn <- resultsNames(dds)
st <- grep("^stage_", rn, value = TRUE); cv <- grep("^cultivar_", rn, value = TRUE)
it <- setdiff(rn, c("Intercept", st, cv))
stopifnot(length(st) == 1, length(cv) == 1, length(it) == 1)
con <- list(Stage_QD = list(name = st), Stage_TCX = list(contrast = list(c(st, it))),
            Cultivar_30 = list(name = cv), Cultivar_45 = list(contrast = list(c(cv, it))))
gene_res <- function(ids) do.call(rbind, lapply(names(con), function(k) {
  r <- do.call(results, c(list(object = dds), con[[k]]))[ids, ]
  data.frame(id = ids, contrast = k, log2FC = r$log2FoldChange, padj = r$padj)
}))

# tannin-branch structural genes: DFR, ANS/LDOX, ANR, LAR (confident hits, expressed)
cd  <- as.data.frame(colData(dds)); grp <- paste0(cd$cultivar, cd$stage)
nc  <- counts(dds, normalized = TRUE)
pat <- c(DFR = "Dihydroflavonol 4-reductase|Dihydroflavonol-4-reductase",
         ANS = "Leucoanthocyanidin dioxygenase|Anthocyanidin synthase",
         ANR = "^Anthocyanidin reductase", LAR = "Leucoanthocyanidin reductase")
tg <- do.call(rbind, lapply(names(pat), function(e) {
  a <- ann[grepl(pat[[e]], ann$description, ignore.case = TRUE) & ann$pident >= 60 & ann$qcov >= 80 &
             ann$gene_id %in% rownames(dds), ]
  if (!nrow(a)) return(NULL)
  d30 <- rowMeans(nc[a$gene_id, grepl("30", grp), drop = FALSE])
  a <- a[d30 >= 500, ]
  if (!nrow(a)) return(NULL)
  data.frame(id = a$gene_id, enzyme = e, label = paste0(e, " ", sub("^Vfaba.Hedin2.R1.", "", a$gene_id)))
}))
tg <- tg[!duplicated(tg$id), ]
cat("Tannin-branch genes used (>=60% id, >=80% cov, mean >=500 norm. counts at 30 DAA):\n"); print(tg, row.names = FALSE)
g_res <- merge(gene_res(tg$id), tg, by = "id")

# VC1 (1g485520 = Salmon-collapsed VC1 copies)
vc1 <- grep("1g485520", rownames(dds), value = TRUE)

# ---------------------------------------------------------------- metabolite side
met$log2FC_m <- met$logFC_log10 * L2
abbr <- function(x) {                # shorten long flavan-3-ol oligomer names (ASCII only, PDF-safe)
  long <- nchar(x) > 30
  y <- x[long]
  for (r in list(c("Epigallocatechin", "EGC"), c("Gallocatechin", "GC"), c("Epicatechin", "EC"),
                 c("Epiafzelechin", "EAf"), c("alpha", "a"), c("beta", "b"), c("->", ">")))
    y <- gsub(r[1], r[2], y, ignore.case = TRUE)
  x[long] <- y
  x
}
met$name <- abbr(met$name)
drop_names <- c("Avicularin")       # imputation-floor feature (not detected in most groups)
pa  <- met[met$subclass %in% "flavan-3-ol/PA", ]
fol <- met[met$subclass %in% "flavonol" & !met$name %in% drop_names, ]

# ---------------------------------------------------------------- figure
cols <- c(QD = "#2b6cb0", TCX = "#c05621")
dot_panel <- function(rows, xlab, main, contrasts, offs = c(-0.15, 0.15), xlim = NULL, letter = "") {
  # rows: data.frame(label, section, contrast, value, sig)
  labs <- unique(rows[, c("section", "label")])
  labs <- labs[order(match(labs$section, unique(rows$section)), labs$label), ]
  # order each section by mean value
  ord <- unlist(lapply(unique(labs$section), function(s) {
    l <- labs$label[labs$section == s]
    m <- tapply(rows$value[rows$section == s], rows$label[rows$section == s], mean)
    l[order(-m[l])]
  }))
  y <- setNames(rev(seq_along(ord)), ord)
  if (is.null(xlim)) xlim <- range(c(0, rows$value), na.rm = TRUE) * 1.05
  par(mar = c(4.2, 17, 2.5, 1))
  plot(NA, xlim = xlim, ylim = c(0.5, length(ord) + 0.5), yaxt = "n", xlab = xlab, ylab = "", main = main,
       cex.main = 1, font.main = 1)
  mtext(letter, side = 3, line = 0.8, at = grconvertX(0.03, "nfc", "user"), adj = 0, font = 2, cex = 1.2)
  abline(v = 0, col = "grey40", lty = 2)
  sec_end <- cumsum(table(factor(labs$section, levels = unique(rows$section)))[unique(rows$section)])
  abline(h = length(ord) - sec_end[-length(sec_end)] + 0.5, col = "grey75")
  axis(2, at = y, labels = names(y), las = 1, cex.axis = 0.62, tick = FALSE, line = -0.6)
  sec_mid <- length(ord) - (sec_end - table(factor(labs$section, levels = unique(rows$section)))[unique(rows$section)] / 2) + 0.5
  mtext(names(sec_end), side = 2, at = sec_mid, line = 15.8, cex = 0.62, font = 2, las = 0)
  for (i in seq_along(contrasts)) {
    r <- rows[rows$contrast == contrasts[i], ]
    cl <- cols[i]
    points(r$value, y[r$label] + offs[i], pch = ifelse(r$sig, 19, 1), col = cl, cex = 0.9)
  }
}

# A: stage effect
A <- rbind(
  data.frame(section = "Genes (RNA-seq)", label = g_res$label, contrast = g_res$contrast,
             value = g_res$log2FC, sig = !is.na(g_res$padj) & g_res$padj < 0.05)[g_res$contrast %in% c("Stage_QD", "Stage_TCX"), ],
  data.frame(section = "Flavan-3-ols / PAs (LC-MS)", label = paste0(pa$name, " (", substr(pa$mode, 1, 3), ")"),
             contrast = pa$contrast, value = pa$log2FC_m, sig = pa$adj.P.Val < 0.05)[pa$contrast %in% c("Stage_QD", "Stage_TCX"), ])

# C: cultivar effect
C <- rbind(
  data.frame(section = "Tannin genes", label = g_res$label, contrast = g_res$contrast,
             value = g_res$log2FC, sig = !is.na(g_res$padj) & g_res$padj < 0.05)[g_res$contrast %in% c("Cultivar_30", "Cultivar_45"), ],
  data.frame(section = "Flavan-3-ols / PAs", label = paste0(pa$name, " (", substr(pa$mode, 1, 3), ")"),
             contrast = pa$contrast, value = pa$log2FC_m, sig = pa$adj.P.Val < 0.05)[pa$contrast %in% c("Cultivar_30", "Cultivar_45"), ],
  data.frame(section = "Flavonols", label = paste0(fol$name, " (", substr(fol$mode, 1, 3), ")"),
             contrast = fol$contrast, value = fol$log2FC_m, sig = fol$adj.P.Val < 0.05)[fol$contrast %in% c("Cultivar_30", "Cultivar_45"), ])

# B: VC1 vs vicine/convicine, log2 change relative to QD 30 DAA (mean +- SE)
stage_of <- function(g) ifelse(grepl("45", g), 45, 30)
cult_of  <- function(g) ifelse(grepl("TCX", g), "TCX", "QD")
vg <- log2(nc[vc1, ] + 1)
B_gene <- data.frame(what = "VC1 transcript", grp = grp, v = vg)
s <- grep("^(QD|TCX)(30|45)_", names(mm), value = TRUE); mg <- sub("_.*$", "", s)
stopifnot(all(c("Vicine", "7-Methylinosine") %in% mm$name))
B_met <- do.call(rbind, lapply(c(Vicine = "Vicine", Convicine = "7-Methylinosine"), function(nm)
  data.frame(what = if (nm == "Vicine") "Vicine" else "Convicine (putative)", grp = mg, v = unlist(mm[mm$name == nm, s]) * L2)))
B <- rbind(B_gene, B_met)
B$stage <- stage_of(B$grp); B$cult <- cult_of(B$grp)
Bs <- aggregate(v ~ what + cult + stage, B, function(x) c(m = mean(x), se = sd(x) / sqrt(length(x))))
Bs <- data.frame(Bs[, 1:3], m = Bs$v[, "m"], se = Bs$v[, "se"])
ref <- Bs$m[Bs$cult == "QD" & Bs$stage == 30]; names(ref) <- Bs$what[Bs$cult == "QD" & Bs$stage == 30]
Bs$rel <- Bs$m - ref[Bs$what]

write.table(rbind(cbind(panel = "A", A), cbind(panel = "C", C)), file.path(out_dir, "integration_dotplot_data.tsv"),
            sep = TAB, quote = FALSE, row.names = FALSE)
write.table(Bs, file.path(out_dir, "vc1_vicine_panel_data.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)

draw <- function() {
  layout(matrix(c(1, 2, 3, 3), 2), widths = c(1, 1.05), heights = c(1.3, 1))
  dot_panel(A, "log2 fold change, 45 vs 30 DAA", "Tannin branch, 45 vs 30 DAA",
            c("Stage_QD", "Stage_TCX"), letter = "A")
  legend("topleft", c("QD", "TCX", "BH < 0.05", "n.s."), pch = c(19, 19, 19, 1),
         col = c(cols, "grey30", "grey30"), bty = "n", cex = 0.7)

  # B
  par(mar = c(4.2, 4.5, 2.5, 1))
  wcol <- c("VC1 transcript" = "#2f855a", "Vicine" = "#6b46c1", "Convicine (putative)" = "#b83280")
  yl <- range(c(Bs$rel - Bs$se, Bs$rel + Bs$se)) + c(-0.3, 0.3)
  plot(NA, xlim = c(27, 48), ylim = yl, xaxt = "n", xlab = "Days after anthesis",
       ylab = "log2 change vs QD 30 DAA", main = "VC1 vs vicine / convicine",
       cex.main = 1, font.main = 1)
  mtext("B", side = 3, line = 0.8, at = grconvertX(0.03, "nfc", "user"), adj = 0, font = 2, cex = 1.2)
  axis(1, at = c(30, 45)); abline(h = 0, col = "grey60", lty = 2)
  for (w in names(wcol)) for (cl in c("QD", "TCX")) {
    d <- Bs[Bs$what == w & Bs$cult == cl, ]; d <- d[order(d$stage), ]
    dx <- ifelse(cl == "QD", -0.4, 0.4)
    lines(d$stage + dx, d$rel, col = wcol[w], lty = ifelse(cl == "QD", 1, 2), lwd = 2)
    arrows(d$stage + dx, d$rel - d$se, d$stage + dx, d$rel + d$se, angle = 90, code = 3, length = 0.03, col = wcol[w])
    points(d$stage + dx, d$rel, pch = ifelse(cl == "QD", 19, 17), col = wcol[w])
  }
  legend("bottomleft", c(names(wcol), "QD (solid)", "TCX (dashed)"), col = c(wcol, "grey30", "grey30"),
         lty = c(1, 1, 1, 1, 2), lwd = 2, pch = c(NA, NA, NA, 19, 17), bty = "n", cex = 0.7)

  dot_panel(C, "log2 fold change, TCX vs QD", "Cultivar effect, TCX vs QD",
            c("Cultivar_30", "Cultivar_45"), letter = "C")
  legend("bottomright", c("30 DAA", "45 DAA", "BH < 0.05", "n.s."), pch = c(19, 19, 19, 1),
         col = c(cols, "grey30", "grey30"), bty = "n", cex = 0.7)
}
png(file.path(out_dir, "integration_figure.png"), width = 3600, height = 3000, res = 300,
    type = if (capabilities("cairo")) "cairo" else "Xlib")
draw(); invisible(dev.off())
pdf(file.path(out_dir, "integration_figure.pdf"), width = 12, height = 10)
draw(); invisible(dev.off())

# ---------------------------------------------------------------- console summary
cat("\nPanel A medians (log2FC 45 vs 30):\n")
print(aggregate(value ~ section + contrast, A, median))
cat("\nPanel B (log2 vs QD30):\n"); Bs[, c("m", "se", "rel")] <- round(Bs[, c("m", "se", "rel")], 2); print(Bs, row.names = FALSE)
cat("\nPanel C medians (log2FC TCX vs QD):\n")
print(aggregate(value ~ section + contrast, C, median))
cat("\nexcluded from flavonols:", drop_names, "(imputation floor)\nfiles:", paste(list.files(out_dir), collapse = ", "), "\n")
