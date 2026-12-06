options(width = 200)
r <- read.delim("results/metabolomics/limma_all_contrasts.tsv", quote = "")
x <- r[r$name %in% c("7-Methylinosine", "Vicine"), c("name", "contrast", "logFC_log10", "fold", "P.Value", "adj.P.Val")]
x[, 3:6] <- signif(x[, 3:6], 3)
print(x[order(x$name), ], row.names = FALSE)
m <- read.delim("results/metabolomics/metabolite_matrix_log10.tsv", check.names = FALSE, quote = "")
s <- grep("^(QD|TCX)(30|45)_", names(m), value = TRUE); g <- sub("_.*$", "", s)
for (k in c("7-Methylinosine", "Vicine")) {
  v <- unlist(m[m$name == k, s]); y <- sapply(split(v, g), identity); rownames(y) <- paste0("rep", 1:6)
  cat(k, "\n"); print(round(y, 2))
}
vc <- unlist(m[m$name == "Vicine", s]) - unlist(m[m$name == "7-Methylinosine", s])
cat("log10 vicine/convicine ratio by group:\n"); print(round(tapply(vc, g, mean), 2))
cat("correlation vicine vs convicine across 24 samples:", round(cor(unlist(m[m$name == "Vicine", s]), unlist(m[m$name == "7-Methylinosine", s])), 2), "\n")
