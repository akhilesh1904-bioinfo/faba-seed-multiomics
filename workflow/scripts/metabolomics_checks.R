# Follow-up checks on Step 4 results
# Rscript workflow/scripts/metabolomics_checks.R
options(width = 200)
m <- read.delim("results/metabolomics/metabolite_matrix_log10.tsv", check.names = FALSE, quote = "")
s <- grep("^(QD|TCX)(30|45)_", names(m), value = TRUE)
grp <- sub("_.*$", "", s)
cat("floor (min value) per mode:", tapply(apply(m[, s], 1, min), m$mode, min), "\n")

cat("\n== 1. Vicine: per-replicate log10 values ==\n")
v <- m[grepl("vicin", tolower(m$name)), ]
for (i in seq_len(nrow(v))) { cat(v$name[i], "\n"); x <- sapply(split(unlist(v[i, s]), grp), identity); rownames(x) <- paste0("rep", 1:6); print(round(x, 2)) }

cat("\n== 2. Large cultivar effects at 30 DAA: per-replicate values ==\n")
for (k in c("Avicularin", "Kaempferol-3-O-glucoside", "Quercitrin", "Quercetin 3-O-glucoside", "Astragalin")) {
  r <- m[m$name == k, ]; if (!nrow(r)) next
  cat(k, "(", r$mode, ")\n"); x <- sapply(split(unlist(r[1, s]), grp), range); rownames(x) <- c("min", "max"); print(round(x, 2))
}

cat("\n== 3. Robustness of 'TCX30 / QD30 total flavonoids': drop one feature at a time ==\n")
tot_fold <- function(rows) {
  t <- log10(colSums(10^m[rows, s, drop = FALSE]))
  tt <- t.test(t[grp == "TCX30"], t[grp == "QD30"])
  c(fold = 10^unname(diff(rev(tt$estimate))), p = tt$p.value)
}
for (md in c("negative", "positive")) for (set in c("all", "flavonol")) {
  rows <- which(m$mode == md & !is.na(m$subclass) & m$subclass != "" & (set == "all" | m$subclass == "flavonol"))
  if (length(rows) < 3) next
  full <- tot_fold(rows)
  loo  <- t(sapply(rows, function(r) tot_fold(setdiff(rows, r))))
  worst <- which.min(loo[, "fold"])
  cat(sprintf("%-8s %-8s n=%2d  full fold %.2f (p %.3g) | drop-one range %.2f-%.2f; min when dropping %s (p %.3g)\n",
              md, set, length(rows), full["fold"], full["p"], min(loo[, "fold"]), max(loo[, "fold"]),
              m$name[rows[worst]], loo[worst, "p"]))
  share <- sort(rowMeans(10^m[rows, s[grp == "TCX30"]]) / sum(rowMeans(10^m[rows, s[grp == "TCX30"]])), decreasing = TRUE)
  cat("   top contributors to TCX30 total:", paste(sprintf("%s %.0f%%", substr(m$name[rows][order(-rowMeans(10^m[rows, s[grp == "TCX30"]]))][1:3], 1, 30), 100 * share[1:3]), collapse = "; "), "\n")
}

cat("\n== 4. Convicine search by mass in negative-mode MAF ([M-H]- 304.0786, [M+FA-H]- 350.0841) ==\n")
f <- "data/metabolomics/raw/m_REQ20250506210368_LC-MS_negative_reverse-phase_metabolite_profiling_v2_maf.tsv"
L <- readLines(f, warn = FALSE, encoding = "bytes")
L <- iconv(L, from = "latin1", to = "UTF-8")
P <- strsplit(gsub(intToUtf8(13), "", L), intToUtf8(9), fixed = TRUE)
h <- P[[1]]
a <- data.frame(t(sapply(P[-1], function(x) x[match(c("metabolite_identification", "mass_to_charge", "retention_time"), h)])))
names(a) <- c("metabolite_identification", "mass_to_charge", "retention_time")
mz <- as.numeric(a$mass_to_charge)
hit <- which(abs(mz - 304.0786) < 0.01 | abs(mz - 350.0841) < 0.01 | abs(mz - 303.0946) < 0.01)
print(a[hit, c("metabolite_identification", "mass_to_charge", "retention_time")])
