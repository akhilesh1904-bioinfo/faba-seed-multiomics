#!/usr/bin/env Rscript
# Step 4: MTBLS12471 metabolomics -> limma, cultivar x stage
#
# Input : per-sample MAFs m_REQ20250506210368_LC-MS_{negative,positive}_..._v2_maf.tsv
#         Values are already log10 + sum-normalised (Progenesis QI pipeline in Zhao et al. 2026),
#         so they are used as-is. NO further log transform.
# Design: ~0 + group (QD30, QD45, TCX30, TCX45), n = 6 per group; each ion mode fitted separately,
#         BH adjustment then recomputed across both modes per contrast.
# Usage : Rscript workflow/scripts/metabolomics_limma.R [raw_dir] [out_dir]

suppressPackageStartupMessages(library(limma))
options(width = 200)

args    <- commandArgs(trailingOnly = TRUE)
raw_dir <- if (length(args) >= 1) args[1] else "data/metabolomics/raw"
out_dir <- if (length(args) >= 2) args[2] else "results/metabolomics"
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

TAB <- intToUtf8(9); CR <- intToUtf8(13); BOM <- intToUtf8(65279)
GROUPS <- c("QD30", "QD45", "TCX30", "TCX45")
hr <- function(x) cat("\n==== ", x, " ====\n", sep = "")

# ------------------------------------------------------------------ reading
read_tsv_raw <- function(path) {
  magic <- readBin(path, "raw", 3)
  enc <- "UTF-8"; opener <- file
  if (identical(magic[1:2], as.raw(c(0x1f, 0x8b)))) opener <- gzfile
  if (identical(magic[1:2], as.raw(c(0xff, 0xfe)))) enc <- "UTF-16LE"
  if (identical(magic[1:2], as.raw(c(0xfe, 0xff)))) enc <- "UTF-16BE"
  if (enc == "UTF-8") {
    con <- opener(path); lines <- readLines(con, warn = FALSE, encoding = "bytes"); close(con)
    if (!all(validUTF8(lines))) {           # e.g. Windows-1252 export ("Non-ISO extended-ASCII")
      bad <- sum(!validUTF8(lines))
      lines <- iconv(lines, from = "CP1252", to = "UTF-8", sub = "?")
      enc <- paste0("CP1252 (", bad, " lines re-encoded to UTF-8)")
    } else Encoding(lines) <- "UTF-8"
  } else {
    con <- opener(path, encoding = enc); lines <- readLines(con, warn = FALSE); close(con)
  }
  lines <- gsub(CR, "", lines, fixed = TRUE)
  lines <- gsub(BOM, "", lines, fixed = TRUE)
  lines <- lines[nzchar(trimws(lines))]
  parts <- strsplit(lines, TAB, fixed = TRUE)
  ncol  <- max(lengths(parts))
  parts <- lapply(parts, function(p) c(p, rep("", ncol - length(p))))  # strsplit drops trailing blanks
  m <- do.call(rbind, parts)
  hdr <- trimws(gsub('"', "", m[1, ], fixed = TRUE))
  body <- m[-1, , drop = FALSE]
  body <- gsub('^"|"$', "", body)
  list(header = hdr, body = body, encoding = enc)
}

to_num <- function(x) suppressWarnings(as.numeric(trimws(x)))

EXCLUDE_NAME <- "VS|FC|FOLD|VIP|PVAL|P[-_ .]?VALUE|MEAN|AVG|AVERAGE|STDEV|SD$|RSD|LOG2|RATIO|TREND"

parse_maf <- function(path, mode) {
  hr(paste0("Parsing ", mode, " mode: ", basename(path)))
  r <- read_tsv_raw(path)
  hdr <- r$header; body <- r$body
  cat("encoding:", r$encoding, "| rows:", nrow(body), "| columns:", length(hdr), "\n")

  numeric_frac <- apply(body, 2, function(v) { v <- trimws(v); ok <- nzchar(v); if (!any(ok)) NA else mean(!is.na(to_num(v[ok]))) })
  nonempty     <- apply(body, 2, function(v) sum(nzchar(trimws(v))))
  up <- toupper(hdr)
  is_blank <- hdr == ""
  is_qc    <- grepl("QC", up) & !is_blank
  grp_like <- grepl("(QD|TCX)", up) & grepl("(30|45)", up) & !grepl(EXCLUDE_NAME, up)
  is_samp  <- grp_like & !is_qc & !is.na(numeric_frac) & numeric_frac > 0.9

  map <- data.frame(pos = seq_along(hdr), name = ifelse(is_blank, "<blank>", hdr),
                    nonempty = nonempty, numeric_frac = round(numeric_frac, 2),
                    role = ifelse(is_blank, "blank", ifelse(is_qc, "QC", ifelse(is_samp, "sample", "annotation"))))
  cat("\nColumn map:\n"); print(map, row.names = FALSE)

  if (any(is_blank & nonempty > 0))
    cat("NOTE: blank-named columns with content at positions", which(is_blank & nonempty > 0), "- ignored\n")

  name_col <- which(hdr == "metabolite_identification")
  if (length(name_col) != 1) stop("metabolite_identification column not found exactly once")

  sn  <- hdr[is_samp]; usn <- toupper(sn)
  cultivar <- ifelse(grepl("TCX", usn), "TCX", ifelse(grepl("QD", usn), "QD", NA))
  stage    <- regmatches(usn, regexpr("(30|45)", usn))
  rep_id   <- sub("^.*[^0-9]([0-9]+)[^0-9]*$", "\\1", sn)
  samples  <- data.frame(column = sn, cultivar = cultivar, stage = stage,
                         group = paste0(cultivar, stage), rep = rep_id, mode = mode)
  tab <- table(factor(samples$group, levels = GROUPS))
  cat("\nSamples per group:\n"); print(tab)
  if (any(tab != 6) || length(sn) != 24) {
    cat("\nSample columns detected:\n"); print(samples)
    stop("Expected 24 sample columns (6 per group) in ", mode, " mode - paste this output back")
  }
  if (anyDuplicated(paste(samples$group, samples$rep)))
    cat("WARNING: replicate IDs not unique within group; cross-mode alignment will be skipped\n")

  mat <- apply(body[, is_samp, drop = FALSE], 2, to_num)
  if (!is.matrix(mat)) mat <- matrix(mat, ncol = sum(is_samp))
  colnames(mat) <- sn
  ann <- data.frame(mode = mode, row = seq_len(nrow(body)),
                    name = trimws(body[, name_col]),
                    database_identifier = if ("database_identifier" %in% hdr) body[, which(hdr == "database_identifier")[1]] else "",
                    chemical_formula = if ("chemical_formula" %in% hdr) body[, which(hdr == "chemical_formula")[1]] else "",
                    mass_to_charge = if ("mass_to_charge" %in% hdr) body[, which(hdr == "mass_to_charge")[1]] else "",
                    retention_time = if ("retention_time" %in% hdr) body[, which(hdr == "retention_time")[1]] else "",
                    stringsAsFactors = FALSE)
  ann$id <- sprintf("%s_%03d", substr(mode, 1, 3), ann$row)
  rownames(mat) <- ann$id

  # sanity checks on values
  cat("\nValue checks:\n")
  cat("  missing/non-numeric cells:", sum(is.na(mat)), "of", length(mat), "\n")
  cat("  range:", paste(signif(range(mat, na.rm = TRUE), 4), collapse = " to "),
      "| median:", signif(median(mat, na.rm = TRUE), 4), "\n")
  if (max(mat, na.rm = TRUE) > 20) cat("  WARNING: values > 20 - these may NOT be log-scale; check before trusting results\n")
  cat("  per-sample median (min-max):", paste(signif(range(apply(mat, 2, median, na.rm = TRUE)), 4), collapse = " - "), "\n")
  dupcols <- which(abs(cor(mat, use = "pairwise.complete.obs") - 1) < 1e-10 & upper.tri(diag(ncol(mat))), arr.ind = TRUE)
  if (nrow(dupcols)) { cat("  WARNING: identical sample columns:\n"); print(dupcols) }
  empty_name <- !nzchar(ann$name)
  if (any(empty_name)) cat("  rows with no metabolite name:", sum(empty_name), "(kept, labelled by id)\n")
  ann$name[empty_name] <- ann$id[empty_name]
  dn <- sum(duplicated(tolower(ann$name)))
  cat("  duplicated names within mode:", dn, "\n")
  if (any(is_qc)) {
    qc <- apply(body[, is_qc, drop = FALSE], 2, to_num)
    cat("  QC columns:", sum(is_qc), "| median within-QC SD (log10):", signif(median(apply(qc, 1, sd), na.rm = TRUE), 3),
        "vs median within-group SD:", signif(median(apply(mat, 1, function(v) mean(tapply(v, samples$group, sd)))), 3), "\n")
  }
  list(mat = mat, ann = ann, samples = samples)
}

# ------------------------------------------------------------------ classification
FLAV_SUB <- list(
  "flavan-3-ol/PA" = c("procyanidin", "prodelphinidin", "proanthocyanidin", "propelargonidin",
                       "catechin", "gallocatechin", "afzelechin", "cinchonain"),
  "anthocyanidin"  = c("cyanidin", "delphinidin", "pelargonidin", "petunidin", "malvidin", "peonidin", "anthocyan"),
  "flavanone/dihydroflavonol" = c("naringenin", "naringin", "eriodictyol", "hesperetin", "hesperidin", "taxifolin",
                       "dihydroquercetin", "dihydrokaempferol", "dihydromyricetin", "aromadendrin", "astilbin",
                       "engeletin", "sakuranetin", "pinocembrin", "pinostrobin", "liquiritigenin", "liquiritin",
                       "eriocitrin", "narirutin", "didymin", "poncirin", "flavanon"),
  "flavonol"       = c("quercetin", "quercitrin", "kaempferol", "kaempferide", "myricetin", "myricitrin", "isorhamnetin",
                       "(^|[^a-z])rutin([^a-z]|$)", "hyperoside", "hyperin", "isoquercitrin", "astragalin", "fisetin",
                       "(^|[^a-z])morin([^a-z]|$)", "galangin", "rhamnetin", "tamarixetin", "syringetin", "laricitrin",
                       "afzelin", "tiliroside", "nicotiflorin", "spiraeoside", "avicularin", "guaijaverin", "reynoutrin",
                       "juglanin", "trifolin", "quercetagetin", "patuletin", "robinetin", "flavonol"),
  "flavone"        = c("luteolin", "apigenin", "diosmetin", "diosmin", "chrysin", "tricetin", "tricin", "acacetin",
                       "genkwanin", "chrysoeriol", "vitexin", "orientin", "baicalein", "baicalin", "wogonin",
                       "tangeretin", "nobiletin", "cynaroside", "scolymoside", "saponarin", "schaftoside", "flavone"),
  "isoflavonoid"   = c("isoflav", "genistein", "genistin", "daidzein", "daidzin", "formononetin", "ononin", "biochanin",
                       "glycitein", "puerarin", "calycosin", "pratensein", "sophoricoside", "medicarpin", "maackiain",
                       "pterocarpan", "coumestrol", "wighteone", "luteone", "kievitone", "phaseollin", "glyceollin"),
  "chalcone/aurone" = c("chalcon", "phloretin", "phlorizin", "phloridzin", "butein", "aurone", "isoliquiritigenin"),
  "other flavonoid" = c("flavon", "flavan", "flavonoid")
)
classify <- function(nm) {
  x <- tolower(nm); out <- rep(NA_character_, length(x))
  for (s in names(FLAV_SUB)) {
    hit <- is.na(out) & Reduce(`|`, lapply(FLAV_SUB[[s]], function(p) grepl(p, x)))
    out[hit] <- s
  }
  # isoliquiritigenin must not fall in flavanone (liquiritigenin substring)
  out[grepl("isoliquiritigenin", x)] <- "chalcone/aurone"
  out
}

# ------------------------------------------------------------------ run
maf <- list(
  negative = file.path(raw_dir, "m_REQ20250506210368_LC-MS_negative_reverse-phase_metabolite_profiling_v2_maf.tsv"),
  positive = file.path(raw_dir, "m_REQ20250506210368_LC-MS_positive_reverse-phase_metabolite_profiling_v2_maf.tsv"))
stopifnot(all(file.exists(unlist(maf))))
dat <- lapply(names(maf), function(m) parse_maf(maf[[m]], m)); names(dat) <- names(maf)

ann_all <- do.call(rbind, lapply(dat, `[[`, "ann")); rownames(ann_all) <- ann_all$id
ann_all$subclass   <- classify(ann_all$name)
ann_all$flavonoid  <- !is.na(ann_all$subclass)
ann_all$PA         <- ann_all$subclass %in% "flavan-3-ol/PA"
ann_all$vicine_grp <- grepl("vicin|uramil", tolower(ann_all$name))

hr("Feature overview")
cat("features: negative", nrow(dat$negative$mat), "| positive", nrow(dat$positive$mat), "| total", nrow(ann_all), "\n")
cat("names present in both modes:", length(intersect(tolower(dat$negative$ann$name), tolower(dat$positive$ann$name))), "\n")
print(table(subclass = ann_all$subclass, mode = ann_all$mode, useNA = "no"))

# sample sheet + cross-mode alignment
ss <- do.call(rbind, lapply(dat, `[[`, "samples"))
write.table(ss, file.path(out_dir, "sample_sheet.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)
key <- lapply(dat, function(d) paste(d$samples$group, d$samples$rep))
aligned <- setequal(key$negative, key$positive) && !anyDuplicated(key$negative)
cat("\nNeg/pos sample keys (group+rep) align:", aligned, "\n")
cat("Example column names - neg:", paste(head(dat$negative$samples$column, 3), collapse = ", "),
    "| pos:", paste(head(dat$positive$samples$column, 3), collapse = ", "), "\n")

# full parsed matrix
long_mat <- do.call(rbind, lapply(dat, function(d) {
  m <- d$mat; colnames(m) <- paste(d$samples$group, d$samples$rep, sep = "_"); m }))
if (aligned) {
  write.table(data.frame(ann_all[rownames(long_mat), c("id", "mode", "name", "subclass")], long_mat, check.names = FALSE),
              file.path(out_dir, "metabolite_matrix_log10.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)
}

# ------------------------------------------------------------------ PCA
hr("PCA (per mode, centred + unit-variance scaled)")
png_open <- function(f, w = 1600, h = 800) png(f, width = w, height = h, res = 150,
                                               type = if (capabilities("cairo")) "cairo" else "Xlib")
cols <- c(QD30 = "#9ecae1", QD45 = "#08519c", TCX30 = "#fdae6b", TCX45 = "#a63603")
ok_png <- tryCatch({ png_open(file.path(fig_dir, "pca.png")); TRUE }, error = function(e) FALSE)
if (ok_png) par(mfrow = c(1, 2))
pca_var <- list()
for (m in names(dat)) {
  x <- dat[[m]]$mat; x <- x[apply(x, 1, sd) > 0, ]
  p <- prcomp(t(x), center = TRUE, scale. = TRUE)
  ve <- round(100 * p$sdev^2 / sum(p$sdev^2), 1)
  pca_var[[m]] <- data.frame(mode = m, PC = paste0("PC", 1:4), pct = ve[1:4])
  g <- dat[[m]]$samples$group
  cat(m, ": PC1", ve[1], "% | PC2", ve[2], "% | PC3", ve[3], "%\n")
  agg <- aggregate(p$x[, 1:3], list(group = g), mean); agg[, -1] <- round(agg[, -1], 1)
  print(agg, row.names = FALSE)
  if (ok_png) {
    plot(p$x[, 1], p$x[, 2], col = cols[g], pch = 19, cex = 1.4,
         xlab = paste0("PC1 (", ve[1], "%)"), ylab = paste0("PC2 (", ve[2], "%)"), main = paste(m, "mode"))
    legend("topright", legend = names(cols), col = cols, pch = 19, bty = "n", cex = 0.8)
  }
}
if (ok_png) invisible(dev.off())
write.table(do.call(rbind, pca_var), file.path(out_dir, "pca_variance.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)

# ------------------------------------------------------------------ limma
CONTRASTS <- c(
  Stage_QD          = "QD45 - QD30",
  Stage_TCX         = "TCX45 - TCX30",
  Stage_avg         = "(QD45 + TCX45 - QD30 - TCX30)/2",
  Cultivar_30       = "TCX30 - QD30",
  Cultivar_45       = "TCX45 - QD45",
  Cultivar_avg      = "(TCX30 + TCX45 - QD30 - QD45)/2",
  Interaction       = "(TCX45 - TCX30) - (QD45 - QD30)")

fit_mode <- function(d) {
  g <- factor(d$samples$group, levels = GROUPS)
  design <- model.matrix(~ 0 + g); colnames(design) <- GROUPS
  fit <- lmFit(d$mat, design)
  cm  <- makeContrasts(contrasts = CONTRASTS, levels = design); colnames(cm) <- names(CONTRASTS)
  fit2 <- eBayes(contrasts.fit(fit, cm), trend = TRUE, robust = TRUE)
  list(fit = fit2, design = design, cm = cm, group = g)
}
fits <- lapply(dat, fit_mode)

res <- do.call(rbind, lapply(names(CONTRASTS), function(cn) {
  do.call(rbind, lapply(names(fits), function(m) {
    tt <- topTable(fits[[m]]$fit, coef = cn, number = Inf, sort.by = "none")
    data.frame(contrast = cn, id = rownames(tt), logFC_log10 = tt$logFC, AveExpr = tt$AveExpr,
               t = tt$t, P.Value = tt$P.Value, stringsAsFactors = FALSE)
  }))
}))
res$adj.P.Val   <- ave(res$P.Value, res$contrast, FUN = function(p) p.adjust(p, "BH"))  # BH across both modes
res$fold        <- 10^res$logFC_log10
res$log2FC      <- res$logFC_log10 * log2(10)
res <- cbind(res, ann_all[res$id, c("mode", "name", "subclass", "flavonoid", "PA", "vicine_grp")])
res$sig <- ifelse(res$adj.P.Val < 0.05, ifelse(res$logFC_log10 > 0, "up", "down"), "ns")
write.table(res, file.path(out_dir, "limma_all_contrasts.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)

hr("Differential metabolites (BH < 0.05 across both modes; 'FC2' = also >= 2-fold)")
summ <- do.call(rbind, lapply(split(res, res$contrast), function(r) {
  f2 <- abs(r$logFC_log10) >= log10(2)
  data.frame(contrast = r$contrast[1],
             up = sum(r$sig == "up"), down = sum(r$sig == "down"),
             up_FC2 = sum(r$sig == "up" & f2), down_FC2 = sum(r$sig == "down" & f2),
             flav_n = sum(r$flavonoid), flav_up = sum(r$sig == "up" & r$flavonoid), flav_down = sum(r$sig == "down" & r$flavonoid),
             PA_n = sum(r$PA), PA_up = sum(r$sig == "up" & r$PA), PA_down = sum(r$sig == "down" & r$PA))
}))
summ <- summ[match(names(CONTRASTS), summ$contrast), ]
print(summ, row.names = FALSE)
write.table(summ, file.path(out_dir, "dam_summary.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)
cat("Paper (OPLS-DA VIP>1 + t-test p<0.05): 408 DAMs TCX45vs30, 374 QD45vs30 - from 868 metabolites, not comparable 1:1\n")

# ------------------------------------------------------------------ flavonoid detail
hr("Flavonoids: per-metabolite stage and cultivar effects (log10 FC; * = BH<0.05)")
fl <- res[res$flavonoid, ]
wide <- reshape(fl[, c("id", "contrast", "logFC_log10", "adj.P.Val")], idvar = "id", timevar = "contrast", direction = "wide")
wide <- cbind(ann_all[wide$id, c("mode", "name", "subclass")], wide[, -1])
star <- function(fc, p) sprintf("%6.2f%s", fc, ifelse(p < 0.05, "*", " "))
show <- data.frame(subclass = wide$subclass, mode = substr(wide$mode, 1, 3), name = substr(wide$name, 1, 45),
                   St_QD = star(wide$logFC_log10.Stage_QD, wide$adj.P.Val.Stage_QD),
                   St_TCX = star(wide$logFC_log10.Stage_TCX, wide$adj.P.Val.Stage_TCX),
                   Cv_30 = star(wide$logFC_log10.Cultivar_30, wide$adj.P.Val.Cultivar_30),
                   Cv_45 = star(wide$logFC_log10.Cultivar_45, wide$adj.P.Val.Cultivar_45),
                   Int = star(wide$logFC_log10.Interaction, wide$adj.P.Val.Interaction))
show <- show[order(show$subclass, show$St_QD), ]
print(show, row.names = FALSE, right = FALSE)
write.table(wide, file.path(out_dir, "flavonoid_results.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)

hr("Paper's named flavonoids")
named <- c("pelargonidin", "luteolin", "myricetin", "epicatechin", "kaempferol", "quercetin")
for (k in named) {
  h <- show[grepl(k, tolower(show$name)), ]
  cat(sprintf("%-13s %d feature(s); stage down in QD: %d, in TCX: %d\n", k, nrow(h),
              sum(grepl("[*]", h$St_QD) & grepl("-", h$St_QD)), sum(grepl("[*]", h$St_TCX) & grepl("-", h$St_TCX))))
}

# subclass medians + sign counts
hr("Subclass summary: median log10FC and n down/up (BH<0.05)")
sub_sum <- do.call(rbind, lapply(split(fl, list(fl$subclass, fl$contrast), drop = TRUE), function(r)
  data.frame(subclass = r$subclass[1], contrast = r$contrast[1], n = nrow(r),
             median_log10FC = round(median(r$logFC_log10), 2),
             down = sum(r$sig == "down"), up = sum(r$sig == "up"))))
sub_sum <- sub_sum[sub_sum$contrast %in% c("Stage_QD", "Stage_TCX", "Cultivar_30", "Cultivar_45", "Interaction"), ]
sub_sum <- sub_sum[order(sub_sum$subclass, match(sub_sum$contrast, names(CONTRASTS))), ]
print(sub_sum, row.names = FALSE)
write.table(sub_sum, file.path(out_dir, "flavonoid_subclass_summary.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)

# ------------------------------------------------------------------ set-level tests
hr("Set-level tests: limma::fry (self-contained; direction + p per mode)")
sets_for <- function(m) {
  a <- ann_all[ann_all$mode == m, ]
  s <- list(all_flavonoids = a$id[a$flavonoid], PA_flavan3ols = a$id[a$PA],
            flavonols = a$id[a$subclass %in% "flavonol"], vicine_convicine = a$id[a$vicine_grp])
  s[lengths(s) >= 1]
}
fry_out <- list()
for (m in names(fits)) {
  d <- dat[[m]]; f <- fits[[m]]
  for (cn in names(CONTRASTS)) {
    fr <- fry(d$mat, index = sets_for(m), design = f$design, contrast = f$cm[, cn])
    fry_out[[length(fry_out) + 1]] <- data.frame(mode = m, contrast = cn, set = rownames(fr),
                                                 n = fr$NGenes, direction = fr$Direction, p = signif(fr$PValue, 3))
  }
}
fry_df <- do.call(rbind, fry_out)
fry_df <- fry_df[fry_df$contrast %in% c("Stage_QD", "Stage_TCX", "Cultivar_30", "Cultivar_45", "Interaction"), ]
print(fry_df[order(fry_df$set, fry_df$mode), ], row.names = FALSE)
write.table(fry_df, file.path(out_dir, "fry_set_tests.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)

# total class abundance (share of sum-normalised signal), per mode
hr("Total class signal per mode: log10(sum of 10^x), classical t on group means")
tot_rows <- list()
for (m in names(dat)) {
  d <- dat[[m]]; a <- ann_all[ann_all$mode == m, ]
  sets <- sets_for(m)
  tot <- t(sapply(sets, function(ids) log10(colSums(10^d$mat[ids, , drop = FALSE]))))
  if (!is.matrix(tot)) tot <- matrix(tot, nrow = 1, dimnames = list(names(sets), colnames(d$mat)))
  f <- contrasts.fit(lmFit(tot, fits[[m]]$design), fits[[m]]$cm)
  for (cn in names(CONTRASTS)) {
    tstat <- f$coefficients[, cn] / (f$stdev.unscaled[, cn] * f$sigma)
    p <- 2 * pt(-abs(tstat), df = f$df.residual)
    tot_rows[[length(tot_rows) + 1]] <- data.frame(mode = m, set = rownames(tot), contrast = cn,
                                                   log10FC = round(f$coefficients[, cn], 3),
                                                   fold = round(10^f$coefficients[, cn], 3), p = signif(p, 3))
  }
  gm <- sapply(GROUPS, function(gr) rowMeans(tot[, d$samples$group == gr, drop = FALSE]))
  if (!is.matrix(gm)) gm <- matrix(gm, nrow = 1, dimnames = list(rownames(tot), GROUPS))
  cat(m, "- group means of log10 total:\n"); print(round(gm, 3))
}
tot_df <- do.call(rbind, tot_rows)
tot_show <- tot_df[tot_df$contrast %in% c("Stage_QD", "Stage_TCX", "Cultivar_30", "Cultivar_45", "Interaction"), ]
print(tot_show[order(tot_show$set, tot_show$mode), ], row.names = FALSE)
write.table(tot_df, file.path(out_dir, "class_totals_tests.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)
cat("Paper section 3.1: TCX 2.3-9.1x more total flavonoids than QD; section 3.5: QD higher at 30 DAA\n")

# ------------------------------------------------------------------ vicine
hr("Vicine / convicine")
vic <- ann_all$id[ann_all$vicine_grp]
if (!length(vic)) cat("no vicine/convicine features found by name\n")
for (id in vic) {
  m <- ann_all[id, "mode"]; d <- dat[[m]]
  v <- d$mat[id, ]
  cat("\n", ann_all[id, "name"], " (", m, ", id ", id, ", m/z ", ann_all[id, "mass_to_charge"],
      ", RT ", ann_all[id, "retention_time"], ")\n", sep = "")
  print(round(rbind(mean_log10 = tapply(v, d$samples$group, mean)[GROUPS],
                    sd = tapply(v, d$samples$group, sd)[GROUPS]), 3))
  r <- res[res$id == id, c("contrast", "logFC_log10", "fold", "P.Value", "adj.P.Val")]
  r[, -1] <- signif(r[, -1], 3); print(r, row.names = FALSE)
}
if (length(vic)) write.table(res[res$id %in% vic, ], file.path(out_dir, "vicine_results.tsv"), sep = TAB, quote = FALSE, row.names = FALSE)

# ------------------------------------------------------------------ figure: flavonoid stage effects
ok_png <- tryCatch({ png_open(file.path(fig_dir, "flavonoid_stage_log10fc.png"), 1600, 1000); TRUE }, error = function(e) FALSE)
if (ok_png) {
  w <- wide[order(wide$subclass, wide$logFC_log10.Stage_QD), ]
  par(mar = c(5, 4, 3, 1))
  y <- seq_len(nrow(w))
  plot(w$logFC_log10.Stage_QD, y, pch = 19, col = "#08519c", yaxt = "n", ylab = "",
       xlim = range(c(w$logFC_log10.Stage_QD, w$logFC_log10.Stage_TCX), na.rm = TRUE),
       xlab = "log10 fold change, 45 vs 30 DAA", main = "Annotated flavonoids: stage effect (blue QD, red TCX)")
  points(w$logFC_log10.Stage_TCX, y, pch = 17, col = "#a63603")
  abline(v = 0, lty = 2)
  sc <- rle(w$subclass); ends <- cumsum(sc$lengths)
  abline(h = ends[-length(ends)] + 0.5, col = "grey70")
  text(par("usr")[1], ends - sc$lengths / 2 + 0.5, sc$values, adj = 0, cex = 0.7, col = "grey30")
  invisible(dev.off())
}

hr("Done")
cat("outputs in", out_dir, ":", paste(list.files(out_dir), collapse = ", "), "\n")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
