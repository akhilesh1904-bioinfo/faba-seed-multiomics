h <- read.delim("results/annotation/hedin2_vs_sprot.tsv", header = FALSE, quote = "")
h <- h[grepl("GN=(TT8|TT2|TTG1|AN1|AN11|MYBPA1|MYBPA2|PAP1)( |$)", h$V10), ]
h$gene <- sub("[.][0-9]+$", "", sub("^cds:", "", h$V1))
h$hit  <- sub(" .*$", "", sub("^.* GN=", "", h$V10))
h <- h[order(h$gene, -h$V9), ]
h <- h[!duplicated(h$gene), ]
q  <- read.delim("results/annotation/de_stage45v30_QD_annotated.tsv", quote = "")
tc <- read.delim("results/annotation/de_stage45v30_TCX_annotated.tsv", quote = "")
iq <- match(h$gene, q$gene_id); it <- match(h$gene, tc$gene_id)
out <- data.frame(gene = sub("Vfaba.Hedin2.R1.", "", h$gene, fixed = TRUE),
                  hit = h$hit, id = round(h$V3),
                  best = substr(q$description[iq], 1, 30),
                  baseMean = round(q$baseMean[iq]),
                  lfc_QD = round(q$log2FC[iq], 2), padj_QD = signif(q$padj[iq], 2),
                  lfc_TCX = round(tc$log2FC[it], 2), padj_TCX = signif(tc$padj[it], 2))
print(out[order(out$hit, -out$id), ], row.names = FALSE)
