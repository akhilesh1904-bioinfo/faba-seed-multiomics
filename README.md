# Faba bean seed development: an independent multi-omics reanalysis

Independent reanalysis of the public RNA-seq and LC-MS metabolomics data from
Zhao et al. (2026), *Plant Gene* 45:100554, which compared developing seeds of a
vegetable-type (QD) and a grain-type (TCX) faba bean cultivar at 30 and 45 days
after anthesis (DAA).

The goals were to:

1. reproduce the paper's main claims using a different reference genome and pipeline,
2. test a contradictory claim in the paper directly,
3. integrate gene expression with metabolite levels, and
4. extend the analysis to vicine and convicine (the anti-nutrients behind favism), which the paper does not discuss.

![Integration figure](docs/integration_figure.png)

**Figure.**
- **(A)** Proanthocyanidin (condensed tannin) branch, 45 vs 30 DAA. Structural genes (RNA-seq) are shown above flavan-3-ol/proanthocyanidin metabolites (LC-MS).
- **(B)** VC1 transcript compared with vicine and putative convicine, as log2 change relative to QD at 30 DAA (mean ± SE).
- **(C)** Cultivar effect (TCX vs QD) at 30 and 45 DAA for tannin genes, tannin metabolites and flavonol glycosides.

Filled points are BH-adjusted p < 0.05. RNA (n = 4) and metabolite (n = 6) samples are not paired, so the comparison is between group means. Abbreviations: EC = epicatechin, GC = gallocatechin, EGC = epigallocatechin, EAf = epiafzelechin.

---

## Key findings

**1. The paper's transcriptome results reproduce closely on a different reference.**
Salmon on the Hedin/2 gene models gave stage DEG counts close to the paper's (padj < 0.05, |log2FC| ≥ 1). The paper used HISAT2/StringTie on the Tiffany assembly.

| Contrast | Up | Down | Paper up | Paper down |
|---|---|---|---|---|
| QD, 45 vs 30 DAA | 2,890 | 4,009 | 2,642 | 3,410 |
| TCX, 45 vs 30 DAA | 2,274 | 3,599 | 2,374 | 3,532 |

A cultivar × stage interaction model, which the paper did not fit, found 696 genes whose developmental response differs between cultivars. The cultivar differences grow from about 2,100 to 3,200 genes between 30 and 45 DAA.

**2. The tannin pathway switches off, and genes and metabolites agree on how strongly.**
- **Genes:** the core proanthocyanidin genes fall about 250–1,000-fold from 30 to 45 DAA (LAR −8.9/−10.2 log2, ANR −8.3/−6.0, ANS −8.7/−7.0, DFR −7.8/−8.4 in QD/TCX). PAL, C4H and most 4CL copies also fall, so the whole pathway shuts down, not just its last steps.
- **Metabolites:** all 11 flavan-3-ol/proanthocyanidin metabolites decline in both cultivars, by a median of about 900-fold. Of 44 annotated flavonoids, 39 (QD) and 43 (TCX) decline and none increase. All six flavonoids the paper names reproduce.

**3. The paper's cultivar claim is only partly supported.**
The paper says in one place (section 3.1) that TCX has 2.3–9.1× more flavonoids than QD, and in another (section 3.5) that QD is higher at 30 DAA.
- **Flavonol glycosides:** TCX has about 3–4× more at 30 DAA (Welch p = 0.02 in positive mode). The result holds when any single compound is left out.
- **Total flavonoids:** the difference is weak (1.8–2.0×, p = 0.05–0.10) and is dominated by two flavone C-glycosides.
- **Tannins:** no cultivar difference in the metabolites, even though TCX has 2–3× more ANR/LAR transcript at 30 DAA.
- **At 45 DAA:** no cultivar difference in any of these classes.

So section 3.1 holds for flavonol glycosides at 30 DAA, and section 3.5 is not supported.

**4. VC1 switches off while vicine and convicine keep accumulating.**
- **VC1:** VC1, the GTP cyclohydrolase II that starts vicine/convicine biosynthesis (Björnsdotter et al. 2021), is highly expressed at 30 DAA (~1,400 TPM). It falls 32–75-fold by 45 DAA.
- **Vicine and convicine:** both rise over the same period. Vicine increases 2.7× in TCX; putative convicine increases 2.6× in QD and 4.0× in TCX.
- **Interpretation:** this fits synthesis in the seed coat early in seed filling, followed by transport into the growing embryo and storage there.
- **Cultivar difference:** VC1 does not differ between cultivars, yet TCX has about 3× less vicine at 30 DAA. That difference must lie in timing, transport or tissue composition, not in VC1 transcript levels.
- **Contrast with riboflavin genes:** a housekeeping RIBA1-like gene stays flat across all groups, while several riboflavin-pathway-annotated genes (PYRD-, PYRR-like) fall together with VC1. These are candidates for the still-unknown later steps of vicine biosynthesis.

**5. A metabolite feature in the deposited data appears to be convicine, not 7-methylinosine.**
- **Evidence:** the feature is −2.0 ppm from convicine [M−H]⁻ (m/z 304.0786), the same mass error as vicine (−2.1 ppm). 7-methylinosine would appear at m/z 281.089.
- **Behaviour:** it elutes next to vicine and correlates with it at r = 0.92 across the 24 samples.
- **Status:** putative identification, by accurate mass and retention time only.

---

## Caveats

- **Tissue composition:** the RNA and metabolites appear to come from whole seeds. Tannins and VC1 are mainly made in the seed coat, which shrinks as a proportion of the seed as the cotyledons fill. Part of each decline may therefore be dilution, which normalisation cannot remove.
- **Unpaired samples:** RNA and metabolite samples cannot be matched, so the integration is at group level only. Gene–metabolite correlations across individual samples are not possible.
- **Merged VC1 copies:** Salmon collapsed the three identical VC1 copies in Hedin/2 (1g485480, 1g485520, 1g485560) into one transcript, so the VC1 signal is their combined total.
- **Imputed minimum values:** the deposited metabolomics data were min-value imputed. Compounds sitting at the floor give inflated or lower-bound fold changes, so single-compound folds for flavonol glycosides should not be quoted. Avicularin was excluded from the figure for this reason.
- **Developmental spread within groups:** both TCX 30 DAA groups contain samples that look developmentally ahead of the rest. That's four of six metabolite samples and one of four RNA samples (TCX30d3). No samples were removed.
- **Two time points:** with only two stages, transcription-factor timing cannot be resolved. The MBW regulators (TTG1, TT8-like) fall only 2–3-fold while their target genes fall 250–1,000-fold.

---

## Data

| Data | Accession | Notes |
|---|---|---|
| RNA-seq | [PRJNA1259150](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1259150) | 16 samples (2 cultivars × 2 stages × 4), PE150, NovaSeq 6000 |
| Metabolomics | [MTBLS12471](https://www.ebi.ac.uk/metabolights/MTBLS12471) | 24 samples (× 6) + 4 pooled QC, UHPLC-Q Exactive HF-X, ESI− and ESI+ |
| Reference | Hedin/2 gene models, [Ensembl Plants](https://plants.ensembl.org/Vicia_faba) | cDNA for Salmon, proteins for DIAMOND |

The official MetaboLights MAF files have empty sample columns. The per-sample values are in the
unreferenced `m_REQ20250506210368_LC-MS_{negative,positive}_..._v2_maf.tsv` files, which this
pipeline downloads and parses. Those files contain blank columns, columns in a different order,
and a Windows-1252-encoded negative-mode file.

---

## Methods

| Step | Tools | Output |
|---|---|---|
| 1. Reads → quantification | Snakemake; ENA download (resumable, md5-checked); fastp; Salmon (Hedin/2 cDNA, k = 31, `--gcBias --seqBias`); MultiQC | `results/salmon`, `results/multiqc` |
| 2. Differential expression | tximport; DESeq2, `~ cultivar + stage + cultivar:stage`; filter ≥ 10 counts in ≥ 4 samples (21,040 genes) | `results/deseq2` |
| 3. Annotation | DIAMOND `--sensitive` vs Swiss-Prot; flavonoid and regulator gene search | `results/annotation` |
| 4. Metabolomics | limma, `~ 0 + group`, robust trended eBayes, per ion mode, BH across both modes; `fry` set tests; robustness checks | `results/metabolomics` |
| 5. VC1 | Lookup of published Hedin/2 VC1 gene IDs; DESeq2 contrasts | console + `results/integration` |
| 6. Integration | Group-level figure (base R) | `results/integration` |

All 16 RNA-seq samples passed QC (Salmon mapping 74–85%; library type IU). Metabolomics technical precision is high: the median SD of the pooled QC samples is 0.008–0.015 log10, compared with 0.18–0.23 within biological groups.

---

## Reproduce

Runs on a laptop (tested on WSL2 Ubuntu 24.04, 8 cores, 24 GB RAM). The RNA-seq FASTQs total about 56 GB.

```bash
# Step 1: reads -> Salmon -> MultiQC
conda activate faba
snakemake --cores 8

# Steps 2-6 (conda env faba-r: DESeq2, tximport, limma, DIAMOND)
conda activate faba-r
Rscript workflow/scripts/deseq2.R
bash    workflow/scripts/annotate_diamond.sh
Rscript workflow/scripts/annotate_genes.R
Rscript workflow/scripts/find_regulators.R

bash    workflow/scripts/download_mtbls12471.sh
Rscript workflow/scripts/metabolomics_limma.R
Rscript workflow/scripts/metabolomics_checks.R
Rscript workflow/scripts/convicine_check.R

Rscript workflow/scripts/vc1_expression.R
Rscript workflow/scripts/integration_figure.R
```

Planned: Snakemake rules for steps 2–6, and a co-expression search seeded on VC1 to look for candidate genes for the later steps of vicine biosynthesis.

---

## References

- Zhao N, et al. (2026). Comparative metabolomic and transcriptomic analysis reveals regulatory networks underlying flavonoid accumulation in developing seeds of vegetable- and grain-type faba bean (*Vicia faba* L.). *Plant Gene* 45:100554. doi:10.1016/j.plgene.2025.100554
- Björnsdotter E, et al. (2021). VC1 catalyses a key step in the biosynthesis of vicine in faba bean. *Nature Plants* 7:923–931. doi:10.1038/s41477-021-00950-w
- Ugwuanyi S, et al. (2025). Multiple copy number variants of *VC1* gene reveal single-copy expression as a key determinant of vicine content. *Front. Plant Sci.* 16:1565210. doi:10.3389/fpls.2025.1565210
- Jayakodi M, et al. (2023). The giant diploid faba genome unlocks variation in a global protein crop. *Nature* 615:652–659. doi:10.1038/s41586-023-05791-5

---

Akhilesh Naik · MSc Bioinformatics, University of Liverpool · [github.com/akhilesh1904-bioinfo](https://github.com/akhilesh1904-bioinfo)
