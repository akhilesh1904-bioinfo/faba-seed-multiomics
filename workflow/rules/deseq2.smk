# Step 2: tximport + DESeq2 (cultivar x stage)
# Add to the Snakefile with:  include: "rules/deseq2.smk"
# Uses the sample list already defined in the Snakefile (rename SAMPLES if yours differs).

rule deseq2:
    input:
        quants=expand("results/salmon/{sample}/quant.sf", sample=SAMPLES),
        samples="config/samples.tsv",
        tx2gene="results/reference/tx2gene.tsv",
        script="workflow/scripts/deseq2.R",
    output:
        dds="results/deseq2/dds.rds",
        summary="results/deseq2/de_summary.tsv",
        pca="results/deseq2/figures/pca_PC1_PC2.png",
    log:
        "logs/deseq2.log",
    conda:
        "../envs/r.yaml"
    threads: 1
    shell:
        "Rscript {input.script} {input.samples} results/salmon {input.tx2gene} "
        "results/deseq2 > {log} 2>&1"
