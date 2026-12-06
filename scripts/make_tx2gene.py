#!/usr/bin/env python3
"""Build a transcript-to-gene table from Ensembl cDNA FASTA headers.

Ensembl headers look like:
>TRANSCRIPT_ID cdna chromosome:... gene:GENE_ID gene_biotype:... transcript_biotype:...
Output: TSV with columns transcript_id, gene_id, gene_biotype (for tximport).
"""
import gzip
import sys


def main(fasta_gz: str, out_tsv: str) -> None:
    n = 0
    with gzip.open(fasta_gz, "rt") as fh, open(out_tsv, "w") as out:
        out.write("transcript_id\tgene_id\tgene_biotype\n")
        for line in fh:
            if not line.startswith(">"):
                continue
            fields = line[1:].split()
            tx = fields[0]
            tags = dict(f.split(":", 1) for f in fields[1:] if ":" in f)
            gene = tags.get("gene")
            if gene is None:
                sys.exit(f"No gene: tag in header for {tx}")
            out.write(f"{tx}\t{gene}\t{tags.get('gene_biotype', 'NA')}\n")
            n += 1
    print(f"Wrote {n} transcripts to {out_tsv}", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: make_tx2gene.py <cdna.fa.gz> <tx2gene.tsv>")
    main(sys.argv[1], sys.argv[2])
