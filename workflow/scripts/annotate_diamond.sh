#!/usr/bin/env bash
# Step 3a: functional annotation of Hedin/2 proteins by DIAMOND search against Swiss-Prot
#
# Usage (from the project root, in the faba-r env):
#   bash workflow/scripts/annotate_diamond.sh [threads]
#
# Downloads (once) into resources/annotation/:
#   Hedin/2 proteins from Ensembl Plants, Swiss-Prot from UniProt (~90 MB)
# Writes into results/annotation/:
#   hedin2_vs_sprot.tsv   top 5 hits per protein (e-value <= 1e-5)
#   protein2gene.tsv      protein ID -> gene ID (from the Ensembl FASTA headers)
set -euo pipefail

THREADS="${1:-12}"
REF=resources/annotation
OUT=results/annotation
mkdir -p "$REF" "$OUT"

PEP_URL="https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/fasta/vicia_faba/pep/Vicia_faba.Hedin2_genome_v1.pep.all.fa.gz"
SPROT_URL="https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz"
PEP="$REF/hedin2.pep.fa.gz"
SPROT="$REF/uniprot_sprot.fasta.gz"

fetch () {  # resumable download, then integrity check
  local url="$1" dest="$2"
  if [ -s "$dest" ] && gzip -t "$dest" 2>/dev/null; then
    echo "[ok] $dest already present"; return
  fi
  echo "[download] $url"
  wget -c -q --show-progress -O "$dest.part" "$url"
  gzip -t "$dest.part"
  mv "$dest.part" "$dest"
}

fetch "$PEP_URL" "$PEP"
fetch "$SPROT_URL" "$SPROT"
echo "[info] Hedin/2 proteins: $(zcat "$PEP" | grep -c '>')"
echo "[info] Swiss-Prot entries: $(zcat "$SPROT" | grep -c '>')"

# protein -> gene from Ensembl headers (">ID pep ... gene:GENEID ...")
zcat "$PEP" | grep '>' | awk '{
  id = substr($1, 2); g = "";
  for (i = 2; i <= NF; i++) if ($i ~ /^gene:/) g = substr($i, 6);
  print id "\t" g }' > "$OUT/protein2gene.tsv"

if [ ! -s "$REF/sprot.dmnd" ]; then
  diamond makedb --in "$SPROT" -d "$REF/sprot" --threads "$THREADS" --quiet
fi

if [ ! -s "$OUT/hedin2_vs_sprot.tsv" ]; then
  diamond blastp \
    --query "$PEP" --db "$REF/sprot" \
    --out "$OUT/hedin2_vs_sprot.tsv.part" \
    --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp evalue bitscore stitle \
    --sensitive --evalue 1e-5 --max-target-seqs 5 \
    --threads "$THREADS"
  mv "$OUT/hedin2_vs_sprot.tsv.part" "$OUT/hedin2_vs_sprot.tsv"
fi

echo "[info] proteins with >=1 hit: $(cut -f1 "$OUT/hedin2_vs_sprot.tsv" | sort -u | wc -l)"
echo "[done] next: Rscript workflow/scripts/annotate_genes.R"
