#!/usr/bin/env bash
# Download MTBLS12471 metadata + MAF files (per-sample REQ MAFs and the official, empty ones)
# Usage: bash workflow/scripts/download_mtbls12471.sh [out_dir]
set -euo pipefail

OUT="${1:-data/metabolomics/raw}"
BASE="https://www.ebi.ac.uk/metabolights/ws/studies/MTBLS12471/download?file="
mkdir -p "$OUT"

get() {
  local f="$1"
  if [[ -s "$OUT/$f" ]]; then echo "exists: $f"; return 0; fi
  echo "downloading: $f"
  curl -fsSL --retry 5 --retry-delay 5 -o "$OUT/$f.part" "${BASE}${f}"
  mv "$OUT/$f.part" "$OUT/$f"
}

get i_Investigation.txt
get s_MTBLS12471.txt

# assay sheets (names read from the investigation file)
for a in $(grep -oE 'a_[A-Za-z0-9_.-]+[.]txt' "$OUT/i_Investigation.txt" | sort -u); do
  get "$a"
done

for mode in negative positive; do
  get "m_REQ20250506210368_LC-MS_${mode}_reverse-phase_metabolite_profiling_v2_maf.tsv"
  get "m_MTBLS12471_LC-MS_${mode}_reverse-phase_metabolite_profiling_v2_maf.tsv"
done

echo
echo "== files =="
for f in "$OUT"/*; do
  printf '%-90s %10s bytes  %s\n' "$(basename "$f")" "$(stat -c %s "$f")" "$(file -b "$f" | cut -c1-60)"
done
echo
echo "== md5 (for the record) =="
(cd "$OUT" && md5sum m_*.tsv)
