#!/usr/bin/env bash
# Download per-sample metabolite tables for MetaboLights MTBLS12471.
#
# NOTE: the study's official MAF files (m_MTBLS12471_*_maf.tsv) have EMPTY sample
# columns. The per-sample values are in the earlier, unreferenced files
# m_REQ20250506210368_*_maf.tsv, which are downloaded here. Values appear to be
# log-transformed already; the header has 3 blank columns before the samples.
set -euo pipefail

OUT=data/metabolomics
mkdir -p "$OUT"
BASE="https://www.ebi.ac.uk/metabolights/ws/studies/MTBLS12471/download?file="

for f in \
  m_REQ20250506210368_LC-MS_negative_reverse-phase_metabolite_profiling_v2_maf.tsv \
  m_REQ20250506210368_LC-MS_positive_reverse-phase_metabolite_profiling_v2_maf.tsv \
  s_MTBLS12471.txt \
  i_Investigation.txt
do
  echo "Downloading $f"
  wget -q -O "$OUT/$f" "${BASE}${f}"
done

echo "Rows per metabolite table (excluding header):"
for f in "$OUT"/m_REQ*.tsv; do
  echo "  $(basename "$f"): $(($(wc -l < "$f") - 1))"
done
