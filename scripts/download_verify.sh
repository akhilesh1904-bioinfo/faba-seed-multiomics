#!/usr/bin/env bash
# Robust download: resumes after dropped connections, retries, verifies md5,
# and only moves the file into place once it is complete and correct.
# usage: download_verify.sh <url> <md5> <output>
set -uo pipefail
url=$1; md5=$2; out=$3
part="data/partial/$(basename "$out").part"
mkdir -p data/partial "$(dirname "$out")"

ok=0
for i in $(seq 1 30); do
  if wget -c --tries=1 --timeout=60 --read-timeout=120 -nv -O "$part" "$url"; then
    ok=1; break
  fi
  echo "attempt $i failed (wget exit $?); resuming in 20 s" >&2
  sleep 20
done
[ "$ok" -eq 1 ] || { echo "giving up after 30 attempts; partial file kept: $part" >&2; exit 1; }

if echo "$md5  $part" | md5sum -c -; then
  mv "$part" "$out"
else
  echo "md5 mismatch; deleting $part so the next run starts clean" >&2
  rm -f "$part"; exit 1
fi
