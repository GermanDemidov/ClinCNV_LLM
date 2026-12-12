#!/bin/bash
# 1 kb bin coverage of 1000G 30x CRAMs for chosen chromosomes, streamed over HTTPS
# (mosdepth reads only those chromosomes through the CRAM index). Resumable.
# usage: kg_wgs_coverage.sh samples.txt urls.tsv bins.bed ref.fa outdir "chr1 chr2 chr3" [threads]
set -euo pipefail
samples=$1; urls=$2; bins=$3; ref=$4; out=$5; chroms=$6; t=${7:-1}
mkdir -p "$out"; export REF_PATH=/nonexistent  # never fetch references from EBI
for s in $(cat "$samples"); do
  [ -f "$out/$s.cov" ] && continue
  u=$(awk -F'\t' -v s="$s" '$1==s{print $2}' "$urls")
  [ -z "$u" ] && { echo "$s: no CRAM" >&2; continue; }
  tmp=$(mktemp -d "$out/tmp.XXXX"); t0=$SECONDS
  curl -sSf -o "$tmp/x.crai" "$u.crai"
  for c in $chroms; do
    awk -F'\t' -v c="$c" '$1==c{print $1"\t"$2"\t"$3}' "$bins" > "$tmp/$c.bed"
    for try in 1 2 3; do
      mosdepth -n -x -Q 5 -t "$t" -c "$c" -b "$tmp/$c.bed" -f "$ref" "$tmp/$c" "$u##idx##$tmp/x.crai" && break
      sleep $((10*try))
    done
    zcat "$tmp/$c.regions.bed.gz" >> "$tmp/all.cov"
  done
  mv "$tmp/all.cov" "$out/$s.cov"; rm -rf "$tmp"
  echo -e "$s\t$((SECONDS-t0)) s"
done
