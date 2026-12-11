#!/usr/bin/env bash
# Lift GWAS summary statistics to another assembly with UCSC liftOver.
#
# Usage: code/liftover_sumstats.sh SUMSTATS.tsv.gz CHAIN.over.chain.gz OUT.tsv.gz UNMAPPED.bed
#
# Steps: 1) positions -> BED  2) liftOver  3) join back, fix strand, report counts.
set -euo pipefail

if [ "$#" -ne 4 ]; then
    sed -n '2,6p' "$0"; exit 1
fi
sumstats=$1 chain=$2 out=$3 unmapped=$4
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

mkdir -p "$(dirname "$out")" "$(dirname "$unmapped")"
python3 "$here/sumstats_to_bed.py" "$sumstats" "$tmp/in.bed"
liftOver "$tmp/in.bed" "$chain" "$tmp/lifted.bed" "$unmapped"
python3 "$here/apply_liftover.py" "$sumstats" "$tmp/lifted.bed" "$unmapped" "$out"
