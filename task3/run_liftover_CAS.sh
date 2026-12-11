#!/usr/bin/env bash
# Task 3.2: convert CAS summary statistics from GRCh37 (hg19) to GRCh38 (hg38),
# then check the result.
# Run from anywhere:  bash task3/run_liftover_CAS.sh
set -euo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd)
data=$repo/OBiWoW-2026-responsible-ai/data

"$repo/code/liftover_sumstats.sh" \
    "$data/gwas/CAS.tsv.gz" \
    "$data/liftover/hg19ToHg38.over.chain.gz" \
    "$repo/task3/CAS_GRCh38.tsv.gz" \
    "$repo/task3/CAS_unmapped.bed"

# Verify: alleles must match the GRCh38 reference (chr21) and agree with IHD (GRCh38).
python3 "$repo/code/check_liftover.py" "$repo/task3/CAS_GRCh38.tsv.gz" \
    --original "$data/gwas/CAS.tsv.gz" \
    --chain "$data/liftover/hg19ToHg38.over.chain.gz" \
    --reference "$data/reference/hg38-chr21.fa.gz" \
    --compare "$data/gwas/IHD.tsv.gz"
