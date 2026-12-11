# Miami plot: coronary atherosclerosis (CAS) vs chronic ischaemic heart disease (IHD)

## Inputs
- OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz (GCST90043957, pre-filtered p < 0.05)
- OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz (GCST90473543, pre-filtered p < 0.01)
- Gzipped TSV. Column names differ between files: read the headers, don't assume.

## Output
- results/miami_CAS_IHD.png and .pdf
- Top half: CAS, -log10(p) upwards. Bottom half: IHD, -log10(p) downwards.
- Shared x-axis: chromosomes 1–22 in numeric order, alternating colours.
- Dashed genome-wide line at p = 5e-8 on both halves.

## Processing steps
1. Determine each file's genome build. Do not assume: check alleles against
   data/reference/hg19-chr21.fa.gz and hg38-chr21.fa.gz and report the match
   