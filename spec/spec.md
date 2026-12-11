# Miami plot: coronary atherosclerosis (CAS) vs chronic ischaemic heart disease (IHD)

Status: steps 1–4 done. Step 5 (gene labels) is implemented but not yet run on the real
data; its measured values are not filled in here.
Paths under `data/` are relative to `OBiWoW-2026-responsible-ai/`.
Measured values below come from the scripts named in each step.

## Inputs

| | CAS | IHD |
|---|---|---|
| File | `data/gwas/CAS.tsv.gz` | `data/gwas/IHD.tsv.gz` |
| GWAS Catalog | GCST90043957 | GCST90473543 |
| Publication | Jiang et al. 2021, *Nat Genet* | UKB WGS Consortium 2025, *Nature* |
| Pre-filter (per `data/gwas/README.md`) | p < 0.05 | p < 0.01 |
| Data rows | 789,729 | 1,045,533 |
| Chromosomes | 1–22 | 1–22 and `23` (X; 50,879 rows) |
| Genome build (verified, step 1) | GRCh37 / hg19 | **GRCh38 / hg38** |

- Gzipped, tab-separated, one header line. Read columns by name from the header.
- The columns used are named the same in both files: `chromosome`,
  `base_pair_location`, `effect_allele`, `other_allele`, `p_value`. Other columns
  differ (e.g. CAS `variant_id` vs IHD `ID`; CAS `N` vs IHD `n`).
- CAS also has `P_noSPA`, an alternative p-value. Use `p_value`.
- IHD rows are ordered by chromosome as text (10 before 1); sort numerically.
- Not stated by the source README, so not assumed here: the genome build, the
  cohort and case definitions, and which p-value column the pre-filter used.
- A Task 2 brief listed both files as GRCh37. That is not supported for IHD (step 1).

## Processing steps

### 1. Determine each file's genome build
Script: `python code/build_check.py` (prints the table; `--out FILE` saves it as TSV).

- Take chr21 variants whose two alleles are single bases (A/C/G/T).
- Fetch the base at each position from `data/reference/hg19-chr21.fa.gz` and
  `hg38-chr21.fa.gz` (BGZF + `.fai`), 1-based position p → 0-based fetch [p-1, p).
  Skip reference `N` bases and positions beyond the contig.
- Match = either allele equals the reference base. Call the build only if the best
  build matches ≥ 90 % and beats the other by ≥ 30 percentage points; otherwise stop.

| File | hg19 match | hg38 match | SNVs tested (hg19 / hg38) | Build |
|---|---|---|---|---|
| CAS | 100.00 % | 50.27 % | 9,847 / 8,990 | hg19 |
| IHD | 49.92 % | 100.00 % | 10,414 / 11,483 | hg38 |

The wrong build matches at about the 50 % expected by chance for a two-allele check.
In IHD `other_allele` is the hg38 reference at every tested site; in CAS it is the
reference at 79.6 %, so CAS alleles are not reference-ordered.

### 2. Plot the original coordinates (Task 2, diagnostic only)
Script: `code/plot_miami_original.py` → `task2/miami_original.png`,
`task2/miami_original_chr19.png`.

Plotted as provided, without harmonising builds, to show the problem. On chr19 the
strongest peaks near 45 Mb are offset: CAS 45,412,079 (hg19) vs IHD 44,909,976
(hg38). These figures must not be read as aligned.

### 3. Lift CAS from hg19 to hg38
Run: `bash task3/run_liftover_CAS.sh` (uses `code/liftover_sumstats.sh`,
`code/sumstats_to_bed.py`, `code/apply_liftover.py`, then `code/check_liftover.py`).

- Chain: `data/liftover/hg19ToHg38.over.chain.gz` with UCSC `liftOver`
  (default settings, one mapping per variant). Licence (per `data/liftover/README.md`):
  free use is limited to qualifying non-commercial use by independent researchers and
  nonprofit organizations, and `README.UCSC.txt` must accompany the chain when redistributed.
- Coordinates: GWAS positions are 1-based; BED is 0-based half-open, so position p
  is sent as `chrN  p-1  p`. The mapped BED end is the new 1-based position.
- Strand: send every variant on `+`. If it maps to `-` (inverted block),
  reverse-complement `effect_allele` and `other_allele`.
- Drop variants that map to another chromosome or to an alt/unplaced contig.
- Keep all original columns; only `chromosome`, `base_pair_location` and, on `-`
  mappings, the two allele columns change.

Outputs: `task3/CAS_GRCh38.tsv.gz`, `task3/CAS_unmapped.bed` (liftOver's own
format: hg19 BED coordinates, BED name = 0-based data row, `#Deleted in new` reason).

| | Variants |
|---|---|
| Input | 789,729 |
| Unmapped (`#Deleted in new`) | 372 |
| Mapped to alt/unplaced contig (dropped) | 85 |
| Mapped to another chromosome (dropped) | 6 |
| **Kept** | **789,266 (99.94 %)** |
| …of which on `-` strand, alleles reverse-complemented | 739 |

Verification by `code/check_liftover.py`, run automatically; the run fails unless all pass:
- Lifted chr21 SNVs match the hg38 reference: 100.00 % of 9,847 (threshold ≥ 99 %).
  (For contrast, measured during the analysis: 49.26 % against hg19.)
- Strand: an independent liftOver run gives each variant's expected strand. Alleles
  are as expected for 100 % of 788,527 `+` and 739 `-` variants (threshold 100 %).
- At positions shared with IHD the unordered allele pair agrees: 99.73 % of 112,697
  (`+`) and 100 % of 53 (`-`) (threshold ≥ 95 % per strand).
- Tested on a copy with the strand fix undone: the strand check gives 0 % and IHD
  agreement on `-` 7.55 %, so the run fails as intended.
- Spot checks: rs7859727 chr9 22,102,165 → 22,102,166; chr19 45,412,079 → 44,908,822.

### 4. Harmonised Miami plot
Script: `code/plot_miami_GRCh38.py` (after step 3). Inputs: `task3/CAS_GRCh38.tsv.gz` (top) and `data/gwas/IHD.tsv.gz` (bottom).

- Outputs: `task3/miami_grch38.png` and `task3/miami_GRCh38.pdf` (chromosomes 1–22),
  `task3/miami_grch38_chr19.png`.
- Top half CAS, −log10(p) upwards; bottom half IHD, −log10(p) downwards.
- Shared x-axis: chromosomes 1–22 in numeric order, alternating colours; drop IHD
  chr 23. Chromosome offsets from the largest position seen in either file.
- Dashed genome-wide line at p = 5e-8 (−log10 ≈ 7.30) on both halves.
- Same y-range on both halves so peak heights compare directly.
- On the figure, state that the inputs are pre-filtered at different thresholds and
  that CAS was lifted from hg19.
- Plotted: CAS 789,266 variants; IHD 994,654 (chr 23 excluded).
- Acceptance: the chr19 peaks near 44.9 Mb line up between halves. Met: lead
  variants CAS 44,908,822 (p = 1.1e-15) and IHD 44,909,976 (p = 2.2e-25), 1.2 kb
  apart. They are different variants; co-location is not shared causality.

### 5. Gene-labelled Miami plot
Run: `python code/plot_miami_annotated.py` (after step 3). Logic in `code/gene_labels.py`,
tests in `code/test_gene_labels.py` (`python -m pytest code/test_gene_labels.py -q`).

Inputs: `task3/CAS_GRCh38.tsv.gz` (top), `data/gwas/IHD.tsv.gz` (bottom) and
`data/annotation/gencode.v50.primary_assembly.genes.gtf.gz` (GENCODE v50, GRCh38).
The GTF has nine tab-separated columns (chromosome, source, feature, start, end, score,
strand, frame, attributes), 1-based inclusive coordinates and `chr`-prefixed chromosome
names. Attributes include `gene_name` and `gene_type`.

Outputs: `task4/miami_grch38_annotated.png` and `task4/miami_grch38_annotated_labels.tsv`.

**Peak selection** (each study separately, on the variants as plotted: chromosomes 1–22)
- Sort by `p_value` ascending; ties broken by chromosome (numeric) then position.
- Walk down the list and accept a variant unless an already accepted variant on the same
  chromosome is closer than 1,000,000 bp (a difference of exactly 1,000,000 is allowed).
  Variants on different chromosomes never exclude each other.
- Stop at six accepted variants. Fewer than six is allowed if the rule yields fewer.

**Gene annotation**
- Keep GTF records with feature `gene` and `gene_type` `protein_coding`.
- Remove the `chr` prefix; keep chromosomes 1–22. Label name is `gene_name`, falling back
  to `gene_id` if absent.
- Distance from variant position `pos` to gene `[start, end]` (inclusive) is
  `max(0, start - pos, pos - end)`. An overlapping gene has distance 0.
- Nearest gene is searched on the variant's chromosome only.
- Ties: smallest distance to the gene's transcription start (start on `+`, end on `-`),
  then gene name alphabetically.
- Stop with an error if no protein-coding genes are read, or if a selected variant's
  chromosome has no protein-coding gene.

**Labels on the figure**
- Selected variants are ringed. Each carries a rank number (1 = lowest p in that study) and
  is joined by a thin leader line to a label `N  GENE` (`N  GENE (+d kb)` if the distance
  is above 0; `N` is repeated so the label and its peak match).
- Labels sit in one row in the headroom above the top half and below the bottom half. Each
  starts centred over its peak and is pushed sideways until labels are at least 14 px apart
  and inside the axes. Label order equals peak order, so leader lines never cross. Both
  halves keep the same y-range, with extra headroom for labels (`ylim_factor` = 1.5, a new
  optional argument of `miami.plot_miami`; the default 1.05 leaves earlier figures unchanged).
- Seen on synthetic data only so far: the real figure has not been inspected.
- The figure note states: nearest protein-coding gene (GENCODE v50), not a causal gene;
  peaks are at least 1 Mb apart; top six per study.
- The TSV lists study, rank, chromosome, position, p-value, gene name, gene id, distance
  in bp and whether the variant lies within the gene.

**Assumptions that need a decision** (defaults implemented as listed)
1. "At least 1 Mb apart" = position difference ≥ 1,000,000 bp, chosen greedily by p-value.
   This is not LD clumping.
2. Only chromosomes 1–22 are considered, so IHD chromosome 23 (X) is never labelled. This
   matches step 4. Decision needed if X should be included.
3. All six variants are labelled even when p > 5e-8. The TSV gives p, and the dashed line
   shows significance. Alternative: label only genome-wide significant peaks.
4. Distance is to the gene span, not to the TSS.
5. Equal-distance ties are resolved as above (one name shown). Alternative: show all tied
   names, which is common for overlapping genes at distance 0.
6. No maximum distance: a far nearest gene is still labelled, with its distance shown.
7. Only protein-coding genes are eligible. A lncRNA or miRNA nearer the variant is ignored,
   so a label may differ from the gene named in the literature (e.g. `CDKN2B-AS1` at 9p21).
8. Studies are handled independently, so CAS and IHD may label different variants at the
   same locus; labels are not merged across halves.
9. Only the genome-wide figure is produced (no chromosome-19 version).
10. `p = 0` (underflow) is treated as the strongest p-value (as in `miami.neg_log10`).

## Interpretation limits
- A nearest-gene label is a positional annotation, not evidence that the gene is causal.
  The lead variant may regulate a more distant gene, and a gene in a dense region may be
  chosen only because it is closer.
- Pre-filtering leaves an empty band near zero that differs by half (CAS below 1.30,
  IHD below 2.00). Peaks are unaffected.
- A variant absent from one file may have been filtered out, not untested.
- Genomic inflation (QQ plot, λ) cannot be assessed from filtered data.
- Liftover changes positions and allele orientation only; statistics are from the
  original analyses. 463 CAS variants (0.06 %) are lost in liftover.
- Mappings inside rearranged regions (e.g. chr9 ~40–70 Mb, see
  `task3/chain_chr9_chr19.png`) are less reliable.
- The allele strand fix is correct for SNVs, which is all CAS contains; indels would
  also need position adjustment.
- A shared peak shows co-location, not a shared causal variant.

## Known code issues (open)
- `code/miami.py` forces the Agg backend on import, so `plt.show()` shows nothing.
- `plot_miami(chromosomes=...)` does not normalise names (`chr19`, `23`); such
  requests silently match nothing.
- `code/miami.py` keeps positions ≤ 0 despite its docstring; `code/build_check.py`
  crashes on them. No such rows exist in the current data.
