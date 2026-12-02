# vcf-analyses-snakemake

Snakemake workflow for QC and population-genomic analyses of per-contig VCFs with
per-sample accessibility masks. **Status: being rebuilt module by module** (see
[Modules](#modules)).

## Inputs

| Input | Required | Granularity |
|---|---|---|
| Variant VCF/BCF (plain, bgzipped or BCF; any ploidy; no index needed) | yes | one file per contig |
| Inaccessibility mask BED (plain or `.gz`) | yes | one file per sample per contig |
| All-sites VCF (variant + invariant) | no | one file per contig |
| Sample metadata TSV (`sample`, `population`) | no | one file |

A mask BED lists regions **inaccessible** to that individual. The workflow does not
mask genotypes itself: the VCFs must already have masked genotypes set to missing. The
masks define the sample set.

### Locating files: directory + regex

Each input type in [`config/config.yaml`](config/config.yaml) is a `dir` plus a Python
regex, `re.fullmatch`ed against every **basename** in that directory (no recursion).
Named groups become wildcards: `(?P<contig>...)` for every input, plus
`(?P<sample>...)` for masks.

The contig set comes from the variant VCFs (narrow it with `contigs.include` or
`contigs.exclude_regex`). The sample set comes from the masks (minus `samples.exclude`).
At parse time, [`common.smk`](workflow/rules/common.smk) stops if:

- a sample lacks a mask for any contig,
- all-sites VCFs don't cover every contig,
- the metadata doesn't match the masked samples,
- two files map to the same wildcard values.

It exposes `VCFS`, `MASKS`, `ALLSITES`, `METADATA`, `CONTIGS`, `SAMPLES` and the input
functions `get_vcf`, `get_allsites` and `get_masks_for_contig`.

## Layout

```
workflow/Snakefile          # config + includes + rule all
workflow/rules/common.smk   # input discovery and validation
workflow/rules/qc.smk       # per-sample QC metrics + plots
workflow/rules/mask_summary.smk  # per-sample mask coverage + block counts
workflow/rules/relatedness.smk  # PCA, admixture (fastmixture + pong), IBD (KING)
workflow/rules/diversity.smk  # pi, dxy (pixy) and Hudson FST from all-sites VCFs
workflow/scripts/           # polars / altair helpers
workflow/envs/              # per-rule conda envs
config/config.yaml          # template: inputs, contig/sample selection, module options
profiles/hive/              # Slurm executor profile
run_hive.sbatch             # controller job
```

## Running on Hive (UC Davis)

One-time setup: create the snakemake env (snakemake, slurm executor plugin, polars) on
group storage, inside a job:

```bash
srun -A genome-center-grp -p high -t 1:00:00 -c 2 --mem=16G --pty bash -l
/quobyte/jrigrp/mrodrigues/opt/micromamba/bin/micromamba create \
    -p /quobyte/jrigrp/mrodrigues/opt/micromamba/envs/snakemake -f environment.yaml
```

Run it from a project directory that holds a complete `config.yaml`, a `profile/` whose
`config.yaml` sets `snakefile:` to this repo's `workflow/Snakefile` (otherwise a copy of
[`profiles/hive`](profiles/hive/config.yaml)), and a copy of
[`run_hive.sbatch`](run_hive.sbatch). Example: `maize_admix/6_prelim-analyses/`.

```bash
snakemake -n qc --profile profile --configfile config.yaml   # dry run
sbatch run_hive.sbatch qc                                     # controller job
```

## Modules

| Module | State |
|---|---|
| Input discovery + validation | done |
| QC (`snakemake qc`) | done |
| Mask summary (`snakemake mask_summary`) | done |
| Relatedness (`snakemake relatedness`) | done |
| Diversity (`snakemake diversity`) | done |
| Report (`snakemake report`) | done |

### QC

Computed per sample on **biallelic SNPs polymorphic among the selected samples**
(`bcftools view -s SAMPLES -a`, then `-m2 -M2 -v snps -c 1:minor`, then `+fill-tags` for
AC/AN). Substitution classes are REF>ALT (no ancestral polarisation).

| Column | Source |
|---|---|
| `n_het` | `bcftools stats -s -` PSC `nHets` |
| `n_nonref_hom` | PSC `nNonRefHom` + `nHapAlt` (haploid alt calls) |
| `n_ref_hom` | PSC `nRefHom` + `nHapRef` |
| `nonref_ref_hom_ratio` | `n_nonref_hom / n_ref_hom` |
| `n_missing` | PSC `nMissing` |
| `n_singletons`, `n_singletons_CA_GT` | carriers at `AC==1` sites, all and C>A/G>T (`bcftools query`; PSC `nSingletons` ignores haploid calls) |
| `frac_singletons_CA_GT` | `n_singletons_CA_GT / n_singletons` (REF>ALT) |
| `n_doubletons`, `n_doubletons_CA_GT`, `frac_doubletons_CA_GT` | the same at `AC==2` sites (each carrier counted) |
| `mean_dp` | PSC mean FORMAT/DP, weighted across contigs (0 without DP) |

Both tables also carry `n_sites` (records in the set), `n_called`, and rates for
comparing contigs of different lengths: `missing_frac` (`n_missing / n_sites`),
`het_rate` (`n_het / n_called`), `singletons_per_called_site` and
`doubletons_per_called_site`.

Outputs in `results/qc/`:

- `sample_metrics.tsv`: genome-wide, one row per sample (counts summed over contigs).
- `sample_contig_metrics.tsv`: the same columns per sample x contig.
- `plots/{x}.html`: each metric against each covariate in `qc.x`, coloured by
  `qc.color_by` and split into columns by `qc.facet_by`. Metrics that are zero for every
  sample (e.g. `n_het` in haploid data) are left out.
- `plots/per_contig.html`: heatmaps (samples x contigs, samples grouped by
  `qc.color_by`) of `missing_frac`, `het_rate`, `nonref_ref_hom_ratio`,
  `singletons_per_called_site`, `frac_singletons_CA_GT`, `doubletons_per_called_site`
  and `frac_doubletons_CA_GT`; rates that are zero
  everywhere (`het_rate` for haploid data) are left out. A sample that is off on one
  contig shows as a single odd cell in its row.

### Mask summary

How much of each sample is masked, and in how many pieces. Per contig, each sample's
mask BED is sorted and merged (`bedtools sort | bedtools merge`: overlapping or
bookended intervals become one block), then blocks and bp are counted. Contig lengths
come from the `##contig=<ID=...,length=...>` header lines of the variant VCFs
(`bcftools view -h`).

| Column | Meaning |
|---|---|
| `n_blocks` | merged mask intervals |
| `masked_bp` | bp covered by the mask |
| `contig_bp` | contig length from the VCF header (null if the header has none) |
| `masked_frac` | `masked_bp / contig_bp` |
| `mean_block_bp` | `masked_bp / n_blocks` |

Outputs: `results/mask_summary/mask_stats_by_contig.tsv` (one row per sample and contig),
`results/mask_summary/mask_stats.tsv` (summed per sample; both with metadata columns),
and interactive plots: `plots/sample.html` (every sample, ordered by
`mask_summary.color_by` then masked amount) and one `plots/{col}.html` per column in
`mask_summary.group_by` (box + points per group, e.g. `population`, `batch`). If no
contig lengths are known, plots show `masked_bp` instead of `masked_frac`.

### Relatedness

PCA (plink2), admixture (fastmixture, runs aligned by pong) and IBD sharing (KING).
Options under `relatedness:` in the config. KING runs first, on every sample; relatives
are then thinned to one per group, and the SNP filters, PCA and fastmixture use the kept
samples.

**SNP sets.** Per contig:

1. `rel_vcf`: `bcftools view -s SAMPLES -a`, then `-m2 -M2 -v snps`, written as bgzipped
   **VCF**. plink2 reads haploid GTs from BCF as hets, but from VCF as homozygous diploid,
   which gives the right allele frequencies.
2. `rel_import`: `plink2 --vcf` → pgen of all biallelic SNPs, IDs set to
   `chr:pos:ref:alt`. `king_bed` merges them genome-wide with the `geno`/`maf` filters
   (on all samples, unpruned) for KING.
3. `rel_prune`: one plink2 call on the kept samples (`--keep`): `--geno geno` (max fraction of samples missing per
   variant; `null` = off), then `--maf maf`, then `--indep-pairwise indep_pairwise`
   (window, step, r²).

`rel_merge_pruned` merges the pruned-in variants of all contigs (`--pmerge-list` +
`--extract`): PCA and fastmixture use this set.

**Relatives.** `rel_unrelated` reads KING's `PropIBD` (below): pairs at or above
`relatives.min_prop_ibd` are relatives (KING's cutoffs: 0.707 duplicates, 0.354 1st,
0.177 2nd, 0.088 3rd degree; they assume diploids). Samples are taken best-first by
`relatives.keep_by` (a numeric metadata column, higher is better, e.g. assembly contig
N50) and kept unless related to a sample already kept. A duplicate pair keeps its better
member; a chain of relatives keeps as many as it can, favouring the better samples.
`king/unrelated.txt` lists the kept samples; `king/related_removed.tsv` the removed ones,
each with its kept relative and their `PropIBD`.

**PCA.** Kept samples only. `plink2 --pca` for **all n−1 PCs**, so the eigenvalues sum to the total variance
and each axis shows the % of variance it explains. plink2 mean-imputes missing genotypes.

**Admixture.** `fastmixture` on the pruned set of the kept samples (as PLINK bed) for every K in
`admixture.K` with seeds `1..admixture.seeds`. pong (`--disable_server -v -g`) aligns
the runs within and across K. The plot shows, per K, the run pong aligns across K (a run
of the major mode, with the mode size), clusters coloured by pong's alignment, samples
sorted by `population` and then by main ancestry, and a population strip underneath.
For pong's interactive viewer, run pong on
`results/relatedness/admixture/pong_input/` without `--disable_server` and open its
port (default 4000) through an SSH tunnel.

- fastmixture is pip-only and compiles with `-march=native`. Hive mixes zen2-zen4, so
  [`fastmixture.post-deploy.sh`](workflow/envs/fastmixture.post-deploy.sh) builds it for
  `x86-64-v3` (AVX2) instead.

**IBD sharing.** `king --ibdseg` on the MAF-filtered (and `geno`-filtered), unpruned SNPs
of all samples, genome-wide. KING's manual advises against filtering, but in
pseudo-haploid data every difference between two samples is opposite homozygotes (IBS0),
and rare variants are mostly private differences or errors: unfiltered, they cut true IBD
segments below KING's 10 Mb minimum. (On the maize data, a pair 99.8% identical at common
SNPs inside a 28 Mb segment differed at one site per ~28 kb once singletons and rare SNPs
were included, and KING dropped the pair.) KING works in physical
Mb (a flat map; no genetic map needed). It needs the minor allele first in the `.bim`
(`--maj-ref force`) and one family per sample (FID = IID). Pseudo-haploid samples look
fully homozygous, so shared segments are called IBD2 and `PropIBD` is the fraction of the
genome two haploid genomes share. KING's `InfType` degrees assume diploids. KING-robust
`--kinship` needs heterozygotes and is 0 for every pair in haploid data, so it is not run.

The heatmap shows `PropIBD` for every pair of **all** samples (0 if KING lists no segment;
blank diagonal). Samples are ordered by average-linkage clustering (optimal leaf order)
on the genetic distance implied by plink2's GRM of all samples on the pruned SNPs
(`grm/`, d = √(G_ii + G_jj − 2G_ij)), with strips on the top and left for `population` and
for kept/removed relatives, on a square-root colour scale (a few
near-duplicate pairs would otherwise flatten everything else).

Outputs in `results/relatedness/`:

- `snp_counts.tsv`: SNPs kept and lost at each step, per contig and `total`:
  `n_records` (input VCF, `bcftools view -H -G | wc -l`) → `removed_not_biallelic_snp` →
  `n_biallelic_snps` → `removed_geno` → `removed_maf` → `n_after_filters` → `removed_ld`
  → `n_pruned_in`, read from plink2's `prune/{contig}.log`. KING uses
  the MAF-filtered set of all samples (its count is in `logs/king_bed.log`); PCA and
  fastmixture use `n_pruned_in`.
- `biallelic/{contig}.*`, `prune/{contig}.prune.in`, `pruned.{pgen,pvar,psam}`: the SNP
  sets.
- `pca/pca.eigenvec`, `pca/pca.eigenval`: plink2 output (all n−1 PCs).
- `admixture/runs/fastmixture.K{K}.s{seed}.{Q,P}`, `admixture/pong/` (pong summary and
  alignments), `admixture/pong_input/` (filemap, ind2pop, pop_order).
- `king/king.seg` (per pair), `king/king.segments.gz` (per segment), `king/unrelated.txt`,
  `king/related_removed.tsv`.
- `plots/pca.html`: titled with the number of SNPs and the filters; PC1×PC2, PC2×PC3
  and PC3×PC4, one row per colour column: `pca.color_discrete` (categorical) and then
  `pca.color_continuous` (numeric metadata, viridis). With neither set, one uncoloured row.
- `plots/admixture.html`, `plots/kinship.html`.

### Diversity

π and dxy per population with pixy (`--stats pi dxy`) from the **all-sites VCFs**
(`inputs.allsites`), and genome-wide Hudson FST. Populations come from the metadata column
`diversity.population`. Options under `diversity:` in the config.

1. `diversity_vcf`: `bcftools view -Oz --write-index=tbi` (pixy needs bgzip + tabix). Samples
   are not subset: pixy uses only the samples in its populations file (`SAMPLES`).
2. `diversity_pixy`: one run per contig at the **smallest** of `diversity.window_sizes`, in
   its own output folder (pixy writes temporary files there). pixy handles haploid GTs
   (≥ 2.0) and counts missing data per site, so populations with different call rates
   are comparable.
3. `diversity_table`: pixy's π and dxy are `count_diffs / count_comparisons` summed over a
   window's sites, so larger windows are exact sums of pixy's windows (each size must be a
   multiple of the smallest), and genome-wide values are sums over every window.
   Genome-wide FST is Hudson's ratio of averages, `(dxy − (π₁ + π₂)/2) / dxy`.

**Windowed π.** Per window and population: `no_sites` (sites in the all-sites VCF),
`called_frac` (`no_sites / window_size`), `missing_frac` (missing pairwise comparisons ÷
all comparisons at those sites) and `pi`. A window is `kept` if `called_frac >=
diversity.min_sites_frac`. The spread across windows (variance, SD, CV) and the Spearman
correlations of π with `called_frac` and `missing_frac` use kept windows only; genome-wide
values use all windows. The last window of a contig counts its full width, so its
`called_frac` is underestimated.

Outputs in `results/diversity/`:

- `genome_wide.tsv`: `statistic` (`pi`, `dxy`, `fst_hudson`), `pop1`, `pop2`, `value`,
  `count_diffs`, `count_comparisons`.
- `pi_windows_{size}.tsv`: one row per population × window.
- `pi_window_summary.tsv`: per population × window size: `n_windows`, `n_kept`,
  `pi_pooled` (Σdiffs/Σcomparisons over kept windows), `pi_mean`, `pi_var`, `pi_sd`,
  `pi_cv`, `mean_called_frac`, `mean_missing_frac`, `spearman_pi_called_frac`,
  `spearman_pi_missing_frac`.
- `pixy/{contig}/pixy_{pi,dxy}.txt`, `vcf/{contig}.vcf.gz`: pixy output and its input.
- `plots/pi_genome.html`: kept windows of the largest size along the genome, one row
  per population.
- `plots/pi_distribution.html`: distribution of window π per population for each window
  size, and the variance and CV of π against window size.
- `plots/pi_vs_missing.html`: 2D histograms of window π against `missing_frac` (kept
  windows) and against `called_frac` (all windows), per population × window size, with
  Spearman ρ. If π tracks missingness, its spread across windows is partly an artifact.


### Report

`results/report.html`: one page with every module's plots and tables, built after the
modules by `snakemake` (rule `all`) or `snakemake report`. Its sections are the modules
listed in `MODULE_TARGETS` (`workflow/Snakefile`); a new module is added to the report by
adding its targets there. Each section holds the module's `.html` plots (the Vega-Lite
spec lifted out of each Altair file, still interactive) and its `.tsv` tables (click a
header to sort; tables over 5,000 rows are listed by path only). A sidebar links to every
plot and table. The vega, vega-lite and vega-embed JavaScript is inlined (`vl-convert`),
so the page opens offline; it is about 2 MB plus the size of the plot files. Plots are
drawn as they scroll into view. The separate plot files still load the JS from a CDN.
