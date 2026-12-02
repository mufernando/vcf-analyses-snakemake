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
