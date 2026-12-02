# CLAUDE.md

## How we work
- The workflow is rebuilt one module at a time, together. Build only the module asked for; don't scaffold future ones.
- Don't over-engineer. Use established tools (bcftools and its plugins, plink2, ...) instead of reimplementing them in Python. Python only glues outputs together and plots.
- Keep rules small: one tool step per rule, piped bcftools where natural.

## Stack
- Dataframes: **polars**, not pandas (also in `common.smk`).
- Plots: **altair**, saved as interactive HTML.
- Per-rule conda envs in `workflow/envs/`; controller env from `environment.yaml` at `/quobyte/jrigrp/mrodrigues/opt/micromamba/envs/snakemake`.

## Data assumptions
- Reference data: `/quobyte/jrigrp/mrodrigues/maize_admix/5_argprep/results/sites`. Test against it (e.g. one contig), not synthetic data.
- VCFs are per contig, may be plain (uncompressed, unindexed), and may be **haploid** (`0`/`1`/`.`). They have no FORMAT/DP and no QUAL. Code must not assume diploid calls, an index or depth.
- Masking is done upstream: masked genotypes are already missing. The workflow does not mask.
- Substitution classes are REF>ALT; there is no ancestral polarisation.

## Layout
- The repo holds the workflow and a template `config/config.yaml`. Project-specific configs, profiles and run scripts live in the project directory (e.g. `maize_admix/6_prelim-analyses/`), which runs the repo's Snakefile via `profile/config.yaml`.
- Update `README.md` (Modules section) when a module changes.

## Hive
- Anything heavier than a dry run goes in a Slurm job (`genome-center-grp`, `high`), never on the login node.
- Call snakemake by absolute path; never put its env on PATH, or its python shadows the per-rule conda envs.
