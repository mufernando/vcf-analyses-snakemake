"""SNPs kept and lost at each step, per contig (natural order) plus a total row.

Filters and pruning are on the kept samples (relatives removed); PCA and fastmixture use
n_pruned_in. KING uses the same filters on all samples (count in logs/king_bed.log).
"""
import re
import sys

import polars as pl

sys.stderr = open(snakemake.log[0], "w")


def plink_count(text, pattern):
    m = re.search(pattern, text, re.M)
    return int(m.group(1)) if m else 0


def natural(c):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", c)]


rows = []
for contig, n_rec, log, prune in sorted(
        zip(snakemake.params.contigs, snakemake.input.n_records,
            snakemake.input.prune_logs, snakemake.input.prune),
        key=lambda r: natural(r[0])):
    text = open(log).read()
    snps = plink_count(text, r"^(\d+) variants loaded from")
    geno = plink_count(text, r"^--geno: (\d+) variants removed")  # absent when geno is null
    maf = plink_count(text, r"^(\d+) variants removed due to allele frequency")
    kept = plink_count(text, r"^(\d+) variants remaining after main filters")
    if snps - geno - maf != kept:
        raise ValueError(f"{log}: {snps} - {geno} - {maf} != {kept}; plink2 log format changed?")
    pruned = sum(1 for _ in open(prune))
    records = int(open(n_rec).read())
    rows.append({
        "contig": contig,
        "n_records": records,
        "removed_not_biallelic_snp": records - snps,
        "n_biallelic_snps": snps,
        "removed_geno": geno,
        "removed_maf": maf,
        "n_after_filters": kept,
        "removed_ld": kept - pruned,
        "n_pruned_in": pruned,
    })

df = pl.DataFrame(rows)
total = df.drop("contig").sum().with_columns(contig=pl.lit("total")).select(df.columns)
pl.concat([df, total]).write_csv(snakemake.output[0], separator="\t")
