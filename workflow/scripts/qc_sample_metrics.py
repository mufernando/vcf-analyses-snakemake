"""Per-sample QC metrics, per contig and genome-wide, from bcftools stats + singleton counts."""
import io
import sys

import polars as pl

sys.stderr = open(snakemake.log[0], "w")

PSC = ["PSC", "id", "sample", "nRefHom", "nNonRefHom", "nHets", "nTransitions",
       "nTransversions", "nIndels", "mean_dp", "nSingletons", "nHapRef",
       "nHapAlt", "nMissing"]
COUNTS = ["n_sites", "n_called", "n_het", "n_nonref_hom", "n_ref_hom", "n_missing",
          "n_singletons", "n_singletons_CA_GT", "n_doubletons", "n_doubletons_CA_GT", "dp_sum"]
LOW_AC = COUNTS[6:10]


def read_stats(path, contig):
    """PSC rows plus the SN record count of one bcftools stats file."""
    psc, n_sites = [], None
    with open(path) as fh:
        for line in fh:
            if line.startswith("PSC\t"):
                psc.append(line)
            elif line.startswith("SN\t") and "\tnumber of records:\t" in line:
                n_sites = int(line.split("\t")[-1])
    return pl.read_csv(
        io.StringIO("".join(psc)), separator="\t", has_header=False,
        new_columns=PSC, schema_overrides={"sample": pl.String},
    ).with_columns(contig=pl.lit(contig), n_sites=pl.lit(n_sites))


def read_low_ac(path, contig):
    return pl.read_csv(
        path, separator="\t", schema={"sample": pl.String, **{c: pl.Int64 for c in LOW_AC}},
    ).with_columns(contig=pl.lit(contig))


def add_rates(df):
    return df.with_columns(
        missing_frac=pl.col("n_missing") / pl.col("n_sites"),
        het_rate=pl.col("n_het") / pl.col("n_called"),
        nonref_ref_hom_ratio=pl.col("n_nonref_hom") / pl.col("n_ref_hom"),
        singletons_per_called_site=pl.col("n_singletons") / pl.col("n_called"),
        frac_singletons_CA_GT=pl.col("n_singletons_CA_GT") / pl.col("n_singletons"),
        doubletons_per_called_site=pl.col("n_doubletons") / pl.col("n_called"),
        frac_doubletons_CA_GT=pl.col("n_doubletons_CA_GT") / pl.col("n_doubletons"),
        mean_dp=pl.col("dp_sum") / pl.col("n_called"),
    ).drop("dp_sum").with_columns(pl.selectors.float().fill_nan(None))


contigs = snakemake.params.contigs
psc = pl.concat([read_stats(f, c) for f, c in zip(snakemake.input.stats, contigs)])
low_ac = pl.concat([read_low_ac(f, c) for f, c in zip(snakemake.input.low_ac, contigs)])

# haploid calls count as homozygous: ref -> RefHom, alt -> NonRefHom
n_called = pl.sum_horizontal("nRefHom", "nNonRefHom", "nHets", "nHapRef", "nHapAlt")
grid = pl.DataFrame({"sample": snakemake.params.samples}).join(
    pl.DataFrame({"contig": contigs}), how="cross"
)
per_contig = (
    grid.join(psc, on=["sample", "contig"], how="left")
    .join(low_ac, on=["sample", "contig"], how="left")
    .with_columns(pl.col(LOW_AC).fill_null(0))
    .select(
        "sample", "contig", "n_sites",
        n_called=n_called,
        n_het=pl.col("nHets"),
        n_nonref_hom=pl.col("nNonRefHom") + pl.col("nHapAlt"),
        n_ref_hom=pl.col("nRefHom") + pl.col("nHapRef"),
        n_missing=pl.col("nMissing"),
        *LOW_AC,
        dp_sum=pl.col("mean_dp") * n_called,  # 0 when there is no FORMAT/DP
    )
)
genome = per_contig.group_by("sample", maintain_order=True).agg(pl.col(COUNTS).sum())
per_contig, genome = add_rates(per_contig), add_rates(genome)

if snakemake.params.metadata:
    meta = pl.read_csv(snakemake.params.metadata, separator="\t",
                       schema_overrides={"sample": pl.String})
    genome = genome.join(meta, on="sample", how="left")
    per_contig = per_contig.join(meta, on="sample", how="left")

genome.write_csv(snakemake.output.genome, separator="\t")
per_contig.write_csv(snakemake.output.per_contig, separator="\t")
