"""Join per-contig mask block counts with contig lengths; sum per sample."""
import sys

import polars as pl

sys.stderr = open(snakemake.log[0], "w")

schema = {"sample": pl.String, "contig": pl.String, "n_blocks": pl.Int64, "masked_bp": pl.Int64}
blocks = pl.concat([pl.read_csv(f, separator="\t", schema=schema) for f in snakemake.input.blocks])
lengths = pl.read_csv(snakemake.input.lengths, separator="\t",
                      schema={"contig": pl.String, "contig_bp": pl.Int64})


def add_ratios(df):
    # masked_frac is null when the VCF header gives no contig length
    return df.with_columns(
        masked_frac=pl.col("masked_bp") / pl.col("contig_bp"),
        mean_block_bp=pl.col("masked_bp") / pl.col("n_blocks"),
    )


by_contig = add_ratios(blocks.join(lengths, on="contig", how="left"))
by_sample = add_ratios(
    by_contig.group_by("sample", maintain_order=True)
    # contig_bp sums to null if any contig length is missing
    .agg(pl.col("n_blocks", "masked_bp").sum(),
         pl.when(pl.col("contig_bp").is_null().any()).then(None)
           .otherwise(pl.col("contig_bp").sum()).alias("contig_bp"))
)

if snakemake.params.metadata:
    meta = pl.read_csv(snakemake.params.metadata, separator="\t",
                       schema_overrides={"sample": pl.String})
    by_contig = by_contig.join(meta, on="sample", how="left")
    by_sample = by_sample.join(meta, on="sample", how="left")

by_contig.write_csv(snakemake.output.by_contig, separator="\t")
by_sample.write_csv(snakemake.output.by_sample, separator="\t")
