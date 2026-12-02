"""Genome-wide pi/dxy/FST and windowed pi per population from pixy's per-contig output.

pixy's pi and dxy are sum(count_diffs) / sum(count_comparisons) over a window's sites,
so larger windows and genome-wide values are exact sums of pixy's windows.
"""
import sys

import polars as pl

sys.stderr = open(snakemake.log[0], "w")

windows = snakemake.params.window_sizes
min_sites_frac = snakemake.params.min_sites_frac
counts = ["no_sites", "count_diffs", "count_comparisons", "count_missing"]


def read(paths, avg):
    # explicit types: a contig's file may start with many all-NA windows
    types = {c: pl.Int64 for c in counts} | {avg: pl.Float64, "chromosome": pl.String}
    return pl.concat(
        pl.read_csv(p, separator="\t", null_values=["NA"], schema_overrides=types, infer_schema_length=None)
        for p in paths
    )


def ratio(num, den):
    return pl.when(pl.col(den) > 0).then(pl.col(num) / pl.col(den))


pi = read(snakemake.input.pi, "avg_pi").rename({"pop": "population", "chromosome": "contig"})
dxy = read(snakemake.input.dxy, "avg_dxy").rename({"chromosome": "contig"})

# --- genome-wide: sums over all windows ---------------------------------------
gw_pi = (
    pi.group_by("population").agg(pl.col("count_diffs", "count_comparisons").sum())
    .with_columns(value=ratio("count_diffs", "count_comparisons"))
)
gw_dxy = (
    dxy.group_by("pop1", "pop2").agg(pl.col("count_diffs", "count_comparisons").sum())
    .with_columns(value=ratio("count_diffs", "count_comparisons"))
)
# Hudson FST as a ratio of averages: (dxy - mean within-pop pi) / dxy
pi_of = dict(gw_pi.select("population", "value").iter_rows())
gw_fst = gw_dxy.select(
    "pop1", "pop2",
    value=(pl.col("value") - (pl.col("pop1").replace_strict(pi_of) + pl.col("pop2").replace_strict(pi_of)) / 2)
    / pl.col("value"),
)
genome_wide = pl.concat(
    [
        gw_pi.select(statistic=pl.lit("pi"), pop1="population", pop2=pl.lit(None, pl.String),
                     value="value", count_diffs="count_diffs", count_comparisons="count_comparisons"),
        gw_dxy.select(statistic=pl.lit("dxy"), pop1="pop1", pop2="pop2",
                      value="value", count_diffs="count_diffs", count_comparisons="count_comparisons"),
        gw_fst.select(statistic=pl.lit("fst_hudson"), pop1="pop1", pop2="pop2", value="value",
                      count_diffs=pl.lit(None, pl.Int64), count_comparisons=pl.lit(None, pl.Int64)),
    ],
    how="vertical",
).sort("statistic", "pop1", "pop2", nulls_last=True)
genome_wide.write_csv(snakemake.output.genome_wide, separator="\t")

# --- windowed pi ----------------------------------------------------------------
summaries = []
for w, out in zip(windows, snakemake.output.windows):
    win = (
        pi.with_columns(start=(pl.col("window_pos_1") - 1) // w * w + 1)
        .group_by("population", "contig", "start")
        .agg(pl.col(counts).sum())
        .with_columns(
            end=pl.col("start") + w - 1,
            window_size=pl.lit(w),
            pi=ratio("count_diffs", "count_comparisons"),
            # share of the window's bp present in the all-sites VCF
            called_frac=pl.col("no_sites") / w,
            # share of pairwise comparisons lost to missing genotypes at those sites
            missing_frac=pl.when(pl.col("count_comparisons") + pl.col("count_missing") > 0).then(
                pl.col("count_missing") / (pl.col("count_comparisons") + pl.col("count_missing"))
            ),
        )
        .with_columns(kept=(pl.col("called_frac") >= min_sites_frac) & pl.col("pi").is_not_null())
        .select("population", "contig", "start", "end", "window_size", *counts,
                "called_frac", "missing_frac", "pi", "kept")
        .sort("population", "contig", "start")
    )
    win.write_csv(out, separator="\t")

    summaries.append(
        win.group_by("population", "window_size").agg(
            n_windows=pl.len(),
            n_kept=pl.col("kept").sum(),
            pi_pooled=pl.col("count_diffs").filter("kept").sum() / pl.col("count_comparisons").filter("kept").sum(),
            pi_mean=pl.col("pi").filter("kept").mean(),
            pi_var=pl.col("pi").filter("kept").var(),
            pi_sd=pl.col("pi").filter("kept").std(),
            mean_called_frac=pl.col("called_frac").filter("kept").mean(),
            mean_missing_frac=pl.col("missing_frac").filter("kept").mean(),
            spearman_pi_called_frac=pl.corr(pl.col("pi").filter("kept"), pl.col("called_frac").filter("kept"),
                                            method="spearman"),
            spearman_pi_missing_frac=pl.corr(pl.col("pi").filter("kept"), pl.col("missing_frac").filter("kept"),
                                             method="spearman"),
        ).with_columns(pi_cv=pl.col("pi_sd") / pl.col("pi_mean"))
    )

pl.concat(summaries).select(
    "population", "window_size", "n_windows", "n_kept", "pi_pooled", "pi_mean", "pi_var", "pi_sd", "pi_cv",
    "mean_called_frac", "mean_missing_frac", "spearman_pi_called_frac", "spearman_pi_missing_frac",
).sort("population", "window_size").write_csv(snakemake.output.summary, separator="\t")
