"""Scatter each per-sample QC metric against one covariate (interactive HTML)."""
import sys

import altair as alt
import polars as pl

sys.stderr = open(snakemake.log[0], "w")

METRICS = ["n_het", "n_nonref_hom", "nonref_ref_hom_ratio", "n_missing",
           "n_singletons", "frac_singletons_CA_GT", "n_doubletons", "frac_doubletons_CA_GT"]
# extra tooltip fields per metric (numerator, denominator)
EXTRA = {
    "frac_singletons_CA_GT": ["n_singletons_CA_GT", "n_singletons"],
    "frac_doubletons_CA_GT": ["n_doubletons_CA_GT", "n_doubletons"],
}

x = snakemake.wildcards.x
hue = snakemake.params.color_by
col = snakemake.params.facet_by
groups = [c for c in (hue, col) if c]

df = pl.read_csv(snakemake.input[0], separator="\t", schema_overrides={"sample": pl.String})
# skip metrics with no information (e.g. n_het for haploid data)
metrics = [
    m for m in METRICS
    if df.select(pl.col(m).cast(pl.Float64).fill_nan(0).fill_null(0).ne(0).any()).item()
]


def panel(m):
    chart = alt.Chart(df).mark_circle(size=50, opacity=0.8).encode(
        x=alt.X(f"{x}:Q", scale=alt.Scale(zero=False)),
        y=alt.Y(f"{m}:Q", scale=alt.Scale(zero=False)),
        tooltip=["sample", f"{x}:Q", alt.Tooltip(f"{m}:Q", format=".4g"),
                 *EXTRA.get(m, []), *groups],
    ).properties(width=260, height=180)
    if hue:
        chart = chart.encode(color=f"{hue}:N")
    return chart.facet(column=alt.Column(f"{col}:N")) if col else chart


alt.vconcat(*[panel(m) for m in metrics]).save(snakemake.output[0])
