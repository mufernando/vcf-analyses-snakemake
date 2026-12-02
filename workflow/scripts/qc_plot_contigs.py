"""Heatmaps of per-contig QC rates: samples (grouped) x contigs, one panel per rate."""
import re
import sys

import altair as alt
import polars as pl

sys.stderr = open(snakemake.log[0], "w")

RATES = ["missing_frac", "het_rate", "nonref_ref_hom_ratio", "singletons_per_called_site",
         "frac_singletons_CA_GT", "doubletons_per_called_site", "frac_doubletons_CA_GT"]
# extra tooltip fields per rate (numerator, denominator)
EXTRA = {
    "frac_singletons_CA_GT": ["n_singletons_CA_GT", "n_singletons"],
    "frac_doubletons_CA_GT": ["n_doubletons_CA_GT", "n_doubletons"],
}

group = snakemake.params.color_by
df = pl.read_csv(snakemake.input[0], separator="\t", schema_overrides={"sample": pl.String})
# skip rates with no information (e.g. het_rate for haploid data)
rates = [r for r in RATES if df.select(pl.col(r).fill_null(0).ne(0).any()).item()]

contigs = sorted(snakemake.params.contigs,
                 key=lambda c: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", c)])
samples = df.select("sample", *([group] if group else [])).unique(maintain_order=True)
samples = samples.sort([group, "sample"] if group else "sample")
y_order = samples["sample"].to_list()
row_h = 12

charts = []
if group:
    charts.append(
        alt.Chart(samples).mark_rect().encode(
            y=alt.Y("sample:N", sort=y_order, title=None),
            color=alt.Color(f"{group}:N"),
            tooltip=["sample", group],
        ).properties(width=12, height=row_h * len(y_order))
    )
for i, rate in enumerate(rates):
    charts.append(
        alt.Chart(df).mark_rect().encode(
            x=alt.X("contig:N", sort=contigs, title=None),
            y=alt.Y("sample:N", sort=y_order, title=None,
                    axis=None if (i or group) else alt.Axis()),
            color=alt.Color(f"{rate}:Q", scale=alt.Scale(scheme="viridis"),
                            legend=alt.Legend(title=rate, orient="bottom")),
            tooltip=["sample", "contig", alt.Tooltip(f"{rate}:Q", format=".4g"),
                     *EXTRA.get(rate, []), *([group] if group else [])],
        ).properties(title=rate, width=18 * len(contigs), height=row_h * len(y_order))
    )

alt.hconcat(*charts).resolve_scale(color="independent").save(snakemake.output[0])
