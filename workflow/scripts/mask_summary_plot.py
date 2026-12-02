"""Mask metrics per sample ({by}=sample) or per metadata group ({by}=column)."""
import sys

import altair as alt
import polars as pl

sys.stderr = open(snakemake.log[0], "w")

by = snakemake.wildcards.by
hue = snakemake.params.color_by
cols = list(dict.fromkeys(c for c in ("sample", by, hue) if c))

df = pl.read_csv(snakemake.input[0], separator="\t", schema_overrides={"sample": pl.String})
# masked_frac is all-null when the VCFs give no contig lengths: fall back to bp
metrics = ["masked_frac" if df["masked_frac"].is_not_null().any() else "masked_bp",
           "n_blocks", "mean_block_bp"]
long = df.unpivot(index=cols, on=metrics, variable_name="metric")

y = alt.Y("value:Q", title=None, scale=alt.Scale(zero=False))
tooltip = [*cols, "metric:N", "value:Q"]

if by == "sample":
    # samples ordered by colour group, then by masked amount
    order = df.sort([c for c in (hue, metrics[0]) if c])["sample"].to_list()
    chart = alt.Chart(long).mark_circle(size=50, opacity=0.8).encode(
        x=alt.X("sample:N", sort=order, axis=alt.Axis(labelAngle=-90)),
        y=y, tooltip=tooltip,
    )
    if hue:
        chart = chart.encode(color=f"{hue}:N")
    width = max(300, 12 * df.height)
else:
    base = alt.Chart().encode(x=alt.X(f"{by}:N", title=by))
    box = base.mark_boxplot(outliers=False, opacity=0.4, color="lightgray").encode(y=y)
    pts = base.mark_circle(size=40, opacity=0.8).encode(
        y=y, xOffset="jitter:Q", tooltip=tooltip,
        color=alt.Color(f"{hue or by}:N"),
    ).transform_calculate(jitter="random()")
    chart = alt.layer(box, pts, data=long)
    width = max(200, 60 * df[by].n_unique())

chart = (
    chart.properties(width=width, height=180)
    .facet(row=alt.Row("metric:N", sort=metrics, title=None))
    .resolve_scale(y="independent")
)
chart.save(snakemake.output[0])
