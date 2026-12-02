"""Windowed pi per population: along the genome, its distribution, and against missing data."""
import re
import sys

import altair as alt
import polars as pl

sys.stderr = open(snakemake.log[0], "w")
alt.data_transformers.disable_max_rows()

windows = snakemake.params.window_sizes
min_sites_frac = snakemake.params.min_sites_frac
contigs = sorted(snakemake.params.contigs, key=lambda c: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", c)])
N_BINS = 40

win = pl.concat(
    pl.read_csv(p, separator="\t", infer_schema_length=None,
                schema_overrides={"population": pl.String, "contig": pl.String})
    for p in snakemake.input.windows
).filter(pl.col("contig").is_in(contigs))
summary = pl.read_csv(snakemake.input.summary, separator="\t", schema_overrides={"population": pl.String})
kept = win.filter("kept")
pop_color = alt.Color("population:N", title="population")


def kb(w):
    return f"{w // 1000} kb"


# --- pi along the genome (largest window size) -------------------------------------
w_max = windows[-1]
lengths = kept.filter(pl.col("window_size") == w_max).group_by("contig").agg(pl.col("end").max())
offsets = dict(
    zip(contigs, [0, *pl.Series([dict(lengths.iter_rows()).get(c, 0) for c in contigs]).cum_sum().to_list()[:-1]])
)
genome = (
    kept.filter(pl.col("window_size") == w_max)
    .with_columns(
        pos_mb=(pl.col("start") + pl.col("contig").replace_strict(offsets)) / 1e6,
        contig_parity=(pl.col("contig").replace_strict({c: i % 2 for i, c in enumerate(contigs)})).cast(pl.String),
    )
    .select("population", "contig", "start", "end", "pos_mb", "contig_parity", "pi", "no_sites", "missing_frac")
)
mids = {c: round((offsets[c] + dict(lengths.iter_rows()).get(c, 0) / 2) / 1e6, 3) for c in contigs}
contig_labels = " : ".join(f"datum.value == {m} ? '{c}'" for c, m in mids.items()) + " : ''"
genome_chart = (
    alt.Chart(genome)
    .mark_circle(size=8, opacity=0.6)
    .encode(
        x=alt.X("pos_mb:Q", title=None, scale=alt.Scale(nice=False),
                axis=alt.Axis(grid=False, values=list(mids.values()), labelExpr=contig_labels, labelAngle=0)),
        y=alt.Y("pi:Q", title="π"),
        color=alt.Color("contig_parity:N", scale=alt.Scale(range=["#4c78a8", "#9ecae9"]), legend=None),
        tooltip=["population", "contig", "start", "end", alt.Tooltip("pi:Q", format=".5f"),
                 "no_sites", alt.Tooltip("missing_frac:Q", format=".3f")],
    )
    .properties(width=1100, height=140)
    .facet(row=alt.Row("population:N", title=None))
    .properties(title=f"π in {kb(w_max)} windows (windows with ≥ {min_sites_frac:.0%} of bp in the VCF)")
)
genome_chart.save(snakemake.output.genome)


# --- distribution of window pi + spread vs window size --------------------------------
def binned(df, col, by, unit=False):
    """Equal-width bins of `col` per `by` group: over [0, 1] if `unit`, else from the minimum to
    the 99.5th percentile, dropping the values above it (the long right tail of pi)."""
    lo = pl.lit(0.0) if unit else pl.col(col).min().over(by)
    hi = pl.lit(1.0) if unit else pl.col(col).quantile(0.995).over(by)
    # bounds are fixed before filtering, so the dropped tail does not move them
    df = df.with_columns(_lo=lo, _width=(hi - lo) / N_BINS).filter(pl.col(col) <= pl.col("_lo") + N_BINS * pl.col("_width"))
    return df.with_columns(
        **{f"{col}_bin": ((pl.col(col) - pl.col("_lo")) / pl.col("_width")).floor().clip(0, N_BINS - 1)
           * pl.col("_width") + pl.col("_lo")},
        **{f"{col}_width": pl.col("_width")},
    ).drop("_lo", "_width")


hist = (
    binned(kept, "pi", "window_size")
    .group_by("population", "window_size", "pi_bin", "pi_width")
    .agg(n=pl.len())
    .with_columns(density=pl.col("n") / pl.col("n").sum().over("population", "window_size") / pl.col("pi_width"))
    .with_columns(pi_mid=pl.col("pi_bin") + pl.col("pi_width") / 2, window=pl.col("window_size") // 1000)
    .sort("population", "window_size", "pi_bin")
)
dist = (
    alt.Chart(hist)
    .mark_line(interpolate="step", strokeWidth=2)
    .encode(
        x=alt.X("pi_mid:Q", title="π per window (up to its 99.5th percentile)"),
        y=alt.Y("density:Q", title="density"),
        color=pop_color,
        tooltip=["population", alt.Tooltip("pi_mid:Q", format=".5f", title="π (bin centre)"), "n"],
    )
    .properties(width=300, height=200)
    .facet(column=alt.Column("window:O", title="window (kb)"))
    .resolve_scale(x="independent", y="independent")
)
spread_long = summary.unpivot(
    index=["population", "window_size", "n_kept"], on=["pi_var", "pi_cv"], variable_name="metric"
).with_columns(window=pl.col("window_size") // 1000)
spread = (
    alt.Chart(spread_long)
    .mark_line(point=alt.OverlayMarkDef(size=60), strokeWidth=2)
    .encode(
        x=alt.X("window:O", title="window (kb)", axis=alt.Axis(labelAngle=0)),
        y=alt.Y("value:Q", title=None, scale=alt.Scale(zero=False)),
        color=pop_color,
        tooltip=["population", "window", "metric", alt.Tooltip("value:Q", format=".3g"), "n_kept"],
    )
    .properties(width=220, height=200)
    .facet(column=alt.Column("metric:N", title=None,
                             header=alt.Header(labelExpr="datum.value == 'pi_var' ? 'variance of π' : 'CV of π'")))
    .resolve_scale(y="independent")
)
alt.vconcat(dist, spread).properties(
    title=f"π across windows (windows with ≥ {min_sites_frac:.0%} of bp in the VCF)"
).save(snakemake.output.distribution)


# --- pi against per-window missing data (2D histograms) -------------------------------
def heat(df, x, x_title, rho_col):
    """Window counts in pi x `x` bins, rows = population, columns = window size."""
    d = binned(binned(df.filter(pl.col("pi").is_not_null()), x, "window_size", unit=True), "pi", "window_size")
    cells = (
        d.group_by("population", "window_size", f"{x}_bin", f"{x}_width", "pi_bin", "pi_width")
        .agg(n=pl.len())
        .with_columns(x1=pl.col(f"{x}_bin") + pl.col(f"{x}_width"), y1=pl.col("pi_bin") + pl.col("pi_width"))
        .join(summary.select("population", "window_size", rho_col), on=["population", "window_size"])
        .with_columns(
            window=pl.col("window_size") // 1000,
            rho=pl.format("ρ = {}", pl.col(rho_col).round(2)),
            first=pl.int_range(pl.len()).over("population", "window_size") == 0,
        )
    )
    rect = (
        alt.Chart()
        .mark_rect()
        .encode(
            x=alt.X(f"{x}_bin:Q", title=x_title),
            x2="x1:Q",
            y=alt.Y("pi_bin:Q", title="π"),
            y2="y1:Q",
            color=alt.Color("n:Q", title="windows", scale=alt.Scale(type="log", scheme="blues")),
            tooltip=["population", "window_size", alt.Tooltip(f"{x}_bin:Q", format=".3f", title=f"{x} (bin start)"),
                     alt.Tooltip("pi_bin:Q", format=".5f", title="π (bin start)"), "n"],
        )
    )
    rho = (
        alt.Chart()
        .mark_text(align="right", baseline="top", fontSize=12)
        .encode(text="rho:N", x=alt.value(215), y=alt.value(5))
        .transform_filter("datum.first")
    )
    return (
        alt.layer(rect, rho, data=cells)
        .properties(width=220, height=160)
        .facet(row=alt.Row("population:N", title=None), column=alt.Column("window:O", title="window (kb)"))
        .resolve_scale(y="independent")
    )


alt.vconcat(
    heat(kept, "missing_frac", "missing fraction of pairwise comparisons", "spearman_pi_missing_frac").properties(
        title="π vs missing genotypes at the window's sites (kept windows; ρ = Spearman)"
    ),
    heat(win, "called_frac", "fraction of window bp in the VCF", "spearman_pi_called_frac").properties(
        title=f"π vs sites present (all windows; kept if ≥ {min_sites_frac}; ρ = Spearman over kept windows)"
    ),
).save(snakemake.output.missing)
