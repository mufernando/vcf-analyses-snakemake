"""PC1xPC2, PC2xPC3 and PC3xPC4, one row per colour column (interactive HTML)."""
import sys

import altair as alt
import polars as pl

sys.stderr = open(snakemake.log[0], "w")

PAIRS = [(1, 2), (2, 3), (3, 4)]
discrete = snakemake.params.discrete
continuous = snakemake.params.continuous

pcs = pl.read_csv(snakemake.input.eigenvec, separator="\t", schema_overrides={"#IID": pl.String})
pcs = pcs.rename({"#IID": "sample"}).select("sample", *[f"PC{i}" for i in range(1, 5)])
# all n-1 eigenvalues are computed, so their sum is the total variance
eigenval = pl.read_csv(snakemake.input.eigenval, has_header=False, new_columns=["v"])["v"]
pct = (100 * eigenval / eigenval.sum()).to_list()

counts = pl.read_csv(snakemake.input.snp_counts, separator="\t").filter(pl.col("contig") == "total")
n_snps = counts["n_pruned_in"].item()
p = snakemake.params
filters = [f"biallelic, MAF >= {p.maf}"]
if p.geno is not None:
    filters.append(f"missing <= {p.geno:g}")
filters.append(f"LD-pruned (--indep-pairwise {p.indep_pairwise})")
n_removed = pl.read_csv(snakemake.input.removed, separator="\t").height
title = alt.TitleParams(f"PCA on {n_snps:,} SNPs, {pcs.height} samples ({n_removed} relatives removed)",
                        subtitle=", ".join(filters), anchor="start")

df = pcs
if snakemake.params.metadata:
    meta = pl.read_csv(snakemake.params.metadata, separator="\t", infer_schema=False)
    meta = meta.select("sample", *dict.fromkeys(discrete + continuous))
    meta = meta.with_columns(pl.col(c).cast(pl.Float64) for c in continuous)
    df = df.join(meta, on="sample", how="left")

tooltip = ["sample", *dict.fromkeys(discrete + continuous),
           *[alt.Tooltip(f"PC{i}:Q", format=".4f") for i in range(1, 5)]]


def label(i):
    return f"PC{i} ({pct[i - 1]:.1f}%)"


def panel(a, b, color):
    chart = alt.Chart(df).mark_circle(size=60, opacity=0.85).encode(
        x=alt.X(f"PC{a}:Q", scale=alt.Scale(zero=False), title=label(a)),
        y=alt.Y(f"PC{b}:Q", scale=alt.Scale(zero=False), title=label(b)),
        tooltip=tooltip,
    ).properties(width=280, height=280)
    return chart.encode(color=color) if color is not None else chart


def row(color):
    return alt.hconcat(*[panel(a, b, color) for a, b in PAIRS]).resolve_scale(color="shared")


colors = [alt.Color(f"{c}:N", title=c) for c in discrete]
colors += [alt.Color(f"{c}:Q", title=c, scale=alt.Scale(scheme="viridis"),
                     legend=alt.Legend(format=".3~s"))
           for c in continuous]

chart = alt.vconcat(*[row(c) for c in (colors or [None])], title=title).resolve_scale(color="independent")
chart.save(snakemake.output[0])
