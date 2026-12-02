"""KING PropIBD heatmap of all samples, ordered by genetic distance, with strips on the edges.

Order: average-linkage clustering (optimal leaf order) on the distance implied by
plink2's GRM, d_ij = sqrt(G_ii + G_jj - 2 G_ij). Pairs KING does not list share no IBD
segment (PropIBD 0); the diagonal is left blank. Strips: population, and whether each
sample was kept or removed as a relative.
"""
import sys

import altair as alt
import numpy as np
import polars as pl
from scipy.cluster.hierarchy import leaves_list, linkage, optimal_leaf_ordering
from scipy.spatial.distance import squareform

sys.stderr = open(snakemake.log[0], "w")

pop = snakemake.params.population

samples = pl.read_csv(snakemake.input.ids, separator="\t", schema_overrides={"#IID": pl.String})["#IID"].to_list()
g = np.loadtxt(snakemake.input.rel)
diag = np.diag(g)
d = squareform(np.sqrt(np.clip(diag[:, None] + diag[None, :] - 2 * g, 0, None)), checks=False)
order = [samples[i] for i in leaves_list(optimal_leaf_ordering(linkage(d, "average"), d))]

seg = pl.read_csv(snakemake.input.seg, separator="\t", schema_overrides={"ID1": pl.String, "ID2": pl.String})
seg = seg.select(a="ID1", b="ID2", PropIBD="PropIBD", IBD1Seg="IBD1Seg", IBD2Seg="IBD2Seg", InfType="InfType")
seg = pl.concat([seg, seg.rename({"a": "b", "b": "a"}).select(seg.columns)])
pairs = pl.DataFrame({"a": samples}).join(pl.DataFrame({"b": samples}), how="cross").filter(pl.col("a") != pl.col("b"))
heat = pairs.join(seg, on=["a", "b"], how="left").with_columns(pl.col("PropIBD").fill_null(0.0))

# strips: (label, sample -> category)
removed = pl.read_csv(snakemake.input.removed, separator="\t", schema_overrides={"sample": pl.String})
status = pl.DataFrame({"sample": samples}).with_columns(
    group=pl.when(pl.col("sample").is_in(removed["sample"].implode()))
    .then(pl.lit("removed")).otherwise(pl.lit("kept")))
strips = []
if pop:
    meta = pl.read_csv(snakemake.params.metadata, separator="\t", infer_schema=False).select("sample", pop)
    strips.append((pop, pl.DataFrame({"sample": samples}).join(meta, on="sample", how="left")
                   .select("sample", group=pop)))
strips.append(("relatives", status))

step = max(3, min(12, 700 // len(samples)))
axis_order = [label for label, _ in strips] + order
x_enc = alt.X("a:N", sort=axis_order, title=None, axis=alt.Axis(labelAngle=-90))
y_enc = alt.Y("b:N", sort=axis_order, title=None)

layers = [
    alt.Chart(heat).mark_rect().encode(
        x=x_enc, y=y_enc,
        # sqrt scale: a few near-duplicate pairs would otherwise flatten the rest
        color=alt.Color("PropIBD:Q", scale=alt.Scale(scheme="viridis", type="sqrt", domainMin=0),
                        title="PropIBD"),
        tooltip=["a", "b", alt.Tooltip("PropIBD:Q", format=".4f"),
                 alt.Tooltip("IBD1Seg:Q", format=".4f"), alt.Tooltip("IBD2Seg:Q", format=".4f"), "InfType"],
    )
]
for label, lab in strips:
    # a strip row above (y = label) and a strip column on the left (x = label)
    data = pl.concat([lab.select(a="sample", b=pl.lit(label), group="group"),
                      lab.select(a=pl.lit(label), b="sample", group="group")])
    scale = (alt.Scale(domain=["kept", "removed"], range=["#d9d9d9", "#e45756"])
             if label == "relatives" else alt.Undefined)
    layers.append(alt.Chart(data).mark_rect().encode(
        x=x_enc, y=y_enc, color=alt.Color("group:N", title=label, scale=scale),
        tooltip=[alt.Tooltip("a:N", title="x"), alt.Tooltip("b:N", title="y"),
                 alt.Tooltip("group:N", title=label)],
    ))

cutoff = snakemake.params.min_prop_ibd
note = f"relatives: PropIBD >= {cutoff}, one kept per group" if cutoff is not None else "no relatives removed"
chart = (
    alt.layer(*layers)
    .resolve_scale(color="independent")
    .properties(width=alt.Step(step), height=alt.Step(step),
                title=alt.TitleParams("Proportion of genome shared IBD (KING --ibdseg)",
                                      subtitle=f"ordered by genetic distance (GRM); sqrt colour scale; {note}",
                                      anchor="start"))
)
chart.save(snakemake.output[0])
