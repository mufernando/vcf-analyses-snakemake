"""fastmixture ancestry bars, one row per K, clusters aligned across K by pong.

For each K this plots the run that pong's best_alignment_across_K.txt aligns (a run of
the major mode). That file maps each of K_max slots to a cluster of the run; a cluster
takes the colour of its first slot, so colours carry over across K and a cluster that
splits keeps its colour in one child.
"""
import os
import re
import sys

import altair as alt
import polars as pl

sys.stderr = open(snakemake.log[0], "w")

pong_dir = snakemake.input.pong
Ks = sorted(snakemake.params.K)
pop = snakemake.params.population

summary = open(os.path.join(pong_dir, "result_summary.txt")).read()
n_runs = {int(k): int(n) for k, n in re.findall(r"K=(\d+)\nNumber of runs: (\d+)", summary)}
# runs in each K's major mode
majors = re.findall(r"Major mode: (\S+)", summary)
mode_size = {int(re.match(r"k(\d+)", r).group(1)): int(n)
             for r, n in re.findall(r"^\t(k\d+s\d+) represents (\d+) runs", summary, re.M) if r in majors}

# run aligned for each K and its expanded permutation (cluster shown in each slot)
across = os.path.join(pong_dir, "best_alignment_across_K.txt")
if os.path.exists(across):
    rows = re.findall(r"^(k(\d+)s\d+)\t([\d\t]+)$", open(across).read(), re.M)
    aligned = {int(k): (run, [int(x) for x in perm.split()]) for run, k, perm in rows}
else:  # a single K: pong writes no across-K alignment
    K = Ks[0]
    aligned = {K: (re.search(r"Major mode: (\S+)", summary).group(1), list(range(1, K + 1)))}

fam = pl.read_csv(snakemake.input.fam, separator="\t", has_header=False,
                  new_columns=["fid", "sample", "pat", "mat", "sex", "pheno"],
                  schema_overrides={"sample": pl.String}).select("sample")
if pop:
    meta = pl.read_csv(snakemake.params.metadata, separator="\t", infer_schema=False)
    fam = fam.join(meta.select("sample", pop), on="sample", how="left", maintain_order="left")

long = []
for K in Ks:
    run, perm = aligned[K]
    q_path = next(os.path.join(pong_dir, "runs", f) for f in os.listdir(os.path.join(pong_dir, "runs"))
                  if re.fullmatch(rf"{run}(_reprun)?\.Q", f))
    q = pl.read_csv(q_path, separator=" ", has_header=False, new_columns=[str(c) for c in range(1, K + 1)])
    slot = {c: perm.index(c) + 1 for c in range(1, K + 1)}  # first slot showing cluster c
    long.append(
        pl.concat([fam, q], how="horizontal")
        .unpivot(index=fam.columns, variable_name="cluster", value_name="q")
        .with_columns(K=pl.lit(K), slot=pl.col("cluster").cast(pl.Int64).replace_strict(slot))
        .with_columns(ancestry=pl.format("C{}", pl.col("slot")))
    )
long = pl.concat(long)

# samples by population, then by main ancestry at K_max (and its proportion)
kmax = long.filter(pl.col("K") == Ks[-1])
main = kmax.sort("q", descending=True).group_by("sample", maintain_order=True).first()
order = main.sort([*([pop] if pop else []), "slot", "q"], descending=[*([False] if pop else []), False, True])
order = order["sample"].to_list()

n_slots = max(Ks)
# ancestry palette differs from the population colours (default scheme) of the strip
colors = alt.Color("ancestry:N", title="ancestry",
                   scale=alt.Scale(domain=[f"C{i}" for i in range(1, n_slots + 1)],
                                   scheme="set2" if n_slots <= 8 else "tableau20"))
tooltip = ["sample", *([pop] if pop else []), "ancestry:N", alt.Tooltip("q:Q", format=".3f")]
x_enc = alt.X("sample:N", sort=order, title=None)


def k_chart(K, last):
    title = f"K={K}: run {aligned[K][0]}, major mode {mode_size.get(K, '?')}/{n_runs.get(K, '?')} runs"
    return alt.Chart(long.filter(pl.col("K") == K)).mark_bar(width={"band": 1}).encode(
        x=x_enc.axis(labels=last, ticks=last, labelAngle=-90),
        y=alt.Y("q:Q", title=f"K={K}", scale=alt.Scale(domain=[0, 1]), axis=alt.Axis(values=[0, 0.5, 1])),
        color=colors,
        order=alt.Order("slot:Q"),
        tooltip=tooltip,
    ).properties(width=alt.Step(10), height=80,
                 title=alt.TitleParams(title, fontSize=11, anchor="start"))


# one ancestry legend for all K; population strip under the bars, carrying the labels
rows = [alt.vconcat(*[k_chart(K, last=not pop and K == Ks[-1]) for K in Ks], spacing=6)]
if pop:
    rows.append(alt.Chart(fam).mark_rect().encode(
        x=x_enc.axis(labelAngle=-90),
        color=alt.Color(f"{pop}:N", title=pop),
        tooltip=["sample", pop],
    ).properties(width=alt.Step(10), height=12))

counts = pl.read_csv(snakemake.input.snp_counts, separator="\t").filter(pl.col("contig") == "total")
n_removed = pl.read_csv(snakemake.input.removed, separator="\t").height
title = alt.TitleParams(f"fastmixture on {counts['n_pruned_in'].item():,} LD-pruned SNPs, "
                        f"{fam.height} samples ({n_removed} relatives removed)",
                        subtitle="clusters aligned across runs and K by pong", anchor="start")
chart = alt.vconcat(*rows, title=title, spacing=6).resolve_scale(color="independent")
chart.save(snakemake.output[0])
