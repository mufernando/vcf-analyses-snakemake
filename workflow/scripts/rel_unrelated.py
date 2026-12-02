"""Keep one sample per group of relatives (KING PropIBD >= min_prop_ibd).

Samples are taken best-first by keep_by (higher is better; missing values last, ties by
name) and kept unless related to a sample already kept. A duplicate pair loses its worse
member; a chain of relatives keeps as many as it can, favouring the better samples.
"""
import sys

import polars as pl

sys.stderr = open(snakemake.log[0], "w")

p = snakemake.params
samples = list(p.samples)

seg = pl.read_csv(snakemake.input[0], separator="\t", schema_overrides={"ID1": pl.String, "ID2": pl.String})
pairs = seg.select(a="ID1", b="ID2", PropIBD="PropIBD")
if p.min_prop_ibd is None:
    pairs = pairs.clear()
else:
    pairs = pairs.filter(pl.col("PropIBD") >= p.min_prop_ibd)
pairs = pl.concat([pairs, pairs.select(a="b", b="a", PropIBD="PropIBD")])

meta = pl.DataFrame({"sample": samples})
if p.metadata:
    cols = list(dict.fromkeys(c for c in (p.keep_by, p.population) if c))
    meta = meta.join(pl.read_csv(p.metadata, separator="\t", infer_schema=False).select("sample", *cols),
                     on="sample", how="left")
if p.keep_by:
    meta = meta.with_columns(pl.col(p.keep_by).cast(pl.Float64))
    meta = meta.sort([p.keep_by, "sample"], descending=[True, False], nulls_last=True)
else:
    meta = meta.sort("sample")

kept, removed = [], []
for s in meta["sample"]:
    rel = pairs.filter((pl.col("a") == s) & pl.col("b").is_in(kept)).sort("PropIBD", descending=True)
    if rel.height:
        removed.append({"sample": s, "kept_relative": rel["b"][0], "PropIBD": rel["PropIBD"][0]})
    else:
        kept.append(s)

with open(snakemake.output.keep, "w") as f:
    f.write("#IID\n" + "".join(f"{s}\n" for s in kept))

removed = pl.DataFrame(removed, schema={"sample": pl.String, "kept_relative": pl.String, "PropIBD": pl.Float64})
info = meta.drop("sample").columns
removed = (
    removed.join(meta, on="sample", how="left")
    .join(meta.rename({c: f"kept_{c}" for c in info}), left_on="kept_relative", right_on="sample", how="left")
)
removed.write_csv(snakemake.output.removed, separator="\t")
print(f"kept {len(kept)} of {len(samples)} samples; removed {removed.height} relatives", file=sys.stderr)
