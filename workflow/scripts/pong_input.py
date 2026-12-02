"""pong inputs: filemap, ind2pop (one label per Q row, .fam order) and population order."""
import os
import sys

import polars as pl

sys.stderr = open(snakemake.log[0], "w")

out = snakemake.output
filemap_dir = os.path.dirname(out.filemap)

# run IDs need a letter and no period; Q paths are relative to the filemap
with open(out.filemap, "w") as f:
    for K in snakemake.params.K:
        for s in snakemake.params.seeds:
            q = f"{os.path.dirname(snakemake.input.q[0])}/fastmixture.K{K}.s{s}.Q"
            f.write(f"k{K}s{s}\t{K}\t{os.path.relpath(q, filemap_dir)}\n")

pop = snakemake.params.population
fam = pl.read_csv(snakemake.input.fam, separator="\t", has_header=False,
                  new_columns=["fid", "sample", "pat", "mat", "sex", "pheno"],
                  schema_overrides={"sample": pl.String})
if pop:
    meta = pl.read_csv(snakemake.params.metadata, separator="\t", infer_schema=False)
    # pong labels cannot contain whitespace
    labels = fam.join(meta.select("sample", pop), on="sample", how="left", maintain_order="left")[pop]
    labels = labels.str.replace_all(r"\s+", "_")
    labels.to_frame().write_csv(out.ind2pop, include_header=False)
    labels.unique().sort().to_frame().write_csv(out.pop_order, include_header=False)
else:
    open(out.ind2pop, "w").close()
    open(out.pop_order, "w").close()
