"""Input discovery, validation, and helper functions shared by all rule files."""

import os
import re

import polars as pl
from snakemake.exceptions import WorkflowError


# -----------------------------------------------------------------------------
# File discovery
# -----------------------------------------------------------------------------
def discover(kind, required_groups):
    """Match basenames in config['inputs'][kind]['dir'] against its regex.

    Returns {key_tuple: path}, where key_tuple holds the named groups listed in
    `required_groups`, in that order.
    """
    spec = config["inputs"][kind]
    pattern = re.compile(spec["regex"])
    missing = set(required_groups) - set(pattern.groupindex)
    if missing:
        raise WorkflowError(
            f"inputs.{kind}.regex must define named group(s) {sorted(missing)}, "
            f"e.g. (?P<{sorted(missing)[0]}>...)"
        )
    if not os.path.isdir(spec["dir"]):
        raise WorkflowError(f"inputs.{kind}.dir does not exist: {spec['dir']}")

    hits = {}
    for name in sorted(os.listdir(spec["dir"])):
        m = pattern.fullmatch(name)
        if not m:
            continue
        key = tuple(m.group(g) for g in required_groups)
        if key in hits:
            raise WorkflowError(
                f"inputs.{kind}: two files map to {dict(zip(required_groups, key))}: "
                f"{hits[key]} and {name}. Tighten the regex."
            )
        hits[key] = os.path.join(spec["dir"], name)
    if not hits:
        raise WorkflowError(
            f"inputs.{kind}: no files in {spec['dir']} match {spec['regex']!r}"
        )
    return hits


def keep_contig(contig):
    cfg = config.get("contigs", {}) or {}
    keep = cfg.get("include") or []
    exclude = cfg.get("exclude_regex")
    if keep and contig not in keep:
        return False
    if exclude and re.fullmatch(exclude, contig):
        return False
    return True


# Variant VCFs: {contig: path}
VCFS = {k[0]: v for k, v in discover("vcf", ["contig"]).items() if keep_contig(k[0])}
CONTIGS = list(VCFS)  # sorted lexically by filename; TODO natural sort if needed
if not CONTIGS:
    raise WorkflowError("No contigs left after applying config['contigs'] filters.")

# Masks: {(sample, contig): path}
MASKS = {
    k: v for k, v in discover("masks", ["sample", "contig"]).items() if k[1] in VCFS
}
_excluded = set((config.get("samples") or {}).get("exclude") or [])
SAMPLES = sorted({s for s, _ in MASKS} - _excluded)

# Optional all-sites VCFs: {contig: path}
ALLSITES = {}
if config["inputs"].get("allsites", {}).get("dir"):
    ALLSITES = {
        k[0]: v for k, v in discover("allsites", ["contig"]).items() if k[0] in VCFS
    }

# Optional sample metadata
METADATA = None
_meta_path = (config.get("samples") or {}).get("metadata")
if _meta_path:
    METADATA = pl.read_csv(_meta_path, separator="\t", infer_schema=False).filter(
        pl.col("sample").is_in(SAMPLES)
    )


# -----------------------------------------------------------------------------
# Validation (cheap, parse-time checks only; never opens the VCFs)
# -----------------------------------------------------------------------------
def _validate():
    errors = []
    for s in SAMPLES:
        absent = [c for c in CONTIGS if (s, c) not in MASKS]
        if absent:
            errors.append(f"sample {s} has no mask for contig(s): {', '.join(absent)}")
    if ALLSITES and set(ALLSITES) != set(CONTIGS):
        errors.append(
            "all-sites VCFs missing for contig(s): "
            + ", ".join(sorted(set(CONTIGS) - set(ALLSITES)))
        )
    if METADATA is not None and set(METADATA["sample"]) != set(SAMPLES):
        errors.append(
            "samples in masks but not in metadata: "
            + ", ".join(sorted(set(SAMPLES) - set(METADATA["sample"])))
        )
    if errors:
        raise WorkflowError("Input validation failed:\n  - " + "\n  - ".join(errors))


_validate()


wildcard_constraints:
    contig="|".join(map(re.escape, CONTIGS)),
    sample="|".join(map(re.escape, SAMPLES)),


# -----------------------------------------------------------------------------
# Input functions
# -----------------------------------------------------------------------------
def get_vcf(wildcards):
    return VCFS[wildcards.contig]


def get_allsites(wildcards):
    return ALLSITES[wildcards.contig]


def get_masks_for_contig(wildcards):
    """All sample masks for one contig, in SAMPLES order."""
    return [MASKS[(s, wildcards.contig)] for s in SAMPLES]
