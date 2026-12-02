"""Per-sample mask summary: masked bp and number of mask blocks, by sample and group."""

MS = config["mask_summary"]


def _check_mask_summary_config():
    cols = list(MS.get("group_by") or [])
    if MS.get("color_by"):
        cols.append(MS["color_by"])
    if "sample" in cols:
        raise WorkflowError("mask_summary: 'sample' is always plotted; leave it out of group_by/color_by")
    if not cols:
        return
    if METADATA is None:
        raise WorkflowError(f"mask_summary uses metadata column(s) {cols}, but samples.metadata is null")
    absent = [c for c in cols if c not in METADATA.columns]
    if absent:
        raise WorkflowError(f"mask_summary: column(s) {absent} not in {config['samples']['metadata']}")


_check_mask_summary_config()


def mask_summary_targets():
    return [
        "results/mask_summary/mask_stats.tsv",
        "results/mask_summary/mask_stats_by_contig.tsv",
        *expand("results/mask_summary/plots/{by}.html", by=["sample", *(MS.get("group_by") or [])]),
    ]


# Contig lengths from the ##contig header lines (no index needed; empty if absent).
rule mask_contig_lengths:
    input:
        [VCFS[c] for c in CONTIGS],
    output:
        "results/mask_summary/contig_lengths.tsv",
    params:
        contigs=CONTIGS,
    log:
        "logs/mask_contig_lengths.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        """
        (vcfs=({input}); contigs=({params.contigs})
        printf 'contig\\tcontig_bp\\n' > {output}
        for i in "${{!contigs[@]}}"; do
            bcftools view -h "${{vcfs[$i]}}" \
              | awk -v c="${{contigs[$i]}}" -v OFS='\\t' \
                  'match($0, /^##contig=<ID=[^,>]+/) && substr($0, 14, RLENGTH - 13) == c \
                   && match($0, /length=[0-9]+/) {{print c, substr($0, RSTART + 7, RLENGTH - 7)}}' \
              >> {output}
        done) 2> {log}
        """


# Sort + merge each sample's mask (overlapping or bookended intervals become one
# block), then count blocks and masked bp: sample, contig, n_blocks, masked_bp.
rule mask_blocks:
    input:
        get_masks_for_contig,
    output:
        "results/mask_summary/blocks/{contig}.tsv",
    params:
        samples=SAMPLES,
    log:
        "logs/mask_blocks/{contig}.log",
    conda:
        "../envs/bedtools.yaml"
    shell:
        """
        (set -o pipefail; masks=({input}); samples=({params.samples})
        printf 'sample\\tcontig\\tn_blocks\\tmasked_bp\\n' > {output}
        for i in "${{!samples[@]}}"; do
            bedtools sort -i "${{masks[$i]}}" | bedtools merge \
              | awk -v s="${{samples[$i]}}" -v c={wildcards.contig} -v OFS='\\t' \
                  '{{n++; bp += $3 - $2}} END {{print s, c, n + 0, bp + 0}}' \
              >> {output}
        done) 2> {log}
        """


rule mask_summary_table:
    input:
        blocks=expand("results/mask_summary/blocks/{contig}.tsv", contig=CONTIGS),
        lengths="results/mask_summary/contig_lengths.tsv",
    output:
        by_contig="results/mask_summary/mask_stats_by_contig.tsv",
        by_sample="results/mask_summary/mask_stats.tsv",
    params:
        metadata=config["samples"]["metadata"],
    log:
        "logs/mask_summary_table.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/mask_summary_table.py"


rule mask_summary_plot:
    input:
        "results/mask_summary/mask_stats.tsv",
    output:
        "results/mask_summary/plots/{by}.html",
    params:
        color_by=MS.get("color_by"),
    log:
        "logs/mask_summary_plot/{by}.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/mask_summary_plot.py"
