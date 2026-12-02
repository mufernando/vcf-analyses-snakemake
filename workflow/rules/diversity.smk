"""Diversity: pi and dxy per population (pixy) from the all-sites VCFs, and Hudson FST.

pixy runs once per contig at the smallest window size. Larger windows are sums of its
windows (pixy's pi and dxy are sum(count_diffs) / sum(count_comparisons)), and the
genome-wide values are sums over all windows. Genome-wide FST is Hudson's ratio of
averages from those pi and dxy, so pixy's per-window FST is not needed.
"""

DIV = config["diversity"]
DIV_DIR = "results/diversity"
DIV_POP = DIV["population"]
DIV_WINDOWS = sorted(int(w) for w in DIV["window_sizes"])
DIV_PIXY_WINDOW = DIV_WINDOWS[0]


def _check_diversity_config():
    if not ALLSITES:
        raise WorkflowError("diversity needs all-sites VCFs: set inputs.allsites.dir")
    if METADATA is None:
        raise WorkflowError("diversity needs samples.metadata (with a population column)")
    if DIV_POP not in METADATA.columns:
        raise WorkflowError(f"diversity.population: column {DIV_POP!r} not in {config['samples']['metadata']}")
    if METADATA[DIV_POP].is_null().any() or (METADATA[DIV_POP] == "").any():
        raise WorkflowError(f"diversity.population: column {DIV_POP!r} has empty values")
    bad = [w for w in DIV_WINDOWS if w % DIV_PIXY_WINDOW]
    if bad:
        raise WorkflowError(
            f"diversity.window_sizes: {bad} are not multiples of the smallest size ({DIV_PIXY_WINDOW})"
        )
    if not isinstance(DIV["include_multiallelic"], bool):
        raise WorkflowError("diversity.include_multiallelic must be true or false")
    if not 0 <= float(DIV["min_sites_frac"]) <= 1:
        raise WorkflowError("diversity.min_sites_frac must be between 0 and 1")


_check_diversity_config()


def diversity_targets():
    return [
        f"{DIV_DIR}/genome_wide.tsv",
        f"{DIV_DIR}/pi_window_summary.tsv",
        *expand(f"{DIV_DIR}/pi_windows_{{w}}.tsv", w=DIV_WINDOWS),
        f"{DIV_DIR}/plots/pi_genome.html",
        f"{DIV_DIR}/plots/pi_distribution.html",
        f"{DIV_DIR}/plots/pi_vs_missing.html",
    ]


localrules:
    diversity_popfile,


# pixy needs a bgzipped, tabix-indexed VCF. Samples are not subset here: pixy ignores
# samples missing from the populations file.
rule diversity_vcf:
    input:
        get_allsites,
    output:
        vcf=f"{DIV_DIR}/vcf/{{contig}}.vcf.gz",
        tbi=f"{DIV_DIR}/vcf/{{contig}}.vcf.gz.tbi",
    threads: 4
    resources:
        runtime=120,
    log:
        "logs/diversity_vcf/{contig}.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "bcftools view --threads {threads} -Oz -o {output.vcf} --write-index=tbi {input} 2> {log}"


# Headerless sample<TAB>population, for SAMPLES only.
rule diversity_popfile:
    output:
        f"{DIV_DIR}/populations.txt",
    run:
        METADATA.select("sample", DIV_POP).write_csv(output[0], separator="\t", include_header=False)


# One output folder per contig: pixy writes temporary files into it.
rule diversity_pixy:
    input:
        vcf=f"{DIV_DIR}/vcf/{{contig}}.vcf.gz",
        tbi=f"{DIV_DIR}/vcf/{{contig}}.vcf.gz.tbi",
        pops=f"{DIV_DIR}/populations.txt",
    output:
        pi=f"{DIV_DIR}/pixy/{{contig}}/pixy_pi.txt",
        dxy=f"{DIV_DIR}/pixy/{{contig}}/pixy_dxy.txt",
    params:
        outdir=f"{DIV_DIR}/pixy/{{contig}}",
        window=DIV_PIXY_WINDOW,
        multiallelic="--include_multiallelic_snps" if DIV["include_multiallelic"] else "",
    threads: DIV["pixy"]["threads"]
    resources:
        mem_mb=DIV["pixy"]["mem_mb"],
        runtime=DIV["pixy"]["runtime"],
    log:
        "logs/diversity_pixy/{contig}.log",
    conda:
        "../envs/pixy.yaml"
    shell:
        "pixy --stats pi dxy --vcf {input.vcf} --populations {input.pops}"
        " --window_size {params.window} --n_cores {threads} {params.multiallelic}"
        " --output_folder {params.outdir} --output_prefix pixy > {log} 2>&1"


rule diversity_table:
    input:
        pi=expand(f"{DIV_DIR}/pixy/{{contig}}/pixy_pi.txt", contig=CONTIGS),
        dxy=expand(f"{DIV_DIR}/pixy/{{contig}}/pixy_dxy.txt", contig=CONTIGS),
    output:
        genome_wide=f"{DIV_DIR}/genome_wide.tsv",
        summary=f"{DIV_DIR}/pi_window_summary.tsv",
        windows=expand(f"{DIV_DIR}/pi_windows_{{w}}.tsv", w=DIV_WINDOWS),
    params:
        window_sizes=DIV_WINDOWS,
        min_sites_frac=float(DIV["min_sites_frac"]),
    resources:
        mem_mb=16000,
    log:
        "logs/diversity_table.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/diversity_table.py"


rule diversity_plot:
    input:
        windows=expand(f"{DIV_DIR}/pi_windows_{{w}}.tsv", w=DIV_WINDOWS),
        summary=f"{DIV_DIR}/pi_window_summary.tsv",
    output:
        genome=f"{DIV_DIR}/plots/pi_genome.html",
        distribution=f"{DIV_DIR}/plots/pi_distribution.html",
        missing=f"{DIV_DIR}/plots/pi_vs_missing.html",
    params:
        window_sizes=DIV_WINDOWS,
        contigs=CONTIGS,
        min_sites_frac=float(DIV["min_sites_frac"]),
    resources:
        mem_mb=16000,
    log:
        "logs/diversity_plot.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/diversity_plot.py"
