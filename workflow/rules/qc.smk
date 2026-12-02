"""Per-sample QC metrics on biallelic polymorphic SNPs, plotted against covariates."""

QC = config["qc"]


def _check_qc_config():
    cols = [x for x in QC["x"] if x != "mean_dp"]
    cols += [c for c in (QC.get("color_by"), QC.get("facet_by")) if c]
    if not cols:
        return
    if METADATA is None:
        raise WorkflowError(f"qc uses metadata column(s) {cols}, but samples.metadata is null")
    absent = [c for c in cols if c not in METADATA.columns]
    if absent:
        raise WorkflowError(f"qc: column(s) {absent} not in {config['samples']['metadata']}")


_check_qc_config()


def qc_targets():
    return [
        "results/qc/sample_metrics.tsv",
        "results/qc/sample_contig_metrics.tsv",
        "results/qc/plots/per_contig.html",
        *expand("results/qc/plots/{x}.html", x=QC["x"]),
    ]


# Biallelic SNPs polymorphic among SAMPLES (-c 1:minor: both alleles seen), after
# trimming ALT alleles carried only by dropped samples (-a); INFO/AC,AN recomputed.
# Masking is assumed to be done upstream (masked genotypes already missing).
rule qc_biallelic:
    input:
        get_vcf,
    output:
        temp("results/qc/biallelic/{contig}.bcf"),
    params:
        samples=",".join(SAMPLES),
    log:
        "logs/qc_biallelic/{contig}.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "(bcftools view -s {params.samples} -a -Ou {input}"
        " | bcftools view -m2 -M2 -v snps -c 1:minor -Ou"
        " | bcftools +fill-tags -Ob -o {output} -- -t AC,AN) 2> {log}"


# PSC lines: per-sample ref/alt/het/missing counts (diploid and haploid) and mean DP.
rule qc_stats:
    input:
        "results/qc/biallelic/{contig}.bcf",
    output:
        "results/qc/bcftools_stats/{contig}.txt",
    log:
        "logs/qc_stats/{contig}.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "bcftools stats -s - {input} > {output} 2> {log}"


# bcftools stats does not count singletons for haploid genotypes, so count
# carriers of AC==1 (singleton) and AC==2 (doubleton) sites directly, in total
# and C>A/G>T (REF>ALT).
rule qc_low_ac:
    input:
        "results/qc/biallelic/{contig}.bcf",
    output:
        "results/qc/low_ac/{contig}.tsv",
    log:
        "logs/qc_low_ac/{contig}.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        """
        (bcftools query -i 'INFO/AC<=2 && GT="alt"' -f '[%SAMPLE\\t%INFO/AC\\t%REF%ALT\\n]' {input} \
          | awk -v OFS='\\t' '
              BEGIN {{print "sample", "n_singletons", "n_singletons_CA_GT", "n_doubletons", "n_doubletons_CA_GT"}}
              {{seen[$1] = 1; n[$1, $2]++; if ($3 == "CA" || $3 == "GT") ca[$1, $2]++}}
              END {{for (s in seen) print s, n[s, 1] + 0, ca[s, 1] + 0, n[s, 2] + 0, ca[s, 2] + 0}}' \
          > {output}) 2> {log}
        """


rule qc_sample_metrics:
    input:
        stats=expand("results/qc/bcftools_stats/{contig}.txt", contig=CONTIGS),
        low_ac=expand("results/qc/low_ac/{contig}.tsv", contig=CONTIGS),
    output:
        genome="results/qc/sample_metrics.tsv",
        per_contig="results/qc/sample_contig_metrics.tsv",
    params:
        samples=SAMPLES,
        contigs=CONTIGS,
        metadata=config["samples"]["metadata"],
    log:
        "logs/qc_sample_metrics.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/qc_sample_metrics.py"


rule qc_plot:
    input:
        "results/qc/sample_metrics.tsv",
    output:
        "results/qc/plots/{x}.html",
    wildcard_constraints:
        x="|".join(map(re.escape, QC["x"])),
    params:
        color_by=QC.get("color_by"),
        facet_by=QC.get("facet_by"),
    log:
        "logs/qc_plot/{x}.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/qc_plot.py"


# Samples x contigs heatmap of per-contig rates, samples grouped by qc.color_by.
rule qc_plot_contigs:
    input:
        "results/qc/sample_contig_metrics.tsv",
    output:
        "results/qc/plots/per_contig.html",
    params:
        color_by=QC.get("color_by"),
        contigs=CONTIGS,
    log:
        "logs/qc_plot_contigs.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/qc_plot_contigs.py"
