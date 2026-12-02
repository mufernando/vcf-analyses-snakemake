"""Relatedness: PCA (plink2), admixture (fastmixture + pong) and IBD sharing (KING).

SNP sets: KING uses the biallelic SNPs left after the missingness (optional) and MAF
filters, on all samples, unpruned. PCA and fastmixture use the same filters on the kept
samples, then LD pruning.

Samples: KING runs first, on every sample. One sample is kept per group of relatives
(the best by relatives.keep_by); filters, pruning, PCA and fastmixture use the kept set.
"""

REL = config["relatedness"]
REL_DIR = "results/relatedness"
POP = REL.get("population")
PCA_COLORS = list(REL["pca"].get("color_discrete") or []) + list(REL["pca"].get("color_continuous") or [])
ADMIX_K = [int(k) for k in REL["admixture"]["K"]]
ADMIX_SEEDS = list(range(1, int(REL["admixture"]["seeds"]) + 1))
RELATIVES = REL.get("relatives") or {}
KEEP_BY = RELATIVES.get("keep_by")


def _check_relatedness_config():
    if len(SAMPLES) < 5:
        raise WorkflowError(f"relatedness: PC1-PC4 need at least 5 samples, found {len(SAMPLES)}")
    if len(REL["indep_pairwise"]) != 3:
        raise WorkflowError("relatedness.indep_pairwise must be [window, step, r2], e.g. [50kb, 1, 0.2]")
    if not ADMIX_K or min(ADMIX_K) < 2:
        raise WorkflowError("relatedness.admixture.K must list values >= 2")
    cols = PCA_COLORS + ([POP] if POP else []) + ([KEEP_BY] if KEEP_BY else [])
    if not cols:
        return
    if METADATA is None:
        raise WorkflowError(f"relatedness uses metadata column(s) {cols}, but samples.metadata is null")
    absent = [c for c in cols if c not in METADATA.columns]
    if absent:
        raise WorkflowError(f"relatedness: column(s) {absent} not in {config['samples']['metadata']}")


_check_relatedness_config()


def relatedness_targets():
    return [
        f"{REL_DIR}/snp_counts.tsv",
        f"{REL_DIR}/pca/pca.eigenvec",
        f"{REL_DIR}/plots/pca.html",
        f"{REL_DIR}/admixture/pong",
        f"{REL_DIR}/plots/admixture.html",
        f"{REL_DIR}/king/king.seg",
        f"{REL_DIR}/king/related_removed.tsv",
        f"{REL_DIR}/plots/kinship.html",
    ]


# plink2's --memory is its workspace; leave headroom under the Slurm cgroup limit.
def _plink_mem(wildcards, resources):
    return int(resources.mem_mb * 0.8)


# -----------------------------------------------------------------------------
# Shared SNP sets
# -----------------------------------------------------------------------------
# Records in the input VCF, for the per-step SNP counts.
rule rel_count_input:
    input:
        get_vcf,
    output:
        f"{REL_DIR}/counts/{{contig}}.n_records",
    log:
        "logs/rel_count_input/{contig}.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "(set -o pipefail; bcftools view -H -G {input} | wc -l > {output}) 2> {log}"


# Biallelic SNPs among SAMPLES, ALT alleles carried only by dropped samples trimmed (-a).
# Written as VCF, not BCF: plink2 reads haploid GTs from BCF as hets, but from VCF as
# homozygous diploid (correct allele frequencies).
rule rel_vcf:
    input:
        get_vcf,
    output:
        temp(f"{REL_DIR}/vcf/{{contig}}.vcf.gz"),
    params:
        samples=",".join(SAMPLES),
    log:
        "logs/rel_vcf/{contig}.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "(bcftools view -s {params.samples} -a -Ou {input}"
        " | bcftools view -m2 -M2 -v snps -Oz -o {output}) 2> {log}"


# All biallelic SNPs to pgen, with unique IDs (chr:pos:ref:alt).
rule rel_import:
    input:
        f"{REL_DIR}/vcf/{{contig}}.vcf.gz",
    output:
        multiext(f"{REL_DIR}/biallelic/{{contig}}", ".pgen", ".pvar", ".psam"),
    params:
        prefix=f"{REL_DIR}/biallelic/{{contig}}",
        mem=_plink_mem,
    threads: 4
    resources:
        mem_mb=8000,
    log:
        "logs/rel_import/{contig}.log",
    conda:
        "../envs/plink2.yaml"
    shell:
        "plink2 --vcf {input} --allow-extra-chr --set-all-var-ids '@:#:$r:$a'"
        " --make-pgen --out {params.prefix} --threads {threads} --memory {params.mem} > {log} 2>&1"


# Missingness (--geno, if set; applied first) and MAF filters, then LD pruning, in one
# plink2 call, on the samples kept after removing relatives. plink2's own .log records
# the counts removed by each filter.
rule rel_prune:
    input:
        multiext(f"{REL_DIR}/biallelic/{{contig}}", ".pgen", ".pvar", ".psam"),
        keep=f"{REL_DIR}/king/unrelated.txt",
    output:
        prune_in=f"{REL_DIR}/prune/{{contig}}.prune.in",
        plink_log=f"{REL_DIR}/prune/{{contig}}.log",
    params:
        pfile=f"{REL_DIR}/biallelic/{{contig}}",
        prefix=f"{REL_DIR}/prune/{{contig}}",
        maf=REL["maf"],
        geno=f"--geno {REL['geno']}" if REL.get("geno") is not None else "",
        window=" ".join(map(str, REL["indep_pairwise"])),
        mem=_plink_mem,
    threads: 4
    resources:
        mem_mb=8000,
    log:
        "logs/rel_prune/{contig}.log",
    conda:
        "../envs/plink2.yaml"
    shell:
        "plink2 --pfile {params.pfile} --allow-extra-chr --keep {input.keep} --maf {params.maf} {params.geno}"
        " --indep-pairwise {params.window}"
        " --out {params.prefix} --threads {threads} --memory {params.mem} > {log} 2>&1"


# Merge the contigs, keeping only the pruned-in variants (all samples: the GRM orders
# the kinship heatmap); plink2 deletes its intermediate full merge at the end.
rule rel_merge_pruned:
    input:
        pfiles=expand(f"{REL_DIR}/biallelic/{{contig}}.{{ext}}", contig=CONTIGS, ext=["pgen", "pvar", "psam"]),
        prune=expand(f"{REL_DIR}/prune/{{contig}}.prune.in", contig=CONTIGS),
    output:
        multiext(f"{REL_DIR}/pruned", ".pgen", ".pvar", ".psam"),
        prune_in=f"{REL_DIR}/pruned.prune.in",
        merge_list=temp(f"{REL_DIR}/pruned.merge_list"),
    params:
        prefixes=expand(f"{REL_DIR}/biallelic/{{contig}}", contig=CONTIGS),
        out=f"{REL_DIR}/pruned",
        mem=_plink_mem,
    threads: 4
    resources:
        mem_mb=8000,
    log:
        "logs/rel_merge_pruned.log",
    conda:
        "../envs/plink2.yaml"
    shell:
        """
        (printf '%s\\n' {params.prefixes} > {output.merge_list}
        cat {input.prune} > {output.prune_in}
        plink2 --pmerge-list {output.merge_list} pfile --allow-extra-chr \
          --extract {output.prune_in} --make-pgen --out {params.out} --delete-pmerge-result \
          --threads {threads} --memory {params.mem}) > {log} 2>&1
        """


# SNPs kept and lost at each step, per contig and in total.
rule rel_snp_counts:
    input:
        n_records=expand(f"{REL_DIR}/counts/{{contig}}.n_records", contig=CONTIGS),
        prune_logs=expand(f"{REL_DIR}/prune/{{contig}}.log", contig=CONTIGS),
        prune=expand(f"{REL_DIR}/prune/{{contig}}.prune.in", contig=CONTIGS),
    output:
        f"{REL_DIR}/snp_counts.tsv",
    params:
        contigs=CONTIGS,
    log:
        "logs/rel_snp_counts.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/relatedness_snp_counts.py"


# -----------------------------------------------------------------------------
# PCA
# -----------------------------------------------------------------------------
# Kept samples only. All n-1 PCs, so the eigenvalues sum to the total variance
# (% explained per PC).
rule pca_run:
    input:
        multiext(f"{REL_DIR}/pruned", ".pgen", ".pvar", ".psam"),
        keep=f"{REL_DIR}/king/unrelated.txt",
    output:
        eigenvec=f"{REL_DIR}/pca/pca.eigenvec",
        eigenval=f"{REL_DIR}/pca/pca.eigenval",
    params:
        pfile=f"{REL_DIR}/pruned",
        out=f"{REL_DIR}/pca/pca",
        mem=_plink_mem,
    threads: 4
    resources:
        mem_mb=8000,
    log:
        "logs/pca_run.log",
    conda:
        "../envs/plink2.yaml"
    shell:
        "n=$(grep -vc '^#' {input.keep}); "
        "plink2 --pfile {params.pfile} --allow-extra-chr --keep {input.keep} --pca $((n - 1))"
        " --out {params.out} --threads {threads} --memory {params.mem} > {log} 2>&1"


rule pca_plot:
    input:
        eigenvec=f"{REL_DIR}/pca/pca.eigenvec",
        eigenval=f"{REL_DIR}/pca/pca.eigenval",
        snp_counts=f"{REL_DIR}/snp_counts.tsv",
        removed=f"{REL_DIR}/king/related_removed.tsv",
    output:
        f"{REL_DIR}/plots/pca.html",
    params:
        maf=REL["maf"],
        geno=REL.get("geno"),
        indep_pairwise=" ".join(map(str, REL["indep_pairwise"])),
        metadata=config["samples"]["metadata"],
        discrete=list(REL["pca"].get("color_discrete") or []),
        continuous=list(REL["pca"].get("color_continuous") or []),
    log:
        "logs/pca_plot.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/pca_plot.py"


# -----------------------------------------------------------------------------
# Admixture: fastmixture on the pruned set, runs aligned by pong
# -----------------------------------------------------------------------------
rule admix_bed:
    input:
        multiext(f"{REL_DIR}/pruned", ".pgen", ".pvar", ".psam"),
        keep=f"{REL_DIR}/king/unrelated.txt",
    output:
        multiext(f"{REL_DIR}/admixture/pruned", ".bed", ".bim", ".fam"),
    params:
        pfile=f"{REL_DIR}/pruned",
        out=f"{REL_DIR}/admixture/pruned",
        mem=_plink_mem,
    resources:
        mem_mb=8000,
    log:
        "logs/admix_bed.log",
    conda:
        "../envs/plink2.yaml"
    shell:
        "plink2 --pfile {params.pfile} --allow-extra-chr --keep {input.keep} --make-bed --out {params.out}"
        " --memory {params.mem} > {log} 2>&1"


rule fastmixture:
    input:
        multiext(f"{REL_DIR}/admixture/pruned", ".bed", ".bim", ".fam"),
    output:
        f"{REL_DIR}/admixture/runs/fastmixture.K{{K}}.s{{seed}}.Q",
    params:
        bfile=f"{REL_DIR}/admixture/pruned",
        out=f"{REL_DIR}/admixture/runs/fastmixture",
    threads: 4
    resources:
        mem_mb=4000,
    log:
        "logs/fastmixture/K{K}.s{seed}.log",
    conda:
        "../envs/fastmixture.yaml"
    shell:
        "fastmixture --bfile {params.bfile} --K {wildcards.K} --seed {wildcards.seed}"
        " --threads {threads} --out {params.out} > {log} 2>&1"


# pong inputs: filemap (run ID, K, Q path relative to the filemap), one population
# label per Q row (.fam order), and the population order.
rule pong_input:
    input:
        fam=f"{REL_DIR}/admixture/pruned.fam",
        q=expand(f"{REL_DIR}/admixture/runs/fastmixture.K{{K}}.s{{seed}}.Q", K=ADMIX_K, seed=ADMIX_SEEDS),
    output:
        filemap=f"{REL_DIR}/admixture/pong_input/filemap",
        ind2pop=f"{REL_DIR}/admixture/pong_input/ind2pop",
        pop_order=f"{REL_DIR}/admixture/pong_input/pop_order",
    params:
        K=ADMIX_K,
        seeds=ADMIX_SEEDS,
        metadata=config["samples"]["metadata"],
        population=POP,
    log:
        "logs/pong_input.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/pong_input.py"


# Headless pong: -v writes the cluster alignments, -g takes the greedy alignment
# instead of prompting, -f overwrites the output directory.
rule pong:
    input:
        rules.pong_input.output,
    output:
        directory(f"{REL_DIR}/admixture/pong"),
    params:
        ind2pop=f"-i {REL_DIR}/admixture/pong_input/ind2pop -n {REL_DIR}/admixture/pong_input/pop_order" if POP else "",
    log:
        "logs/pong.log",
    conda:
        "../envs/pong.yaml"
    shell:
        "pong -m {input[0]} {params.ind2pop} -o {output} -f -g -v --disable_server > {log} 2>&1"


rule admix_plot:
    input:
        pong=f"{REL_DIR}/admixture/pong",
        fam=f"{REL_DIR}/admixture/pruned.fam",
        snp_counts=f"{REL_DIR}/snp_counts.tsv",
        removed=f"{REL_DIR}/king/related_removed.tsv",
    output:
        f"{REL_DIR}/plots/admixture.html",
    params:
        K=ADMIX_K,
        metadata=config["samples"]["metadata"],
        population=POP,
    log:
        "logs/admix_plot.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/admix_plot.py"


# -----------------------------------------------------------------------------
# IBD sharing: KING --ibdseg on MAF-filtered, unpruned SNPs of all samples
# -----------------------------------------------------------------------------
# MAF (and --geno) filtered, unlike KING's advice: in pseudo-haploid data every
# difference is opposite homozygotes (IBS0), and rare variants are mostly private
# differences or errors. Unfiltered, they cut true IBD segments below KING's 10 Mb
# minimum (a pair 99.8% identical at common SNPs went unreported).
# KING needs the minor allele first in the .bim (--maj-ref force) and one family per
# sample (FID = IID; plink2 writes FID 0, which KING reads as a single family).
rule king_bed:
    input:
        expand(f"{REL_DIR}/biallelic/{{contig}}.{{ext}}", contig=CONTIGS, ext=["pgen", "pvar", "psam"]),
    output:
        multiext(f"{REL_DIR}/king/all", ".bed", ".bim", ".fam"),
        merge_list=temp(f"{REL_DIR}/king/all.merge_list"),
    params:
        prefixes=expand(f"{REL_DIR}/biallelic/{{contig}}", contig=CONTIGS),
        out=f"{REL_DIR}/king/all",
        maf=REL["maf"],
        geno=f"--geno {REL['geno']}" if REL.get("geno") is not None else "",
        mem=_plink_mem,
    threads: 4
    resources:
        mem_mb=16000,
    log:
        "logs/king_bed.log",
    conda:
        "../envs/plink2.yaml"
    shell:
        """
        (set -e; printf '%s\\n' {params.prefixes} > {output.merge_list}
        plink2 --pmerge-list {output.merge_list} pfile --allow-extra-chr \
          --maf {params.maf} {params.geno} --maj-ref force \
          --make-bed --out {params.out} --delete-pmerge-result \
          --threads {threads} --memory {params.mem}
        awk -v OFS='\\t' '{{$1 = $2; print}}' {params.out}.fam > {params.out}.fam.tmp
        mv {params.out}.fam.tmp {params.out}.fam) > {log} 2>&1
        """


# IBD segments from physical positions (Mb): a flat map, no genetic map needed.
# Pseudo-haploid samples look fully homozygous, so shared segments come out as IBD2
# and PropIBD is the fraction of the genome the two haploid genomes share.
rule king_ibdseg:
    input:
        multiext(f"{REL_DIR}/king/all", ".bed", ".bim", ".fam"),
    output:
        seg=f"{REL_DIR}/king/king.seg",
        segments=f"{REL_DIR}/king/king.segments.gz",
    params:
        prefix=f"{REL_DIR}/king/king",
    threads: 8
    resources:
        mem_mb=16000,
    log:
        "logs/king_ibdseg.log",
    conda:
        "../envs/king.yaml"
    shell:
        "king -b {input[0]} --ibdseg --prefix {params.prefix} --cpus {threads} > {log} 2>&1"


# One sample per group of relatives (PropIBD >= relatives.min_prop_ibd): samples are
# taken best-first by relatives.keep_by, and kept unless related to one already kept.
rule rel_unrelated:
    input:
        f"{REL_DIR}/king/king.seg",
    output:
        keep=f"{REL_DIR}/king/unrelated.txt",
        removed=f"{REL_DIR}/king/related_removed.tsv",
    params:
        samples=SAMPLES,
        min_prop_ibd=RELATIVES.get("min_prop_ibd"),
        keep_by=KEEP_BY,
        metadata=config["samples"]["metadata"],
        population=POP,
    log:
        "logs/rel_unrelated.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/rel_unrelated.py"


# GRM of all samples on the pruned SNPs, to order the kinship heatmap.
rule rel_grm:
    input:
        multiext(f"{REL_DIR}/pruned", ".pgen", ".pvar", ".psam"),
    output:
        rel=f"{REL_DIR}/grm/grm.rel",
        ids=f"{REL_DIR}/grm/grm.rel.id",
    params:
        pfile=f"{REL_DIR}/pruned",
        out=f"{REL_DIR}/grm/grm",
        mem=_plink_mem,
    threads: 4
    resources:
        mem_mb=8000,
    log:
        "logs/rel_grm.log",
    conda:
        "../envs/plink2.yaml"
    shell:
        "plink2 --pfile {params.pfile} --allow-extra-chr --make-rel square --out {params.out}"
        " --threads {threads} --memory {params.mem} > {log} 2>&1"


# PropIBD heatmap of all samples, ordered by hierarchical clustering on the genetic
# distance implied by the GRM; strips on top and left: population and whether the sample
# was kept or removed as a relative.
rule kinship_plot:
    input:
        seg=f"{REL_DIR}/king/king.seg",
        rel=f"{REL_DIR}/grm/grm.rel",
        ids=f"{REL_DIR}/grm/grm.rel.id",
        removed=f"{REL_DIR}/king/related_removed.tsv",
    output:
        f"{REL_DIR}/plots/kinship.html",
    params:
        metadata=config["samples"]["metadata"],
        population=POP,
        min_prop_ibd=RELATIVES.get("min_prop_ibd"),
    log:
        "logs/kinship_plot.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/kinship_plot.py"
