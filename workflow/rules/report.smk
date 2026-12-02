"""Report: every module's plots (.html) and tables (.tsv) in one self-contained page.

Sections come from MODULE_TARGETS (Snakefile). The page embeds the vega JS, so it
opens offline.
"""


def report_sections():
    return {
        name: [f for f in files if f.endswith((".html", ".tsv"))]
        for name, files in MODULE_TARGETS.items()
    }


localrules:
    report,


rule report:
    input:
        [f for files in report_sections().values() for f in files],
    output:
        "results/report.html",
    params:
        sections=report_sections(),
    log:
        "logs/report.log",
    conda:
        "../envs/report.yaml"
    script:
        "../scripts/report.py"
