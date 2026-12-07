# FastQC on the raw paired-end reads, plus one MultiQC report per run.
#
# Does not depend on any other step, so it can be run on its own before the
# full pipeline (e.g. to check a new run for failed cycles / N calls):
#   snakemake ... outputs/results/<run_id>-fastqc_report.html
#
# Reports are named <run>-<short_id>_R1 / _R2 so they match the rest of the
# pipeline instead of the long FASTQ names.

rule fastqc_raw_pe:
    input:
        unpack(get_reads_pe)
    output:
        r1_zip = "outputs/qc/fastqc_raw/{run_pe}/{run_pe}-{sample_pe}_R1_fastqc.zip",
        r1_html = "outputs/qc/fastqc_raw/{run_pe}/{run_pe}-{sample_pe}_R1_fastqc.html",
        r2_zip = "outputs/qc/fastqc_raw/{run_pe}/{run_pe}-{sample_pe}_R2_fastqc.zip",
        r2_html = "outputs/qc/fastqc_raw/{run_pe}/{run_pe}-{sample_pe}_R2_fastqc.html"
    params:
        outdir = "outputs/qc/fastqc_raw/{run_pe}",
        name = "{run_pe}-{sample_pe}"
    log:
        "outputs/logs/fastqc_raw_{run_pe}/{run_pe}-{sample_pe}_fastqc.log"
    conda:
        "../envs/fastqc.yaml"
    threads: 2
    resources:
        cpus_per_task=2,
        mem_mb=2000,
        runtime="1h",
        partition="short"
    shell:
        """
        set -euo pipefail
        tmp=$(mktemp -d)
        trap 'rm -rf "$tmp"' EXIT
        # symlink under the short name so FastQC names its report after it
        ln -s "$(readlink -f {input.fwd})" "$tmp/{params.name}_R1.fastq.gz"
        ln -s "$(readlink -f {input.rev})" "$tmp/{params.name}_R2.fastq.gz"
        mkdir -p {params.outdir}
        fastqc --nogroup -t {threads} -o {params.outdir} \
            "$tmp/{params.name}_R1.fastq.gz" "$tmp/{params.name}_R2.fastq.gz" > {log} 2>&1
        """


def get_fastqc_zips(wildcards):
    return expand(
        "outputs/qc/fastqc_raw/{run}/{run}-{sample}_{read}_fastqc.zip",
        run=wildcards.run, sample=all_samples_pe.get(wildcards.run, []), read=["R1", "R2"]
    )


rule fastqc_multiqc:
    input:
        get_fastqc_zips
    output:
        report = "outputs/multiqc/{run}-fastqc_report.html"
    params:
        outdir = "outputs/multiqc",
        filelist = "outputs/qc/fastqc_raw/{run}-fastqc_files.txt"
    log:
        "outputs/logs/{run}-fastqc_multiqc.log"
    conda:
        "../envs/fastqc.yaml"
    resources:
        cpus_per_task=1,
        mem_mb=8000,
        runtime="2h",
        partition="short"
    shell:
        """
        printf '%s\\n' {input} > {params.filelist}
        multiqc -f --file-list {params.filelist} -o {params.outdir} \
            -n {wildcards.run}-fastqc_report.html \
            --title "{wildcards.run} raw reads FastQC" > {log} 2>&1
        """