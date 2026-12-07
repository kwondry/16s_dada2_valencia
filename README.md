# 16S pipeline (DADA2 + speciateIT/VALENCIA) on O2

This repository runs the 16S rRNA amplicon workflow in `snakemake_pipeline/`
on the O2 SLURM cluster. For each new project or sequencing run you only edit
three files at the top level:

| File | What it holds |
|---|---|
| `sequencing_runsheet.csv` | Which run(s) to process: FASTQ folder, mapping file, paired/single, region |
| `config.yaml` | Database paths, primers, DADA2 parameters, spike-in on/off |
| `submit_slurm.sh` | Where the pipeline lives, which config to use, where outputs go, SLURM job settings |

**Do not edit anything inside `snakemake_pipeline/`** for a normal run. That
folder is the workflow itself (rules, scripts, conda environments) and is
shared by every project.

```
16s_dada2_valencia/            <- ${workpath} in submit_slurm.sh
├── README.md                  <- this file
├── sequencing_runsheet.csv    <- edit per project
├── config.yaml                <- edit per project
├── submit_slurm.sh            <- edit per project
└── snakemake_pipeline/        <- the workflow; leave as is
    ├── DAG.pdf    (diagram of all pipeline steps)
    ├── workflow/  (Snakefile, rules/, scripts/, envs/)
    ├── config/    (MultiQC config)
    └── resources/ (spike-in references)
```

## Requirements

- Access to O2 and the `kwon` group folders (databases are read from `/n/groups/kwon/...`)
- Snakemake ≥ 8 with the SLURM executor plugin (`snakemake-executor-plugin-slurm`)
- Conda/Mamba (each rule installs its own environment on first use via `--use-conda`)

## Running a new project

### 1. Mapping file (sample metadata)

Each run needs a tab-separated mapping file with a `#SampleID` column whose
IDs match the FASTQ names (the part before `_S<number>`). Usually you already
have one; point the run sheet at it in step 2.

**Optional:** if you don't have one, `make_mapping_file.py` builds a basic one
(one row per sample, same values for date/researcher/sequencer/region/project)
from the FASTQ folder:

```bash
python snakemake_pipeline/workflow/scripts/make_mapping_file.py \
    /path/to/run/fastq \
    --date 2026.11.12 --researcher <name> --sequencer NextSeq2000 \
    --region V3V4 --project "<Project>" \
    -o /path/to/<Project>_mapping.txt
```

Either way, if the `#SampleID` values don't match the FASTQ names,
`making_phyloseq` fails.

### 2. Edit `sequencing_runsheet.csv`

```csv
run_id,fastq_dir,mapping_file,sequence_type,region
2026_11_12_NextSeq_V3V4,/n/scratch/.../fastq,/n/groups/.../<Project>_mapping.txt,paired,v3v4
```

- `run_id` is used as the prefix of every output file. Give each sequencing run
  its own `run_id` (e.g. the run date); re-using an old one mixes new and old
  results in the same output folder.
- Use absolute paths. Snakemake runs inside the output folder, so relative
  paths would be read from there.

### 3. Edit `config.yaml`

| Key | Change when |
|---|---|
| `runsheet` | Always: absolute path to the run sheet from step 2 |
| `spikein` | `true` only if the samples were spiked with ZymoBIOMICS D6320; otherwise `false` |
| `dada2.pe.truncLen` | Read length or quality differs from usual (see "Choosing truncLen" below) |
| `dada2.pe.maxEE`, `trimLeft`, `merge` | Rarely |
| `hisat_db`, `gtdb_*`, `speciateit_db` | Only if the databases move |
| `primers` | Only if different primers were used |

### 4. Edit `submit_slurm.sh`

Every line to change is marked `# <-- EDIT` in the script. Nothing else in
the script needs touching.

**Paths** (in the "Paths" block):

```bash
workpath=/path/to/16s_dada2_valencia            # where you cloned this repo
prj=<Project>                                   # project name, used in log names
outDir=/n/scratch/groups/mgh/kwon/<Project>_<date>   # where all outputs go
runConfig=${workpath}/config.yaml               # change only if your config lives elsewhere
```

`pipelineDir=${workpath}/snakemake_pipeline` and the log folder
`${workpath}/stdout` are derived from `workpath`, so you don't set them.

**`#SBATCH` lines** (top of the script; the `<-- EDIT` marker is on the
comment line above each one):

| Line | Set to |
|---|---|
| `--job-name` | Any name, e.g. `16S_<Project>` |
| `--output`, `--error` | `<workpath>/stdout/%x_%j.out` / `.err`, written out in full (`#SBATCH` lines cannot use `${workpath}`) |
| `--mail-user` | Your email |

Create `<workpath>/stdout` once by hand before the very first submit; SLURM
needs the log folder to exist before the script starts. The `#SBATCH`
resources are only for the Snakemake controller job, which must stay alive for
the whole run (use `medium` and a longer `-t` for big runs); each pipeline step
requests its own resources.

### 5. Dry run, then submit

```bash
snakemake -n --snakefile ${pipelineDir}/workflow/Snakefile --configfile ${runConfig} --directory ${outDir}
```

```bash
sbatch submit_slurm.sh
```

The controller submits up to 100 jobs at a time and stays alive until all steps
finish. Rerunning the same command resumes where it stopped.

## Outputs

All under `${outDir}/outputs/`:

| Path | Content |
|---|---|
| `results/speciateit_ps-<run_id>.rds` | **Main result**: phyloseq object with ASV counts, GTDB + speciateIT taxonomy, VALENCIA CST and sample metadata |
| `results/gtdb_ps-<run_id>.rds` | phyloseq object with GTDB taxonomy only |
| `phyloseq/ps_with_cst-<run_id>.rds` | Intermediate phyloseq object with CSTs |
| `multiqc/<run_id>-multiqc_report.html` | Read counts through each step, taxonomy plots |
| `multiqc/<run_id>-read_counts.csv` | Reads per sample after each step |
| `multiqc/<run_id>-fastqc_report.html` | FastQC of the raw reads, all samples |
| `qc/fastqc_raw/<run_id>/` | Individual FastQC reports |
| `logs/` | Per-step logs |

## Pipeline steps

[`snakemake_pipeline/DAG.pdf`](snakemake_pipeline/DAG.pdf) is a diagram of
every step in the pipeline (the Snakemake rule graph): one box per step, and
arrows point from a step to the steps that use its output. It is drawn with
`spikein: true`, so it includes `spikein_adjustment` (dashed box). With
`spikein: false` that step is skipped and `making_phyloseq` feeds
`get_speciateit_inputs` and `adding_csts_to_ps` directly.

The PDF is a static file in this repo; running the pipeline does not create or
update it. The `Building DAG of jobs...` line in the Snakemake log is
Snakemake working out, in memory, which jobs still need to run. It does not
write a file.

In order, for paired-end runs:

1. `fastqc_raw_pe`, `fastqc_multiqc`: FastQC on the raw reads and one combined report (runs alongside the rest).
2. `trim_primers`: cutadapt removes the spacer and primers; pairs without both primers are dropped.
3. `hisat2_remove_human_sensitive_pe`: removes human reads.
4. `dada2_filter_trim_pe`: truncates reads (`truncLen`), drops reads with N or too many expected errors (`maxEE`).
5. `dada2_learn_errors_pe`, `dada2_dereplicate_fastq_pe`, `dada2_sample_inference_pe`: DADA2 error model and ASV inference.
6. `dada2_merge_pairs`, `dada2_make_table_pe`, `dada2_remove_chimeras_pe`, `dada2_filter_homopolymer_pe`: merged ASV table, chimeras and homopolymer junk removed.
7. `gtdb_assign_taxonomy`, `create_id_mapping`, `making_phyloseq`: GTDB taxonomy and the phyloseq object (`results/gtdb_ps-<run_id>.rds`).
8. `spikein_adjustment` (only with `spikein: true`): removes the ZymoBIOMICS spike-in ASVs and stores their counts in the sample data.
9. `get_speciateit_inputs`, `speciateit_classify`, `speciateit_count_table`, `valencia`, `adding_csts_to_ps`, `get_speciateit_taxa`: speciateIT species calls, VALENCIA CSTs, and the final `results/speciateit_ps-<run_id>.rds`.
10. `get_multiqc_inputs`, `multiqc`: read counts through each step and the MultiQC report.

### Redrawing the diagram

Only needed if you add, remove or rename steps in `snakemake_pipeline/`. Use a
config with `spikein: true` so every step appears, and Graphviz (`dot`) to draw
the PDF:

```bash
snakemake --snakefile ${pipelineDir}/workflow/Snakefile --configfile ${runConfig} --directory ${outDir} --rulegraph 2>/dev/null > rulegraph.dot
```

```bash
dot -Tpdf rulegraph.dot > ${pipelineDir}/DAG.pdf
```

`--rulegraph` gives one box per step. `--dag` instead gives one box per sample
per step, which is unreadable for hundreds of samples.

## Checking the raw data first

Before trusting a run, check for failed sequencing cycles (N calls). Ns inside
the part of the read DADA2 keeps make `filterAndTrim` drop the whole read.

```bash
python ${pipelineDir}/workflow/scripts/fastqc_n_check.py ${outDir}/outputs/qc/fastqc_raw \
    --threshold 5 --keep-r1 1-307 --keep-r2 1-252 -o N_check.tsv
python ${pipelineDir}/workflow/scripts/fastqc_n_heatmap.py ${outDir}/outputs/qc/fastqc_raw \
    -o N_content --keep-r1 1-307 --keep-r2 1-252
```

The `--keep` ranges are raw read positions: start 1 (the primer region matters
for cutadapt), end = 27 + `truncLen` (27 = longest spacer 7 + primer 20).

## Choosing truncLen

`truncLen: [R1, R2]` is the number of bases kept after the primer is removed;
reads shorter than that are dropped. With 2×300 (309-cycle) reads the
primer-trimmed R1 is 282–289 bp, so R1 must be ≤ 282. Overlap for merging is
`R1 + R2 − 20 − ASV length` (20 = `trimLeft` 10 + 10); the common 409 bp
vaginal ASV needs at least 8 bp. `[280, 225]` gives 76 bp overlap and avoids
the low-quality end of R2.

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `Requested time limit is invalid` | The rule asked for more time than its partition allows. Snakemake only reads `slurm_partition=`, not `partition=` |
| Job fails with `message: None` and no R error | Usually killed for memory or time. Check `sacct -j <jobid> -o State,Elapsed,MaxRSS,ReqMem`, then add `--set-resources <rule>:mem_mb=<MB> <rule>:runtime=<min>` to the command in `submit_slurm.sh` |
| Step needs more time while running | SLURM won't extend a running job for normal users: `scancel` it and resubmit with more `runtime` |
| `Not all provided files exist` in dereplicate | A sample had 0 reads after `filter_trim`; check `outputs/dada2_processing/reports/` |
| `making_phyloseq` fails | Sample IDs in the mapping file don't match the FASTQ names |
| Snakemake fails before any job runs, about the run sheet | `runsheet` path in `config.yaml` is wrong |
| `GUROBI error: HostID mismatch` warning | Harmless; Snakemake falls back to its default scheduler |
