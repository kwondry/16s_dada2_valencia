#!/bin/bash
# =============================================================================
# Submit the 16S pipeline (DADA2 + speciateIT/VALENCIA) for one project.
#
# Only change lines marked  # <-- EDIT  (for #SBATCH lines the marker is on
# the comment line just above them).
# Then:  sbatch submit_slurm.sh
# =============================================================================

# --- SLURM settings for the Snakemake controller job -------------------------
# #SBATCH lines cannot use shell variables: write full paths here.
# The --output/--error folder must already exist (mkdir -p it once).
# (Comments must be on their own line: text after an #SBATCH option is not reliably ignored.)
# <-- EDIT: job name (any)
#SBATCH --job-name=16S_CAP120
# <-- EDIT: log files; use <workpath>/stdout/... (folder created below on first run; create it by hand the very first time)
#SBATCH --output=/n/groups/kwon/xin/projects/runDADA2/stdout/%x_%j.out
#SBATCH --error=/n/groups/kwon/xin/projects/runDADA2/stdout/%x_%j.err
# <-- EDIT: your email
#SBATCH --mail-user=<email_address>@gmail.com
#SBATCH --mail-type=END,FAIL
# The controller must outlive the whole run; for big runs use medium and a longer -t (e.g. 2-00:00:00).
#SBATCH --partition=short
#SBATCH -t 12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=5G

# --- Paths -------------------------------------------------------------------
workpath=/n/groups/kwon/xin/16s_dada2_valencia       # <-- EDIT: folder where you cloned this repo (contains snakemake_pipeline/)
prj=CAP120                                           # <-- EDIT: project name (used in names below)
outDir=/n/scratch/groups/mgh/kwon/CAP120_20261112   # <-- EDIT: where all outputs go (scratch recommended)
runConfig=${workpath}/config.yaml                    # <-- EDIT only if you keep the config elsewhere,
                                                     #     e.g. ${workpath}/${prj}/config.yaml

# Derived from the above; normally no need to change.
pipelineDir=${workpath}/snakemake_pipeline           # the workflow itself; do not edit its contents
logDir=${workpath}/stdout                            # Snakemake controller logs (same folder as #SBATCH --output)
mkdir -p ${logDir}

# --- Optional: build a mapping file if you don't already have one ------------
# python ${pipelineDir}/workflow/scripts/make_mapping_file.py \
#     /path/to/run/fastq \
#     --date 2026.11.12 --researcher <name> --sequencer NextSeq2000 --region V3V4 --project "${prj}" \
#     -o ${workpath}/${prj}_mapping.txt

# --- Run ---------------------------------------------------------------------
# Per-step resources come from the rules. To give one step more, add e.g.
#   --set-resources gtdb_assign_taxonomy:runtime=2880 making_phyloseq:mem_mb=48000
snakemake --snakefile ${pipelineDir}/workflow/Snakefile \
--configfile ${runConfig} \
--directory ${outDir} \
--executor slurm \
--default-resources slurm_partition=short runtime=120 mem_mb=8000 \
--jobs 100 \
--use-conda \
--latency-wait 60 \
--rerun-triggers mtime --rerun-incomplete --keep-going 2>&1 | tee ${logDir}/snakemake_${prj}_$(date +%Y%m%d_%H%M%S).log

# --- Notes -------------------------------------------------------------------
# cd /n/groups/kwon/xin/projects/runDADA2/HVTN_pilot
# ln -s /n/scratch/groups/mgh/kwon/hvtn_pilot_glamm_20261105/outputs
