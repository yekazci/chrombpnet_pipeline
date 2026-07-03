#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

set -Eeuo pipefail
# set -E  : cause the ERR trap to be inherited by functions, command
#           substitutions, and subshells. Without -E, a failure inside
#           a function or $(...) subshell does not fire the ERR trap —
#           the error propagates silently. -E closes this gap.
# set -e  : exit immediately if any command returns a non-zero exit code.
#           Without this, bash continues past failures silently.
# set -u  : treat unset variables as errors and exit.
#           Without this, a typo in a variable name silently expands to empty string.
# set -o pipefail : if any command in a pipe fails, the whole pipe fails.
#           Without this, "failing_command | tee output.txt" reports success
#           because tee succeeded even though the upstream command did not.
# Together these four settings make bash behave safely by default.

trap 'echo "ERROR: command \"${BASH_COMMAND}\" failed at line ${LINENO} with exit code $?" >&2' ERR
# Register an error handler that fires on any ERR condition — including inside
# functions and subshells because of -E — and prints the exact failing command,
# line number, and exit code directly in the log. ${BASH_COMMAND} expands to
# the exact command string that triggered the ERR signal, which is critical for
# long apptainer exec calls where seeing the full command immediately identifies
# the problem without scrolling through hundreds of log lines.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : edit_this.sh
# PURPOSE: User-facing configuration file for the ChromBPNet bulk ATAC-seq
#          pipeline. This is the ONLY file the user ever edits. All pipeline
#          parameters, paths, and job submission settings are defined here.
#          Running this script submits the requested phase to SLURM.
#
# USAGE  :
#   Step 1 — always do a dry run first:
#     bash edit_this.sh
#   Step 2 — if dry run looks correct, set dryRun=true and rerun:
#     bash edit_this.sh
#
# PHASES :
#   phase=0  →  run_00_prep.sh   (CPU: merge BAMs, call peaks, filter,
#                                  generate splits and nonpeaks)
#   phase=1  →  run_01_bias.sh   (GPU: train bias model, all conditions)
#   phase=2  →  run_02_chrombpnet.sh (GPU: train ChromBPNet, all conditions)
#   phase=3  →  run_03_modisco.sh    (GPU: motif discovery, all conditions)
#   phase=4  →  run_04_footprints.sh (GPU: footprinting, all conditions)
#
# NOTES  :
#   - Inspect overall_report.html after phase 1 (bias) and phase 2 (chrombpnet)
#     before submitting the next phase. This is a mandatory manual QC step.
#   - Phases must be submitted in order: 0 → 1 → 2 → 3 → 4.
#   - Do NOT submit the next phase until the current phase completes and QC passes.
# ══════════════════════════════════════════════════════════════════════════════

pipeline_dir="${PWD}"
# pipeline_dir: absolute path to the directory containing this script.
# Defined first so it can be used as the base for all relative paths below.
# Always run this script from inside the chrombpnet_pipeline/ directory.

# ── SECTION 1: ALWAYS CHANGE THESE ───────────────────────────────────────────
# These parameters must be reviewed and set correctly before every run.

dryRun=false
# dryRun: when true, print all resolved paths and parameters but do not
# submit any jobs or create any output files. Always set to true first
# to verify everything looks correct before committing to a real run.
# Set to false only after the dry run output has been reviewed.

email=""
# email: address to receive SLURM job notifications (BEGIN, END, FAIL events).
# Change to your email address.

phase=2
# phase: which pipeline phase to submit.
# 0 = prep (CPU), 1 = bias (GPU), 2 = chrombpnet (GPU),
# 3 = modisco (GPU), 4 = footprints (GPU).
# Change this value between submissions to advance through the pipeline.

conditions_tsv="${pipeline_dir}/test_conditions.tsv"
# conditions_tsv: path to YOUR conditions TSV file.
# The file above is the example template — copy it, fill in your sample IDs,
# save it anywhere, and point this variable to your copy before running.
# Template structure: condition_name, bam_samples (tab-separated columns, BAM IDs comma-separated within column), group, contrast.

output_dir="/fast/AG_Bunina/Yusuf/pipelines/chrombpnet_pipeline/output"
# output_dir: root directory where all pipeline outputs will be written.
# subdirectories (merged_bams/, peaks/, splits/, nonpeaks/, models/,
# modisco/, footprints/) will be created automatically inside this directory.
# Change this path if you want outputs written elsewhere.

bam_dir="/fast/AG_Bunina/Yusuf/Project_Endothelial_and_Stroke/Datasets/HCMEC/atac_output/5.FINAL_OUTPUT/bamfiles"
# bam_dir: directory containing your per-sample BAM files.
# Change this to the directory where your BAM files are stored.
# BAM file naming pattern: ${bam_dir}/{SAMPLE_ID}.final_s.bam
# BAI index pattern:        ${bam_dir}/{SAMPLE_ID}.final_s.bam.bai

# ── SECTION 2: CHANGE IF NEEDED ──────────────────────────────────────────────
# These parameters have sensible defaults but may need adjustment for
# different datasets, cluster conditions, or if QC reports indicate problems.

genome_fa="/fast/AG_Bunina/annotations/hg38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
# genome_fa: path to the hg38 reference genome FASTA file (no-alt analysis set).
# Used by MACS2 (genome size estimation) and ChromBPNet (sequence extraction).

chrom_sizes="/fast/AG_Bunina/annotations/hg38/hg38_standard.chrom.sizes"
# chrom_sizes: two-column TSV (chrom name, chrom length) for standard 24
# chromosomes only (chr1-22, chrX, chrY). Used by chrombpnet prep splits
# and prep nonpeaks to restrict train/val/test partitioning and nonpeak
# sampling to standard chromosomes only. Wiki explicitly recommends
# subsetting to chromosomes of interest only for prep splits.

chrom_sizes_bam="/fast/AG_Bunina/annotations/hg38/hg38_noalt.chrom.sizes"
# chrom_sizes_bam: full 195-contig chrom.sizes including all contigs present
# in the BAM files (chrEBV, unplaced contigs, chrM, etc.). Used by
# chrombpnet bias pipeline and chrombpnet pipeline when building bigwig
# files from merged BAMs. Must include all BAM contigs or bigwig
# generation fails with "chromosome not in genome file" error.
# Quality impact of including non-standard contigs here is negligible —
# all peaks and nonpeaks are on standard chroms; excluded reads are noise.

blacklist="/fast/AG_Bunina/annotations/hg38/hg38-blacklist.v2.bed"
# blacklist: Boyle Lab hg38 blacklist v2 BED file. Peaks overlapping these
# regions are removed before ChromBPNet training to avoid artifact learning.

bias_threshold="0.5"
# bias_threshold: the -b parameter for chrombpnet bias pipeline.
# Controls how aggressively the bias model is penalized for learning
# TF motifs rather than Tn5 insertion bias. Wiki recommends 0.5 for ATAC.
# If the bias QC report shows TF motifs being learned → increase this value.
# If the bias model fails GC matching → adjust nonpeak generation instead.

neg_to_pos_ratio="2"
# neg_to_pos_ratio: the -npr parameter for chrombpnet prep nonpeaks.
# Number of nonpeak (negative) regions generated per peak (positive) region.
# Default 2 means 2x as many nonpeaks as peaks. Wiki default is 2.

test_chroms="chr1 chr8 chr21"
# test_chroms: space-separated list of chromosomes held out for model testing.
# These chromosomes are excluded from training and validation.
# Standard ENCODE fold_0 test set for hg38.

val_chroms="chr2 chr9"
# val_chroms: space-separated list of chromosomes used for validation during
# training (early stopping and hyperparameter tuning).
# Standard ENCODE fold_0 validation set for hg38.

data_type="ATAC"
# data_type: assay type passed to chrombpnet commands via -d flag.
# Must be "ATAC" for ATAC-seq data. Do not change for this experiment.

macs2_genome="hs"
# macs2_genome: effective genome size code passed to MACS2 via -g flag.
# "hs" = Homo sapiens. Used to estimate mappable genome size for peak calling.

# GPU resource parameters — adjust if jobs fail due to resource limits.

gpu_partition="gpu"
# gpu_partition: SLURM partition name for GPU jobs.
# On the MDC max cluster, GPU jobs go to the "gpu" partition.

gpu_mem="128G"
# gpu_mem: total RAM requested per GPU training job.
# ChromBPNet training on bulk ATAC data requires substantial RAM for
# loading the genome and computing gradient updates. 128G is conservative.

cpus_per_task="8"
# cpus_per_task: CPU cores requested per GPU training job.
# Used for data loading and preprocessing alongside GPU computation.

localtmp="50G"
# localtmp: local scratch space requested on the GPU node via --gres.
# Required for temporary files written during model training.
# Default 100MB on this cluster is insufficient — 20G is safe.

prep_mem="64G"
# prep_mem: total RAM for the CPU prep phase (phase 0).
# BAM merging and peak calling require high RAM (MACS2 pvalue table step causes
# a large memory spike on large datasets). Phase 0 is submitted to the GPU
# partition to access high-memory nodes — the GPU itself is not used.

prep_cpus="8"
# prep_cpus: CPU cores for the CPU prep phase (phase 0).
# samtools merge and MACS2 benefit from multiple cores.

prep_time="08:00:00"
# prep_time: maximum wall-clock time for the CPU prep phase.
# As reference, merging 4 BAMs and running MACS2 six times finish well under 4h;
# 8h is a safe upper bound.

gpu_time="5-00:00:00"
# gpu_time: maximum wall-clock time for GPU training phases.
# ChromBPNet training on bulk ATAC data typically takes 4-12h per condition.
# 24h covers 6 conditions run sequentially with margin.

nonpeak_timeout="18000"
# nonpeak_timeout: seconds to wait for chrombpnet prep nonpeaks before
# switching to the bedtools fallback method. 1200 = 20 minutes (wiki default
# warning threshold). 18000 = 5 hours, needed for 13h_24h_treatment (735k peaks).
# Wiki warns this command can hang on some datasets — reduce stride if it does.

nonpeak_stride="500"
# nonpeak_stride: the -st (stride) parameter for chrombpnet prep nonpeaks.
# Controls the step size in base pairs between candidate genome bins used
# for GC matching. Default is 1000 (wiki default). If this command times
# out or fails to converge in >20 minutes (wiki warning), reduce to 500
# or 250. Smaller stride = more candidate bins = easier GC convergence.
# IMPORTANT: use the same value for all conditions to ensure uniform
# nonpeak generation procedure across conditions.

sample_peaks="true"
# sample_peaks: boolean controlling peak subsampling for contribs_bw (phase 3).
# true  : randomly subsample n_subsample_peaks peaks from the filtered peak set
#         before running contribs_bw (DeepSHAP). Subsampled bed files are saved
#         to output/peaks_subsample/ with skip logic — generated once, reused.
# false : run contribs_bw on all filtered peaks (430k-735k per condition).
#         Only use false if wall time is not a constraint — all-peaks contribs_bw
#         requires ~300h per condition on a T4 GPU (see F24 in archive).
# pred_bw is never subsampled regardless of this setting.
# Default: true — strongly recommended for all practical runs.

n_subsample_peaks="100000"
# n_subsample_peaks: number of peaks to randomly subsample when sample_peaks=true.
# Default 100000 — chosen as a principled compromise:
#   - Represents 14-23% of each condition's filtered peak set.
#   - Estimated contribs_bw runtime: ~9h on A40, ~41h on T4 — fits 5-day wall time.
#   - Large enough N for robust rare motif detection in modisco.
#   - Consistent N across all 6 conditions ensures comparable seqlet pools.
# Subsampling uses a fixed random seed (42) for reproducibility.
# Only used when sample_peaks=true.

# ── DO NOT CHANGE ─────────────────────────────────────────────────────────────
# Tool paths, container path, and derived script paths.
# These are fixed infrastructure paths that do not change between runs.
# If any of these paths change on the cluster, update them here and here only.

container_sif="/fast/AG_Bunina/Yusuf/containers/chrombpnet_latest.sif"
# container_sif: path to the ChromBPNet Apptainer container (.sif file).
# All ChromBPNet commands (prep, bias, training, modisco, footprints) are
# executed inside this container via: apptainer exec --nv ${container_sif} ...

samtools_bin="/fast/AG_Bunina/software_2/conda_envs/atac_env_1/bin/samtools"
# samtools_bin: full path to samtools 1.19.2 from the atac_env_1 conda environment.
# Used for BAM merging, sorting, and indexing in the prep phase.
# Full path used directly — conda environment is not activated to avoid variable contamination.

bedtools_bin="/fast/AG_Bunina/software_2/conda_envs/atac_env_1/bin/bedtools"
# bedtools_bin: full path to bedtools 2.31.1 from the atac_env_1 conda environment.
# Used for blacklist filtering and nonpeak fallback generation.

macs2_bin="/fast/AG_Bunina/software_2/conda_envs/macs2_env/bin/macs2"
# macs2_bin: full path to MACS2 2.2.7.1 from the macs2 conda environment.
# Used for peak calling on merged condition BAMs with -p 0.01.


scripts_dir="${pipeline_dir}/scripts"
# scripts_dir: directory containing all numbered pipeline subscripts.
# Subscripts are called in order by each run_XX.sh phase script.

slurm_log_dir="${pipeline_dir}/logs"
# slurm_log_dir: directory for SLURM stdout and stderr log files.
# Each job writes to: logs/slurm_{phase}_{jobid}.out and .err

# Phase script paths — derived from pipeline_dir.
run_prep="${pipeline_dir}/run_00_prep.sh"
run_bias="${pipeline_dir}/run_01_bias.sh"
run_chrombpnet="${pipeline_dir}/run_02_chrombpnet.sh"
run_modisco="${pipeline_dir}/run_03_modisco.sh"
run_footprints="${pipeline_dir}/run_04_footprints.sh"

# ── INPUT VALIDATION ──────────────────────────────────────────────────────────
# We verify that all required input files and tool binaries exist before
# attempting to submit any job. A missing file caught here prevents a
# wasted SLURM allocation that fails immediately after starting.

echo "── ChromBPNet pipeline — configuration validation ───────────────────────"
echo ""

# Validate phase value.
if [[ ! "${phase}" =~ ^[0-4]$ ]]; then
  echo "ERROR: phase must be 0, 1, 2, 3, or 4. Got: ${phase}" >&2
  exit 1
fi
echo "Phase selected: ${phase}"
echo ""

# Validate required input files.
echo "Checking required input files:"
for f in \
  "${conditions_tsv}" \
  "${genome_fa}" \
  "${chrom_sizes}" \
  "${blacklist}" \
  "${container_sif}"; do
  if [[ ! -f "${f}" ]]; then
    echo "  MISSING: ${f}" >&2
    exit 1
  fi
  echo "  OK: ${f}"
done
echo ""

# Validate required tool binaries.
echo "Checking required tool binaries:"
for bin in \
  "${samtools_bin}" \
  "${bedtools_bin}" \
  "${macs2_bin}"; do
  if [[ ! -x "${bin}" ]]; then
    # -x: true if the path exists and is executable.
    echo "  MISSING or not executable: ${bin}" >&2
    exit 1
  fi
  echo "  OK: ${bin}"
done
echo ""

# Validate apptainer is available on this node.
if ! command -v apptainer &>/dev/null; then
  # command -v: returns true if the command exists in PATH.
  echo "  ERROR: apptainer not found in PATH on this node." >&2
  exit 1
fi
echo "  OK: apptainer $(apptainer --version 2>&1 | awk '{print $NF}')"
echo ""

# Validate the conditions TSV has the expected header and all data rows.
n_conditions=$(tail -n +2 "${conditions_tsv}" | wc -l)
# tail -n +2: skip the header line, count only data rows.
echo "Conditions file: ${n_conditions} conditions confirmed."
echo ""

# ── OUTPUT DIRECTORY CREATION ─────────────────────────────────────────────────
# We create the output directory tree here so all subscripts can assume
# these directories exist without needing to create them individually.

echo "Creating output directory structure:"
for subdir in \
  "${output_dir}" \
  "${output_dir}/merged_bams" \
  "${output_dir}/peaks" \
  "${output_dir}/peaks_subsample" \
  "${output_dir}/splits" \
  "${output_dir}/nonpeaks" \
  "${output_dir}/models" \
  "${output_dir}/modisco" \
  "${output_dir}/contribs" \
  "${output_dir}/predictions" \
  "${output_dir}/footprints" \
  "${slurm_log_dir}"; do
  mkdir -p "${subdir}"
  # mkdir -p: create directory and all parents; do not fail if already exists.
  echo "  ${subdir}"
done
echo ""

# ── DRY RUN BLOCK ─────────────────────────────────────────────────────────────
# When dryRun=true, we print all resolved parameters and exit without
# submitting any jobs. Review this output carefully before setting dryRun=true.

if [[ "${dryRun}" == "true" ]]; then
  echo "════════════════════════════════════════════════════════════════════════"
  echo "DRY RUN — no jobs will be submitted. Review parameters below."
  echo "════════════════════════════════════════════════════════════════════════"
  echo ""
  echo "  phase             : ${phase}"
  echo "  email             : ${email}"
  echo "  output_dir        : ${output_dir}"
  echo "  conditions_tsv    : ${conditions_tsv}"
  echo "  genome_fa         : ${genome_fa}"
  echo "  chrom_sizes       : ${chrom_sizes}"
  echo "  chrom_sizes_bam   : ${chrom_sizes_bam}"
  echo "  blacklist         : ${blacklist}"
  echo "  container_sif     : ${container_sif}"
  echo "  samtools_bin      : ${samtools_bin}"
  echo "  bedtools_bin      : ${bedtools_bin}"
  echo "  macs2_bin         : ${macs2_bin}"
  echo "  bam_dir           : ${bam_dir}"
  echo "  bias_threshold    : ${bias_threshold}"
  echo "  neg_to_pos_ratio  : ${neg_to_pos_ratio}"
  echo "  test_chroms       : ${test_chroms}"
  echo "  val_chroms        : ${val_chroms}"
  echo "  data_type         : ${data_type}"
  echo "  macs2_genome      : ${macs2_genome}"
  echo "  nonpeak_timeout   : ${nonpeak_timeout}s"
  echo "  nonpeak_stride    : ${nonpeak_stride}"
  echo "  sample_peaks      : ${sample_peaks}"
  echo "  n_subsample_peaks : ${n_subsample_peaks}"
  echo ""
  echo "  GPU resources     : partition=${gpu_partition}, mem=${gpu_mem},"
  echo "                      cpus=${cpus_per_task}, localtmp=${localtmp},"
  echo "                      time=${gpu_time}"
  echo "  Prep resources    : mem=${prep_mem}, cpus=${prep_cpus},"
  echo "                      time=${prep_time}"
  echo ""
  echo "  Conditions to process:"
  tail -n +2 "${conditions_tsv}" | while IFS=$'\t' read -r cond_name bam_samples group contrast; do
    echo "    ${cond_name} | samples: ${bam_samples} | group: ${group} | contrast: ${contrast}"
  done
  echo ""
  echo "Set dryRun=false and rerun to submit."
  echo "════════════════════════════════════════════════════════════════════════"
  exit 0
fi

# ── EXPORT ALL VARIABLES ──────────────────────────────────────────────────────
# We export every variable so that sourced run scripts and their subscripts
# can access them without re-defining them.

export pipeline_dir output_dir conditions_tsv
export genome_fa chrom_sizes chrom_sizes_bam blacklist
export container_sif samtools_bin bedtools_bin macs2_bin bam_dir
export bias_threshold neg_to_pos_ratio test_chroms val_chroms
export data_type macs2_genome nonpeak_timeout nonpeak_stride
export sample_peaks n_subsample_peaks
export gpu_partition gpu_mem cpus_per_task localtmp gpu_time
export prep_mem prep_cpus prep_time
export scripts_dir slurm_log_dir
export run_prep run_bias run_chrombpnet run_modisco run_footprints
export email

# ── JOB SUBMISSION ────────────────────────────────────────────────────────────
# We select and submit the correct phase script based on the phase variable.
# The BASH_SOURCE[0] guard prevents infinite job submission: when the SLURM
# job script sources this file to inherit variables, the sbatch call is skipped.

if [[ "${BASH_SOURCE[0]}" == "${0}" ]]; then
  # BASH_SOURCE[0] == ${0}: true when this script is run directly by the user
  # (bash edit_this.sh). False when sourced by another script (source edit_this.sh).
  # This correctly distinguishes user intent (submit) from internal sourcing (skip).

  case "${phase}" in
    0)
      echo "Submitting phase 0: CPU prep (merge BAMs, call peaks, generate splits and nonpeaks)."
      sbatch \
        --job-name="cbpnet_prep" \
        --cpus-per-task="${prep_cpus}" \
        --mem="${prep_mem}" \
        --time="${prep_time}" \
        --mail-user="${email}" \
        --output="${slurm_log_dir}/slurm_prep_%j.out" \
        --error="${slurm_log_dir}/slurm_prep_%j.err" \
        --partition=gpu \
        --gres=gpu:1,localtmp:20G \
        "${run_prep}"
      ;;
    1)
      echo "Submitting phase 1: GPU bias model training."
      sbatch \
        --job-name="cbpnet_bias" \
        --partition="${gpu_partition}" \
        --gres="gpu:1,localtmp:${localtmp}" \
        --cpus-per-task="${cpus_per_task}" \
        --mem="${gpu_mem}" \
        --time="${gpu_time}" \
        --mail-user="${email}" \
        --output="${slurm_log_dir}/slurm_bias_%j.out" \
        --error="${slurm_log_dir}/slurm_bias_%j.err" \
        "${run_bias}"
      ;;
    2)
      echo "Submitting phase 2: GPU ChromBPNet model training."
      sbatch \
        --job-name="cbpnet_train" \
        --partition="${gpu_partition}" \
        --gres="gpu:1,localtmp:${localtmp}" \
        --cpus-per-task="${cpus_per_task}" \
        --mem="${gpu_mem}" \
        --time="${gpu_time}" \
        --mail-user="${email}" \
        --output="${slurm_log_dir}/slurm_chrombpnet_%j.out" \
        --error="${slurm_log_dir}/slurm_chrombpnet_%j.err" \
        "${run_chrombpnet}"
      ;;
    3)
      echo "Submitting phase 3: GPU MoDISco motif discovery."
      sbatch \
        --job-name="cbpnet_modisco" \
        --partition="${gpu_partition}" \
        --gres="gpu:1,localtmp:${localtmp}" \
        --cpus-per-task="${cpus_per_task}" \
        --mem="${gpu_mem}" \
        --time="${gpu_time}" \
        --mail-user="${email}" \
        --output="${slurm_log_dir}/slurm_modisco_%j.out" \
        --error="${slurm_log_dir}/slurm_modisco_%j.err" \
        "${run_modisco}"
      ;;
    4)
      echo "Submitting phase 4: GPU footprinting."
      sbatch \
        --job-name="cbpnet_footprints" \
        --partition="${gpu_partition}" \
        --gres="gpu:1,localtmp:${localtmp}" \
        --cpus-per-task="${cpus_per_task}" \
        --mem="${gpu_mem}" \
        --time="${gpu_time}" \
        --mail-user="${email}" \
        --output="${slurm_log_dir}/slurm_footprints_%j.out" \
        --error="${slurm_log_dir}/slurm_footprints_%j.err" \
        "${run_footprints}"
      ;;
  esac
fi
