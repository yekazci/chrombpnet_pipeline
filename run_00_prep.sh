#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

set -euo pipefail
# set -e  : exit immediately if any command returns a non-zero exit code.
# set -u  : treat unset variables as errors and exit.
# set -o pipefail : if any command in a pipe fails, the whole pipe fails.

trap 'echo "SCRIPT FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
# Register an error handler: if any command fails unexpectedly, print the
# line number and exit code so the failure is immediately locatable.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : run_00_prep.sh
# PURPOSE: SLURM job script for the ChromBPNet pipeline CPU prep phase.
#          Orchestrates all preprocessing steps required before GPU training:
#          preflight checks, BAM merging, peak calling, peak filtering,
#          chromosome split generation, and GC-matched nonpeak generation.
#          All parameters are inherited from edit_this.sh via export.
#
# INPUTS :
#   - Per-sample BAM files     : ${bam_dir}/D{XX}.final_s.bam (+ .bai)
#   - Genome FASTA             : ${genome_fa}
#   - Chromosome sizes         : ${chrom_sizes}
#   - Blacklist BED            : ${blacklist}
#   - Conditions TSV           : ${conditions_tsv}
#   - ChromBPNet container     : ${container_sif}
#
# OUTPUTS:
#   - Merged BAMs              : ${output_dir}/merged_bams/{condition}.merged.bam
#   - Condition peaks          : ${output_dir}/peaks/{condition}_peaks.narrowPeak
#   - Filtered peaks           : ${output_dir}/peaks/{condition}_peaks_filtered.narrowPeak
#   - Chromosome splits        : ${output_dir}/splits/fold_0.json
#   - GC-matched nonpeaks      : ${output_dir}/nonpeaks/{condition}_negatives.bed
#
# USAGE  :
#   Do not run this script directly. Submit via edit_this.sh with phase=0:
#     bash edit_this.sh
#
# NOTES  :
#   - All variables are exported from edit_this.sh — do not hardcode anything here.
#   - Splits (fold_0.json) are generated once and shared across all conditions.
#   - Nonpeak generation has a ${nonpeak_timeout}s timeout with bedtools fallback.
# ══════════════════════════════════════════════════════════════════════════════

#SBATCH --job-name=cbpnet_prep
# job-name: label shown in the SLURM queue (squeue). Overridden by sbatch
# command line in edit_this.sth — this is a fallback only.

#SBATCH --output=logs/slurm_prep_%j.out
# output: path for stdout log. %j is replaced by the SLURM job ID.
# Overridden by sbatch command line in edit_this.sh.

#SBATCH --error=logs/slurm_prep_%j.err
# error: path for stderr log. Separate from stdout so errors are easy to find.

#SBATCH --time=08:00:00
# time: maximum wall-clock time. Overridden by sbatch command line in edit_this.sh.
# Fallback: In test run, 8 hours were verified to be sufficient for 6-condition BAM merge + peak calling.

#SBATCH --mem=32G
# mem: total RAM. Overridden by sbatch command line in edit_this.sh.

#SBATCH --cpus-per-task=8
# cpus-per-task: CPU cores. Overridden by sbatch command line in edit_this.sh.

#SBATCH --gres=localtmp:20G
# localtmp: local scratch space on the node. Default 100MB is insufficient
# for temporary files written during BAM sorting and peak calling.

#SBATCH --mail-type=BEGIN,END,FAIL
# mail-type: send email at job start, end, and on failure.

#SBATCH --mail-user=yusuf.e.kazci@mdc-berlin.de
# mail-user: fallback email. Overridden by sbatch command line in edit_this.sh.

#SBATCH --export=ALL
# export: pass all environment variables from the submission environment
# into the job. Required so exported variables from edit_this.sh are visible.

#SBATCH --chdir=./
# chdir: run the job from the directory where sbatch was called.
# This ensures ${pipeline_dir} resolves correctly inside the job.

# ── Source edit_this.sh to inherit all exported variables ────────────────────
# We source edit_this.sh at the top of the job script so that all variables
# defined and exported there are available throughout this script and all
# subscripts it calls. The BASH_SOURCE guard in edit_this.sh prevents the
# sbatch call inside it from firing again when sourced here.

source "${SLURM_SUBMIT_DIR}/edit_this.sh" 2>/dev/null || true
# SLURM_SUBMIT_DIR: automatically set by SLURM to the directory from which
# sbatch was called. This locates edit_this.sh regardless of where the job runs.
# 2>/dev/null || true: suppress errors and never fail if sourcing has minor issues;
# variables are already exported into the environment via --export=ALL.

# ── Helper function ───────────────────────────────────────────────────────────

log_progress() {
  # function contract ──────────────────────────────────────────────────────────
  #   name    : log_progress
  #   purpose : print a timestamped progress message to stdout so the SLURM
  #             log shows exactly when each step started and completed.
  #   param 1 : message — string — the message to print.
  #   returns : nothing. Side effect: one timestamped line to stdout.
  # ────────────────────────────────────────────────────────────────────────────
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

# ── Capture all output to a timestamped pipeline log ─────────────────────────
# We wrap the entire pipeline body in a tee block so that all stdout and
# stderr is simultaneously printed to the terminal/SLURM log AND written
# to a persistent timestamped log file in the output directory.

pipeline_log="${output_dir}/prep_run_$(date +%Y%m%d_%H%M%S).log"
# pipeline_log: timestamped log file so each run produces a uniquely named record.

{
# Everything from here to the matching closing brace is captured by tee.

log_progress "SCRIPT STARTED: run_00_prep.sh."
log_progress "Output log: ${pipeline_log}."
echo ""

# ── STEP 1: Preflight checks ──────────────────────────────────────────────────
log_progress "STEP 1 STARTED: preflight checks."
bash "${scripts_dir}/01_preflight.sh"
# 01_preflight.sh verifies all tool binaries, input files, and the container
# before any work begins. If any check fails, the script exits and the pipeline
# stops before wasting compute on a broken configuration.
log_progress "STEP 1 COMPLETE: preflight checks passed."
echo ""

# ── STEP 2: Merge BAMs per condition ─────────────────────────────────────────
log_progress "STEP 2 STARTED: merging BAMs for all conditions."
bash "${scripts_dir}/02_merge_bams.sh"
# 02_merge_bams.sh reads conditions_tsv and for each condition merges all
# per-sample BAMs into one condition-level merged BAM, sorts, and indexes it.
log_progress "STEP 2 COMPLETE: all condition BAMs merged."
echo ""

# ── STEP 3: Call peaks per condition ─────────────────────────────────────────
log_progress "STEP 3 STARTED: calling peaks on merged BAMs for all conditions."
bash "${scripts_dir}/03_call_peaks.sh"
# 03_call_peaks.sh runs MACS2 on each merged BAM with -p 0.01 --nomodel
# --shift -100 --extsize 200 to produce condition-level narrowPeak files
# with summit positions in column 10.
log_progress "STEP 3 COMPLETE: peaks called for all conditions."
echo ""

# ── STEP 4: Filter peaks ──────────────────────────────────────────────────────
log_progress "STEP 4 STARTED: filtering peaks against blacklist and non-standard chromosomes."
bash "${scripts_dir}/04_filter_peaks.sh"
# 04_filter_peaks.sh removes peaks overlapping the hg38 blacklist and
# retains only standard chromosomes (chr1-22, chrX, chrY) to ensure
# ChromBPNet training is not contaminated by artifact regions.
log_progress "STEP 4 COMPLETE: peaks filtered for all conditions."
echo ""

# ── STEP 5: Generate chromosome splits ───────────────────────────────────────
log_progress "STEP 5 STARTED: generating chromosome splits (fold_0.json)."
bash "${scripts_dir}/05_generate_splits.sh"
# 05_generate_splits.sh runs chrombpnet prep splits once to produce a single
# fold_0.json shared by all conditions. The same train/val/test chromosome
# partitioning ensures fair cross-condition comparison of model performance.
log_progress "STEP 5 COMPLETE: fold_0.json generated."
echo ""

# ── STEP 6: Generate GC-matched nonpeaks per condition ───────────────────────
log_progress "STEP 6 STARTED: generating GC-matched nonpeaks for all conditions."
bash "${scripts_dir}/06_generate_nonpeaks.sh"
# 06_generate_nonpeaks.sh runs chrombpnet prep nonpeaks for each condition
# to produce GC-matched negative training regions. A timeout of ${nonpeak_timeout} 
# seconds is applied. If the command does not complete within this time, 
# the bedtools fallback method is used.
log_progress "STEP 6 COMPLETE: nonpeaks generated for all conditions."
echo ""

# ── Prep phase summary ────────────────────────────────────────────────────────
log_progress "ALL PREP STEPS COMPLETE."
echo ""
echo "════════════════════════════════════════════════════════════════════════"
echo "Prep phase summary"
echo "════════════════════════════════════════════════════════════════════════"
echo ""
echo "Merged BAMs:"
ls -lh "${output_dir}/merged_bams/"*.merged.bam 2>/dev/null || echo "  NONE FOUND"
echo ""
echo "Filtered peaks:"
ls -lh "${output_dir}/peaks/"*_peaks_filtered.narrowPeak 2>/dev/null || echo "  NONE FOUND"
echo ""
echo "Splits:"
ls -lh "${output_dir}/splits/"*.json 2>/dev/null || echo "  NONE FOUND"
echo ""
echo "Nonpeaks:"
ls -lh "${output_dir}/nonpeaks/"*_negatives.bed 2>/dev/null || echo "  NONE FOUND"
echo ""
echo "════════════════════════════════════════════════════════════════════════"
echo "Next step: inspect the summary above, then submit phase 1 (bias training):"
echo "  Set phase=1 in edit_this.sh and run: bash edit_this.sh"
echo "  IMPORTANT: after phase 1 completes, inspect overall_report.html for"
echo "  each condition before submitting phase 2."
echo "════════════════════════════════════════════════════════════════════════"
echo ""

log_progress "SCRIPT COMPLETE: run_00_prep.sh."

} 2>&1 | tee -a "${pipeline_log}"
# 2>&1 : redirect stderr into stdout so both streams are captured together.
# tee -a: write the combined stream to the log file while also printing
# it to stdout (which SLURM captures in the .out log file).
# -a: append mode — safe if the log file already exists from a previous run.
