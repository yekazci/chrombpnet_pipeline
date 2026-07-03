#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

set -euo pipefail
# set -e  : exit immediately if any command returns a non-zero exit code.
# set -u  : treat unset variables as errors and exit.
# set -o pipefail : if any command in a pipe fails, the whole pipe fails.

trap 'echo "SCRIPT FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
# Register an error handler: prints the failing line number and exit code.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : run_01_bias.sh
# PURPOSE: SLURM GPU job script for ChromBPNet bias model training phase.
#          Trains one bias model per condition (6 total) sequentially on a
#          single GPU. The bias model learns Tn5 insertion sequence preference
#          and GC content artifacts from nonpeak regions. It is trained before
#          the main ChromBPNet model so that its learned bias can be subtracted
#          during main model training, isolating true TF-driven accessibility.
#
# INPUTS :
#   - Merged BAMs     : ${output_dir}/merged_bams/{condition}.merged.bam
#   - Filtered peaks  : ${output_dir}/peaks/{condition}_peaks_filtered.narrowPeak
#   - Nonpeaks        : ${output_dir}/nonpeaks/{condition}_negatives.bed
#   - Splits JSON     : ${output_dir}/splits/fold_0.json
#   - Genome FASTA    : ${genome_fa}
#   - chrom_sizes     : ${chrom_sizes}
#
# OUTPUTS:
#   - Bias model      : ${output_dir}/models/{condition}/bias/models/bias.h5
#   - QC report HTML  : ${output_dir}/models/{condition}/bias/evaluation/overall_report.html
#   - QC report PDF   : ${output_dir}/models/{condition}/bias/evaluation/overall_report.pdf
#
# USAGE  :
#   Do not run directly. Submit via edit_this.sh with phase=1:
#     bash edit_this.sh
#
# !! MANDATORY MANUAL STEP AFTER THIS JOB COMPLETES !!
#   Inspect overall_report.html for EVERY condition before submitting phase 2.
#   The bias model must satisfy all three criteria:
#     1. Learns expected Tn5 insertion bias motif:
#         A palindromic ~9–21 bp Tn5 insertion preference motif
#         represented as a PWM/logo.
#     2. Does NOT learn TF binding motifs.
#     3. GC content distribution of nonpeaks matches peaks.
#   If any criterion fails, adjust bias_threshold (-b) in edit_this.sh and
#   rerun this phase before proceeding to phase 2.
# ══════════════════════════════════════════════════════════════════════════════

#SBATCH --job-name=cbpnet_bias
# job-name: label shown in SLURM queue. Overridden by sbatch command line.

#SBATCH --partition=gpu
# partition: GPU partition. Overridden by sbatch command line in edit_this.sh.

#SBATCH --gres=gpu:1,localtmp:50G
# gres: request 1 GPU and 50G local scratch space. Both in ONE --gres flag —
# using two separate --gres flags causes the second to overwrite the first.
# 50G is required — ChromBPNet initialization generates bigwigs from large
# merged BAMs and exceeds 20G localtmp (confirmed by job 2615981 failure).
# Overridden by sbatch command line in edit_this.sh.

#SBATCH --cpus-per-task=8
# cpus-per-task: CPU cores for data loading alongside GPU computation.
# Overridden by sbatch command line in edit_this.sh.

#SBATCH --mem=128G
# mem: total RAM. ChromBPNet loads the full genome into memory during training.
# Overridden by sbatch command line in edit_this.sh.

#SBATCH --time=24:00:00
# time: maximum wall-clock time. 6 conditions × up to 3h each = 18h max.
# 24h provides a safe margin. Overridden by sbatch command line.

#SBATCH --output=logs/slurm_bias_%j.out
# output: stdout log path. %j is replaced by SLURM job ID.

#SBATCH --error=logs/slurm_bias_%j.err
# error: stderr log path. Separate from stdout for easy error scanning.

#SBATCH --mail-type=BEGIN,END,FAIL
# mail-type: notify on job start, end, and failure.

#SBATCH --mail-user=yusuf.e.kazci@mdc-berlin.de
# mail-user: fallback email. Overridden by sbatch command line in edit_this.sh.

#SBATCH --export=ALL
# export: pass all environment variables from the submission environment.
# Required so exported variables from edit_this.sh are visible inside the job.

#SBATCH --chdir=./
# chdir: run the job from the directory where sbatch was called.

# ── Source edit_this.sh to inherit all exported variables ────────────────────
# SLURM_SUBMIT_DIR: set by SLURM to the directory from which sbatch was called.
# The BASH_SOURCE guard in edit_this.sh prevents the sbatch call from re-firing.
# 2>/dev/null || true: never fail if sourcing has minor issues — variables are
# already in the environment via --export=ALL. 
# NOTE: Above comment is related to a sourcing command, which does not exist anymore.

# ── Helper function ───────────────────────────────────────────────────────────
log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

# ── Capture all output to a timestamped pipeline log ─────────────────────────
pipeline_log="${output_dir}/bias_run_$(date +%Y%m%d_%H%M%S).log"

{

log_progress "SCRIPT STARTED: run_01_bias.sh."
log_progress "Output log: ${pipeline_log}."
echo ""

# ── Verify GPU is visible to TensorFlow inside the container ─────────────────
# We confirm GPU access before starting any training. A job landing on a CPU
# node without GPU would waste hours producing a CPU-only model.

log_progress "Verifying GPU visibility inside container."

gpu_check=$(apptainer exec --nv \
  --bind /fast:/fast \
  "${container_sif}" \
  python -c "import tensorflow as tf; \
    gpus = tf.config.list_physical_devices('GPU'); \
    print('GPU_COUNT:', len(gpus)); \
    [print('GPU:', g.name) for g in gpus]" 2>&1)
# apptainer exec --nv: pass GPU hardware from the node into the container.
# --bind /fast:/fast: mount the /fast filesystem inside the container.
# python -c: run inline Python to query TensorFlow for visible GPU devices.

echo "${gpu_check}"

if ! echo "${gpu_check}" | grep -q "GPU_COUNT: [1-9]"; then
  # grep -q "GPU_COUNT: [1-9]": true if at least 1 GPU is visible.
  echo "ERROR: no GPU detected inside container. Check --nv flag and partition." >&2
  exit 1
fi
log_progress "GPU verified — proceeding with bias model training."
echo ""

# ── Run bias training subscript ───────────────────────────────────────────────
log_progress "STEP 7 STARTED: bias model training for all conditions."
bash "${scripts_dir}/07_bias_training.sh"
log_progress "STEP 7 COMPLETE: bias model training finished for all conditions."
echo ""

# ── Post-training summary ─────────────────────────────────────────────────────
echo "════════════════════════════════════════════════════════════════════════"
echo "Bias training summary"
echo "════════════════════════════════════════════════════════════════════════"
echo ""
echo "Bias models produced:"
find "${output_dir}/models" -name "bias.h5" 2>/dev/null \
  | sort \
  | while read -r f; do
      echo "  $(du -sh "${f}") — ${f}"
    done
echo ""
echo "QC reports produced:"
find "${output_dir}/models" -name "overall_report.html" -path "*/bias/*" 2>/dev/null \
  | sort \
  | while read -r f; do
      echo "  ${f}"
    done
echo ""
echo "════════════════════════════════════════════════════════════════════════"
echo "!! MANDATORY: inspect overall_report.html for each condition above"
echo "   before submitting phase 2 (chrombpnet training)."
echo "   Criteria: (1) Tn5 bias motif learned, (2) NO TF motifs learned,"
echo "   (3) nonpeak GC distribution matches peaks."
echo "   If any criterion fails: adjust bias_threshold in edit_this.sh"
echo "   and resubmit phase 1 before continuing."
echo "════════════════════════════════════════════════════════════════════════"
echo ""
log_progress "SCRIPT COMPLETE: run_01_bias.sh."

} 2>&1 | tee -a "${pipeline_log}"
