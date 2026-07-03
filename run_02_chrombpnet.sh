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
# SCRIPT : run_02_chrombpnet.sh
# PURPOSE: SLURM GPU job script for ChromBPNet main model training phase.
#          Trains one bias-factorized ChromBPNet model per condition (6 total)
#          sequentially on a single GPU. Each model takes the pre-trained
#          bias model (phase 1 output) as input and learns true TF-driven
#          chromatin accessibility after subtracting Tn5 insertion bias.
#          The primary output is chrombpnet_nobias.h5 — the TF-only model
#          used for all downstream analyses (MoDISco, footprinting).
#
# INPUTS :
#   - Merged BAMs       : ${output_dir}/merged_bams/{condition}.merged.bam
#   - Filtered peaks    : ${output_dir}/peaks/{condition}_peaks_filtered.narrowPeak
#   - Nonpeaks          : ${output_dir}/nonpeaks/{condition}_negatives.bed
#   - Splits JSON       : ${output_dir}/splits/fold_0.json
#   - Bias model        : ${output_dir}/models/{condition}/bias/models/bias.h5
#   - Genome FASTA      : ${genome_fa}
#   - chrom_sizes       : ${chrom_sizes}
#
# OUTPUTS:
#   - TF model          : ${output_dir}/models/{condition}/chrombpnet/models/chrombpnet_nobias.h5
#   - Combined model    : ${output_dir}/models/{condition}/chrombpnet/models/chrombpnet.h5
#   - Scaled bias model : ${output_dir}/models/{condition}/chrombpnet/models/bias_model_scaled.h5
#   - QC report HTML    : ${output_dir}/models/{condition}/chrombpnet/evaluation/overall_report.html
#   - QC report PDF     : ${output_dir}/models/{condition}/chrombpnet/evaluation/overall_report.pdf
#
# USAGE  :
#   Do not run directly. Submit via edit_this.sh with phase=2:
#     bash edit_this.sh
#
# !! MANDATORY MANUAL STEP BEFORE SUBMITTING THIS PHASE !!
#   Phase 1 (bias training) must be complete and QC-verified for ALL
#   conditions before submitting phase 2. The bias model quality directly
#   determines ChromBPNet model quality — a poor bias model produces a
#   poor TF model that cannot be fixed in phase 2.
#
# !! MANDATORY MANUAL STEP AFTER THIS JOB COMPLETES !!
#   Inspect overall_report.html for EVERY condition before submitting phase 3.
#   The chrombpnet_nobias.h5 model must satisfy both criteria:
#     1. Learns expected TF binding motifs (e.g. ETS, AP-1, GATA family).
#     2. Does NOT learn Tn5 enzyme bias motifs.
#   If either criterion fails: do NOT simply rerun phase 2. First inspect
#   the bias model (phase 1 QC report) — the bias correction may be
#   incomplete. Retrain phase 1 with adjusted bias_threshold if needed.
#   Only resubmit phase 2 after phase 1 QC passes cleanly.
# ══════════════════════════════════════════════════════════════════════════════

#SBATCH --job-name=cbpnet_train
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
# time: maximum wall-clock time. 6 conditions × up to 4h each = 24h max.
# ChromBPNet main model training takes longer than bias model training.
# Overridden by sbatch command line in edit_this.sh.

#SBATCH --output=logs/slurm_chrombpnet_%j.out
# output: stdout log path. %j is replaced by SLURM job ID.

#SBATCH --error=logs/slurm_chrombpnet_%j.err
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

# ── Helper function ───────────────────────────────────────────────────────────
log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

# ── Capture all output to a timestamped pipeline log ─────────────────────────
pipeline_log="${output_dir}/chrombpnet_run_$(date +%Y%m%d_%H%M%S).log"

{

log_progress "SCRIPT STARTED: run_02_chrombpnet.sh."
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
log_progress "GPU verified — proceeding with ChromBPNet model training."
echo ""

# ── Verify all bias models exist before entering training loop ───────────────
# We check that every condition has a trained bias.h5 before starting any
# ChromBPNet training. A missing bias model for any condition indicates phase 1
# did not complete successfully. We fail early here rather than partway through
# a multi-hour training run.

log_progress "Verifying bias models exist for all conditions."

while IFS=$'\t' read -r cond_name bam_samples group contrast; do
  [[ "${cond_name}" == "condition_name" ]] && continue
  # Skip the header line.

  bias_model_check="${output_dir}/models/${cond_name}/bias/models/bias.h5"
  if [[ ! -f "${bias_model_check}" || ! -s "${bias_model_check}" ]]; then
    echo "ERROR: bias model missing or empty for ${cond_name}: ${bias_model_check}" >&2
    echo "       Complete phase 1 (bias training) and verify QC reports" >&2
    echo "       before submitting phase 2." >&2
    exit 1
  fi
  echo "  OK: bias model confirmed for ${cond_name}."
done < "${conditions_tsv}"

log_progress "All bias models verified — proceeding."
echo ""

# ── Run ChromBPNet training subscript ────────────────────────────────────────
log_progress "STEP 8 STARTED: ChromBPNet model training for all conditions."
bash "${scripts_dir}/08_chrombpnet_training.sh"
log_progress "STEP 8 COMPLETE: ChromBPNet model training finished for all conditions."
echo ""

# ── Post-training summary ─────────────────────────────────────────────────────
echo "════════════════════════════════════════════════════════════════════════"
echo "ChromBPNet training summary"
echo "════════════════════════════════════════════════════════════════════════"
echo ""
echo "ChromBPNet TF models produced (chrombpnet_nobias.h5):"
find "${output_dir}/models" -name "chrombpnet_nobias.h5" 2>/dev/null \
  | sort \
  | while read -r f; do
      echo "  $(du -sh "${f}") — ${f}"
    done
echo ""
echo "QC reports produced:"
find "${output_dir}/models" -name "overall_report.html" -path "*/chrombpnet/*" 2>/dev/null \
  | sort \
  | while read -r f; do
      echo "  ${f}"
    done
echo ""
echo "════════════════════════════════════════════════════════════════════════"
echo "!! MANDATORY: inspect overall_report.html for each condition above"
echo "   before submitting phase 3 (MoDISco motif discovery)."
echo "   Criteria: (1) TF binding motifs learned (e.g. ETS, AP-1, GATA),"
echo "             (2) NO Tn5 enzyme bias motifs learned."
echo "   If criteria fail: do NOT simply rerun phase 2."
echo "   First inspect phase 1 bias QC report — bias correction may be"
echo "   incomplete. Retrain phase 1 with adjusted bias_threshold if needed."
echo "   Only resubmit phase 2 after phase 1 QC passes cleanly."
echo "════════════════════════════════════════════════════════════════════════"
echo ""
log_progress "SCRIPT COMPLETE: run_02_chrombpnet.sh."

} 2>&1 | tee -a "${pipeline_log}"