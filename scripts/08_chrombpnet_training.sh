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
# SCRIPT : scripts/08_chrombpnet_training.sh
# PURPOSE: Train one bias-factorized ChromBPNet model per condition using the
#          chrombpnet pipeline command. Each model takes the pre-trained bias
#          model from phase 1 as input and learns true TF-driven chromatin
#          accessibility by subtracting learned Tn5 insertion bias during
#          training. The primary output is chrombpnet_nobias.h5 — the TF-only
#          model used for all downstream analyses (MoDISco, footprinting).
#
#          The bias model path (-b parameter) must point to the bias.h5
#          produced by phase 1 for the same condition. Each condition uses
#          its own condition-matched bias model — not a shared one.
#
# INPUTS (per condition):
#   - Merged BAM      : ${output_dir}/merged_bams/{condition}.merged.bam
#   - Filtered peaks  : ${output_dir}/peaks/{condition}_peaks_filtered.narrowPeak
#   - Nonpeaks        : ${output_dir}/nonpeaks/{condition}_negatives.bed
#   - Splits JSON     : ${output_dir}/splits/fold_0.json
#   - Bias model      : ${output_dir}/models/{condition}/bias/models/bias.h5
#   - Genome FASTA    : ${genome_fa}
#   - chrom_sizes     : ${chrom_sizes_bam}
#
# OUTPUTS (per condition):
#   - ${output_dir}/models/{condition}/chrombpnet/models/chrombpnet_nobias.h5
#     The TF-only model. Primary output for all downstream analyses.
#     Predicts bias-corrected accessibility from DNA sequence alone.
#   - ${output_dir}/models/{condition}/chrombpnet/models/chrombpnet.h5
#     Combined model (TF + bias). Not used for downstream analyses directly.
#   - ${output_dir}/models/{condition}/chrombpnet/models/bias_model_scaled.h5
#     The bias model rescaled to the accessibility signal range of this
#     condition. Produced automatically during chrombpnet pipeline.
#   - ${output_dir}/models/{condition}/chrombpnet/evaluation/overall_report.html
#   - ${output_dir}/models/{condition}/chrombpnet/evaluation/overall_report.pdf
#
# !! QC NOTE (wiki) !!
#   The motif list in overall_report.html is from a random subset of 30,000
#   peaks only — it is a quick QC check, not a representative motif summary.
#   Full motif discovery requires MoDISco on all peaks (phase 3).
#
# CALLED BY: run_02_chrombpnet.sh (STEP 8)
# ══════════════════════════════════════════════════════════════════════════════

log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

log_progress "08_chrombpnet_training.sh: starting ChromBPNet model training for all conditions."
echo ""

splits_json="${output_dir}/splits/fold_0.json"
# splits_json: shared chromosome splits file — same for all conditions.
# All 6 models use identical train/val/test chromosome partitioning so
# cross-condition performance comparisons are valid.

# Verify splits JSON exists before entering the loop.
if [[ ! -f "${splits_json}" || ! -s "${splits_json}" ]]; then
  echo "ERROR: splits JSON not found: ${splits_json}" >&2
  echo "       Run phase 0 (prep) first." >&2
  exit 1
fi

# ── Loop over all conditions ──────────────────────────────────────────────────

while IFS=$'\t' read -r cond_name bam_samples group contrast; do
  # IFS=$'\t': split on tabs only — TSV columns are tab-delimited.

  [[ "${cond_name}" == "condition_name" ]] && continue
  # Skip the header line — the first line of the TSV contains column names.

  log_progress "Processing condition: ${cond_name}."

  # ── Resolve input paths for this condition ────────────────────────────────
  merged_bam="${output_dir}/merged_bams/${cond_name}.merged.bam"
  # merged_bam: condition-level BAM produced in phase 0 by merging all
  # replicate BAMs for this condition. Provides depth-pooled ATAC signal.

  filtered_peaks="${output_dir}/peaks/${cond_name}_peaks_filtered.narrowPeak"
  # filtered_peaks: blacklist-filtered MACS2 peaks for this condition.
  # Used as positive training regions — centered on MACS2 summits (col 10).

  nonpeaks="${output_dir}/nonpeaks/${cond_name}_negatives.bed"
  # nonpeaks: GC-matched background regions for this condition produced
  # in phase 0. Used as negative training regions.

  bias_model="${output_dir}/models/${cond_name}/bias/models/bias.h5"
  # bias_model: the trained Tn5 bias model for this condition from phase 1.
  # Each condition uses its own condition-matched bias model — not a shared
  # one — because Tn5 insertion bias may vary with sequencing depth and
  # library composition across conditions.

  chrombpnet_output_dir="${output_dir}/models/${cond_name}/chrombpnet"
  # chrombpnet_output_dir: output directory for this condition's ChromBPNet
  # model. Separate from the bias output directory under the same condition.

  chrombpnet_nobias="${chrombpnet_output_dir}/models/chrombpnet_nobias.h5"
  # chrombpnet_nobias: the TF-only model — primary output of this step.
  # Used for all downstream analyses: MoDISco motif discovery, footprinting,
  # contribution score bigwigs, and variant effect prediction.

  chrombpnet_report="${chrombpnet_output_dir}/evaluation/overall_report.html"
  # chrombpnet_report: HTML QC report summarising training metrics and
  # a quick motif check on a random subset of 30,000 peaks (wiki note:
  # not representative of all peaks — full motif summary requires MoDISco).

  # ── Verify all required inputs exist before attempting training ───────────
  for f in "${merged_bam}" "${filtered_peaks}" "${nonpeaks}" \
            "${splits_json}" "${bias_model}"; do
    if [[ ! -f "${f}" || ! -s "${f}" ]]; then
      echo "ERROR: required input not found or empty for ${cond_name}: ${f}" >&2
      echo "       Ensure phase 0 (prep) and phase 1 (bias training)" >&2
      echo "       completed successfully before submitting phase 2." >&2
      exit 1
    fi
  done
  echo "  All inputs verified for ${cond_name}."

  # ── Skip if ChromBPNet model already exists ───────────────────────────────
  # We skip conditions whose chrombpnet_nobias.h5 already exists and is
  # non-empty. This allows a failed or partial run to resume without
  # repeating already-completed conditions.
  if [[ -f "${chrombpnet_nobias}" && -s "${chrombpnet_nobias}" ]]; then
    log_progress "  SKIP: ChromBPNet model already exists: ${chrombpnet_nobias}"
    echo ""
    continue
  fi

  # Create output directory for this condition's ChromBPNet model.
  mkdir -p "${chrombpnet_output_dir}"
  # mkdir -p: create directory tree including all parent directories.
  # No error if directory already exists.

  log_progress "  Starting ChromBPNet training for ${cond_name}."

  # tool contract ──────────────────────────────────────────────────────────────
  #   tool    : chrombpnet pipeline (inside apptainer container)
  #   purpose : train a bias-factorized ChromBPNet model that learns true
  #             TF-driven chromatin accessibility from DNA sequence. The bias
  #             model (-b) is used to subtract Tn5 insertion bias during
  #             training so the main model (chrombpnet_nobias.h5) learns only
  #             TF binding grammar. Primary output for all downstream analyses.
  #   input   : merged condition BAM, filtered peaks, GC-matched nonpeaks,
  #             genome FASTA, chrom.sizes, splits JSON, trained bias model.
  #   output  : chrombpnet_nobias.h5 (TF model), chrombpnet.h5 (combined),
  #             bias_model_scaled.h5, overall_report.html, overall_report.pdf.
  #   flags   :
  #     -ibam : input BAM file. The merged condition-level BAM provides
  #             depth-pooled signal across all replicates for this condition.
  #     -d    : assay type. "ATAC" sets ATAC-seq specific preprocessing,
  #             including correct fragment shift estimation for paired-end data.
  #     -g    : genome FASTA. Used to extract 2114 bp DNA sequences centered
  #             on each peak summit for model input.
  #     -c    : chrom.sizes file. Used to validate genomic coordinates and
  #             restrict training to standard chromosomes.
  #     -p    : filtered peaks narrowPeak file. Positive training regions
  #             centered at summit (col 2 + col 10).
  #     -n    : nonpeaks BED file. GC-matched negative training regions
  #             generated in phase 0 with chrombpnet prep nonpeaks.
  #     -fl   : splits JSON. Defines train/val/test chromosome partitioning.
  #             Shared across all 6 conditions for fair cross-condition
  #             performance comparison.
  #     -b    : path to the pre-trained bias model (bias.h5) for this
  #             condition from phase 1. The bias model is frozen during
  #             ChromBPNet training — only the TF sub-model is trained.
  #             NOTE: unlike chrombpnet bias pipeline where -b is a threshold
  #             float, here -b is a file path to the trained model weights.
  #     -o    : output directory for this condition's ChromBPNet model.
  #             chrombpnet pipeline creates models/, logs/, auxiliary/,
  #             and evaluation/ subdirectories inside this directory.
  #   assumes : GPU is available and visible via --nv flag.
  #             /fast filesystem is mounted via --bind /fast:/fast.
  #             bias.h5 for this condition has passed phase 1 QC inspection.
  # ────────────────────────────────────────────────────────────────────────────
  apptainer exec \
    --nv \
    --bind /fast:/fast \
    "${container_sif}" \
    chrombpnet pipeline \
      -ibam "${merged_bam}" \
      -d    "${data_type}" \
      -g    "${genome_fa}" \
      -c    "${chrom_sizes_bam}" \
      -p    "${filtered_peaks}" \
      -n    "${nonpeaks}" \
      -fl   "${splits_json}" \
      -b    "${bias_model}" \
      -o    "${chrombpnet_output_dir}"
    < /dev/null
  # < /dev/null : explicitly redirect apptainer's stdin from /dev/null.
  #               Without this, apptainer reads from the while loop's file
  #               descriptor during container initialization, consuming part
  #               of the TSV and causing one extra empty loop iteration with
  #               cond_name="" after the real condition completes.
  #               Rule: always redirect stdin to /dev/null for any tool called
  #               inside a while read loop that does not explicitly need stdin.
  # --nv: passes GPU hardware from the SLURM node into the container.
  #       Without this flag TensorFlow cannot see the GPU and training
  #       falls back to CPU, which is orders of magnitude slower.
  # --bind /fast:/fast: mounts /fast from the host into the container at
  #       the same path so all input files and output dirs are accessible.
  # Note: no -fp file prefix used — the output directory per condition
  #       provides sufficient namespacing for all output files.

  # ── Verify primary output was produced ───────────────────────────────────
  # chrombpnet_nobias.h5 is the definitive output — its absence means
  # training failed or was interrupted before completion.
  if [[ ! -f "${chrombpnet_nobias}" || ! -s "${chrombpnet_nobias}" ]]; then
    echo "ERROR: chrombpnet_nobias.h5 not produced for ${cond_name}." >&2
    echo "       Expected at: ${chrombpnet_nobias}" >&2
    echo "       Check training log above for errors." >&2
    exit 1
  fi
  echo "  OK: chrombpnet_nobias.h5 written: ${chrombpnet_nobias} ($(du -sh "${chrombpnet_nobias}" | cut -f1))"

  # Verify QC report was produced.
  if [[ ! -f "${chrombpnet_report}" ]]; then
    echo "  WARN: QC report not found: ${chrombpnet_report}" >&2
    echo "        Training may have completed but report generation failed." >&2
  else
    echo "  OK: QC report written: ${chrombpnet_report}"
    echo "  !! REMINDER: inspect this report before submitting phase 3."
    echo "     The report motif list is from 30,000 peaks only (wiki note)."
    echo "     Full motif summary requires MoDISco on all peaks (phase 3)."
  fi

  log_progress "  COMPLETE: ChromBPNet model trained for ${cond_name}."
  echo ""

done < "${conditions_tsv}"

# ── Final verification ────────────────────────────────────────────────────────
echo "── ChromBPNet training summary ──────────────────────────────────────────"

n_expected=$(tail -n +2 "${conditions_tsv}" | wc -l)
# n_expected: number of data rows in the conditions TSV — not hardcoded.
# tail -n +2: skip the header line before counting.

n_nobias_models=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      # tail -n +2 : skip the header line; output condition names only.
      # cut -f1    : extract the first tab-delimited field — condition name.
      # while read -r cond : read one condition name at a time.
      # -r         : raw mode — backslashes treated literally, not as escapes.
      echo "${output_dir}/models/${cond}/chrombpnet/models/chrombpnet_nobias.h5"
      # echo : construct the full expected path for this condition's TF model.
    done \
  | xargs -I{} bash -c '[[ -f "{}" && -s "{}" ]] && echo 1 || true' \
  | wc -l
  # xargs -I{} : substitute {} with each path from stdin, one at a time.
  # bash -c    : run a subshell to evaluate the file test.
  # -f "{}"    : true if the path exists and is a regular file.
  # -s "{}"    : true if the file is non-empty (size > 0).
  # && echo 1  : print "1" only if both tests pass.
  # || true    : if file absent or empty, do nothing — do not exit with error.
  # wc -l      : count the "1" lines — one per condition with a valid model.
  # Scoped to conditions_tsv only — never counts models from other conditions.
)
# n_nobias_models: count of successfully produced TF-only models,
# scoped to only the conditions listed in conditions_tsv.

n_chrombpnet_reports=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      # Same pattern — iterate only over conditions in conditions_tsv.
      echo "${output_dir}/models/${cond}/chrombpnet/evaluation/overall_report.html"
      # echo : construct the full expected path for this condition's QC report.
    done \
  | xargs -I{} bash -c '[[ -f "{}" ]] && echo 1 || true' \
  | wc -l
  # -f "{}"  : true if the report HTML file exists.
  # wc -l    : count conditions that produced a chrombpnet QC report.
  # Scoped to conditions_tsv — excludes bias/ overall_report.html files.
)
# n_chrombpnet_reports: count of QC reports under chrombpnet/ paths only,
# scoped to conditions in conditions_tsv.

printf "Expected TF models (chrombpnet_nobias.h5) : %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_nobias_models}" \
  "$( [[ "${n_nobias_models}" -eq "${n_expected}" ]] \
      && echo "OK" || echo "MISMATCH — investigate" )"

printf "Expected QC reports                       : %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_chrombpnet_reports}" \
  "$( [[ "${n_chrombpnet_reports}" -eq "${n_expected}" ]] \
      && echo "OK" || echo "MISMATCH — investigate" )"

if [[ "${n_nobias_models}" -ne "${n_expected}" ]]; then
  echo "ERROR: not all ChromBPNet models were produced. Check errors above." >&2
  exit 1
fi

echo ""
log_progress "08_chrombpnet_training.sh: ChromBPNet model training complete for all conditions."