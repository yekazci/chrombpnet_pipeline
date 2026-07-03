#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

set -euo pipefail
# set -e  : exit immediately if any command returns a non-zero exit code.
# set -u  : treat unset variables as errors and exit.
# set -o pipefail : if any command in a pipe fails, the whole pipe fails.

# It means: Exit on errors, exit on undefined variables, and don't hide failures inside 
# pipelines.

trap 'echo "SCRIPT FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
# Register an error handler: prints the failing line number and exit code.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : scripts/07_bias_training.sh
# PURPOSE: Train one ChromBPNet bias model per condition using the
#          chrombpnet bias pipeline command. The bias model learns technical
#          Tn5 insertion sequence preference and GC content artifacts from
#          nonpeak regions. After training, the bias model's learned signal
#          is subtracted during main ChromBPNet training (phase 2) so that
#          the main model learns only true TF-driven chromatin accessibility.
#
#          The bias threshold (-b parameter) controls how aggressively the
#          model is penalized for learning TF motifs. Start with 0.5 (wiki
#          recommendation for ATAC). Adjust based on QC report inspection.
#
# INPUTS :
#   - Merged BAM      : ${output_dir}/merged_bams/{condition}.merged.bam
#   - Filtered peaks  : ${output_dir}/peaks/{condition}_peaks_filtered.narrowPeak
#   - Nonpeaks        : ${output_dir}/nonpeaks/{condition}_negatives.bed
#   - Splits JSON     : ${output_dir}/splits/fold_0.json
#   - Genome FASTA    : ${genome_fa}
#   - chrom_sizes     : ${chrom_sizes_bam}
#
# OUTPUTS (per condition):
#   - ${output_dir}/models/{condition}/bias/models/bias.h5
#   - ${output_dir}/models/{condition}/bias/evaluation/overall_report.html
#   - ${output_dir}/models/{condition}/bias/evaluation/overall_report.pdf
#
# CALLED BY: run_01_bias.sh (STEP 7)
# ══════════════════════════════════════════════════════════════════════════════

log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

log_progress "07_bias_training.sh: starting bias model training for all conditions."
echo ""

splits_json="${output_dir}/splits/fold_0.json"
# splits_json: shared chromosome splits file — same for all conditions.

# Verify splits JSON exists before entering the loop.
if [[ ! -f "${splits_json}" || ! -s "${splits_json}" ]]; then
  echo "ERROR: splits JSON not found: ${splits_json}" >&2
  echo "       Run phase 0 (prep) first." >&2
  exit 1
fi

# ── Loop over all conditions ──────────────────────────────────────────────────

while IFS=$'\t' read -r cond_name bam_samples group contrast; do
  # IFS=$'\t': split on tabs only.

  [[ "${cond_name}" == "condition_name" ]] && continue
  # Skip the header line.
  [[ -z "${cond_name}" ]] && continue
  # [[ -z "${cond_name}" ]] : true if cond_name is empty (zero length) —
  #                           happens when while-read iterates over the
  #                           POSIX trailing newline at end of file.
  # && continue             : skip the rest of this loop iteration immediately
  #                           and move to the next read — do not attempt to
  #                           construct paths or run tools with an empty name.

  log_progress "Processing condition: ${cond_name}."

  # ── Resolve input paths for this condition ────────────────────────────────
  merged_bam="${output_dir}/merged_bams/${cond_name}.merged.bam"
  filtered_peaks="${output_dir}/peaks/${cond_name}_peaks_filtered.narrowPeak"
  nonpeaks="${output_dir}/nonpeaks/${cond_name}_negatives.bed"
  bias_output_dir="${output_dir}/models/${cond_name}/bias"
  bias_model="${bias_output_dir}/models/bias.h5"
  bias_report="${bias_output_dir}/evaluation/overall_report.html"

  # Verify all required inputs exist before attempting training.
  for f in "${merged_bam}" "${filtered_peaks}" "${nonpeaks}" "${splits_json}"; do
    if [[ ! -f "${f}" || ! -s "${f}" ]]; then
      echo "ERROR: required input not found or empty for ${cond_name}: ${f}" >&2
      echo "       Ensure phase 0 (prep) completed successfully." >&2
      exit 1
    fi
  done
  echo "  All inputs verified for ${cond_name}."

  # ── Skip if bias model already exists ────────────────────────────────────
  if [[ -f "${bias_model}" && -s "${bias_model}" ]]; then
    log_progress "  SKIP: bias model already exists: ${bias_model}"
    echo ""
    continue
  fi

  # Create output directory for this condition's bias model.
  mkdir -p "${bias_output_dir}"
  # mkdir -p: create directory tree; no error if it already exists.

  log_progress "  Starting bias training for ${cond_name} (bias_threshold=${bias_threshold})."

  # tool contract ──────────────────────────────────────────────────────────────
  #   tool    : chrombpnet bias pipeline (inside apptainer container)
  #   purpose : train a bias model that learns Tn5 insertion sequence preference
  #             and GC content artifacts. The trained bias.h5 is used by the
  #             main ChromBPNet model to subtract technical bias from its
  #             predictions, isolating true TF-driven accessibility signal.
  #   input   : merged condition BAM, filtered peaks, GC-matched nonpeaks,
  #             genome FASTA, chrom.sizes, splits JSON.
  #   output  : bias.h5 model weights, overall_report.html QC report.
  #   flags   :
  #     -ibam : input BAM file. The merged condition-level BAM provides
  #             depth-pooled signal across all replicates.
  #     -d    : assay type. "ATAC" sets ATAC-seq specific preprocessing.
  #     -g    : genome FASTA. Used to extract DNA sequences for each training
  #             window so the model learns sequence-to-accessibility mappings.
  #     -c    : chrom.sizes file. Used to validate genomic coordinates.
  #     -p    : peaks BED/narrowPeak file. Positive training regions.
  #     -n    : nonpeaks BED file. GC-matched negative training regions.
  #     -fl   : splits JSON. Defines train/val/test chromosome partitioning.
  #     -b    : bias threshold factor. Controls the penalty applied when the
  #             bias model begins learning TF binding motifs rather than
  #             pure Tn5 insertion bias. Wiki default for ATAC: 0.5.
  #             Increase if QC report shows TF motifs being learned.
  #     -o    : output directory for this condition's bias model.
  #             The output directory already namespaces outputs per condition
  #             (models/{condition}/bias/) so no file prefix is needed.
  #             Omitting -fp causes ChromBPNet to use its default filenames
  #             (bias.h5, overall_report.html, etc.) matching the wiki exactly.
  #   assumes : GPU is available and visible via --nv flag.
  #             /fast filesystem is mounted via --bind /fast:/fast.
  # ────────────────────────────────────────────────────────────────────────────
  apptainer exec \
    --nv \
    --bind /fast:/fast \
    "${container_sif}" \
    chrombpnet bias pipeline \
      -ibam "${merged_bam}" \
      -d "${data_type}" \
      -g "${genome_fa}" \
      -c "${chrom_sizes_bam}" \
      -p "${filtered_peaks}" \
      -n "${nonpeaks}" \
      -fl "${splits_json}" \
      -b "${bias_threshold}" \
      -o "${bias_output_dir}" \
    < /dev/null
          
  # < /dev/null : explicitly redirect apptainer's stdin from /dev/null.
  #               Without this, apptainer reads from the while loop's file
  #               descriptor during container initialization, consuming part
  #               of the TSV and causing one extra empty loop iteration with
  #               cond_name="" after the real condition completes.
  #               Rule: always redirect stdin to /dev/null for any tool called
  #               inside a while read loop that does not explicitly need stdin.
  # --nv: passes GPU hardware from the SLURM node into the container.
  #       Without this flag TensorFlow cannot see the GPU and training falls
  #       back to CPU, which is orders of magnitude slower.
  # --bind /fast:/fast: mounts /fast from the host into the container at the
  #       same path, making all input files and output directories accessible.

  # ── Verify bias model was produced ───────────────────────────────────────
  if [[ ! -f "${bias_model}" || ! -s "${bias_model}" ]]; then
    echo "ERROR: bias model not produced for ${cond_name}: ${bias_model}" >&2
    echo "       Check training log above for errors." >&2
    exit 1
  fi
  echo "  OK: bias model written: ${bias_model} ($(du -sh "${bias_model}" | cut -f1))"

  # Verify QC report was produced — its absence indicates a training failure.
  if [[ ! -f "${bias_report}" ]]; then
    echo "  WARN: QC report not found: ${bias_report}" >&2
    echo "        Training may have completed but report generation failed." >&2
  else
    echo "  OK: QC report written: ${bias_report}"
    echo "  !! REMINDER: inspect this report before submitting phase 2."
  fi

  log_progress "  COMPLETE: bias model trained for ${cond_name}."
  echo ""

done < "${conditions_tsv}"

# ── Final verification ────────────────────────────────────────────────────────
echo "── Bias training summary ────────────────────────────────────────────────"

n_expected=$(tail -n +2 "${conditions_tsv}" | wc -l)
# Derived from TSV — not hardcoded.

n_bias_models=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      # tail -n +2 : skip the header line; output condition names only.
      # cut -f1    : extract the first tab-delimited field — condition name.
      # while read -r cond : read one condition name at a time.
      # -r         : raw mode — backslashes treated literally, not as escapes.
      echo "${output_dir}/models/${cond}/bias/models/bias.h5"
      # echo : construct the full expected path for this condition's bias.h5.
    done \
  | xargs -I{} bash -c '[[ -f "{}" && -s "{}" ]] && echo 1 || true' \
  | wc -l
  # xargs -I{} : substitute {} with each path from stdin, one at a time.
  # bash -c    : run a subshell to evaluate the file test.
  # -f "{}"    : true if the path exists and is a regular file.
  # -s "{}"    : true if the file is non-empty (size > 0).
  # && echo 1  : print "1" only if both tests pass — file exists and non-empty.
  # || true    : if file absent or empty, do nothing — do not exit with error.
  # wc -l      : count the "1" lines — one per condition with a valid bias.h5.
  # Scoped to conditions_tsv only — never counts models from other conditions.
)
n_bias_reports=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      # Same pattern as above — iterate only over conditions in conditions_tsv.
      echo "${output_dir}/models/${cond}/bias/evaluation/overall_report.html"
      # echo : construct the full expected path for this condition's QC report.
    done \
  | xargs -I{} bash -c '[[ -f "{}" ]] && echo 1 || true' \
  | wc -l
  # -f "{}"   : true if the report HTML file exists (size not checked —
  #             a zero-byte report is still a signal of partial completion).
  # wc -l     : count conditions that produced a QC report.
)

printf "Expected bias models  : %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_bias_models}" \
  "$( [[ "${n_bias_models}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

printf "Expected QC reports   : %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_bias_reports}" \
  "$( [[ "${n_bias_reports}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

if [[ "${n_bias_models}" -ne "${n_expected}" ]]; then
  echo "ERROR: not all bias models were produced. Check errors above." >&2
  exit 1
fi

echo ""
log_progress "07_bias_training.sh: bias model training complete for all conditions."
