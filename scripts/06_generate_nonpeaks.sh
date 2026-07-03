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
# SCRIPT : scripts/06_generate_nonpeaks.sh
# PURPOSE: Generate GC-matched nonpeak (negative) regions for each condition.
#          Nonpeaks are genomic regions with low ATAC-seq signal used as
#          negative training examples alongside the peaks (positives).
#          GC matching is critical: if nonpeaks have a different GC content
#          distribution than peaks, the bias model will learn GC content as
#          a proxy for accessibility rather than true Tn5 insertion preference.
#
#          Primary method: chrombpnet prep nonpeaks (wiki-recommended).
#            Samples candidate windows genome-wide and selects those that
#            GC-match the peak distribution. A timeout of ${nonpeak_timeout}
#            seconds is applied — the wiki warns this command can hang on
#            some datasets.
#
#          Fallback method: bedtools makewindows + random sampling.
#            Used only if the primary method does not produce output within
#            the timeout. Does NOT perform GC matching — introduces potential
#            GC bias. Documented as a limitation when used.
#
# INPUTS :
#   - Filtered peaks  : ${output_dir}/peaks/{condition}_peaks_filtered.narrowPeak
#   - Genome FASTA    : ${genome_fa}
#   - chrom_sizes     : ${chrom_sizes}
#   - Splits JSON     : ${output_dir}/splits/fold_0.json
#   - Blacklist BED   : ${blacklist}
#   - conditions_tsv  : ${conditions_tsv}
#
# OUTPUTS:
#   - Nonpeaks BED    : ${output_dir}/nonpeaks/{condition}_negatives.bed
#   - Method log      : ${output_dir}/nonpeaks/{condition}_method.txt
#                       records whether primary or fallback method was used.
#
# CALLED BY: run_00_prep.sh (STEP 6)
# ══════════════════════════════════════════════════════════════════════════════

log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

log_progress "06_generate_nonpeaks.sh: starting nonpeak generation for all conditions."
echo ""

nonpeaks_dir="${output_dir}/nonpeaks"
# nonpeaks_dir: directory where all nonpeak BED files will be written.

peaks_dir="${output_dir}/peaks"
# peaks_dir: directory containing filtered narrowPeak files from step 04.

splits_json="${output_dir}/splits/fold_0.json"
# splits_json: the shared chromosome splits file produced by step 05.
# chrombpnet prep nonpeaks uses this to restrict nonpeak sampling to
# train chromosomes only — test and validation chromosomes are excluded.

# Verify splits JSON exists before starting the loop.
if [[ ! -f "${splits_json}" || ! -s "${splits_json}" ]]; then
  echo "ERROR: splits JSON not found or empty: ${splits_json}" >&2
  echo "       Run 05_generate_splits.sh first." >&2
  exit 1
fi

# ── Helper: fallback nonpeak generation using bedtools ────────────────────────
# This function is called only if chrombpnet prep nonpeaks times out.
# It generates random genome-wide windows, removes those overlapping peaks
# or blacklist regions, and samples neg_to_pos_ratio × n_peaks windows.
# LIMITATION: no GC matching — potential GC bias introduced.

generate_nonpeaks_fallback() {
  # function contract ──────────────────────────────────────────────────────────
  #   name    : generate_nonpeaks_fallback
  #   purpose : generate nonpeak regions by random genome-wide window sampling
  #             when chrombpnet prep nonpeaks times out. No GC matching applied.
  #   param 1 : filtered_peaks — path to filtered narrowPeak file.
  #   param 2 : output_bed — path to write the nonpeak BED file.
  #   param 3 : cond_name — condition name for logging.
  #   returns : 0 on success. Exits with 1 on failure.
  #   assumes : bedtools_bin, chrom_sizes, blacklist, neg_to_pos_ratio exported.
  #   statistical : no GC matching — random sampling only. Documents as limitation.
  #   correction  : not applicable.
  # ────────────────────────────────────────────────────────────────────────────

  local filtered_peaks="${1}"
  local output_bed="${2}"
  local cond_name="${3}"

  local n_peaks
  n_peaks=$(wc -l < "${filtered_peaks}")
  # n_peaks: number of peaks — used to compute how many nonpeaks to sample.

  local n_nonpeaks=$(( n_peaks * neg_to_pos_ratio ))
  # n_nonpeaks: target number of nonpeak windows = peaks × neg_to_pos_ratio.
  # We sample more than needed (10×) then subsample to the target count.

  local n_sample=$(( n_nonpeaks * 10 ))
  # n_sample: oversample 10× to ensure enough windows survive peak/blacklist
  # removal. After filtering we randomly draw n_nonpeaks from survivors.

  local windows_tmp="${nonpeaks_dir}/${cond_name}_windows.tmp"
  local filtered_tmp="${nonpeaks_dir}/${cond_name}_windows_filtered.tmp"

  echo "  FALLBACK: generating ${n_nonpeaks} nonpeaks by random sampling (no GC matching)."
  echo "  WARNING: GC bias may be introduced. Document this as a limitation."

  # tool contract ──────────────────────────────────────────────────────────────
  #   tool    : bedtools makewindows
  #   purpose : tile the genome into fixed-size windows for random sampling.
  #   input   : ${chrom_sizes} — chromosome names and lengths.
  #   output  : ${windows_tmp} — genome-wide tiled windows.
  #   flags   :
  #     -g : genome file (chrom.sizes).
  #     -w : window size in bp. We use 2114 to match ChromBPNet input length.
  #     -s : step size between windows. We use 1000bp stride (wiki default).
  # ────────────────────────────────────────────────────────────────────────────
  "${bedtools_bin}" makewindows \
    -g "${chrom_sizes}" \
    -w 2114 \
    -s 1000 \
    > "${windows_tmp}"

  # tool contract ──────────────────────────────────────────────────────────────
  #   tool    : bedtools intersect
  #   purpose : remove windows overlapping peaks or blacklist regions.
  #   flags   :
  #     -v  : invert — keep windows with NO overlap.
  #     -a  : windows to filter.
  #     -b  : regions to exclude (peaks and blacklist combined).
  # ────────────────────────────────────────────────────────────────────────────
  "${bedtools_bin}" intersect \
    -v \
    -a "${windows_tmp}" \
    -b "${filtered_peaks}" "${blacklist}" \
    > "${filtered_tmp}"

  # Randomly sample n_nonpeaks windows from the filtered set.
  # shuf: randomly shuffle lines. -n: keep only this many lines.
  shuf -n "${n_nonpeaks}" "${filtered_tmp}" \
    | sort -k1,1 -k2,2n \
    > "${output_bed}"
  # sort -k1,1 -k2,2n: sort by chromosome then by start position numerically.
  # This restores genomic coordinate order after random shuffling.

  # Clean up temporary files.
  rm -f "${windows_tmp}" "${filtered_tmp}"

  local n_out
  n_out=$(wc -l < "${output_bed}")
  echo "  Fallback nonpeaks generated: ${n_out} windows written to ${output_bed}"
}

# ── Loop over all conditions ──────────────────────────────────────────────────

# IFS: Internal field separator.

while IFS=$'\t' read -r cond_name bam_samples group contrast; do
  # IFS=$'\t': split on tabs only.

  [[ "${cond_name}" == "condition_name" ]] && continue
  # Skip the header line.

  log_progress "Processing condition: ${cond_name}."

  filtered_peaks="${peaks_dir}/${cond_name}_peaks_filtered.narrowPeak"
  # filtered_peaks: the blacklist- and chromosome-filtered peak file from step 04.

  nonpeaks_out="${nonpeaks_dir}/${cond_name}_negatives.bed"
  # nonpeaks_out: expected output path for the nonpeak BED file.
  # chrombpnet prep nonpeaks appends _negatives.bed to the -o prefix.

  method_log="${nonpeaks_dir}/${cond_name}_method.txt"
  # method_log: records whether the primary or fallback method was used.
  # Inspecting this file after the run confirms GC matching was applied.

  # Verify filtered peaks exist.
  if [[ ! -f "${filtered_peaks}" || ! -s "${filtered_peaks}" ]]; then
    echo "ERROR: filtered peaks not found or empty for ${cond_name}: ${filtered_peaks}" >&2
    echo "       Run 04_filter_peaks.sh first." >&2
    exit 1
  fi

  n_peaks=$(wc -l < "${filtered_peaks}")
  n_expected_nonpeaks=$(( n_peaks * neg_to_pos_ratio ))
  echo "  Peaks: ${n_peaks} | Expected nonpeaks (${neg_to_pos_ratio}×): ${n_expected_nonpeaks}"

  # ── Skip if already done ────────────────────────────────────────────────────
  if [[ -f "${nonpeaks_out}" && -s "${nonpeaks_out}" ]]; then
    n_existing=$(wc -l < "${nonpeaks_out}")
    log_progress "  SKIP: nonpeaks already exist: ${nonpeaks_out} (${n_existing} regions)"
    echo ""
    continue
  fi

  # ── Primary method: chrombpnet prep nonpeaks ──────────────────────────────
  log_progress "  PRIMARY: running chrombpnet prep nonpeaks (timeout: ${nonpeak_timeout}s)."

  # chrombpnet prep nonpeaks writes output to: ${nonpeaks_prefix}_negatives.bed
  # We pass the condition name as the prefix so the output file is named
  # ${cond_name}_negatives.bed inside nonpeaks_dir.
  nonpeaks_prefix="${nonpeaks_dir}/${cond_name}"

  primary_success=false

  # Remove auxiliary directory if it exists from a previous failed attempt.
  # chrombpnet prep nonpeaks creates this with exist_ok=False and crashes
  # immediately if it already exists from a prior interrupted run.
  rm -rf "${nonpeaks_prefix}_auxiliary/"
  # primary_success: flag to track whether the primary method completed in time.

  # tool contract ────────────────────────────────────────────────────────────
  #   tool    : chrombpnet prep nonpeaks (inside apptainer container)
  #   purpose : generate GC-matched nonpeak regions for training.
  #             Samples candidate windows genome-wide, computes GC content,
  #             and selects windows whose GC distribution matches the peaks.
  #             GC matching prevents the bias model from learning GC content
  #             as a proxy for Tn5 insertion preference.
  #   input   : ${filtered_peaks} — filtered peaks (positives).
  #             ${genome_fa} — genome FASTA for GC content computation.
  #             ${chrom_sizes} — chromosome sizes.
  #             ${splits_json} — splits JSON to restrict to train chromosomes.
  #             ${blacklist} — blacklist regions to exclude from nonpeaks.
  #   output  : ${nonpeaks_prefix}_negatives.bed — GC-matched nonpeak BED.
  #   flags   :
  #     -g   : genome FASTA file.
  #     -p   : peaks BED file (positives to match GC against).
  #     -c   : chrom.sizes file.
  #     -fl  : splits JSON — restricts nonpeak sampling to train chromosomes.
  #     -br  : blacklist regions to exclude.
  #     -npr : neg-to-pos ratio. Default 2 = 2× as many nonpeaks as peaks.
  #     -o   : output prefix. Tool appends _negatives.bed automatically.
  #   assumes : genome FASTA is indexed (.fai present at same path).
  #   notes   : if command does not produce output within ${nonpeak_timeout}s,
  #             the process is killed and the fallback method is used instead.
  # ──────────────────────────────────────────────────────────────────────────
  timeout "${nonpeak_timeout}" \
    apptainer exec \
      --bind /fast:/fast \
      "${container_sif}" \
      chrombpnet prep nonpeaks \
        -g "${genome_fa}" \
        -p "${filtered_peaks}" \
        -c "${chrom_sizes}" \
        -fl "${splits_json}" \
        -br "${blacklist}" \
        -npr "${neg_to_pos_ratio}" \
        -st  "${nonpeak_stride}"  \
        -o "${nonpeaks_prefix}" \
    && primary_success=true \
    || primary_success=false
  # timeout: kills the command if it runs longer than ${nonpeak_timeout} seconds.
  # && primary_success=true : set flag if command exits with code 0.
  # || primary_success=false: set flag if command exits with non-zero or is killed.
  # Note: set -e is deliberately not triggered here because we handle the
  # failure explicitly by switching to the fallback method.

  if [[ "${primary_success}" == "true" && -f "${nonpeaks_out}" && -s "${nonpeaks_out}" ]]; then
    # Primary method succeeded and produced a non-empty output file.
    echo "primary_method_GC_matched" > "${method_log}"
    n_nonpeaks_out=$(wc -l < "${nonpeaks_out}")
    log_progress "  PRIMARY SUCCESS: ${n_nonpeaks_out} GC-matched nonpeaks written."
    echo "  Method: GC-matched (chrombpnet prep nonpeaks)"
  else
    # Primary method timed out or failed — switch to fallback.
    log_progress "  PRIMARY TIMED OUT or FAILED after ${nonpeak_timeout}s — switching to fallback."
    echo "  WARNING: fallback method does not perform GC matching."
    echo "  LIMITATION: nonpeaks for ${cond_name} are randomly sampled, not GC-matched."
    echo "              Document this when reporting results for this condition."

    generate_nonpeaks_fallback \
      "${filtered_peaks}" \
      "${nonpeaks_out}" \
      "${cond_name}"

    echo "fallback_method_NO_GC_matching" > "${method_log}"
  fi

  # ── Verify output ────────────────────────────────────────────────────────
  if [[ ! -f "${nonpeaks_out}" || ! -s "${nonpeaks_out}" ]]; then
    echo "ERROR: nonpeak file not produced for ${cond_name}: ${nonpeaks_out}" >&2
    exit 1
  fi

  n_nonpeaks_final=$(wc -l < "${nonpeaks_out}")
  method_used=$(cat "${method_log}")

  printf "  Expected nonpeaks : %d | Observed: %d | %s\n" \
    "${n_expected_nonpeaks}" "${n_nonpeaks_final}" \
    "$( [[ "${n_nonpeaks_final}" -ge "${n_expected_nonpeaks}" ]] \
        && echo "OK" || echo "FEWER THAN EXPECTED — review" )"
  # Note: we use -ge (greater than or equal) not -eq because the primary method
  # may produce slightly more than exactly n × peaks due to GC bin rounding.
  # Fewer than expected warrants review but is not necessarily a hard failure.

  echo "  Method used: ${method_used}"
  echo "  Nonpeaks written: ${nonpeaks_out}"

  log_progress "  COMPLETE: ${cond_name} nonpeaks ready."
  echo ""

done < "${conditions_tsv}"

# ── Final verification ────────────────────────────────────────────────────────
echo "── Nonpeak generation summary ───────────────────────────────────────────"

n_expected=$(tail -n +2 "${conditions_tsv}" | wc -l)
# Derived from TSV — not hardcoded.

n_nonpeak_files=$(ls "${nonpeaks_dir}"/*_negatives.bed 2>/dev/null | wc -l)

printf "Expected nonpeak files : %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_nonpeak_files}" \
  "$( [[ "${n_nonpeak_files}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

if [[ "${n_nonpeak_files}" -ne "${n_expected}" ]]; then
  echo "ERROR: not all nonpeak files were produced. Check errors above." >&2
  exit 1
fi

echo ""
echo "Nonpeak counts and methods per condition:"
for f in "${nonpeaks_dir}"/*_negatives.bed; do
  cond=$(basename "${f}" _negatives.bed)
  n=$(wc -l < "${f}")
  method_file="${nonpeaks_dir}/${cond}_method.txt"
  method=$( [[ -f "${method_file}" ]] && cat "${method_file}" || echo "unknown" )
  printf "  %-30s : %d regions | %s\n" "${cond}" "${n}" "${method}"
done

# Warn if any condition used the fallback method — this must be documented.
if grep -l "fallback" "${nonpeaks_dir}"/*_method.txt &>/dev/null; then
  echo ""
  echo "  !! WARNING: one or more conditions used the fallback nonpeak method."
  echo "     These conditions have no GC matching — document as a limitation."
  echo "     Conditions using fallback:"
  grep -l "fallback" "${nonpeaks_dir}"/*_method.txt \
    | xargs -I{} basename {} _method.txt \
    | sed 's/^/     - /'
fi

echo ""
log_progress "06_generate_nonpeaks.sh: nonpeak generation complete for all conditions."
