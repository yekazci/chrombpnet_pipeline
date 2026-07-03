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
# SCRIPT : scripts/04_filter_peaks.sh
# PURPOSE: Filter raw MACS2 narrowPeak files to remove two classes of
#          problematic regions before ChromBPNet training:
#
#          1. Blacklist regions: genomic regions with known high signal
#             artifacts in ATAC-seq regardless of biological state (e.g.
#             centromeres, telomeres, satellite repeats). Peaks in these
#             regions would train the model on sequencing artifacts rather
#             than true TF-driven accessibility.
#
#          2. Non-standard chromosomes: unplaced contigs, alternate loci,
#             and EBV sequence (chrEBV) present in the GRCh38 no-alt set
#             but absent from most annotation resources. Retaining these
#             would cause downstream tools to fail or produce mismatched
#             coordinates.
#
#          Only standard chromosomes are retained: chr1-chr22, chrX, chrY.
#          chrM is excluded — mitochondrial chromatin has a different
#          accessibility profile and is not relevant to this analysis.
#
# INPUTS :
#   - Raw narrowPeak  : ${output_dir}/peaks/{condition}_peaks.narrowPeak
#   - Blacklist BED   : ${blacklist}
#   - conditions_tsv  : ${conditions_tsv}
#
# OUTPUTS:
#   - Filtered narrowPeak : ${output_dir}/peaks/{condition}_peaks_filtered.narrowPeak
#
# CALLED BY: run_00_prep.sh (STEP 4)
# ══════════════════════════════════════════════════════════════════════════════

log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

log_progress "04_filter_peaks.sh: starting peak filtering for all conditions."
echo ""

peaks_dir="${output_dir}/peaks"
# peaks_dir: directory containing raw MACS2 narrowPeak files from step 03.

# We define the set of standard chromosomes to retain as a regex pattern.
# This pattern matches exactly chr1 through chr22, chrX, and chrY.
# chrM is intentionally excluded — mitochondrial peaks are not used.
standard_chroms_pattern="^(chr[1-9]$|chr1[0-9]$|chr2[0-2]$|chrX$|chrY$)"
# ^        : anchored to the start of the chromosome name field.
# chr[1-9]$: matches chr1 through chr9 (single digit).
# chr1[0-9]$: matches chr10 through chr19.
# chr2[0-2]$: matches chr20, chr21, chr22.
# chrX$, chrY$: matches sex chromosomes.
# The $ anchor ensures e.g. "chr1" does not also match "chr10" or "chr11".

# ── Loop over all conditions ──────────────────────────────────────────────────

# IFS: Internal Field Separator.

while IFS=$'\t' read -r cond_name bam_samples group contrast; do
  # IFS=$'\t': split on tabs only.

  [[ "${cond_name}" == "condition_name" ]] && continue
  # Skip the header line.

  log_progress "Processing condition: ${cond_name}."

  raw_peaks="${peaks_dir}/${cond_name}_peaks.narrowPeak"
  # raw_peaks: the unfiltered narrowPeak file produced by MACS2 in step 03.

  filtered_peaks="${peaks_dir}/${cond_name}_peaks_filtered.narrowPeak"
  # filtered_peaks: output path for the blacklist-filtered, chr-filtered peaks.

  # Verify the raw narrowPeak exists before attempting to filter.
  if [[ ! -f "${raw_peaks}" || ! -s "${raw_peaks}" ]]; then
    echo "ERROR: raw narrowPeak not found or empty for ${cond_name}: ${raw_peaks}" >&2
    echo "       Run 03_call_peaks.sh first." >&2
    exit 1
  fi

  n_raw=$(wc -l < "${raw_peaks}")
  echo "  Raw peaks before filtering: ${n_raw}"

  # ── Skip if already done ──────────────────────────────────────────────────
  if [[ -f "${filtered_peaks}" && -s "${filtered_peaks}" ]]; then
    log_progress "  SKIP: filtered peaks already exist: ${filtered_peaks}"
    echo ""
    continue
  fi

  # ── Step A: Remove blacklist-overlapping peaks ────────────────────────────
  # We follow the wiki specification exactly: extend the blacklist by 1057 bp
  # on both sides with bedtools slop, then remove any peak overlapping the
  # extended blacklist with bedtools intersect -v.
  # The 1057 bp extension is the value used in the ENCODE ATAC-seq protocol
  # and explicitly specified in the ChromBPNet wiki Preprocessing page.
  # This removes peaks that are close to — but not directly overlapping —
  # known artifact regions, where signal contamination is still likely.

  blacklist_slop_tmp="${peaks_dir}/${cond_name}_blacklist_slop.tmp"
  # blacklist_slop_tmp: blacklist regions extended by 1057 bp on both sides.
  # Temporary file — deleted after blacklist filtering completes.

  blacklist_filtered_tmp="${peaks_dir}/${cond_name}_peaks_noblacklist.tmp"
  # blacklist_filtered_tmp: peaks surviving blacklist filter.
  # Temporary file — deleted after chromosome filtering below.

  # tool contract ──────────────────────────────────────────────────────────────
  #   tool    : bedtools slop
  #   purpose : extend each blacklist region by 1057 bp on both sides.
  #             This is the ENCODE ATAC-seq protocol specification cited in
  #             the ChromBPNet wiki Preprocessing page. Peaks within 1057 bp
  #             of a blacklist region may still be contaminated by artifact
  #             signal and must be excluded before ChromBPNet training.
  #   input   : -i ${blacklist} — the raw blacklist BED file.
  #             -g ${chrom_sizes} — chromosome sizes used to clamp extended
  #             coordinates to valid chromosome boundaries (prevents coordinates
  #             from exceeding chromosome length after extension).
  #   output  : ${blacklist_slop_tmp} — extended blacklist BED file.
  #   flags   :
  #     -b 1057 : extend each feature by 1057 bp on both sides (symmetrical).
  #               This is the exact value from the wiki specification.
  #   assumes : blacklist and chrom_sizes use chr-prefixed chromosome names.
  # ────────────────────────────────────────────────────────────────────────────
  "${bedtools_bin}" slop \
    -i "${blacklist}" \
    -g "${chrom_sizes}" \
    -b 1057 \
    > "${blacklist_slop_tmp}"
  # -i: input blacklist BED file.
  # -g: chromosome sizes file — required to clamp extended regions to valid
  #     chromosome boundaries so downstream tools do not reject out-of-bounds
  #     coordinates.
  # -b 1057: extend by 1057 bp on both sides symmetrically.

  if [[ ! -f "${blacklist_slop_tmp}" || ! -s "${blacklist_slop_tmp}" ]]; then
    echo "ERROR: bedtools slop produced no output for ${cond_name}." >&2
    exit 1
  fi

  # tool contract ──────────────────────────────────────────────────────────────
  #   tool    : bedtools intersect
  #   purpose : remove peaks overlapping the extended blacklist regions.
  #             Blacklist regions (expanded by 1057 bp) capture both direct
  #             artifact regions and their immediate flanking sequence where
  #             signal contamination is still likely.
  #   input   : -a ${raw_peaks} — the peaks to filter (query).
  #             -b ${blacklist_slop_tmp} — the extended blacklist (reference).
  #   output  : ${blacklist_filtered_tmp} — peaks not overlapping extended blacklist.
  #   flags   :
  #     -v : invert match — output only -a entries with NO overlap in -b.
  #          Without -v, bedtools would output the overlapping peaks instead.
  #   assumes : both files use the same chromosome naming convention (chr-prefixed).
  # ────────────────────────────────────────────────────────────────────────────
  "${bedtools_bin}" intersect \
    -v \
    -a "${raw_peaks}" \
    -b "${blacklist_slop_tmp}" \
    > "${blacklist_filtered_tmp}"
  # -v: keep only peaks that do NOT overlap the extended blacklist.
  # -a: the raw peaks are the query set being filtered.
  # -b: the extended blacklist is the reference set to filter against.

  # Remove the extended blacklist temporary file — no longer needed.
  rm -f "${blacklist_slop_tmp}"
  # rm -f: remove file; -f suppresses error if file does not exist.

  if [[ ! -f "${blacklist_filtered_tmp}" ]]; then
    echo "ERROR: blacklist filtering produced no output for ${cond_name}." >&2
    exit 1
  fi

  n_after_blacklist=$(wc -l < "${blacklist_filtered_tmp}")
  n_blacklist_removed=$(( n_raw - n_after_blacklist ))
  echo "  Peaks removed by blacklist+1057bp filter: ${n_blacklist_removed}"
  echo "  Peaks remaining after blacklist filter: ${n_after_blacklist}"

  # ── Step B: Retain only standard chromosomes ─────────────────────────────
  # We use awk to keep only rows whose chromosome name (column 1) matches
  # the standard chromosome pattern defined above. This removes unplaced
  # contigs, alternate loci, patches, and chrEBV.

  awk -v pattern="${standard_chroms_pattern}" \
    '$1 ~ pattern { print }' \
    "${blacklist_filtered_tmp}" \
    > "${filtered_peaks}"
  # awk -v pattern=...: pass the shell variable as an awk variable.
  # $1 ~ pattern: test if column 1 (chromosome name) matches the regex.
  # { print }: print the entire line if the test passes.
  # > "${filtered_peaks}": write passing lines to the final filtered output.

  # Remove the intermediate blacklist-filtered temporary file.
  rm -f "${blacklist_filtered_tmp}"
  # rm -f: remove file; -f suppresses error if file does not exist.

  if [[ ! -f "${filtered_peaks}" ]]; then
    echo "ERROR: chromosome filtering produced no output for ${cond_name}." >&2
    exit 1
  fi

  # Handle the edge case where all peaks were filtered out.
  if [[ ! -s "${filtered_peaks}" ]]; then
    echo "ERROR: filtered peaks file is empty for ${cond_name}: ${filtered_peaks}" >&2
    echo "       All peaks were removed by blacklist or chromosome filters." >&2
    echo "       Check that chromosome names in peaks match the blacklist (chr-prefixed)." >&2
    exit 1
  fi

  n_filtered=$(wc -l < "${filtered_peaks}")
  n_chr_removed=$(( n_after_blacklist - n_filtered ))
  echo "  Peaks removed by chromosome filter: ${n_chr_removed}"
  echo "  Final filtered peak count: ${n_filtered}"

  # Compute and report the retention rate for a quick sanity check.
  pct_retained=$(awk "BEGIN { printf \"%.1f\", ${n_filtered} / ${n_raw} * 100 }")
  # awk BEGIN: run before reading any input — used here purely for arithmetic.
  # printf "%.1f": format the result as a float with one decimal place.
  echo "  Retention rate: ${pct_retained}% of raw peaks retained."

  # Warn if retention is very low — may indicate a chromosome naming mismatch.
  if (( $(echo "${pct_retained} < 50" | awk '{print ($1 < 50)}') )); then
    echo "  WARN: less than 50% of peaks retained. Check chromosome naming in peaks vs blacklist."
  fi

  log_progress "  COMPLETE: ${cond_name} — ${n_filtered} peaks after filtering."
  echo ""

done < "${conditions_tsv}"

# ── Final verification ────────────────────────────────────────────────────────
echo "── Peak filtering summary ───────────────────────────────────────────────"

n_expected=$(tail -n +2 "${conditions_tsv}" | wc -l)
# Derived from TSV — not hardcoded.

n_filtered_files=$(ls "${peaks_dir}"/*_peaks_filtered.narrowPeak 2>/dev/null | wc -l)

printf "Expected filtered peak files : %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_filtered_files}" \
  "$( [[ "${n_filtered_files}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

if [[ "${n_filtered_files}" -ne "${n_expected}" ]]; then
  echo "ERROR: not all filtered peak files were produced. Check errors above." >&2
  exit 1
fi

echo ""
echo "Filtered peak counts per condition:"
for f in "${peaks_dir}"/*_peaks_filtered.narrowPeak; do
  cond=$(basename "${f}" _peaks_filtered.narrowPeak)
  n=$(wc -l < "${f}")
  printf "  %-30s : %d peaks\n" "${cond}" "${n}"
done

echo ""
log_progress "04_filter_peaks.sh: peak filtering complete for all conditions."
