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
# SCRIPT : scripts/03_call_peaks.sh
# PURPOSE: Call peaks on each condition-level merged BAM using MACS2 with
#          parameters appropriate for ATAC-seq data. Produces one narrowPeak
#          file per condition with summit positions in column 10. These peaks
#          define the accessible chromatin regions used for ChromBPNet training.
#
# INPUTS :
#   - Merged BAMs   : ${output_dir}/merged_bams/{condition}.merged.bam
#   - conditions_tsv: ${conditions_tsv}
#
# OUTPUTS:
#   - narrowPeak    : ${output_dir}/peaks/{condition}_peaks.narrowPeak
#   - summits BED   : ${output_dir}/peaks/{condition}_summits.bed
#   - MACS2 log     : ${output_dir}/peaks/{condition}_macs2.log
#
# CALLED BY: run_00_prep.sh (STEP 3)
#
# MACS2 parameters used:
#   -p 0.01        : p-value cutoff (relaxed — wiki recommendation for ChromBPNet)
#   --nomodel      : skip the fragment size estimation model (required for ATAC)
#   --shift -100   : shift reads upstream by 100bp (centers on Tn5 cut site)
#   --extsize 200  : extend each shifted read by 200bp (standard ATAC window)
#   --format BAMPE : paired-end BAM input (uses actual fragment lengths)
#   -B             : write bedGraph (needed for summit calling)
#   --call-summits : call sub-peak summits within each peak (populates col 10)
# ══════════════════════════════════════════════════════════════════════════════

log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

log_progress "03_call_peaks.sh: starting peak calling for all conditions."
echo ""

merged_bam_dir="${output_dir}/merged_bams"
# merged_bam_dir: directory containing the merged BAMs produced by 02_merge_bams.sh.

peaks_dir="${output_dir}/peaks"
# peaks_dir: directory where all MACS2 output files will be written.

# ── Loop over all conditions ──────────────────────────────────────────────────
# We read the conditions TSV and call peaks on each condition's merged BAM.

# IFS: internal field separator.

while IFS=$'\t' read -r cond_name bam_samples group contrast; do
  # IFS=$'\t': split on tabs only so comma-separated sample IDs stay intact.

  [[ "${cond_name}" == "condition_name" ]] && continue
  # Skip the header line.

  log_progress "Processing condition: ${cond_name}."

  merged_bam="${merged_bam_dir}/${cond_name}.merged.bam"
  # merged_bam: the condition-level merged BAM produced by the previous step.

  # Verify the merged BAM exists before attempting peak calling.
  if [[ ! -f "${merged_bam}" || ! -s "${merged_bam}" ]]; then
    echo "ERROR: merged BAM not found or empty for ${cond_name}: ${merged_bam}" >&2
    echo "       Run 02_merge_bams.sh first." >&2
    exit 1
  fi

  narrowpeak_out="${peaks_dir}/${cond_name}_peaks.narrowPeak"
  # narrowpeak_out: expected output narrowPeak file path.
  # MACS2 names this file as: {name}_peaks.narrowPeak where name is set by -n.

  macs2_log="${peaks_dir}/${cond_name}_macs2.log"
  # macs2_log: captures MACS2 stdout + stderr for this condition.

  # ── Skip if already done ──────────────────────────────────────────────────
  if [[ -f "${narrowpeak_out}" && -s "${narrowpeak_out}" ]]; then
    log_progress "  SKIP: narrowPeak already exists: ${narrowpeak_out}"
    echo ""
    continue
  fi

  log_progress "  Calling peaks on: ${merged_bam}."

  # tool contract ──────────────────────────────────────────────────────────────
  #   tool    : MACS2 callpeak
  #   purpose : identify accessible chromatin regions (peaks) from ATAC-seq
  #             fragment pileup in the merged condition BAM. Produces a
  #             narrowPeak file with one row per peak and summit offset in col 10.
  #   input   : ${merged_bam} — coordinate-sorted paired-end ATAC-seq BAM.
  #   output  : ${peaks_dir}/${cond_name}_peaks.narrowPeak — peak calls.
  #             ${peaks_dir}/${cond_name}_summits.bed — sub-peak summits.
  #   flags   :
  #     -t            : treatment BAM file (the merged condition BAM).
  #     -f BAMPE      : input format is paired-end BAM. MACS2 uses actual
  #                     fragment lengths rather than estimating them. Required
  #                     for ATAC-seq data where fragment length varies by
  #                     nucleosome occupancy.
  #     -g            : effective genome size. "hs" = Homo sapiens (~2.7e9).
  #                     Used to estimate background signal level.
  #     -n            : output file prefix. All MACS2 output files for this
  #                     condition will be named with this prefix.
  #     --outdir      : directory where all MACS2 output files are written.
  #     -p 0.01       : p-value significance threshold for peak calling.
  #                     More relaxed than q-value (FDR) cutoff — recommended
  #                     by ChromBPNet wiki to retain sufficient peaks for
  #                     training. The original pipeline used -q 0.01 (stricter).
  #     --nomodel     : skip MACS2 fragment size estimation. Required for
  #                     ATAC-seq because the shift/extsize parameters below
  #                     define the signal model explicitly.
  #     --shift -100  : shift each read 100bp upstream (toward the 5' end).
  #                     This re-centers reads on the Tn5 cut site, which is
  #                     offset from the read start by ~9bp for forward strand
  #                     and ~9bp for reverse strand. Combined with extsize 200,
  #                     this creates a 200bp window centered on the cut site.
  #     --extsize 200 : extend each shifted read by 200bp. Together with
  #                     --shift -100 this produces a 200bp signal window
  #                     centered on each Tn5 insertion site — the standard
  #                     ATAC-seq signal representation.
  #     --call-summits: identify the highest-signal sub-peak within each peak
  #                     and record its position as the summit. The summit
  #                     offset from peak start is written to column 10 of the
  #                     narrowPeak file. ChromBPNet uses this offset to center
  #                     its training windows on the true accessibility summit.
  #     --keep-dup all: retain all fragments including apparent duplicates.
  #                     The input BAMs are already deduplicated by Picard —
  #                     remaining duplicates are real fragments, not PCR artefacts.
  #   assumes : merged BAM is paired-end, coordinate-sorted, and deduplicated.
  # ────────────────────────────────────────────────────────────────────────────
  "${macs2_bin}" callpeak \
    -t "${merged_bam}" \
    -f BAMPE \
    -g "${macs2_genome}" \
    -n "${cond_name}" \
    --outdir "${peaks_dir}" \
    -p 0.01 \
    --nomodel \
    --shift -100 \
    --extsize 200 \
    --call-summits \
    --keep-dup all \
    2>&1 | tee "${macs2_log}"
  # 2>&1 : merge stderr into stdout so both are captured by tee.
  # tee "${macs2_log}": write MACS2 output to the log file while printing
  # it to stdout so it also appears in the SLURM job log.

  # ── Verify output files ───────────────────────────────────────────────────
  if [[ ! -f "${narrowpeak_out}" || ! -s "${narrowpeak_out}" ]]; then
    echo "ERROR: narrowPeak not produced or is empty: ${narrowpeak_out}" >&2
    exit 1
  fi

  n_peaks=$(wc -l < "${narrowpeak_out}")
  # wc -l: count the number of lines (one per peak) in the narrowPeak file.
  # The < redirect suppresses the filename from wc output.

  echo "  OK: narrowPeak written: ${narrowpeak_out}"
  printf "  Peak count: %d\n" "${n_peaks}"

  # Sanity check: warn if peak count is suspiciously low.
  # Per-sample counts in this dataset range 35k-128k; merged condition BAMs
  # with -p 0.01 should produce at least this many peaks.
  if [[ "${n_peaks}" -lt 10000 ]]; then
    echo "  WARN: peak count is very low (${n_peaks} < 10000). Check MACS2 log: ${macs2_log}" >&2
    echo "        This may indicate a problem with the merged BAM or MACS2 parameters."
  fi

  log_progress "  COMPLETE: ${cond_name} — ${n_peaks} peaks called."
  echo ""

done < "${conditions_tsv}"

# ── Final verification ────────────────────────────────────────────────────────
echo "── Peak calling summary ─────────────────────────────────────────────────"

n_expected=$(tail -n +2 "${conditions_tsv}" | wc -l)
# Derive expected count from TSV — not hardcoded.

n_peaks_files=$(ls "${peaks_dir}"/*_peaks.narrowPeak 2>/dev/null | wc -l)

printf "Expected narrowPeak files : %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_peaks_files}" \
  "$( [[ "${n_peaks_files}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

if [[ "${n_peaks_files}" -ne "${n_expected}" ]]; then
  echo "ERROR: not all narrowPeak files were produced. Check errors above." >&2
  exit 1
fi

echo ""
echo "Peak counts per condition:"
for f in "${peaks_dir}"/*_peaks.narrowPeak; do
  cond=$(basename "${f}" _peaks.narrowPeak)
  # basename: strip directory and suffix to get just the condition name.
  n=$(wc -l < "${f}")
  printf "  %-30s : %d peaks\n" "${cond}" "${n}"
done

echo ""
log_progress "03_call_peaks.sh: peak calling complete for all conditions."
