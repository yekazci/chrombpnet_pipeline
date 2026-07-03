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
# SCRIPT : scripts/02_merge_bams.sh
# PURPOSE: For each condition defined in conditions_tsv, merge all per-sample BAM files into
#          a single condition-level BAM, sort it by coordinate, and index it.
#          The merged BAM is the input to MACS2 peak calling and ChromBPNet
#          training. Merging pools sequencing depth across replicates so the
#          model trains on a richer signal than any single sample provides.
#
# INPUTS :
#   - Per-sample BAMs  : ${bam_dir}/D{XX}.final_s.bam (already sorted + indexed)
#   - conditions_tsv   : ${conditions_tsv} — defines which samples belong to
#                        each condition
#
# OUTPUTS:
#   - Merged BAM       : ${output_dir}/merged_bams/{condition}.merged.bam
#   - BAM index        : ${output_dir}/merged_bams/{condition}.merged.bam.bai
#   - Sort stats       : ${output_dir}/merged_bams/{condition}.flagstat.txt
#
# CALLED BY: run_00_prep.sh (STEP 2)
# ══════════════════════════════════════════════════════════════════════════════

log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

log_progress "02_merge_bams.sh: starting BAM merging for all conditions."
echo ""

# We define the output directory for merged BAMs as a local variable for
# clarity. It is a subdirectory of the main output_dir exported by edit_this.sh.
merged_bam_dir="${output_dir}/merged_bams"

# ── Loop over all conditions ──────────────────────────────────────────────────
# We read the conditions TSV line by line, skipping the header, and for each
# condition we merge all its per-sample BAMs into one condition-level BAM.

while IFS=$'\t' read -r cond_name bam_samples group contrast; do
  # IFS=$'\t': split each line on tab characters only so sample IDs with
  # commas are not split — the comma-separated sample list stays intact.
  # read -r: do not interpret backslashes as escape characters.

  [[ "${cond_name}" == "condition_name" ]] && continue
  # Skip the header line — identified by the literal string "condition_name".

  log_progress "Processing condition: ${cond_name} (group: ${group}, contrast: ${contrast})."

  # ── Build the list of input BAM paths for this condition ──────────────────
  # We split the comma-separated sample ID string into an array and construct
  # the full BAM path for each sample.

  IFS=',' read -ra sample_ids <<< "${bam_samples}"
  # IFS=',': split on commas to separate individual sample IDs.
  # read -ra sample_ids: populate array sample_ids with one element per sample.

  bam_paths=()
  # bam_paths: empty array that will hold the full path to each sample's BAM.

  for sample_id in "${sample_ids[@]}"; do
    sample_id="${sample_id// /}"
    # ${var// /}: strip any accidental whitespace around the sample ID.

    bam_path="${bam_dir}/${sample_id}.final_s.bam"
    # Construct the full path to this sample's BAM using the shared bam_dir.

    if [[ ! -f "${bam_path}" ]]; then
      # Defensive check — preflight should have caught this, but we re-verify
      # here because a missing BAM at merge time would cause a cryptic error.
      echo "ERROR: BAM not found for sample ${sample_id}: ${bam_path}" >&2
      exit 1
    fi

    bam_paths+=("${bam_path}")
    # Append this BAM path to the array.
    echo "  Input BAM: ${bam_path}"
  done

  n_bams="${#bam_paths[@]}"
  # ${#array[@]}: number of elements in the array — i.e. number of input BAMs.
  echo "  Total input BAMs for ${cond_name}: ${n_bams}"

  # ── Define output paths for this condition ────────────────────────────────
  merged_bam="${merged_bam_dir}/${cond_name}.merged.bam"
  # merged_bam: final output path for the coordinate-sorted merged BAM.

  flagstat_out="${merged_bam_dir}/${cond_name}.flagstat.txt"
  # flagstat_out: alignment statistics file for this merged BAM.
  # Useful for verifying the merge produced a reasonable read count.

  # ── Skip if already done ──────────────────────────────────────────────────
  if [[ -f "${merged_bam}" && -s "${merged_bam}" && -f "${merged_bam}.bai" ]]; then
    # -f: file exists; -s: file exists and is non-empty.
    # We check both the BAM and its index to confirm a complete prior run.
    log_progress "  SKIP: merged BAM already exists and is indexed: ${merged_bam}"
    echo ""
    continue
    # continue: jump to the next condition without re-merging.
  fi

  # ── Merge all sample BAMs for this condition ──────────────────────────────
  # We use samtools merge to combine all per-sample BAMs into one file.
  # samtools merge handles coordinate-sorted input BAMs correctly by
  # performing a merge sort across all input files simultaneously.

  log_progress "  Merging ${n_bams} BAMs for ${cond_name}."

  if [[ "${n_bams}" -eq 1 ]]; then
    # If there is only one sample in this condition, merge is unnecessary.
    # We copy the single BAM directly to the output path instead.
    # This avoids a redundant merge operation that would produce an identical file.
    echo "  Single-sample condition — copying BAM directly (no merge needed)."
    cp "${bam_paths[0]}" "${merged_bam}"
    # cp: copy the single input BAM to the merged output path.
  else
    # tool contract ────────────────────────────────────────────────────────────
    #   tool    : samtools merge
    #   purpose : merge multiple coordinate-sorted BAM files into one BAM.
    #             The output is also coordinate-sorted (merge sort of inputs).
    #   input   : all per-sample BAMs for this condition (${bam_paths[@]}).
    #   output  : ${merged_bam} — single merged BAM, coordinate-sorted.
    #   flags   :
    #     -f        : force overwrite of output if it already exists.
    #     -@        : number of additional threads for compression/decompression.
    #     --write-index : write a .bai index alongside the output BAM.
    #   assumes : all input BAMs are coordinate-sorted and indexed (.bai present).
    # ──────────────────────────────────────────────────────────────────────────
    "${samtools_bin}" merge \
      -f \
      -@ "${prep_cpus}" \
      --write-index \
      "${merged_bam}" \
      "${bam_paths[@]}"
    # "${bam_paths[@]}": expands to all BAM paths as separate arguments.
    # samtools merge accepts multiple input BAM paths after the output path.
  fi

  # ── Verify merged BAM exists and is non-empty ─────────────────────────────
  if [[ ! -f "${merged_bam}" || ! -s "${merged_bam}" ]]; then
    echo "ERROR: merged BAM not produced or is empty: ${merged_bam}" >&2
    exit 1
  fi
  echo "  OK: merged BAM written: ${merged_bam} ($(du -sh "${merged_bam}" | cut -f1))"

  # ── Index the merged BAM if not already indexed ───────────────────────────
  # samtools merge --write-index should produce the index automatically,
  # but we check and re-index if missing to be safe.

  if [[ ! -f "${merged_bam}.bai" ]]; then
    log_progress "  Indexing merged BAM: ${merged_bam}."
    # tool contract ────────────────────────────────────────────────────────────
    #   tool    : samtools index
    #   purpose : create a .bai index for a coordinate-sorted BAM file.
    #             The index enables random-access to any genomic region.
    #   input   : ${merged_bam} — coordinate-sorted BAM.
    #   output  : ${merged_bam}.bai — BAM index file.
    #   flags   :
    #     -@ : number of additional threads for faster index creation.
    # ──────────────────────────────────────────────────────────────────────────
    "${samtools_bin}" index \
      -@ "${prep_cpus}" \
      "${merged_bam}"
  fi

  if [[ ! -f "${merged_bam}.bai" ]]; then
    echo "ERROR: BAM index not produced: ${merged_bam}.bai" >&2
    exit 1
  fi
  echo "  OK: BAM index verified: ${merged_bam}.bai"

  # ── Run flagstat on the merged BAM ────────────────────────────────────────
  # flagstat reports basic alignment statistics (total reads, mapped reads,
  # duplicates, etc.) so we can sanity-check the merged BAM read count.

  # tool contract ──────────────────────────────────────────────────────────────
  #   tool    : samtools flagstat
  #   purpose : compute alignment statistics for the merged BAM.
  #   input   : ${merged_bam}
  #   output  : ${flagstat_out} — plain text file with alignment counts.
  #   flags   :
  #     -@ : number of additional threads.
  # ────────────────────────────────────────────────────────────────────────────
  "${samtools_bin}" flagstat \
    -@ "${prep_cpus}" \
    "${merged_bam}" \
    > "${flagstat_out}"

  if [[ ! -s "${flagstat_out}" ]]; then
    echo "ERROR: flagstat output is empty: ${flagstat_out}" >&2
    exit 1
  fi

  # Print the total read count line from flagstat for a quick sanity check.
  total_reads=$(grep "in total" "${flagstat_out}" | awk '{print $1}')
  # grep "in total": extract the line reporting total read count.
  # awk '{print $1}': extract just the number from that line.
  echo "  Flagstat — total reads in merged BAM: ${total_reads}"
  echo "  Flagstat written: ${flagstat_out}"

  log_progress "  COMPLETE: ${cond_name} merged BAM ready."
  echo ""

done < "${conditions_tsv}"
# < "${conditions_tsv}": feed the conditions file line by line to the while loop.

# ── Final verification: all expected merged BAMs present ─────────────────────
echo "── Merge summary ────────────────────────────────────────────────────────"

# Derive expected count dynamically from the conditions TSV so this check
# is never hardcoded and remains correct if the TSV is updated.
n_expected=$(tail -n +2 "${conditions_tsv}" | wc -l)
# tail -n +2: skip the header line; wc -l counts remaining data rows.

n_merged=$(ls "${merged_bam_dir}"/*.merged.bam 2>/dev/null | wc -l)
n_indexed=$(ls "${merged_bam_dir}"/*.merged.bam.bai 2>/dev/null | wc -l)

printf "Expected merged BAMs : %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_merged}" \
  "$( [[ "${n_merged}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

printf "Expected BAM indexes : %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_indexed}" \
  "$( [[ "${n_indexed}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

if [[ "${n_merged}" -ne "${n_expected}" || "${n_indexed}" -ne "${n_expected}" ]]; then
  echo "ERROR: not all merged BAMs or indexes were produced. Check errors above." >&2
  exit 1
fi

echo ""
ls -lh "${merged_bam_dir}"/*.merged.bam
echo ""
log_progress "02_merge_bams.sh: all condition BAMs merged and indexed successfully."
