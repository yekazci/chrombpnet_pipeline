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
# SCRIPT : scripts/01_preflight.sh
# PURPOSE: Verify that all required tools, input files, reference files,
#          and BAM files exist and are accessible before any pipeline work
#          begins. A failure here stops the pipeline immediately and cleanly
#          rather than partway through a multi-hour compute job.
#
# INPUTS : All variables inherited from edit_this.sh via export.
#
# OUTPUTS: None. Side effect: printed verification report to stdout.
#          Exits with code 1 on any failure.
#
# CALLED BY: run_00_prep.sh (STEP 1)
# ══════════════════════════════════════════════════════════════════════════════

log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

log_progress "01_preflight.sh: starting all preflight checks."
echo ""

# ── Check 1: Required tool binaries ──────────────────────────────────────────
# We verify each tool binary exists and is executable before any tool call
# is attempted downstream. A missing binary caught here is immediately
# actionable — a missing binary caught mid-pipeline wastes compute.

echo "── Check 1: Tool binaries ───────────────────────────────────────────────"
for bin in \
  "${samtools_bin}" \
  "${bedtools_bin}" \
  "${macs2_bin}"; do
  if [[ ! -x "${bin}" ]]; then
    # -x: true if the path exists and is executable.
    echo "  FAIL: not found or not executable: ${bin}" >&2
    exit 1
  fi
  echo "  OK: ${bin}"
done
echo ""

# ── Check 2: Apptainer and ChromBPNet container ───────────────────────────────
# We verify apptainer is available on this node and the container file exists.
# The container must be present before any chrombpnet command can be issued.

echo "── Check 2: Apptainer and container ────────────────────────────────────"
if ! command -v apptainer &>/dev/null; then
  echo "  FAIL: apptainer not found in PATH on this node." >&2
  exit 1
fi
echo "  OK: apptainer $(apptainer --version 2>&1 | awk '{print $NF}')"

if [[ ! -f "${container_sif}" ]]; then
  echo "  FAIL: container not found: ${container_sif}" >&2
  exit 1
fi
echo "  OK: container: ${container_sif} ($(du -sh "${container_sif}" | cut -f1))"

# We do a quick chrombpnet --help inside the container to confirm it is
# functional and not a corrupted or incomplete .sif file.
apptainer exec "${container_sif}" chrombpnet --help &>/dev/null
# &>/dev/null: suppress all output — we only care about the exit code.
if [[ $? -ne 0 ]]; then
  echo "  FAIL: chrombpnet --help failed inside container — container may be corrupted." >&2
  exit 1
fi
echo "  OK: chrombpnet --help passed inside container."
echo ""

# ── Check 3: Reference files ──────────────────────────────────────────────────
# We verify all reference files exist and are non-empty.
# An empty reference file produces no error from most tools — it just
# silently produces wrong results.

echo "── Check 3: Reference files ─────────────────────────────────────────────"
for f in \
  "${genome_fa}" \
  "${chrom_sizes}" \
  "${blacklist}"; do
  if [[ ! -f "${f}" ]]; then
    echo "  FAIL: not found: ${f}" >&2
    exit 1
  fi
  if [[ ! -s "${f}" ]]; then
    # -s: true if file exists and has size greater than zero.
    echo "  FAIL: file is empty: ${f}" >&2
    exit 1
  fi
  echo "  OK: ${f} ($(du -sh "${f}" | cut -f1))"
done

# Verify the FASTA index exists alongside the FASTA.
# ChromBPNet requires the .fai index for random-access sequence extraction.
if [[ ! -f "${genome_fa}.fai" ]]; then
  echo "  FAIL: FASTA index not found: ${genome_fa}.fai" >&2
  echo "        Run: samtools faidx ${genome_fa}" >&2
  exit 1
fi
echo "  OK: ${genome_fa}.fai"
echo ""

# ── Check 4: Conditions TSV and BAM files ────────────────────────────────────
# We read every condition from the TSV and verify that each required BAM
# and its index (.bai) exist and are non-empty. We also verify BAM files
# are sorted by coordinate — samtools merge requires sorted input.

echo "── Check 4: Conditions TSV and per-sample BAM files ────────────────────"

n_conditions=0
# n_conditions: counter for how many conditions we successfully verified.

while IFS=$'\t' read -r cond_name bam_samples group contrast; do
  # IFS=$'\t': split each line on tab characters only.
  # read -r: do not interpret backslashes as escape characters.
  # cond_name, bam_samples, group, contrast: the four TSV columns.

  [[ "${cond_name}" == "condition_name" ]] && continue
  # Skip the header line — identified by the literal string "condition_name".

  echo "  Condition: ${cond_name}"

  # Split the comma-separated BAM sample IDs into an array.
  IFS=',' read -ra sample_ids <<< "${bam_samples}"
  # IFS=',': split on commas to separate individual sample IDs.
  # read -ra sample_ids: read into array sample_ids.
  # <<< "${bam_samples}": feed the bam_samples string as stdin to read.

  for sample_id in "${sample_ids[@]}"; do
    # Trim any whitespace that may surround the sample ID.
    sample_id="${sample_id// /}"
    # ${var// /}: replace all spaces with nothing — removes surrounding spaces.

    bam_path="${bam_dir}/${sample_id}.final_s.bam"
    bai_path="${bam_dir}/${sample_id}.final_s.bam.bai"

    # Verify BAM exists and is non-empty.
    if [[ ! -f "${bam_path}" ]]; then
      echo "    FAIL: BAM not found: ${bam_path}" >&2
      exit 1
    fi
    if [[ ! -s "${bam_path}" ]]; then
      echo "    FAIL: BAM is empty: ${bam_path}" >&2
      exit 1
    fi

    # Verify BAM index exists — required for samtools merge.
    if [[ ! -f "${bai_path}" ]]; then
      echo "    FAIL: BAM index not found: ${bai_path}" >&2
      echo "          Run: ${samtools_bin} index ${bam_path}" >&2
      exit 1
    fi

    # Verify BAM is coordinate-sorted by reading the @HD SO tag in the header.
    sort_order=$("${samtools_bin}" view -H "${bam_path}" \
      | grep "^@HD" \
      | grep -o "SO:[a-z]*" \
      | cut -d: -f2 \
      || echo "unknown")
    # samtools view -H: print only the BAM header (not the reads).
    # grep "^@HD": extract the header line containing sort order information.
    # grep -o "SO:[a-z]*": extract the SO (sort order) field.
    # cut -d: -f2: keep only the value after the colon.
    # || echo "unknown": if any step fails (e.g. no @HD line), default to unknown.

    if [[ "${sort_order}" != "coordinate" ]]; then
      echo "    WARN: BAM sort order is '${sort_order}' (expected 'coordinate'): ${bam_path}"
      echo "          samtools merge requires coordinate-sorted input."
      echo "          If merge fails, sort this BAM first with samtools sort."
      # We warn rather than fail here because some pipelines write correct
      # coordinate-sorted BAMs without setting the SO tag in the header.
    fi

    echo "    OK: ${sample_id} — ${bam_path} (sort: ${sort_order})"
  done

  n_conditions=$(( n_conditions + 1 ))
  # Increment condition counter after all samples for this condition pass.

done < "${conditions_tsv}"
# < "${conditions_tsv}": feed the conditions file line by line into the while loop.

echo ""

# Verify we processed exactly 6 conditions.
n_expected=6
status=$( [[ "${n_conditions}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )
printf "Expected conditions: %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_conditions}" "${status}"
if [[ "${n_conditions}" -ne "${n_expected}" ]]; then
  exit 1
fi
echo ""

# ── Check 5: Output directory is writable ────────────────────────────────────
# We verify the output directory was created by edit_this.sh and is writable
# by this user. A non-writable output directory would fail silently mid-run.

echo "── Check 5: Output directory writable ───────────────────────────────────"
if [[ ! -d "${output_dir}" ]]; then
  echo "  FAIL: output_dir does not exist: ${output_dir}" >&2
  echo "        Run edit_this.sh (dry run) first to create the directory tree." >&2
  exit 1
fi
if [[ ! -w "${output_dir}" ]]; then
  # -w: true if the directory exists and is writable by the current user.
  echo "  FAIL: output_dir is not writable: ${output_dir}" >&2
  exit 1
fi
echo "  OK: ${output_dir}"
echo ""

# ── Preflight summary ─────────────────────────────────────────────────────────
echo "── Preflight result ─────────────────────────────────────────────────────"
echo "  ALL CHECKS PASSED. Pipeline is safe to proceed."
echo ""
log_progress "01_preflight.sh: all checks passed."
