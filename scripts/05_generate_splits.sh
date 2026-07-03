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
# SCRIPT : scripts/05_generate_splits.sh
# PURPOSE: Generate a single chromosome splits JSON file (fold_0.json) that
#          partitions the genome into train, validation, test, and bias model
#          chromosome sets. This file is shared across all conditions — the
#          same chromosome partitioning is applied to every ChromBPNet model
#          to ensure fair cross-condition comparison of model performance.
#
#          Using one shared splits file means that treatment vs control
#          comparisons and cross-timepoint comparisons are not confounded by
#          different chromosomes being used for training or testing in
#          different models.
#
#          Chromosome assignments follow the standard ENCODE fold_0 for hg38:
#            test chromosomes       : chr1, chr8, chr21
#            validation chromosomes : chr2, chr9
#            train chromosomes      : all remaining standard chromosomes
#            bias model chromosomes : same as train (default behaviour)
#
# INPUTS :
#   - chrom_sizes : ${chrom_sizes} — two-column TSV of chromosome lengths
#
# OUTPUTS:
#   - fold_0.json : ${output_dir}/splits/fold_0.json
#
# CALLED BY: run_00_prep.sh (STEP 5)
# ══════════════════════════════════════════════════════════════════════════════

log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

log_progress "05_generate_splits.sh: generating chromosome splits."
echo ""

splits_dir="${output_dir}/splits"
# splits_dir: directory where fold_0.json will be written.

splits_json="${splits_dir}/fold_0.json"
# splits_json: the expected output path for the splits file.
# chrombpnet prep splits appends .json to the output prefix automatically,
# so we pass the prefix without extension to the -op flag below.

splits_prefix="${splits_dir}/fold_0"
# splits_prefix: the prefix passed to chrombpnet prep splits via -op.
# The tool appends .json to produce fold_0.json.

# ── Skip if already done ──────────────────────────────────────────────────────
# Splits are generated once and shared — no need to regenerate on re-run.
if [[ -f "${splits_json}" && -s "${splits_json}" ]]; then
  log_progress "SKIP: splits file already exists: ${splits_json}"
  echo ""
  # Print existing content for confirmation.
  echo "Existing splits file content:"
  cat "${splits_json}"
  echo ""
  log_progress "05_generate_splits.sh: using existing splits file."
  exit 0
fi

# ── Verify chrom_sizes exists before calling chrombpnet ──────────────────────
if [[ ! -f "${chrom_sizes}" || ! -s "${chrom_sizes}" ]]; then
  echo "ERROR: chrom_sizes file not found or empty: ${chrom_sizes}" >&2
  exit 1
fi
echo "  chrom_sizes: ${chrom_sizes} ($(wc -l < "${chrom_sizes}") contigs)"
echo ""

# ── Convert space-separated chromosome lists to the format chrombpnet expects ─
# edit_this.sh defines test_chroms and val_chroms as space-separated strings
# (e.g. "chr1 chr8 chr21"). chrombpnet prep splits expects each chromosome
# as a separate argument after the -tcr and -vcr flags.
# We convert the space-separated strings to arrays so we can expand them
# correctly as separate arguments in the command below.

read -ra test_chrom_arr <<< "${test_chroms}"
# read -ra: split the string on whitespace into array test_chrom_arr.
# Each element is one chromosome name (e.g. "chr1", "chr8", "chr21").

read -ra val_chrom_arr <<< "${val_chroms}"
# Same conversion for validation chromosomes.

echo "  Test chromosomes      : ${test_chroms}"
echo "  Validation chromosomes: ${val_chroms}"
echo ""

# ── Run chrombpnet prep splits ────────────────────────────────────────────────

log_progress "Running chrombpnet prep splits."

# tool contract ──────────────────────────────────────────────────────────────
#   tool    : chrombpnet prep splits (inside apptainer container)
#   purpose : partition the genome chromosomes into train, validation, test,
#             and bias model sets and write the result as a JSON file.
#             The JSON is consumed by chrombpnet bias pipeline and
#             chrombpnet pipeline to determine which chromosomes to use
#             for each phase of training.
#   input   : ${chrom_sizes} — chromosome names and lengths.
#   output  : ${splits_json} — JSON file with chromosome assignments.
#   flags   :
#     -c  : path to the chrom.sizes file (chromosome names and lengths).
#     -tcr: test chromosomes — held out entirely from training and validation.
#           Standard ENCODE fold_0: chr1, chr8, chr21.
#     -vcr: validation chromosomes — used for early stopping during training.
#           Standard ENCODE fold_0: chr2, chr9.
#     -op : output prefix. The tool appends .json automatically.
#           We pass the full directory path + "fold_0" as prefix.
#   assumes : chrom_sizes uses the same chromosome naming as the BAMs and peaks
#             (chr-prefixed). If names differ, the JSON will reference
#             chromosomes not present in the data.
# ────────────────────────────────────────────────────────────────────────────
apptainer exec \
  --bind /fast:/fast \
  "${container_sif}" \
  chrombpnet prep splits \
    -c "${chrom_sizes}" \
    -tcr "${test_chrom_arr[@]}" \
    -vcr "${val_chrom_arr[@]}" \
    -op "${splits_prefix}"
# apptainer exec: run a command inside the container without GPU (no --nv needed
# for this CPU-only prep step).
# chrombpnet prep splits: the ChromBPNet subcommand for generating splits.
# "${test_chrom_arr[@]}": expands to each test chromosome as a separate argument.
# "${val_chrom_arr[@]}": expands to each validation chromosome as a separate argument.

# ── Verify output ─────────────────────────────────────────────────────────────
if [[ ! -f "${splits_json}" ]]; then
  echo "ERROR: splits JSON not produced: ${splits_json}" >&2
  echo "       chrombpnet prep splits may have failed. Check output above." >&2
  exit 1
fi

if [[ ! -s "${splits_json}" ]]; then
  echo "ERROR: splits JSON is empty: ${splits_json}" >&2
  exit 1
fi

echo ""
echo "  OK: splits JSON written: ${splits_json} ($(du -sh "${splits_json}" | cut -f1))"
echo ""

# ── Print and validate JSON content ──────────────────────────────────────────
# We print the full JSON content so it appears in the SLURM log for manual
# review. We also verify that the expected keys are present.

echo "Splits file content:"
cat "${splits_json}"
echo ""

# Verify the JSON contains the expected keys.
# chrombpnet prep splits must produce entries for: train, valid, test,
# and bias_model_chroms (or equivalent keys depending on container version).
for expected_key in "train" "valid" "test"; do
  if ! grep -q "\"${expected_key}\"" "${splits_json}"; then
    echo "ERROR: expected key '${expected_key}' not found in splits JSON." >&2
    echo "       The splits file may be malformed. Check chrombpnet output above." >&2
    exit 1
  fi
  echo "  OK: key '${expected_key}' present in splits JSON."
done

# Verify the test chromosomes we requested are present in the JSON.
for chrom in "${test_chrom_arr[@]}"; do
  if ! grep -q "\"${chrom}\"" "${splits_json}"; then
    echo "  WARN: test chromosome '${chrom}' not found in splits JSON." >&2
    echo "        This may indicate the chromosome is absent from chrom_sizes." >&2
  else
    echo "  OK: test chromosome '${chrom}' present in splits JSON."
  fi
done

echo ""
log_progress "05_generate_splits.sh: fold_0.json generated and verified."
