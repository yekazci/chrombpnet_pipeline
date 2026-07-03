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
# SCRIPT : scripts/10_footprints.sh
# PURPOSE: Generate marginal TF footprints for the bias-corrected ChromBPNet
#          model of each condition, using the chrombpnet footprints command.
#          This is the wiki-documented marginal footprinting algorithm: a
#          motif's center sequence is inserted into the center of GC-matched
#          background (nonpeak) regions to make synthetic sequences, the
#          model predicts profile probabilities for the synthetic sequences
#          and their reverse complements, and the two predictions are
#          averaged across all synthetic sequences to obtain the marginal
#          footprint for that motif. Using chrombpnet_nobias.h5 (rather than
#          the bias model) gives bias-corrected footprints — per wiki:
#          "Please use the chrombpnet_nobias.h5 model for this to get
#          bias-corrected footprints."
#
#          -pwm_f is restricted to the developer-shipped reference file
#          (motif_to_pwm.TF.tsv, bundled inside the container at
#          /scratch/chrombpnet/chrombpnet/data/). This file is the only
#          motif-string source the wiki itself documents and validates for
#          this command. Motifs discovered by our own MoDISco runs that are
#          not present in this reference file (e.g. NFI, TEAD, IRF, RFX,
#          YY1, Forkhead) are intentionally NOT footprinted here — adding
#          custom motif strings would not be an exact wiki-verified command
#          and is deferred to a separately labelled exploratory analysis.
#
# INPUTS (per condition):
#   - ChromBPNet model      : ${output_dir}/models/{condition}/chrombpnet/models/chrombpnet_nobias.h5
#   - Nonpeak regions        : ${output_dir}/nonpeaks/{condition}_negatives.bed
#   - Genome FASTA           : ${genome_fa}
#   - Splits JSON             : ${output_dir}/splits/fold_0.json
#   - Motif-to-string TSV    : ${motif_to_pwm_tf} (developer-shipped reference file)
#
# OUTPUTS (per condition):
#   - ${output_dir}/footprints/{condition}/{condition}_footprints.h5
#   - ${output_dir}/footprints/{condition}/{condition}.{motif_name}.footprint.png
#     (one PNG per motif listed in the motif_to_pwm_tf reference file, plus
#     one additional "control" PNG for the tool's automatic no-insertion
#     baseline pass — confirmed via job 2687040's log: "inserting motif:  control"
#     printed before any named motif. NOTE: filenames use underscore before
#     "footprints" in the h5, and singular "footprint" in the PNGs — this
#     deviates from the wiki's literal dot-separated/plural prose description;
#     confirmed directly against real CLI output this session, see Bug 1/2
#     fix comments below.)
#
# CALLED BY: run_04_footprints.sh (STEP 10)
# ══════════════════════════════════════════════════════════════════════════════

log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

log_progress "10_footprints.sh: starting marginal footprinting for all conditions."
echo ""

splits_json="${output_dir}/splits/fold_0.json"
# splits_json: shared chromosome splits file — same for all conditions.
# chrombpnet footprints uses this to know which chromosomes belong to which
# fold, matching the same fold structure used throughout bias and chrombpnet
# training for this pipeline.

motif_to_pwm_tf="/scratch/chrombpnet/chrombpnet/data/motif_to_pwm.TF.tsv"
# motif_to_pwm_tf: the developer-shipped, wiki-documented reference file
# inside the container. Two columns: motif name (e.g. AP1, CTCF, ETS) and
# the literal DNA sequence string to insert for footprinting (e.g. Tn5's
# GCACAGTACAGAGCTG). This is the only -pwm_f source the wiki itself
# validates for this command — we do not substitute or extend it here.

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
  chrombpnet_model="${output_dir}/models/${cond_name}/chrombpnet/models/chrombpnet_nobias.h5"
  nonpeaks="${output_dir}/nonpeaks/${cond_name}_negatives.bed"
  footprints_output_dir="${output_dir}/footprints/${cond_name}"
  output_prefix="${footprints_output_dir}/${cond_name}"
  footprints_h5="${output_prefix}_footprints.h5"
  # footprints_h5: underscore before "footprints", NOT a dot.
  # Bug fix (this session): the wiki's prose describes the output as
  # "{output_prefix}.footprints.h5" (dot-separated), but the actual chrombpnet
  # footprints CLI (v1.0.1, this container) writes "{output_prefix}_footprints.h5"
  # (underscore-separated) — confirmed directly via ls against job 2687040's
  # real output. The dot-separated pattern never matches, so the original
  # verification check below always reported "not produced" even when the
  # file existed and was correct.

  # Verify all required HOST-side inputs exist before attempting footprinting.
  # motif_to_pwm_tf is deliberately excluded from this loop: it is a path
  # inside the container's own filesystem (/scratch/...), not on the host —
  # apptainer has not been invoked yet at this point, so a host-side [[ -f ]]
  # check against a container-internal path would always fail incorrectly,
  # even when the file is genuinely present inside the container.
  for f in "${chrombpnet_model}" "${nonpeaks}" "${splits_json}"; do
    if [[ ! -f "${f}" || ! -s "${f}" ]]; then
      echo "ERROR: required input not found or empty for ${cond_name}: ${f}" >&2
      echo "       Ensure phase 2 (chrombpnet training) completed successfully." >&2
      exit 1
    fi
  done
  echo "  All host-side inputs verified for ${cond_name}."
  echo "  (motif_to_pwm_tf is a container-internal path — verified separately below.)"

  # Verify the container-internal motif reference file exists, checked from
  # INSIDE the container's own filesystem via apptainer exec — a host-side
  # [[ -f ]] check cannot see this path since it lives only inside the SIF.
  if ! apptainer exec --bind /fast:/fast "${container_sif}" \
       test -f "${motif_to_pwm_tf}" < /dev/null; then
    echo "ERROR: motif reference file not found inside container: ${motif_to_pwm_tf}" >&2
    echo "       This file ships with the chrombpnet package — container may be corrupted." >&2
    exit 1
  fi
  echo "  OK: motif reference file confirmed inside container: ${motif_to_pwm_tf}"

  # ── Skip if footprints output already exists ──────────────────────────────
  if [[ -f "${footprints_h5}" && -s "${footprints_h5}" ]]; then
    log_progress "  SKIP: footprints already exist: ${footprints_h5}"
    echo ""
    continue
  fi

  # Create output directory for this condition's footprints.
  mkdir -p "${footprints_output_dir}"
  # mkdir -p: create directory tree; no error if it already exists.
  # chrombpnet footprints requires the directory in output_prefix to already
  # exist — per wiki: "Make sure that the directory in output_prefix exists."

  log_progress "  Starting marginal footprinting for ${cond_name}."

  # tool contract ──────────────────────────────────────────────────────────────
  #   tool    : chrombpnet footprints (inside apptainer container)
  #   purpose : compute marginal TF footprints by inserting each reference
  #             motif's sequence into the center of GC-matched background
  #             (nonpeak) regions, predicting profile probabilities for the
  #             synthetic sequences and their reverse complements with the
  #             bias-corrected model, and averaging across all synthetic
  #             sequences and both strands to obtain one footprint per motif.
  #   input   : bias-corrected ChromBPNet model (chrombpnet_nobias.h5),
  #             GC-matched nonpeak regions, genome FASTA, splits JSON,
  #             developer-shipped motif-to-sequence-string reference TSV.
  #   output  : one footprints.h5 (all motifs) and one footprints.png per
  #             motif in the reference TSV.
  #   flags   :
  #     -m    : path to the model .h5 file. We use chrombpnet_nobias.h5
  #             (the bias-corrected model) specifically, per wiki instruction,
  #             so the resulting footprints are free of Tn5/DNase bias signal
  #             and reflect true TF-driven accessibility only.
  #     -r    : 10 column bed file of non-peak regions. These are the same
  #             GC-matched nonpeak regions already used for bias and
  #             chrombpnet training in this pipeline — confirmed 10-column
  #             narrowPeak-style structure for every condition.
  #     -g    : genome FASTA. Used to extract the actual background sequence
  #             context into which each motif string is inserted.
  #     -fl   : splits JSON. Defines which chromosomes belong to which fold —
  #             same fold_0.json used throughout this pipeline.
  #     -op   : output prefix for footprints.h5 and footprints.png files.
  #             The directory portion of this prefix must already exist —
  #             created above with mkdir -p.
  #     -pwm_f: path to the two-column TSV (motif name, motif sequence
  #             string) used for footprinting. We use only the developer-
  #             shipped motif_to_pwm.TF.tsv reference file — no custom or
  #             inferred motif strings are introduced in this step.
  #   assumes : GPU is available and visible via --nv flag.
  #             /fast filesystem is mounted via --bind /fast:/fast.
  #             nonpeak regions can be expanded to the model's input length
  #             (2114 bp) without overflowing chromosome boundaries — per
  #             wiki, violating this causes the command to error out.
  # ────────────────────────────────────────────────────────────────────────────
  apptainer exec \
    --nv \
    --bind /fast:/fast \
    "${container_sif}" \
    chrombpnet footprints \
      -m "${chrombpnet_model}" \
      -r "${nonpeaks}" \
      -g "${genome_fa}" \
      -fl "${splits_json}" \
      -op "${output_prefix}" \
      -pwm_f "${motif_to_pwm_tf}" \
    < /dev/null

  # < /dev/null : explicitly redirect apptainer's stdin from /dev/null.
  #               Without this, apptainer reads from the while loop's file
  #               descriptor during container initialization, consuming part
  #               of the TSV and causing one extra empty loop iteration with
  #               cond_name="" after the real condition completes.
  #               Rule: always redirect stdin to /dev/null for any tool called
  #               inside a while read loop that does not explicitly need stdin.
  # --nv: passes GPU hardware from the SLURM node into the container.
  #       Without this flag TensorFlow cannot see the GPU and prediction
  #       falls back to CPU, which is orders of magnitude slower.
  # --bind /fast:/fast: mounts /fast from the host into the container at the
  #       same path, making all input files and output directories accessible.

  # ── Verify footprints output was produced ──────────────────────────────────
  if [[ ! -f "${footprints_h5}" || ! -s "${footprints_h5}" ]]; then
    echo "ERROR: footprints h5 not produced for ${cond_name}: ${footprints_h5}" >&2
    echo "       Check output above for errors." >&2
    exit 1
  fi
  echo "  OK: footprints h5 written: ${footprints_h5} ($(du -sh "${footprints_h5}" | cut -f1))"

  # Count how many footprint PNGs were produced — one expected per motif
  # listed in the motif_to_pwm_tf reference file. wc -l must run INSIDE the
  # container via apptainer exec since motif_to_pwm_tf is a container-internal
  # path — a host-side wc -l against it would fail for the same reason the
  # host-side [[ -f ]] check above would have.
  n_motifs_expected=$(apptainer exec --bind /fast:/fast "${container_sif}" \
    bash -c "wc -l < '${motif_to_pwm_tf}'" < /dev/null)
  # wc -l : count lines in the reference TSV — one motif per line, no header.
  n_pngs_observed=$(find "${footprints_output_dir}" -maxdepth 1 -name "*.footprint.png" 2>/dev/null | wc -l)
  # find -maxdepth 1 : only count PNGs directly in this condition's footprints
  #                    directory, not in any other condition's directory.
  # -name "*.footprint.png" : singular "footprint", NOT plural.
  #                    Bug fix (this session): the actual chrombpnet footprints
  #                    CLI writes "{prefix}.{motif_name}.footprint.png" — singular —
  #                    confirmed directly via ls against job 2687040's real output
  #                    (e.g. "13h_0h_control.AP1.footprint.png"). The original
  #                    plural glob never matched any file, so this check would
  #                    have silently reported 0 observed PNGs even on a fully
  #                    successful run.

  printf "  Expected footprint PNGs: %d | Observed: %d | %s\n" \
    "${n_motifs_expected}" "${n_pngs_observed}" \
    "$( [[ "${n_pngs_observed}" -eq "${n_motifs_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

  log_progress "  COMPLETE: marginal footprinting finished for ${cond_name}."
  echo ""

done < "${conditions_tsv}"

# ── Final verification ────────────────────────────────────────────────────────
echo "── Footprinting summary ─────────────────────────────────────────────────"

n_expected=$(tail -n +2 "${conditions_tsv}" | wc -l)
# Derived from TSV — not hardcoded.

n_footprint_files=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      # tail -n +2 : skip the header line; output condition names only.
      # cut -f1    : extract the first tab-delimited field — condition name.
      # while read -r cond : read one condition name at a time.
      # -r         : raw mode — backslashes treated literally, not as escapes.
      echo "${output_dir}/footprints/${cond}/${cond}_footprints.h5"
      # echo : construct the full expected path for the footprints.h5 file of this condition.
      # underscore before "footprints" — matches the real CLI output pattern,
      # same correction as footprints_h5 above (Bug 1).
    done \
  | xargs -I{} bash -c '[[ -f "{}" && -s "{}" ]] && echo 1 || true' \
  | wc -l
  # xargs -I{} : substitute {} with each path from stdin, one at a time.
  # bash -c    : run a subshell to evaluate the file test.
  # -f "{}"    : true if the path exists and is a regular file.
  # -s "{}"    : true if the file is non-empty (size > 0).
  # && echo 1  : print "1" only if both tests pass — file exists and non-empty.
  # || true    : if file absent or empty, do nothing — do not exit with error.
  # wc -l      : count the "1" lines — one per condition with valid footprints.h5.
  # Scoped to conditions_tsv only — never counts footprints from other conditions.
)

printf "Expected footprint .h5 files : %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_footprint_files}" \
  "$( [[ "${n_footprint_files}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

if [[ "${n_footprint_files}" -ne "${n_expected}" ]]; then
  echo "ERROR: not all conditions produced footprints. Check errors above." >&2
  exit 1
fi

echo ""
log_progress "10_footprints.sh: marginal footprinting complete for all conditions."
