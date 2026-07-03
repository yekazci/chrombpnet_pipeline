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
# SCRIPT : run_04_footprints.sh
# PURPOSE: SLURM GPU job script for ChromBPNet marginal footprinting phase.
#          Computes one marginal footprint per developer-reference motif
#          (AP1, CTCF, ETS, SP1, NFY, NRF1, RUNX, NFKB, GATA+TAL, BACH1+MAFK,
#          GABPA, HNF4G — per motif_to_pwm.TF.tsv) for each condition's
#          bias-corrected ChromBPNet model. A motif's sequence is inserted
#          into the center of GC-matched background regions to make
#          synthetic sequences; the model's profile predictions for these
#          synthetic sequences and their reverse complements are averaged
#          to obtain the bias-corrected marginal footprint for that motif.
#
# INPUTS :
#   - ChromBPNet models : ${output_dir}/models/{condition}/chrombpnet/models/chrombpnet_nobias.h5
#   - Nonpeak regions    : ${output_dir}/nonpeaks/{condition}_negatives.bed
#   - Splits JSON         : ${output_dir}/splits/fold_0.json
#   - Genome FASTA        : ${genome_fa}
#   - Motif reference TSV : /scratch/chrombpnet/chrombpnet/data/motif_to_pwm.TF.tsv
#                            (developer-shipped, inside the container — not
#                            a pipeline input the user provides)
#
# OUTPUTS:
#   - Footprints h5    : ${output_dir}/footprints/{condition}/{condition}_footprints.h5
#   - Footprint PNGs   : ${output_dir}/footprints/{condition}/{condition}.{motif_name}.footprint.png
#                         (underscore before "footprints" in the h5, singular
#                         "footprint" in the PNGs — deviates from the wiki's
#                         literal dot-separated/plural prose; confirmed against
#                         real CLI output this session, see scripts/10_footprints.sh
#                         Bug 1/2 fix comments for detail.)
#
# USAGE  :
#   Do not run directly. Submit via edit_this.sh with phase=4:
#     bash edit_this.sh
#
# !! PREREQUISITE !!
#   Phase 2 (chrombpnet training) must be complete for every condition in
#   conditions_tsv — chrombpnet_nobias.h5 must exist. This phase does NOT
#   require phase 3 (modisco) to have completed first; footprinting uses
#   only the developer-reference motif set, independent of MoDISco output.
#
# !! SCOPE NOTE !!
#   Only conditions with a completed chrombpnet_nobias.h5 should be listed
#   in the conditions_tsv passed to this phase. As of this writing,
#   13h_24h_control has no chrombpnet_nobias.h5 (blocked on bias QC) and
#   must be excluded from conditions_tsv until that is resolved — the
#   input verification in scripts/10_footprints.sh will error out cleanly
#   if it is included by mistake.
# ══════════════════════════════════════════════════════════════════════════════

#SBATCH --job-name=cbpnet_footprints
# job-name: label shown in SLURM queue. Overridden by sbatch command line.

#SBATCH --partition=gpu
# partition: GPU partition. Overridden by sbatch command line in edit_this.sh.
# GPU is used here because chrombpnet footprints runs CNN forward-prediction
# inference over the full synthetic sequence library (every reference motif
# inserted into every background region, both strands) — the same batch
# inference workload pred_bw and contribs_bw already run on GPU for.

#SBATCH --gres=gpu:1,localtmp:50G
# gres: request 1 GPU and 50G local scratch space. Both in ONE --gres flag —
# using two separate --gres flags causes the second to overwrite the first.
# 50G matches every other GPU training/prediction phase in this pipeline.
# Overridden by sbatch command line in edit_this.sh.

#SBATCH --cpus-per-task=8
# cpus-per-task: CPU cores for data loading alongside GPU computation.
# Overridden by sbatch command line in edit_this.sh.

#SBATCH --mem=64G
# mem: total RAM. Footprinting loads the genome FASTA and a synthetic
# sequence library per motif — lighter than full training but the genome
# load alone benefits from generous headroom. Overridden by sbatch command
# line in edit_this.sh.

#SBATCH --time=08:00:00
# time: maximum wall-clock time. Footprinting is inference-only (no training
# epochs), so this is far shorter than the 24h bias/chrombpnet budget — but
# kept generous since 6 conditions may run sequentially in one job.
# Overridden by sbatch command line in edit_this.sh.

#SBATCH --output=logs/slurm_footprints_%j.out
# output: stdout log path. %j is replaced by SLURM job ID.

#SBATCH --error=logs/slurm_footprints_%j.err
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

# ── Helper function ───────────────────────────────────────────────────────────
log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

# ── Capture all output to a timestamped pipeline log ─────────────────────────
pipeline_log="${output_dir}/footprints_run_$(date +%Y%m%d_%H%M%S).log"

{

log_progress "SCRIPT STARTED: run_04_footprints.sh."
log_progress "Output log: ${pipeline_log}."
echo ""

# ── Verify GPU is visible to TensorFlow inside the container ─────────────────
# We confirm GPU access before starting any prediction work. A job landing
# on a CPU node without GPU would waste hours running inference on CPU.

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
log_progress "GPU verified — proceeding with marginal footprinting."
echo ""

# ── Run footprinting subscript ────────────────────────────────────────────────
log_progress "STEP 10 STARTED: marginal footprinting for all conditions."
bash "${scripts_dir}/10_footprints.sh"
log_progress "STEP 10 COMPLETE: marginal footprinting finished for all conditions."
echo ""

sync
sleep 5

# ── Post-run summary ───────────────────────────────────────────────────────────
echo "════════════════════════════════════════════════════════════════════════"
echo "Footprinting summary"
echo "════════════════════════════════════════════════════════════════════════"
echo ""
echo "Footprint h5 files produced:"
tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      # tail -n +2 : skip the header line; output starts from line 2 — real
      #              condition rows only.
      # cut -f1    : extract the first tab-delimited field — the condition name.
      # while read -r cond : read one condition name at a time into ${cond}.
      # -r                 : raw mode — backslashes treated literally, not as escapes.
      f="${output_dir}/footprints/${cond}/${cond}_footprints.h5"
      # f : this condition's expected footprints h5 path, constructed directly
      #     from conditions_tsv rather than discovered via a directory scan.
      #     Underscore before "footprints" — matches the real CLI output
      #     (Bug 1 fix, unchanged from the previous version of this script).
      if [[ -f "${f}" && -s "${f}" ]]; then
        # -f "${f}" : true if the path exists and is a regular file.
        # -s "${f}" : true if the file exists and has size greater than zero.
        echo "  $(du -sh "${f}" | cut -f1) — ${f}"
        # du -sh "${f}" : human-readable size for this one file.
        # cut -f1       : isolate just the size field — du -sh's own output
        #                 already contains the path, so appending ${f} again
        #                 would duplicate it.
      fi
    done
# SCOPE FIX (this session): the previous version used
#   find "${output_dir}/footprints" -name "*_footprints.h5"
# which recursively scanned the ENTIRE footprints/ tree regardless of which
# conditions this job was actually submitted for. When more than one
# footprints job runs concurrently — confirmed this session, jobs 2724084 and
# 2724085 overlapped in wall-clock time — each job's summary picked up
# partial or complete output belonging to the OTHER job's condition(s),
# inflating the reported total. This version is scoped strictly to
# conditions_tsv, the same scoping convention 10_footprints.sh's own final
# summary block already uses correctly, so it only ever reports on the
# condition(s) THIS job is responsible for.
echo ""
echo "Footprint PNGs produced:"
n_pngs_total=0
# n_pngs_total : running counter for this job's own conditions only,
#                initialized to 0 before the loop below.

while read -r cond; do
  # while read -r cond : read one condition name at a time into ${cond}.
  cond_dir="${output_dir}/footprints/${cond}"
  # cond_dir : this condition's own footprints output directory — never a
  #            sibling condition's directory.
  n_cond_pngs=$(find "${cond_dir}" -maxdepth 1 -name "*.footprint.png" 2>/dev/null | wc -l)
  # find -maxdepth 1        : only count PNGs directly inside THIS condition's
  #                           directory — never descends into any other
  #                           condition's directory.
  # -name "*.footprint.png" : singular "footprint" — matches the real CLI
  #                           output (Bug 2 fix, unchanged from the previous
  #                           version of this script).
  # 2>/dev/null             : suppress an error message if the directory is
  #                           somehow absent — defensive only, since
  #                           10_footprints.sh must already have created and
  #                           populated it for the script to have reached
  #                           this point.
  # wc -l                   : count matching filenames for this condition.
  echo "  ${cond_dir}: ${n_cond_pngs} PNG files."
  n_pngs_total=$(( n_pngs_total + n_cond_pngs ))
  # bash arithmetic : add this condition's count to the running total.
done < <(tail -n +2 "${conditions_tsv}" | cut -f1)
# done < <(...) : process substitution, NOT a pipe — this keeps n_pngs_total
#                 visible after the loop ends. A pipe would run the loop in a
#                 subshell, silently discarding n_pngs_total once the loop
#                 finished (the same convention used for row_number in the
#                 Bunina lab guide's parallel-multi submit-loop example).

echo "  ${n_pngs_total} PNG files total across the condition(s) in this run."
# SCOPE FIX (this session): same root cause as the h5 listing above — replaces
# the previous unscoped "find ${output_dir}/footprints ... | wc -l", which
# counted every condition's PNGs on disk regardless of which conditions this
# job's conditions_tsv actually named.
echo ""
echo "════════════════════════════════════════════════════════════════════════"
echo "!! REMINDER: footprints were computed only for motifs in the"
echo "   developer-shipped motif_to_pwm.TF.tsv reference file (AP1, CTCF,"
echo "   ETS, SP1, NFY, NRF1, RUNX, NFKB, GATA+TAL, BACH1+MAFK, GABPA,"
echo "   HNF4G). Motifs discovered by MoDISco but absent from this"
echo "   reference (NFI, TEAD, IRF, RFX, YY1, Forkhead) were NOT"
echo "   footprinted here — this was a deliberate scope decision to keep"
echo "   this phase restricted to exact, developer-verified commands only."
echo "════════════════════════════════════════════════════════════════════════"
echo ""
log_progress "SCRIPT COMPLETE: run_04_footprints.sh."

} 2>&1 | tee -a "${pipeline_log}"
