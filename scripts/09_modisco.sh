#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

set -Eeuo pipefail
# set -E  : cause the ERR trap to be inherited by functions, command
#           substitutions, and subshells. Without -E, a failure inside
#           a function or $(...) subshell does not fire the ERR trap —
#           the error propagates silently. -E closes this gap.
# set -e  : exit immediately if any command returns a non-zero exit code.
#           Without this, bash continues past failures silently.
# set -u  : treat unset variables as errors and exit.
#           Without this, a typo in a variable name silently expands to empty string.
# set -o pipefail : if any command in a pipe fails, the whole pipe fails.
#           Without this, "failing_command | tee output.txt" reports success
#           because tee succeeded even though the upstream command did not.
# Together these four settings make bash behave safely by default.

trap 'echo "ERROR: command \"${BASH_COMMAND}\" failed at line ${LINENO} with exit code $?" >&2' ERR
# Register an error handler that fires on any ERR condition — including inside
# functions and subshells because of -E — and prints the exact failing command,
# line number, and exit code directly in the log. ${BASH_COMMAND} expands to
# the exact command string that triggered the ERR signal, which is critical for
# long apptainer exec calls where seeing the full command immediately identifies
# the problem without scrolling through hundreds of log lines.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : scripts/09_modisco.sh
# PURPOSE: For each condition, generate prediction bigwigs, compute DeepSHAP
#          contribution scores on all peaks, run MoDISco-lite de novo motif
#          discovery on both model heads, and generate HTML motif reports.
#
#          Four tools are run per condition, in order:
#
#          1. chrombpnet pred_bw (Step 9A)
#             Generates genome-wide accessibility prediction bigwigs from
#             all three model files: bias_model_scaled.h5, chrombpnet.h5,
#             chrombpnet_nobias.h5. Produces three bigwigs per condition:
#             bias predictions, full model predictions (bias-uncorrected,
#             comparable to observed ATAC), and TF-only predictions
#             (bias-corrected, reflects TF footprints). Used for browser
#             visualization and treatment vs control comparison.
#             ~30-60 min per condition. GPU used but not required.
#
#          2. chrombpnet contribs_bw (Step 9B)
#             Computes per-position DeepSHAP contribution scores for every
#             peak in the filtered peak set, for both model heads. The counts
#             head captures TF influence on total accessibility. The profile
#             head captures TF influence on accessibility shape/footprint.
#             Both heads are run with -pc counts profile (wiki default).
#             GPU required. ~1-2h per condition for a large peak set.
#
#          3. modisco motifs (Steps 9C and 9D: counts h5, then profile h5)
#             Discovers de novo TF binding motifs by clustering seqlets
#             (short sequence spans with high absolute contribution score).
#             -i: the legacy h5py format produced by chrombpnet contribs_bw.
#             -n 1000000: maximum seqlets per metacluster (wiki recommendation
#             for full analysis — the QC step inside chrombpnet pipeline uses
#             only 30,000 peaks and is not representative).
#             CPU-only after GPU contribs_bw completes.
#
#          4. modisco report (Steps 9E and 9F: counts h5, then profile h5)
#             Generates an HTML report comparing each discovered motif against
#             the ChromBPNet-bundled MEME motif database using TOMTOM.
#             Primary analysis is on the counts head output.
#
# INPUTS (per condition):
#   - bias_model_scaled.h5 : ${output_dir}/models/{cond}/chrombpnet/models/bias_model_scaled.h5
#   - chrombpnet.h5        : ${output_dir}/models/{cond}/chrombpnet/models/chrombpnet.h5
#   - chrombpnet_nobias.h5 : ${output_dir}/models/{cond}/chrombpnet/models/chrombpnet_nobias.h5
#   - Filtered peaks       : ${output_dir}/peaks/{cond}_peaks_filtered.narrowPeak
#                            Used as-is for pred_bw (all peaks, full genome coverage).
#                            Optionally subsampled for contribs_bw — see sample_peaks.
#   - Genome FASTA         : ${genome_fa}
#   - chrom_sizes          : ${chrom_sizes} (standard 24-chrom)
#                            No BAM is involved here — chrEBV contig issue
#                            does not apply. Standard file is wiki-correct.
#   - MEME motif database  : /scratch/chrombpnet/chrombpnet/data/motifs.meme.txt
#                            ChromBPNet-bundled MEME database (inside container).
#                            Same database used internally by chrombpnet pipeline
#                            QC reports — consistent with tool expectations.
#
# SUBSAMPLING NOTE (contribs_bw only):
#   Our filtered peak sets contain 430k-735k peaks per condition. Running
#   contribs_bw (DeepSHAP) on all peaks requires ~300h per condition on a T4
#   GPU — infeasible within any practical wall time. The ChromBPNet wiki FAQ
#   explicitly states 30k subsampling is standard for QC; the Kundaje Lab uses
#   30k in all published production runs. We use 100k peaks (random subsample
#   with fixed seed from each condition's own filtered peaks) as a principled
#   compromise between runtime and motif representation. pred_bw always runs
#   on all peaks — subsampling applies only to contribs_bw and downstream
#   modisco steps. Set sample_peaks=false to disable and run on all peaks
#   (only recommended if wall time is not a constraint).
#
# OUTPUTS (per condition):
#   Subsampled peaks (output/peaks_subsample/, only if sample_peaks=true):
#     {cond}_peaks_subsample.bed  — random subsample of n_subsample_peaks peaks
#                                   from the filtered narrowPeak. Fixed seed ensures
#                                   reproducibility. Used as -r input to contribs_bw.
#   Prediction bigwigs (output/predictions/{condition}/):
#     {cond}_bias.bw              — Bias model predictions only
#     {cond}_chrombpnet.bw        — Full model predictions (bias-uncorrected,
#                                   comparable to observed ATAC signal)
#     {cond}_chrombpnet_nobias.bw — TF-only predictions (bias-corrected,
#                                   reflects TF footprints; primary browser track)
#   Contribution scores (output/contribs/{condition}/):
#     {cond}.counts_scores.h5     — DeepSHAP scores, counts head (~3 GB)
#     {cond}.counts_scores.bw     — Contribution scores as bigwig (browser track)
#     {cond}.profile_scores.h5    — DeepSHAP scores, profile head (~3 GB)
#     {cond}.profile_scores.bw    — Contribution scores as bigwig (browser track)
#     {cond}.interpreted_regions.bed — Peaks used for interpretation (filtered
#                                      for regions that can be expanded to 2114bp
#                                      without overflowing chromosome boundaries)
#   MoDISco results (output/modisco/{condition}/counts/):
#     modisco_counts.h5           — TFModisco-lite output, counts head
#     report/motifs.html          — HTML report with TOMTOM motif matches
#   MoDISco results (output/modisco/{condition}/profile/):
#     modisco_profile.h5          — TFModisco-lite output, profile head
#     report/motifs.html          — HTML report with TOMTOM motif matches
#
# CALLED BY: run_03_modisco.sh (STEP 9)
# ══════════════════════════════════════════════════════════════════════════════

log_progress() {
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

log_progress "09_modisco.sh: starting contribution scores and MoDISco for all conditions."
echo ""

# ── Define the ChromBPNet-bundled MEME motif database path ───────────────────
# This is the MEME-format TF motif database bundled with ChromBPNet inside
# the container. It is the same database used internally by chrombpnet pipeline
# during QC, so motif matches in our MoDISco reports are comparable to the
# QC report motif matches. Path is inside the container at /scratch/chrombpnet/.
meme_db="/scratch/chrombpnet/chrombpnet/data/motifs.meme.txt"
# meme_db: full path inside the container to the ChromBPNet MEME motif database.
# Used by modisco report -m to run TOMTOM matching against known TF motifs.
# This path is only valid inside the apptainer container — not on the host.

# ── Subsampling configuration ─────────────────────────────────────────────────
# These variables control whether contribs_bw runs on a subsampled peak set.
# pred_bw is never subsampled — it always runs on the full filtered peaks.
# sample_peaks and n_subsample_peaks are exported from edit_this.sh and
# inherited here via --export=ALL in the SLURM job. The defaults below are
# fallbacks only — edit_this.sh values take precedence when the job is
# submitted correctly.

sample_peaks="${sample_peaks:-true}"
# sample_peaks: boolean controlling peak subsampling for contribs_bw.
# true  : subsample filtered peaks to n_subsample_peaks before contribs_bw.
#         Subsampled bed file is saved to output/peaks_subsample/ with skip logic.
# false : run contribs_bw on all filtered peaks (only if wall time allows;
#         430k-735k peaks require ~300h per condition on a T4 GPU).
# Default: true — subsampling is strongly recommended for all practical runs.

n_subsample_peaks="${n_subsample_peaks:-100000}"
# n_subsample_peaks: number of peaks to randomly subsample when sample_peaks=true.
# Default 100000 — chosen as a principled compromise:
#   - Represents 14-23% of each condition's filtered peak set.
#   - Estimated contribs_bw runtime: ~9h on A40, ~41h on T4 — fits 5-day wall time.
#   - Large enough N for robust rare motif detection in modisco.
#   - Consistent N across all 6 conditions ensures comparable seqlet pools.
# Kundaje Lab production: 30k (single-cell context). We use 100k for bulk ATAC
# with 430k-735k peaks — proportionally similar and motif-representative.

subsample_seed="${subsample_seed:-42}"
# subsample_seed: fixed random seed for bedtools sample.
# Seed 42 applied consistently across all conditions so subsampling is
# reproducible — rerunning the script produces identical subsample files.
# Change only if a different random draw is needed for sensitivity analysis.

bedtools_bin="/fast/AG_Bunina/software_2/conda_envs/atac_env_1/bin/bedtools"
# bedtools_bin: full absolute path to bedtools in the atac_env_1 conda environment.
# Version 2.31.1, verified. Never called by bare name — full path always used.

subsample_dir="${output_dir}/peaks_subsample"
# subsample_dir: directory where per-condition subsampled peak bed files are saved.
# Created once before the condition loop if sample_peaks=true.
# ── End subsampling configuration ────────────────────────────────────────────

# ── Create subsample directory if subsampling is enabled ─────────────────────
# We create the subsample output directory once here, before the condition loop,
# so the per-condition subsampling step inside the loop can write to it without
# needing to create it each iteration.
if [[ "${sample_peaks}" == "true" ]]; then
  mkdir -p "${subsample_dir}"
  # mkdir -p: create directory and any missing parents. No error if already exists.
  log_progress "Peak subsampling enabled: n=${n_subsample_peaks}, seed=${subsample_seed}."
  log_progress "Subsample directory: ${subsample_dir}."
else
  log_progress "Peak subsampling disabled (sample_peaks=false): contribs_bw will run on all filtered peaks."
  log_progress "WARNING: runtime may exceed wall time for large peak sets (430k-735k peaks)."
fi
echo ""

# ── Loop over all conditions ──────────────────────────────────────────────────

while IFS=$'\t' read -r cond_name bam_samples group contrast; do
  # IFS=$'\t': split on tabs only — TSV columns are tab-delimited.

  [[ "${cond_name}" == "condition_name" ]] && continue
  # Skip the header line.

  log_progress "Processing condition: ${cond_name}."

  # ── Resolve paths for this condition ─────────────────────────────────────
  nobias_model="${output_dir}/models/${cond_name}/chrombpnet/models/chrombpnet_nobias.h5"
  # nobias_model: the TF-only ChromBPNet model trained in phase 2.
  # MUST use chrombpnet_nobias.h5, not chrombpnet.h5 — the nobias model
  # predicts bias-corrected accessibility; the combined model does not.

  filtered_peaks="${output_dir}/peaks/${cond_name}_peaks_filtered.narrowPeak"
  # filtered_peaks: the 10-column narrowPeak file used as the region set
  # for contribution score computation. Summits in col 10 are used to
  # center 2114bp windows around each peak.

  bias_model_scaled="${output_dir}/models/${cond_name}/chrombpnet/models/bias_model_scaled.h5"
  # bias_model_scaled: the Tn5 bias model rescaled to the accessibility signal
  # range of this condition. Produced automatically by chrombpnet pipeline.
  # Used as -bm input to pred_bw — not the original bias.h5 from phase 1.

  chrombpnet_model="${output_dir}/models/${cond_name}/chrombpnet/models/chrombpnet.h5"
  # chrombpnet_model: the full combined model (TF + bias). Used as -cm input
  # to pred_bw. Produces bias-uncorrected predictions comparable to observed ATAC.

  predictions_dir="${output_dir}/predictions/${cond_name}"
  # predictions_dir: output directory for pred_bw bigwig files.

  predictions_prefix="${predictions_dir}/${cond_name}"
  # predictions_prefix: output prefix for pred_bw. Tool appends suffixes:
  # _bias.bw, _chrombpnet.bw, _chrombpnet_nobias.bw.

  pred_nobias_bw="${predictions_prefix}_chrombpnet_nobias.bw"
  # pred_nobias_bw: TF-only prediction bigwig — primary browser track.
  # Used as skip-logic sentinel: if this exists, pred_bw already ran.
  contribs_dir="${output_dir}/contribs/${cond_name}"
  # contribs_dir: output directory for contribution score files.
  # All five contribs_bw outputs go here.

  contribs_prefix="${contribs_dir}/${cond_name}"
  # contribs_prefix: output prefix passed to chrombpnet contribs_bw via -op.
  # The tool appends suffixes (.counts_scores.h5, .profile_scores.h5, etc.).

  counts_h5="${contribs_prefix}.counts_scores.h5"
  # counts_h5: contribution scores for the counts head — primary MoDISco input.

  profile_h5="${contribs_prefix}.profile_scores.h5"
  # profile_h5: contribution scores for the profile head — secondary MoDISco input.

  modisco_counts_dir="${output_dir}/modisco/${cond_name}/counts"
  # modisco_counts_dir: output directory for counts head MoDISco results.

  modisco_profile_dir="${output_dir}/modisco/${cond_name}/profile"
  # modisco_profile_dir: output directory for profile head MoDISco results.

  modisco_counts_h5="${modisco_counts_dir}/modisco_counts.h5"
  # modisco_counts_h5: TFModisco-lite output file for counts head.

  modisco_profile_h5="${modisco_profile_dir}/modisco_profile.h5"
  # modisco_profile_h5: TFModisco-lite output file for profile head.

  modisco_counts_report_dir="${modisco_counts_dir}/report"
  # modisco_counts_report_dir: directory for counts head HTML report.

  modisco_profile_report_dir="${modisco_profile_dir}/report"
  # modisco_profile_report_dir: directory for profile head HTML report.

  # ── Verify required inputs for this condition ─────────────────────────────
  for f in "${nobias_model}" "${filtered_peaks}"; do
    if [[ ! -f "${f}" || ! -s "${f}" ]]; then
      echo "ERROR: required input not found or empty for ${cond_name}: ${f}" >&2
      echo "       Ensure phase 2 (chrombpnet training) completed successfully." >&2
      exit 1
    fi
  done
  echo "  All inputs verified for ${cond_name}."

  # ── Create output directories for this condition ──────────────────────────
  mkdir -p "${contribs_dir}"
  # mkdir -p: create contribs output directory. No error if already exists.

  mkdir -p "${predictions_dir}"
  # mkdir -p: create predictions output directory for pred_bw bigwigs.

  mkdir -p "${modisco_counts_dir}"
  # mkdir -p: create counts MoDISco output directory.

  mkdir -p "${modisco_profile_dir}"
  # mkdir -p: create profile MoDISco output directory.

  mkdir -p "${modisco_counts_report_dir}"
  # mkdir -p: create counts report directory.

  mkdir -p "${modisco_profile_report_dir}"
  # mkdir -p: create profile report directory.

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 9B-PRE: subsample peaks for contribs_bw (if sample_peaks=true)
  # ════════════════════════════════════════════════════════════════════════════
  # We decide here which peak file contribs_bw will use as its -r input.
  # pred_bw (Step 9A) always uses the full filtered peaks — subsampling does
  # not apply to pred_bw because it is fast (~4h even for 735k peaks) and
  # we want genome-wide prediction tracks at all peak loci.
  # contribs_bw (Step 9B) uses either the full filtered peaks or the
  # subsampled bed file, depending on sample_peaks. The subsampled file is
  # saved to disk with skip logic so it is only generated once per condition.

  subsample_bed="${subsample_dir}/${cond_name}_peaks_subsample.bed"
  # subsample_bed: path where the subsampled peak bed file for this condition
  # will be written. Named per-condition so all 6 HCMEC conditions' files coexist.

  if [[ "${sample_peaks}" == "true" ]]; then

    if [[ -f "${subsample_bed}" && -s "${subsample_bed}" ]]; then
      log_progress "  SKIP peak subsampling: subsample bed already exists for ${cond_name}."
      echo "    ${subsample_bed} ($(wc -l < "${subsample_bed}") peaks)"
      # wc -l: count lines in the existing subsample file for confirmation.
    else
      log_progress "  STEP 9B-PRE STARTED: subsampling ${n_subsample_peaks} peaks for ${cond_name}."

      # tool contract ──────────────────────────────────────────────────────────
      #   tool    : bedtools sample (bedtools 2.31.1, atac_env_1)
      #   purpose : randomly subsample n_subsample_peaks rows from the filtered
      #             narrowPeak file, producing a BED file used as the -r input
      #             to contribs_bw. Random subsampling with a fixed seed ensures
      #             reproducibility across runs and preserves the proportional
      #             representation of all peak types (promoter, enhancer, distal)
      #             as they appear in the full filtered peak set. This is the
      #             statistically correct approach — the subsample is a miniature
      #             of the full peak universe the model was trained on.
      #   input   : ${filtered_peaks} — full 10-col narrowPeak for this condition.
      #   output  : ${subsample_bed} — subsampled bed file, n_subsample_peaks rows.
      #   flags   :
      #     -i    : input file. Accepts BED or narrowPeak formats.
      #     -n    : number of records to sample. Applied without replacement.
      #             If n exceeds the total number of records, all records are
      #             returned and a warning is emitted — not an error.
      #     -seed : random seed for reproducibility. Fixed at ${subsample_seed}
      #             so identical subsample files are produced on every run.
      #   assumes : ${filtered_peaks} exists and is non-empty (verified above).
      #             bedtools_bin points to the full absolute path of bedtools 2.31.1.
      # ────────────────────────────────────────────────────────────────────────
      "${bedtools_bin}" sample \
        -i    "${filtered_peaks}" \
        -n    "${n_subsample_peaks}" \
        -seed "${subsample_seed}" \
        > "${subsample_bed}"
      # -i    : input narrowPeak file — full filtered peak set for this condition.
      # -n    : sample exactly n_subsample_peaks peaks without replacement.
      # -seed : fixed random seed — ensures identical subsample on every run.
      # >     : redirect stdout (sampled rows) to the output bed file.

      # ── Verify subsample output ────────────────────────────────────────────
      if [[ ! -f "${subsample_bed}" || ! -s "${subsample_bed}" ]]; then
        echo "ERROR: subsample bed not produced for ${cond_name}." >&2
        echo "       Expected at: ${subsample_bed}" >&2
        exit 1
      fi

      n_sampled=$(wc -l < "${subsample_bed}")
      # n_sampled: actual number of peaks in the subsample file for ${cond_name}.
      # wc -l: count lines — one peak per line.
      # < redirect: feed file to wc without printing filename in output.
      # This variable is scoped to the current loop iteration — each condition
      # gets its own count from its own subsample file.

      if [[ "${n_sampled}" -eq 0 ]]; then
        # -eq 0: subsample file exists but is completely empty — real error.
        # bedtools sample would never produce zero rows from a non-empty input,
        # so this indicates a tool failure or filesystem write problem.
        echo "ERROR: subsample bed is empty for ${cond_name} — bedtools sample failed." >&2
        echo "       Expected ${n_subsample_peaks} peaks at: ${subsample_bed}" >&2
        exit 1
      elif [[ "${n_sampled}" -lt "${n_subsample_peaks}" ]]; then
        # -lt: observed fewer peaks than requested — not an error.
        # bedtools sample returns all available peaks when the input has fewer
        # rows than -n requests. This is expected behaviour for small peak sets.
        printf "  Peak subsampling [%s]: Expected %d | Observed: %d | WARNING — peak set smaller than n_subsample_peaks; all peaks used.\n" \
          "${cond_name}" "${n_subsample_peaks}" "${n_sampled}"
        # Print per-condition label so the warning is unambiguously tied to
        # this condition and not confused with another condition's check.
      else
        # n_sampled == n_subsample_peaks: exactly the requested number sampled.
        printf "  Peak subsampling [%s]: Expected %d | Observed: %d | OK\n" \
          "${cond_name}" "${n_subsample_peaks}" "${n_sampled}"
      fi

      log_progress "  STEP 9B-PRE COMPLETE: subsample bed written for ${cond_name}: ${subsample_bed}."
    fi

    contribs_peaks="${subsample_bed}"
    # contribs_peaks: set to the subsampled bed file — used as -r in contribs_bw.

  else

    contribs_peaks="${filtered_peaks}"
    # contribs_peaks: set to the full filtered peaks — contribs_bw runs on all peaks.
    # Only use this when wall time is not a constraint (see SUBSAMPLING NOTE in header).

  fi
  echo ""

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 9A: chrombpnet pred_bw — generate prediction bigwigs
  # ════════════════════════════════════════════════════════════════════════════

  # We skip pred_bw if the primary output bigwig already exists and is non-empty.
  # We use the _chrombpnet_nobias.bw as the sentinel — it is the last file
  # written by pred_bw and its presence confirms the full step completed.
  if [[ -f "${pred_nobias_bw}" && -s "${pred_nobias_bw}" ]]; then
    log_progress "  SKIP pred_bw: prediction bigwigs already exist for ${cond_name}."
    echo "    ${pred_nobias_bw}"
  else
    log_progress "  STEP 9A STARTED: chrombpnet pred_bw for ${cond_name}."

    # tool contract ────────────────────────────────────────────────────────────
    #   tool    : chrombpnet pred_bw (inside apptainer container)
    #   purpose : generate genome-wide accessibility prediction bigwigs from
    #             all three model files for this condition. Produces three
    #             bigwigs capturing different aspects of the model's predictions:
    #             bias-only (technical artifact baseline), full model (comparable
    #             to observed ATAC), and TF-only nobias (bias-corrected, reflects
    #             true TF-driven accessibility). Primary use: browser visualization
    #             and direct treatment vs control accessibility comparison.
    #   input   : three model h5 files, filtered peaks (10-col narrowPeak),
    #             genome FASTA, chrom.sizes.
    #   output  : {prefix}_bias.bw              — bias model predictions
    #             {prefix}_chrombpnet.bw         — full model (bias-uncorrected)
    #             {prefix}_chrombpnet_nobias.bw  — TF-only (bias-corrected)
    #             {prefix}_*_preds.bed           — filtered regions per model
    #   flags   :
    #     -bm : path to bias_model_scaled.h5 — the Tn5 bias model rescaled to
    #           this condition's signal range. Produced by chrombpnet pipeline.
    #           NOTE: use bias_model_scaled.h5 from chrombpnet/models/, NOT
    #           the original bias.h5 from phase 1 — the scaled version is
    #           calibrated to this condition's accessibility dynamic range.
    #     -cm : path to chrombpnet.h5 — full combined model (TF + bias).
    #           Produces bias-uncorrected predictions comparable to observed ATAC.
    #     -cmb: path to chrombpnet_nobias.h5 — TF-only model.
    #           Produces bias-corrected predictions reflecting TF footprints.
    #           This is the primary track for biological interpretation.
    #     -r  : 10-column narrowPeak regions file. Predictions are generated
    #           for each peak region, centered at start (col 2) + summit (col 10).
    #           Regions that cannot be expanded to 2114bp without overflowing
    #           chromosome boundaries are silently filtered and reported in
    #           the _preds.bed output files.
    #     -g  : genome FASTA for sequence extraction.
    #     -c  : standard 24-chrom chrom.sizes. No BAM involved — chrEBV not needed.
    #     -op : output prefix. Directory component must already exist.
    #   assumes : GPU available via --nv (optional but faster).
    #             /fast mounted via --bind /fast:/fast.
    # ──────────────────────────────────────────────────────────────────────────
    apptainer exec \
      --nv \
      --bind /fast:/fast \
      "${container_sif}" \
      chrombpnet pred_bw \
        -bm  "${bias_model_scaled}" \
        -cm  "${chrombpnet_model}" \
        -cmb "${nobias_model}" \
        -r   "${filtered_peaks}" \
        -g   "${genome_fa}" \
        -c   "${chrom_sizes}" \
        -op  "${predictions_prefix}" \
    < /dev/null
    # < /dev/null : explicitly redirect apptainer's stdin from /dev/null.
    #               Without this, apptainer reads from the while loop's file
    #               descriptor during container initialization, consuming part
    #               of the TSV and causing one extra empty loop iteration with
    #               cond_name="" after the real condition completes.
    #               Rule: always redirect stdin to /dev/null for any tool called
    #               inside a while read loop that does not explicitly need stdin.
        
    # --nv           : pass GPU hardware into container — speeds up inference.
    # --bind /fast:/fast : mount /fast so all model files and output dir accessible.
    # -bm  : bias_model_scaled.h5 from chrombpnet/models/ for this condition.
    # -cm  : chrombpnet.h5 — full combined model.
    # -cmb : chrombpnet_nobias.h5 — TF-only model (primary output).
    # -r   : filtered peaks narrowPeak file — defines prediction regions.
    # -c   : standard chrom.sizes — no BAM, no chrEBV needed here.
    # -op  : output prefix including directory — tool appends _bias.bw etc.

    # ── Verify primary output was produced ───────────────────────────────────
    if [[ ! -f "${pred_nobias_bw}" || ! -s "${pred_nobias_bw}" ]]; then
      echo "ERROR: chrombpnet_nobias prediction bigwig not produced for ${cond_name}." >&2
      echo "       Expected at: ${pred_nobias_bw}" >&2
      echo "       Check pred_bw log above for errors." >&2
      exit 1
    fi
    echo "  OK: prediction bigwigs written for ${cond_name}:"
    ls -lh "${predictions_dir}/"*.bw 2>/dev/null \
      | awk '{print "    " $5 " — " $9}'
    # ls -lh : list all bigwig files produced in the predictions directory.
    # awk    : reformat output to show size and filename only, indented.

    log_progress "  STEP 9A COMPLETE: pred_bw done for ${cond_name}."
  fi
  echo ""

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 9B: chrombpnet contribs_bw — compute contribution scores on all peaks
  # ════════════════════════════════════════════════════════════════════════════

  # We skip contribs_bw if both output h5 files already exist and are non-empty.
  # Both must exist because MoDISco needs both heads downstream.
  if [[ -f "${counts_h5}" && -s "${counts_h5}" && \
        -f "${profile_h5}" && -s "${profile_h5}" ]]; then
    log_progress "  SKIP contribs_bw: both h5 files already exist for ${cond_name}."
    echo "    ${counts_h5}"
    echo "    ${profile_h5}"
  else
    log_progress "  STEP 9B STARTED: chrombpnet contribs_bw for ${cond_name}."

    # tool contract ────────────────────────────────────────────────────────────
    #   tool    : chrombpnet contribs_bw (inside apptainer container)
    #   purpose : compute per-position DeepSHAP contribution scores for all
    #             peaks using the trained chrombpnet_nobias.h5 model. For each
    #             peak, a 2114bp sequence window centered on the summit is fed
    #             to the model; DeepSHAP attributes model predictions back to
    #             individual nucleotide positions. The resulting scores identify
    #             which sequence positions drive accessibility predictions —
    #             i.e., TF binding sites. These scores are the input to MoDISco.
    #   input   : chrombpnet_nobias.h5 model, filtered peaks (10-col narrowPeak),
    #             genome FASTA, chrom.sizes.
    #   output  : .counts_scores.h5, .profile_scores.h5 (DeepSHAP scores),
    #             .counts_scores.bw, .profile_scores.bw (browser bigwigs),
    #             .interpreted_regions.bed (peaks successfully processed).
    #   flags   :
    #     -m  : path to chrombpnet_nobias.h5. Must be the nobias model —
    #           not chrombpnet.h5 — so contribution scores reflect TF binding
    #           grammar rather than combined TF + bias signal.
    #     -r  : 10-column narrowPeak file. Sequences are extracted centered at
    #           start (col 2) + summit offset (col 10) for each peak.
    #     -g  : genome FASTA. Used to extract the 2114bp DNA sequence for each
    #           peak window that is fed to the model.
    #     -c  : chromosome sizes file. Used for coordinate validation.
    #           Standard 24-chrom file is correct here — no BAM is involved,
    #           so the chrEBV contig issue that affects bias/chrombpnet training
    #           does not apply.
    #     -op : output prefix. All output files will use this prefix.
    #           The directory component of the prefix must already exist.
    #     -pc : which model head(s) to compute contributions for.
    #           "counts profile" runs both heads (wiki default).
    #           counts head: contribution to total accessibility count.
    #           profile head: contribution to accessibility profile shape.
    #           Both are run because they capture complementary TF biology.
    #   assumes : GPU available via --nv; /fast mounted via --bind.
    #             Peak regions can be expanded to 2114bp without overflowing
    #             chromosome boundaries — peaks near contig ends are silently
    #             dropped and reported in .interpreted_regions.bed.
    # ──────────────────────────────────────────────────────────────────────────
    apptainer exec \
      --nv \
      --bind /fast:/fast \
      "${container_sif}" \
      chrombpnet contribs_bw \
        -m  "${nobias_model}" \
        -r  "${contribs_peaks}" \
        -g  "${genome_fa}" \
        -c  "${chrom_sizes}" \
        -op "${contribs_prefix}" \
        -pc counts profile \
      < /dev/null
    # < /dev/null : explicitly redirect apptainer's stdin from /dev/null.
    #               Without this, apptainer reads from the while loop's file
    #               descriptor during container initialization, consuming part
    #               of the TSV and causing one extra empty loop iteration with
    #               cond_name="" after the real condition completes.
    #               Rule: always redirect stdin to /dev/null for any tool called
    #               inside a while read loop that does not explicitly need stdin.
    # --nv: pass GPU hardware into the container for DeepSHAP computation.
    # --bind /fast:/fast: mount /fast so model, peaks, genome, and output
    #   directory are all accessible inside the container.
    # -r  : peak regions file. Set to contribs_peaks — either the subsampled
    #       bed file (if sample_peaks=true) or the full filtered narrowPeak
    #       (if sample_peaks=false). See STEP 9B-PRE above.
    # -pc counts profile: compute scores for both model heads in one pass.

    # ── Verify both contribution score h5 files were produced ───────────────
    if [[ ! -f "${counts_h5}" || ! -s "${counts_h5}" ]]; then
      echo "ERROR: counts_scores.h5 not produced for ${cond_name}." >&2
      echo "       Expected at: ${counts_h5}" >&2
      exit 1
    fi
    echo "  OK: counts_scores.h5 written: $(du -sh "${counts_h5}" | cut -f1)"

    if [[ ! -f "${profile_h5}" || ! -s "${profile_h5}" ]]; then
      echo "ERROR: profile_scores.h5 not produced for ${cond_name}." >&2
      echo "       Expected at: ${profile_h5}" >&2
      exit 1
    fi
    echo "  OK: profile_scores.h5 written: $(du -sh "${profile_h5}" | cut -f1)"

    log_progress "  STEP 9B COMPLETE: contribs_bw done for ${cond_name}."
  fi
  echo ""

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 9C: modisco motifs on counts head
  # ════════════════════════════════════════════════════════════════════════════

  if [[ -f "${modisco_counts_h5}" && -s "${modisco_counts_h5}" ]]; then
    log_progress "  SKIP modisco motifs (counts): already exists for ${cond_name}."
    echo "    ${modisco_counts_h5}"
  else
    log_progress "  STEP 9C STARTED: modisco motifs (counts head) for ${cond_name}."

    # tool contract ────────────────────────────────────────────────────────────
    #   tool    : modisco motifs (modisco-lite 2.0.7, inside apptainer container)
    #   purpose : discover de novo TF binding motifs by clustering seqlets —
    #             short sequence spans with high absolute contribution score.
    #             Seqlets are extracted from the DeepSHAP contribution scores,
    #             grouped by similarity into patterns (motifs), and the resulting
    #             patterns represent recurring TF binding sequence grammars.
    #             Running on the counts head captures TF influence on total
    #             chromatin accessibility — the primary analysis head.
    #   input   : ${counts_h5} — legacy h5py file containing one-hot encoded
    #             sequences and hypothetical contribution scores from contribs_bw.
    #   output  : ${modisco_counts_h5} — h5 file containing discovered motifs
    #             (pos_patterns/ and neg_patterns/ groups with seqlet data).
    #   flags   :
    #     -i : input h5py file. The legacy h5py format produced by chrombpnet
    #          contribs_bw contains both the one-hot sequences and shap scores
    #          in a single file. This is the -i (--h5py) interface, not the
    #          newer -s/-a split-file interface.
    #     -n : maximum seqlets per metacluster. Wiki recommendation for full
    #          analysis is 1,000,000. The chrombpnet pipeline QC uses only a
    #          30,000-peak subset — that is a quick check, not a full analysis.
    #     -o : output h5 file path.
    #     -v : verbose output. Shows progress during long runs.
    #   assumes : /fast mounted via --bind. GPU not required for modisco.
    # ──────────────────────────────────────────────────────────────────────────
    apptainer exec \
      --nv \
      --bind /fast:/fast \
      "${container_sif}" \
      modisco motifs \
        -i "${counts_h5}" \
        -n 1000000 \
        -o "${modisco_counts_h5}" \
        -v \
        < /dev/null
        # < /dev/null : explicitly redirect apptainer's stdin from /dev/null.
        #               Without this, apptainer reads from the while loop's file
        #               descriptor during container initialization, consuming part
        #               of the TSV and causing one extra empty loop iteration with
        #               cond_name="" after the real condition completes.
        #               Rule: always redirect stdin to /dev/null for any tool called
        #               inside a while read loop that does not explicitly need stdin.
        
    # -i: legacy h5py input file containing sequences and contribution scores.
    # -n 1000000: 1 million seqlets per metacluster — wiki recommendation.
    # -o: output h5 file for discovered motif patterns.
    # -v: verbose — shows seqlet extraction and clustering progress.

    if [[ ! -f "${modisco_counts_h5}" || ! -s "${modisco_counts_h5}" ]]; then
      echo "ERROR: modisco_counts.h5 not produced for ${cond_name}." >&2
      echo "       Expected at: ${modisco_counts_h5}" >&2
      exit 1
    fi
    echo "  OK: modisco_counts.h5 written: $(du -sh "${modisco_counts_h5}" | cut -f1)"
    log_progress "  STEP 9C COMPLETE: modisco motifs (counts) done for ${cond_name}."
  fi
  echo ""

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 9D: modisco motifs on profile head
  # ════════════════════════════════════════════════════════════════════════════

  if [[ -f "${modisco_profile_h5}" && -s "${modisco_profile_h5}" ]]; then
    log_progress "  SKIP modisco motifs (profile): already exists for ${cond_name}."
    echo "    ${modisco_profile_h5}"
  else
    log_progress "  STEP 9D STARTED: modisco motifs (profile head) for ${cond_name}."

    # tool contract ────────────────────────────────────────────────────────────
    #   tool    : modisco motifs (modisco-lite 2.0.7, inside apptainer container)
    #   purpose : discover de novo TF binding motifs from the profile head
    #             contribution scores. The profile head captures TF influence
    #             on the shape of the accessibility profile — complementary to
    #             the counts head. Profile-head motifs often show cleaner
    #             footprinting signal at nucleosome-depleted TF binding sites.
    #   input   : ${profile_h5} — legacy h5py file for the profile head.
    #   output  : ${modisco_profile_h5} — motifs discovered from profile scores.
    #   flags   : same as Step 9B — see counts head contract above for details.
    #   notes   : primary analysis is on counts head (Step 9B). Profile head
    #             provides complementary information and should be inspected
    #             alongside counts but is not the primary analysis output.
    # ──────────────────────────────────────────────────────────────────────────
    apptainer exec \
      --nv \
      --bind /fast:/fast \
      "${container_sif}" \
      modisco motifs \
        -i "${profile_h5}" \
        -n 1000000 \
        -o "${modisco_profile_h5}" \
        -v \
      < /dev/null
    # < /dev/null : explicitly redirect apptainer's stdin from /dev/null.
    #               Without this, apptainer reads from the while loop's file
    #               descriptor during container initialization, consuming part
    #               of the TSV and causing one extra empty loop iteration with
    #               cond_name="" after the real condition completes.
    #               Rule: always redirect stdin to /dev/null for any tool called
    #               inside a while read loop that does not explicitly need stdin.
    # -i: profile head h5py input file.
    # -n 1000000: same seqlet limit as counts head for methodological consistency.
    # -v: verbose output.

    if [[ ! -f "${modisco_profile_h5}" || ! -s "${modisco_profile_h5}" ]]; then
      echo "ERROR: modisco_profile.h5 not produced for ${cond_name}." >&2
      echo "       Expected at: ${modisco_profile_h5}" >&2
      exit 1
    fi
    echo "  OK: modisco_profile.h5 written: $(du -sh "${modisco_profile_h5}" | cut -f1)"
    log_progress "  STEP 9D COMPLETE: modisco motifs (profile) done for ${cond_name}."
  fi
  echo ""

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 9E: modisco report for counts head
  # ════════════════════════════════════════════════════════════════════════════

  counts_report_html="${modisco_counts_report_dir}/motifs.html"
  # counts_report_html: expected HTML report output from modisco report.

  if [[ -f "${counts_report_html}" && -s "${counts_report_html}" ]]; then
    log_progress "  SKIP modisco report (counts): already exists for ${cond_name}."
    echo "    ${counts_report_html}"
  else
    log_progress "  STEP 9E STARTED: modisco report (counts head) for ${cond_name}."

    # tool contract ────────────────────────────────────────────────────────────
    #   tool    : modisco report (modisco-lite 2.0.7, inside apptainer container)
    #   purpose : generate an HTML motif report comparing each discovered pattern
    #             against known TF motifs using TOMTOM. For each MoDISco pattern,
    #             TOMTOM finds the top matching TF motif from the MEME database,
    #             enabling biological annotation of discovered sequence patterns.
    #   input   : ${modisco_counts_h5} — MoDISco output from Step 9B.
    #             ${meme_db} — ChromBPNet-bundled MEME motif database.
    #   output  : ${modisco_counts_report_dir}/motifs.html — HTML report.
    #             ${modisco_counts_report_dir}/*.png — motif logo images.
    #   flags   :
    #     -i : input MoDISco h5 file from modisco motifs.
    #     -o : output directory for the HTML report and associated images.
    #     -s : suffix/prefix for image file paths within the HTML report.
    #          Set equal to the output directory so images resolve correctly
    #          when the HTML is opened from that directory.
    #     -m : MEME motif database file for TOMTOM matching.
    #          We use the ChromBPNet-bundled motifs.meme.txt (path inside
    #          container) — the same database used by chrombpnet pipeline QC.
    #          This includes both TF motifs and enzyme bias motifs, enabling
    #          detection of residual Tn5 bias in the MoDISco output if present.
    # ──────────────────────────────────────────────────────────────────────────
    apptainer exec \
      --nv \
      --bind /fast:/fast \
      "${container_sif}" \
      modisco report \
        -i "${modisco_counts_h5}" \
        -o "${modisco_counts_report_dir}" \
        -s "${modisco_counts_report_dir}" \
        -m "${meme_db}" \
      < /dev/null
    # < /dev/null : explicitly redirect apptainer's stdin from /dev/null.
    #               Without this, apptainer reads from the while loop's file
    #               descriptor during container initialization, consuming part
    #               of the TSV and causing one extra empty loop iteration with
    #               cond_name="" after the real condition completes.
    #               Rule: always redirect stdin to /dev/null for any tool called
    #               inside a while read loop that does not explicitly need stdin.
    # -i: MoDISco output h5 file from Step 9B.
    # -o: output directory where motifs.html and image files are written.
    # -s: image suffix path; equal to -o so images resolve in the HTML file.
    # -m: MEME database path inside the container.

    if [[ ! -f "${counts_report_html}" ]]; then
      echo "  WARN: modisco report (counts) HTML not produced for ${cond_name}." >&2
      echo "        Report generation may have failed. MoDISco h5 is still valid." >&2
    else
      echo "  OK: counts head report written: ${counts_report_html}"
      echo "  !! REMINDER: inspect this report — primary analysis output."
    fi
    log_progress "  STEP 9E COMPLETE: modisco report (counts) done for ${cond_name}."
  fi
  echo ""

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 9F: modisco report for profile head
  # ════════════════════════════════════════════════════════════════════════════

  profile_report_html="${modisco_profile_report_dir}/motifs.html"
  # profile_report_html: expected HTML report output for the profile head.

  if [[ -f "${profile_report_html}" && -s "${profile_report_html}" ]]; then
    log_progress "  SKIP modisco report (profile): already exists for ${cond_name}."
    echo "    ${profile_report_html}"
  else
    log_progress "  STEP 9F STARTED: modisco report (profile head) for ${cond_name}."

    # tool contract ────────────────────────────────────────────────────────────
    #   tool    : modisco report (modisco-lite 2.0.7, inside apptainer container)
    #   purpose : generate HTML motif report for the profile head MoDISco output.
    #             Same procedure as Step 9D but applied to the profile head.
    #             Profile head motifs often show cleaner footprinting signal
    #             and complement the counts head analysis.
    #   flags   : same as Step 9D — see counts head contract above for details.
    # ──────────────────────────────────────────────────────────────────────────
    apptainer exec \
      --nv \
      --bind /fast:/fast \
      "${container_sif}" \
      modisco report \
        -i "${modisco_profile_h5}" \
        -o "${modisco_profile_report_dir}" \
        -s "${modisco_profile_report_dir}" \
        -m "${meme_db}" \
      < /dev/null
    # < /dev/null : explicitly redirect apptainer's stdin from /dev/null.
    #               Without this, apptainer reads from the while loop's file
    #               descriptor during container initialization, consuming part
    #               of the TSV and causing one extra empty loop iteration with
    #               cond_name="" after the real condition completes.
    #               Rule: always redirect stdin to /dev/null for any tool called
    #               inside a while read loop that does not explicitly need stdin.
    # -i: profile head MoDISco h5 from Step 9C.
    # -o/-s: profile report directory.
    # -m: same MEME database as counts head report.

    if [[ ! -f "${profile_report_html}" ]]; then
      echo "  WARN: modisco report (profile) HTML not produced for ${cond_name}." >&2
      echo "        Report generation may have failed. MoDISco h5 is still valid." >&2
    else
      echo "  OK: profile head report written: ${profile_report_html}"
    fi
    log_progress "  STEP 9F COMPLETE: modisco report (profile) done for ${cond_name}."
  fi

  log_progress "COMPLETE: all MoDISco steps done for ${cond_name}."
  echo ""
  echo "────────────────────────────────────────────────────────────────────────"
  echo ""

done < "${conditions_tsv}"

# ── Final verification ────────────────────────────────────────────────────────
echo "── MoDISco summary ──────────────────────────────────────────────────────"

n_expected=$(tail -n +2 "${conditions_tsv}" | wc -l)
# n_expected: number of conditions from TSV — not hardcoded.
# tail -n +2 : skip header line.
# wc -l      : count data rows — one per condition.

n_pred_bw=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      echo "${output_dir}/predictions/${cond}/${cond}_chrombpnet_nobias.bw"
    done \
  | xargs -I{} bash -c '[[ -f "{}" && -s "{}" ]] && echo 1 || true' \
  | wc -l
  # Counts conditions with a non-empty _chrombpnet_nobias.bw prediction bigwig.
  # Scoped to conditions_tsv only — never counts the files of other conditions.
)

n_counts_h5=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      echo "${output_dir}/contribs/${cond}/${cond}.counts_scores.h5"
    done \
  | xargs -I{} bash -c '[[ -f "{}" && -s "{}" ]] && echo 1 || true' \
  | wc -l
  # Counts conditions with a non-empty counts_scores.h5 contribution file.
  # Scoped to conditions_tsv — avoids counting files from other conditions.
)

n_profile_h5=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      echo "${output_dir}/contribs/${cond}/${cond}.profile_scores.h5"
    done \
  | xargs -I{} bash -c '[[ -f "{}" && -s "{}" ]] && echo 1 || true' \
  | wc -l
  # Counts conditions with a non-empty profile_scores.h5 contribution file.
)

n_modisco_counts=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      echo "${output_dir}/modisco/${cond}/counts/modisco_counts.h5"
    done \
  | xargs -I{} bash -c '[[ -f "{}" && -s "{}" ]] && echo 1 || true' \
  | wc -l
  # Counts conditions with a non-empty modisco_counts.h5 output file.
)

n_modisco_profile=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      echo "${output_dir}/modisco/${cond}/profile/modisco_profile.h5"
    done \
  | xargs -I{} bash -c '[[ -f "{}" && -s "{}" ]] && echo 1 || true' \
  | wc -l
  # Counts conditions with a non-empty modisco_profile.h5 output file.
)

n_counts_reports=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      echo "${output_dir}/modisco/${cond}/counts/report/motifs.html"
    done \
  | xargs -I{} bash -c '[[ -f "{}" ]] && echo 1 || true' \
  | wc -l
  # Counts conditions with a counts head modisco HTML report.
)

n_profile_reports=$(
  tail -n +2 "${conditions_tsv}" | cut -f1 \
  | while read -r cond; do
      echo "${output_dir}/modisco/${cond}/profile/report/motifs.html"
    done \
  | xargs -I{} bash -c '[[ -f "{}" ]] && echo 1 || true' \
  | wc -l
  # Counts conditions with a profile head modisco HTML report.
)

printf "Prediction bigwigs (nobias) : Expected %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_pred_bw}" \
  "$( [[ "${n_pred_bw}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

printf "Counts score h5 files    : Expected %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_counts_h5}" \
  "$( [[ "${n_counts_h5}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

printf "Profile score h5 files   : Expected %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_profile_h5}" \
  "$( [[ "${n_profile_h5}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

printf "MoDISco counts h5 files  : Expected %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_modisco_counts}" \
  "$( [[ "${n_modisco_counts}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

printf "MoDISco profile h5 files : Expected %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_modisco_profile}" \
  "$( [[ "${n_modisco_profile}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

printf "Counts HTML reports      : Expected %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_counts_reports}" \
  "$( [[ "${n_counts_reports}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

printf "Profile HTML reports     : Expected %d | Observed: %d | %s\n" \
  "${n_expected}" "${n_profile_reports}" \
  "$( [[ "${n_profile_reports}" -eq "${n_expected}" ]] && echo "OK" || echo "MISMATCH — investigate" )"

if [[ "${n_modisco_counts}" -ne "${n_expected}" ]]; then
  echo "ERROR: not all MoDISco counts models were produced. Check errors above." >&2
  exit 1
fi

echo ""
log_progress "09_modisco.sh: MoDISco complete for all conditions."
