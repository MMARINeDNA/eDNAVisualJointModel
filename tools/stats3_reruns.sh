#!/usr/bin/env bash
# =============================================================================
# stats3_reruns.sh
#
# Runs the 35N re-runs (ROADMAP_2026-10-06, 6.0; ROADMAP_2026-10-21, section 3)
# as jobs in one tmux session, one window
# per job. Every job runs under nice from the repo root (HSGP4eDNA jobs from
# the submodule) and logs to logs/<job>.log. See notes/stats3_guide.md.
#
#   tools/stats3_reruns.sh list            stages, jobs and cores
#   tools/stats3_reruns.sh stage <1-5>     launch every job in a stage
#   tools/stats3_reruns.sh launch <job>    launch one job
#   tools/stats3_reruns.sh run <job>       run one job in this shell
#   tools/stats3_reruns.sh status          last line of every log
#
# Env: SESSION (tmux session name, default "reruns"), NICE (default 10),
#      CMP_SEEDS (joint-comparison seeds for stage 3, default "2 3"; e.g.
#      CMP_SEEDS="4 5" tools/stats3_reruns.sh stage 3 for a second wave),
#      CMP_SEA (1: stage 3 runs the sea-state comparison instead: eDNA-only,
#      visual-only, joint and joint_conv on simulate_joint(sea_state = TRUE),
#      fitted with the Beaufort covariate and, for contrast with CMP_NOBFT=1
#      (default), visual-only, joint and joint_conv without it; 16-28 cores
#      per seed), CMP_NOBFT (0: skip the without-covariate contrast, e.g. for
#      seeds 3-5). R/compare_joint.r's defaults apply: NB counts for both
#      cetaceans, non-centred junk noise, adapt_delta 0.9.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT=$PWD
SESSION=${SESSION:-reruns}
NICE=${NICE:-10}
CMP_SEEDS=${CMP_SEEDS:-2 3}
CMP_SEA=${CMP_SEA:-0}
CMP_NOBFT=${CMP_NOBFT:-1}
CMP_MODES="visual edna joint joint_conv"
SEA_MODES="edna visual joint joint_conv"   # the eDNA-only fit ignores sea state, but is on the same data
NOBFT_MODES="visual joint joint_conv"
mkdir -p logs

# Stage 1 must finish first: it rebuilds the real data and compiles the models.
# Stages 2 to 4 only need stage 1; stage 5 needs 3 and 4. Stage 3 is the joint
# comparison: one job per seed in CMP_SEEDS and mode, 4 chains each (16 cores
# per seed; the visual-only job ends after about 30 min).
# expl_edna_real is in no stage: its data are in, but its script
# (docs/explainer/04_fit_edna_real.R) is still the earlier metabarcoding-only
# fit, to be rewritten first (ROADMAP_2026-10-21, section 5 item 7).
STAGE1="prep"
STAGE2="hsgp_nobathy hsgp_bathysp_surface hsgp_bathysp_depthspref hsgp_bathygp_surface
        visual_val visual_val_sea joint_sim"
if [ "$CMP_SEA" = 1 ]; then
  STAGE3=$(for s in $CMP_SEEDS; do
             for m in $SEA_MODES; do printf 'cmpsea_s%s_%s ' "$s" "$m"; done
             if [ "$CMP_NOBFT" = 1 ]; then for m in $NOBFT_MODES; do printf 'cmpseanobft_s%s_%s ' "$s" "$m"; done; fi
           done)
else
  STAGE3=$(for s in $CMP_SEEDS; do for m in $CMP_MODES; do printf 'cmp_s%s_%s ' "$s" "$m"; done; done)
fi
STAGE4="expl_edna_sim expl_visual_sim expl_real_humpback expl_real_pwsd
        expl_real1600_humpback expl_real1600_pwsd"
STAGE5="finish"
# Stage 6: the joint model on the real data (R/fit_joint_real.r), one job per
# mode, 4 cores each; needs only 'compile' (the real objects are tracked)
STAGE6="jreal_edna jreal_visual jreal_joint_conv"

hsgp() { (cd external/HSGP4eDNA && Rscript "$@"); }

# The processed objects were regenerated on the 35N domain on main (#85), so the
# loader should reproduce them; report any difference rather than overwrite.
check_processed() {
  for f in muri_edna muri_visual; do git show "HEAD:data/processed/$f.rds" > "logs/$f.committed.rds"; done
  Rscript -e 'for (f in c("muri_edna", "muri_visual")) {
    r <- all.equal(readRDS(sprintf("logs/%s.committed.rds", f)), readRDS(sprintf("data/processed/%s.rds", f)))
    cat(sprintf("data/processed/%s.rds: %s\n", f,
        if (isTRUE(r)) "matches the committed copy" else paste0("DIFFERS from the committed copy: ", paste(head(r, 5), collapse = "; "))))
  }'
}

job() {
  case "$1" in
    # ---- stage 1: real data, tests, compile every model (about 1 h, 2 cores)
    prep)
      for f in data/qPCR_2019A.rds data/M3_compiled_taxon_table_wide.csv data/Hake_2019_metadata.csv \
               data/SITEINFO_CCE_2018_Pp_Lo_Mn.csv; do
        [ -f "$f" ] || { echo "missing $f: copy it from the Mac (notes/stats3_guide.md, Part 4)"; exit 1; }
      done
      Rscript R/01_load_muri.r
      check_processed
      Rscript R/02_check_muri.r
      Rscript tests/smoke.R
      Rscript tests/visual_detection.R
      hsgp -e 'cmdstanr::cmdstan_model("stan/hsgp_nd.stan", include_paths = "stan/include")' ;;
    # ---- stage 6: the joint model on the real data (4 cores each)
    #      jreal_<mode>_ctcond: the Ct SD bounded at low copies (CT_SD=conditional),
    #      into outputs/joint/real_ctcond, keeping the chain CSVs there
    #      jreal_<mode>_ctmean: also the Ct mean at the copies given detection
    #      (CT_MEAN=conditional, HSGP4eDNA v1.16; notes/late_ct_detections.md),
    #      into outputs/joint/real_ctmean, keeping the chain CSVs there
    #      jreal_<mode>_ctnu: as _ctmean, with Student-t Ct noise, 3 degrees of
    #      freedom (CT_NU=3, HSGP4eDNA v1.17; Shelton et al. 2022), into
    #      outputs/joint/real_ctnu, keeping the chain CSVs there;
    #      jreal_<mode>_ctnu_s<N>: the same with sampler seed N (which also sets
    #      the starting values), into outputs/joint/real_ctnu_s<N>
    #      jreal_edna_mbonly: eDNA only with the field qPCR wells dropped
    #      (EDNA_DATA=mb; metabarcoding only), into outputs/joint/real_mbonly
    #      jreal_<mode>_plates[_s<N>]: as _ctnu, with the per-plate qPCR curves
    #      fixed at the standards-only fit with the same Ct settings
    #      (QPCR_CURVE=plates, HSGP4eDNA v1.18; data/processed/
    #      qpcr_standard_curves_cond_t3.rds from R/fit_qpcr_standards.r with
    #      CT_COND=1 CT_NU=3) and lognormal bottle noise with one spread per
    #      species (BOTTLE_DIST=lognormal BOTTLE_THETA=species), into
    #      outputs/joint/real_plates[_s<N>], keeping the chain CSVs there
    #      jreal_<mode>_plates_bbqm[_s<N>]: the same with bbqm's metabarcoding
    #      read share (MB_PI=KachelEtAl_bbqm) instead of Shelton et al. 2026's
    #      Model B, into outputs/joint/real_plates_bbqm[_s<N>]
    #      jreal_<mode>_plates_nb[_s<N>]: the same with bbqm's mechanistic
    #      overdispersion instead of the fitted curve: negative-binomial
    #      aliquot copies with alpha_cv = 1/sqrt(kappa) estimated and no offset
    #      (MB_PHI=mechanistic MB_NB=estimated MB_BETA0=zero; HSGP4eDNA v1.19),
    #      into outputs/joint/real_plates_nb[_s<N>]
    #      jreal_<mode>_plates_nbc[_s<N>]: as _nb with the junk noise centred
    #      gamma (JUNK_NOISE_DIST=1, HSGP4eDNA's default) instead of non-centred
    #      lognormal, since the junk noise and hake's bottle effects mixed
    #      slowly in _nb, into outputs/joint/real_plates_nbc[_s<N>]
    jreal_edna_mbonly)
      MODES=edna EDNA_DATA=mb OUT=outputs/joint/real_mbonly \
        CSV_DIR=outputs/joint/real_mbonly/csv_edna Rscript R/fit_joint_real.r ;;
    jreal_*)
      [[ $1 =~ ^jreal_(edna|visual|joint|joint_conv)(_ctcond|_ctmean|_ctnu(_s[0-9]+)?|_plates(_bbqm|_nbc|_nb)?(_s[0-9]+)?)?$ ]] ||
        { echo "bad job name $1 (jreal_<edna|visual|joint|joint_conv>[_ctcond|_ctmean|_ctnu[_s<N>]|_plates[_bbqm|_nb|_nbc][_s<N>]])"; exit 2; }
      if [[ ${BASH_REMATCH[2]} == _plates* ]]; then
        local s=${BASH_REMATCH[5]#_s} dir=outputs/joint/real_plates${BASH_REMATCH[4]}${BASH_REMATCH[5]}
        local pi=SheltonEtAl2026_ModelB phi=empirical jn=2
        [ "${BASH_REMATCH[4]}" = _bbqm ] && pi=KachelEtAl_bbqm
        [ "${BASH_REMATCH[4]}" = _nb ] && { phi=mechanistic; pi=KachelEtAl_bbqm; }   # (the mechanistic phi uses bbqm's share whatever MB_PI says)
        [ "${BASH_REMATCH[4]}" = _nbc ] && { phi=mechanistic; pi=KachelEtAl_bbqm; jn=1; }
        MODES=${BASH_REMATCH[1]} QPCR_CURVE=plates CT_SD=conditional CT_MEAN=conditional CT_NU=3 \
          BOTTLE_DIST=lognormal BOTTLE_THETA=species MB_PI=$pi MB_PHI=$phi MB_NB=estimated MB_BETA0=zero JUNK_NOISE_DIST=$jn SEED=${s:-42} OUT=$dir \
          CSV_DIR=$dir/csv_${BASH_REMATCH[1]} Rscript R/fit_joint_real.r
      elif [[ ${BASH_REMATCH[2]} == _ctnu* ]]; then
        local s=${BASH_REMATCH[3]#_s} dir=outputs/joint/real_ctnu${BASH_REMATCH[3]}
        MODES=${BASH_REMATCH[1]} CT_SD=conditional CT_MEAN=conditional CT_NU=3 SEED=${s:-42} OUT=$dir \
          CSV_DIR=$dir/csv_${BASH_REMATCH[1]} Rscript R/fit_joint_real.r
      elif [ "${BASH_REMATCH[2]}" = _ctmean ]; then
        MODES=${BASH_REMATCH[1]} CT_SD=conditional CT_MEAN=conditional OUT=outputs/joint/real_ctmean \
          CSV_DIR=outputs/joint/real_ctmean/csv_${BASH_REMATCH[1]} Rscript R/fit_joint_real.r
      elif [ -n "${BASH_REMATCH[2]}" ]; then
        MODES=${BASH_REMATCH[1]} CT_SD=conditional OUT=outputs/joint/real_ctcond \
          CSV_DIR=outputs/joint/real_ctcond/csv_${BASH_REMATCH[1]} Rscript R/fit_joint_real.r
      else
        MODES=${BASH_REMATCH[1]} Rscript R/fit_joint_real.r
      fi ;;
    # ---- maps and predictive checks (2026-10-28)
    # jreal_visual_b1: the real visual-only fit with the hazard-rate shape
    #   bounded at b >= 1, the prediction grid and predictive checks
    jreal_visual_b1)
      MODES=visual OUT=outputs/joint/real_b1 CSV_DIR=outputs/joint/real_b1/csv_visual Rscript R/fit_joint_real.r ;;
    # jreal_prior: the prior predictive on the real data (neither likelihood),
    #   into the same folder, where it is drawn against the visual fit
    jreal_prior)
      MODES=prior OUT=outputs/joint/real_b1 Rscript R/fit_joint_real.r ;;
    # jgq_<mode>[_ctmean]: the grid and predictive checks added to a finished
    #   jreal_<mode>_ctcond (default) or jreal_<mode>_ctmean fit from its chain
    #   CSVs (minutes)
    jgq_*)
      [[ $1 =~ ^jgq_(edna|visual|joint|joint_conv)(_ctcond|_ctmean)?$ ]] ||
        { echo "bad job name $1 (jgq_<edna|visual|joint|joint_conv>[_ctcond|_ctmean])"; exit 2; }
      dir=outputs/joint/real${BASH_REMATCH[2]:-_ctcond}
      MODE=${BASH_REMATCH[1]} CSV_DIR=$dir/csv_${BASH_REMATCH[1]} OUT=$dir Rscript R/gq_joint.r ;;
    # jlatect_<set>: R/check_late_ct.r on the eDNA-only chains of
    #   outputs/joint/real_<set> (per-chain bottle noise and Ct SD; 1 core, minutes)
    jlatect_*)
      [[ $1 =~ ^jlatect_(ctcond|ctmean|ctnu(_s[0-9]+)?)$ ]] ||
        { echo "bad job name $1 (jlatect_<ctcond|ctmean|ctnu[_s<N>]>)"; exit 2; }
      dir=outputs/joint/real_${BASH_REMATCH[1]}
      CSV_DIR=$dir/csv_edna OUT=$dir Rscript R/check_late_ct.r ;;
    # jloo_<set>: PSIS-LOO of the finished fits in outputs/joint/real_<set>
    #   from their chain CSVs, by point and by group (R/loo_joint.r; 4 cores,
    #   minutes to an hour)
    jloo_*)
      [[ $1 =~ ^jloo_(ctcond|ctmean)$ ]] || { echo "bad job name $1 (jloo_<ctcond|ctmean>)"; exit 2; }
      dir=outputs/joint/real_${BASH_REMATCH[1]}
      UNIT=point OUT=$dir Rscript R/loo_joint.r
      UNIT=group OUT=$dir Rscript R/loo_joint.r ;;
    # ctnurec_<data>_fit<fit>[_s<N>]: recovery check of the Student-t Ct noise
    #   on simulated data (R/compare_joint.r, eDNA only): simulate_joint() seed
    #   N (default 1; one sampling depth, so no depth smooth) with a standard
    #   curve per plate and fix A (QPCR_PLATES=1, CT_COND=1), Ct noise <data> (t3: Student-t, 3 degrees of
    #   freedom; norm: normal), fitted with Ct noise <fit>; into
    #   outputs/joint/ctnu_rec_<data>_fit<fit>_s<N> (4 cores, hours)
    ctnurec_*)
      [[ $1 =~ ^ctnurec_(t3|norm)_fit(t3|norm)(_s([0-9]+))?$ ]] ||
        { echo "bad job name $1 (ctnurec_<t3|norm>_fit<t3|norm>[_s<N>])"; exit 2; }
      local nu_sim=0 nu_fit=0 s=${BASH_REMATCH[4]:-1}
      [ "${BASH_REMATCH[1]}" = t3 ] && nu_sim=3
      [ "${BASH_REMATCH[2]}" = t3 ] && nu_fit=3
      MODES=edna SEED=$s QPCR_PLATES=1 CT_COND=1 CT_NU_SIM=$nu_sim CT_NU=$nu_fit \
        OUT=outputs/joint/ctnu_rec_${BASH_REMATCH[1]}_fit${BASH_REMATCH[2]}_s$s Rscript R/compare_joint.r ;;
    # cmpgrid_s1_<mode>: seed 1 (sea state) refitted with the prediction grid
    #   and predictive checks, on the laptop's seed-1 dataset (copy it to
    #   outputs/joint/sim_sea_s1_mac.rds first; the same seed simulates other
    #   data here), into outputs/joint/compare_sea_s1_grid
    cmpgrid_s1_*)
      [[ $1 =~ ^cmpgrid_s1_(edna|visual|joint|joint_conv|prior)$ ]] ||
        { echo "bad job name $1 (cmpgrid_s1_<edna|visual|joint|joint_conv|prior>)"; exit 2; }
      [ -f outputs/joint/sim_sea_s1_mac.rds ] ||
        { echo "outputs/joint/sim_sea_s1_mac.rds missing: copy the laptop's outputs/joint/compare_sea_s1/sim.rds there"; exit 2; }
      SEA_STATE=1 SEED=1 MODES=${BASH_REMATCH[1]} SIM_FILE=outputs/joint/sim_sea_s1_mac.rds \
        OUT=outputs/joint/compare_sea_s1_grid Rscript R/compare_joint.r ;;
    # compile the visual and joint models once (no data needed), before
    # launching jobs that would otherwise all compile them at the same time
    compile)
      Rscript -e 'source("R/fit_joint.r"); source("R/fit_visual.r"); invisible(compile_joint()); invisible(compile_visual()); cat("compiled\n")' ;;
    # ---- stage 2: HSGP4eDNA 2-D validation (3 cores each)
    hsgp_nobathy)
      hsgp R/01_sim_nobathy_surface.r
      hsgp R/03_format_stan_data_gp2d.r
      hsgp R/04_fit_gp2d.r
      hsgp R/05_check_gp2d.r ;;
    hsgp_bathysp_surface|hsgp_bathysp_depthspref|hsgp_bathygp_surface)
      local sc=${1#hsgp_}
      hsgp "R/01_sim_${sc}.r"
      SCENARIO=$sc hsgp R/09_fit_gp2d_bathysp.r ;;
    # ---- stage 2: visual validation (4 cores each), joint simulator (3 cores)
    visual_val)     SEEDS=1:5 Rscript R/validate_visual.r ;;
    visual_val_sea) SEA_STATE=1 SEEDS=1:3 Rscript R/validate_visual.r ;;
    joint_sim)      Rscript R/validate_joint_sim.r ;;
    # ---- stage 3: joint comparison, one job per seed and mode (4 cores each)
    cmp_s*)
      [[ $1 =~ ^cmp_s([0-9]+)_(edna|visual|joint|joint_conv)$ ]] ||
        { echo "bad job name $1 (cmp_s<seed>_<edna|visual|joint|joint_conv>)"; exit 2; }
      SEED=${BASH_REMATCH[1]} MODES=${BASH_REMATCH[2]} Rscript R/compare_joint.r ;;
    # ---- stage 3 with CMP_SEA=1: sea-state comparison, with and without the covariate
    cmpsea_s*|cmpseanobft_s*)
      [[ $1 =~ ^cmpsea(nobft)?_s([0-9]+)_(edna|visual|joint|joint_conv)$ ]] ||
        { echo "bad job name $1 (cmpsea[nobft]_s<seed>_<edna|visual|joint|joint_conv>)"; exit 2; }
      local nobft=${BASH_REMATCH[1]} seed=${BASH_REMATCH[2]} mode=${BASH_REMATCH[3]}
      SEA_STATE=1 SEED=$seed MODES=$mode BFT_SPECIES=${nobft:+none} Rscript R/compare_joint.r ;;
    # ---- stage 4: explainer fits (2-3 cores each; expl_edna_real waits for its script rewrite)
    expl_edna_sim)
      Rscript docs/explainer/01_fit_edna_sim.R
      Rscript docs/explainer/05_fig_simulation.R
      Rscript docs/explainer/06_fig_edna_sim.R ;;
    expl_visual_sim) Rscript docs/explainer/02_fit_visual_sim.R ;;
    expl_real_humpback|expl_real_pwsd)
      SP=${1#expl_real_} Rscript docs/explainer/03_fit_visual_real.R ;;
    expl_real1600_humpback|expl_real1600_pwsd)
      SP=${1#expl_real1600_} M_MAX=1600 TAG=real1600 Rscript docs/explainer/03_fit_visual_real.R ;;
    expl_edna_real)
      Rscript docs/explainer/04_fit_edna_real.R
      Rscript docs/explainer/09_fig_edna_real.R ;;
    # ---- stage 5: comparison tables and the remaining figures (minutes)
    finish)
      # tables and figure for every seed with comparison fits (with sea state:
      # compare_sea_s<seed>, compare_sea_nobft_s<seed>)
      for d in outputs/joint/compare_s[0-9]* outputs/joint/compare_sea_s[0-9]* \
               outputs/joint/compare_sea_nobft_s[0-9]*; do
        [ -d "$d" ] && ls "$d"/fit_*.rds > /dev/null 2>&1 || continue
        b=$(basename "$d"); seed=${b##*_s}
        case "$b" in
          compare_sea_nobft_s*) SEA_STATE=1 BFT_SPECIES=none SEED=$seed MODES= Rscript R/compare_joint.r ;;
          compare_sea_s*)       SEA_STATE=1 SEED=$seed MODES= Rscript R/compare_joint.r ;;
          *)                    SEED=$seed MODES= Rscript R/compare_joint.r ;;
        esac
        cp "$d/compare_joint.png" "docs/figures/joint_${b}.png"
      done
      Rscript docs/explainer/07_fig_visual.R
      Rscript docs/explainer/08_fig_key_choice.R
      Rscript docs/explainer/10_fig_sea_state.R ;;
    *) echo "unknown job: $1 (try: $0 list)" >&2; return 2 ;;
  esac
}

stage_jobs() {
  case "$1" in
    1) echo $STAGE1 ;; 2) echo $STAGE2 ;; 3) echo $STAGE3 ;;
    4) echo $STAGE4 ;; 5) echo $STAGE5 ;; 6) echo $STAGE6 ;;
    *) echo "unknown stage: $1" >&2; return 2 ;;
  esac
}

launch() {
  # "=$SESSION" (exact) and "$SESSION:" (a session, not a window): without them
  # tmux can match the name as a prefix of a window, e.g. session ctnu of window
  # ctnurec_..., and new-window then fails ("index in use")
  tmux has-session -t "=$SESSION" 2>/dev/null || tmux new-session -d -s "$SESSION" -n home
  tmux new-window -d -t "=$SESSION:" -n "$1" "$ROOT/tools/stats3_reruns.sh run $1; exec bash"
  echo "launched $1 (tmux window $SESSION:$1, log logs/$1.log)"
}

case "${1:-list}" in
  run)
    renice -n "$NICE" $$ >/dev/null
    log="logs/$2.log"
    echo "[$(date '+%F %T')] start $2 on $(hostname)" | tee "$log"
    # a fresh process, so set -e stops the job at its first failing step
    if "$ROOT/tools/stats3_reruns.sh" _job "$2" 2>&1 | tee -a "$log"; [ "${PIPESTATUS[0]}" -eq 0 ]; then
      echo "[$(date '+%F %T')] DONE $2" | tee -a "$log"
    else
      echo "[$(date '+%F %T')] FAILED $2" | tee -a "$log"; exit 1
    fi ;;
  _job)   job "$2" ;;
  launch) launch "$2" ;;
  stage)  for j in $(stage_jobs "$2"); do launch "$j"; done ;;
  status)
    for f in logs/*.log; do
      [ -e "$f" ] || { echo "no logs yet"; break; }
      printf '%-26s %s\n' "$(basename "$f" .log)" "$(tail -n 1 "$f" | cut -c1-90)"
    done ;;
  list)
    cat <<EOF
stage 1  (run alone first; ~1 h)                 $STAGE1
         (or, for simulation-only jobs such as stage 3: 'run compile', a few minutes)
stage 2  (~23 cores; hours to ~2 days)           $(echo $STAGE2)
stage 3  (16 cores per seed; ~4-6 h per job)     $(echo $STAGE3)
         seeds from CMP_SEEDS (now "$CMP_SEEDS"); CMP_SEA=1 for the sea-state
         comparison (now CMP_SEA=$CMP_SEA; 24 cores per seed)
stage 4  (~14 cores; hours)                      $(echo $STAGE4)
stage 5  (after 3 and 4; minutes)                $STAGE5
stage 6  (real data; 12 cores; visual ~20 h, eDNA and joint ~37 h on a busy stats3)
                                                 $(echo $STAGE6)
         launch jreal_<mode>_ctcond for the Ct SD bounded at low copies,
         jreal_<mode>_ctnu (also the conditional Ct mean and Student-t Ct
         noise, 3 df; 4 cores, ~a day; jreal_<mode>_ctnu_s<N> with seed N),
         jreal_edna_mbonly for eDNA only without the field qPCR (4 cores, ~a day),
         jreal_<mode>_plates[_s<N>] (as _ctnu with the qPCR curves fixed at the
         standards-only fit and lognormal per-species bottle noise; 4 cores, ~3 days),
         jreal_<mode>_plates_bbqm[_s<N>] (the same with bbqm's read share),
         jreal_<mode>_plates_nb[_s<N>] (with bbqm's negative-binomial mechanistic overdispersion),
         jreal_<mode>_plates_nbc[_s<N>] (the same with centred gamma junk noise)
maps and predictive checks: cmpgrid_s1_<mode> (seed 1 with the grid; 4 cores, 1-28 h),
         jreal_visual_b1 (b >= 1; 4 cores, ~21 h), jreal_prior (4 cores, hours),
         jgq_<mode>[_ctmean] (after jreal_<mode>_ctcond or _ctmean; minutes),
         jloo_<ctcond|ctmean> (after those fits; 4 cores, minutes to an hour),
         jlatect_<ctcond|ctmean|ctnu[_s<N>]> (per-chain late-Ct check; 1 core, minutes)
Student-t recovery on simulated data: ctnurec_<t3|norm>_fit<t3|norm>[_s<N>] (eDNA only; 4 cores, hours)
not in a stage (needs the ROADMAP_2026-10-21 section 5 data): expl_edna_real
EOF
    ;;
  *) echo "usage: $0 list | stage <1-5> | launch <job> | run <job> | status" >&2; exit 2 ;;
esac
