# =============================================================================
# tests/smoke.R
#
# Fast end-to-end check that every model in this repo still compiles, samples,
# and recovers its simulated truth. Run from the repo root before committing
# any change under R/, stan/, or a submodule bump:
#
#   Rscript tests/smoke.R
#
# Small data, small basis, short chains: the thresholds are deliberately loose.
# A failure means "something is broken", not "the model is mis-calibrated";
# the full validation runs (README results table) answer the latter.
#
# Cases:
#   edna    HSGP4eDNA gp2d_bathysp (2-D HSGP + bottom-depth spline) via
#           R/fit_edna.r, on a small bathysp_surface-style simulation
#   visual  stan/hsgp_visual.stan (2-D HSGP + bottom-depth spline, line
#           transects) via R/fit_visual.r, both species of simulate_visual()
#   visual_bft  the same model with the Beaufort sea-state covariate, humpback
#           on simulate_visual(sea_state = TRUE)
#   visual_nb  the same model with negative-binomial segment counts, humpback
#           on clustered sightings (simulate_visual(nb_size = 1))
#   visual_vis the same model with the visibility and Beaufort covariates,
#           humpback on simulate_visual(sea_state = TRUE, visibility = TRUE)
#   joint_sim  simulate_joint() (no fits): one shared field, both formatters
#   joint   stan/hsgp_joint.stan (one field, eDNA + visual likelihoods) via
#           R/fit_joint.r on a small simulate_joint() dataset, with a coarse
#           prediction grid and the predictive-check summaries
#   joint_bft  the joint model with the Beaufort covariate (humpback), on the
#           same dataset with segment sea state
#   joint_edna the joint model with HSGP4eDNA v1.8-v1.10's eDNA options on:
#           per-plate qPCR curves estimated from standards, metabarcoding
#           dilutions, and the sampling-depth smooth (five sampling depths)
#
# Logs and outputs go to outputs/smoke/ (git-ignored). Exit status is non-zero
# if any check fails.
# =============================================================================

suppressMessages({
  library(readr)
})

SMOKE_DIR <- "outputs/smoke"
dir.create(SMOKE_DIR, showWarnings = FALSE, recursive = TRUE)

results <- list()
check <- function(case, what, ok, value) {
  results[[length(results) + 1L]] <<- data.frame(
    case = case, check = what, value = value, pass = isTRUE(ok))
}
timed <- function(expr) {
  t0 <- Sys.time(); force(expr)
  as.numeric(Sys.time() - t0, units = "mins")
}

# -----------------------------------------------------------------------------
# Case 1: eDNA (HSGP4eDNA gp2d_bathysp)
# -----------------------------------------------------------------------------
cat("=== [edna] HSGP4eDNA gp2d_bathysp ===\n")
source("R/fit_edna.r")
edna_log <- file.path(SMOKE_DIR, "edna.log")
edna <- NULL
# Longer true length-scales (lx 150, ly 600 km) than the validation scenarios,
# so a small, fast basis (budget 64) can still represent the field. With the
# between-bottle noise term, a basis that CANNOT represent the true scales
# lets the noise absorb the field (hake theta -> 0.1, field R2 -> 0.3), so the
# smoke truth must stay within the basis's reach.
gp_smoke <- local({
  e <- new.env(); sys.source(file.path(HSGP4EDNA_DIR, "R", "functions.R"), envir = e)
  g <- e$default_gp_params()
  for (k in names(g)) { g[[k]]$lx <- 150; g[[k]]$ly <- 600 }
  g
})
mins <- timed(edna <- tryCatch(
  fit_edna("bathysp_smoke",
           sim_args = list(seed = 1L, n_stations = 150L, sample_depths = 0,
                           zsample_pref = NULL, gp_params = gp_smoke),
           M_max = 64L, df = 4L,
           chains = 2L, warmup = 250L, sample = 250L,
           log_file = edna_log),
  error = function(e) { message("  ERROR: ", conditionMessage(e)); NULL }))
cat(sprintf("  %.1f min (log: %s)\n", mins, edna_log))

check("edna", "ran", !is.null(edna), if (is.null(edna)) "error" else "ok")
if (!is.null(edna)) {
  ndiv <- sum(edna$diagnostic_summary$num_divergent)
  rhat <- max(edna$recovery$rhat, na.rm = TRUE)
  r2   <- setNames(edna$field$R2, edna$field$species)
  check("edna", "divergences == 0", ndiv == 0, ndiv)
  check("edna", "max Rhat (GP hypers) < 1.1", rhat < 1.1, round(rhat, 3))
  check("edna", "hake field R2 > 0.5", r2[["Pacific hake"]] > 0.5,
        round(r2[["Pacific hake"]], 2))
  # Tripwire: the bottle-noise term must not absorb the field
  th <- edna$theta_bottle
  th_hake <- if (is.null(th)) NA else th$median[th$variable == "theta_bottle[1]"]
  check("edna", "hake bottle theta > 1 (noise not absorbing the field)",
        isTRUE(th_hake > 1), round(th_hake, 2))
}

# -----------------------------------------------------------------------------
# Case 2: visual (hsgp_visual: 2-D HSGP + bottom-depth spline, line transects)
# -----------------------------------------------------------------------------
cat("=== [visual] hsgp_visual ===\n")
source("R/fit_visual.r")
vis <- list()
mins <- timed({
  vsim <- simulate_visual(seed = 1L)
  vmod <- tryCatch(compile_visual(quiet = TRUE),
                   error = function(e) { message("  ERROR: ", conditionMessage(e)); NULL })
  if (!is.null(vmod)) for (sp in vsim$meta$species) {
    vis[[sp]] <- tryCatch(
      fit_visual(vsim, sp, mod = vmod, chains = 2L, warmup = 300L, sample = 300L,
                 M_max = 32L),   # small basis budget; prior floor follows it
      error = function(e) { message("  ERROR (", sp, "): ", conditionMessage(e)); NULL })
  }
})
cat(sprintf("  %.1f min\n", mins))

for (sp in c("humpback", "pwsd")) {
  r <- vis[[sp]]
  check("visual", sprintf("%s ran", sp), !is.null(r), if (is.null(r)) "error" else "ok")
  if (is.null(r)) next
  check("visual", sprintf("%s divergences == 0", sp), r$divergences == 0, r$divergences)
  check("visual", sprintf("%s max Rhat < 1.1", sp), r$max_rhat < 1.1, round(r$max_rhat, 3))
}
if (!is.null(vis$humpback)) {
  r  <- vis$humpback
  sc <- r$recovery[r$recovery$param == "sigma_c", ]
  check("visual", "humpback field R2 > 0.5", r$field$R2 > 0.5, round(r$field$R2, 2))
  check("visual", "humpback sigma truth in 95% CI", isTRUE(sc$covered),
        sprintf("%.3g in [%.3g, %.3g]", sc$truth, sc$q025, sc$q975))
}

# -----------------------------------------------------------------------------
# Case 2b: visual with sea state (segment Beaufort with a spatial trend, and
# the Beaufort covariate on detection), humpback only
# -----------------------------------------------------------------------------
cat("=== [visual_bft] hsgp_visual + sea-state covariate ===\n")
vb <- NULL
mins <- timed({
  bsim <- simulate_visual(seed = 1L, sea_state = TRUE)
  if (!is.null(vmod)) vb <- tryCatch(
    fit_visual(bsim, "humpback", mod = vmod, chains = 2L, warmup = 300L, sample = 300L,
               M_max = 32L),
    error = function(e) { message("  ERROR: ", conditionMessage(e)); NULL })
})
cat(sprintf("  %.1f min\n", mins))
check("visual_bft", "ran", !is.null(vb), if (is.null(vb)) "error" else "ok")
if (!is.null(vb)) {
  bb <- vb$recovery[vb$recovery$param == "beta_bft[1]", ]
  check("visual_bft", "divergences == 0", vb$divergences == 0, vb$divergences)
  check("visual_bft", "max Rhat < 1.1", vb$max_rhat < 1.1, round(vb$max_rhat, 3))
  check("visual_bft", "beta_bft truth in 95% CI", isTRUE(bb$covered),
        sprintf("%.3g in [%.3g, %.3g]", bb$truth, bb$q025, bb$q975))
}

# -----------------------------------------------------------------------------
# Case 2c: visual with negative-binomial segment counts (clustered sightings,
# NB size 1), humpback only
# -----------------------------------------------------------------------------
cat("=== [visual_nb] hsgp_visual + negative-binomial counts ===\n")
vn <- NULL
mins <- timed({
  # more groups, so phi_nb is informed; long length-scales, so the small basis
  # represents the field (an unrepresented field reads as overdispersion)
  ngp <- default_gp_params(); ngp$humpback$mu <- log(0.03)
  ngp$humpback$lx <- 150; ngp$humpback$ly <- 400
  nsim <- simulate_visual(seed = 1L, gp_params = ngp, nb_size = c(humpback = 1))
  if (!is.null(vmod)) vn <- tryCatch(
    fit_visual(nsim, "humpback", mod = vmod, chains = 2L, warmup = 300L, sample = 300L,
               M_max = 32L, use_nb = 1L),
    error = function(e) { message("  ERROR: ", conditionMessage(e)); NULL })
})
cat(sprintf("  %.1f min\n", mins))
check("visual_nb", "ran", !is.null(vn), if (is.null(vn)) "error" else "ok")
if (!is.null(vn)) {
  pn <- vn$recovery[vn$recovery$param == "phi_nb", ]
  check("visual_nb", "divergences == 0", vn$divergences == 0, vn$divergences)
  check("visual_nb", "max Rhat < 1.1", vn$max_rhat < 1.1, round(vn$max_rhat, 3))
  check("visual_nb", "phi_nb truth in 95% CI", isTRUE(pn$covered),
        sprintf("%.3g in [%.3g, %.3g]", pn$truth, pn$q025, pn$q975))
}

# -----------------------------------------------------------------------------
# Case 2d: visual with the visibility (and Beaufort) covariate, humpback only
# -----------------------------------------------------------------------------
cat("=== [visual_vis] hsgp_visual + visibility covariate ===\n")
vv <- NULL
mins <- timed({
  vsim2 <- simulate_visual(seed = 1L, sea_state = TRUE, visibility = TRUE)
  if (!is.null(vmod)) vv <- tryCatch(
    fit_visual(vsim2, "humpback", mod = vmod, chains = 2L, warmup = 300L, sample = 300L,
               M_max = 32L, use_bft = TRUE, use_vis = TRUE),
    error = function(e) { message("  ERROR: ", conditionMessage(e)); NULL })
})
cat(sprintf("  %.1f min\n", mins))
check("visual_vis", "ran", !is.null(vv), if (is.null(vv)) "error" else "ok")
if (!is.null(vv)) {
  bv <- vv$recovery[vv$recovery$param == "beta_vis[1]", ]
  check("visual_vis", "divergences == 0", vv$divergences == 0, vv$divergences)
  check("visual_vis", "max Rhat < 1.1", vv$max_rhat < 1.1, round(vv$max_rhat, 3))
  check("visual_vis", "beta_vis truth in 95% CI", isTRUE(bv$covered),
        sprintf("%.3g in [%.3g, %.3g]", bv$truth, bv$q025, bv$q975))
}

# -----------------------------------------------------------------------------
# Case 3: joint simulator (no fits) - one field shared by both sources, and
# both single-source formatters accept its halves
# -----------------------------------------------------------------------------
cat("=== [joint_sim] simulate_joint ===\n")
source("R/functions_joint.R")
jsim <- tryCatch(simulate_joint(seed = 1L),
                 error = function(e) { message("  ERROR: ", conditionMessage(e)); NULL })
check("joint_sim", "ran", !is.null(jsim), if (is.null(jsim)) "error" else "ok")
if (!is.null(jsim)) {
  ag <- joint_field_agreement(jsim, 10)
  check("joint_sim", "field cor at station/segment pairs < 10 km > 0.95",
        min(ag$cor_gp_field) > 0.95, round(min(ag$cor_gp_field), 3))
  same <- identical(jsim$edna$truth$gp_field_si,
                    jsim$field$gp_field_si[jsim$edna$design$samples$station, ]) &&
          identical(unname(jsim$visual$truth$log_lambda[, "pwsd"]),
                    jsim$field$log_lambda_si[jsim$field$locations$source == "segment", 3])
  check("joint_sim", "both halves index the same field", same, same)
  ok_e <- !inherits(try(format_stan_data_gp2d_bathysp(jsim$edna, HSGP_M = c(6L, 4L)), silent = TRUE), "try-error")
  ok_v <- !inherits(try(format_stan_data_visual(jsim$visual, "humpback"), silent = TRUE), "try-error")
  check("joint_sim", "eDNA + visual formatters accept the halves", ok_e && ok_v,
        sprintf("edna=%s visual=%s", ok_e, ok_v))
}

# -----------------------------------------------------------------------------
# Case 4: joint model (hsgp_joint: one field, eDNA + visual likelihoods) on a
# small joint simulation. Same long length-scales as the eDNA case so the
# small basis can represent the field.
# -----------------------------------------------------------------------------
cat("=== [joint] hsgp_joint ===\n")
source("R/fit_joint.r")
jt <- NULL
mins <- timed(jt <- tryCatch({
  jsm <- simulate_joint(seed = 2L, n_stations = 120L, n_transects = 12L, gp_params = gp_smoke)
  # adapt_delta 0.9: with HSGP4eDNA v1.12's simulator and wider GP SD prior these
  # short fits had an occasional divergence at the default 0.85 (2 of 4 seeds).
  # Non-centred junk noise: the centred form gave theta_junk R-hat 1.12 (bulk
  # ESS 25) at seed 42; non-centred, max R-hat 1.04, and E-BFMI rose from
  # 0.27-0.31 to 0.43-0.51 (2026-12-06, starting values fixed by rounding)
  fit_joint(jsm, "joint", chains = 2L, warmup = 250L, sample = 250L, M_max = 64L,
            adapt_delta = 0.9, junk_noise_dist = 2L,
            pred = pred_grid_domain(jsm$meta$domain, 100))
}, error = function(e) { message("  ERROR: ", conditionMessage(e)); NULL }))
cat(sprintf("  %.1f min\n", mins))
check("joint", "ran", !is.null(jt), if (is.null(jt)) "error" else "ok")
if (!is.null(jt)) {
  r2 <- setNames(jt$field$R2, jt$field$species)
  th <- jt$recovery$median[jt$recovery$variable == "theta_bottle[1]"]
  check("joint", "divergences == 0", jt$divergences == 0, jt$divergences)
  check("joint", "max Rhat (hyperparameters) < 1.1", jt$max_rhat < 1.1, round(jt$max_rhat, 3))
  check("joint", "hake and humpback field R2 > 0.5", min(r2[c("hake", "humpback")]) > 0.5,
        sprintf("%.2f / %.2f", r2[["hake"]], r2[["humpback"]]))
  check("joint", "bottle theta > 1 (noise not absorbing the field)", isTRUE(th > 1), round(th, 2))
  # the grid map agrees with the field at the data (the truth completed on the grid)
  tg <- truth_on_grid(jsm, pred_grid_domain(jsm$meta$domain, 100))
  rg <- vapply(c("hake", "humpback"), function(s) cor(jt$grid[[s]]$mean, tg$log_lambda[, s])^2, 0)
  check("joint", "grid map R2 against the truth > 0.5 (hake, humpback)", min(rg) > 0.5,
        sprintf("%.2f / %.2f", rg[1], rg[2]))
  pv <- jt$ppc$visual$humpback
  pdf_int <- sum(pv$dist$pred$med) * pv$dist$w / 40
  check("joint", "predictive distance density integrates to 1", abs(pdf_int - 1) < 0.05, round(pdf_int, 3))
  check("joint", "predictive group-size shares sum to 1", abs(sum(pv$size$med) - 1) < 0.05,
        round(sum(pv$size$med), 3))
  ct_in <- with(jt$ppc$edna$ct, mean(obs >= lo & obs <= hi))
  check("joint", "observed Ct inside the 90% predictive interval for 80-98% of wells",
        ct_in > 0.8 && ct_in < 0.98, round(ct_in, 3))
}

# -----------------------------------------------------------------------------
# Case 5: joint model with the Beaufort sea-state covariate (humpback only, to
# keep it quick: PWSD's group-size support makes each sea-state level costly),
# on the same small simulation with segment sea state.
# 500 + 500 draws (not 250 + 250): HSGP4eDNA v1.14 draws the simulated fields
# with a Cholesky factor, so seed 2 gives a different dataset from v1.14 on.
# On it, 2 x 250 gave max R-hat 1.10 (seed 42) and 1.25-2.28 (seed 43, low
# E-BFMI); 2 x 500 gave 1.05 (seed 42). The same model on the pre-v1.14 field
# draw (FIELD_DRAW=eigen) mixes as before at 2 x 250 (1.04-1.05), so this is
# the dataset, not the model. Those runs were not exactly repeatable: R's
# multithreaded BLAS changed the starting values in their last digits, which
# fit_joint() now rounds away. With repeatable starts, 2 x 500 gave 1.47 at
# seed 42, all of it theta_junk[1] (bulk ESS 4) in the centred junk noise; the
# non-centred form gave 1.015 (2026-12-06), so the case uses it.
# -----------------------------------------------------------------------------
cat("=== [joint_bft] hsgp_joint with sea state ===\n")
jb <- NULL
mins <- timed(jb <- tryCatch({
  jsb <- simulate_joint(seed = 2L, n_stations = 120L, n_transects = 12L, gp_params = gp_smoke,
                        sea_state = TRUE)
  fit_joint(jsb, "joint", chains = 2L, warmup = 500L, sample = 500L, M_max = 64L,
            bft_species = "humpback", adapt_delta = 0.9, junk_noise_dist = 2L)
}, error = function(e) { message("  ERROR: ", conditionMessage(e)); NULL }))
cat(sprintf("  %.1f min\n", mins))
check("joint_bft", "ran", !is.null(jb), if (is.null(jb)) "error" else "ok")
if (!is.null(jb)) {
  r2 <- setNames(jb$field$R2, jb$field$species)
  bb <- jb$recovery$median[jb$recovery$variable == "beta_bft[1]"]
  check("joint_bft", "divergences == 0", jb$divergences == 0, jb$divergences)
  check("joint_bft", "max Rhat (hyperparameters) < 1.1", jb$max_rhat < 1.1, round(jb$max_rhat, 3))
  check("joint_bft", "hake and humpback field R2 > 0.5", min(r2[c("hake", "humpback")]) > 0.5,
        sprintf("%.2f / %.2f", r2[["hake"]], r2[["humpback"]]))
  check("joint_bft", "humpback beta_bft estimated, |beta_bft| < 1", isTRUE(abs(bb) < 1), round(bb, 3))
}

# -----------------------------------------------------------------------------
# Case 6: joint model with the eDNA options ported from HSGP4eDNA v1.8-v1.10:
# per-plate qPCR curves estimated from simulated standards (5 plates), a
# dilution per metabarcoding replicate, and the sampling-depth smooth over
# five sampling depths
# -----------------------------------------------------------------------------
cat("=== [joint_edna] hsgp_joint with estimated qPCR curves, dilutions, depth smooth ===\n")
je <- NULL
mins <- timed(je <- tryCatch({
  jse <- simulate_joint(seed = 2L, n_stations = 40L, n_transects = 12L, gp_params = gp_smoke,
                        sample_depths = c(0, 50, 150, 300, 500),
                        edna_obs_args = list(qpcr_plates = list(n_field = 4L, n_std_only = 1L),
                                             mb_dilution = c(1, 5, 10)))
  # non-centred junk noise: with the dilutions modelled the junk spread is near
  # 0 on this simulator, where the centred form mixes badly (cv_junk R-hat 1.58).
  # 500 + 500 draws: at 2 x 250 the hake bottle noise mixed slowly
  # (theta_bottle[1] R-hat 1.10, bulk ESS 14, seed 42); 2 x 500 gave 1.025
  # (2026-12-06)
  r <- fit_joint(jse, "joint", chains = 2L, warmup = 500L, sample = 500L, M_max = 64L,
                 adapt_delta = 0.9, qpcr_curve = "estimated", zdepth = "smooth",
                 junk_noise_dist = 2L)
  a <- r$fit$summary("alpha_ct_plate", median = stats::median)$median
  r$alpha_err <- max(abs(a - jse$edna$truth$qpcr_params$plates$alpha_ct))
  r
}, error = function(e) { message("  ERROR: ", conditionMessage(e)); NULL }))
cat(sprintf("  %.1f min\n", mins))
check("joint_edna", "ran", !is.null(je), if (is.null(je)) "error" else "ok")
if (!is.null(je)) {
  r2 <- setNames(je$field$R2, je$field$species)
  check("joint_edna", "divergences == 0", je$divergences == 0, je$divergences)
  check("joint_edna", "max Rhat (hyperparameters) < 1.1", je$max_rhat < 1.1, round(je$max_rhat, 3))
  check("joint_edna", "hake and humpback field R2 > 0.5", min(r2[c("hake", "humpback")]) > 0.5,
        sprintf("%.2f / %.2f", r2[["hake"]], r2[["humpback"]]))
  check("joint_edna", "plate intercepts within 1 Ct of the truth", isTRUE(je$alpha_err < 1),
        round(je$alpha_err, 2))
}

# -----------------------------------------------------------------------------
# Report
# -----------------------------------------------------------------------------
res <- do.call(rbind, results)
cat("\n=== Smoke test results ===\n")
options(width = 200)
print(res, row.names = FALSE, right = FALSE)
write_csv(res, file.path(SMOKE_DIR, "smoke_results.csv"))
if (!all(res$pass)) {
  cat(sprintf("\nSMOKE TEST FAILED: %d of %d checks\n", sum(!res$pass), nrow(res)))
  quit(status = 1)
}
cat(sprintf("\nSMOKE TEST PASSED (%d checks)\n", nrow(res)))
