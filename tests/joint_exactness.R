# =============================================================================
# tests/joint_exactness.R
#
# Exactness checks for stan/hsgp_joint.stan's options (the visual sea-state and
# visibility covariates and negative-binomial segment counts; the eDNA dilution
# offsets, per-bottle volume, estimated qPCR curves, Ct-SD bound and
# sampling-depth smooth ported from HSGP4eDNA v1.8-v1.12, its v1.15
# metabarcoding read-share switch, its v1.16 conditional Ct mean, its v1.17
# Student-t Ct noise, its v1.18 per-plate curves as data and its v1.7 and v1.19
# mechanistic metabarcoding overdispersion with negative-binomial aliquots), on log
# densities at
# random parameter values (cmdstanr model methods):
#
#   1. Every option off (eDNA + visual on, Beaufort off, no dilutions, one
#      volume, the fixed qPCR curve, no depth smooth, the expected-copies Ct
#      mean, normal Ct noise, Shelton et al.'s Model B read share): the log
#      density equals
#      the joint model at BASE_REF (before these options) exactly.
#   2. eDNA off; PWSD with the Beaufort and visibility covariates and NB
#      counts, humpback with none; data with sea state and visibility: the log
#      density equals humpback's and PWSD's single-species visual models
#      (stan/hsgp_visual.stan; PWSD with use_bft, use_vis and use_nb) up to a
#      constant. Only the cetaceans' field and
#      visual parameters vary between points; the visual models get the joint
#      model's field priors and coordinates.
#   3. Visual off; the eDNA options all on (dilutions, per-bottle volumes,
#      estimated per-plate curves from standards, the conditional Ct SD and
#      Ct mean, Student-t Ct noise with 3 degrees of freedom, the depth
#      smooth, the KachelEtAl_bbqm read share): the log
#      density equals HSGP4eDNA's own
#      stan/hsgp_2d_bathysp.stan on the same data up to a constant. The eDNA
#      parameters vary between points; the visual parameters are fixed.
#
#   4. The hazard-rate shape with b_min = 0 (humpback hazard-rate, visual
#      only): the log density equals the joint model at BASE_REF, at points
#      with b on both sides of 1.
#   5. With b_min = 1 the log density differs from BASE_REF's by exactly the
#      bound's log Jacobian, log(log b), in the joint and the visual models.
#   6. Pointwise log-likelihoods (use_log_lik = 1): at each point, the sum of
#      log_lik_qpcr, log_lik_std, log_lik_mb, log_lik_det and log_lik_seg
#      equals the log density with both likelihoods on minus that with both
#      off, on the data of checks 1 (every option off), 2 (Beaufort,
#      visibility, NB) and 3 (the eDNA options); and log_lik_seg equals R's
#      dpois() on check 1's data.
#   7. Per-plate curves as data (qpcr_curve = "plates", HSGP4eDNA v1.18), with
#      the shared Ct terms given (qpcr_shared), the conditional Ct SD and
#      mean, Student-t Ct noise, the depth smooth and lognormal bottle noise
#      with one spread per species: visual off, the log density equals
#      HSGP4eDNA's hsgp_2d_bathysp.stan in its qpcr_curve_model = 2 on the
#      same data up to a constant; and the pointwise log-likelihoods sum to
#      the likelihood, as check 6.
#   8. The mechanistic metabarcoding overdispersion (mb_phi = "mechanistic",
#      HSGP4eDNA v1.7 and v1.19) with negative-binomial aliquot copies
#      (alpha_cv estimated), no offset and the junk weight free, on check 7's
#      other settings: visual off, the log density equals HSGP4eDNA's
#      hsgp_2d_bathysp.stan with the same switches up to a constant; the
#      pointwise log-likelihoods sum to the likelihood; and the R version of
#      its beta-binomial terms (mb_mech_terms(), used by the predictive
#      checks) equals HSGP4eDNA's edna_mb_mech_log_pi_phi_nb() at Poisson and
#      negative-binomial aliquots. (With mb_phi = "empirical" the new
#      parameters have size 0, so checks 1-7 cover the option off.)
#   The prediction grid and predictive summaries are generated quantities
#   only, so they do not enter checks 1-5.
#
#   Rscript tests/joint_exactness.R
# Env: BASE_REF (git ref of the joint model before the NB and visibility
#      options; default 0a60f03, the commit before that work), N_POINTS
#      (default 10), TOL (default 1e-8)
# Exit status non-zero on failure. Models are compiled in a temporary directory.
# =============================================================================

suppressMessages({library(cmdstanr); library(posterior)})
source("R/fit_joint.r")
source("R/fit_visual.r")
options(cmdstanr_warn_inits = FALSE)

BASE_REF <- Sys.getenv("BASE_REF", "0a60f03")
N_POINTS <- as.integer(Sys.getenv("N_POINTS", "10"))
TOL      <- as.numeric(Sys.getenv("TOL", "1e-8"))

# ---- Data (simulated before any model methods are loaded) -------------------
sim0 <- simulate_joint(seed = 2L, n_stations = 120L, n_transects = 12L)
sim1 <- simulate_joint(seed = 2L, n_stations = 120L, n_transects = 12L, sea_state = TRUE,
                       visibility = TRUE)
d_new <- format_stan_data_joint(sim0, M_max = 64L)
stopifnot(all(d_new$use_bft_covar == 0L), d_new$n_bft == 1L, all(d_new$use_nb == 0L),
          all(d_new$use_vis_covar == 0L))
stopifnot(all(d_new$qpcr_log_dilution == 0), all(d_new$mb_log_dilution == 0),
          all(d_new$log_vol_bottle == d_new$log_vol_filtered), d_new$qpcr_curve_model == 0L,
          d_new$ct_sd_cond == 0L, d_new$K_zdepth == 0L, d_new$ct_mean_cond == 0L,
          d_new$ct_nu == 0, d_new$mb_pi_form == 1L)
d_old <- d_new[setdiff(names(d_new), c("use_nb", "prior_nb_inv_sqrt_sd", "use_vis_covar", "vis_level",
                                       "beta_vis_prior_mean", "beta_vis_prior_sd",
                                       "qpcr_log_dilution", "mb_log_dilution", "log_vol_bottle",
                                       "qpcr_curve_model", "N_plate", "qpcr_plate_idx", "N_std",
                                       "std_plate_idx", "std_detect", "std_ct", "std_log_copies",
                                       "prior_alpha_ct", "prior_beta_ct", "beta_ct_min",
                                       "prior_gamma0_ct", "prior_gamma1_ct", "prior_sigma0_ct_sig",
                                       "prior_logit_kappa", "ct_sd_cond", "ct_mean_cond", "ct_nu", "mb_pi_form",
                                       "K_zdepth", "B_zdepth",
                                       "prior_beta_zdepth_sig", "b_min", "N_pred", "pred_coords",
                                       "B_bathy_pred", "use_ppc", "use_log_lik"))]
d_vis <- format_stan_data_joint(sim1, use_edna = 0L, bft_species = "pwsd", vis_species = "pwsd",
                                nb_species = "pwsd", M_max = 64L)
stopifnot(all(d_vis$use_bft_covar == c(0L, 1L)), all(d_vis$use_nb == c(0L, 1L)),
          all(d_vis$use_vis_covar == c(0L, 1L)))
HSGP_M <- apply(d_vis$INDICES, 2, max)
vd <- lapply(c(humpback = FALSE, pwsd = TRUE), function(ub) NULL)
vd$humpback <- format_stan_data_visual(sim1$visual, "humpback", HSGP_M = HSGP_M, use_bft = FALSE,
                                       use_vis = FALSE, use_nb = 0L)
vd$pwsd     <- format_stan_data_visual(sim1$visual, "pwsd",     HSGP_M = HSGP_M, use_bft = TRUE,
                                       use_vis = TRUE, use_nb = 1L)
for (k in seq_along(vd)) {                     # the joint model's field priors and coordinates
  s <- d_vis$lt_species_idx[k]
  vd[[k]] <- modifyList(vd[[k]], list(
    coords = d_vis$seg_coords, coord_scale = d_vis$coord_scale, L_hsgp = d_vis$L_hsgp,
    B_bathy = d_vis$B_bathy_seg, prior_beta_bathy_sig = d_vis$prior_beta_bathy_sig,
    prior_gp_sigma_shape = d_vis$prior_gp_sigma_shape, prior_gp_sigma_rate = d_vis$prior_gp_sigma_rate,
    prior_gp_l_shape = d_vis$prior_gp_l_shape, prior_gp_l_scale = d_vis$prior_gp_l_scale,
    prior_mu_sp_mu = d_vis$prior_mu_sp_mu[s], prior_mu_sp_sig = d_vis$prior_mu_sp_sig[s],
    prior_nb_inv_sqrt_sd = d_vis$prior_nb_inv_sqrt_sd))
  stopifnot(identical(vd[[k]]$INDICES, d_vis$INDICES))
}
stopifnot(identical(vd$pwsd$seg_bft, as.integer(d_vis$seg_bft)),
          isTRUE(all.equal(as.numeric(vd$pwsd$bft_level), as.numeric(d_vis$bft_level))),
          isTRUE(all.equal(as.numeric(vd$pwsd$vis_level), as.numeric(d_vis$vis_level))))

# eDNA options on (check 3): five sampling depths, and dilutions, volumes,
# plates and standards added to the eDNA object (values need not be realistic)
set.seed(3)
sim3 <- simulate_joint(seed = 3L, n_stations = 60L, n_transects = 8L, sample_depths = c(0, 50, 150, 300, 500))
o3 <- sim3$edna$observed; nq <- length(o3$qpcr_sample_idx); nm <- length(o3$mb_sample_idx)
o3$qpcr_log_dilution <- log(sample(c(1, 0.2), nq, replace = TRUE))
o3$mb_log_dilution   <- -log(sample(c(1, 5, 10), nm, replace = TRUE))
o3$qpcr_plate_idx    <- sample(1:4, nq, replace = TRUE)
std <- expand.grid(rep = 1:3, K = 10^(0:4), plate = 1:5)
std_mu <- 38 - 1.45 * log(2 * std$K)
std_det <- as.integer(runif(nrow(std)) < 1 - exp(-0.9 * 2 * std$K))
o3$qpcr_std_plate_idx <- std$plate; o3$qpcr_std_copies_ul <- std$K; o3$qpcr_std_detect <- std_det
o3$qpcr_std_ct <- ifelse(std_det == 1L, std_mu + rnorm(nrow(std), 0, 0.3), NA)
sim3$edna$observed <- o3
sim3$edna$design$samples$vol_filtered <- runif(sim3$edna$meta$N, 1.2, 2.5)
d3 <- format_stan_data_joint(sim3, use_visual = 0L, qpcr_curve = "estimated", zdepth = "smooth",
                             ct_sd = "conditional", ct_mean = "conditional", ct_nu = 3,
                             mb_pi = "KachelEtAl_bbqm", M_max = 64L)
stopifnot(d3$qpcr_curve_model == 1L, d3$ct_sd_cond == 1L, d3$K_zdepth > 0L, d3$N_plate == 5L,
          d3$ct_mean_cond == 1L, d3$ct_nu == 3, d3$mb_pi_form == 2L,
          any(d3$qpcr_log_dilution != 0), any(d3$mb_log_dilution != 0), sd(d3$log_vol_bottle) > 0)
# HSGP4eDNA's data for the same eDNA object and options, with the joint model's
# field (coordinates, basis, priors, bottom-depth basis) and noise settings
e3 <- format_stan_data_gp2d_bathysp(sim3$edna, prediction_n = 2L, mb_phi = "empirical",
                                    qpcr_curve = "estimated", zdepth = "smooth")$stan_data
e3 <- modifyList(e3, d3[c("coords", "INDICES", "M", "L_hsgp", "coord_scale", "prior_gp_l_shape",
                          "prior_gp_l_scale", "prior_gp_sigma_shape", "prior_gp_sigma_rate",
                          "B_bathy", "K_bathy", "prior_mu_sp_mu", "prior_mu_sp_sig",
                          "prior_beta_bathy_sig", "log_zsample_effect", "use_bottle_noise",
                          "bottle_noise_dist", "bottle_theta_shared", "prior_cv_bottle_sig",
                          "use_junk_noise", "junk_noise_dist", "prior_cv_junk_sig", "ct_sd_cond",
                          "ct_mean_cond", "ct_nu", "mb_pi_form")])
# HSGP4eDNA's amplification weights (v1.13) all 1, as the joint model's
stopifnot(all(e3$mb_log_amp == 0), e3$N_amp_free == 0L)
e3$m_hsgp <- as.array(apply(d3$INDICES, 2, max)); e3$prior_gp_l_family <- 1L
e3$pred_coords <- d3$coords[seq_len(e3$N_pred), , drop = FALSE]
e3$B_bathy_pred <- d3$B_bathy[seq_len(e3$N_pred), , drop = FALSE]
shared3 <- c("qpcr_sample_idx", "qpcr_detect", "qpcr_ct", "mb_sample_idx", "mb_reads", "mb_total",
             "qpcr_log_dilution", "mb_log_dilution", "log_vol_bottle", "qpcr_plate_idx", "std_plate_idx",
             "std_detect", "std_ct", "std_log_copies", "B_zdepth", "log_conv_factor", "log_vol_filtered")
stopifnot(all(vapply(shared3, function(k) isTRUE(all.equal(as.vector(as.matrix(e3[[k]])),
                                                           as.vector(as.matrix(d3[[k]])))), logical(1))))

# Hazard-rate humpback, visual only (checks 4-5), with the shape bound off and on
sp4 <- lt_species_params()
sp4$humpback <- modifyList(sp4$humpback, list(det_key = 1L, b_min = 0))
sim4 <- simulate_joint(seed = 4L, n_stations = 60L, n_transects = 10L, sp_params = sp4)
d4 <- format_stan_data_joint(sim4, use_edna = 0L, bft_species = character(0), vis_species = character(0),
                             nb_species = character(0), M_max = 64L)
stopifnot(d4$det_key[1] == 1L, d4$b_min[1] == 0)
d4_old <- d4[names(d_old)]
d4b <- modifyList(d4, list(b_min = as.array(c(1, 1))))
v4 <- format_stan_data_visual(sim4$visual, "humpback", HSGP_M = apply(d4$INDICES, 2, max), use_bft = FALSE,
                              use_vis = FALSE, use_nb = 0L)
stopifnot(v4$det_key == 1L, v4$b_min == 0)
v4b <- modifyList(v4, list(b_min = 1))

# ---- Models with methods, in a temporary directory --------------------------
tmp <- file.path(tempdir(), "joint_exactness"); dir.create(file.path(tmp, "old"), recursive = TRUE)
old_src <- system2("git", c("show", sprintf("%s:stan/hsgp_joint.stan", BASE_REF)), stdout = TRUE)
writeLines(old_src, file.path(tmp, "old", "hsgp_joint.stan"))
invisible(file.copy(JOINT_STAN, file.path(tmp, "hsgp_joint.stan"), overwrite = TRUE))
invisible(file.copy(VISUAL_STAN, file.path(tmp, "hsgp_visual.stan"), overwrite = TRUE))
inc <- normalizePath(JOINT_INCLUDE)
mk <- function(f) cmdstan_model(f, include_paths = inc, compile_model_methods = TRUE,
                                force_recompile = TRUE, quiet = TRUE)
# A fit object to carry the model methods: one fixed-parameter draw at the inits
carrier <- function(mod, data, init) {
  f <- mod$sample(data = data, fixed_param = TRUE, chains = 1, iter_sampling = 1,
                  init = list(init), refresh = 0, show_messages = FALSE)
  f$init_model_methods(); f
}
lp <- function(f, pars) f$log_prob(f$unconstrain_variables(pars), jacobian = TRUE)
drop_empty <- function(p) p[lengths(p) > 0]

set.seed(7)
jitter <- function(p, sp_rows, lt_rows) {
  # perturb the field of species sp_rows and the visual parameters of lt_rows
  p$mu_sp[sp_rows]       <- p$mu_sp[sp_rows] + rnorm(length(sp_rows), 0, 0.3)
  p$gp_sigma[sp_rows]    <- p$gp_sigma[sp_rows] * exp(rnorm(length(sp_rows), 0, 0.2))
  p$gp_l_raw[sp_rows, ]  <- p$gp_l_raw[sp_rows, ] * exp(rnorm(2 * length(sp_rows), 0, 0.2))
  p$z_beta[sp_rows, ]    <- p$z_beta[sp_rows, ] + rnorm(length(p$z_beta[sp_rows, ]), 0, 0.3)
  p$beta_bathy[sp_rows, ] <- p$beta_bathy[sp_rows, ] + rnorm(length(p$beta_bathy[sp_rows, ]), 0, 0.3)
  p$log_sigma[lt_rows]   <- p$log_sigma[lt_rows] + rnorm(length(lt_rows), 0, 0.1)
  p$beta_size[lt_rows]   <- p$beta_size[lt_rows] + rnorm(length(lt_rows), 0, 0.005)
  if (length(p$beta_bft)) p$beta_bft <- p$beta_bft + rnorm(length(p$beta_bft), 0, 0.05)
  if (length(p$beta_vis)) p$beta_vis <- p$beta_vis + rnorm(length(p$beta_vis), 0, 0.05)
  if (length(p$inv_sqrt_phi_nb)) p$inv_sqrt_phi_nb <- array(exp(rnorm(length(p$inv_sqrt_phi_nb), log(0.7), 0.5)))
  p$mu_s[lt_rows]        <- p$mu_s[lt_rows] * exp(rnorm(length(lt_rows), 0, 0.1))
  p$phi_s[lt_rows]       <- p$phi_s[lt_rows] * exp(rnorm(length(lt_rows), 0, 0.1))
  p$mu_log_s[lt_rows]    <- p$mu_log_s[lt_rows] + rnorm(length(lt_rows), 0, 0.1)
  p$sigma_log_s[lt_rows] <- p$sigma_log_s[lt_rows] * exp(rnorm(length(lt_rows), 0, 0.1))
  p
}
fail <- FALSE

# ---- 1. Every option off: identical to the joint model at BASE_REF ----------
m_new <- mk(file.path(tmp, "hsgp_joint.stan")); m_old <- mk(file.path(tmp, "old", "hsgp_joint.stan"))
p0 <- drop_empty(joint_init(d_new)())
f_new <- carrier(m_new, d_new, p0); f_old <- carrier(m_old, d_old, p0)
d1 <- vapply(seq_len(N_POINTS), function(k) {
  p <- jitter(p0, 1:d_new$S, seq_len(d_new$L))
  lp(f_new, p) - lp(f_old, p)
}, numeric(1))
cat(sprintf("1. every option off vs %s: max |difference| over %d points = %.2e\n",
            BASE_REF, N_POINTS, max(abs(d1))))
if (max(abs(d1)) > TOL) { cat("   FAIL\n"); fail <- TRUE }

# ---- 2. eDNA off, PWSD with the covariate: the two visual models -----------
m_vis <- mk(file.path(tmp, "hsgp_visual.stan"))
pj <- drop_empty(joint_init(d_vis)())
to_vis <- function(p, k) {
  s <- d_vis$lt_species_idx[k]
  drop_empty(list(mu_sp = p$mu_sp[s], gp_sigma = array(p$gp_sigma[s]),
       gp_l_raw = matrix(p$gp_l_raw[s, ], 1), z_beta = matrix(p$z_beta[s, ], 1),
       beta_bathy = array(p$beta_bathy[s, ]),
       log_sigma = p$log_sigma[k], beta_size = p$beta_size[k],
       beta_bft = if (d_vis$use_bft_covar[k] == 1L) array(p$beta_bft[sum(d_vis$use_bft_covar[1:k])]),
       beta_vis = if (d_vis$use_vis_covar[k] == 1L) array(p$beta_vis[sum(d_vis$use_vis_covar[1:k])]),
       inv_sqrt_phi_nb = if (d_vis$use_nb[k] == 1L) array(p$inv_sqrt_phi_nb[sum(d_vis$use_nb[1:k])]),
       mu_s = p$mu_s[k], phi_s = p$phi_s[k], mu_log_s = p$mu_log_s[k], sigma_log_s = p$sigma_log_s[k]))
}
f_j  <- carrier(m_new, d_vis, pj)
f_vh <- carrier(m_vis, vd$humpback, to_vis(pj, 1)); f_vp <- carrier(m_vis, vd$pwsd, to_vis(pj, 2))
d2 <- vapply(seq_len(N_POINTS), function(k) {
  p <- jitter(pj, d_vis$lt_species_idx, seq_len(d_vis$L))
  lp(f_j, p) - lp(f_vh, to_vis(p, 1)) - lp(f_vp, to_vis(p, 2))
}, numeric(1))
cat(sprintf("2. eDNA off, PWSD with Beaufort, visibility and NB vs the visual models: spread of the difference over %d points = %.2e\n",
            N_POINTS, diff(range(d2))))
if (diff(range(d2)) > TOL) { cat("   FAIL\n"); fail <- TRUE }

# ---- 3. Visual off, eDNA options on: HSGP4eDNA's eDNA model ------------------
tmp_e <- file.path(tmp, "edna"); dir.create(tmp_e)
invisible(file.copy(file.path(HSGP4EDNA_DIR, "stan", "hsgp_2d_bathysp.stan"),
                    file.path(tmp_e, "hsgp_2d_bathysp.stan"), overwrite = TRUE))
m_edna <- cmdstan_model(file.path(tmp_e, "hsgp_2d_bathysp.stan"),
                        include_paths = normalizePath(file.path(HSGP4EDNA_DIR, "stan", "include")),
                        compile_model_methods = TRUE, force_recompile = TRUE, quiet = TRUE)
p3 <- drop_empty(joint_init(d3)())
edna_pars <- c("mu_sp", "gp_sigma", "gp_l_raw", "z_beta", "beta_bathy", "beta0_phi", "gamma0_phi",
               "gamma1_phi", "g_raw", "cv_bottle", "g_junk_raw", "cv_junk", "alpha_ct_plate",
               "beta_ct_plate", "gamma0_ct_est", "gamma1_ct_est", "sigma0_ct_est", "logit_kappa_est",
               "beta_zdepth")
to_edna <- function(p) drop_empty(p[intersect(edna_pars, names(p))])
jitter3 <- function(p) {
  p <- jitter(p, 1:d3$S, integer(0))
  p$beta0_phi <- p$beta0_phi + rnorm(1, 0, 0.3); p$gamma0_phi <- p$gamma0_phi * exp(rnorm(1, 0, 0.2))
  p$gamma1_phi <- p$gamma1_phi * exp(rnorm(1, 0, 0.2))
  if (length(p$g_raw)) p$g_raw <- p$g_raw + rnorm(length(p$g_raw), 0, 0.2)
  if (length(p$g_junk_raw)) p$g_junk_raw <- p$g_junk_raw + rnorm(length(p$g_junk_raw), 0, 0.2)
  p$alpha_ct_plate <- p$alpha_ct_plate + rnorm(length(p$alpha_ct_plate), 0, 0.3)
  p$beta_ct_plate  <- pmax(p$beta_ct_plate + rnorm(length(p$beta_ct_plate), 0, 0.02), d3$beta_ct_min + 1e-3)
  p$gamma0_ct_est  <- p$gamma0_ct_est + rnorm(1, 0, 0.2); p$gamma1_ct_est <- p$gamma1_ct_est + rnorm(1, 0, 0.1)
  p$sigma0_ct_est  <- p$sigma0_ct_est * exp(rnorm(1, 0, 0.2))
  p$logit_kappa_est <- p$logit_kappa_est + rnorm(1, 0, 0.3)
  p$beta_zdepth <- p$beta_zdepth + rnorm(length(p$beta_zdepth), 0, 0.3)
  p
}
f_j3 <- carrier(m_new, d3, p3); f_e3 <- carrier(m_edna, e3, to_edna(p3))
d3d <- vapply(seq_len(N_POINTS), function(k) {
  p <- jitter3(p3)
  lp(f_j3, p) - lp(f_e3, to_edna(p))
}, numeric(1))
cat(sprintf("3. visual off, eDNA options on vs HSGP4eDNA's hsgp_2d_bathysp.stan: spread of the difference over %d points = %.2e\n",
            N_POINTS, diff(range(d3d))))
if (diff(range(d3d)) > TOL) { cat("   FAIL\n"); fail <- TRUE }

# ---- 4. Hazard-rate shape, b_min = 0: identical to BASE_REF ----------------
p4 <- drop_empty(joint_init(d4)())
f4_new <- carrier(m_new, d4, p4); f4_old <- carrier(m_old, d4_old, p4)
f4_b1  <- carrier(m_new, d4b, p4)
pts4 <- lapply(seq_len(N_POINTS), function(k) {
  p <- jitter(p4, d4$lt_species_idx, seq_len(d4$L))
  p$log_b <- array(if (k %% 2) runif(1, -0.6, -0.05) else runif(1, 0.05, 1.5))  # b on both sides of 1
  p
})
d4d <- vapply(pts4, function(p) lp(f4_new, p) - lp(f4_old, p), numeric(1))
cat(sprintf("4. hazard-rate shape, b_min = 0 vs %s (b from %.2f to %.2f): max |difference| = %.2e\n",
            BASE_REF, min(sapply(pts4, function(p) exp(p$log_b))), max(sapply(pts4, function(p) exp(p$log_b))),
            max(abs(d4d))))
if (max(abs(d4d)) > TOL) { cat("   FAIL\n"); fail <- TRUE }

# ---- 5. b_min = 1: BASE_REF plus the bound's log Jacobian ------------------
m_vis_old_src <- system2("git", c("show", sprintf("%s:stan/hsgp_visual.stan", BASE_REF)), stdout = TRUE)
writeLines(m_vis_old_src, file.path(tmp, "old", "hsgp_visual.stan"))
m_vis_old <- mk(file.path(tmp, "old", "hsgp_visual.stan"))
v4_old <- v4[setdiff(names(v4), c("b_min", "use_nb", "prior_nb_inv_sqrt_sd", "use_vis_covar", "vis_level",
                                  "beta_vis_prior_mean", "beta_vis_prior_sd"))]
to_vis_hr <- function(p) drop_empty(list(mu_sp = p$mu_sp[2], gp_sigma = array(p$gp_sigma[2]),
  gp_l_raw = matrix(p$gp_l_raw[2, ], 1), z_beta = matrix(p$z_beta[2, ], 1), beta_bathy = array(p$beta_bathy[2, ]),
  log_sigma = p$log_sigma[1], beta_size = p$beta_size[1], log_b = array(p$log_b[1]),
  mu_s = p$mu_s[1], phi_s = p$phi_s[1], mu_log_s = p$mu_log_s[1], sigma_log_s = p$sigma_log_s[1]))
pos4 <- Filter(function(p) p$log_b > 0, pts4)
fv_b1 <- carrier(m_vis, v4b, to_vis_hr(pos4[[1]])); fv_old <- carrier(m_vis_old, v4_old, to_vis_hr(pos4[[1]]))
d5 <- vapply(pos4, function(p) c(joint = lp(f4_b1, p) - lp(f4_old, p) - log(p$log_b),
                                 visual = lp(fv_b1, to_vis_hr(p)) - lp(fv_old, to_vis_hr(p)) - log(p$log_b)),
             numeric(2))
cat(sprintf("5. b_min = 1 vs %s + log(log b), %d points with b > 1: max |difference| joint %.2e, visual %.2e\n",
            BASE_REF, length(pos4), max(abs(d5["joint", ])), max(abs(d5["visual", ]))))
if (max(abs(d5)) > TOL) { cat("   FAIL\n"); fail <- TRUE }

# ---- 6. Pointwise log-likelihoods sum to the likelihood --------------------
ll_names <- c("log_lik_qpcr", "log_lik_std", "log_lik_mb", "log_lik_det", "log_lik_seg")
gq_at <- function(f, p) f$constrain_variables(f$unconstrain_variables(p), transformed_parameters = TRUE,
                                              generated_quantities = TRUE)
check_ll <- function(d, jit) {
  d_on  <- modifyList(d, list(use_edna = 1L, use_visual = 1L, use_log_lik = 1L))
  d_off <- modifyList(d, list(use_edna = 0L, use_visual = 0L, use_log_lik = 1L))
  p_init <- drop_empty(joint_init(d_on)())
  f_on <- carrier(m_new, d_on, p_init); f_off <- carrier(m_new, d_off, p_init)
  vapply(seq_len(N_POINTS), function(k) {
    p <- jit(p_init); v <- gq_at(f_on, p)
    lp(f_on, p) - lp(f_off, p) - sum(vapply(ll_names, function(x) sum(v[[x]]), 0))
  }, numeric(1))
}
d6 <- c(options_off = max(abs(check_ll(d_new, function(p) jitter(p, 1:d_new$S, seq_len(d_new$L))))),
        visual_options = max(abs(check_ll(d_vis, function(p) jitter(p, d_vis$lt_species_idx, seq_len(d_vis$L))))),
        edna_options = max(abs(check_ll(d3, jitter3))))
# per segment, Poisson counts: log_lik_seg against dpois at the model's mean
d_ll <- modifyList(d_new, list(use_log_lik = 1L))
p6 <- drop_empty(joint_init(d_ll)()); f6 <- carrier(m_new, d_ll, p6)
seg6 <- vapply(seq_len(N_POINTS), function(k) {
  v <- gq_at(f6, jitter(p6, 1:d_ll$S, seq_len(d_ll$L)))
  max(vapply(seq_len(d_ll$L), function(l) {
    esw <- matrix(v$esw_bft, d_ll$L)[l, d_ll$seg_bft]
    mu <- exp(v$log_lambda_seg[, d_ll$lt_species_idx[l]] - log(v$mean_group_size[l]) +
              log(2 * d_ll$seg_l * esw))
    max(abs(matrix(v$log_lik_seg, d_ll$L)[l, ] - dpois(matrix(d_ll$seg_count, d_ll$L)[l, ], mu, log = TRUE)))
  }, 0))
}, numeric(1))
cat(sprintf("6. pointwise log-likelihoods vs the likelihood, max |difference| over %d points: options off %.2e, visual options %.2e, eDNA options %.2e; log_lik_seg vs dpois %.2e\n",
            N_POINTS, d6[1], d6[2], d6[3], max(seg6)))
if (max(d6) > 1e-6 || max(seg6) > 1e-6) { cat("   FAIL\n"); fail <- TRUE }

# ---- 7. Per-plate curves as data, lognormal per-species bottle noise -------
pc7 <- data.frame(alpha_ct = c(37.2, 38.1, 36.8, 37.6, 38.4), beta_ct = c(1.46, 1.50, 1.45, 1.48, 1.52))
sh7 <- list(gamma0_ct = 0.3, gamma1_ct = -0.4, sigma0_ct = 0.15, kappa = 0.9)
d7 <- format_stan_data_joint(sim3, use_visual = 0L, qpcr_curve = "plates", plate_curves = pc7,
                             qpcr_shared = sh7, zdepth = "smooth", ct_sd = "conditional",
                             ct_mean = "conditional", ct_nu = 3, mb_pi = "KachelEtAl_bbqm",
                             bottle_noise_dist = 2L, bottle_theta = "species", M_max = 64L)
stopifnot(d7$qpcr_curve_model == 2L, d7$N_plate == 5L, all(d7$alpha_ct_fixed == pc7$alpha_ct),
          d7$gamma0_ct == sh7$gamma0_ct, d7$kappa == sh7$kappa, d7$bottle_noise_dist == 2L,
          d7$bottle_theta_shared == 0L, d7$ct_nu == 3)
e7 <- format_stan_data_gp2d_bathysp(sim3$edna, prediction_n = 2L, mb_phi = "empirical",
                                    qpcr_curve = "plates", plate_curves = pc7, zdepth = "smooth")$stan_data
e7 <- modifyList(e7, d7[c("coords", "INDICES", "M", "L_hsgp", "coord_scale", "prior_gp_l_shape",
                          "prior_gp_l_scale", "prior_gp_sigma_shape", "prior_gp_sigma_rate",
                          "B_bathy", "K_bathy", "prior_mu_sp_mu", "prior_mu_sp_sig",
                          "prior_beta_bathy_sig", "log_zsample_effect", "use_bottle_noise",
                          "bottle_noise_dist", "bottle_theta_shared", "prior_cv_bottle_sig",
                          "use_junk_noise", "junk_noise_dist", "prior_cv_junk_sig", "ct_sd_cond",
                          "ct_mean_cond", "ct_nu", "mb_pi_form", "gamma0_ct", "gamma1_ct", "sigma0_ct",
                          "kappa")])
stopifnot(e7$qpcr_curve_model == 2L, all(e7$alpha_ct_fixed == d7$alpha_ct_fixed),
          all(e7$beta_ct_fixed == d7$beta_ct_fixed), all(e7$mb_log_amp == 0), e7$N_amp_free == 0L)
e7$m_hsgp <- as.array(apply(d7$INDICES, 2, max)); e7$prior_gp_l_family <- 1L
e7$pred_coords <- d7$coords[seq_len(e7$N_pred), , drop = FALSE]
e7$B_bathy_pred <- d7$B_bathy[seq_len(e7$N_pred), , drop = FALSE]
stopifnot(all(vapply(shared3, function(k) isTRUE(all.equal(as.vector(as.matrix(e7[[k]])),
                                                           as.vector(as.matrix(d7[[k]])))), logical(1))))
jitter7 <- function(p) {
  p <- drop_empty(jitter3(p))
  p$cv_bottle <- p$cv_bottle * exp(rnorm(length(p$cv_bottle), 0, 0.3))
  p
}
p7 <- drop_empty(joint_init(d7)())
stopifnot(length(p7$cv_bottle) == d7$S, is.null(p7$alpha_ct_plate))
f_j7 <- carrier(m_new, d7, p7); f_e7 <- carrier(m_edna, e7, to_edna(p7))
d7d <- vapply(seq_len(N_POINTS), function(k) {
  p <- jitter7(p7)
  lp(f_j7, p) - lp(f_e7, to_edna(p))
}, numeric(1))
d7l <- max(abs(check_ll(d7, jitter7)))
cat(sprintf("7. per-plate curves as data, lognormal per-species bottle noise: vs HSGP4eDNA's hsgp_2d_bathysp.stan, spread of the difference over %d points = %.2e; pointwise log-likelihoods vs the likelihood %.2e\n",
            N_POINTS, diff(range(d7d)), d7l))
if (diff(range(d7d)) > TOL || d7l > 1e-6) { cat("   FAIL\n"); fail <- TRUE }

# ---- 8. Mechanistic phi, NB aliquots, no offset, junk weight free -----------
d8 <- format_stan_data_joint(sim3, use_visual = 0L, qpcr_curve = "plates", plate_curves = pc7,
                             qpcr_shared = sh7, zdepth = "smooth", ct_sd = "conditional",
                             ct_mean = "conditional", ct_nu = 3, mb_phi = "mechanistic",
                             mb_nb = "estimated", mb_beta0 = "zero", bottle_noise_dist = 2L,
                             bottle_theta = "species", M_max = 64L)
stopifnot(d8$mb_phi_model == 1L, d8$mb_nb == 1L, d8$mb_beta0_free == 0L, d8$mb_junk_amp_free == 1L)
mech8 <- c("mb_phi_model", "mb_junk_amp_free", "prior_log_w_junk_mu", "prior_log_w_junk_sig", "mb_nb",
           "mb_alpha_cv", "prior_alpha_cv_nb_sig", "mb_beta0_free")
e8 <- format_stan_data_gp2d_bathysp(sim3$edna, prediction_n = 2L, mb_phi = "mechanistic",
                                    qpcr_curve = "plates", plate_curves = pc7, zdepth = "smooth")$stan_data
e8 <- modifyList(e8, d8[c("coords", "INDICES", "M", "L_hsgp", "coord_scale", "prior_gp_l_shape",
                          "prior_gp_l_scale", "prior_gp_sigma_shape", "prior_gp_sigma_rate",
                          "B_bathy", "K_bathy", "prior_mu_sp_mu", "prior_mu_sp_sig",
                          "prior_beta_bathy_sig", "log_zsample_effect", "use_bottle_noise",
                          "bottle_noise_dist", "bottle_theta_shared", "prior_cv_bottle_sig",
                          "use_junk_noise", "junk_noise_dist", "prior_cv_junk_sig", "ct_sd_cond",
                          "ct_mean_cond", "ct_nu", "mb_pi_form", "gamma0_ct", "gamma1_ct", "sigma0_ct",
                          "kappa", mech8)])
stopifnot(e8$mb_phi_model == 1L, e8$mb_nb == 1L, all(e8$mb_log_amp == 0), e8$N_amp_free == 0L)
e8$m_hsgp <- as.array(apply(d8$INDICES, 2, max)); e8$prior_gp_l_family <- 1L
e8$pred_coords <- d8$coords[seq_len(e8$N_pred), , drop = FALSE]
e8$B_bathy_pred <- d8$B_bathy[seq_len(e8$N_pred), , drop = FALSE]
stopifnot(all(vapply(shared3, function(k) isTRUE(all.equal(as.vector(as.matrix(e8[[k]])),
                                                           as.vector(as.matrix(d8[[k]])))), logical(1))))
jitter8 <- function(p) {
  p <- jitter7(p)
  p$log_w_junk <- array(rnorm(1, 0, 0.5)); p$alpha_cv_nb <- array(exp(rnorm(1, log(0.1), 0.7)))
  p
}
p8 <- drop_empty(joint_init(d8)())
stopifnot(length(p8$alpha_cv_nb) == 1L, length(p8$log_w_junk) == 1L)
to_edna8 <- function(p) c(to_edna(p), p[c("log_w_junk", "alpha_cv_nb")])
f_j8 <- carrier(m_new, d8, p8); f_e8 <- carrier(m_edna, e8, to_edna8(p8))
d8d <- vapply(seq_len(N_POINTS), function(k) {
  p <- jitter8(p8)
  lp(f_j8, p) - lp(f_e8, to_edna8(p))
}, numeric(1))
d8l <- max(abs(check_ll(d8, jitter8)))
# R's mb_mech_terms() against the Stan function, at random aliquots
fn <- cmdstan_model(write_stan_file(paste(c("functions {",
        readLines(file.path(HSGP4EDNA_DIR, "stan", "include", "edna_functions.stan")), "}"), collapse = "\n")),
        compile = FALSE)
fn$compile(compile_standalone = TRUE, quiet = TRUE)
d8r <- max(vapply(seq_len(N_POINTS), function(k) {
  K <- d8$S + 1L; R <- 6L
  LL <- matrix(rnorm(R * K, 0, 3), R, K); lw <- c(rep(0, d8$S), rnorm(1, 0, 0.5)); b0 <- rnorm(1, 0, 0.3)
  max(vapply(c(0, exp(rnorm(1, log(0.01), 1))), function(ik) {
    mt <- mb_mech_terms(LL, lw, b0, ik)
    max(vapply(seq_len(R), function(i) {
      st <- fn$functions$edna_mb_mech_log_pi_phi_nb(LL[i, ], lw, b0, ik)
      max(abs(st[, 1] - mt$lpi[i, ]), abs(st[, 2] - mt$l1mpi[i, ]), abs(st[, 3] - mt$lphi[i, ]),
          abs(st[, 4] - mt$Lo[i, ]))
    }, 0))
  }, 0))
}, 0))
cat(sprintf("8. mechanistic phi, NB aliquots, no offset, junk weight free: vs HSGP4eDNA's hsgp_2d_bathysp.stan, spread of the difference over %d points = %.2e; pointwise log-likelihoods vs the likelihood %.2e; R mb_mech_terms() vs Stan %.2e\n",
            N_POINTS, diff(range(d8d)), d8l, d8r))
if (diff(range(d8d)) > TOL || d8l > 1e-6 || d8r > 1e-8) { cat("   FAIL\n"); fail <- TRUE }

if (fail) { cat("\nJOINT EXACTNESS FAILED\n"); quit(status = 1) }
cat("\nJOINT EXACTNESS PASSED\n")
