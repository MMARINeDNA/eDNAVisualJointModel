# =============================================================================
# functions_joint.R
#
# Joint simulator: ONE latent animal-density field per species, observed by
# both eDNA sampling (stations) and visual line-transect surveys (segments).
#
#   sim <- simulate_joint(seed = 1)
#   sim$edna     # shaped like HSGP4eDNA's simulate_bathysp() output
#   sim$visual   # shaped like simulate_visual() output
#
# The field is HSGP4eDNA's `bathysp` truth (simulate_field_bathysp()), drawn
# jointly over the union of station and segment locations so the two data
# sources see the same realisation:
#   log lambda_s(x) = mu_s + f_s(X, Y) + B(Z_bathy) . beta_s     (animals / km^2)
# The bottom-depth spline basis is built from all locations (stations and
# segments) so both sources share one h_s(Z_bathy).
#
# Observation models are unchanged from the single-source simulators:
#   eDNA   simulate_edna_obs() (HSGP4eDNA): qPCR on hake, junk-background
#          metabarcoding on all species
#   visual simulate_lt_sightings(): half-normal detection, empirical group
#          sizes, for the cetaceans (lt_species); with sea_state = TRUE,
#          segment Beaufort (draw_sea_state()) scales each detection scale by
#          exp(beta_bft_truth * (Beaufort - BFT_CENTRE)); with visibility =
#          TRUE, segment visibility (draw_visibility()) likewise by
#          exp(beta_vis_truth * (visibility - VIS_CENTRE))
# Because each sub-object has its single-source shape, every eDNA-only and
# visual-only fitting tool works on it unchanged.
# =============================================================================

source("R/functions_visual.R")

simulate_joint <- function(seed = 1L, n_stations = 200L,
                           sample_depths = 0, zsample_pref = NULL,
                           n_transects = 35L, seg_length = 10, w = 5.0, df = 4L,
                           gp_params  = default_gp_params(),
                           lt_species = c("humpback", "pwsd"),
                           sp_params  = lt_species_params(),
                           sea_state  = FALSE, visibility = FALSE,
                           edna_obs_args = list()) {
  set.seed(seed)
  dom <- LT_DOMAIN
  S <- length(gp_params)
  sp_common <- c("Pacific hake", "Humpback whale", "Pacific white-sided dolphin")
  conv_factor <- c(hake = 10, humpback = 200, pwsd = 110, junk = 10)
  vol_filtered <- 2.5; vol_aliquot <- 2

  # ---- Designs -----------------------------------------------------------
  # eDNA stations as in simulate_bathysp(); samples = station x sample depth,
  # dropping samples below the sea floor.
  stations <- data.frame(station = seq_len(n_stations),
                         X = runif(n_stations, 0, dom$X_km_max),
                         Y = runif(n_stations, 0, dom$Y_km_max))
  stations$Z_bathy <- draw_bathy(n_stations)
  samples <- tidyr::expand_grid(stations, Z_sample = sample_depths)
  samples <- samples[samples$Z_sample <= samples$Z_bathy, ]
  samples$depth_idx <- match(samples$Z_sample, sample_depths)
  samples$sample_id <- seq_len(nrow(samples))

  segments <- lt_design(n_transects, seg_length, dom)
  segments$Z_bathy <- draw_bathy(nrow(segments))

  # ---- One field over all locations (stations first, then segments) --------
  locs <- rbind(stations[, c("X", "Y", "Z_bathy")], segments[, c("X", "Y", "Z_bathy")])
  locs$source <- rep(c("station", "segment"), c(n_stations, nrow(segments)))
  field <- simulate_field_bathysp(locs, gp_params, df = df)
  st  <- seq_len(n_stations)
  sgi <- n_stations + seq_len(nrow(segments))

  # ---- eDNA observations ---------------------------------------------------
  rows <- st[samples$station]                       # sample -> field row
  lambda_si <- exp(field$log_lambda_si[rows, , drop = FALSE])
  zse <- zsample_effect_matrix(samples$Z_sample, S, sample_depths, zsample_pref)
  # edna_obs_args: further simulate_edna_obs() options, e.g. qpcr_plates (a
  # standard curve per plate, with standards), mb_dilution, ct_sd_cond
  eo  <- do.call(simulate_edna_obs, c(list(lambda_si, zse, conv_factor = conv_factor,
                                           vol_filtered = vol_filtered, vol_aliquot = vol_aliquot),
                                      edna_obs_args))
  edna <- list(
    meta = list(n_species = S, sp_names = vapply(gp_params, `[[`, character(1), "name"),
                sp_common = sp_common, conv_factor = conv_factor,
                vol_filtered = vol_filtered, vol_aliquot = vol_aliquot,
                N = nrow(samples), N_qpcr_long = eo$N_qpcr_long, N_mb_long = eo$N_mb_long,
                X_km_max = dom$X_km_max, Y_km_max = dom$Y_km_max, seed = seed),
    design = list(stations = stations, samples = samples,
                  n_qpcr_rep_i = eo$n_qpcr_rep_i, n_mb_rep_i = eo$n_mb_rep_i),
    truth = list(gp_field_si = field$gp_field_si[rows, , drop = FALSE],
                 bathy_effect_si = field$bathy_effect_si[rows, , drop = FALSE],
                 lambda_true_si = lambda_si, C_obs_si = eo$C_obs_si,
                 zsample_effect = zse, gp_params = gp_params, qpcr_params = eo$qpcr_params,
                 beta_bathy_true = field$beta_bathy_true, bathy_spline = field$bathy_spline),
    observed = eo$observed)

  # ---- Visual observations -------------------------------------------------
  # Sea state is drawn after the field and the eDNA data, so those match the
  # sea_state = FALSE draw for the same seed.
  if (sea_state) segments$bft <- draw_sea_state(segments, dom)
  if (visibility) segments$vis <- draw_visibility(segments, dom)   # after the sea state
  pick <- function(m) { m <- m[sgi, match(lt_species, names(gp_params)), drop = FALSE]
                        colnames(m) <- lt_species; m }
  log_lambda_seg <- pick(field$log_lambda_si)
  observed_lt <- lapply(setNames(lt_species, lt_species), function(sp)
    simulate_lt_sightings(segments, exp(log_lambda_seg[, sp]), sp_params[[sp]], w))
  visual <- list(
    meta = list(seed = seed, species = lt_species, w = w, domain = dom, sea_state = sea_state,
                visibility = visibility),
    design = list(segments = segments),
    truth = list(log_lambda = log_lambda_seg, gp_field = pick(field$gp_field_si),
                 bathy_effect = pick(field$bathy_effect_si),
                 spline_setup = field$bathy_spline, gp_params = gp_params[lt_species],
                 beta_bathy_true = field$beta_bathy_true[match(lt_species, names(gp_params)), , drop = FALSE],
                 sp_params = sp_params[lt_species]),
    observed = observed_lt)

  list(edna = edna, visual = visual,
       field = c(field, list(locations = locs)),
       meta = list(seed = seed, domain = dom, lt_species = lt_species))
}

# -----------------------------------------------------------------------------
# real_joint_object(): the real eDNA and visual objects (R/01_load_muri.r) in
# simulate_joint()'s shape, so format_stan_data_joint() and fit_joint() apply.
# There is no truth (field = NULL). The bottom-depth spline gets one setup
# built from the bottles' and segments' depths together, as the simulator
# shares one between its halves (otherwise each formatter would place its own
# knots and the two bases would differ).
# -----------------------------------------------------------------------------
real_joint_object <- function(edna = readRDS("data/processed/muri_edna.rds"),
                              visual = readRDS("data/processed/muri_visual.rds"), df = 4L) {
  stopifnot(isTRUE(all.equal(c(edna$meta$X_km_max, edna$meta$Y_km_max),
                             c(visual$meta$domain$X_km_max, visual$meta$domain$Y_km_max))))
  setup <- bathy_spline_basis(c(edna$design$samples$Z_bathy, visual$design$segments$Z_bathy), df = df)$setup
  edna$truth$bathy_spline <- setup
  visual$truth$spline_setup <- setup
  list(edna = edna, visual = visual, field = NULL,
       meta = list(seed = NA, domain = visual$meta$domain, lt_species = visual$meta$species,
                   real = TRUE))
}

# Sanity check that the two sources share one field: for station/segment
# pairs closer than `max_km`, the true log density (per species) should agree
# up to the GP's short-range variation and the independent bottom-depth draws.
joint_field_agreement <- function(sim, max_km = 10) {
  L <- sim$field$locations
  st <- which(L$source == "station"); sg <- which(L$source == "segment")
  d <- sqrt(outer(L$X[st], L$X[sg], "-")^2 + outer(L$Y[st], L$Y[sg], "-")^2)
  near <- which(d < max_km, arr.ind = TRUE)
  if (!nrow(near)) return(NULL)
  i <- st[near[, 1]]; j <- sg[near[, 2]]
  f <- sim$field$gp_field_si
  data.frame(species = sim$field$species, n_pairs = nrow(near),
             cor_gp_field = vapply(seq_len(ncol(f)), function(s) cor(f[i, s], f[j, s]), numeric(1)))
}

# -----------------------------------------------------------------------------
# format_stan_data_joint(): Stan data for stan/hsgp_joint.stan from a
# simulate_joint() object (or any object with the same $edna / $visual shape).
#
#   use_edna, use_visual  which likelihoods enter (1/1 joint; 1/0 eDNA-only;
#                         0/1 visual-only). Everything else - field, priors,
#                         basis - is identical across the three, so they differ
#                         only in the data used.
#   conv_free             species names whose eDNA conversion factor is
#                         estimated (log_conv ~ normal(prior_log_conv)); the
#                         rest stay fixed at sim$edna$meta$conv_factor.
#   prior_mu_sp           list(mu, sig) for the log-density intercepts, by
#                         species name (+ "junk"). Default: HSGP4eDNA's
#                         prior_mu_sp_default(), normal(-5, 2) for the
#                         cetaceans (as in the visual model) and normal(2, 1.5)
#                         for the others and junk.
#   bft_species           line-transect species with the sea-state (Beaufort)
#                         covariate on detection. Default: each species' `use_bft`
#                         setting in sp_params if present, else every species
#                         whenever the segments carry a `bft` column (as
#                         format_stan_data_visual()). character(0) = none.
#   vis_species           line-transect species with the visibility covariate
#                         on detection. Default: each species' `use_vis` setting
#                         in sp_params (none if unset). character(0) = none.
#   qpcr_curve            "fixed" (one known curve), "estimated" (per-plate
#                         curves from the standards, which the eDNA object must
#                         carry as observed$qpcr_std_*; HSGP4eDNA v1.9) or
#                         "plates" (per-plate curves given as data, from a
#                         standards-only fit: plate_curves, else the eDNA
#                         object's truth$qpcr_params$plates or
#                         truth$qpcr_curves, with the fixed Ct-noise terms and
#                         detection rate of truth$qpcr_params; HSGP4eDNA v1.18)
#   plate_curves          data frame with alpha_ct and beta_ct per plate (in
#                         plate-index order) for qpcr_curve = "plates"; NULL
#                         takes them from the eDNA object
#   qpcr_shared           list replacing the fixed Ct-noise terms and detection
#                         rate (any of gamma0_ct, gamma1_ct, sigma0_ct, kappa),
#                         e.g. from the standards-only fit that gave
#                         plate_curves; NULL keeps the eDNA object's
#   bottle_noise_dist     between-bottle noise family: 1 = gamma (HSGP4eDNA's
#                         default), 2 = non-centred lognormal (cv_bottle is
#                         then the SD of log g); NULL keeps the default
#   bottle_theta          "shared" (one bottle spread for all species) or
#                         "species" (one each); NULL keeps HSGP4eDNA's default
#                         (its BOTTLE_THETA environment variable, "shared")
#   zdepth                "none" or "smooth" (per-species spline in sampling
#                         depth on the eDNA copies; HSGP4eDNA v1.10; needs at
#                         least four distinct sampling depths)
#   ct_sd                 "expected" or "conditional" (the Ct-noise SD bounded
#                         at low copies; HSGP4eDNA v1.12)
#   ct_mean               "expected" (the qPCR vignette) or "conditional" (a
#                         detected well's Ct mean at the copies given
#                         detection, lam / (1 - exp(-lam)), as Shelton et al.
#                         (2026) and bbqm; HSGP4eDNA v1.16)
#   ct_nu                 0 (normal Ct noise) or the degrees of freedom of
#                         Student-t Ct noise for detected wells, same scale
#                         (HSGP4eDNA v1.17; Shelton et al. 2022 used 3)
#   mb_pi                 metabarcoding expected read share (HSGP4eDNA v1.15):
#                         "SheltonEtAl2026_ModelB" (every category at its
#                         copies given presence; the model before this option)
#                         or "KachelEtAl_bbqm" (the other categories at their
#                         mean copies; HSGP4eDNA's default from v1.15). Every
#                         amplification weight is 1 (MarVer1). Empirical
#                         phi only
#   mb_phi                metabarcoding overdispersion: "empirical" (the
#                         fitted curve in beta0_phi, gamma0_phi, gamma1_phi;
#                         the model before this option) or "mechanistic"
#                         (derived from the aliquot copies, from Kachel's bbqm;
#                         HSGP4eDNA v1.7 and v1.19), with:
#     mb_nb               aliquot copies "poisson", "estimated" (negative
#                         binomial, alpha_cv = 1 / sqrt(kappa) a parameter
#                         with a half-normal(0, mb_alpha_cv_prior) prior, as
#                         bbqm) or "fixed" (at mb_alpha_cv)
#     mb_beta0            "zero" (no offset on log phi, bbqm's form) or "free"
#                         (beta0_phi ~ normal(0, 1) as a global offset)
#     mb_junk_amp_free    TRUE: the junk's log amplification weight is a
#                         parameter ~ normal(0, 1) (HSGP4eDNA's default);
#                         FALSE: 0, as every species'
#   edna_data             "all" (qPCR and metabarcoding) or "mb" (the field
#                         qPCR wells dropped, metabarcoding only; the qPCR
#                         standards are kept, so the curves are still
#                         estimated, but they no longer touch the field)
#   junk_noise_dist       1 = centred gamma (HSGP4eDNA's default), 2 =
#                         non-centred lognormal; NULL keeps the default. The
#                         centred form mixes badly when the junk spread is near
#                         0, as on HSGP4eDNA v1.7+'s simulator (junk redrawn per
#                         replicate) once dilutions are modelled (cv_junk R-hat
#                         1.58, ESS 7; non-centred R-hat 1.02, same recovery)
#   Dilution offsets and per-bottle filtered volume are taken from the eDNA
#   object whenever it carries them (observed$qpcr_log_dilution,
#   observed$mb_log_dilution, design$samples$vol_filtered); without them
#   every offset is 0 and every bottle at meta$vol_filtered.
#   These options are set here, not from HSGP4eDNA's QPCR_CURVE / ZDEPTH /
#   CT_SD / CT_MEAN / CT_NU / MB_PI / MB_PHI / MB_NB / MB_BETA0 environment variables, so a joint fit's model does not
#   change with the environment.
#   nb_species            line-transect species with negative-binomial segment
#                         counts. Default: each species' `use_nb` setting in
#                         sp_params (none if unset). character(0) = none.
#   nb_inv_sqrt_sd        half-normal prior sd on 1 / sqrt(phi_nb)
#   pred                  prediction points (data frame with X, Y in km and,
#                         optionally, Z_bathy in m) for log_lambda_pred; without
#                         Z_bathy the bottom-depth term is its average over the
#                         design (the spline is centred), as for the simulated
#                         maps. NULL = none
#   use_ppc               1 = the detected-distance and group-size predictive
#                         summaries in the generated quantities
#   use_log_lik           1 = the pointwise log-likelihoods (log_lik_qpcr,
#                         log_lik_std, log_lik_mb, log_lik_det, log_lik_seg) in
#                         the generated quantities, for LOO (R/loo_joint.r)
#   The hazard-rate shape's lower bound comes from each species' b_min in
#   sp_params (format_stan_data_visual(); default 1).
#
# Coordinates of both sources are normalised by the DOMAIN extents, and the
# design-based GP prior is built from the union of station and segment
# locations (sample locations only - no detections).
# The eDNA observation data come from HSGP4eDNA's format_stan_data_gp2d_bathysp()
# and the visual data from format_stan_data_visual() (its detection key,
# hazard-rate prior and per-species truncation carry over). With any species
# using the covariate, every species' segments and detections are binned to the
# same Beaufort levels (they share the segments); the covariate is switched on
# per species.
# -----------------------------------------------------------------------------
format_stan_data_joint <- function(sim, use_edna = 1L, use_visual = 1L,
                                   conv_free = character(0),
                                   prior_log_conv = c(mu = log(100), sig = 2),
                                   prior_mu_sp = NULL,
                                   bft_species = NULL,
                                   vis_species = NULL,
                                   nb_species = NULL, nb_inv_sqrt_sd = 1.0,
                                   qpcr_curve = c("fixed", "estimated", "plates"),
                                   plate_curves = NULL, qpcr_shared = NULL,
                                   zdepth = c("none", "smooth"),
                                   ct_sd = c("expected", "conditional"),
                                   ct_mean = c("expected", "conditional"),
                                   ct_nu = 0,
                                   mb_pi = c("SheltonEtAl2026_ModelB", "KachelEtAl_bbqm"),
                                   mb_phi = c("empirical", "mechanistic"),
                                   mb_nb = c("estimated", "poisson", "fixed"),
                                   mb_alpha_cv = 0, mb_alpha_cv_prior = 0.1,
                                   mb_beta0 = c("zero", "free"), mb_junk_amp_free = TRUE,
                                   edna_data = c("all", "mb"),
                                   junk_noise_dist = NULL,
                                   bottle_noise_dist = NULL, bottle_theta = NULL,
                                   pred = NULL, use_ppc = 1L, use_log_lik = 0L,
                                   HSGP_M = NULL, HSGP_C = c(1.5, 1.5),
                                   M_max = GP_BASIS_BUDGET) {
  qpcr_curve <- match.arg(qpcr_curve); zdepth <- match.arg(zdepth); ct_sd <- match.arg(ct_sd)
  ct_mean <- match.arg(ct_mean); mb_pi <- match.arg(mb_pi); edna_data <- match.arg(edna_data)
  mb_phi <- match.arg(mb_phi); mb_nb <- match.arg(mb_nb); mb_beta0 <- match.arg(mb_beta0)
  if (mb_phi == "mechanistic" && mb_nb == "fixed" && !(is.finite(mb_alpha_cv) && mb_alpha_cv > 0))
    stop("mb_nb = \"fixed\" needs mb_alpha_cv > 0 (1 / sqrt(kappa))")
  stopifnot(length(ct_nu) == 1, is.finite(ct_nu), ct_nu >= 0)
  dom    <- sim$meta$domain
  lt     <- sim$meta$lt_species
  sp_all <- names(sim$edna$meta$sp_names)            # hake, humpback, pwsd
  S      <- length(sp_all)
  coord_centre <- c(dom$X_km_max, dom$Y_km_max) / 2
  coord_scale  <- coord_centre
  norm <- function(xy) sweep(sweep(as.matrix(xy), 2, coord_centre, "-"), 2, coord_scale, "/")

  # eDNA observation data (its own coords / GP prior / basis are replaced below)
  ed  <- format_stan_data_gp2d_bathysp(sim$edna, prediction_n = 2L, mb_phi = "empirical",
                                       qpcr_curve = qpcr_curve, zdepth = zdepth,
                                       plate_curves = plate_curves)$stan_data
  if (!is.null(qpcr_shared)) {
    stopifnot(all(names(qpcr_shared) %in% c("gamma0_ct", "gamma1_ct", "sigma0_ct", "kappa")))
    ed[names(qpcr_shared)] <- lapply(qpcr_shared, as.numeric)
  }
  ed$ct_sd_cond <- as.integer(ct_sd == "conditional")
  ed$ct_mean_cond <- as.integer(ct_mean == "conditional")
  ed$ct_nu <- as.numeric(ct_nu)
  ed$mb_pi_form <- if (mb_pi == "SheltonEtAl2026_ModelB") 1L else 2L
  # metabarcoding overdispersion, set here rather than from HSGP4eDNA's
  # environment variables (mb_phi_data()); the species' weights stay equal
  mech <- mb_phi == "mechanistic"
  ed$mb_phi_model <- as.integer(mech)
  ed$mb_junk_amp_free <- as.integer(mech && isTRUE(mb_junk_amp_free))
  ed$prior_log_w_junk_mu <- 0; ed$prior_log_w_junk_sig <- 1
  ed$mb_nb <- if (mech) match(mb_nb, c("poisson", "estimated", "fixed")) - 1L else 0L
  ed$mb_alpha_cv <- if (mech && mb_nb == "fixed") as.numeric(mb_alpha_cv) else 0
  ed$prior_alpha_cv_nb_sig <- as.numeric(mb_alpha_cv_prior)
  ed$mb_beta0_free <- as.integer(!mech || mb_beta0 == "free")
  if (edna_data == "mb") {          # no field qPCR wells
    ed$N_qpcr_long <- 0L
    ed$qpcr_sample_idx <- ed$qpcr_detect <- ed$qpcr_plate_idx <- integer(0)
    ed$qpcr_ct <- ed$qpcr_log_dilution <- numeric(0)
  }
  if (!is.null(bottle_noise_dist)) {
    stopifnot(bottle_noise_dist %in% 1:2)
    ed$bottle_noise_dist <- as.integer(bottle_noise_dist)
  }
  if (!is.null(bottle_theta)) ed$bottle_theta_shared <- as.integer(match.arg(bottle_theta, c("shared", "species")) == "shared")
  if (!is.null(junk_noise_dist)) {
    stopifnot(junk_noise_dist %in% 1:2)
    ed$junk_noise_dist <- as.integer(junk_noise_dist)
  }
  smp <- sim$edna$design$samples
  seg <- sim$visual$design$segments

  # Design-based GP prior from the union of station and segment locations
  design_xy <- unique(rbind(as.matrix(smp[, c("X", "Y")]), as.matrix(seg[, c("X", "Y")])))
  gp_prior <- gp_prior_from_design(design_xy, domain_range = c(dom$X_km_max, dom$Y_km_max),
                                   coord_scale = coord_scale, M_max = M_max, c = HSGP_C[1])
  if (is.null(HSGP_M)) HSGP_M <- gp_prior$HSGP_M
  INDICES <- as.matrix(do.call(tidyr::expand_grid, lapply(HSGP_M, seq_len)))

  # Visual data per line-transect species. Species using the sea-state
  # covariate: from each species' use_bft setting, else whenever the segments
  # carry Beaufort (format_stan_data_visual()'s default).
  if (is.null(bft_species)) {
    has_bft <- !is.null(seg$bft)
    bft_species <- lt[vapply(lt, function(sp) {
      ub <- sim$visual$truth$sp_params[[sp]]$use_bft
      if (is.null(ub)) has_bft else isTRUE(ub)
    }, logical(1))]
  }
  stopifnot(all(bft_species %in% lt))
  if (is.null(vis_species))
    vis_species <- lt[vapply(lt, function(sp) isTRUE(sim$visual$truth$sp_params[[sp]]$use_vis), logical(1))]
  stopifnot(all(vis_species %in% lt))
  if (is.null(nb_species))
    nb_species <- lt[vapply(lt, function(sp) isTRUE(sim$visual$truth$sp_params[[sp]]$use_nb == 1L), logical(1))]
  stopifnot(all(nb_species %in% lt))
  # With any species on the covariate, bin every species to the same levels
  # (use_bft = TRUE in the visual formatter); the switch is set per species below.
  # Likewise for visibility: the cells are shared, the switch is per species.
  any_bft <- length(bft_species) > 0
  any_vis <- length(vis_species) > 0
  vd <- lapply(setNames(lt, lt), function(sp)
    format_stan_data_visual(sim$visual, sp, HSGP_M = HSGP_M, use_bft = any_bft, use_vis = any_vis))
  stopifnot(all(vapply(vd, function(v) identical(v$seg_bft, vd[[1]]$seg_bft) &&
                         identical(v$bft_level, vd[[1]]$bft_level) &&
                         identical(v$vis_level, vd[[1]]$vis_level), logical(1))))
  stopifnot(isTRUE(all.equal(vd[[1]]$B_bathy, vd[[length(vd)]]$B_bathy)),
            ncol(vd[[1]]$B_bathy) == ed$K_bathy)
  pick <- function(field) vapply(vd, function(v) as.numeric(v[[field]]), numeric(1))
  picki <- function(field) vapply(vd, function(v) as.integer(v[[field]]), integer(1))

  # Intercept priors (species + junk)
  if (is.null(prior_mu_sp))
    prior_mu_sp <- lapply(prior_mu_sp_default(sp_all), setNames, c(sp_all, "junk"))

  conv_idx <- match(conv_free, sp_all)
  stopifnot(!anyNA(conv_idx))
  # the eDNA noise terms only when the eDNA data are used, or for the prior
  # predictive (neither likelihood), where they are drawn from their priors
  noise_on <- as.integer(use_edna == 1L || use_visual == 0L)

  # Prediction points: normalised coordinates and the bottom-depth basis (0 =
  # the design average when the points carry no depth). Depths are clamped to
  # the spline's boundary knots, where the natural spline would extrapolate.
  if (is.null(pred)) pred <- data.frame(X = numeric(0), Y = numeric(0))
  B_pred <- if (is.null(pred$Z_bathy) || !nrow(pred)) matrix(0, nrow(pred), ed$K_bathy) else {
    setup <- sim$visual$truth$spline_setup
    bathy_spline_basis(pmin(pmax(pred$Z_bathy, setup$bknots[1]), setup$bknots[2]), setup = setup)$B
  }

  sd <- list(
    use_edna = as.integer(use_edna), use_visual = as.integer(use_visual),
    # field
    S = S, D1 = 2L, M = as.integer(prod(HSGP_M)), INDICES = INDICES, L_hsgp = HSGP_C,
    coord_scale = coord_scale, K_bathy = ed$K_bathy,
    prior_gp_sigma_shape = gp_prior$prior_gp_sigma_shape,
    prior_gp_sigma_rate  = gp_prior$prior_gp_sigma_rate,
    prior_gp_l_shape = gp_prior$prior_gp_l_shape, prior_gp_l_scale = gp_prior$prior_gp_l_scale,
    prior_mu_sp_mu = as.numeric(prior_mu_sp$mu[c(sp_all, "junk")]),
    prior_mu_sp_sig = as.numeric(prior_mu_sp$sig[c(sp_all, "junk")]),
    prior_beta_bathy_sig = ed$prior_beta_bathy_sig,
    # eDNA
    N = ed$N, coords = norm(smp[, c("X", "Y")]), B_bathy = ed$B_bathy,
    log_zsample_effect = ed$log_zsample_effect, log_conv_factor = ed$log_conv_factor,
    log_vol_filtered = ed$log_vol_filtered, vol_aliquot = ed$vol_aliquot,
    N_qpcr_long = ed$N_qpcr_long, qpcr_sample_idx = ed$qpcr_sample_idx,
    qpcr_detect = ed$qpcr_detect, qpcr_ct = ed$qpcr_ct,
    N_mb_long = ed$N_mb_long, mb_sample_idx = ed$mb_sample_idx,
    mb_reads = ed$mb_reads, mb_total = ed$mb_total,
    alpha_ct = ed$alpha_ct, beta_ct = ed$beta_ct, kappa = ed$kappa,
    gamma0_ct = ed$gamma0_ct, gamma1_ct = ed$gamma1_ct, sigma0_ct = ed$sigma0_ct,
    prior_beta0_phi_mu = ed$prior_beta0_phi_mu, prior_beta0_phi_sig = ed$prior_beta0_phi_sig,
    prior_gamma0_phi_mu = ed$prior_gamma0_phi_mu, prior_gamma0_phi_sig = ed$prior_gamma0_phi_sig,
    prior_gamma1_phi_mu = ed$prior_gamma1_phi_mu, prior_gamma1_phi_sig = ed$prior_gamma1_phi_sig,
    # dilution offsets and per-bottle volume (HSGP4eDNA v1.8)
    qpcr_log_dilution = as.array(ed$qpcr_log_dilution), mb_log_dilution = as.array(ed$mb_log_dilution),
    log_vol_bottle = as.array(ed$log_vol_bottle),
    # qPCR curves (v1.9) and the Ct-noise SD bound (v1.12)
    qpcr_curve_model = ed$qpcr_curve_model, N_plate = ed$N_plate,
    alpha_ct_fixed = as.array(if (is.null(ed$alpha_ct_fixed)) numeric(0) else ed$alpha_ct_fixed),
    beta_ct_fixed = as.array(if (is.null(ed$beta_ct_fixed)) numeric(0) else ed$beta_ct_fixed),
    qpcr_plate_idx = as.array(ed$qpcr_plate_idx), N_std = ed$N_std,
    std_plate_idx = as.array(ed$std_plate_idx), std_detect = as.array(ed$std_detect),
    std_ct = as.array(ed$std_ct), std_log_copies = as.array(ed$std_log_copies),
    prior_alpha_ct = ed$prior_alpha_ct, prior_beta_ct = ed$prior_beta_ct, beta_ct_min = ed$beta_ct_min,
    prior_gamma0_ct = ed$prior_gamma0_ct, prior_gamma1_ct = ed$prior_gamma1_ct,
    prior_sigma0_ct_sig = ed$prior_sigma0_ct_sig, prior_logit_kappa = ed$prior_logit_kappa,
    ct_sd_cond = ed$ct_sd_cond,
    # Ct mean at the copies given detection (v1.16), metabarcoding read share (v1.15)
    ct_mean_cond = ed$ct_mean_cond, mb_pi_form = ed$mb_pi_form,
    # metabarcoding overdispersion: empirical or mechanistic (v1.7, v1.19)
    mb_phi_model = ed$mb_phi_model, mb_junk_amp_free = ed$mb_junk_amp_free,
    prior_log_w_junk_mu = ed$prior_log_w_junk_mu, prior_log_w_junk_sig = ed$prior_log_w_junk_sig,
    mb_nb = ed$mb_nb, mb_alpha_cv = ed$mb_alpha_cv, prior_alpha_cv_nb_sig = ed$prior_alpha_cv_nb_sig,
    mb_beta0_free = ed$mb_beta0_free,
    # Student-t Ct noise (v1.17; 0 = normal)
    ct_nu = ed$ct_nu,
    # sampling-depth smooth (v1.10; the formatter zeroes log_zsample_effect then)
    K_zdepth = ed$K_zdepth, B_zdepth = ed$B_zdepth, prior_beta_zdepth_sig = ed$prior_beta_zdepth_sig,
    # noise terms only when the eDNA data are used (else they would be
    # prior-only latent variables)
    use_bottle_noise = ed$use_bottle_noise * noise_on,
    bottle_noise_dist = ed$bottle_noise_dist, bottle_theta_shared = ed$bottle_theta_shared,
    prior_cv_bottle_sig = ed$prior_cv_bottle_sig,
    use_junk_noise = ed$use_junk_noise * noise_on, junk_noise_dist = ed$junk_noise_dist,
    prior_cv_junk_sig = ed$prior_cv_junk_sig,
    n_conv_free = length(conv_idx), conv_free_idx = as.array(as.integer(conv_idx)),
    prior_log_conv_mu = as.array(rep(prior_log_conv[["mu"]], length(conv_idx))),
    prior_log_conv_sig = as.array(rep(prior_log_conv[["sig"]], length(conv_idx))),
    # visual
    L = length(lt), lt_species_idx = as.array(match(lt, sp_all)),
    n_seg = nrow(seg), seg_coords = norm(seg[, c("X", "Y")]), B_bathy_seg = vd[[1]]$B_bathy,
    seg_l = as.numeric(seg$seg_l),
    seg_count = do.call(rbind, lapply(vd, function(v) as.integer(v$seg_count))),
    w = as.array(pick("w")),
    n_det = as.array(picki("n")), n_det_total = sum(picki("n")),
    det_x = as.array(unlist(lapply(vd, `[[`, "x"), use.names = FALSE)),
    det_s = as.array(as.integer(unlist(lapply(vd, `[[`, "s"), use.names = FALSE))),
    log_sigma_prior_mean = as.array(pick("log_sigma_prior_mean")),
    log_sigma_prior_sd = as.array(pick("log_sigma_prior_sd")),
    use_size_covar = as.array(picki("use_size_covar")), s_centre = as.array(pick("s_centre")),
    beta_size_prior_mean = as.array(pick("beta_size_prior_mean")),
    beta_size_prior_sd = as.array(pick("beta_size_prior_sd")),
    det_key = as.array(picki("det_key")),
    log_b_prior_mean = as.array(pick("log_b_prior_mean")),
    log_b_prior_sd = as.array(pick("log_b_prior_sd")),
    use_bft_covar = as.array(as.integer(lt %in% bft_species)),
    n_bft = vd[[1]]$n_bft, bft_level = as.array(vd[[1]]$bft_level),
    seg_bft = as.array(vd[[1]]$seg_bft),
    det_bft = as.array(as.integer(unlist(lapply(vd, `[[`, "det_bft"), use.names = FALSE))),
    beta_bft_prior_mean = as.array(pick("beta_bft_prior_mean")),
    beta_bft_prior_sd = as.array(pick("beta_bft_prior_sd")),
    use_vis_covar = as.array(as.integer(lt %in% vis_species)), vis_level = as.array(vd[[1]]$vis_level),
    beta_vis_prior_mean = as.array(pick("beta_vis_prior_mean")),
    beta_vis_prior_sd = as.array(pick("beta_vis_prior_sd")),
    use_nb = as.array(as.integer(lt %in% nb_species)), prior_nb_inv_sqrt_sd = nb_inv_sqrt_sd,
    S_max = as.array(picki("S_max")), group_size_dist = as.array(picki("group_size_dist")),
    mu_s_prior_shape = as.array(pick("mu_s_prior_shape")),
    mu_s_prior_rate = as.array(pick("mu_s_prior_rate")),
    phi_s_prior_shape = as.array(pick("phi_s_prior_shape")),
    phi_s_prior_rate = as.array(pick("phi_s_prior_rate")),
    mu_log_prior_mean = as.array(pick("mu_log_prior_mean")),
    mu_log_prior_sd = as.array(pick("mu_log_prior_sd")),
    sigma_log_prior_shape = as.array(pick("sigma_log_prior_shape")),
    sigma_log_prior_rate = as.array(pick("sigma_log_prior_rate")),
    b_min = as.array(pick("b_min")),
    # prediction grid and predictive summaries (generated quantities only)
    N_pred = nrow(pred), pred_coords = matrix(norm(pred[, c("X", "Y")]), nrow(pred), 2),
    B_bathy_pred = matrix(B_pred, nrow(pred), ed$K_bathy), use_ppc = as.integer(use_ppc),
    use_log_lik = as.integer(use_log_lik)
  )
  attr(sd, "gp_prior") <- gp_prior
  attr(sd, "species") <- sp_all
  sd
}

# -----------------------------------------------------------------------------
# Prediction grids for maps (format_stan_data_joint(pred = ...)).
#
# pred_grid_domain(): cell centres of a regular grid over the domain box, in
# km. The simulated domain has no bathymetry surface (draw_bathy() is drawn
# per location), so its grid carries no depth and the maps show the field at
# the design-average bottom-depth effect.
# pred_grid_real(): the same grid for the real domain, cells over water only,
# with ETOPO bottom depth; built once by R/make_pred_grid.r into
# data/processed/ (it needs sf, terra and the ETOPO cache).
# -----------------------------------------------------------------------------
pred_grid_domain <- function(domain = LT_DOMAIN, spacing = 20) {
  xs <- seq(spacing / 2, domain$X_km_max, by = spacing)
  ys <- seq(spacing / 2, domain$Y_km_max, by = spacing)
  g <- expand.grid(X = xs, Y = ys)
  attr(g, "spacing") <- spacing
  g
}

pred_grid_real <- function(spacing = 20) {
  f <- sprintf("data/processed/pred_grid_real_%gkm.rds", spacing)
  if (!file.exists(f)) stop(f, " not found: build it with Rscript R/make_pred_grid.r")
  readRDS(f)
}

# -----------------------------------------------------------------------------
# truth_on_grid(): the simulated truth at grid points. The simulator draws the
# GP only at the stations and segments, so the grid values are drawn from the
# GP conditional on that realisation (kriging mean plus a conditional draw):
# the same field, completed between the data, and the simulated dataset is
# unchanged. Drawn with Cholesky factors (not MASS::mvrnorm(), whose eigen()
# makes draws machine-dependent), from its own seed.
#   log lambda_grid = mu_s + f_s(grid), i.e. at the design-average bottom-depth
#   effect, as pred_grid_domain()'s maps
# Returns a list: log_lambda (grid x species), gp_field, dist_km (distance from
# each grid point to the nearest station or segment).
# -----------------------------------------------------------------------------
truth_on_grid <- function(sim, grid, seed = sim$meta$seed + 7919L, jitter = 1e-6) {
  locs <- as.matrix(sim$field$locations[, c("X", "Y")])
  g <- as.matrix(grid[, c("X", "Y")])
  gp <- sim$edna$truth$gp_params
  cross <- function(a, b, p) p$sigma^2 * exp(-0.5 * (outer(a[, 1], b[, 1], "-")^2 / p$lx^2 +
                                                     outer(a[, 2], b[, 2], "-")^2 / p$ly^2))
  set.seed(seed)
  f <- matrix(NA_real_, nrow(g), length(gp), dimnames = list(NULL, names(gp)))
  for (s in seq_along(gp)) {
    p <- gp[[s]]
    R <- chol(aniso_cov_2d(locs, p$sigma, p$lx, p$ly))           # as the simulator (with its jitter)
    A <- backsolve(R, t(cross(g, locs, p)), transpose = TRUE)    # R^-T K_obs,grid
    m <- crossprod(A, backsolve(R, sim$field$gp_field_si[, s], transpose = TRUE))
    V <- cross(g, g, p) - crossprod(A)
    Rg <- chol(V + diag(jitter * p$sigma^2 + 1e-8, nrow(g)), pivot = TRUE)
    z <- numeric(nrow(g)); z[attr(Rg, "pivot")] <- crossprod(Rg, rnorm(nrow(g)))
    f[, s] <- as.vector(m) + z
  }
  mu <- vapply(gp, `[[`, 0, "mu")
  d <- sqrt(outer(g[, 1], locs[, 1], "-")^2 + outer(g[, 2], locs[, 2], "-")^2)
  list(log_lambda = sweep(f, 2, mu, "+"), gp_field = f, dist_km = apply(d, 1, min))
}
