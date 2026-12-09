# =============================================================================
# compare_joint.r
#
# Roadmap Phase 5 check: on one simulate_joint() dataset, fit
# stan/hsgp_joint.stan as eDNA-only, visual-only and joint (same model, priors
# and basis; only the data differ), plus a joint fit with the cetaceans' eDNA
# conversion factors estimated. Compares field recovery (R^2, 95% CI width and
# coverage of the true log density at every station and segment) and
# hyperparameter recovery.
#
#   Rscript R/compare_joint.r
# Env: SEED (default 1), MODES (default "edna,visual,joint,joint_conv"),
#      CONV_FREE (species freed in joint_conv; default "humpback,pwsd"),
#      SEA_STATE (1: simulate segment Beaufort; default 0), BFT_SPECIES
#      (species with the sea-state covariate; default: both cetaceans when
#      SEA_STATE=1, else none; "none" fits without it, for contrast),
#      NB_SPECIES (species with negative-binomial segment counts; default
#      both cetaceans, "none" = Poisson), JUNK_NOISE_DIST (1 centred, 2
#      non-centred; default 2: the centred form mixes badly on HSGP4eDNA
#      v1.7+'s simulator, ROADMAP_2026-10-21 section 3 item 3), ADAPT_DELTA
#      (default 0.9), SIM_FILE (fit this saved simulate_joint() dataset
#      instead of simulating SEED here), GRID_KM (prediction grid spacing for
#      the maps, default 20; 0 = none), PPC (1 = predictive-check summaries,
#      default),
#      QPCR_PLATES (1: a standard curve per plate, with its standards, as
#      the real data; the fit then estimates the curves, QPCR_CURVE=estimated;
#      default 0), CT_COND (1: the Ct SD and mean at the expected copies given
#      detection, in the simulation and the fit, as the real fits' fix A;
#      default 0), CT_NU_SIM (degrees of freedom of the simulated Ct noise:
#      0, the default, is normal, > 0 Student-t, HSGP4eDNA v1.17), CT_NU (the
#      fit's; default CT_NU_SIM), QPCR_CURVE and ZDEPTH (the formatter's
#      switches; defaults "estimated" with QPCR_PLATES=1, else "fixed", and
#      "none"). With all of these at their defaults the data and fits are as
#      before.
#      CHAINS, WARMUP, SAMPLE (default 4 x 800/800), REFRESH (sampler
#      progress every REFRESH iterations; default 100, 0 = silent), OUT (default
#      outputs/joint/compare_s<SEED>; with SEA_STATE=1 compare_sea_s<SEED>, or
#      compare_sea_nobft_s<SEED> when BFT_SPECIES=none)
# Each mode's summary is saved as <OUT>/fit_<mode>.rds, so modes can run in
# separate processes; the tables and figure are (re)built from whatever
# summaries exist.
# MODES may include "prior" (neither likelihood: the prior predictive), saved
# as fit_prior.rds and kept out of the tables.
# Out: <OUT>/compare_{field,recovery,runs}.csv, <OUT>/compare_joint.{pdf,png};
#      with a grid, <OUT>/compare_grid.csv (recovery on the grid against the
#      truth completed there, truth_grid.rds) and compare_maps{,_sd}.png;
#      with PPC, ppc_visual_<mode>.png, ppc_edna_<mode>.png and, with a prior
#      fit, prior_pred.png
# =============================================================================

source("R/fit_joint.r")
suppressMessages(library(ggplot2))

env_int <- function(k, d) as.integer(Sys.getenv(k, d))
SEED  <- env_int("SEED", "1")
MODES <- strsplit(Sys.getenv("MODES", "edna,visual,joint,joint_conv"), ",")[[1]]
CONV_FREE <- strsplit(Sys.getenv("CONV_FREE", "humpback,pwsd"), ",")[[1]]
SEA_STATE <- env_int("SEA_STATE", "0") == 1L
BFT_SPECIES <- Sys.getenv("BFT_SPECIES", "")
BFT_SPECIES <- if (!nzchar(BFT_SPECIES)) NULL else if (BFT_SPECIES == "none") character(0) else
  strsplit(BFT_SPECIES, ",")[[1]]
NB_SPECIES <- Sys.getenv("NB_SPECIES", "humpback,pwsd")
NB_SPECIES <- if (NB_SPECIES == "none") character(0) else strsplit(NB_SPECIES, ",")[[1]]
JUNK_NOISE_DIST <- env_int("JUNK_NOISE_DIST", "2")
ADAPT_DELTA <- as.numeric(Sys.getenv("ADAPT_DELTA", "0.9"))
GRID_KM <- as.numeric(Sys.getenv("GRID_KM", "20"))
QPCR_PLATES <- env_int("QPCR_PLATES", "0") == 1L
CT_COND <- env_int("CT_COND", "0") == 1L
CT_NU_SIM <- as.numeric(Sys.getenv("CT_NU_SIM", "0"))
CT_NU <- as.numeric(Sys.getenv("CT_NU", as.character(CT_NU_SIM)))
QPCR_CURVE <- Sys.getenv("QPCR_CURVE", if (QPCR_PLATES) "estimated" else "fixed")
ZDEPTH <- Sys.getenv("ZDEPTH", "none")
# simulate_edna_obs() options; empty when all are off, so the data are as before
EDNA_OBS_ARGS <- c(if (QPCR_PLATES) list(qpcr_plates = list()),
                   if (CT_COND) list(ct_sd_cond = TRUE, ct_mean_cond = TRUE),
                   if (CT_NU_SIM > 0) list(ct_nu = CT_NU_SIM))
PPC <- env_int("PPC", "1")
OUT <- Sys.getenv("OUT", sprintf("outputs/joint/compare%s_s%d",
                                 if (!SEA_STATE) "" else if (identical(BFT_SPECIES, character(0)))
                                   "_sea_nobft" else "_sea", SEED))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MODE_ORDER <- c("edna", "visual", "joint", "joint_conv")

FIT_MODES <- length(MODES) && any(nzchar(MODES))
# The same seed gives a different dataset on another machine (MASS::mvrnorm
# draws the GP fields through eigen(), whose output depends on the LAPACK
# build), so every mode of a seed must be fitted to one sim.rds: a fit refuses
# to start if <OUT>/sim.rds holds another dataset, and SIM_FILE fits a saved
# dataset (e.g. one copied from the machine that fitted the other modes).
sim_file <- file.path(OUT, "sim.rds")
SIM_FILE <- Sys.getenv("SIM_FILE", "")
sim <- if (nzchar(SIM_FILE)) readRDS(SIM_FILE) else simulate_joint(seed = SEED, sea_state = SEA_STATE,
                                                                       edna_obs_args = EDNA_OBS_ARGS)
if (file.exists(sim_file) && !isTRUE(all.equal(sim, readRDS(sim_file)))) {
  if (FIT_MODES)
    stop(sim_file, " holds a different dataset from this seed's simulation here (another machine or ",
         "simulator version): fit with SIM_FILE=", sim_file, " or use another OUT")
  warning(sim_file, " differs from this seed's simulation here: the figure uses the saved one")
  sim <- readRDS(sim_file)
} else {
  # modes of one seed may run as parallel processes: write via a rename so a
  # reader never sees a half-written file
  tmp <- tempfile("sim", tmpdir = OUT, fileext = ".rds")
  saveRDS(sim, tmp); invisible(file.rename(tmp, sim_file))
}
grid <- if (GRID_KM > 0) pred_grid_domain(sim$meta$domain, GRID_KM)
if (FIT_MODES) {
  mod <- compile_joint()
  for (m in MODES) {
    cat(sprintf("\n=== %s (NB: %s; junk noise %s; adapt_delta %.2f; qPCR curve %s, plates %d; Ct cond %d; Ct nu sim %g, fit %g; zdepth %s) ===\n", m,
                if (length(NB_SPECIES)) paste(NB_SPECIES, collapse = ",") else "none",
                c("centred", "non-centred")[JUNK_NOISE_DIST], ADAPT_DELTA,
                QPCR_CURVE, QPCR_PLATES, CT_COND, CT_NU_SIM, CT_NU, ZDEPTH))
    r <- fit_joint(sim, if (m == "joint_conv") "joint" else m,
                   conv_free = if (m == "joint_conv") CONV_FREE else character(0),
                   bft_species = BFT_SPECIES, nb_species = NB_SPECIES,
                   junk_noise_dist = JUNK_NOISE_DIST, adapt_delta = ADAPT_DELTA,
                   qpcr_curve = QPCR_CURVE, zdepth = ZDEPTH,
                   ct_sd = if (CT_COND) "conditional" else "expected",
                   ct_mean = if (CT_COND) "conditional" else "expected", ct_nu = CT_NU,
                   pred = grid, use_ppc = PPC,
                   mod = mod, chains = env_int("CHAINS", "4"),
                   warmup = env_int("WARMUP", "800"), sample = env_int("SAMPLE", "800"),
                   refresh = env_int("REFRESH", "100"),
                   seed = 42L + SEED)
    r$field$mode <- m; r$recovery$mode <- m; r$mode <- m; r$pred <- grid
    cat(sprintf("%s: %.0f min | divergences %d | treedepth %d | max Rhat %.3f | E-BFMI %s\n",
                m, r$runtime_min, r$divergences, r$treedepth_hits, r$max_rhat,
                paste(sprintf("%.2f", r$ebfmi), collapse = ", ")))
    print(r$field, digits = 3, row.names = FALSE)
    r$fit <- NULL; r$stan_data <- NULL
    saveRDS(r, file.path(OUT, sprintf("fit_%s.rds", m)))
  }
}

# ---- Assemble whatever modes have finished ------------------------------------
files <- file.path(OUT, sprintf("fit_%s.rds", MODE_ORDER))
res <- setNames(lapply(files[file.exists(files)], readRDS), MODE_ORDER[file.exists(files)])
if (!length(res)) quit(save = "no")
field <- do.call(rbind, lapply(res, `[[`, "field"))
# A species with no data in a mode (hake in visual-only) has a prior-only field
lt <- sim$meta$lt_species
field <- field[!(field$mode == "visual" & !field$species %in% lt), ]
recov <- do.call(rbind, lapply(res, `[[`, "recovery"))
runs  <- do.call(rbind, lapply(res, function(r) data.frame(
  mode = r$mode, runtime_min = r$runtime_min, divergences = r$divergences,
  treedepth_hits = r$treedepth_hits, min_ebfmi = min(r$ebfmi), max_rhat = r$max_rhat)))
write.csv(field, file.path(OUT, "compare_field.csv"), row.names = FALSE)
write.csv(recov, file.path(OUT, "compare_recovery.csv"), row.names = FALSE)
write.csv(runs,  file.path(OUT, "compare_runs.csv"), row.names = FALSE)
options(width = 200)
cat("\n=== Runs ===\n");  print(runs, digits = 3, row.names = FALSE)
cat("\n=== Field recovery (all stations + segments) ===\n")
print(field[order(field$species, match(field$mode, MODE_ORDER)), ], digits = 3, row.names = FALSE)
cat("\n=== Hyperparameter / conversion-factor recovery ===\n")
print(recov[order(recov$variable, match(recov$mode, MODE_ORDER)),
            c("mode", "variable", "truth", "median", "q025", "q975", "covered", "rhat")],
      digits = 3, row.names = FALSE)

# ---- Figure: truth vs posterior mean, per species x mode ----------------------
truth <- sim$field$log_lambda_si; src <- sim$field$locations$source
sp <- colnames(res[[1]]$post_mean)
pts <- do.call(rbind, lapply(names(res), function(m) do.call(rbind, lapply(seq_along(sp), function(s)
  data.frame(mode = m, species = sp[s], source = src, truth = truth[, s],
             post = res[[m]]$post_mean[, s])))))
pts <- pts[!(pts$mode == "visual" & !pts$species %in% lt), ]
pts$mode <- factor(pts$mode, MODE_ORDER[MODE_ORDER %in% names(res)])
lab <- field; lab$label <- sprintf("R2 %.2f\nCI %.2f", lab$R2, lab$ci_width)
lab$mode <- factor(lab$mode, levels(pts$mode))
g <- ggplot(pts, aes(truth, post, colour = source)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_point(size = 0.4, alpha = 0.4) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.1, vjust = 1.2, size = 3) +
  facet_grid(species ~ mode, scales = "free") +
  # centred in the empty panel (free scales: its x range is the visual column's,
  # its y range the species row's)
  geom_text(data = data.frame(mode = factor("visual", levels(pts$mode)),
                              species = setdiff(sp, lt), label = "no visual data",
                              x = mean(range(pts$truth[pts$mode == "visual"])),
                              y = sapply(setdiff(sp, lt), function(s) mean(range(pts$post[pts$species == s])))),
            aes(x = x, y = y, label = label), inherit.aes = FALSE, colour = "grey40", size = 3.5) +
  scale_colour_manual(values = c(station = "#D55E00", segment = "#0072B2")) +
  labs(x = "true log density", y = "posterior mean log density", colour = NULL,
       title = sprintf("Joint vs single-source field recovery (simulate_joint seed %d%s)", SEED,
                       if (!SEA_STATE) "" else if (identical(BFT_SPECIES, character(0)))
                         ", sea state, fitted without Beaufort" else ", sea state"),
       subtitle = "R2 and mean 95% CI width of log density over all stations and segments (hake has no visual data)") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(OUT, "compare_joint.pdf"), g, width = 10, height = 7.5)
ggsave(file.path(OUT, "compare_joint.png"), g, width = 10, height = 7.5, dpi = 150)
cat(sprintf("\nSaved %s/compare_{field,recovery,runs}.csv and compare_joint.{pdf,png}\n", OUT))

# ---- Maps on the prediction grid and predictive checks ---------------------------
source("R/plot_joint.r")
sea_lab <- if (!SEA_STATE) "" else if (identical(BFT_SPECIES, character(0))) ", sea state, fitted without Beaufort" else ", sea state"
gres <- Filter(function(r) !is.null(r$grid), res)
if (length(gres)) {
  pg <- gres[[1]]$pred
  tg_file <- file.path(OUT, "truth_grid.rds")
  tg <- if (file.exists(tg_file)) readRDS(tg_file) else NULL
  if (is.null(tg) || !identical(tg$grid, pg[, c("X", "Y")])) {
    tg <- c(truth_on_grid(sim, pg), list(grid = pg[, c("X", "Y")])); saveRDS(tg, tg_file)
  }
  gr <- grid_recovery(gres, tg, lt)
  write.csv(gr, file.path(OUT, "compare_grid.csv"), row.names = FALSE)
  cat("\n=== Field recovery on the grid (truth completed between the data) ===\n")
  print(gr, digits = 3, row.names = FALSE)
  ht <- 3.4 * length(gres[[1]]$grid) + 0.8
  ggsave(file.path(OUT, "compare_maps.png"),
         plot_field_maps(gres, pg, sim, truth = tg,
                         title = sprintf("Log density on a %g km grid: truth and posterior means (seed %d%s)", GRID_KM, SEED, sea_lab),
                         subtitle = paste("At the design-average bottom-depth effect. Truth between the data: drawn from the GP given the simulated field.",
                                          "Dots: eDNA stations; orange: transect segments")),
         width = 2.1 * (length(gres) + 1) + 1.2, height = ht, dpi = 160, bg = "white")
  ggsave(file.path(OUT, "compare_maps_sd.png"),
         plot_field_maps(gres, pg, sim, what = "sd",
                         title = sprintf("Posterior SD of log density on the grid (seed %d%s)", SEED, sea_lab)),
         width = 2.1 * length(gres) + 1.2, height = ht, dpi = 160, bg = "white")
  cat(sprintf("Saved %s/compare_grid.csv, truth_grid.rds and compare_maps{,_sd}.png\n", OUT))
}
for (m in names(res)) {
  r <- res[[m]]
  if (!is.null(r$ppc$visual))
    ggsave(file.path(OUT, sprintf("ppc_visual_%s.png", m)),
           plot_ppc_visual(r, sprintf("Posterior predictive checks, visual data: %s fit (seed %d%s)", MODE_LABEL[[m]], SEED, sea_lab)),
           width = 13, height = 3.3 * length(r$ppc$visual) + 0.8, dpi = 150, bg = "white")
  if (!is.null(r$ppc$edna))
    ggsave(file.path(OUT, sprintf("ppc_edna_%s.png", m)),
           plot_ppc_edna(r, sprintf("Posterior predictive checks, eDNA data: %s fit (seed %d%s)", MODE_LABEL[[m]], SEED, sea_lab)),
           width = 10, height = ppc_edna_height(r), dpi = 150, bg = "white")
}
if (file.exists(file.path(OUT, "fit_prior.rds"))) {
  rp <- readRDS(file.path(OUT, "fit_prior.rds"))
  ggsave(file.path(OUT, "prior_pred.png"),
         plot_prior_pred(rp, res[["joint"]], sprintf("Prior predictive (seed %d%s); blue: joint posterior predictive", SEED, sea_lab)),
         width = 10, height = 13, dpi = 150, bg = "white")
}
