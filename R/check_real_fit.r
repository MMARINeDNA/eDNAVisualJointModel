# ==============================================================================
# Full checks of one real-data fit, for the docs
#
# R/fit_joint_real.r records max R-hat and bulk ESS over the hyperparameters.
# This adds, from the kept chain CSVs, R-hat and bulk and tail ESS over every
# sampled parameter; and from the saved summary, the bottle-noise spread on one
# scale whatever its distribution, and the eDNA predictive-check coverage.
# It only reads the fit.
#
# Run from the repo root, where the chain CSVs are (stats3 or stats2):
#   DIR=outputs/joint/real_plates Rscript R/check_real_fit.r
# or, writing nothing on the server:
#   ssh stats2 'cd <checkout> && DIR=... OUT=stdout Rscript -' \
#     < R/check_real_fit.r > outputs/joint/real_plates/checks_edna.csv
#
# Env: DIR (the fit's folder), MODE (default edna), CSV_DIR (default
#      <DIR>/csv_<MODE>), OUT (default <DIR>/checks_<MODE>.csv; "stdout").
# Writes one row per quantity: section, item, stat, value.
# ==============================================================================
suppressMessages({library(cmdstanr); library(posterior)})

DIR  <- Sys.getenv("DIR", "outputs/joint/real_plates")
MODE <- Sys.getenv("MODE", "edna")
CSV  <- Sys.getenv("CSV_DIR", file.path(DIR, paste0("csv_", MODE)))
OUT  <- Sys.getenv("OUT", file.path(DIR, paste0("checks_", MODE, ".csv")))

rows <- list()
add  <- function(section, item, stat, value)
  rows[[length(rows) + 1L]] <<- data.frame(section, item, stat, value = as.character(value))

# ---- from the chain CSVs ----------------------------------------------------
# The sampled parameters of stan/hsgp_joint.stan (its parameters block)
SHARED <- c("mu_sp", "gp_sigma", "gp_l_raw", "z_beta", "beta_bathy")
# (under the mechanistic phi gamma0_phi and gamma1_phi, and beta0_phi with
# MB_BETA0=zero, are unused and only sample their priors)
EDNA   <- c("beta0_phi", "gamma0_phi", "gamma1_phi", "log_w_junk", "alpha_cv_nb", "g_raw", "cv_bottle", "g_junk_raw",
            "cv_junk", "log_conv_free", "alpha_ct_plate", "beta_ct_plate", "gamma0_ct_est",
            "gamma1_ct_est", "sigma0_ct_est", "logit_kappa_est", "beta_zdepth")
VISUAL <- c("log_sigma", "beta_size", "log_b", "beta_bft", "beta_vis", "inv_sqrt_phi_nb",
            "mu_s", "phi_s", "mu_log_s", "sigma_log_s")
# With the visual likelihood off, its parameters only sample their priors
PARS <- c(SHARED, EDNA, if (MODE != "edna") VISUAL)

f <- sort(list.files(CSV, "\\.csv$", full.names = TRUE))
stopifnot(length(f) > 1)
head1  <- strsplit(system(paste("grep -m1 '^lp__'", shQuote(f[1])), intern = TRUE), ",")[[1]]
blocks <- unique(sub("\\..*", "", head1))
x <- read_cmdstan_csv(f, variables = intersect(c(PARS, "gp_l", "theta_bottle"), blocks))
m <- x$metadata
for (k in c("iter_warmup", "iter_sampling", "adapt_delta", "max_treedepth"))
  add("settings", "all", k, m[[k]])
add("settings", "all", "chains", length(f))
add("settings", "all", "seed", paste(unique(m$seed), collapse = " "))
add("settings", "all", "cmdstan", paste(m$stan_version_major, m$stan_version_minor, m$stan_version_patch, sep = "."))

sdg <- x$post_warmup_sampler_diagnostics
add("sampler", "all", "divergences", sum(sdg[, , "divergent__"]))
add("sampler", "all", "treedepth_hits", sum(sdg[, , "treedepth__"] >= m$max_treedepth))
eb <- apply(sdg[, , "energy__"], 2, function(e) sum(diff(e)^2) / sum((e - mean(e))^2))
add("sampler", "all", "min_ebfmi", min(eb))
for (i in seq_along(f)) {
  ch <- paste("chain", i)
  add("sampler", ch, "warmup_hours", x$time$chains$warmup[i] / 3600)
  add("sampler", ch, "total_hours", x$time$chains$total[i] / 3600)
  add("sampler", ch, "mean_leapfrog", mean(sdg[, i, "n_leapfrog__"]))
}

s <- suppressWarnings(summarise_draws(x$post_warmup_draws, "rhat", "ess_bulk", "ess_tail"))
s$block <- sub("\\[.*", "", s$variable)
block_rows <- function(z, name) {
  add("parameters", name, "n", nrow(z))
  add("parameters", name, "max_rhat", max(z$rhat, na.rm = TRUE))
  add("parameters", name, "n_rhat_over_1.01", sum(z$rhat > 1.01, na.rm = TRUE))
  add("parameters", name, "min_ess_bulk", min(z$ess_bulk, na.rm = TRUE))
  add("parameters", name, "min_ess_tail", min(z$ess_tail, na.rm = TRUE))
  add("parameters", name, "n_ess_under_400", sum(pmin(z$ess_bulk, z$ess_tail) < 400, na.rm = TRUE))
}
sampled <- s[s$block %in% PARS, ]
block_rows(sampled, "all sampled")
for (b in unique(sampled$block)) block_rows(sampled[sampled$block == b, ], b)
# the bottle effects by species (g_raw[bottle, species]), and how many bottles
# have both that species' effect and the junk's (g_junk_raw[bottle]) above 1.01
gr <- sampled[sampled$block == "g_raw", ]
if (nrow(gr)) {
  bot <- as.integer(sub("^g_raw\\[(\\d+),.*", "\\1", gr$variable))
  spk <- as.integer(sub(".*,(\\d+)\\]$", "\\1", gr$variable))
  gj  <- sampled[sampled$block == "g_junk_raw", ]
  bad_j <- as.integer(sub("^g_junk_raw\\[(\\d+)\\]$", "\\1", gj$variable[gj$rhat > 1.01]))
  for (k in sort(unique(spk))) {
    nm <- paste0("g_raw, ", c("hake", "humpback", "pwsd")[k])
    block_rows(gr[spk == k, ], nm)
    add("parameters", nm, "n_bottles_also_junk_rhat_over_1.01",
        length(intersect(bot[spk == k & gr$rhat > 1.01], bad_j)))
  }
}

# ---- from the saved summary -------------------------------------------------
r <- readRDS(file.path(DIR, paste0("fit_", MODE, ".rds")))
add("summary", "hyperparameters", "max_rhat", r$max_rhat)
p <- as.data.frame(r$params)
add("summary", "hyperparameters", "min_ess_bulk", min(p$ess_bulk, na.rm = TRUE))
add("summary", "hyperparameters", "runtime_hours", r$runtime_min / 60)
add("summary", "floor check", "n_flags", sum(r$floor$flag))
add("summary", "floor check", "flagged", paste(paste(r$floor$species, r$floor$axis)[r$floor$flag], collapse = "; "))

# Bottle noise as the SD of log g, so the gamma and the lognormal compare:
# gamma SD(log g) = sqrt(trigamma(theta)); lognormal SD(log g) = cv_bottle
# (opts$bottle_noise_dist: 2 = lognormal; 1, or not recorded, = gamma)
lognormal <- identical(as.integer(r$opts$bottle_noise_dist), 2L)
cv <- subset_draws(x$post_warmup_draws, "cv_bottle")
th <- subset_draws(x$post_warmup_draws, "theta_bottle")
# the model's own theta_bottle must agree with that distribution
stopifnot(max(abs(log(if (lognormal) 1 / expm1(cv^2) else 1 / cv^2) - log(th))) < 1e-3)
b <- if (lognormal) cv else sqrt(trigamma(th))
SP <- c("hake", "humpback", "pwsd")
nm <- if (dim(b)[3] == 1L) "shared" else SP[seq_len(dim(b)[3])]
add("bottle SD of log g", "all", "distribution", if (lognormal) "lognormal" else "gamma")
for (j in seq_along(nm)) {
  q <- quantile(b[, , j], c(.5, .025, .975))
  for (k in 1:3) add("bottle SD of log g", nm[j], c("median", "q2.5", "q97.5")[k], q[k])
}

# Predictive checks: observed against the 90% predictive interval
e <- r$ppc$edna
cover <- function(d, item) {
  if (is.null(d) || !nrow(d)) return(invisible())
  d <- d[!is.na(d$obs), ]
  add("ppc coverage", item, "n", nrow(d))
  add("ppc coverage", item, "inside", sum(d$obs >= d$lo & d$obs <= d$hi))
  add("ppc coverage", item, "below", sum(d$obs < d$lo))
  add("ppc coverage", item, "above", sum(d$obs > d$hi))
}
cover(e$ct, "Ct by well")
cover(e$ct_plate, "Ct by plate")
cover(e$qpcr, "qPCR detection by depth")
cover(e$qpcr_plate, "qPCR detection by plate")
for (sp in SP) {
  cover(e$mb[e$mb$species == sp, ], paste("metabarcoding detection by depth,", sp))
  cover(e$mb_share[e$mb_share$species == sp, ], paste("read share by depth,", sp))
}
if (!is.null(e$qpcr)) for (i in seq_len(nrow(e$qpcr))) for (k in c("obs", "lo", "med", "hi"))
  add("qPCR detection", paste(e$qpcr$depth[i], "m"), k, e$qpcr[[k]][i])

out <- do.call(rbind, rows)
if (OUT == "stdout") write.csv(out, stdout(), row.names = FALSE) else {
  write.csv(out, OUT, row.names = FALSE); cat("wrote", OUT, "\n")
}
