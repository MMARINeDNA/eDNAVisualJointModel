# =============================================================================
# check_bottle_sd.r
#
# Two data checks on the hake qPCR, with the standard curves fixed at the
# standards-only fit (data/processed/qpcr_standard_curves.rds, from
# R/fit_qpcr_standards.r). Real data: 2019 hake survey, qPCR analysis A, all
# field bottles north of 35°N (the metabarcoded bottles and the qPCR-only
# ones), controls, field negatives and ethanol-washed bottles dropped as in
# R/01_load_muri.r. No spatial model.
#
# 1. Between-bottle SD from paired bottles (Ole Shelton's check, 2026-12-08).
#    Each bottle's log concentration is estimated from its own wells alone
#    (stan/qpcr_bottle_conc.stan), with the Ct mean and SD either at the
#    expected copies (CT_COND=0, the vignette) or at the expected copies given
#    detection (CT_COND=1, default; the joint model's ct_mean_cond and
#    ct_sd_cond). Where a station x sampling depth has exactly
#    two bottles, both with at least one detected well, the difference of their
#    log concentrations has variance 2 A^2 + (their estimation variances), A the
#    between-bottle SD on the log scale. Reported per sampling depth:
#      sd_raw = sqrt(mean(diff^2) / 2)                (Ole's estimate)
#      sd_adj = sqrt((mean(diff^2) - mean(var1 + var2)) / 2)
#               (estimation variance removed; NA if negative)
#    The same with Ole's filter (both estimates above log(c) = -4) as a check.
# 2. Ct spread among detected replicate wells of the same bottle, against
#    the spread the standards imply at the same copies. Bottles with at least
#    two detected wells, binned by how many cycles their mean Ct lies after
#    their plate's one-copy Ct (alpha_ct). Per bin: the pooled within-bottle
#    SD of Ct, and the standards' SD at the copies that the plate's curve
#    gives for the bottle's mean Ct, uncapped (the vignette's curve) and
#    capped at one copy (the curve held at its one-copy value below one
#    copy, like ct_sd_cond). This part does not use the per-bottle fit.
# Also the standards' Ct SD at 1 and 2 copies in the well, from the
# standards-only posterior draws, and (if FIT_PARAMS is set) each fit's
# between-bottle SD on the log scale, for comparison.
#
#   Rscript R/check_bottle_sd.r
# Env: RAW_DIR (folder with qPCR_2019A.rds; default data); CT_COND (1 or 0;
#      default 1); FIT_PARAMS
#      (optional, comma-separated real_params.csv files: their theta_bottle
#      median is converted to the SD of log g, sqrt(trigamma(theta)), for the
#      gamma bottle noise the real fits use)
# Out: outputs/qpcr/bottle_sd_by_depth_<cond|vignette>.csv,
#      outputs/qpcr/bottle_conc_diag_<cond|vignette>.csv, outputs/qpcr/field_ct_spread.csv,
#      outputs/qpcr/standards_ct_sd.csv, outputs/qpcr/bottle_sd_fits.csv (with
#      FIT_PARAMS), outputs/qpcr/bottle_sd_checks_<cond|vignette>.txt
#      (per-bottle estimates are not written: they are derived from the
#      private raw file)
# =============================================================================

suppressMessages({library(cmdstanr); library(posterior); library(data.table)})

RAW_DIR <- Sys.getenv("RAW_DIR", "data")
OUT <- "outputs/qpcr"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LAT_MIN <- 35
VOL_REACTION <- 2
PRIOR_LOG_C <- c(0, 4)   # log copies per uL of extract; the standards span 1 to 10^4
CT_COND <- as.integer(Sys.getenv("CT_COND", "1"))
TAG <- if (CT_COND == 1L) "cond" else "vignette"

sc <- readRDS("data/processed/qpcr_standard_curves.rds")
shared <- setNames(sc$shared$mean, sc$shared$variable)
A <- readRDS(file.path(RAW_DIR, "qPCR_2019A.rds"))
q <- as.data.table(A$samples)[species == "hake"]
n0 <- uniqueN(q$sample)
q <- q[control == "no" & is.na(field.negative.type) & lat >= LAT_MIN &
         !(!is.na(drop.sample) & grepl("EtOH", drop.sample))]
stopifnot(all(q$Ct_bin %in% 0:1), all(q$Ct[q$Ct_bin == 1] > 0), all(q$qPCR %in% sc$curves$plate),
          all(q$dilution > 0), !anyNA(q$depth_cat), !anyNA(q$station))
q[, `:=`(b = match(sample, unique(sample)), p = match(qPCR, sc$curves$plate), detect = Ct_bin)]
bot <- q[, .(station = station[1], depth_cat = depth_cat[1], n_wells = .N, n_detect = sum(detect),
             p = p[1], log_dil = log(dilution[1])), by = b][order(b)]

sdat <- list(N_bottle = nrow(bot), N_well = nrow(q), N_plate = nrow(sc$curves),
             bottle = q$b, plate = q$p, detect = q$detect, ct = ifelse(q$detect == 1, q$Ct, 0),
             log_dil = log(q$dilution), vol_reaction = VOL_REACTION,
             alpha_ct = sc$curves$alpha_ct, beta_ct = sc$curves$beta_ct,
             gamma0 = shared[["gamma0"]], gamma1 = shared[["gamma1"]],
             sigma0 = shared[["sigma0"]], kappa = shared[["kappa"]], prior_log_c = PRIOR_LOG_C,
             ct_cond = CT_COND)
# Inits from the data. The Ct-SD curve flares at low copies (gamma1 < 0), so
# even a bottle with early, tight Cts has a second, far lower mode where the
# wide SD absorbs the miss, cut off from the right one by a barrier where the
# SD shrinks faster than the miss. With random inits some chains start below
# it and stay (2026-12-09: 45 bottles with ct_cond 1, 178 with ct_cond 0).
# Each bottle starts at the copies its mean detected Ct gives on its plate's
# curve (log c = -2 with no detection), with a little jitter per chain.
init_c <- q[, .(v = if (any(detect == 1))
                      mean((sc$curves$alpha_ct[p][detect == 1] - Ct[detect == 1]) /
                             sc$curves$beta_ct[p][detect == 1] - log(dilution[detect == 1])) - log(VOL_REACTION)
                    else -2), by = b][order(b)]$v
set.seed(1)
fit <- cmdstan_model("stan/qpcr_bottle_conc.stan")$sample(
  data = sdat, chains = 4, parallel_chains = 4, iter_warmup = 1000, iter_sampling = 1000,
  seed = 1, refresh = 0, show_messages = FALSE,
  init = function() list(log_c = init_c + rnorm(length(init_c), 0, 0.1)))
s <- fit$summary("log_c", "mean", "sd", "rhat", "ess_bulk")
diag <- fit$diagnostic_summary(quiet = TRUE)
bot[, `:=`(est = s$mean, est_var = s$sd^2, rhat = s$rhat)]
bdiag <- data.table(ct_cond = CT_COND, divergences = sum(diag$num_divergent), max_rhat = max(s$rhat),
                    n_rhat_over_1.01 = sum(s$rhat > 1.01), min_ess_bulk = min(s$ess_bulk),
                    n_ess_bulk_under_400 = sum(s$ess_bulk < 400), chains = 4, warmup = 1000,
                    sampling = 1000, seed = 1)
fwrite(bdiag, file.path(OUT, sprintf("bottle_conc_diag_%s.csv", TAG)))

# ---- 1. paired bottles ------------------------------------------------------
bot[, key := paste(station, depth_cat)]
bot[, n_at_key := .N, by = key]
pairs_all <- bot[n_at_key == 2 & n_detect > 0, if (.N == 2) .(depth_cat = depth_cat[1],
                   d = est[1] - est[2], v = est_var[1] + est_var[2], lo = min(est)), by = key]
sd_tab <- function(pr) {
  f <- function(x) data.table(n_pairs = nrow(x), sd_raw = sqrt(mean(x$d^2) / 2),
                              sd_adj = { a <- mean(x$d^2) - mean(x$v); if (a > 0) sqrt(a / 2) else NA_real_ },
                              mean_est_var = mean(x$v) / 2)
  rbind(pr[, f(.SD), by = depth_cat][order(depth_cat)][, depth_cat := as.character(depth_cat)],
        cbind(depth_cat = "all", f(pr)))
}
by_depth <- rbind(cbind(filter = "both bottles detected", sd_tab(pairs_all)),
                  cbind(filter = "and both estimates > -4", sd_tab(pairs_all[lo > -4])))
fwrite(by_depth, file.path(OUT, sprintf("bottle_sd_by_depth_%s.csv", TAG)))

# ---- 2. replicate Ct spread against the standards ----------------------------
sd_ct <- function(ll, cap) {
  if (cap) ll <- pmax(ll, 0)
  sqrt(shared[["sigma0"]]^2 + exp(2 * (shared[["gamma0"]] + shared[["gamma1"]] * ll)))
}
rep_b <- q[detect == 1, if (.N >= 2) .(n = .N, mean_ct = mean(Ct), ss = sum((Ct - mean(Ct))^2)), by = b]
rep_b <- merge(rep_b, bot[, .(b, p)], by = "b")
rep_b[, `:=`(after_1copy = mean_ct - sc$curves$alpha_ct[p],
             ll = (sc$curves$alpha_ct[p] - mean_ct) / sc$curves$beta_ct[p])]   # copies from the plate curve
rep_b[, `:=`(sd_std = sd_ct(ll, FALSE), sd_std_cap = sd_ct(ll, TRUE))]
BRK <- c(-Inf, -10, -5, -2, 0, 2, Inf)
rep_b[, bin := cut(after_1copy, BRK, right = FALSE)]
spread <- rep_b[, .(bottles = .N, wells = sum(n), sd_field = sqrt(sum(ss) / sum(n - 1)),
                    sd_standards = sqrt(sum((n - 1) * sd_std^2) / sum(n - 1)),
                    sd_standards_capped = sqrt(sum((n - 1) * sd_std_cap^2) / sum(n - 1))),
                by = bin][order(bin)]
setnames(spread, "bin", "cycles_after_one_copy_ct")
fwrite(spread, file.path(OUT, "field_ct_spread.csv"))

# ---- standards' Ct SD at 1 and 2 copies --------------------------------------
dr <- sc$draws
std_sd <- rbindlist(lapply(c(1, 2), function(lam) {
  x <- sqrt(dr$sigma0^2 + exp(2 * (dr$gamma0 + dr$gamma1 * log(lam))))
  data.table(copies_in_well = lam, median = median(x), q025 = quantile(x, 0.025), q975 = quantile(x, 0.975))
}))
fwrite(std_sd, file.path(OUT, "standards_ct_sd.csv"))

# ---- fits' between-bottle SD on the log scale --------------------------------
fp <- Sys.getenv("FIT_PARAMS", "")
fits <- NULL
if (nzchar(fp)) {
  fits <- rbindlist(lapply(strsplit(fp, ",")[[1]], function(f) {
    d <- fread(f)[variable == "theta_bottle[1]"]
    data.table(file = basename(f), mode = d$mode, theta_bottle = d$median, sd_log_g = sqrt(trigamma(d$median)))
  }))
  fwrite(fits, file.path(OUT, "bottle_sd_fits.csv"))
}

sink(file.path(OUT, sprintf("bottle_sd_checks_%s.txt", TAG)), split = TRUE)
cat(sprintf("hake field bottles: %d in the file, %d kept (35N, no controls/negatives/EtOH); %d wells\n",
            n0, nrow(bot), nrow(q)))
cat(sprintf("bottles with no detected well: %d; stations x depths with exactly 2 bottles: %d (%d with both detected); with more: %d\n",
            sum(bot$n_detect == 0), uniqueN(bot[n_at_key == 2]$key), nrow(pairs_all), uniqueN(bot[n_at_key > 2]$key)))
cat(sprintf("per-bottle fit (ct_cond %d): divergences %d | max Rhat %.3f (%d bottles > 1.01) | min bulk ESS %.0f | 4 x 1000/1000, seed 1\n",
            CT_COND, bdiag$divergences, bdiag$max_rhat, bdiag$n_rhat_over_1.01, bdiag$min_ess_bulk))
cat("\n1. between-bottle SD (log scale) from paired bottles:\n"); print(by_depth, digits = 3)
cat("\n2. Ct spread among detected replicates, field vs standards:\n"); print(spread, digits = 3)
cat("\nstandards-only Ct SD at 1 and 2 copies in the well:\n"); print(std_sd, digits = 3)
if (!is.null(fits)) { cat("\nfits' between-bottle SD (SD of log g):\n"); print(fits, digits = 3) }
sink()
