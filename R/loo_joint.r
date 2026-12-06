# =============================================================================
# loo_joint.r
#
# PSIS-LOO for finished real-data fits, compared within one data source at a
# time (ROADMAP 2026-10-21, section 8 item 3). Joint and single-source fits use
# different data, so their total ELPDs cannot be compared. Instead, e.g. the
# visual-only and joint fits are compared on the visual segment counts: does
# the eDNA improve the prediction of the visual data?
#
# For each fit, CmdStan's standalone generated quantities run the current
# model on the kept chain CSVs with use_log_lik = 1 (no refit), and
# loo_joint_sources() (R/fit_joint.r) computes PSIS-LOO per source: qPCR
# wells, metabarcoding replicates, and per line-transect species the
# detections and the segment counts. loo_joint_compare() then compares the
# fits on each source they share.
#
#   MODES=edna,joint_conv OUT=outputs/joint/real_ctmean Rscript R/loo_joint.r
# Env: OUT (folder with fit_<mode>.rds), MODES (default: every mode with a
#      fit_<mode>.rds and a csv_<mode> folder in OUT), CSV_ROOT (folder with
#      the csv_<mode> folders; default OUT), UNIT ("point", default, or
#      "group": eDNA samples and transects; see loo_joint_sources()), CONV_FREE
#      (default "humpback,pwsd"), CORES (default 4).
# Writes <OUT>/loo_<unit>.csv (one row per fit and source: elpd_loo, its SE,
# p_loo, Pareto k > 0.7 count, max k), <OUT>/loo_compare_<unit>.csv
# (elpd_diff and se_diff against the best fit per source) and
# <OUT>/loo_<unit>.rds (the loo objects).
#
# Caveats: segments along a transect are correlated, so leave-one-segment-out
# is optimistic (UNIT=group is the cheap check; K-fold by transect needs
# refits). The eDNA log-likelihoods are conditional on each bottle's noise
# term, which the bottle's own wells mostly determine, so PSIS is unreliable
# for many wells and replicates (seen in a code test on the real _ctcond
# eDNA-only chains, 2026-12-03, and worse by sample). Usable eDNA LOO needs
# the bottle term integrated out of each bottle's likelihood (not built). The visual
# sources have no per-segment latent terms. Report the Pareto k counts with
# every ELPD. A fit that fails the diagnostics (.claude/rules/diagnostics.md)
# gives no usable ELPD.
# =============================================================================
source("R/fit_joint.r")

OUT <- Sys.getenv("OUT"); stopifnot(dir.exists(OUT))
CSV_ROOT <- Sys.getenv("CSV_ROOT", OUT)
UNIT <- Sys.getenv("UNIT", "point"); stopifnot(UNIT %in% c("point", "group"))
CONV_FREE <- strsplit(Sys.getenv("CONV_FREE", "humpback,pwsd"), ",")[[1]]
CORES <- as.integer(Sys.getenv("CORES", "4"))
all_modes <- c("edna", "visual", "joint", "joint_conv")
MODES <- strsplit(Sys.getenv("MODES", ""), ",")[[1]]
if (!length(MODES))
  MODES <- all_modes[file.exists(file.path(OUT, sprintf("fit_%s.rds", all_modes))) &
                     dir.exists(file.path(CSV_ROOT, sprintf("csv_%s", all_modes)))]
stopifnot(length(MODES) > 0, all(MODES %in% all_modes))

real <- real_joint_object()
mod <- compile_joint()
fits <- list()
for (m in MODES) {
  r <- readRDS(file.path(OUT, sprintf("fit_%s.rds", m)))
  csvs <- list.files(file.path(CSV_ROOT, sprintf("csv_%s", m)), "\\.csv$", full.names = TRUE)
  csvs <- csvs[!grepl("-(profile|diagnostic)", csvs)]
  cat(sprintf("%s: %d chain CSVs; options %s\n", m, length(csvs),
              paste(names(r$opts), unlist(r$opts), sep = "=", collapse = ", ")))
  sd <- real_stan_data(real, m, r$opts, conv_free = CONV_FREE, use_ppc = 0L, use_log_lik = 1L)
  t0 <- Sys.time()
  gq <- mod$generate_quantities(fitted_params = csvs, data = sd, parallel_chains = length(csvs))
  ll <- function(v) gq$draws(v, format = "draws_array")
  fits[[m]] <- loo_joint_sources(ll, sd, real, unit = UNIT, cores = CORES)
  fits[[m]]$table <- cbind(fit = m, fits[[m]]$table)
  cat(sprintf("  %.1f min\n", as.numeric(Sys.time() - t0, units = "mins")))
  print(fits[[m]]$table, digits = 4, row.names = FALSE)
  rm(gq); gc()
}

tab <- do.call(rbind, lapply(fits, `[[`, "table"))
cmp <- loo_joint_compare(fits)
write.csv(tab, file.path(OUT, sprintf("loo_%s.csv", UNIT)), row.names = FALSE)
if (!is.null(cmp)) {
  write.csv(cmp, file.path(OUT, sprintf("loo_compare_%s.csv", UNIT)), row.names = FALSE)
  print(cmp, digits = 4, row.names = FALSE)
}
saveRDS(lapply(fits, `[[`, "loo"), file.path(OUT, sprintf("loo_%s.rds", UNIT)))
cat(sprintf("Saved loo_%s.csv%s and loo_%s.rds in %s\n", UNIT,
            if (is.null(cmp)) "" else sprintf(", loo_compare_%s.csv", UNIT), UNIT, OUT))
