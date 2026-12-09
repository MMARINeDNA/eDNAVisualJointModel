# =============================================================================
# check_late_ct.r
#
# Late qPCR detections in the real 2019 hake data, and how they split the
# chains of the real eDNA-only fit with the Ct SD bounded (jreal_edna_ctcond;
# notes/late_ct_detections.md).
#
# Part 1 (data only, data/processed/muri_edna.rds): each detected field well's
# Ct minus the mean Ct of the 1 copy/uL standards on its plate (2 uL
# reaction, so about 2 copies). Wells are grouped by how much later they are;
# for each group: wells, bottles, median IPC shift (qpcr_inhibition) and the
# share run at the 1:5 dilution. Also the pooled within-plate SD of the
# 1 copy/uL standards' Ct.
#
# Part 2 (needs the fit's chain CSVs in CSV_DIR; skipped if absent): per
# chain, the hake bottle-noise CV, the Ct-noise terms, the Ct SD at 1 and 10
# copies, lp__, and the mean hake log bottle effect by bottle group. The fit
# uses the gamma bottle noise (bottle_noise_dist = 1, centred), so
# g_raw[, 1] is log g for hake.
#
#   Rscript R/check_late_ct.r
# Env: CSV_DIR (default outputs/joint/real_ctcond/csv_edna),
#      OUT (default outputs/joint/real_ctcond)
# Writes <OUT>/late_ct_wells.csv, <OUT>/late_ct_standards.csv and, with the
# CSVs, <OUT>/late_ct_chains.csv; <OUT>/late_ct_replicates.csv and
# <OUT>/late_ct_replicate_sd.csv (the replicate wells of each bottle).
# =============================================================================
suppressPackageStartupMessages(library(data.table))
CSV_DIR <- Sys.getenv("CSV_DIR", "outputs/joint/real_ctcond/csv_edna")
OUT <- Sys.getenv("OUT", "outputs/joint/real_ctcond")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

o <- readRDS("data/processed/muri_edna.rds")$observed
N <- max(o$qpcr_sample_idx, o$mb_sample_idx)

# ---- Part 1: the data -------------------------------------------------------
s1 <- o$qpcr_std_copies_ul == 1 & o$qpcr_std_detect == 1
ref <- tapply(o$qpcr_std_ct[s1], o$qpcr_std_plate_idx[s1], mean)
stopifnot(all(as.character(unique(o$qpcr_plate_idx)) %in% names(ref)))
late_by <- o$qpcr_ct - ref[as.character(o$qpcr_plate_idx)]
det <- o$qpcr_detect == 1
grp_well <- cut(late_by, c(-Inf, 0, 1, 2, Inf),
                labels = c("earlier", "0-1 cycles late", "1-2 cycles late", "over 2 cycles late"))
w <- data.table(group = grp_well[det], bottle = o$qpcr_sample_idx[det],
                ipc = o$qpcr_inhibition[det], dil = o$qpcr_dilution[det], late = late_by[det])
wells <- w[, .(wells = .N, bottles = uniqueN(bottle), median_ipc_shift = median(ipc),
               share_diluted = mean(dil < 1), max_cycles_late = max(late)), keyby = group]
fwrite(wells, file.path(OUT, "late_ct_wells.csv"))

v <- tapply(o$qpcr_std_ct[s1], o$qpcr_std_plate_idx[s1], var)
std <- data.table(copies_per_ul = 1, plates = sum(!is.na(v)),
                  wells_detected = sum(s1), wells_not_detected = sum(o$qpcr_std_copies_ul == 1 & o$qpcr_std_detect == 0),
                  pooled_within_plate_sd = sqrt(mean(v, na.rm = TRUE)),
                  field_wells_detected = sum(det))
fwrite(std, file.path(OUT, "late_ct_standards.csv"))
print(wells); print(std)

# replicate wells of the same bottle: for each detected well over 2 cycles
# late, what did the bottle's other wells show? All other wells non-detects
# fits a bottle near one copy (Poisson); another well detected several cycles
# earlier fits Ct noise within the bottle (same bottle, same copies expected).
lw <- which(det & late_by > 2)
sib <- rbindlist(lapply(lw, function(i) {
  j <- setdiff(which(o$qpcr_sample_idx == o$qpcr_sample_idx[i]), i)
  jd <- j[det[j]]
  data.table(other_wells = length(j), other_detected = length(jd),
             cycles_later_than_earliest_other = if (length(jd)) o$qpcr_ct[i] - min(o$qpcr_ct[jd]) else NA_real_)
}))
sib[, pattern := fifelse(other_wells == 0, "no other well",
                 fifelse(other_detected == 0, "all other wells non-detects",
                 fifelse(other_detected < other_wells, "some other wells detected", "all other wells detected")))]
sibs <- sib[, .(late_wells = .N,
                median_cycles_later_than_earliest_other = median(cycles_later_than_earliest_other),
                share_3_plus_cycles_later = mean(cycles_later_than_earliest_other >= 3)), keyby = pattern]
# the same spread for every bottle with 2+ detected wells, as a reference:
# within-bottle SD of Ct among detected wells, against the standards' SD
bw <- data.table(bottle = o$qpcr_sample_idx[det], ct = o$qpcr_ct[det], late = late_by[det] > 2)
bsd <- bw[, .(n = .N, sd = sd(ct), any_late = any(late)), by = bottle][n >= 2]
sibs_ref <- bsd[, .(bottles = .N, median_within_bottle_ct_sd = median(sd),
                    share_sd_over_2 = mean(sd > 2)), keyby = .(has_late_well = any_late)]
fwrite(sibs, file.path(OUT, "late_ct_replicates.csv"))
fwrite(sibs_ref, file.path(OUT, "late_ct_replicate_sd.csv"))
print(sibs); print(sibs_ref)

# bottle groups, for part 2
nw <- tabulate(o$qpcr_sample_idx, N); nd <- tabulate(o$qpcr_sample_idx[det], N)
has_late <- tabulate(o$qpcr_sample_idx[det & late_by > 2], N) > 0
bgrp <- ifelse(nw == 0, NA, ifelse(has_late, "has a well over 2 cycles late",
          ifelse(nd == 0, "no detections", ifelse(nd < nw, "some wells detected", "all wells detected"))))

# ---- Part 2: the chains -----------------------------------------------------
files <- sort(list.files(CSV_DIR, "\\.csv$", full.names = TRUE))
if (length(files) == 0) {
  cat("no chain CSVs in", CSV_DIR, "- part 2 skipped\n")
} else {
  sc <- c("lp__", "cv_bottle.1", "theta_bottle.1", "gamma0_ct_est.1", "gamma1_ct_est.1", "sigma0_ct_est.1")
  gr <- sprintf("g_raw.%d.1", 1:N)
  ch <- rbindlist(lapply(seq_along(files), function(k) {
    d <- fread(cmd = sprintf("grep -v '^#' '%s'", files[k]), select = c(sc, gr))
    G <- as.matrix(d[, ..gr]); gm <- colMeans(G)
    # the Ct-noise curve at n copies: the SD of normal Ct noise, or the scale
    # of Student-t Ct noise (CT_NU > 0; the SD is then larger by
    # sqrt(nu / (nu - 2)) for nu > 2)
    sd_at <- function(n) sqrt(d$sigma0_ct_est.1^2 + exp(2 * (d$gamma0_ct_est.1 + d$gamma1_ct_est.1 * log(n))))
    out <- data.table(chain = k, draws = nrow(d), lp = mean(d$lp__),
                      cv_bottle = mean(d$cv_bottle.1), theta_bottle = mean(d$theta_bottle.1),
                      gamma0_ct = mean(d$gamma0_ct_est.1), gamma1_ct = mean(d$gamma1_ct_est.1),
                      sigma0_ct = mean(d$sigma0_ct_est.1),
                      ct_sd_1_copy = mean(sd_at(1)), ct_sd_10_copies = mean(sd_at(10)),
                      lp_first_half = mean(d$lp__[seq_len(nrow(d) / 2)]),
                      lp_second_half = mean(d$lp__[-seq_len(nrow(d) / 2)]))
    for (g in sort(unique(na.omit(bgrp))))
      out[, (paste0("log_g_", gsub("[^a-z0-9]+", "_", g))) := mean(gm[which(bgrp == g)])]
    out
  }))
  fwrite(ch, file.path(OUT, "late_ct_chains.csv"))
  print(ch)
}
cat("wrote", file.path(OUT, "late_ct_*.csv"), "\n")
