# =============================================================================
# check_hake_mismatch.r
#
# Why does a real-data eDNA fit mispredict hake (more qPCR detections, fewer
# metabarcoding detections and higher read shares than observed)? Two
# candidate causes, checked on a finished fit's draws without refitting. Real
# data: the 35°N MURI bottles.
#
# 1. The expected read share (mb_pi): Shelton et al. 2026's Model B, which the
#    real fits use, against KachelEtAl_bbqm.
# 2. The copies: does the metabarcoding see as many hake copies as the qPCR
#    says are in the same extract? delta is a log offset on hake's copies in
#    the metabarcoding only (0 = the model's assumption that both assays read
#    the same copies).
#
# Tables (each the observed value against a 90% interval over draws, as the
# fit's own predictive checks, ppc_edna() in R/fit_joint.r):
#   swap       the fit's draws, with only the share form changed
#   refit_*    the same copies, with the overdispersion (beta0, gamma0,
#              gamma1) and a shift of the junk re-tuned to the metabarcoding
#              data for each draw (likelihood x the model's priors on the
#              overdispersion), under each form;
#              *_delta also frees delta. "qpcr" versions take hake's copies
#              from each bottle's own qPCR wells instead of from the fit.
#   presence   hake's metabarcoding detection rate against its copies from
#              the qPCR wells alone: a 1-D posterior per bottle with the
#              standards-only curves, and no field, no metabarcoding and no
#              share form. 1 - exp(-copies) is the chance that the aliquot
#              holds hake at all, so it is an upper limit on the rate.
# The copies in swap and refit_* come from a fit that assumed Model B, so
# they favour it: this can point to a cause, not prove it.
#
# Step 1, where the chain CSVs are (writes the thinned draws to stdout):
#   ssh stats2 'cd <checkout> && STEP=extract DIR=outputs/joint/real_plates Rscript -' \
#     < R/check_hake_mismatch.r > outputs/joint/real_plates/draws_thin_edna.rds
# Step 2, anywhere:
#   DIR=outputs/joint/real_plates Rscript R/check_hake_mismatch.r
#
# Env: STEP (extract or check), DIR, MODE (edna), N_DRAWS (200, as ppc_joint),
#      N_OPT (draws re-tuned; 50), SEED (1), CHECK_STAN (1: compare the R
#      likelihood with the Stan function first; compiles for about a minute).
# Out: <DIR>/hake_mismatch_{ppc,fits,presence}.csv
# =============================================================================
DIR  <- Sys.getenv("DIR", "outputs/joint/real_plates")
MODE <- Sys.getenv("MODE", "edna")
N_DRAWS <- as.integer(Sys.getenv("N_DRAWS", "200"))

if (Sys.getenv("STEP", "check") == "extract") {
  suppressMessages({library(cmdstanr); library(posterior)})
  f <- sort(list.files(file.path(DIR, paste0("csv_", MODE)), "\\.csv$", full.names = TRUE))
  x <- read_cmdstan_csv(f, variables = c("log_lambda_edna", "beta0_phi", "gamma0_phi", "gamma1_phi"))
  m <- unclass(as_draws_matrix(x$post_warmup_draws))
  sel <- unique(round(seq(1, nrow(m), length.out = min(N_DRAWS, nrow(m)))))   # as ppc_joint()
  con <- pipe("cat", "wb"); saveRDS(m[sel, ], con); close(con)
  quit(save = "no")
}

suppressMessages({source("R/fit_joint.r"); library(posterior)})
N_OPT <- as.integer(Sys.getenv("N_OPT", "50"))
SEED <- as.integer(Sys.getenv("SEED", "1")); set.seed(SEED)

m    <- readRDS(file.path(DIR, sprintf("draws_thin_%s.rds", MODE)))
r    <- readRDS(file.path(DIR, sprintf("fit_%s.rds", MODE)))
real <- real_joint_object()
sd   <- real_stan_data(real, MODE, r$opts)
N <- sd$N; S <- sd$S; K <- S + 1L; nd <- nrow(m)
le <- array(m[, sprintf("log_lambda_edna[%d,%d]", rep(seq_len(N), K), rep(seq_len(K), each = N))], c(nd, N, K))
phi <- m[, c("beta0_phi", "gamma0_phi", "gamma1_phi")]
FORMS <- c(ModelB = 1L, bbqm = 2L)

# ---- predictive checks for given copies (nd x N x K) and phi -----------------
ppc_rows <- function(le, phi, form, name) {
  x <- m[seq_len(nrow(phi)), , drop = FALSE]
  x[, sprintf("log_lambda_edna[%d,%d]", rep(seq_len(N), K), rep(seq_len(K), each = N))] <- le
  x[, c("beta0_phi", "gamma0_phi", "gamma1_phi")] <- phi
  for (v in c("kappa_qpcr[1]")) if (!v %in% colnames(x)) x <- cbind(x, setNames(data.frame(1), v)[rep(1, nrow(x)), , drop = FALSE] |> as.matrix())
  stub <- list(draws = function(variables, format) x[, variables, drop = FALSE])
  s2 <- sd; s2$mb_pi_form <- form
  s2$N_qpcr_long <- 0L                       # only the metabarcoding checks
  e <- ppc_edna(stub, real, s2, seq_len(nrow(x)))
  rbind(cbind(variant = name, check = "detection rate", e$mb[, c("species", "depth", "n", "obs", "lo", "med", "hi")]),
        cbind(variant = name, check = "read share", setNames(e$mb_share, c("species", "depth", "n", "obs", "lo", "med", "hi"))))
}

# ---- metabarcoding log-likelihood, as edna_mb_aliquot_loglik_amp() -----------
ri <- sd$mb_sample_idx; R <- length(ri)
off <- log(sd$vol_aliquot / 100) + as.numeric(sd$mb_log_dilution)
tot <- as.numeric(sd$mb_total); Y <- matrix(as.numeric(sd$mb_reads), R, K)
lse <- function(a) { mx <- do.call(pmax, as.data.frame(a)); mx + log(rowSums(exp(a - mx))) }
log_k <- function(x) { lam <- exp(x); ifelse(lam < 1e-8, lam / 2, x - log(-expm1(-lam))) }
log1mexp <- function(x) ifelse(x > -0.693, log(-expm1(x)), log1p(-exp(x)))   # log(1 - exp(x)), x < 0
mb_ll <- function(L, b0, g0, g1, form) {      # L: R x K log copies in the aliquot
  lK <- log_k(L)
  lpi <- if (form == 1L) lK - lse(lK) else lK - log(exp(lK) + rowSums(exp(L)) - exp(L))
  lpi <- pmin(lpi, -1e-12)
  lphi <- b0 + lse(L) + pmax(g0 - g1 * lK, 0)
  a <- exp(lpi + lphi); b <- exp(log1mexp(lpi) + lphi)
  lbb <- lchoose(tot, Y) + lbeta(Y + a, tot - Y + b) - lbeta(a, b)
  lp0 <- -exp(L); lp1 <- log1mexp(pmin(lp0, -1e-300))
  ll <- ifelse(Y > 0, lp1 + lbb, { mx <- pmax(lp0, lp1 + lbb); mx + log(exp(lp0 - mx) + exp(lp1 + lbb - mx)) })
  matrix(ll, R, K)
}
# The R likelihood must match the model's own Stan function
if (Sys.getenv("CHECK_STAN", "1") == "1") {
  inc <- "external/HSGP4eDNA/stan/include"
  sf <- cmdstan_model(write_stan_file(sprintf("functions {\n%s\n}", paste(readLines(file.path(inc, "edna_functions.stan")), collapse = "\n"))),
                      compile = FALSE)
  sf$compile(compile_standalone = TRUE)
  for (d in c(1L, nd)) for (fm in FORMS) {
    L <- matrix(le[d, ri, ], R, K) + off
    st <- sf$functions$edna_mb_loglik_amp(ri, lapply(seq_len(R), function(i) as.integer(Y[i, ])), as.integer(tot),
            matrix(le[d, , ], N, K), off, rep(0, K), phi[d, 1], phi[d, 2], phi[d, 3], fm)
    e <- max(abs(st - rowSums(mb_ll(L, phi[d, 1], phi[d, 2], phi[d, 3], fm))))
    cat(sprintf("R against Stan metabarcoding log-likelihood, draw %d, form %d: max |difference| %.1e\n", d, fm, e))
    stopifnot(e < 1e-5)
  }
}

# ---- hake copies from each bottle's qPCR wells alone --------------------------
# A 1-D posterior of log copies per bottle (of 100 uL extract) on a grid, with
# the curves and Ct settings of the fit; prior normal, sd 4, centred on 100
# copies per bottle (1 per uL).
G <- seq(log(100) - 12, log(100) + 14, by = 0.05)
qi <- sd$qpcr_sample_idx
stopifnot(sd$qpcr_curve_model == 2L)
qp <- matrix(dnorm(G, log(100), 4, log = TRUE), N, length(G), byrow = TRUE)
for (w in seq_along(qi)) {
  x <- G + log(sd$vol_aliquot / 100) + sd$qpcr_log_dilution[w]
  if (sd$qpcr_detect[w] == 1L) {
    xm <- if (sd$ct_mean_cond == 1L) log_k(x) else x; xs <- if (sd$ct_sd_cond == 1L) log_k(x) else x
    p <- sd$qpcr_plate_idx[w]
    mu <- sd$alpha_ct_fixed[p] - sd$beta_ct_fixed[p] * xm
    sg <- sqrt(sd$sigma0_ct^2 + exp(2 * (sd$gamma0_ct + sd$gamma1_ct * xs)))
    z <- (sd$qpcr_ct[w] - mu) / sg
    ll <- log(-expm1(-sd$kappa * exp(x))) + (if (sd$ct_nu > 0) dt(z, sd$ct_nu, log = TRUE) else dnorm(z, log = TRUE)) - log(sg)
  } else ll <- -sd$kappa * exp(x)
  qp[qi[w], ] <- qp[qi[w], ] + ll
}
qp <- exp(qp - apply(qp, 1, max)); qp <- qp / rowSums(qp)
has_q <- seq_len(N) %in% qi
le_q <- le                                     # hake's copies replaced by qPCR-only draws
for (i in which(has_q)) le_q[, i, 1] <- sample(G, nd, TRUE, qp[i, ]) + runif(nd, -0.025, 0.025)

# ---- 1. swap the share form on the fit's draws --------------------------------
out <- rbind(ppc_rows(le, phi, 1L, "swap ModelB"), ppc_rows(le, phi, 2L, "swap bbqm"))
# The Model B detection rates involve no random numbers, so they must equal
# the fit's own
own <- r$ppc$edna$mb; mine <- out[out$variant == "swap ModelB" & out$check == "detection rate", ]
gap <- max(abs(as.matrix(own[, c("lo", "med", "hi")]) - as.matrix(mine[, c("lo", "med", "hi")])))
cat(sprintf("Model B detection rates against the fit's own: max |difference| %.1e\n", gap))
stopifnot(sd$mb_pi_form == 1L, gap < 1e-6)

# ---- 2. re-tune the nuisance terms under each form -----------------------------
lprior <- function(b0, g0, g1)                 # the model's priors
  dnorm(b0, sd$prior_beta0_phi_mu, sd$prior_beta0_phi_sig, log = TRUE) +
  dnorm(g0, sd$prior_gamma0_phi_mu, sd$prior_gamma0_phi_sig, log = TRUE) +
  dnorm(g1, sd$prior_gamma1_phi_mu, sd$prior_gamma1_phi_sig, log = TRUE)
od <- unique(round(seq(1, nd, length.out = min(N_OPT, nd))))
fits <- list()
tune <- function(src, form, free_delta, name) {
  P <- matrix(NA_real_, length(od), 5, dimnames = list(NULL, c("b0", "g0", "g1", "junk_shift", "delta")))
  LL <- numeric(length(od)); LLk <- matrix(0, length(od), K); L2 <- src[od, , , drop = FALSE]
  for (j in seq_along(od)) {
    L0 <- matrix(src[od[j], ri, ], R, K) + off
    f <- function(p) {
      L <- L0; L[, K] <- L[, K] + p[4]; if (free_delta) L[, 1] <- L[, 1] + p[5]
      if (max(abs(p)) > 12) return(1e10)
      g0 <- exp(p[2]); g1 <- exp(p[3])
      # beyond log phi ~ 25 the beta functions lose precision (a probability
      # can come out above 1), so such values are refused
      if (p[1] + max(lse(L)) + g0 - g1 * min(log_k(L)) > 25) return(1e10)
      ll <- mb_ll(L, p[1], g0, g1, form)
      v <- -sum(ll) - lprior(p[1], g0, g1)
      if (is.finite(v) && max(ll) < 1e-6) v else 1e10
    }
    p0 <- c(phi[od[j], 1], log(phi[od[j], 2:3]), 0, if (free_delta) 0)
    o <- optim(p0, f, method = "Nelder-Mead", control = list(maxit = 2000, reltol = 1e-9))
    o <- optim(o$par, f, method = "Nelder-Mead", control = list(maxit = 2000, reltol = 1e-9))   # restart
    if (o$convergence != 0) warning(name, ": draw ", j, " did not converge")
    d <- if (free_delta) o$par[5] else 0
    P[j, ] <- c(o$par[1], exp(o$par[2:3]), o$par[4], d)
    L <- L0; L[, K] <- L[, K] + o$par[4]; L[, 1] <- L[, 1] + d
    v <- mb_ll(L, P[j, 1], P[j, 2], P[j, 3], form); LL[j] <- sum(v); LLk[j, ] <- colSums(v)
    L2[j, , K] <- L2[j, , K] + o$par[4]; L2[j, , 1] <- L2[j, , 1] + d
  }
  fits[[name]] <<- list(ll = LL, llk = LLk, P = P)
  ppc_rows(L2, P[, 1:3], form, name)
}
for (src in c("fit", "qpcr")) for (fd in c(FALSE, TRUE)) for (fm in names(FORMS)) {
  nm <- sprintf("refit %s copies, %s%s", src, fm, if (fd) ", delta" else "")
  out <- rbind(out, tune(if (src == "fit") le else le_q, FORMS[[fm]], fd, nm)); cat("done:", nm, "\n")
}
out$inside <- out$obs >= out$lo & out$obs <= out$hi
fit_tab <- do.call(rbind, lapply(names(fits), function(n) {
  z <- fits[[n]]; base <- fits[[sub("bbqm", "ModelB", sub(", delta", "", n))]]
  q <- function(x, w) unname(quantile(x, w))
  data.frame(variant = n, draws = length(z$ll), loglik = median(z$ll),
             gain = median(z$ll - base$ll), gain_lo = q(z$ll - base$ll, .05), gain_hi = q(z$ll - base$ll, .95),
             setNames(as.list(apply(z$llk - base$llk, 2, median)), paste0("gain_", c(attr(sd, "species"), "junk"))),
             delta = median(z$P[, "delta"]), delta_lo = q(z$P[, "delta"], .05), delta_hi = q(z$P[, "delta"], .95),
             junk_shift = median(z$P[, "junk_shift"]), b0 = median(z$P[, "b0"]), g0 = median(z$P[, "g0"]), g1 = median(z$P[, "g1"]))
}))

# ---- 3. hake presence in the metabarcoding against the qPCR-only copies --------
use <- has_q[ri]
pr <- function(d) rowSums(qp[ri, ] * -expm1(-exp(outer(off + d, G, "+"))))    # P(aliquot holds hake)
p0 <- pr(0)
lam <- rowSums(qp[ri, ] * G[col(qp[ri, ])]) + off                            # posterior mean log copies in the aliquot
bin <- cut(exp(lam), c(0, 0.3, 1, 3, 10, 30, 100, Inf), right = FALSE)
pres <- do.call(rbind, lapply(levels(bin), function(b) {
  k <- use & bin == b; if (!any(k)) return(NULL)
  data.frame(copies_in_aliquot = b, replicates = sum(k), bottles = length(unique(ri[k])),
             observed_detection = mean(Y[k, 1] > 0), expected_presence = mean(p0[k]),
             median_share_when_present = if (any(Y[k, 1] > 0)) median((Y[, 1] / tot)[k & Y[, 1] > 0]) else NA)
}))

write.csv(out, file.path(DIR, "hake_mismatch_ppc.csv"), row.names = FALSE)
write.csv(fit_tab, file.path(DIR, "hake_mismatch_fits.csv"), row.names = FALSE)
write.csv(pres, file.path(DIR, "hake_mismatch_presence.csv"), row.names = FALSE)
options(width = 200)
cat("\ndepths inside the 90% interval (of 5), by species:\n")
h <- out[out$species == "hake", ]
print(with(out, tapply(inside, list(factor(variant, unique(variant)), paste(species, check)), sum, na.rm = TRUE)))
cat("\n"); print(fit_tab, digits = 3); cat("\n"); print(pres, digits = 2)
print(h[grepl("^refit fit", h$variant), ], digits = 2, row.names = FALSE)
