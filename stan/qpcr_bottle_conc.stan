// =============================================================================
// qpcr_bottle_conc.stan
//
// Hake concentration in each bottle from its qPCR wells alone, with the
// standard curves fixed at the standards-only fit (R/fit_qpcr_standards.r).
// No spatial field, no bottle effect, no intercept: each bottle's log
// concentration has its own wide prior. Used by R/check_bottle_sd.r to
// estimate the between-bottle SD from paired bottles (after Ole Shelton's
// check, 2026-12-08).
//
// Well w of bottle b on plate p, dilution fraction d_w, v uL of template:
//   lambda_w = c_b * d_w * v             expected copies in the well
//   detection   G_w ~ Bernoulli(1 - exp(-kappa * lambda_w))
//   Ct | G_w=1  C_w ~ Normal(alpha_p - beta_p * log(lambda_w), sigma_C(lambda_w))
//   sigma_C(lambda) = sqrt(sigma0^2 + exp(2 (gamma0 + gamma1 log lambda)))
// ct_cond = 0: the qPCR vignette's form (Ct mean and SD at the expected copies
//              lambda_w), the form of qpcr_standards.stan. With gamma1 < 0
//              the SD grows without limit as copies fall.
// ct_cond = 1: Ct mean and SD at the expected copies given detection,
//              lambda_w / (1 - exp(-lambda_w)) >= 1, as the joint model's
//              ct_mean_cond = ct_sd_cond = 1 (HSGP4eDNA
//              edna_qpcr_sd_log_copies()): the SD is capped at its one-copy
//              value and the mean Ct at the one-copy Ct.
// =============================================================================

data {
  int<lower=1> N_bottle;
  int<lower=1> N_well;
  int<lower=1> N_plate;
  array[N_well] int<lower=1, upper=N_bottle> bottle;
  array[N_well] int<lower=1, upper=N_plate> plate;
  array[N_well] int<lower=0, upper=1> detect;
  vector[N_well] ct;                       // ignored where detect = 0
  vector[N_well] log_dil;                  // log dilution fraction (0 = undiluted)
  real<lower=0> vol_reaction;              // uL of template per reaction
  vector[N_plate] alpha_ct;                // fixed: one-copy Ct per plate
  vector<lower=0>[N_plate] beta_ct;        // fixed: cycles per log copy
  real gamma0;
  real gamma1;
  real<lower=0> sigma0;
  real<lower=0, upper=1> kappa;
  vector[2] prior_log_c;                   // normal(mean, sd), log copies per uL of extract
  int<lower=0, upper=1> ct_cond;
}

parameters {
  vector[N_bottle] log_c;                  // log copies per uL of extract
}

model {
  log_c ~ normal(prior_log_c[1], prior_log_c[2]);
  {
    vector[N_well] ll = log_c[bottle] + log_dil + log(vol_reaction);
    for (w in 1:N_well) {
      real lam = exp(ll[w]);
      if (detect[w] == 1) {
        real lc = ct_cond == 1 ? ll[w] - log1m_exp(-lam) : ll[w];
        target += log1m_exp(-kappa * lam)
                  + normal_lpdf(ct[w] | alpha_ct[plate[w]] - beta_ct[plate[w]] * lc,
                                sqrt(square(sigma0) + exp(2 * (gamma0 + gamma1 * lc))));
      } else {
        target += -kappa * lam;
      }
    }
  }
}
