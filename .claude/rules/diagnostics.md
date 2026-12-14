# Convergence diagnostics

**A fit counts as a result only if it is clean.** Report or summarise a fit
with any of the following only when the fit is labelled as failing and the
problem is named, e.g. "not converged: max R-hat 1.25 on the qPCR noise
terms".

- any divergent transitions;
- max R-hat > 1.01 on the reported parameters;
- bulk or tail ESS below about 400;
- E-BFMI warnings (below 0.3 in any chain).

Max-treedepth hits are not a failure on their own, but report how many there
were.

**Length-scale floor flags (`floor_check()`) are not a failure either.** On
the real fits they are expected, and mark the resolution limit of the
800-function basis (decided 2026-10-22; ROADMAP_2026-10-21, section 6). Always
report which species and axes are flagged, and for a flagged species:
- say that its map is resolved only to about the floor (40 km east-west ×
  70 km north-south on the real fits), so finer hot spots are smoothed;
- don't report its length-scales or GP marginal SD as properties of the
  species;
- don't present the basis as adequate: keeping 800 is a computational
  compromise.

**Scope.**
- These thresholds are for results: README tables, the explainer, notes and
  PR descriptions.
- The smoke test and the exactness tests use short chains and their own
  looser checks on purpose (`tests/smoke.R` header). Don't apply these
  thresholds to them.
- The repo's fit summaries record max R-hat over the hyperparameters
  (`max_rhat`). Say which parameters an R-hat covers.

**How to check.**
- With the CmdStan fit, or the chain CSVs read back with
  `cmdstanr::as_cmdstan_fit()`:
  - use `fit$diagnostic_summary()` for divergences, treedepth and E-BFMI;
  - use `posterior::summarise_draws()` (`rhat`, `ess_bulk`, `ess_tail`).
- The saved `fit_<mode>.rds` summaries keep `divergences`, `treedepth_hits`,
  `ebfmi`, `max_rhat` and the floor check, but not the draws. ESS needs the
  chain CSVs. If they're gone, say which checks couldn't be done.

**Always record with a result:**
- `adapt_delta`, chains, warm-up and sampling iterations, and the seed;
- the CmdStan version (`cmdstanr::cmdstan_version()`);
- the HSGP4eDNA commit (`git submodule status`).
