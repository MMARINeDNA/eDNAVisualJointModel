# Convergence diagnostics

**A fit counts as a result only if it is clean.** Report or summarise a fit
with any of the following only when the fit is labelled as failing and the
problem is named, e.g. "not converged: max R-hat 1.25 on the qPCR noise
terms".

- any divergent transitions;
- max R-hat > 1.01 on the reported parameters;
- bulk or tail ESS below about 400;
- E-BFMI warnings (below 0.3 in any chain);
- length-scale floor flags (`floor_check()`).

Max-treedepth hits are not a failure on their own, but report how many there
were.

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
