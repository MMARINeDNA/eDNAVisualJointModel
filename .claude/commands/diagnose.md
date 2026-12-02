---
description: Convergence diagnostics (and predictive-check plots) for a saved fit .rds
argument-hint: <path to fit_<mode>.rds> [chain CSV folder]
---
Diagnose the saved fit at `$ARGUMENTS`, applying `.claude/rules/diagnostics.md`.

1. **Read the `.rds`.** The repo's `fit_<mode>.rds` files are summaries,
   not CmdStan fits. They hold:
   - `divergences`, `treedepth_hits`, `ebfmi` and `max_rhat`
     (hyperparameters);
   - `floor` (the length-scale floor check);
   - `params` or `recovery` with quantiles and R-hat;
   - `opts`, `runtime_min`;
   - and, from 2026-10-28, `grid` and `ppc`.

   List which of these the file has.
2. **If a chain-CSV folder is given or recorded** (e.g. `CSV_DIR` for the
   `jreal_*` fits) and it exists, read the CSVs with
   `cmdstanr::as_cmdstan_fit()`. Compute:
   - `diagnostic_summary()`;
   - `posterior::summarise_draws()` with `rhat`, `ess_bulk` and `ess_tail`,
     over all parameters except the per-observation ones.

   Without CSVs, say that ESS couldn't be checked.
3. **Write `<fit folder>/diagnostics_<mode>.csv`,** one row per check:
   - check, value, threshold, pass;
   - plus the settings: `adapt_delta`, chains, warm-up and sampling
     iterations, seed, and the CmdStan and HSGP4eDNA versions if recorded.
     If not recorded, write "not recorded".
4. **If the fit has `ppc`,** draw the predictive-check figures with
   `R/plot_joint.r` (`plot_ppc_visual()`, `plot_ppc_edna()`, and the maps
   via `plot_field_maps()` if it has `grid`). Save them next to the fit as
   `diag_ppc_visual_<mode>.png`, `diag_ppc_edna_<mode>.png` and
   `diag_maps_<mode>.png`. **If it has no `ppc`,** run the convergence part
   only and say that `R/gq_joint.r` can add the checks from the chain CSVs.
5. **Reply with:**
   - a short table of the checks and verdict: clean, or failing with the
     problem named;
   - the files written.

   Don't summarise estimates from a failing fit as results.
- Use R scripts in the scratchpad, run from the repo root. Don't change
  repo code here.
