---
paths:
  - "stan/**/*.stan"
  - "external/HSGP4eDNA/stan/**/*.stan"
  - "tests/*.R"
---
# Stan code

- **Non-centred by default.** Latent effects (the GP weights `z_beta`, the
  bottle noise `g_raw`) are drawn as standard normals and scaled in
  transformed parameters. If a centred form is kept as an option, say in the
  header comment why. The junk noise is an example: `junk_noise_dist = 1` is
  centred, and it mixes badly once the dilutions are modelled (ROADMAP §3).
- **Bounds must match the priors.**
  - A declared bound truncates its prior. Say so in the header and in the
    prior's comment. Example: `inv_sqrt_phi_nb` has `<lower=0.01>`, so
    φ ≤ 10⁴ under a half-normal prior.
  - When a bound changes, update the inits in the R driver so they start
    inside it. See the `log_b` init with `b_min` in `R/fit_visual.r`.
- **Every new option must be exact when switched off.** With the option off,
  the log density equals the model before the option, at random parameter
  values. Extend the matching test in the same PR:
  - joint model: `tests/joint_exactness.R`;
  - visual NB and visibility options: `tests/visual_nb.R`;
  - detection functions: `tests/visual_detection.R`.
- **Shared code goes in includes.**
  - Visual functions belong in `stan/include/visual_functions.stan`.
  - eDNA and HSGP functions belong to HSGP4eDNA (`external/HSGP4eDNA/stan/include/`).
    Change them there, never in a copy here.
- **Basis size and length-scale floor.**
  - The basis comes from the design-based prior: `gp_prior_from_design()` and
    `hsgp_basis_rule()` (Riutort-Mayol et al.) in
    `external/HSGP4eDNA/R/functions.R`, with the 800-function budget.
  - Check every fit with `floor_check()`. A flag means the basis may be
    limiting the fit. On the real fits it is expected and reported, not a
    failure (`.claude/rules/diagnostics.md`). Refit with a larger `M_max`
    when an output needs finer resolution or may be sensitive to the basis.
- **Keep sampling unchanged where possible.** Summaries that need no
  randomness, such as maps and predictive densities, go in generated
  quantities.
- **Compiled binaries and `.hpp` files are never committed.** `.gitignore`
  whitelists only `.stan` sources under `stan/`.
