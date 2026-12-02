# eDNAVisualJointModel: notes for Claude

Joint model of eDNA (hake qPCR, MarVer1 metabarcoding) and visual line-transect
surveys off the US West Coast. Each species (hake, humpback, PWSD) has **one
latent density field**: a 2-D HSGP plus a bottom-depth spline, in animals/km².
Two observation models share it. The README explains the model; this file
holds the standing rules for working in the repo.

## Where the models live

| Model | Stan | R driver |
|---|---|---|
| eDNA only | `external/HSGP4eDNA/stan/hsgp_2d_bathysp.stan` | `R/fit_edna.r` |
| Visual only | `stan/hsgp_visual.stan` | `R/fit_visual.r`, `R/functions_visual.R` |
| Joint | `stan/hsgp_joint.stan` | `R/fit_joint.r`, `R/functions_joint.R` |

- The eDNA observation model, the HSGP helpers and the eDNA simulator live
  in the **`external/HSGP4eDNA` submodule** and are not copied here. The
  joint model `#include`s them by bare name; R passes the include paths
  (README, "How HSGP4eDNA is included").
- HSGP4eDNA is for simulation and method work only. Real-data fits and their
  bookkeeping belong in this repo.
- The submodule is pinned to one commit. **Never bump it without the
  user's explicit OK**, and run the smoke test before committing a bump.
- Shared visual Stan code is in `stan/include/visual_functions.stan`.

## Fixed settings

- **Every analysis, simulated or real, is restricted to the 35°N study
  domain** (README, "Study domain"). Real visual effort also uses Beaufort ≤ 5.
- **Run every script from the repo root.**
- **The repo is public.** The raw MURI files listed in `.gitignore` (section
  "Raw MURI inputs") are private. Never commit them, print them in full, or
  copy their contents into docs. The derived `data/processed/` files may be
  committed.
- `docs/` is git-ignored as a whole, but the explainer and its figures are
  tracked. Add new files there with `git add -f`.

## Workflow

- Work on a `claude/<topic>` branch and open a PR. Commit or push only when
  the user agrees. Never push to `main`.
- Before editing a ROADMAP, fetch and merge `main`, because the user edits it
  in other sessions.
- **Smoke test:** run `Rscript tests/smoke.R` before committing any change
  under `R/` or `stan/`, and before a submodule bump. It takes about 1.5 h
  (more on a loaded Mac), so run it in the background. If you skip it, say so
  and say why.
- When a model option is added, extend the exactness tests too
  (`.claude/rules/stan.md`).
- **Compute:**
  - The Mac is for short test fits only (minutes, small data, short chains).
  - Long fits go to stats3 through `tools/stats3_reruns.sh`
    (`.claude/rules/stats3.md`). Never wait on a long fit.
- **When results change,** update the README Status table and the current
  dated ROADMAP (the newest `ROADMAP_*.md`; older ones are archived).

## Where to look

- **Plans and open work:** the newest `ROADMAP_*.md`, currently
  `ROADMAP_2026-10-21.md`.
- **Server runs:** `notes/stats3_guide.md`.
- **Collaborator write-ups:** `docs/explainer.md`, built by the scripts in
  `docs/explainer/`.
- **Earlier model versions:** `docs/history/`, plus the git tag
  `pre-restructure`.
- **Real-data formatting choices:** `notes/muri_data_formatting.md`.
- **Rules by topic:** `.claude/rules/`:
  - `stan.md`: Stan code;
  - `diagnostics.md`: when a fit counts as a result;
  - `reporting.md`: numbers and citations;
  - `stats3.md`: the server.

## Writing docs and explainers

The explainer and notes are read by collaborators (Len Thomas, Ole Shelton)
who know the statistics but are not Stan developers.

- Write in plain language. Define a term the first time it is used.
- State the settings behind every result: data, seed(s), chains,
  iterations, basis budget, and the model options switched on.
- **Give no number that a script didn't produce** (`.claude/rules/reporting.md`).
- Label simulated and real-data results clearly, every time.
- Say what a result does not show, and keep open questions open.
