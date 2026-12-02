---
description: Refresh docs/explainer.md from current output files and list every number that changed
argument-hint: [section(s) to refresh; default all]
---
Refresh `docs/explainer.md` (sections: `$ARGUMENTS`, or all if empty) from
current output files only. Follow `.claude/rules/reporting.md`.

1. For each number in the sections, find the output file it comes from,
   for example:
   - `outputs/joint/<run>/compare_*.csv`;
   - `real_params.csv`, `real_runs.csv`;
   - `outputs/visual/...`;
   - a figure script in `docs/explainer/`.

   If a number has no source file, flag it. Don't keep or invent it.
2. Re-run a figure script in `docs/explainer/` only if its inputs exist
   locally and the script runs in minutes. Never start fits here.
3. Update the text, tables and the status notes at the top of the file.
   Don't touch any fit that fails `.claude/rules/diagnostics.md`. Label it as
   failing and name the problem.
4. Re-render:
   `quarto render docs/explainer.md --to html --embed-resources`.
   `docs/` is git-ignored, so new figures need `git add -f`.
5. **Reply with a change list:** every number that changed, as
   old → new, with the section and the source file. Also list any number
   left unsourced, and any figure you couldn't rebuild, with the reason.
