---
description: Run the smoke test and summarise only the failing checks
---
Run the full smoke test from the repo root:

```bash
mkdir -p outputs/smoke && Rscript tests/smoke.R > outputs/smoke/smoke_run.log 2>&1
```

- It takes about 1.5 h, and longer on a loaded Mac. Run it in the background
  and don't poll it. You'll be told when it exits.
- When it ends, read the results table, `outputs/smoke/smoke_results.csv`.
- **If every check passed,** say so in one line with the count, e.g. "44 of 44".
- **If any failed,** report only the failing checks: case, check, value. For
  each one, quote the few relevant lines from that case's log in
  `outputs/smoke/`: the R error, the sampler warning, or the check's
  numbers. Leave out the sampler's routine `Chain …` and "Informational
  Message" lines.
- Say whether a failure looks like a real bug or chance. One known chance
  failure is noted in the ROADMAP, section 7: the visual Beaufort case's
  95%-interval check fails about 1 time in 20.
- Don't change code in this command. Propose fixes separately.
