# Reporting numbers

- **Every number comes from a file a script wrote.** In a doc, explainer,
  note, README or PR description, name the output file each number comes
  from (for example `outputs/joint/real/real_params.csv`).
- Never retype numbers from the console or from memory. If a needed number
  isn't in any output file, change the script so it writes one, then quote
  that.
- **Label simulated and real-data results every time.** For simulations,
  give the simulator, the scenario and the seed(s). For real data, give the
  survey, the domain and the filters (35°N, Beaufort ≤ 5).
- **Use the same rounding as the source.** When numbers are rounded, round
  them the same way everywhere they appear.
- **Results that fail the diagnostics** (`.claude/rules/diagnostics.md`) are
  reported only with the failure named next to them.
- **Citations, once a manuscript starts:** cite only entries that exist in
  the project `.bib` file. Never invent a reference, a DOI or a page number.
  If a source is needed but missing, say so and ask.
