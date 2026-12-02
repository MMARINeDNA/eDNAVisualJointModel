---
description: Read-only status of the stats3 jobs (tmux, logs, expected outputs)
allowed-tools: Bash(ssh stats3 tmux ls), Bash(ssh stats3 tmux list-windows *), Bash(ssh stats3 tail *), Bash(ssh stats3 ls *), Bash(ssh stats3 /fast_raid/ej45/eDNAVisualJointModel/tools/stats3_reruns.sh status), Bash(ssh stats3 /fast_raid/ej45/eDNAVisualJointModel_grid/tools/stats3_reruns.sh status), Read, Grep
---
Report the state of the jobs on stats3. **This command is read-only.**

- Never start, stop, relaunch, recompile, pull, edit or delete anything.
- Use only plain, single commands. No `;`, `&&`, pipes or quoted command
  strings sent to the remote shell.

There are two checkouts: `/fast_raid/ej45/eDNAVisualJointModel` (main) and
`/fast_raid/ej45/eDNAVisualJointModel_grid`. Check both. Skip one if it
doesn't exist.

1. **Sessions and windows:** `ssh stats3 tmux ls` and
   `ssh stats3 tmux list-windows -a`.
2. **Last line of every log:** `ssh stats3 <checkout>/tools/stats3_reruns.sh status`.
3. **For each job that isn't `DONE`,** run `ssh stats3 tail -n 15 <checkout>/logs/<job>.log`.
   Note:
   - the chain progress (`Iteration: … / …`);
   - any `FAILED` line or R error;
   - for finished fits, the divergences, max R-hat and run time the scripts
     print.
4. **Expected outputs:**
   - Read the job's case in `tools/stats3_reruns.sh` (locally) to find its
     `OUT` folder and the files it writes, e.g. `fit_<mode>.rds` or
     `real_runs.csv`.
   - Run `ssh stats3 ls -la <checkout>/<OUT>` to see which exist, with their
     times.

Finish with a table, one row per job:

- job;
- checkout;
- state: running, done, failed, or not started;
- progress or result in one line;
- outputs present.

Then list what is ready to copy back (guide, Part 9). Apply
`.claude/rules/diagnostics.md` to any finished fit: a non-converged fit is
"done, failing", not a result.
