---
description: Plan a stats3 launch (stage number or job name) and launch only after an explicit yes
argument-hint: <stage 1-6 | job name> [env, e.g. CMP_SEEDS="4 5" SESSION=grid]
disable-model-invocation: true
---
Prepare to launch on stats3: `$ARGUMENTS`

**Before running anything that changes stats3,** gather and show the
following, using read-only commands only (`.claude/rules/stats3.md`):

1. **What runs:**
   - for a stage, the jobs from `tools/stats3_reruns.sh list` (read it
     locally);
   - for a job, its case in `tools/stats3_reruns.sh`.
2. **The exact command,** e.g.
   `ssh stats3 'cd /fast_raid/ej45/eDNAVisualJointModel && SESSION=reruns tools/stats3_reruns.sh stage 3'`,
   with every environment variable written out.
3. **Which checkout and which branch:**
   - check what's checked out with `ssh stats3 git -C <checkout> log -1 --oneline`
     and `ssh stats3 git -C <checkout> status -sb`;
   - say whether it matches `origin/main`, and whether a `pull` plus
     `run compile` is needed first. Don't do either yet.
4. **Cores:**
   - the cores this launch uses: each chain is one core, and the job case or
     `list` gives the count;
   - the cores already in use (`/stats3-status`);
   - the total. Stop if the total would exceed 24.
5. **Expected run time,** from `notes/stats3_guide.md` (the stage table or
   the job's section), quoted with where it came from.
6. **Anything that would break running jobs,** e.g. recompiling a model
   another job is using (guide, Part 8).

Then ask: "Launch this? (yes/no)", and wait.

- Only an explicit "yes" from the user in chat counts. Anything else means
  don't launch.
- On "yes", run exactly the command shown. It launches detached tmux windows
  under `nice`.
- Report the windows created and the log files to watch. Don't wait on the
  jobs.
