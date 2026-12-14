# stats3 and stats2 (the St Andrews compute servers)

The procedures are in `notes/stats3_guide.md`. stats2 (added 2026-12-07) has
the same specs and follows the same rules; its differences are in the
guide's "stats2" part. The rules:

- **Launching or stopping anything on stats3 needs the user's explicit
  "yes" in chat, every time.** That includes:
  - `tools/stats3_reruns.sh stage`, `launch` and `run`;
  - `tmux kill-*` and `Ctrl-c` in a job window;
  - `rm`, and git operations that change a checkout;
  - recompiling while jobs run, since a recompile can break the running
    executables.

  Read-only checks don't need approval: `tmux ls`, `tail` of logs, `ls`, and
  `tools/stats3_reruns.sh status` / `list`.
- **Jobs go through `tools/stats3_reruns.sh`.** They run as windows in a
  detached tmux session (`SESSION`, default `reruns`), under `nice`, from the
  repo root, each logging to `logs/<job>.log`. Don't start fits any other way.
- **Core budget: keep the total at or below 24 per server.** Each Stan
  chain uses one core, and no fit uses within-chain threading. Before
  launching, add up the cores of the jobs already running
  (`tools/stats3_reruns.sh list` gives the cores per stage), and check
  `uptime`: when other users' jobs leave fewer free cores than that, stay
  within what is free.
- **Never wait on a long fit** (5–10 h or more). Launch it, say when to check
  back, and stop.
- **Two checkouts:**
  - `/fast_raid/ej45/eDNAVisualJointModel` (main);
  - `/fast_raid/ej45/eDNAVisualJointModel_grid` (a second one, so new jobs
    don't recompile a model that running jobs use).

  Check which one a job runs in. stats2 has one checkout,
  `/fast_raid/ej45/eDNAVisualJointModel`.
- **Bring results back with rsync** (guide, Part 9). Leave the chain CSVs
  on stats3 unless a later step needs them, such as `R/gq_joint.r`.
