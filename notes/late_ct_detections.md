---
title: "Late qPCR detections and the real eDNA fit's convergence"
date: "2026-12-02"
---

**Real data:** 2019 hake qPCR (MURI), 35°N study domain. Every number
below comes from a file named next to it, written by `R/check_late_ct.r`
(`outputs/joint/real_ctcond/late_ct_*.csv`) or by `R/fit_joint_real.r`
(`outputs/joint/real_ctcond/real_runs.csv`, and for the fix-A re-fits
`outputs/joint/real_ctmean/real_{runs,params,floor}.csv`).

## The problem

The real eDNA-only fit with the Ct SD bounded at low copies
(`jreal_edna_ctcond`: 4 chains, 1000 warm-up + 1000 draws, seed 42,
`adapt_delta` 0.9, CmdStan 2.38.0, HSGP4eDNA `5515a04` (v1.12), Ct SD
`conditional`, qPCR curves estimated, sampling-depth smooth) **did not
converge**: max R-hat 2.66 over the hyperparameters, no divergences
(`real_runs.csv`). The joint fit with free conversion factors
(`jreal_joint_conv_ctcond`) fails the same way (max R-hat 1.72).

Each chain settles at its own value of two terms and does not move from it
over the 1000 draws (`late_ct_chains.csv`; the first- and second-half mean
`lp__` agree within each chain):

| Chain | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| hake bottle-noise CV | 1.13 | 1.24 | 1.29 | 1.40 |
| Ct SD at 1 copy (cycles) | 5.45 | 4.42 | 4.07 | 2.12 |
| Ct SD at 10 copies (cycles) | 0.66 | 0.64 | 0.62 | 0.60 |
| mean hake log bottle effect, bottles with a well > 2 cycles late | −1.41 | −1.69 | −1.89 | −2.45 |

The chains agree at 10 copies, where the standards pin the Ct noise, and
disagree only below that.

**Why:** some field wells amplify later than a single copy should
(`late_ct_wells.csv`, `late_ct_standards.csv`). Compared with the mean Ct of
the 1 copy/µL standards on the same plate (2 µL reaction, so about 2
copies per well):

| Field wells detected | Wells | Bottles | Median IPC shift (cycles) | Share at 1:5 dilution |
|---|---|---|---|---|
| earlier | 998 | 383 | 0.07 | 0.15 |
| 0–1 cycles later | 128 | 103 | 0.04 | 0.26 |
| 1–2 cycles later | 93 | 80 | 0.08 | 0.37 |
| more than 2 cycles later | 95 | 69 | 0.09 | 0.49 |

The latest well is 8.93 cycles later. The 1 copy/µL standards scatter by
0.83 cycles within a plate (160 detected, 25 not, over 32 plates). The
internal positive control shows little inhibition in any group. Half of the
latest wells were run at the 1:5 dilution.

A detected well holds at least one copy, so a Ct several cycles past the
one-copy Ct can only come from noise. The model has two ways to absorb it:

- **a large Ct SD at one copy** (chain 1: 5.45 cycles, against the
  standards' 0.83); or
- **large bottle effects** (chain 4): the bottle is pushed far below one
  expected copy, and since the Ct mean is taken at the *expected* copies
  (not the copies given detection), the expected Ct can be as late as the
  data need. The v1.12 bound conditions the Ct SD on detection, but not the
  mean.

The sampler can't move between the two, so the chains disagree.

## What the replicate wells show

Each bottle has three hake wells in analysis A (one dilution per bottle). The
model already uses every well: each is its own observation, and the wells of
a bottle share its expected copies and bottle effect. So the spread between
wells of one bottle is Poisson sampling plus Ct noise, and the bottle noise is
the spread between bottles.

For each of the 95 wells more than 2 cycles late, the other wells of the same
bottle (`late_ct_replicates.csv`):

| Other wells in the bottle | Late wells | Median cycles later than the earliest other well | Share 3+ cycles later |
|---|---|---|---|
| all detected | 55 | 2.114 | 0.36 |
| some detected | 22 | 1.705 | 0.27 |
| all non-detects | 17 | – | – |
| no other well | 1 | – | – |

The within-bottle Ct SD of detected wells, over bottles with two or more
detected wells (`late_ct_replicate_sd.csv`):

| Bottles | Bottles counted | Median within-bottle Ct SD (cycles) | Share with SD > 2 |
|---|---|---|---|
| without a well over 2 cycles late | 382 | 0.38 | 0.01 |
| with one | 51 | 1.50 | 0.35 |

So most late wells are outliers within their own bottle: for 77 of the 95,
another well of the same water sample amplified earlier. A low bottle
cannot explain that, since it moves all of a bottle's wells together. It
points to Ct noise, or to artefacts in single wells. Fix A stops the model
from explaining these wells with a low bottle, so the replicate spread has to
be read as Ct noise. The 17 late wells whose other wells are all non-detects
fit a bottle near one copy, but their lateness is still Ct noise. The
field wells may therefore want a larger Ct SD at one copy than the standards
show (0.83 cycles); fix A does not remove that tension.

Analysis A has no further replicates. The earlier qPCR file had more wells per
bottle (dilution series), but no Ct values.

**What this does not show:** which explanation is right; whether the late
wells are real single-copy detections, artefacts or something lab-specific;
or whether the joint fit's failure has the same cause in full (its
hake length-scales are also at the floor).

## Open question (not asked)

How did the lab handle late detections in its own analyses: is there a Ct
cut-off (a limit of detection) past which a well is called a non-detect, and
why are diluted wells over-represented among the late ones? The lab's
analysis A was already cleaned ("one dilution per sample, no inhibited wells,
outliers dealt with"; ROADMAP_2026-10-21, section 5 item 1). We decided on
2026-12-02 not to ask for now and to go ahead with fix A.

## Fix A

Fix A, in HSGP4eDNA: an opt-in switch that evaluates the Ct mean of a
detected well at the copies given detection, λ/(1 − e^−λ), with its off
position equal to the current model. This follows the zero-truncated
(given presence) copies of Shelton et al. (2026, Appendix A) and bbqm, and
adds no parameters. It was already on the HSGP4eDNA roadmap (§3,
"Conditional copies in the qPCR Ct mean").

It is HSGP4eDNA v1.16 (commit `5852dd0`, MMARINeDNA/HSGP4eDNA#25), and the
joint model now pins that commit. The joint model takes it as
`ct_mean = "conditional"` (`CT_MEAN=conditional` in `R/fit_joint_real.r`).
The default, `"expected"`, leaves the model as it was
(`tests/joint_exactness.R`). The re-fits are the stats3 jobs
`jreal_edna_ctmean` and `jreal_joint_conv_ctmean` (`tools/stats3_reruns.sh`).

## Fix A did not make the fits converge

**Real data**, same data and filters as above. The two re-fits ran on stats3
from 2026-12-03 with 4 chains, 1000 warm-up + 1000 draws, seed 42,
`adapt_delta` 0.9, max treedepth 12, CmdStan 2.38.0, HSGP4eDNA `5852dd0`
(v1.16), Ct SD and Ct mean both `conditional`, qPCR curves estimated,
sampling-depth smooth, non-centred junk noise, ModelB read share, basis
budget 800. Neither converged. From `outputs/joint/real_ctmean/real_runs.csv`
(max R-hat over the hyperparameters), with the `_ctcond` fits from
`outputs/joint/real_ctcond/real_runs.csv` for comparison:

| Fit | Divergences | Treedepth hits | Min E-BFMI | Max R-hat, Ct mean at expected copies (`_ctcond`) | Max R-hat, fix A (`_ctmean`) |
|---|---|---|---|---|---|
| eDNA only | 0 | 0 | 0.578 | 2.66 | **2.32** |
| joint, free conversion factors | 0 | 0 | 0.533 | 1.72 | **2.16** |

(Divergences, treedepth hits and E-BFMI are the `_ctmean` fits.)

The terms that do not mix are the same as before
(`outputs/joint/real_ctmean/real_params.csv`; R-hat and bulk ESS):

| Term | eDNA only | joint, free conversion |
|---|---|---|
| hake bottle-noise `theta_bottle[1]` | 2.09, ESS 5.3 | 1.70, ESS 6.4 |
| Ct SD at low copies, `gamma0_ct_est[1]` | 2.32, ESS 5.0 | 2.16, ESS 5.2 |
| Ct SD at low copies, `gamma1_ct_est[1]` | 2.10, ESS 5.3 | 1.79, ESS 5.9 |

The hake length-scales sit at the basis floor on both axes in both fits,
and in the joint fit so do humpback's and PWSD's
(`outputs/joint/real_ctmean/real_floor.csv`). The visual-side terms of the
joint fit mix well.

So fix A, by itself, does not remove the trade-off between bottle noise and
Ct noise at low copies. It was meant to stop a low bottle from explaining a
late well; the replicate wells (above) suggest the late wells are Ct noise
within a bottle, and the chains still disagree on how large that noise is.

**Where each fix-A chain settles** (eDNA only; `R/check_late_ct.r` part 2,
stats3 job `jlatect_ctmean`, `outputs/joint/real_ctmean/late_ct_chains.csv`):

| Chain | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| hake bottle-noise CV | 1.16 | 1.15 | 1.28 | 1.43 |
| Ct SD at 1 copy (cycles) | 4.65 | 4.90 | 3.75 | 2.24 |
| Ct SD at 10 copies (cycles) | 0.65 | 0.65 | 0.63 | 0.60 |
| mean hake log bottle effect, bottles with a well > 2 cycles late | −1.48 | −1.45 | −1.83 | −2.55 |
| mean `lp__` | −25399 | −25440 | −25335 | −25197 |

The spread is the same as without fix A. In both fits the chain with the
largest bottle noise and smallest Ct SD at one copy has the highest mean
`lp__` (`_ctcond`: −25136 for chain 4 against −25438 to −25333 for the
others, `outputs/joint/real_ctcond/late_ct_chains.csv`). Within each chain
the two halves' mean `lp__` are close, so the chains are each held in their
own region rather than drifting.

**What this does not show:** whether chain 4's region is the posterior mode,
or whether the hake length-scale floor is a second, separate cause.

## Update 2026-12-14: Student-t Ct errors

With Student-t Ct errors (3 degrees of freedom), the chains no longer split:
max R-hat 1.026 over the hyperparameters in the real eDNA-only fit
(`outputs/joint/real_ctnu/real_runs.csv`), and 1.007 with the standard curves
also fixed from the standards and lognormal bottle noise
(`outputs/joint/real_plates/real_runs.csv`). Neither fit passes every check:
the first fails on R-hat, ESS and the length-scale floor, the second on the
floor only. See `docs/real_edna_convergence.md`, Sections 6 and 7.
