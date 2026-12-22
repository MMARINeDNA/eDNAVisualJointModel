---
title: "Why the real eDNA fits don't converge, and what we have tried"
subtitle: "An explainer for the eDNAVisualJointModel repository (draft for review)"
date: "2026-12-14"
toc: true
number-sections: true
---

> **Status.** Every number here comes from an output file named next to it.
> All results are on **real data**: the 2019 hake qPCR and the MarVer1
> metabarcoding of the MURI bottles, restricted to the 35°N study domain.
> The one exception is the recovery test in Section 6.1, which is simulated.
> **The latest eDNA-only fit (`_plates`) passes our convergence checks;** no
> other real eDNA-only or joint fit does, and their parameter values are
> quoted only to show *how* they fail. `_plates` still mispredicts how often
> hake is detected, and has run with one seed, so its hake estimates should
> not be interpreted yet (Section 7).

# The problem in one paragraph

The joint model has one latent density field per species, and two
observation models share it: the eDNA one and the visual line-transect one.
Fitted to the **visual data alone**, the real-data model converges: no
divergences, max R-hat 1.004 over the hyperparameters
(`outputs/joint/real/real_runs.csv`). Fitted to the **eDNA data alone**
(visual likelihood off), it did not, in any of the first three versions we
ran (Section 3). The failure was in **hake**, the only species with qPCR. In
the third of those fits, humpback's and PWSD's field terms mixed well, while hake's
**between-bottle noise** and its **qPCR Ct noise at low copies** did not mix
at all. The chains each settled on a different split of the same scatter
between those two terms and stayed there.

**Since then** (Section 6), heavier-tailed Ct errors and standard curves
fixed from the standards alone have made the chains agree, and the latest fit
converges. Its main open problem is that it mispredicts how often hake is
detected. Its hake map is also limited by the resolution of our basis
(Section 7).

# The eDNA observation model, briefly

Terms are defined as they come up.

- **Copies in a bottle.** For bottle *i* and species *s*, the expected DNA
  copies follow from the latent density field, a bottom-depth spline, a
  sampling-depth smooth and the volume filtered. They are multiplied by a
  **bottle-noise** term *g*, a mean-1 gamma variable with coefficient of
  variation (CV) 1/√θ (`theta_bottle`). The noise is the extra scatter
  between water bottles beyond what the field predicts. One *g* per bottle
  and species is shared by all of that bottle's qPCR wells and
  metabarcoding replicates.
- **qPCR (hake only).** Each well gets λ copies on average (the bottle's
  copies × the aliquot fraction × any dilution).
  - **Detection:** the well amplifies with probability 1 − e^(−κλ), the
    chance that at least one copy is in the well, scaled by an amplification
    probability κ.
  - **Ct of a detected well:** Normal with mean α_p − β_p · log λ, from a
    standard curve for each plate *p*.
  - **Ct SD:** σ_Ct = √(σ0² + exp(2(γ0 + γ1 log λ))). It grows at low
    copies when γ1 < 0, and never falls below the floor σ0.
  - **Shared terms:** κ, γ0, γ1 and σ0 are shared by all plates. All curve
    terms are estimated from the 659 standards *and* the field wells
    together.
- **Metabarcoding (all species).** A zero-inflated beta-binomial for each
  species' reads in each replicate, with an empirical overdispersion
  curve. The expected share is Shelton et al. (2026)'s Model B.

The data: 513 bottles at 167 stations, 1532 hake qPCR wells, 659 qPCR
standards and 1302 metabarcoding replicates (printed by
`R/fit_joint_real.r`; `logs/jreal_edna_ctmean.log`). Analysis A has three
hake wells per bottle.

# The first three fits

All three used `R/fit_joint_real.r`: 4 chains, 1000 warm-up + 1000
draws, seed 42, `adapt_delta` 0.9, max treedepth 12, per-plate qPCR curves
estimated, the sampling-depth smooth, and a basis budget of 800 functions.
R-hat is the maximum over the hyperparameters. None of the fits had
divergences or max-treedepth hits.

| eDNA-only fit (real data) | What changed | Min E-BFMI | Max R-hat | Source |
|---|---|---|---|---|
| original (2026-10-28) | Ct SD at the expected copies λ | 0.544 | **1.25, not converged** | `outputs/joint/real/real_runs.csv` |
| `_ctcond` (2026-10-29) | Ct SD at the copies given detection, λ/(1 − e^(−λ)), which caps it at its one-copy value | 0.518 | **2.66, not converged** | `outputs/joint/real_ctcond/real_runs.csv` |
| `_ctmean`, "fix A" (2026-12-03) | Ct SD and Ct **mean** both at the copies given detection | 0.578 | **2.32, not converged** | `outputs/joint/real_ctmean/real_runs.csv` |

The joint fits, with the cetaceans' conversion factors estimated, fail the
same way: max R-hat 1.72 (`_ctcond`) and 2.16 (`_ctmean`), from the same
files.

The `_ctcond` and `_ctmean` fits used HSGP4eDNA v1.12 (`5515a04`) and
v1.16 (`5852dd0`) respectively, on CmdStan 2.38.0. The original fit's
HSGP4eDNA commit is not recorded in its saved summary.

**Where each fit gets stuck** (R-hat and bulk effective sample size, ESS,
from each folder's `real_params.csv`):

- **Original:** the hake sampling-depth smooth (`beta_zdepth[1,·]`, R-hat up
  to 1.25, ESS 12), with the hake bottle noise close behind (R-hat 1.07, ESS
  42).
- **`_ctcond`:** each chain settles at its own split between bottle noise
  and Ct noise at one copy, and stays there. Per-chain means, from
  `outputs/joint/real_ctcond/late_ct_chains.csv`:

  | Chain | 1 | 2 | 3 | 4 |
  |---|---|---|---|---|
  | hake bottle-noise CV | 1.13 | 1.24 | 1.29 | 1.40 |
  | Ct SD at 1 copy (cycles) | 5.45 | 4.42 | 4.07 | 2.12 |
  | Ct SD at 10 copies (cycles) | 0.665 | 0.641 | 0.624 | 0.600 |

  The chains agree at 10 copies, where the standards pin the Ct noise, and
  disagree below it.
- **`_ctmean` (fix A):** the same terms, still stuck: hake
  `theta_bottle[1]` R-hat 2.09 (ESS 5.3), `gamma0_ct_est[1]` R-hat 2.32 (ESS
  5.0), `gamma1_ct_est[1]` R-hat 2.10 (ESS 5.3). Per-chain means, from
  `outputs/joint/real_ctmean/late_ct_chains.csv`:

  | Chain | 1 | 2 | 3 | 4 |
  |---|---|---|---|---|
  | hake bottle-noise CV | 1.16 | 1.15 | 1.28 | 1.43 |
  | Ct SD at 1 copy (cycles) | 4.65 | 4.90 | 3.75 | 2.24 |
  | Ct SD at 10 copies (cycles) | 0.647 | 0.651 | 0.627 | 0.602 |

  The same spread as before. Fix A did not move the chains together.
- **Log density by chain.** In both fits, the chain with the largest
  bottle noise and the smallest Ct SD at one copy (chain 4) also sits at the
  highest log posterior density (`lp__`, mean over draws, same files):

  | Fit | Chain 1 | Chain 2 | Chain 3 | Chain 4 |
  |---|---|---|---|---|
  | `_ctcond` | −25438 | −25373 | −25333 | −25136 |
  | `_ctmean` | −25399 | −25440 | −25335 | −25197 |

  Within each chain, the mean `lp__` of the first and second halves of the
  draws are close (columns `lp_first_half` and `lp_second_half`), much closer
  than the chains are to each other, so no chain is still drifting.
  The chains are not exploring one wide ridge together: each is held in its
  own region, and the regions differ in density by far more than the
  draws within a chain do. Chain 4's region is the most probable of the
  four found, but this does not show that it is the posterior mode, nor
  that four chains have found every region.
- **In every fit,** the hake length-scales sit at the basis floor on both
  axes (`real_floor.csv` in each folder).

# Why: late qPCR detections

Some detected field wells amplify later than a single copy should. Compared
with the mean Ct of the 1 copy/µL standards on the same plate (2 µL per
reaction, so about 2 copies per well), 95 of the detected field wells, in 69
bottles, come up more than 2 cycles later, and the latest 8.93 cycles later
(`outputs/joint/real_ctcond/late_ct_wells.csv`). By contrast, the 1 copy/µL
standards scatter by 0.83 cycles within a plate
(`late_ct_standards.csv`).

A well that amplifies holds at least one copy, so a Ct several cycles past
the one-copy Ct can only be noise. The model can absorb it in two ways:

1. **a large Ct SD at one copy**, which the standards can't rule out,
   because their lowest level is about 2 copies per well; or
2. **large bottle effects:** the bottle is pushed far below one expected
   copy. Under the original model, the Ct mean taken at those expected
   copies can then be as late as the data need.

**The replicate wells point to (1).** For 77 of the 95 late wells, another
well of the *same* bottle amplified earlier
(`outputs/joint/real_ctcond/late_ct_replicates.csv`). Within-bottle Ct SD
of detected wells (`late_ct_replicate_sd.csv`):

| Bottles | Counted | Median within-bottle Ct SD (cycles) | Share with SD > 2 |
|---|---|---|---|
| without a well over 2 cycles late | 382 | 0.38 | 0.01 |
| with one | 51 | 1.50 | 0.35 |

A low bottle moves all of its wells together, so it can't explain one late
well among early ones. Fix A was meant to take away option (2): with the
Ct mean at the copies given detection, a low bottle can no longer push the
expected Ct arbitrarily late. It did not make the chains agree.

**What this does not show:** whether the late wells are real single-copy
detections or artefacts; whether the hake length-scale floor is a separate,
second cause (Section 7).

# How other models treat the same parts

We compared our forms with three sources.

- **Shelton et al. (2022):** hake qPCR from the *same* 2019 survey,
  compared with the acoustic-trawl survey.
- **Shelton et al. (2026):** quantitative metabarcoding from replicates.
- **bbqm:** Shannon Kachel's mechanistic metabarcoding model, with its
  repository at `skachel/bbqm`.

We also read the qPCR vignette by A. O. Shelton and colleagues
("qPCR vignette Part 1", 2026-05-08, unpublished; a local copy, not in
the repository). Our qPCR forms come from that vignette.

| Part of the model | Shelton et al. 2022 | qPCR vignette (Shelton) | Shelton et al. 2026 | bbqm | **Ours** |
|---|---|---|---|---|---|
| Data | hake qPCR, 3 wells per sample, 2 bottles per depth-station | hake 12S standards and field samples (2025 survey) | metabarcoding only | metabarcoding only | hake qPCR + metabarcoding (3 species) |
| Standard curve | per plate | per plate; slope bounded by perfect doubling | — | — | per plate, same bound and priors as the vignette |
| Detection | Bernoulli, linear in log concentration, per plate | 1 − e^(−2Kφ): at least one copy in the well, times an efficiency | (metabarcoding) 1 − e^(−λ) | negative-binomial zero | 1 − e^(−κλ), as the vignette |
| Ct mean taken at | the bottle's concentration | the expected copies | — | — | expected copies, or (fix A) copies given detection |
| Ct error | **Student-t, 3 degrees of freedom (fixed), one constant scale** | Normal, SD √(σ0² + e^(2(γ0+γ1 log 2K))), shared across plates | — | — | Normal, the vignette's SD curve; option to cap it at its one-copy value |
| Ct SD informed by | not stated in the main text | standards **and** field samples, fitted together | — | — | standards and field wells together, as the vignette |
| Bottle noise | **lognormal, SD for each sampling depth** | none: each sample's copies are free | not modelled | none: each sample's copies are free | gamma (or lognormal) multiplier per bottle and species, shared by its qPCR and metabarcoding; one CV shared across species by default |
| Replicate noise | absorbed by the t scale | in the Ct SD | Poisson copies per aliquot; noise on the dispersion | negative binomial per aliquot | Poisson copies per aliquot |

Sources:
- the Shelton et al. (2022) column is from its main text (pp. 2–4), whose
  priors and standards model are in an online supplement we have not read;
- the vignette column is from the vignette, pp. 9–24;
- the Shelton et al. (2026) column is from its Appendix A;
- the bbqm column is from `single_marker_qm.stan`;
- our column is from HSGP4eDNA's `stan/include/edna_functions.stan`.

**Similarities.**
- Our qPCR detection model, standard curves, Ct-SD curve and their priors
  are the vignette's, unchanged.
- Our metabarcoding share is Shelton et al. (2026)'s Model B, or bbqm's
  share as an option.
- The idea that qPCR and metabarcoding read the same copies is Shelton et
  al. (2026)'s. They describe it, though they don't fit qPCR.

**Differences that matter here.**
- **Our model is the only one with both a bottle-noise term *and* a Ct SD
  that grows at low copies, informed by the field wells.** That
  combination is where our chains get stuck:
  - the vignette has the Ct-SD curve but no bottle term;
  - Shelton et al. (2022) has bottle noise (lognormal, by depth) but a
    constant Ct scale.
- **Shelton et al. (2022) handles outlying Ct values with heavy tails.**
  Its Ct errors are Student-t with 3 degrees of freedom. A late well is
  then a tail event, rather than evidence for a large SD at low copies or
  for a low bottle. That paper fitted the same 2019 hake qPCR data, and
  reports R-hat < 1.01 and no divergences (p. 4), with a different latent
  model and without metabarcoding.
- **Fix A has no direct precedent for qPCR.** Shelton et al. (2026) and
  bbqm use the copies given presence, λ/(1 − e^(−λ)), in the
  *metabarcoding* share. Applying it to the Ct mean and SD is our own
  extension by analogy.
- Shelton et al. (2026) also dropped random effects that weren't
  identifiable (their Appendix A, Section 3). bbqm's design makes one
  parameter control both the zeros and the spread, so the two can't trade
  off.

# What made the chains agree

Since 2026-12-06 we have run three more kinds of real-data fit. Each used 4
chains of 1000 warm-up + 1000 draws, `adapt_delta` 0.9, max treedepth 12, a
basis budget of 800 and CmdStan 2.38.0.

- **Metabarcoding only** (`_mbonly`, seed 42): the field qPCR wells are
  dropped. The Ct noise is the original normal form.
- **Student-t Ct errors** (`_ctnu`, seeds 42 and 7, HSGP4eDNA v1.17): 3
  degrees of freedom, as Shelton et al. (2022), with the vignette's SD curve
  as the scale. The Ct mean and scale are both taken at the copies given
  detection. The curves are still estimated together with the field wells.
- **Curves fixed from the standards** (`_plates`, seed 42, HSGP4eDNA v1.18,
  `4609d26`): the Student-t form, with three more changes:
  - **Fixed curves.** The per-plate curves, the Ct scale and κ come from a
    fit to the 659 standards alone, with the same Ct form
    (`R/fit_qpcr_standards.r`, saved in
    `data/processed/qpcr_standard_curves_cond_t3.rds`). They enter as data,
    so the field wells can't change them. The Shelton group now fits its
    hake qPCR in the same two steps (personal communication, December 2026).
  - **Lognormal bottle noise** instead of gamma. The gamma has a long tail
    towards very low bottles; the lognormal is symmetric on the log scale.
  - **One bottle-noise spread per species** instead of one shared by all
    three.

"Reported parameters" are the hyperparameters in each fit's
`real_params.csv`. "All sampled" adds every basis weight and bottle effect.
Each column comes from `checks_<mode>.csv` in the fit's folder under
`outputs/joint/`, written by `R/check_real_fit.r`.

| Real-data fit | `_mbonly`, eDNA only | `_ctnu`, eDNA only | `_ctnu_s7`, eDNA only, seed 7 | `_ctnu`, joint, free conversion | **`_plates`, eDNA only** |
|---|---|---|---|---|---|
| Max R-hat, reported parameters | 1.036 | 1.026 | 1.017 | 1.015 | **1.007** |
| Lowest bulk ESS, reported parameters | 105 | 291 | 225 | 372 | **556** |
| Max R-hat, all sampled | 1.036 | 1.026 | 1.028 | 1.015 | 1.012 |
| Parameters with R-hat > 1.01, all sampled | 10 | 54 | 168 | 9 | 3 |
| Divergences | 1 | 0 | 0 | 0 | 0 |
| Min E-BFMI | 0.41 | 0.54 | 0.51 | 0.50 | 0.80 |
| Length-scale floor flags (of 6) | 5 | 4 | 4 | 6 | **3** |
| Run time (hours) | 23 | 40 | 23 | 38 | 70 |
| **Convergence** | fails: R-hat, ESS, divergence | fails: R-hat, ESS | fails: R-hat, ESS | fails: R-hat, ESS | **passes** |

A floor flag means that a length-scale sits at the shortest the basis can
represent. We read it as a limit on the map's resolution, not as a failure to
converge (decided 2026-10-22; ROADMAP_2026-10-21, section 6).

None of the fits hit the maximum treedepth. The run times are from shared
servers (`_plates` on stats2, the others on stats3), so they don't compare
the models' speed.

**What this shows:**

- **Student-t errors removed the split between chains.** Max R-hat fell from
  2.32 (fix A) to 1.026, and two seeds give the same bottle noise (below).
  This fits the explanation in Section 4: a late well becomes a tail event,
  so it no longer forces a choice between bottle noise and Ct noise.
- **With the curves fixed as well, the sampler passes every check on the
  reported parameters.** Three of the 1,539 bottle effects are just over
  R-hat 1.01 (highest 1.012).
- **The metabarcoding-only fit mixed far better than the fits with normal Ct
  errors,** though not well enough to pass. Its worst term is a hake
  length-scale. So the qPCR noise was the main cause of the split, and the
  hake field is a smaller, separate difficulty.

**What this does not show:**

- **Which change helped.** `_plates` changed the curves, the bottle-noise
  distribution and its sharing across species together.
- **That the result holds for other starts.** `_plates` has run with one seed.

## Recovery on simulated data

One **simulated** dataset (seed 1) was drawn with Student-t Ct errors and
fitted twice, eDNA only. Both fits fail the diagnostics, so this is
indicative only: max R-hat 1.032 and min E-BFMI 0.27 for the Student-t fit,
max R-hat 1.018 for the normal fit
(`outputs/joint/ctnu_rec_t3_fitt3_s1/` and `ctnu_rec_t3_fitnorm_s1/`,
`compare_runs.csv`, `compare_recovery.csv`, `compare_field.csv`).

| | Truth | Student-t fit | Normal fit |
|---|---|---|---|
| γ0 | 0.30 | 0.38, covered | 0.81, missed |
| γ1 | −0.30 | −0.38, covered | −0.38, missed |
| σ0 | 0.23 | 0.25, covered | 0.38, missed |
| Hake field R² | | 0.909 | 0.908 |

"Covered" means that the truth lies inside the fit's interval. The wrong Ct
noise distorted the noise terms, but not the hake field.

# What is still open

The `_plates` fit converged, but that doesn't make it a good description of
the data. Its numbers below describe the questions that remain.

## The hake field is at the basis floor

The basis can't represent length-scales shorter than about 40 km on axis 1
and 70 km on axis 2. Hake's posterior medians are 32 and 46 km, with 98% and
100% of the posterior near or below the floor
(`outputs/joint/real_plates/real_floor.csv`). So the hake map is resolved only
to about 40 × 70 km, finer hot spots are smoothed, and hake's length-scales
and field SD describe the basis rather than the species. Humpback on axis 1 is also
flagged, just over the threshold. Every real eDNA fit so far has hake flagged
on both axes.

In the real *visual* fits, doubling the basis moved the length-scales down
with the floor but left density unchanged
(`notes/real_visual_fits_2026-10-22.md`). We have not tested whether hake's
eDNA estimates are as stable.

## Bottle noise is larger than paired bottles suggest

The spread of the bottle noise is given here as the SD of log *g*, which
compares the gamma and the lognormal directly.

| Source (real data) | SD of log *g* | File |
|---|---|---|
| `_ctnu`, seed 42 (shared by species) | 2.22 (95% interval 2.02–2.45) | `real_ctnu/checks_edna.csv` |
| `_ctnu_s7`, seed 7 (shared by species) | 2.22 (2.01–2.48) | `real_ctnu_s7/checks_edna.csv` |
| `_plates`, hake | 1.58 (1.46–1.70) | `real_plates/checks_edna.csv` |
| `_plates`, humpback | 2.67 (2.03–3.45) | `real_plates/checks_edna.csv` |
| `_plates`, PWSD | 2.17 (1.67–2.78) | `real_plates/checks_edna.csv` |
| **Paired hake bottles, outside the model** | **1.04** (0.92–1.21 across six depths) | `outputs/qpcr/bottle_sd_by_depth_cond.csv` |

The last row uses 691 pairs of bottles from the same station and depth, with
the estimation error removed (`R/check_bottle_sd.r`). The range is across
depths, not an interval.

The two are not the same quantity. Paired bottles differ only by what varies
within one station and depth. The model's bottle noise also has to absorb any
difference between stations and depths that the field misses. The floor makes
that likely for hake, so the two may be linked, but **we have not
tested this**.

## The predictive checks show a hake mismatch

Observed values against the fit's 90% predictive intervals (same
`checks_edna.csv` files):

| Check (hake) | `_ctnu`, seed 42 | `_plates` |
|---|---|---|
| Ct of detected wells, inside | 1238 of 1314 | 1218 of 1314 |
| Mean Ct by plate, inside | 21 of 25 | 16 of 25 |
| qPCR detection rate by depth, inside | 1 of 5 (4 above) | 1 of 5 (4 above) |
| qPCR detection rate by plate, inside | 10 of 25 (14 above) | 9 of 25 (15 above) |
| Metabarcoding detection rate by depth, inside | 1 of 5 (4 below) | 1 of 5 (4 below) |
| Metabarcoding read share by depth, inside | 0 of 5 (5 above) | 0 of 5 (5 above) |

- **Single wells are well described:** 93% of the Ct values are inside for
  `_plates`.
- **The qPCR and the metabarcoding pull hake in opposite directions.** More
  qPCR wells detect hake than the model predicts, and fewer metabarcoding
  replicates do. For example, at the surface 77% of the wells detected hake,
  against 70% predicted. Both fits show it, so fixing the curves did not
  cause it.
- **Fixing the curves has a cost:** the mean Ct of more plates falls outside
  the interval.

## The read-share form explains part of it

We checked two possible causes on the `_plates` draws, without refitting
(real data, 35°N; `R/check_hake_mismatch.r`). The copies come from the fit.
The overdispersion and the level of the junk category were re-tuned to the
metabarcoding data for each of 50 draws, once with Model B's expected read
share and once with bbqm's. "Offset" also lets the metabarcoding see a
different number of hake copies than the qPCR does, by one constant factor.

| Read share | Log-likelihood gain over Model B (90% of draws) | Hake detection, depths inside | Hake read share, depths inside |
|---|---|---|---|
| Model B | 0 | 1 of 5 | 0 of 5 |
| bbqm | 290 (263 to 312) | 1 of 5 | 3 of 5 |
| Model B, with offset | 26 (11 to 40) | 0 of 5 | 0 of 5 |
| bbqm, with offset | 346 (315 to 373) | 3 of 5 | 3 of 5 |

(`outputs/joint/real_plates/hake_mismatch_fits.csv` and
`hake_mismatch_ppc.csv`.)

- **bbqm's form describes the metabarcoding reads much better,** with the
  same number of parameters. Most of the gain is in the junk category (215);
  hake's part is 64. The copies came from a fit that assumed Model B, which
  should favour Model B. With hake's copies taken from each bottle's own qPCR
  wells instead, bbqm is still ahead, by 155.
- **It partly corrects hake's read shares, but not its detections.** The share
  is still under-predicted at the surface and at 50 m, and with bbqm's form
  alone, too few metabarcoding replicates still detect hake at 4 of 5 depths.
- **Under bbqm's form, the offset is about 0.6:** the metabarcoding behaves
  as if it saw 0.63 times (0.58 to 0.69) the hake copies that the fit implies.
- **The detection gap does not depend on the field or the read share.** In
  bottles where the qPCR wells alone put 3 to 10 hake copies in the
  metabarcoding aliquot, 98% of the replicates should hold hake and 82%
  detected it (244 replicates, 91 bottles; `hake_mismatch_presence.csv`).

This compares forms with the copies held fixed. It is a reason to refit, not
a result about hake. Why metabarcoding misses some hake is still open.

## The bbqm refits did not converge

Three fits used bbqm's read share with `_plates`' other settings (real data,
35°N; 4 chains × 1000 warm-up + 1000 sampling iterations, `adapt_delta` 0.9,
CmdStan 2.38.0, HSGP4eDNA `4609d26`): eDNA only with seeds 42 and 7, and the
joint fit with seed 42. **None converged**, so none is a result.

| | `_plates` (Model B) | bbqm, seed 42 | bbqm, seed 7 | bbqm, joint |
|---|---|---|---|---|
| Max R-hat, all sampled parameters | 1.012 | 1.335 | 1.124 | 1.439 |
| Lowest bulk ESS | 484 | 9.6 | 20.7 | 8.0 |
| Divergences | 0 | 0 | 0 | 0 |

(`checks_edna.csv` in `outputs/joint/real_plates`, `real_plates_bbqm` and
`real_plates_bbqm_s7`; `checks_joint_conv.csv` in
`outputs/joint/real_plates_bbqm_joint`.)

- **The fitted overdispersion curve is the problem.** Its three terms
  (`beta0_phi`, `gamma0_phi`, `gamma1_phi`) have the highest R-hat and the
  lowest ESS. Some chains settle in one region of the curve and others spend
  long stretches in a second, broader one. Under Model B the same terms mixed
  easily. The bottle noise and the junk level also mix worse (R-hat up to
  1.10); whether that follows from the curve is not known.
- **What changed in the predictive checks** (failing fits, so only a
  pointer): hake's read share is inside at 4 of 5 depths in all three fits,
  against 0 under Model B; hake's qPCR detection is under-predicted at all
  5 depths, against 4; the metabarcoding detection is unchanged.
- **The summaries missed it.** Their R-hat over the hyperparameters (1.06,
  1.05 and 1.04 in `real_runs.csv`) left out the overdispersion terms. It
  now includes them.

**Decided (2026-12-19):** replace the fitted curve with bbqm's
negative-binomial mechanistic overdispersion. φ then follows from the copies
in the aliquot, and its only parameter is alpha_cv = 1/√κ, the extra
coefficient of variation of the aliquot copies over Poisson. As in bbqm,
there is no offset on φ. HSGP4eDNA's recovery test of this set-up (simulated
data, seeds 202 and 203) recovered the species fields and intercepts, but not
alpha_cv or the junk's copies and weight separately. **The junk is a nuisance
category** (decided 2026-12-21): the fit is judged on hake, humpback and PWSD,
and alpha_cv, κ and the junk terms are not reported as estimates. They still
count in the convergence checks.

## The negative-binomial fit did not converge either

`jreal_edna_plates_nb` (real data, 35°N; eDNA only, seed 42, 4 chains × 1000
warm-up + 1000 sampling iterations, `adapt_delta` 0.9, CmdStan 2.38.0,
HSGP4eDNA `50b0b95`; 11.7 h on stats3). Numbers from
`outputs/joint/real_plates_nb/checks_edna.csv`.

- **Not converged:** max R-hat 1.181 over all sampled parameters (57 of 4,441
  above 1.01), lowest bulk ESS 15.4. No divergences, no tree-depth hits,
  E-BFMI at least 0.77.
- **The overdispersion now mixes.** alpha_cv and the junk weight have bulk
  ESS 4,310 and 5,085; the chain split of the bbqm fits is gone.
- **What fails instead:**

  | Terms | Max R-hat | Lowest bulk ESS | Above 1.01 |
  |---|---|---|---|
  | Junk noise per bottle (`g_junk_raw`, 513) | 1.181 | 15.4 | 42 |
  | Junk noise spread (`cv_junk`) | 1.073 | 56.9 | 1 |
  | Junk level (`mu_sp[4]`) | 1.056 | 84.0 | 1 |
  | Hake's bottle effects (`g_raw`, 513) | 1.117 | 22.7 | 13 |

  Humpback's and PWSD's bottle effects, and every species-level term (the
  intercepts, field SDs, length-scales and depth terms), pass. Only 3 of the
  13 slow hake bottles also have a slow junk effect, so the two do not simply
  trade off bottle by bottle. Hake's bottle effects feed hake's map, so the
  failure matters even though the junk does not.
- **Floor flags:** hake on both axes and humpback on axis 1.
- **Predictive checks** (a failing fit, so only a pointer): the read share is
  inside at every depth for all three species (hake 5 of 5, humpback 4 of 4,
  PWSD 5 of 5); hake's metabarcoding detection is inside at 1 of 5 depths;
  hake's qPCR detection at 0 of 5; Ct by plate at 20 of 25.

**Next (2026-12-22):** the same fit with the junk noise centred gamma
(`JUNK_NOISE_DIST=1`, HSGP4eDNA's default) instead of non-centred lognormal,
`jreal_edna_plates_nbc`. The junk is a nuisance, so changing its noise
distribution is a computational choice.

# Next steps

1. **The centred-junk fit** (`jreal_edna_plates_nbc`). If it does not mix,
   look at which hake bottles are slow and why.
2. **Repeat the converged fit with a second seed.**
3. **Then the joint fit with the same settings**
   (`jreal_joint_conv_plates_nb[c]`). The last joint fits were flagged at the
   floor for all three species on both axes.
4. **Add the qPCR-only bottles**, whose pairs inform the bottle noise
   directly (ROADMAP_2026-10-21, section 5 item 8).
5. **A larger basis** (`M_MAX`) as a sensitivity check: does hake's bottle
   noise fall towards the paired-bottle value, and does the detection
   mismatch change?

**Open questions**

- Why do qPCR and metabarcoding disagree about how often hake is detected?
- Should hake's bottle noise vary by sampling depth, as in Shelton et al.
  (2022)? The paired bottles show no clear trend with depth.
- Are the late detections real single copies or artefacts
  (`notes/late_ct_detections.md`)?

# References

- **Shelton et al. (2022).** Shelton AO, Ramón-Laca A, Wells A, Clemons J,
  Chu D, Feist BE, Kelly RP, Parker-Stetter SL, Thomas R, Nichols KM, Park
  L. Environmental DNA provides quantitative estimates of Pacific hake
  abundance and distribution in the open ocean. *Proceedings of the Royal
  Society B* 289: 20212613.
  [doi:10.1098/rspb.2021.2613](https://doi.org/10.1098/rspb.2021.2613)
- **Shelton et al. (2026).** Shelton AO, Kachel SM, Shaffer MR,
  Brandão-Dias PFP, Jacobson EK, Thomas L, Kelly RP. Estimating absolute
  DNA abundance from replicated metabarcoding. *Methods in Ecology and
  Evolution*.
  [doi:10.1111/2041-210x.70427](https://doi.org/10.1111/2041-210x.70427)
- **bbqm.** Kachel S. A mechanistic quantitative-metabarcoding model in
  Stan. [github.com/skachel/bbqm](https://github.com/skachel/bbqm)
  (`single_marker_qm.stan`).
- **qPCR vignette.** Shelton AO and colleagues. *qPCR vignette Part 1:
  Statistics and the standard curve.* Unpublished, 2026-05-08.
- **This repository:** `notes/late_ct_detections.md` (the late-detection
  analysis); HSGP4eDNA's `stan/include/edna_functions.stan` (our eDNA
  likelihood).
