---
title: "Why the real eDNA fits don't converge, and what we have tried"
subtitle: "An explainer for the eDNAVisualJointModel repository (draft for review)"
date: "2026-12-06"
toc: true
number-sections: true
---

> **Status.** Every number here comes from an output file named next to it.
> All results are on **real data**: the 2019 hake qPCR and the MarVer1
> metabarcoding of the MURI bottles, restricted to the 35°N study domain.
> **None of the real eDNA-only or joint fits has converged**, so their
> parameter values are not results. They are quoted only to show *how* the
> fits fail. One run is still pending: a metabarcoding-only fit (Section 6).

# The problem in one paragraph

The joint model has one latent density field per species, and two
observation models share it: the eDNA one and the visual line-transect one.
Fitted to the **visual data alone**, the real-data model converges: no
divergences, max R-hat 1.004 over the hyperparameters
(`outputs/joint/real/real_runs.csv`). Fitted to the **eDNA data alone**
(visual likelihood off), it does not, in any of the three versions we have
run (Section 3). The failure is in **hake**, the only species with qPCR. In
the latest fit, humpback's and PWSD's field terms mix well, while hake's
**between-bottle noise** and its **qPCR Ct noise at low copies** do not mix
at all. The chains each settle on a different split of the same scatter
between those two terms and stay there.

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

# What we have tried

All real fits use `R/fit_joint_real.r`: 4 chains, 1000 warm-up + 1000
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
second cause; and where each fix-A chain settles (Section 6).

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

# What is running, and the options

**Pending (2026-12-06):**

- **Metabarcoding-only eDNA fit** (stats3 job `jreal_edna_mbonly`, into
  `outputs/joint/real_mbonly`). This is the eDNA-only model with the field
  qPCR wells dropped. The standards stay in, but they no longer touch the
  field. If hake then converges, the qPCR noise model is the cause. If it
  doesn't, the hake field itself (length-scale at the floor, depth smooth)
  is part of the problem.

**Options for the Ct noise**, all within published forms. Each is an
opt-in switch in HSGP4eDNA, exact when off.

1. **Student-t Ct errors, 3 degrees of freedom** (Shelton et al. 2022),
   keeping the vignette's SD curve as the scale. Late wells become tail
   events. It adds no parameters. *Built:* HSGP4eDNA v1.17 (`ct_nu`, the
   degrees of freedom, as data; 0 is the normal), in the joint model as
   `ct_nu = 3` (`CT_NU=3`). Exact when off, and equal to HSGP4eDNA's own
   model when on (`tests/joint_exactness.R`). Not yet tested for recovery on
   simulated data. With t errors the SD curve becomes a scale: the SD of a
   t with 3 degrees of freedom is √3 times its scale.
   - **Pending:** the real-data fits with it, stats3 jobs
     `jreal_edna_ctnu` and `jreal_joint_conv_ctnu` (the conditional Ct SD
     and Ct mean also on), into `outputs/joint/real_ctnu`.
2. **The Ct-SD curve from the standards only.** γ0, γ1 and σ0 would be
   estimated without the field wells, so the field can't stretch the SD at
   one copy. This departs from the vignette, which fits both together.
3. **Shelton et al. (2022)'s full Ct form:** a constant Ct scale with
   Student-t errors.

**Open questions**
- Is option 1 acceptable as "no more complex than the published forms"?
  It is published, but for a different combination of terms.
- Should hake's bottle noise vary by sampling depth, as in Shelton et al.
  (2022)?
- How did the lab call late detections? We decided on 2026-12-02 not to
  ask for now (`notes/late_ct_detections.md`).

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
