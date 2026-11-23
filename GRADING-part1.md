# Grading, part 1: the IRAS-AKARI Planet Nine candidate (Phan et al. 2025)

MV2, Munim, Inc. · graded 2026-11-23 · text and results CC BY 4.0
The work was carried out with AI agents working in MV2's name. No human expert has checked it yet.

## Run
- Job `p9-candidate-des-v2` (v0.1.1, `job_v2.py`). Its only change is the sturdier download layer described in
  `DEVIATION-2026-11-23.md`; every rule in `PREREGISTRATION.md` is unchanged.
- Ran 2026-11-23 04:18-06:34 UTC in a sealed container (python:3.12, 1 CPU, peak memory 0.3 GB).
  `test_p9` and `test_p9_v2` passed first.
- Output files: `results/part1-v0.1.1/` (copied unchanged from the job's output folder).

## Gates (frozen in PREREGISTRATION.md)
| Gate | Rule | Value | Pass |
|---|---|---|---|
| G1 data | >= 1,000 detections; >= half of general injections covered | 118,908 single-night detections; covered fraction 1.00 | yes |
| G2 sensitivity | recovery >= 0.8 for covered general injections, 20.0 <= r < 22.0 (n >= 20) | 131 of 131 (1.00) | yes |
| G3 null | <= 1 accepted link in time-shuffled data | 0 | yes |

The real data gave **0 accepted links** (42 single-season tracklets, 0 cross-season pairs).

## Verdict: `NOT_FOUND`

Limits, as defined in the pre-registration (0.5-mag bin edges):

| Family | m50 (r) | m90 (r) |
|---|---|---|
| general, all | 23.5 | 23.0 |
| general, covered | 23.5 | 23.0 |
| corridor (through both the IRAS and AKARI positions) | 23.5 | 23.5 |
| methane-giant colours (secondary) | 23.5 | - |

Every corridor injection brighter than r = 23.5 was recovered: 146 of 146 (`recovery_curve.csv`).

## What the candidate would have to be to hide
The albedo conversion uses the paper's own thermal model (emissivity 0.7, T = 28-53 K, AKARI 90 um 0.27 Jy or
IRAS 100 um 0.52 Jy) and r_lim = 23.5 (`albedo_limits.csv`).

- At the paper's distances, 500-700 au, the body would need a geometric albedo below **0.075** in the most
  favourable case (AKARI flux, T = 53 K, 700 au), and below 0.005-0.04 for the colder or closer cases.
- Over the whole searched grid (300-1200 au) the largest albedo that could hide it is 0.22 (53 K, 1200 au).
  But the kinematics (`kinematics.csv`) show that the 47.5-arcmin pair can be one bound body only out to about
  700 au (December 2006 AKARI date) or 600 au (June date), so the far end of the grid is not allowed by the
  pair itself.
- For a Neptune-like albedo of 0.4 the model gives r = 18.0-21.0 at 500 au and r = 18.7-21.7 at 700 au,
  1.8 to 5.5 magnitudes brighter than the limit.
- A colder body needs a larger diameter to give the same far-infrared flux, so it would be brighter in
  reflected light. The hottest assumed temperature is therefore the most favourable case for hiding.

## What this does and does not mean
No body on a bound track through the AKARI position, at 300-1200 au, as bright as r of about 23.5,
crossed the 2013-2018 DECam data. If the IRAS and AKARI sources are one planet with the properties the paper
assumes, that planet would have to be darker than about 7.5% geometric albedo, far darker than Neptune or
Uranus. The simplest reading is that the pair is not one planet.

It does not test:
- bodies darker than the albedo limit
- distances outside 300-1200 au
- the IRAS source paired with a different AKARI source
- the effect of the NOIRLab Source Catalog's object clustering on a mover that lands on a static source on one
  night (injections are added at the detection level; this costs at most a few detections per track)

## Credit
The candidate, its fluxes and the thermal assumptions come from Phan, Goto, Yamamura, Nakagawa, Chen, Wu,
Hashimoto, Ho and Kim (2025, PASA 42, e064; arXiv:2504.17288). The temperature range is from Cowan, Holder
and Kaib (2016). The DES Planet Nine limits of Belyakov, Bernardinelli and Brown (2022; arXiv:2203.07642) set
the context. The data are from the NOIRLab Source Catalog DR2 (Nidever et al. 2021), the Dark Energy Survey
and other public DECam programmes, through the Astro Data Lab.

Part 2 (the AKARI-only candidates of Chen et al. 2025) is still waiting for compute and will be graded
separately.
