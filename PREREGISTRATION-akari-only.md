# Pre-registration, part 2: are the two AKARI-only Planet Nine candidates in DECam data?

Project: p9-candidate-des v0.2.0 · MV2, Munim, Inc. · Apache-2.0 (code), CC BY 4.0 (text and results)
Fixed on 2026-11-21, before any NSC detection near either candidate was downloaded for linking. Before
fixing these rules we made two count-only Astro Data Lab queries. They counted DECam exposures in a 6 x 4.2 deg box
around both candidates: 432 exposures (g 77, r 79, i 81, z 110, Y 67, VR 18) on 116 nights,
2013-08 to 2018-11. They also counted single-night detections in a 0.01 deg^2 box at the J0250 position (400).
No positions, magnitudes or tracks were looked at.
The work was carried out with AI agents working in MV2's name. No human expert has checked it yet.

## The question

Chen et al. (2025, PASA; arXiv:2506.12854) searched AKARI's far-infrared single-scan detections for slow
movers and kept two Planet Nine candidates. Each was seen twice within 24 hours and was absent six months later:

| Candidate | RA (deg) | Dec (deg) | 90 um per-scan flux (Jy) | Date |
|---|---|---|---|---|
| FISSSDL J0250422-150114 | 42.676 | -15.021 | 0.61, 1.62 | 2007-07-28 |
| FISSSDL J0301112-164240 | 45.297 | -16.711 | 1.27, 0.51 | 2006-07-30 |

They wrote that follow-up observations are needed and proposed Subaru/HSC. As of 2026-11-21 we found no
published follow-up (notes/scoop-check-akari-only-2026-11-21.md). Both positions lie in a field that DECam
imaged on more than 100 nights between 2013 and 2018. Through the paper's own thermal model, a body with
these fluxes is larger than the part-1 candidate (0.27 Jy), so it is brighter in reflected light.

**Primary question (per candidate).** Do the 2013-2019 public DECam single-epoch detections contain a body
at 300-1200 au, on a bound orbit, that passed within 60 arcsec of the candidate's AKARI position on its
AKARI date?

## What is reused unchanged

Everything in part 1's PREREGISTRATION.md, sections "Data", "Method" steps 2-5 and "Gates and verdict", is
reused exactly, through the published v0.1.0 code at commit 1c67298 (`p9/`, `job.py`):

- NSC DR2 chips and `deltamjd < 0.5` detections within 1.4 deg of the anchor
- the anchored linker over d = 300-1200 au
- the link acceptance rules (>= 8 detections, >= 5 nights, >= 2 seasons, rms <= 0.5")
- the time-shuffled null
- general-family injection-recovery in the real chips and real background
- gates G1, G2 and G3, and the verdict order

`job_chen.py` only sets the anchor (position, and the date at 12h UT) and writes the outputs.

## What differs (fixed)

1. **Anchor.** The AKARI position and date of each candidate (table above). The date is taken at 12h UT,
   because the scan time is not published. Half a day of Earth motion shifts the parallax-free anchor by at
   most ~6 arcsec at 300 au, inside the 60 arcsec anchor tolerance.
2. **No IRAS corridor.** There is no second epoch, so the corridor injection family and the IRAS
   kinematics of part 1 are not run. Injections: 300 general bodies (solar colours) plus 100 general bodies
   with methane colours (secondary). Seeds: 20261121 + 100 (J0250) or + 200 (J0301); null +0,
   general +1, methane +3.
3. **Albedo limit.** The primary limit is `general_m50`, which counts uncovered injections as missed. If it
   is undefined (recovery below 0.5 already in the brightest bin), the albedo is reported as undefined, not
   replaced. As a secondary number, conditional on the track being on DECam chips, we also report the albedo for
   `general_covered_m50`. The thermal model is the one used in part 1: emissivity 0.7, T = 28-53 K,
   d = 300-1200 au, 90 um. Flux cases are the smaller per-scan flux (primary, conservative) and the mean
   per-scan flux.
4. **Reach table.** For d = 300-1200 au we report how far a body can be from the anchor by 2019 at
   circular and at escape speed, with a full 1 au parallax. This shows which orbits the 1.4 deg region
   contains.

Each candidate is its own job with its own verdict: `NOT_FOUND`, `CANDIDATE_TRACK_FOUND`,
`INCONCLUSIVE_FALSE_ALARMS`, `INCONCLUSIVE_LOW_SENSITIVITY` or `INCONCLUSIVE_NO_DATA`, as in part 1.
For `CANDIDATE_TRACK_FOUND` no claim is made. The link first goes to vetting: known objects, image
cut-outs and artefacts, plus a second independent check.

## Context we credit

- The Dark Energy Survey Y6 search for distant solar-system objects (Bernardinelli et al. 2022) is reported
  to be more than 99% complete for 29-2500 au to about g = 24.7. Belyakov, Bernardinelli and Brown (2022,
  AJ 163, 216) turned it into Planet Nine limits.
- Those limits are statistical over a synthetic Planet Nine population. They were never applied to these
  particular candidates, which were proposed three years later. This test asks the candidate-specific
  question directly, with an independent pipeline on the NOIRLab Source Catalog. A NOT_FOUND here is
  expected if the DES survey limits hold. A link would be a contradiction worth checking either way.

## What a NOT_FOUND does and does not mean

It means that no body as bright as the limit moved through the DECam data on any bound track from the
candidate's AKARI position. It does not test:

- bodies darker than the albedo limit
- bodies outside 300-1200 au
- the possibility that the AKARI detections were not of a solar-system body at all (Chen et al. note that
  single-scan detections include artefacts)

Chip gaps and missing seasons are counted in the injections, not assumed away.
