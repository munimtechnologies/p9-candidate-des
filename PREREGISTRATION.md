# Pre-registration: is the IRAS-AKARI Planet Nine candidate in DECam data?

Project: p9-candidate-des v0.1.0 · MV2, Munim, Inc. · Apache-2.0 (code), CC BY 4.0 (text and results)
Fixed on 2026-11-21, before any NSC detection near the candidate was downloaded or linked.
The work was carried out with AI agents working in MV2's name. No human expert has checked it yet.

## The question

Phan et al. (2025, PASA; arXiv:2504.17288) searched the IRAS (1983) and AKARI (2006) far-infrared
all-sky surveys for a slow mover and kept one "good" Planet Nine candidate: IRAS F02211-4844
(RA 35.74075, Dec -48.5125; scans co-added from 1983-06-26 to 1983-09-01) paired with
AKARI-MUSL J0220440-491247 (RA 35.18379, Dec -49.2135; detected in two scans on 2006-12-26),
47.46 arcmin apart. They asked for DECam follow-up to confirm or reject it. As of 2026-11-21 we found
no published follow-up (see notes/scoop-check-2026-11-21.md).

That field lies inside the Dark Energy Survey footprint. DECam imaged it many times from 2013 to 2019,
reaching r of about 23.5 to 24 in single 90 s exposures. A Neptune-sized or larger body bright enough
to emit 0.27 Jy at 90 um from 300-1200 au would have r of roughly 18.5 to 22 for a Neptune-like albedo.
So the archive can already answer the follow-up question for any body that is not extremely dark.

**Primary question.** Do the 2013-2019 public DECam single-epoch detections contain a body at
300-1200 au, on a bound orbit, that passed within 60 arcsec of the AKARI position on 2006-12-26?

## Data (fixed)

- NOIRLab Source Catalog DR2 (Nidever et al. 2021) via the Astro Data Lab TAP service:
  `nsc_dr2.chip` (instrument c4d, MJD 56400-58900) and `nsc_dr2.meas` joined to `nsc_dr2.object`.
  We keep only detections whose NSC object spans less than 0.5 day (`deltamjd < 0.5`), i.e.
  sources that were not seen at that spot on any other night. A moving body's detections are all of
  this kind. The search covers 1.4 deg around the AKARI position.
- Earth positions: astropy's built-in barycentric ephemeris. If astropy fails, the low-precision
  solar formula is used and the results say so.

## Method (fixed; code in p9/)

1. **Kinematics (exact, no data).** For d = 100-2000 au, three IRAS epochs across the co-add window
   and radial velocity -0.2, 0 and +0.2 au/yr, we solve for the two-body orbit through both sight
   lines, with parallax included, and record whether it is bound. This gives the distances at which
   the pair can be one bound body. We also compare the rate implied by the paper's Eq. 1 with
   circular and escape rates. The June 2006 AKARI date is run as a secondary scenario.
2. **Search.** Trial distances d run from 300 to 1200 au, uniform in 1/d with steps of at most
   4.85e-6 /au (about 1 arcsec of parallax error). For each d:
   - Each detection is mapped to its parallax-free direction and to the angular rate w it would need
     if it left the AKARI position at t_A.
   - Within each season, w is hashed in 4-arcsec cells, scaled to the season's mid-time.
   - Each 3x3 neighbourhood with at least 3 detections on at least 2 nights gets a robust line fit:
     1-arcsec inliers, rms at most 0.5 arcsec, in-season rate consistent with w.
   - Tracklets from different seasons whose w agree are paired.
   - Each pair is screened with a straight-line check (rms at most 3 arcsec), then fitted with a full
     two-body orbit with 6 parameters, gravity included and a weak radial-velocity prior.
   - Every detection within 1 arcsec of the orbit's prediction is attributed and the orbit refitted,
     up to 3 rounds.
3. **A link is accepted** if it has at least 8 detections on at least 5 nights in at least 2
   seasons, rms at most 0.5 arcsec, maximum residual at most 1.2 arcsec, fitted distance 300-2000 au,
   and speed at most 1.1 times the escape speed.
4. **Null control.** The same search runs on the same detections with exposure times (and Earth
   positions) shuffled among exposures (seed 20261121).
5. **Injection-recovery.**
   - 300 "general" bodies on bound orbits through the AKARI position (offset up to 40 arcsec;
     d 300-1200 au; tangential speed up to 0.95 v_esc; radial speed up to 0.3 v_esc).
   - 200 "corridor" bodies on bound orbits through both the AKARI and the IRAS positions (each
     offset up to 40 arcsec; IRAS epoch uniform over the co-add window; v_r within 0.2 au/yr).
   - Magnitudes are uniform in r 19.5-25.0, with solar colours.
   - Bodies land only on real chip outlines. Detection probability is logistic around each chip's
     depth95 (width 0.2 mag). Astrometric noise is 0.02 + 0.14 * 10^(0.4 (m - depth95)) arcsec per axis.
   - The real detections within 2 arcmin of each track are kept as background.
   - A body counts as recovered if an accepted link holds at least 3 of its detections and they
     make up at least half the link.
   - A secondary set of 100 general bodies uses methane-giant colours (i +0.5, z +1.5, Y +2.5).

## Gates and verdict (fixed)

- **G1 data:** at least 1,000 detections, and at least half of the general injections are "covered"
  (on chips on at least 2 nights in each of at least 2 seasons).
- **G2 sensitivity:** recovery of at least 0.8 for covered general injections with 20.0 <= r < 22.0
  (at least 20 of them).
- **G3 null:** at most 1 accepted link in the time-shuffled data.

Verdict, in this order:
- `INCONCLUSIVE_NO_DATA` if G1 fails.
- `CANDIDATE_TRACK_FOUND` if the real data give at least one accepted link. Then no claim is made.
  The link goes to human vetting and a second independent check, covering known objects, image
  cut-outs and artefacts. It is reported with its predicted separation from the AKARI and IRAS
  positions.
- `INCONCLUSIVE_FALSE_ALARMS` if G3 fails.
- `INCONCLUSIVE_LOW_SENSITIVITY` if G2 fails.
- `NOT_FOUND` otherwise. We then report:
  - m50 and m90, where m90 is the faintest 0.5-mag bin edge up to which every brighter bin is
    recovered at least 90% of the time. These are given for the general family (all and covered)
    and the corridor family.
  - The geometric albedo the candidate would need in order to stay below r = m50 (corridor m50, or
    general m50 if the corridor is empty). This uses the paper's thermal model: emissivity 0.7,
    T = 28-53 K, AKARI 90 um flux 0.27 Jy (IRAS 100 um 0.52 Jy as an alternative), and d = 300-1200 au.

## What a NOT_FOUND does and does not mean

It means that no body as bright as the limit moved through the DECam data on any bound track from the
AKARI position. It does not test bodies darker than the albedo limit, bodies outside 300-1200 au, or the
IRAS source paired with a different AKARI source. Gaps between chips and missing seasons are counted
in the injections, not assumed away.

## Follow-ups (not part of this test)

DELVE and DECaLS data from 2019 onwards, unWISE and NEOWISE, and the two AKARI-only candidates of
Chen et al. (2025; arXiv:2506.12854) if their positions fall in DECam coverage.
