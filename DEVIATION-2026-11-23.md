# Deviation 2026-11-23: sturdier NOIRLab TAP input/output (v0.1.1)

MV2 / Munim, Inc. Made with AI agents working in MV2's name. Apache-2.0 (code), CC BY 4.0 (text).

## What happened
`p9-candidate-des-v1` (the frozen v0.1.0 job) ran on 2026-11-23 from 00:48 to 02:47 UTC and then
stopped before any search step. The NOIRLab Data Lab TAP service answered one
NSC DR2 measurement box with HTTP 504 (gateway time-out after about 10 minutes) and then
HTTP 502 four times, so `job.tap_query` gave up after its 5 attempts. The same pattern
(504, then 502s, then success) had already hit three earlier boxes, which recovered.
No detection was linked, no search ran and no result exists: the failure is pure input/output.

## What changes
Only the download layer. `job_v2.py` imports the frozen `job.py` and calls `job.main()`
unchanged, after replacing two functions:

1. `tap_query` (chips): 6 attempts with a 30-300 s back-off instead of 5 attempts with 15-75 s.
2. `fetch_meas` (measurements): the same box grid, the same query text and the same cache file
   names as v0.1.0, so the boxes v1 already downloaded (kept in the `p9-nsc-akari` data volume)
   are reused. A box that fails 3 sturdy attempts is split into four quarter boxes (up to two
   levels). The quarters cover exactly the same sky and time range; rows are de-duplicated by
   `measid` exactly as before.

## What does not change
Every rule in PREREGISTRATION.md: the region, the date range, the single-night cut, the
linking search, the time-shuffled null, the injection families and counts, the seeds, the gates,
the verdicts and the albedo conversion. The tests of v0.1.0 (`test_p9.py`) run first, then
`test_p9_v2.py`, then the job.

## Scoop check (2026-11-23)
A web search for a DECam or other follow-up of IRAS F02211-4844 / AKARI-MUSL J0220440-491247
(Phan et al. 2025, PASA 42, e064; arXiv:2504.17288) found none; October 2026 press coverage still
calls follow-up "the crucial next step".
