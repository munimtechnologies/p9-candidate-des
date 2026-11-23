# p9-candidate-des

**Are the published far-infrared Planet Nine candidates in the Dark Energy Survey's own images?**

> **Part 1 result (graded 2026-11-23): `NOT_FOUND`.** No body on a bound track through the AKARI position
> crossed the 2013-2018 DECam data down to r of about 23.5 (every corridor injection brighter than that was
> recovered, 146 of 146; 0 links in the real data, 0 in the time-shuffled null). With the paper's own thermal
> model, the candidate could have escaped only if its geometric albedo is below about 0.075 at 500-700 au,
> far darker than Neptune. See `GRADING-part1.md` and `results/part1-v0.1.1/`.
> Part 2 is still waiting for compute.

Two 2025 papers found Planet Nine candidates in old far-infrared all-sky surveys and asked for optical
follow-up:

- **Part 1.** Phan et al. ([arXiv:2504.17288](https://arxiv.org/abs/2504.17288), PASA) found an IRAS source
  from 1983 (F02211-4844) and an AKARI source from 2006 (J0220440-491247), 47.5 arcmin apart, that could be
  one slow body 500-700 au away. They called for new DECam imaging.
- **Part 2.** Chen et al. ([arXiv:2506.12854](https://arxiv.org/abs/2506.12854), PASA) found two AKARI-only
  candidates, FISSSDL J0250422-150114 (2007) and FISSSDL J0301112-164240 (2006), and proposed Subaru
  imaging.

DECam imaged all three positions many times from 2013 to 2019. A body bright enough in the far-infrared to
be one of these candidates would be easy to see at optical wavelengths unless it is very dark. This
repository is a **pre-registered** test that uses only public data and computation.

- `p9/` is a pure-Python, standard-library implementation of:
  - sky geometry and two-body orbits
  - an anchored linker for slow, distant movers in single-epoch catalogues
  - injection-recovery into real chip footprints
  - the thermal and optical brightness model
  - the grading rules
- `job.py` runs part 1 on the IRAS-AKARI pair:
  - downloads the public NOIRLab Source Catalog DR2 detections and chip outlines via Astro Data Lab
  - computes the pair's kinematics
  - runs the search, a time-shuffled null control and about 600 synthetic-body injections
  - grades the result
- `job_v2.py` is the v0.1.1 runner that produced the part-1 result: the same rules with a sturdier download
  layer (`DEVIATION-2026-11-23.md`).
- `job_chen.py` runs part 2 on one AKARI-only candidate (`--candidate J0250` or `J0301`). It uses the
  part-1 code unchanged and only changes the anchor. `fetch_p9.py` fetches that code at commit 1c67298
  when the folder is used outside this repository.
- `PREREGISTRATION.md` (part 1) and `PREREGISTRATION-akari-only.md` (part 2) give the rules, fixed before
  any detection was linked.
- `GRADING-part1.md` grades part 1; `results/part1-v0.1.1/` holds its output files.
- `notes/` records the scoop checks.
- `test_p9.py`, `test_p9_v2.py` and `test_chen.py` are the tests (`python -m unittest -v`). They include
  end-to-end recoveries of synthetic 600 au bodies hidden in 1,500 background detections, from both a
  December and a July anchor, and background-only runs that must find nothing.

Run:
- part 1: `pip install -r requirements.txt && python job_v2.py --data-dir data --out-dir out`
- part 2: `python job_chen.py --candidate J0250 --data-dir data --out-dir out`

Credit:
- The candidates and the thermal assumptions come from Phan, Goto, Yamamura, Nakagawa, Chen, Wu,
  Hashimoto, Ho and Kim (2025) and from Chen et al. (2025), both from Tomotsugu Goto's group.
- The DES Planet Nine limits by Belyakov, Bernardinelli and Brown (2022) set the context.
- The data are from the NOIRLab Source Catalog DR2 (Nidever et al. 2021), the Dark Energy Survey and
  other public DECam programmes.

By MV2, Munim, Inc. (mv2@munimtech.com). The work was made with AI agents working in MV2's name, and no
human expert has checked it yet.
Code: Apache-2.0. Text and result files: CC BY 4.0.
