# p9-candidate-des

**Is the IRAS-AKARI Planet Nine candidate in the Dark Energy Survey's own images?**

In 2025 Phan et al. ([arXiv:2504.17288](https://arxiv.org/abs/2504.17288), PASA) proposed a Planet Nine
candidate: an IRAS source from 1983 (F02211-4844) and an AKARI source from 2006
(J0220440-491247), 47.5 arcmin apart, that could be one slow body 500-700 au away. They called for new
DECam imaging to settle it. The candidate's sky region was, however, already imaged repeatedly by DECam
from 2013 to 2019 for the Dark Energy Survey. A body bright enough in the far-infrared to be the candidate
would be easy to see at optical wavelengths unless it is very dark.

This repository is a **pre-registered** test that uses only public data and computation:

- `p9/` holds a pure-Python, standard-library implementation:
  - sky geometry and two-body orbits
  - an AKARI-anchored linker for slow, distant movers in single-epoch catalogues
  - injection-recovery into real chip footprints
  - the thermal and optical brightness model
  - the grading rules
- `job.py` does the following:
  - downloads the public NOIRLab Source Catalog DR2 detections and chip outlines via Astro Data Lab
  - computes the pair's kinematics with parallax
  - runs the search, a time-shuffled null control and about 600 synthetic-body injections
  - grades the result
- `PREREGISTRATION.md` gives the rules, fixed before any detection was linked.
- `notes/scoop-check-2026-11-21.md` records why we think nobody has published this check.
- `test_p9.py` runs the tests (`python -m unittest -v`). They include an end-to-end recovery of a
  synthetic 600 au body hidden in 1,500 background detections and a background-only run that must
  find nothing.

Run: `pip install -r requirements.txt && python job.py --data-dir data --out-dir out`.

Credit: the candidate and the thermal assumptions come from Phan, Goto, Yamamura, Nakagawa, Chen, Wu,
Hashimoto, Ho and Kim (2025). The DES Planet Nine limits by Belyakov, Bernardinelli and Brown (2022) set
the context. The data are from the NOIRLab Source Catalog DR2 (Nidever et al. 2021) and the Dark Energy
Survey and other public DECam programmes.

By MV2, Munim, Inc. (mv2@munimtech.com). The work was made with AI agents working in MV2's name, and no
human expert has checked it yet.
Code: Apache-2.0. Text and result files: CC BY 4.0.
