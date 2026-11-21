"""Tests for part 2 of p9-candidate-des (AKARI-only candidates of Chen et al. 2025).

MV2 / Munim, Inc. Apache-2.0. Made with AI agents working in MV2's name.
Standard library only. Run: python -m unittest -v test_chen

v0.2.1: synthetic detections now carry the same 5-field metadata as real NSC
rows (measid, exposure, mjd, ra, dec); v0.2.0's fixture used a bare string,
which made describe_link fail in the test only.
"""
import math
import random
import unittest

import job_chen
from job_chen import base
from p9 import sky, orbit, link, inject


NIGHTS = [56560.10, 56590.20, 56620.15, 56650.10,
          57650.10, 57680.20, 57710.10, 57745.10,
          58020.10, 58050.20, 58090.10, 58120.10]

FAST = dict(d_min=560.0, d_max=640.0)


def _anchor(key="J0250"):
    c = job_chen.CANDIDATES[key]
    mjd = job_chen.date_to_mjd(c["date"])
    return (sky.earth_helio_lowprec(mjd), sky.radec_to_vec(c["ra"], c["dec"]), sky.mjd_to_year(mjd))


def _meta(tag, k, mjd, u):
    """Real-row-shaped metadata: (measid, exposure, mjd, ra, dec)."""
    z = max(-1.0, min(1.0, u[2]))
    ra = math.degrees(math.atan2(u[1], u[0])) % 360.0
    dec = math.degrees(math.asin(z))
    return ("%s-%d" % (tag, k), "synth-%.3f" % mjd, mjd, ra, dec)


def _synthetic(anchor, with_object, n_bg=1500, seed=11):
    """A 600 au body that left the anchor at t_A, seen in 3 seasons, in 1,500
    background detections scattered within 15 arcmin of its track."""
    rng = random.Random(seed)
    E_A, u_A, t_A = anchor
    rA = orbit.bary_point(E_A, u_A, 600.0)
    rhat = sky.unit(rA)
    e, n = sky.tangent_basis(rhat)
    v = sky.add(sky.add(sky.scale(e, -0.12), sky.scale(n, 0.09)), sky.scale(rhat, -0.03))
    D = link.Detections()
    obj = []
    times = []
    for m in NIGHTS:
        times.append(m)
        times.append(m + 0.002)
    trackpos = {}
    for mjd in times:
        E = sky.earth_helio_lowprec(mjd)
        t = sky.mjd_to_year(mjd)
        r, _ = orbit.propagate(rA, v, t - t_A)
        u = orbit.geo_dir(r, E)
        trackpos[mjd] = (E, t, u)
        if with_object:
            uo = inject.perturb(u, 0.05, rng)
            obj.append(D.add(t, sky.night_id(mjd), sky.season_id(mjd), uo, E, 22.0, "r",
                             _meta("obj", len(obj), mjd, uo)))
    for k in range(n_bg):
        mjd = rng.choice(times)
        E, t, u = trackpos[mjd]
        ub = inject.offset_direction(u, 900.0, rng)
        D.add(t, sky.night_id(mjd), sky.season_id(mjd), ub, E, 23.0, "r", _meta("bg", k, mjd, ub))
    return D, obj


class TestCandidates(unittest.TestCase):
    def test_date_to_mjd(self):
        self.assertEqual(job_chen.date_to_mjd("2006-12-26"), 54095.5)   # part 1's AKARI date
        self.assertEqual(job_chen.date_to_mjd("2007-07-28"), 54309.5)
        self.assertEqual(job_chen.date_to_mjd("2006-07-30"), 53946.5)
        self.assertEqual(job_chen.date_to_mjd("2000-01-01"), 51544.5)

    def test_positions_match_designations(self):
        # FISSSDL J0250422-150114 -> 02:50:42.2 -15:01:14 ; J0301112-164240 -> 03:01:11.2 -16:42:40
        for key, (h, m, s, dd, dm, ds) in (("J0250", (2, 50, 42.2, 15, 1, 14)),
                                           ("J0301", (3, 1, 11.2, 16, 42, 40))):
            c = job_chen.CANDIDATES[key]
            ra = 15.0 * (h + m / 60.0 + s / 3600.0)
            dec = -(dd + dm / 60.0 + ds / 3600.0)
            sep = sky.angsep_arcsec(sky.radec_to_vec(ra, dec), sky.radec_to_vec(c["ra"], c["dec"]))
            self.assertLess(sep, 5.0)

    def test_configure_points_base_job_at_candidate(self):
        try:
            c = job_chen.configure("J0301")
            self.assertEqual(base.AKARI_RADEC, (45.297, -16.711))
            self.assertEqual(base.MJD_AKARI, 53946.5)
            self.assertEqual(c["date"], "2006-07-30")
        finally:
            base.AKARI_RADEC = (35.18379, -49.2135)
            base.MJD_AKARI = 54095.5


class TestReachAndThermal(unittest.TestCase):
    def test_reach_numbers(self):
        rows = job_chen.reach_rows(0.0, 10.0, 1.4, ds=(300.0,))
        r = rows[0]
        self.assertAlmostEqual(r["circular_deg"], 0.88381, delta=0.001)
        self.assertAlmostEqual(r["escape_deg"], 1.17078, delta=0.001)
        self.assertTrue(r["circular_inside"])
        self.assertTrue(r["escape_inside"])

    def test_reach_shrinks_with_distance(self):
        rows = job_chen.reach_rows(0.0, 12.0, 1.4)
        circ = [r["circular_deg"] for r in rows]
        self.assertEqual(circ, sorted(circ, reverse=True))

    def test_albedo_scales_inversely_with_flux(self):
        cand = job_chen.CANDIDATES["J0301"]
        rows = job_chen.thermal_rows(cand, (("x", 23.5),))
        lo = [r for r in rows if r["flux_case"] == "min_scan" and r["T_K"] == 40.0 and r["d_au"] == 600.0][0]
        mean = [r for r in rows if r["flux_case"] == "mean_scan" and r["T_K"] == 40.0 and r["d_au"] == 600.0][0]
        self.assertAlmostEqual(lo["flux_jy"], 0.51, places=12)
        self.assertAlmostEqual(mean["flux_jy"], 0.89, places=12)
        self.assertAlmostEqual(lo["albedo_to_hide_x"] / mean["albedo_to_hide_x"], 0.89 / 0.51, places=6)
        self.assertGreater(lo["r_mag_if_albedo_0p4"], mean["r_mag_if_albedo_0p4"])

    def test_missing_limit_gives_none(self):
        rows = job_chen.thermal_rows(job_chen.CANDIDATES["J0250"], (("x", None),))
        self.assertEqual(len(rows), 2 * len(job_chen.T_GRID) * len(job_chen.D_GRID))
        self.assertTrue(all(r["albedo_to_hide_x"] is None for r in rows))


class TestMetaFixture(unittest.TestCase):
    def test_meta_round_trips_direction(self):
        u = sky.radec_to_vec(42.676, -15.021)
        m = _meta("x", 3, 56560.1, u)
        self.assertEqual(m[0], "x-3")
        self.assertAlmostEqual(m[3], 42.676, places=9)
        self.assertAlmostEqual(m[4], -15.021, places=9)


class TestSearchFromJulyAnchor(unittest.TestCase):
    def test_recovers_synthetic_body(self):
        anchor = _anchor("J0250")
        D, obj = _synthetic(anchor, True)
        res = link.run_search(D, list(range(len(D))), anchor, FAST)
        self.assertGreaterEqual(len(res["links"]), 1)
        best = res["links"][0]
        got = set(best["ids"])
        self.assertGreaterEqual(len(got & set(obj)), 20)
        self.assertLessEqual(len(got - set(obj)), 2)
        self.assertTrue(570.0 < best["d_au"] < 630.0)
        desc = job_chen.describe_link(best, D, anchor)
        # The fit is not tied to the anchor; a 4-year arc extrapolated 6 years
        # back must still land well inside the 60" anchor tolerance.
        self.assertLess(desc["sep_akari_arcsec"], 30.0)
        self.assertEqual(len(desc["detections"]), best["n"])
        self.assertGreaterEqual(sum(1 for d in desc["detections"] if d["measid"].startswith("obj-")), 20)
        self.assertTrue(all(isinstance(d["ra"], float) for d in desc["detections"]))

    def test_background_only_gives_no_link(self):
        anchor = _anchor("J0301")
        D, _ = _synthetic(anchor, False)
        res = link.run_search(D, list(range(len(D))), anchor, FAST)
        self.assertEqual(len(res["links"]), 0)


if __name__ == "__main__":
    unittest.main()
