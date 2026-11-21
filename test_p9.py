"""Unit and end-to-end tests for p9-candidate-des (standard library only).

MV2 / Munim, Inc. Apache-2.0. Made with AI agents working in MV2's name.
Run: python -m unittest -v
"""
import math
import random
import unittest

from p9 import sky, orbit, lm, link, inject, thermal, grade
import job


def _anchor():
    mjd = 54095.5
    return (sky.earth_helio_lowprec(mjd), sky.radec_to_vec(35.18379, -49.2135), sky.mjd_to_year(mjd))


NIGHTS = [56560.10, 56590.20, 56620.15, 56650.10,
          57650.10, 57680.20, 57710.10, 57745.10,
          58020.10, 58050.20, 58090.10, 58120.10]


def _exposure_times():
    out = []
    for m in NIGHTS:
        out.append(m)
        out.append(m + 0.002)
    return out


def _object(anchor):
    E_A, u_A, t_A = anchor
    rA = orbit.bary_point(E_A, u_A, 600.0)
    rhat = sky.unit(rA)
    e, n = sky.tangent_basis(rhat)
    v = sky.add(sky.add(sky.scale(e, 0.10), sky.scale(n, -0.15)), sky.scale(rhat, 0.02))
    return rA, v


def _synthetic(anchor, with_object, n_bg=1500, seed=7):
    rng = random.Random(seed)
    E_A, u_A, t_A = anchor
    rA, v = _object(anchor)
    D = link.Detections()
    obj_ids = []
    times = _exposure_times()
    trackpos = {}
    for mjd in times:
        E = sky.earth_helio_lowprec(mjd)
        t = sky.mjd_to_year(mjd)
        r, _ = orbit.propagate(rA, v, t - t_A)
        u = orbit.geo_dir(r, E)
        trackpos[mjd] = (E, t, u)
        if with_object:
            obj_ids.append(D.add(t, sky.night_id(mjd), sky.season_id(mjd),
                                 inject.perturb(u, 0.05, rng), E, 22.0, "r", "obj"))
    for _ in range(n_bg):
        mjd = rng.choice(times)
        E, t, u = trackpos[mjd]
        w = inject.offset_direction(u, 900.0, rng)
        D.add(t, sky.night_id(mjd), sky.season_id(mjd), w, E, 23.0, "r", "bg")
    return D, obj_ids


FAST = dict(d_min=560.0, d_max=640.0)


class TestSky(unittest.TestCase):
    def test_radec_roundtrip(self):
        for ra, dec in [(0.0, 0.0), (35.18379, -49.2135), (359.9, 89.0), (180.0, -89.5)]:
            r2, d2 = sky.vec_to_radec(sky.radec_to_vec(ra, dec))
            self.assertAlmostEqual(d2, dec, places=9)
            self.assertLess(abs(((r2 - ra + 180.0) % 360.0) - 180.0), 1e-7)

    def test_angsep(self):
        a = sky.radec_to_vec(10.0, 0.0)
        b = sky.radec_to_vec(10.0, 1.0)
        self.assertAlmostEqual(sky.angsep_arcsec(a, b), 3600.0, places=6)

    def test_plane_roundtrip_and_orientation(self):
        ref = sky.radec_to_vec(35.2, -49.2)
        basis = sky.tangent_basis(ref)
        v = sky.radec_to_vec(35.6, -48.9)
        xi, eta = sky.to_plane(v, ref, basis)
        w = sky.from_plane(xi, eta, ref, basis)
        self.assertLess(sky.angsep_arcsec(v, w), 1e-6)
        self.assertGreater(xi, 0.0)    # east = increasing RA
        self.assertGreater(eta, 0.0)   # north = increasing Dec

    def test_point_in_quad(self):
        corners = [(35.0, -49.1), (35.3, -49.1), (35.3, -49.3), (35.0, -49.3)]
        quad = [sky.radec_to_vec(*corners[k]) for k in (2, 0, 3, 1)]
        self.assertTrue(sky.point_in_quad(sky.radec_to_vec(35.15, -49.2), quad))
        self.assertFalse(sky.point_in_quad(sky.radec_to_vec(35.4, -49.2), quad))
        self.assertFalse(sky.point_in_quad(sky.radec_to_vec(35.15, -49.35), quad))
        self.assertFalse(sky.point_in_quad(sky.radec_to_vec(215.15, 49.2), quad))

    def test_earth_lowprec(self):
        e = sky.earth_helio_lowprec(51544.5)
        self.assertAlmostEqual(sky.norm(e), 0.98331, delta=0.0005)
        self.assertAlmostEqual(e[0], -0.17713, delta=0.003)
        self.assertAlmostEqual(e[1], 0.88744, delta=0.003)
        self.assertAlmostEqual(e[2], 0.38472, delta=0.003)
        q = sky.earth_helio_lowprec(51623.32)   # March equinox 2000
        self.assertAlmostEqual(q[0], -0.996, delta=0.003)
        self.assertLess(abs(q[1]), 0.003)
        self.assertLess(abs(q[2]), 0.003)

    def test_night_and_season(self):
        self.assertEqual(sky.season_id(56548.37), 2013)
        self.assertEqual(sky.season_id(56700.0), 2013)
        self.assertEqual(sky.season_id(58139.1), 2017)
        self.assertEqual(sky.night_id(56548.1), sky.night_id(56547.9))
        self.assertNotEqual(sky.night_id(56548.1), sky.night_id(56548.9))


class TestOrbit(unittest.TestCase):
    def test_circular_600au(self):
        d = 600.0
        vc = orbit.v_circular(d)
        r, _ = orbit.propagate((d, 0.0, 0.0), (0.0, vc, 0.0), 30.0, max_step=0.5)
        th = vc * 30.0 / d
        self.assertLess(sky.norm(sky.sub(r, (d * math.cos(th), d * math.sin(th), 0.0))), 1e-6)

    def test_energy_conserved(self):
        r0 = (300.0, 100.0, -50.0)
        v0 = (0.1, 0.3, 0.05)

        def energy(r, v):
            return 0.5 * sky.dot(v, v) - orbit.GM_SUN / sky.norm(r)

        r, v = orbit.propagate(r0, v0, 40.0)
        self.assertAlmostEqual(energy(r, v), energy(r0, v0), delta=1e-10)

    def test_escape_speed_units(self):
        self.assertAlmostEqual(orbit.v_escape(1.0) / orbit.KMS_TO_AUYR, 42.12, delta=0.05)

    def test_bary_point_and_geo_dir(self):
        E = sky.earth_helio_lowprec(57000.0)
        u = sky.radec_to_vec(35.0, -49.0)
        p = orbit.bary_point(E, u, 600.0)
        self.assertAlmostEqual(sky.norm(p), 600.0, places=8)
        self.assertLess(sky.angsep_arcsec(orbit.geo_dir(p, E), u), 1e-6)

    def test_two_sightlines_recovers_velocity(self):
        mjdA, mjdI = 54095.5, 45545.0
        EA = sky.earth_helio_lowprec(mjdA)
        EI = sky.earth_helio_lowprec(mjdI)
        tA, tI = sky.mjd_to_year(mjdA), sky.mjd_to_year(mjdI)
        rA = sky.scale(sky.radec_to_vec(35.3, -49.5), 550.0)
        vt = (0.05, -0.1, 0.12)
        rI, _ = orbit.propagate(rA, vt, tI - tA)
        uA = orbit.geo_dir(rA, EA)
        uI = orbit.geo_dir(rI, EI)
        vr = sky.dot(vt, sky.unit(rA))
        r2, v2 = orbit.solve_two_sightlines(EA, uA, tA, EI, uI, tI, sky.norm(rA), vr)
        self.assertLess(sky.norm(sky.sub(r2, rA)), 1e-8)
        self.assertLess(sky.norm(sky.sub(v2, vt)), 1e-8)


class TestLM(unittest.TestCase):
    def test_solve_linear(self):
        A = [[2.0, 1.0, -1.0], [-3.0, -1.0, 2.0], [-2.0, 1.0, 2.0]]
        x = lm.solve_linear(A, [8.0, -11.0, -3.0])
        for xi, ei in zip(x, [2.0, 3.0, -1.0]):
            self.assertAlmostEqual(xi, ei, places=10)

    def test_lm_exponential(self):
        xs = [0.1 * k for k in range(20)]
        ys = [2.5 * math.exp(-1.3 * x) for x in xs]

        def fun(p):
            return [p[0] * math.exp(p[1] * x) - y for x, y in zip(xs, ys)]

        p, _r, _c, _J = lm.levenberg_marquardt(fun, [1.0, -0.5], [1e-6, 1e-6], max_iter=200)
        self.assertAlmostEqual(p[0], 2.5, places=4)
        self.assertAlmostEqual(p[1], -1.3, places=4)


class TestThermal(unittest.TestCase):
    def test_rayleigh_jeans_limit(self):
        nu, T = 1e9, 1000.0
        rj = 2.0 * nu ** 2 * thermal.K_BOLTZ * T / thermal.C_LIGHT ** 2
        self.assertAlmostEqual(thermal.planck_nu(nu, T) / rj, 1.0, delta=1e-4)

    def test_neptune_absolute_magnitude(self):
        self.assertAlmostEqual(thermal.h_v(49528.0, 0.442), -6.97, delta=0.03)

    def test_albedo_roundtrip(self):
        D = 60000.0
        p = thermal.albedo_to_hide(D, 600.0, 600.0, 23.5)
        self.assertAlmostEqual(thermal.r_mag(D, p, 600.0, 600.0), 23.5, places=9)

    def test_radius_scaling(self):
        r1 = thermal.radius_km(0.27, 90.0, 40.0, 600.0)
        self.assertAlmostEqual(thermal.radius_km(1.08, 90.0, 40.0, 600.0) / r1, 2.0, places=9)
        self.assertAlmostEqual(thermal.radius_km(0.27, 90.0, 40.0, 1200.0) / r1, 2.0, places=9)
        self.assertTrue(20000.0 < r1 < 45000.0)


class TestGrade(unittest.TestCase):
    def _recs(self):
        recs = []
        for k in range(100):
            mag = 19.5 + 5.5 * (k + 0.5) / 100.0
            recs.append(dict(mag=mag, covered=True, recovered=mag < 23.0))
        return recs

    def test_limits(self):
        curve = grade.recovery_curve(self._recs())
        self.assertEqual(grade.limit_mag(curve, 0.9), 23.0)
        self.assertEqual(grade.limit_mag(curve, 0.5), 23.0)

    def test_verdicts(self):
        recs = self._recs()
        self.assertEqual(grade.grade(5000, recs, [], [], [])["verdict"], "NOT_FOUND")
        self.assertEqual(grade.grade(5000, recs, [], [{"ids": [1]}], [])["verdict"],
                         "CANDIDATE_TRACK_FOUND")
        self.assertEqual(grade.grade(5000, recs, [], [], [1, 2])["verdict"],
                         "INCONCLUSIVE_FALSE_ALARMS")
        self.assertEqual(grade.grade(10, recs, [], [], [])["verdict"], "INCONCLUSIVE_NO_DATA")
        bad = [dict(r, recovered=False) for r in recs]
        self.assertEqual(grade.grade(5000, bad, [], [], [])["verdict"],
                         "INCONCLUSIVE_LOW_SENSITIVITY")


class TestInject(unittest.TestCase):
    def test_det_prob(self):
        self.assertAlmostEqual(inject.det_prob(23.0, 23.0), 0.5)
        self.assertGreater(inject.det_prob(21.0, 23.0), 0.99)
        self.assertLess(inject.det_prob(25.0, 23.0), 0.01)

    def test_exposure_depth(self):
        ex = inject.Exposure("x", 57000.0, sky.mjd_to_year(57000.0), "r", sky.earth_helio_lowprec(57000.0))
        quad = [sky.radec_to_vec(35.0, -49.1), sky.radec_to_vec(35.3, -49.1),
                sky.radec_to_vec(35.3, -49.3), sky.radec_to_vec(35.0, -49.3)]
        ex.chips.append((sky.radec_to_vec(35.15, -49.2), quad, 23.7))
        ex.finish()
        self.assertEqual(ex.depth_at(sky.radec_to_vec(35.1, -49.15)), 23.7)
        self.assertIsNone(ex.depth_at(sky.radec_to_vec(35.5, -49.15)))

    def test_general_orbits_are_bound(self):
        rng = random.Random(1)
        anchor = _anchor()
        for _ in range(50):
            rA, v, d = inject.sample_general_orbit(rng, anchor, 400.0, 1200.0)
            self.assertLess(sky.norm(v), orbit.v_escape(d))
            self.assertAlmostEqual(sky.norm(rA), d, places=6)
            self.assertLess(sky.angsep_arcsec(orbit.geo_dir(rA, anchor[0]), anchor[1]), 40.001)


class TestLink(unittest.TestCase):
    def test_d_grid(self):
        g = link.d_grid(link.config(FAST))
        self.assertAlmostEqual(g[0], 640.0, places=6)
        self.assertAlmostEqual(g[-1], 560.0, places=6)
        steps = [1.0 / g[k + 1] - 1.0 / g[k] for k in range(len(g) - 1)]
        self.assertLessEqual(max(steps), 4.85e-6 + 1e-12)

    def test_recovers_synthetic_body(self):
        anchor = _anchor()
        D, obj = _synthetic(anchor, True)
        res = link.run_search(D, list(range(len(D))), anchor, FAST)
        self.assertGreaterEqual(len(res["links"]), 1)
        best = res["links"][0]
        got = set(best["ids"])
        self.assertGreaterEqual(len(got & set(obj)), 20)
        self.assertLessEqual(len(got - set(obj)), 2)
        self.assertTrue(590.0 < best["d_au"] < 610.0)
        self.assertEqual(best["seasons"], [2013, 2016, 2017])

    def test_background_only_gives_no_link(self):
        anchor = _anchor()
        D, _ = _synthetic(anchor, False)
        res = link.run_search(D, list(range(len(D))), anchor, FAST)
        self.assertEqual(len(res["links"]), 0)


class TestJobHelpers(unittest.TestCase):
    def test_kinematics_separation_and_eq1(self):
        anchor = _anchor()
        rows, summ = job.kinematics(anchor, sky.earth_helio_lowprec)
        self.assertAlmostEqual(summ["separation_arcmin"], 47.4586, delta=0.02)
        self.assertTrue(len(rows) > 100)
        e700 = [r for r in summ["eq1_check"] if r["d_au"] == 700.0][0]
        self.assertAlmostEqual(e700["phan_eq1_arcmin_per_yr"], 42.0 / 23.0, places=9)
        self.assertGreater(e700["phan_eq1_arcmin_per_yr"], e700["escape_arcmin_per_yr"])

    def test_shuffle_keeps_positions(self):
        anchor = _anchor()
        D, _ = _synthetic(anchor, False, n_bg=200)
        D2 = job.shuffled(D, random.Random(3))
        self.assertEqual(len(D2), len(D))
        self.assertEqual(D2.u, D.u)
        self.assertEqual(sorted(set(D2.t)), sorted(set(D.t)))


if __name__ == "__main__":
    unittest.main()
