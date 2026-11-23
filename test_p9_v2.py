"""Tests for job_v2.py (sturdy NOIRLab TAP I/O). Stdlib only. Apache-2.0.

MV2 / Munim, Inc. Made with AI agents working in MV2's name.
"""
import os
import shutil
import tempfile
import unittest

import job
import job_v2 as V


class FakeTap(object):
    """Fails for boxes wider than max_dra degrees in RA; else one row per box."""

    def __init__(self, max_dra=None, same_id=False):
        self.max_dra = max_dra
        self.same_id = same_id
        self.calls = 0

    def __call__(self, adql):
        self.calls += 1
        part = adql.split("m.ra BETWEEN ")[1].split(" AND ")
        r1, r2 = float(part[0]), float(part[1])
        if self.max_dra is not None and (r2 - r1) > self.max_dra:
            raise RuntimeError("HTTP Error 504: Gateway Time-out")
        mid = "x" if self.same_id else "m%.5f_%d" % (r1, self.calls)
        return [{"measid": mid, "ra": "%.5f" % (0.5 * (r1 + r2)), "mjd": "57000.0"}]


class TestSplit(unittest.TestCase):
    def test_split_box_union(self):
        q = V.split_box(10.0, 10.4, -50.0, -49.8)
        self.assertEqual(len(q), 4)
        area = sum((b[1] - b[0]) * (b[3] - b[2]) for b in q)
        self.assertAlmostEqual(area, 0.4 * 0.2, places=12)
        self.assertAlmostEqual(min(b[0] for b in q), 10.0)
        self.assertAlmostEqual(max(b[1] for b in q), 10.4)
        self.assertAlmostEqual(min(b[2] for b in q), -50.0)
        self.assertAlmostEqual(max(b[3] for b in q), -49.8)
        self.assertEqual(q[0], (10.0, 10.2, -50.0, -49.9))

    def test_meas_query_is_v010_query(self):
        s = V.meas_query(1.0, 2.0, -3.0, -2.5)
        self.assertIn("FROM nsc_dr2.meas AS m JOIN nsc_dr2.object AS o ON m.objectid = o.id", s)
        self.assertIn("m.ra BETWEEN 1.00000 AND 2.00000 AND m.dec BETWEEN -3.00000 AND -2.50000", s)
        self.assertIn("m.mjd BETWEEN 56400.0 AND 58900.0 AND o.deltamjd < 0.5", s)


class TestFetch(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def test_box_split_then_cached(self):
        fake = FakeTap(max_dra=0.3)
        path = os.path.join(self.d, "nsc_meas_02_03.csv")
        rows = V.fetch_box(30.0, 30.45, -50.0, -49.7, path, fake)
        self.assertEqual(len(rows), 4)          # four quarters, one row each
        self.assertEqual(fake.calls, 5)          # 1 failed + 4 quarters
        self.assertTrue(os.path.exists(path + ".ok"))
        for k in range(4):
            self.assertTrue(os.path.exists(os.path.join(self.d, "nsc_meas_02_03_q%d.csv.ok" % k)))
        again = V.fetch_box(30.0, 30.45, -50.0, -49.7, path, fake)
        self.assertEqual(fake.calls, 5)          # served from cache
        self.assertEqual(sorted(r["measid"] for r in again), sorted(r["measid"] for r in rows))

    def test_box_gives_up_at_max_depth(self):
        fake = FakeTap(max_dra=0.0)              # always fails
        path = os.path.join(self.d, "nsc_meas_05_05.csv")
        with self.assertRaises(RuntimeError):
            V.fetch_box(30.0, 30.45, -50.0, -49.7, path, fake, max_depth=2)
        # depth 0 fails -> quarter 0 (depth 1) fails -> its quarter 0 (depth 2) fails and raises
        self.assertEqual(fake.calls, 3)
        self.assertFalse(os.path.exists(path + ".ok"))

    def test_v1_cache_is_reused(self):
        path = os.path.join(self.d, "nsc_meas_02_00.csv")
        job.write_rows(path, [{"measid": "a1", "ra": "33.1"}, {"measid": "a2", "ra": "33.2"}])
        open(path + ".ok", "w").close()
        fake = FakeTap()
        rows = V.fetch_box(0.0, 1.0, 0.0, 1.0, path, fake)
        self.assertEqual(fake.calls, 0)
        self.assertEqual([r["measid"] for r in rows], ["a1", "a2"])

    def test_grid_matches_v1_log(self):
        keys = set((a, b) for a, b, _, _, _, _ in V.box_grid())
        for b in range(10):
            self.assertIn((2, b), keys)          # v1 log fetched boxes 2,0 .. 2,9
        self.assertIn((1, 8), keys)
        self.assertNotIn((0, 0), keys)           # far corner lies outside the 1.4 deg circle
        self.assertTrue(all(0 <= a < 10 and 0 <= b < 10 for a, b in keys))

    def test_fetch_meas_v2_dedupes(self):
        fake = FakeTap(same_id=True)
        out = V.fetch_meas_v2(self.d, query_fn=fake)
        self.assertEqual(len(out), 1)
        self.assertEqual(fake.calls, len(V.box_grid()))


class TestSturdy(unittest.TestCase):
    def test_retries_then_succeeds(self):
        state = {"n": 0}
        sleeps = []

        def q(adql, retries=5):
            self.assertEqual(retries, 1)
            state["n"] += 1
            if state["n"] < 3:
                raise RuntimeError("HTTP Error 502: Bad Gateway")
            return [{"ok": "1"}]

        out = V.sturdy_tap_query("SELECT 1", retries=6, _query=q, _sleep=sleeps.append)
        self.assertEqual(out, [{"ok": "1"}])
        self.assertEqual(sleeps, [30.0, 60.0])

    def test_gives_up(self):
        sleeps = []

        def q(adql, retries=5):
            raise RuntimeError("HTTP Error 502: Bad Gateway")

        with self.assertRaises(RuntimeError):
            V.sturdy_tap_query("SELECT 1", retries=3, _query=q, _sleep=sleeps.append)
        self.assertEqual(sleeps, [30.0, 60.0])

    def test_install_patches_job(self):
        saved = (job.tap_query, job.fetch_meas)
        try:
            V.install()
            self.assertTrue(getattr(job.tap_query, "_sturdy", False))
            V.install()                           # idempotent
            self.assertTrue(getattr(job.tap_query, "_sturdy", False))
        finally:
            job.tap_query, job.fetch_meas = saved


if __name__ == "__main__":
    unittest.main()
