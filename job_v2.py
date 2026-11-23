#!/usr/bin/env python3
"""p9-candidate-des v0.1.1 runner: the frozen v0.1.0 job with sturdier NOIRLab TAP I/O.

MV2 / Munim, Inc. Apache-2.0. Made with AI agents working in MV2's name.

Why (DEVIATION-2026-11-23.md): p9-candidate-des-v1 stopped after about 2 hours on
2026-11-23 because the NOIRLab Data Lab TAP service answered one measurement box with
HTTP 504 (gateway time-out after 10 minutes) and then 502 four times. Nothing about the
science changes. This runner:
  * keeps every rule, constant, search, injection and grade of job.py (it calls job.main());
  * reuses the boxes v1 already downloaded (same file names in the same /data volume);
  * retries a box with a longer back-off, and if it still fails, splits it into four
    quarter boxes (up to two levels, so 1/16 of the area) whose union is the same box;
  * de-duplicates by measid exactly as job.fetch_meas does.

Usage: python job_v2.py --data-dir /data --out-dir /out
"""
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import job  # noqa: E402  (frozen v0.1.0 job)
from p9 import sky  # noqa: E402

MAX_SPLIT_DEPTH = 2
ROW_CAP = 900000
ORIGINAL_TAP = job.tap_query


def sturdy_tap_query(adql, retries=6, base_sleep=30.0, max_sleep=300.0, _query=None, _sleep=None):
    """job.tap_query with more attempts and a longer, capped back-off."""
    query = _query if _query is not None else ORIGINAL_TAP
    sleep = _sleep if _sleep is not None else time.sleep
    last = None
    for attempt in range(retries):
        try:
            return query(adql, retries=1)
        except Exception as e:  # service error: back off and retry
            last = e
            job.log("sturdy TAP attempt %d/%d failed: %s" % (attempt + 1, retries, str(e)[:200]))
            if attempt + 1 < retries:
                sleep(min(max_sleep, base_sleep * (attempt + 1)))
    raise RuntimeError("TAP query failed after %d sturdy attempts: %s" % (retries, last))


def meas_query(r1, r2, d1, d2):
    """The exact v0.1.0 measurement query for one RA/Dec box."""
    return ("SELECT m.measid, m.exposure, m.filter, m.mjd, m.ra, m.dec, m.mag_auto, "
            "m.magerr_auto, m.flags, m.class_star, o.ndet, o.deltamjd "
            "FROM nsc_dr2.meas AS m JOIN nsc_dr2.object AS o ON m.objectid = o.id "
            "WHERE m.ra BETWEEN %.5f AND %.5f AND m.dec BETWEEN %.5f AND %.5f "
            "AND m.mjd BETWEEN %.1f AND %.1f AND o.deltamjd < 0.5"
            % (r1, r2, d1, d2, job.MJD_RANGE[0], job.MJD_RANGE[1]))


def split_box(r1, r2, d1, d2):
    """Four quarter boxes whose union is the box (shared edges are de-duplicated later)."""
    rm, dm = 0.5 * (r1 + r2), 0.5 * (d1 + d2)
    return [(r1, rm, d1, dm), (rm, r2, d1, dm), (r1, rm, dm, d2), (rm, r2, dm, d2)]


def fetch_box(r1, r2, d1, d2, path, query_fn, depth=0, max_depth=MAX_SPLIT_DEPTH):
    """Rows of one box, cached at path (+ '.ok'); split into quarters if the box keeps failing."""
    if os.path.exists(path + ".ok"):
        return job.read_rows(path)
    try:
        rows = query_fn(meas_query(r1, r2, d1, d2))
    except Exception as e:
        if depth >= max_depth:
            raise
        job.log("box %s failed (%s); splitting into quarters (depth %d)"
                % (os.path.basename(path), str(e)[:120], depth + 1))
        rows = []
        stem = path[:-4] if path.endswith(".csv") else path
        for k, (a1, a2, b1, b2) in enumerate(split_box(r1, r2, d1, d2)):
            rows.extend(fetch_box(a1, a2, b1, b2, "%s_q%d.csv" % (stem, k), query_fn,
                                  depth + 1, max_depth))
    if len(rows) >= ROW_CAP:
        raise RuntimeError("chunk %s hit the row cap" % path)
    job.write_rows(path, rows)
    open(path + ".ok", "w").close()
    return rows


def box_grid():
    """The v0.1.0 box grid (same arithmetic as job.fetch_meas): list of (a, b, r1, r2, d1, d2)."""
    ra0, dec0 = job.AKARI_RADEC
    r = job.REGION_RADIUS_DEG
    u0 = sky.radec_to_vec(ra0, dec0)
    dec_lo, dec_hi = dec0 - r - 0.02, dec0 + r + 0.02
    hw = job.ra_halfwidth(r + 0.02, dec_lo)
    ddec, dra = 0.3, 0.45
    n_dec = int(math.ceil((dec_hi - dec_lo) / ddec))
    n_ra = int(math.ceil(2 * hw / dra))
    out = []
    for a in range(n_dec):
        for b in range(n_ra):
            d1 = dec_lo + a * ddec
            d2 = min(dec_hi, d1 + ddec)
            r1 = ra0 - hw + b * dra
            r2 = min(ra0 + hw, r1 + dra)
            cdec, cra = 0.5 * (d1 + d2), 0.5 * (r1 + r2)
            half_diag = math.hypot(0.5 * (r2 - r1) * math.cos(math.radians(cdec)), 0.5 * (d2 - d1))
            if sky.angsep_arcsec(u0, sky.radec_to_vec(cra, cdec)) / 3600.0 - half_diag > r:
                continue
            out.append((a, b, r1, r2, d1, d2))
    return out


def fetch_meas_v2(data_dir, query_fn=None):
    query_fn = query_fn if query_fn is not None else sturdy_tap_query
    seen = set()
    out = []
    grid = box_grid()
    n_cached = sum(1 for g in grid
                   if os.path.exists(os.path.join(data_dir, "nsc_meas_%02d_%02d.csv.ok" % (g[0], g[1]))))
    job.log("meas boxes: %d in the circle, %d already cached from earlier runs" % (len(grid), n_cached))
    for a, b, r1, r2, d1, d2 in grid:
        path = os.path.join(data_dir, "nsc_meas_%02d_%02d.csv" % (a, b))
        was_cached = os.path.exists(path + ".ok")
        rows = fetch_box(r1, r2, d1, d2, path, query_fn)
        if not was_cached:
            job.log("meas box %d,%d: %d rows" % (a, b, len(rows)))
        for row in rows:
            if row["measid"] in seen:
                continue
            seen.add(row["measid"])
            out.append(row)
    return out


def install():
    """Point job.fetch_chips / job.main at the sturdy I/O (idempotent)."""
    if getattr(job.tap_query, "_sturdy", False):
        return

    def chips_query(adql, retries=5):
        return sturdy_tap_query(adql, _query=ORIGINAL_TAP)

    chips_query._sturdy = True
    job.tap_query = chips_query          # used by job.fetch_chips
    # 3 sturdy attempts per box before it is split: a 504 costs ~10 min, so a stuck
    # box gives up after ~35 min and its quarters (faster queries) are tried instead.
    job.fetch_meas = lambda data_dir: fetch_meas_v2(
        data_dir, query_fn=lambda q: sturdy_tap_query(q, retries=3, _query=ORIGINAL_TAP))


def main():
    install()
    job.main()


if __name__ == "__main__":
    main()
