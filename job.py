#!/usr/bin/env python3
"""p9-candidate-des job: is the IRAS-AKARI Planet Nine candidate in DECam data?

MV2 / Munim, Inc. Apache-2.0. Made with AI agents working in MV2's name.

Steps (all rules fixed in PREREGISTRATION.md before any detection was linked):
  1. Download NOIRLab Source Catalog DR2 DECam chips and single-night
     detections (objects whose detections span < 0.5 day) within 1.4 deg of
     the AKARI position, 2013-2019.
  2. Kinematics of the IRAS-AKARI pair with parallax (which distances allow a
     bound orbit) and the predicted DECam-era track.
  3. AKARI-anchored search for bodies at 300-1200 au (real data).
  4. The same search on time-shuffled data (false-alarm control, gate G3).
  5. Injection-recovery of synthetic bodies (general family and IRAS-AKARI
     corridor) into the real chip coverage and real background (gate G2).
  6. Grade; convert the limit into the albedo the candidate would need to hide.

Usage: python job.py --data-dir /data --out-dir /out
"""
import argparse
import csv
import io
import json
import math
import os
import random
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from p9 import sky, orbit, link, inject, thermal, grade  # noqa: E402

TAP_URL = "https://datalab.noirlab.edu/tap/sync"
AKARI_RADEC = (35.18379, -49.2135)       # AKARI-MUSL J0220440-491247 (Phan et al. 2025, Table 2)
IRAS_RADEC = (35.74075, -48.5125)        # IRAS F02211-4844
MJD_AKARI = 54095.5                      # 2006-12-26 (the two detecting scans)
MJD_AKARI_JUNE = 53912.5                 # 2006-06-26 (secondary scenario)
IRAS_WINDOW = (45511.0, 45578.0)         # 1983-06-26 .. 1983-09-01 (co-added IRAS scans)
MJD_RANGE = (56400.0, 58900.0)           # DECam era covered by NSC DR2
REGION_RADIUS_DEG = 1.4
D_LO, D_HI = 300.0, 1200.0               # searched barycentric distances (au)
SEED = 20261121
N_GENERAL = 300
N_CORRIDOR = 200
TUBE_ARCSEC = 120.0
USER_AGENT = "p9-candidate-des/0.1 (open research code; github.com/munimtechnologies)"


def log(msg):
    print("[%s] %s" % (time.strftime("%H:%M:%S"), msg), flush=True)


# ---------------------------------------------------------------- TAP I/O
def tap_query(adql, retries=5):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                   "MAXREC": "1000000", "QUERY": adql}).encode()
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(TAP_URL, data=data, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=900) as r:
                txt = r.read().decode("utf-8", "replace")
            if txt.lstrip().startswith("<"):
                raise RuntimeError("TAP returned an error document: " + txt[:600])
            return list(csv.DictReader(io.StringIO(txt)))
        except Exception as e:  # network or service error: retry with backoff
            last = e
            log("TAP attempt %d failed: %s" % (attempt + 1, str(e)[:300]))
            time.sleep(15 * (attempt + 1))
    raise RuntimeError("TAP query failed after %d attempts: %s" % (retries, last))


def write_rows(path, rows):
    if not rows:
        with open(path, "w", newline="") as f:
            f.write("")
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def read_rows(path):
    with open(path, newline="") as f:
        txt = f.read()
    if not txt.strip():
        return []
    return list(csv.DictReader(io.StringIO(txt)))


def ra_halfwidth(radius_deg, dec_extreme_deg):
    return radius_deg / math.cos(math.radians(abs(dec_extreme_deg)))


def fetch_chips(data_dir):
    path = os.path.join(data_dir, "nsc_chips.csv")
    if os.path.exists(path + ".ok"):
        return read_rows(path)
    ra0, dec0 = AKARI_RADEC
    r = REGION_RADIUS_DEG + 0.3
    hw = ra_halfwidth(r, dec0 - r)
    rows = []
    dec_edges = [dec0 - r + 0.5 * k for k in range(int(math.ceil(2 * r / 0.5)) + 1)]
    for lo, hi in zip(dec_edges[:-1], dec_edges[1:]):
        q = ("SELECT exposure, ccdnum, mjd, filter, exptime, depth95, ra, dec, "
             "vertex_ra1, vertex_ra2, vertex_ra3, vertex_ra4, "
             "vertex_dec1, vertex_dec2, vertex_dec3, vertex_dec4 "
             "FROM nsc_dr2.chip WHERE instrument = 'c4d' "
             "AND dec BETWEEN %.5f AND %.5f AND ra BETWEEN %.5f AND %.5f "
             "AND mjd BETWEEN %.1f AND %.1f" % (lo, hi, ra0 - hw, ra0 + hw, MJD_RANGE[0], MJD_RANGE[1]))
        part = tap_query(q)
        log("chips dec %.2f..%.2f: %d rows" % (lo, hi, len(part)))
        rows.extend(part)
    write_rows(path, rows)
    open(path + ".ok", "w").close()
    return rows


def fetch_meas(data_dir):
    ra0, dec0 = AKARI_RADEC
    r = REGION_RADIUS_DEG
    u0 = sky.radec_to_vec(ra0, dec0)
    dec_lo, dec_hi = dec0 - r - 0.02, dec0 + r + 0.02
    hw = ra_halfwidth(r + 0.02, dec_lo)
    ddec, dra = 0.3, 0.45
    n_dec = int(math.ceil((dec_hi - dec_lo) / ddec))
    n_ra = int(math.ceil(2 * hw / dra))
    seen = set()
    out = []
    for a in range(n_dec):
        for b in range(n_ra):
            d1 = dec_lo + a * ddec
            d2 = min(dec_hi, d1 + ddec)
            r1 = ra0 - hw + b * dra
            r2 = min(ra0 + hw, r1 + dra)
            # skip boxes entirely outside the circle
            cdec, cra = 0.5 * (d1 + d2), 0.5 * (r1 + r2)
            half_diag = math.hypot(0.5 * (r2 - r1) * math.cos(math.radians(cdec)), 0.5 * (d2 - d1))
            if sky.angsep_arcsec(u0, sky.radec_to_vec(cra, cdec)) / 3600.0 - half_diag > r:
                continue
            path = os.path.join(data_dir, "nsc_meas_%02d_%02d.csv" % (a, b))
            if os.path.exists(path + ".ok"):
                rows = read_rows(path)
            else:
                q = ("SELECT m.measid, m.exposure, m.filter, m.mjd, m.ra, m.dec, m.mag_auto, "
                     "m.magerr_auto, m.flags, m.class_star, o.ndet, o.deltamjd "
                     "FROM nsc_dr2.meas AS m JOIN nsc_dr2.object AS o ON m.objectid = o.id "
                     "WHERE m.ra BETWEEN %.5f AND %.5f AND m.dec BETWEEN %.5f AND %.5f "
                     "AND m.mjd BETWEEN %.1f AND %.1f AND o.deltamjd < 0.5"
                     % (r1, r2, d1, d2, MJD_RANGE[0], MJD_RANGE[1]))
                rows = tap_query(q)
                if len(rows) >= 900000:
                    raise RuntimeError("chunk %s hit the row cap" % path)
                write_rows(path, rows)
                open(path + ".ok", "w").close()
                log("meas box %d,%d: %d rows" % (a, b, len(rows)))
            for row in rows:
                if row["measid"] in seen:
                    continue
                seen.add(row["measid"])
                out.append(row)
    return out


# ---------------------------------------------------------------- ephemeris
def make_earth_fn():
    low = sky.earth_helio_lowprec
    try:
        from astropy.time import Time
        from astropy.coordinates import get_body_barycentric
        import astropy.units as u
        cache = {}

        def fn(mjd):
            k = round(float(mjd), 7)
            v = cache.get(k)
            if v is None:
                p = get_body_barycentric("earth", Time(float(mjd), format="mjd", scale="utc"))
                v = (float(p.x.to_value(u.au)), float(p.y.to_value(u.au)), float(p.z.to_value(u.au)))
                cache[k] = v
            return v

        test = fn(51544.5)
        diff = sky.norm(sky.sub(test, low(51544.5)))
        if diff > 0.05:
            raise RuntimeError("astropy Earth differs from low-precision Earth by %.3f au" % diff)
        return fn, "astropy builtin barycentric (check vs low-precision: %.4f au)" % diff
    except Exception as e:  # fall back, recorded in results
        cache = {}

        def fn2(mjd):
            k = round(float(mjd), 7)
            v = cache.get(k)
            if v is None:
                v = low(float(mjd))
                cache[k] = v
            return v

        return fn2, "low-precision heliocentric (astropy unavailable: %s)" % str(e)[:200]


def fnum(x, default=float("nan")):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


# ---------------------------------------------------------------- build data
def build_exposures(chip_rows, earth_fn):
    exps = {}
    for row in chip_rows:
        key = row["exposure"].strip()
        mjd = fnum(row["mjd"])
        if not (MJD_RANGE[0] <= mjd <= MJD_RANGE[1]):
            continue
        ex = exps.get(key)
        if ex is None:
            ex = inject.Exposure(key, mjd, sky.mjd_to_year(mjd), row["filter"].strip(), earth_fn(mjd))
            exps[key] = ex
        vr = [fnum(row["vertex_ra%d" % k]) for k in range(1, 5)]
        vd = [fnum(row["vertex_dec%d" % k]) for k in range(1, 5)]
        if any(math.isnan(x) for x in vr + vd):
            continue
        depth = fnum(row["depth95"], 23.0)
        if math.isnan(depth) or depth < 15.0 or depth > 30.0:
            depth = 23.0
        ex.chips.append((sky.radec_to_vec(fnum(row["ra"]), fnum(row["dec"])),
                         [sky.radec_to_vec(vr[k], vd[k]) for k in range(4)], depth))
    out = [ex for ex in exps.values() if ex.chips]
    for ex in out:
        ex.finish()
    out.sort(key=lambda e: e.mjd)
    return out


def build_detections(meas_rows, earth_fn):
    D = link.Detections()
    u0 = sky.radec_to_vec(*AKARI_RADEC)
    cosr = math.cos(math.radians(REGION_RADIUS_DEG))
    for row in meas_rows:
        mjd = fnum(row["mjd"])
        if not (MJD_RANGE[0] <= mjd <= MJD_RANGE[1]):
            continue
        mag = fnum(row["mag_auto"])
        if math.isnan(mag) or mag > 50.0:
            continue
        u = sky.radec_to_vec(fnum(row["ra"]), fnum(row["dec"]))
        if sky.dot(u, u0) < cosr:
            continue
        D.add(sky.mjd_to_year(mjd), sky.night_id(mjd), sky.season_id(mjd), u, earth_fn(mjd),
              mag, row["filter"].strip(),
              meta=(row["measid"].strip(), row["exposure"].strip(), mjd, fnum(row["ra"]), fnum(row["dec"])))
    return D


class TubeIndex(object):
    """Real detections grouped by exposure and coarse sky cell."""
    CELL = 0.002  # rad

    def __init__(self, D):
        self.D = D
        self.ref = sky.radec_to_vec(*AKARI_RADEC)
        self.basis = sky.tangent_basis(self.ref)
        self.cells = defaultdict(list)
        for i in range(len(D)):
            x, y = sky.to_plane(D.u[i], self.ref, self.basis)
            self.cells[(D.meta[i][1], int(math.floor(x / self.CELL)), int(math.floor(y / self.CELL)))].append(i)

    def near(self, exposure_key, u, radius_arcsec):
        x, y = sky.to_plane(u, self.ref, self.basis)
        a, b = int(math.floor(x / self.CELL)), int(math.floor(y / self.CELL))
        cosr = math.cos(radius_arcsec * sky.ARCSEC)
        out = []
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                for i in self.cells.get((exposure_key, a + da, b + db), ()):
                    if sky.dot(self.D.u[i], u) >= cosr:
                        out.append(i)
        return out


def shuffled(D, rng):
    times = sorted(set(D.t))
    info = {}
    for i in range(len(D)):
        if D.t[i] not in info:
            info[D.t[i]] = (D.night[i], D.season[i], D.E[i])
    perm = list(times)
    rng.shuffle(perm)
    mapping = dict(zip(times, perm))
    D2 = link.Detections()
    for i in range(len(D)):
        tn = mapping[D.t[i]]
        night, season, E = info[tn]
        D2.add(tn, night, season, D.u[i], E, D.mag[i], D.band[i], D.meta[i])
    return D2


# ---------------------------------------------------------------- analyses
def kinematics(anchor, earth_fn, t_A_june=None, E_A_june=None):
    E_A, u_A, t_A = anchor
    u_I = sky.radec_to_vec(*IRAS_RADEC)
    t16 = 57388.0  # 2016-01-01
    E16 = earth_fn(t16)
    rows = []
    scenarios = [("december", E_A, t_A)]
    if t_A_june is not None:
        scenarios.append(("june", E_A_june, t_A_june))
    for scen, EA, tA in scenarios:
        for d in range(100, 2001, 25):
            for mjd_I in (IRAS_WINDOW[0], 0.5 * (IRAS_WINDOW[0] + IRAS_WINDOW[1]), IRAS_WINDOW[1]):
                for vr in (-0.2, 0.0, 0.2):
                    r_A, v = orbit.solve_two_sightlines(EA, u_A, tA, earth_fn(mjd_I), u_I,
                                                       sky.mjd_to_year(mjd_I), float(d), vr)
                    speed = sky.norm(v)
                    ve = orbit.v_escape(d)
                    vc = orbit.v_circular(d)
                    r16, _ = orbit.propagate(r_A, v, sky.mjd_to_year(t16) - tA)
                    ra16, dec16 = sky.vec_to_radec(orbit.geo_dir(r16, E16))
                    rows.append(dict(scenario=scen, d_au=d, mjd_iras=mjd_I, vr_auyr=vr,
                                     speed_kms=speed / orbit.KMS_TO_AUYR,
                                     speed_over_vesc=speed / ve, speed_over_vcirc=speed / vc,
                                     bound=bool(speed < ve), ra_2016=ra16, dec_2016=dec16))
    summary = {}
    for scen, _, _ in scenarios:
        sel = [r for r in rows if r["scenario"] == scen]
        bound = [r for r in sel if r["bound"]]
        summary[scen] = dict(
            n=len(sel), n_bound=len(bound),
            d_bound_max=max((r["d_au"] for r in bound), default=None),
            d_bound_min=min((r["d_au"] for r in bound), default=None),
            d_circular_like_max=max((r["d_au"] for r in sel if r["speed_over_vcirc"] <= 1.0), default=None))
    sep_arcmin = sky.angsep_arcsec(sky.radec_to_vec(*IRAS_RADEC), sky.radec_to_vec(*AKARI_RADEC)) / 60.0
    eq1 = []
    for d in (500.0, 600.0, 700.0):
        circ = 21600.0 / d ** 1.5          # arcmin per year for a circular orbit
        eq1.append(dict(d_au=d, phan_eq1_arcmin_per_yr=42.0 / 23.0 * (d / 700.0) ** -1.5,
                        circular_arcmin_per_yr=circ, escape_arcmin_per_yr=circ * math.sqrt(2.0)))
    return rows, dict(scenarios=summary, separation_arcmin=sep_arcmin, eq1_check=eq1)


def recovered(res, n_real):
    for L in res["links"]:
        k = sum(1 for i in L["ids"] if i >= n_real)
        if k >= 3 and 2 * k >= len(L["ids"]):
            return True
    return False


def run_injections(D, tube, exposures, anchor, family, n, rng, earth_fn, colours):
    E_A, u_A, t_A = anchor
    iras_dir = sky.radec_to_vec(*IRAS_RADEC)
    records = []
    for k in range(n):
        if family == "general":
            r_A, v, d = inject.sample_general_orbit(rng, anchor, D_LO, D_HI)
            mjd_I = None
        else:
            res = inject.sample_corridor_orbit(rng, anchor, iras_dir, earth_fn, IRAS_WINDOW,
                                               sky.mjd_to_year, D_LO, D_HI)
            if res is None:
                log("corridor: no bound orbit found; stopping corridor injections")
                break
            r_A, v, d, mjd_I = res
        mag = rng.uniform(19.5, 25.0)
        tr = inject.track(r_A, v, t_A, exposures)
        cov = inject.coverage(tr, sky.night_id, sky.season_id)
        covered = inject.is_covered(cov)
        dets = inject.synth_detections(tr, mag, colours, rng)
        Dsub = link.Detections()
        used = set()
        for ex, u, _depth in tr:
            for i in tube.near(ex.key, u, TUBE_ARCSEC):
                if i in used:
                    continue
                used.add(i)
                Dsub.add(D.t[i], D.night[i], D.season[i], D.u[i], D.E[i], D.mag[i], D.band[i], D.meta[i])
        n_real = len(Dsub)
        for ex, u, m in dets:
            Dsub.add(ex.t, sky.night_id(ex.mjd), sky.season_id(ex.mjd), u, ex.E, m, ex.band, "inj")
        res = link.run_search(Dsub, list(range(len(Dsub))), anchor)
        rec = recovered(res, n_real)
        records.append(dict(family=family, k=k, d_au=d, mjd_iras=mjd_I, mag=mag, covered=covered,
                            covered_seasons=sum(1 for s in cov.values() if len(s) >= 2),
                            covered_nights=sum(len(s) for s in cov.values()),
                            n_injected=len(dets), n_background=n_real, recovered=rec,
                            n_links=len(res["links"])))
        if (k + 1) % 25 == 0:
            done = [r for r in records if r["covered"] and r["mag"] < 22.0]
            log("%s injections: %d done; covered & r<22 recovered %d/%d"
                % (family, k + 1, sum(1 for r in done if r["recovered"]), len(done)))
    return records


def describe_link(L, D, anchor, earth_fn):
    E_A, u_A, t_A = anchor
    r0, v0, t0 = tuple(L["r0"]), tuple(L["v0"]), L["t0"]
    rA, _ = orbit.propagate(r0, v0, t_A - t0)
    sep_A = sky.angsep_arcsec(orbit.geo_dir(rA, E_A), u_A)
    u_I = sky.radec_to_vec(*IRAS_RADEC)
    best_I = None
    for k in range(11):
        mjd_I = IRAS_WINDOW[0] + k * (IRAS_WINDOW[1] - IRAS_WINDOW[0]) / 10.0
        rI, _ = orbit.propagate(r0, v0, sky.mjd_to_year(mjd_I) - t0)
        s = sky.angsep_arcsec(orbit.geo_dir(rI, earth_fn(mjd_I)), u_I)
        best_I = s if best_I is None else min(best_I, s)
    dets = []
    for i in L["ids"]:
        m = D.meta[i]
        dets.append(dict(measid=m[0], exposure=m[1], mjd=m[2], ra=m[3], dec=m[4],
                         mag=D.mag[i], band=D.band[i]))
    out = {k: v for k, v in L.items() if k != "ids"}
    out.update(sep_akari_arcsec=sep_A, min_sep_iras_arcsec=best_I, detections=dets)
    return out


def thermal_table(r_lim):
    rows = []
    for label, flux, lam in (("AKARI_90um", 0.27, 90.0), ("IRAS_100um", 0.52, 100.0)):
        for T in (28.0, 35.0, 40.0, 45.0, 53.0):
            for d in (300.0, 400.0, 500.0, 600.0, 700.0, 900.0, 1200.0):
                D_km = 2.0 * thermal.radius_km(flux, lam, T, d)
                rows.append(dict(flux_band=label, flux_jy=flux, T_K=T, d_au=d,
                                 diameter_km=D_km, diameter_over_neptune=D_km / 49528.0,
                                 r_mag_if_albedo_0p4=thermal.r_mag(D_km, 0.4, d, d),
                                 r_lim=r_lim,
                                 albedo_needed_to_hide=(thermal.albedo_to_hide(D_km, d, d, r_lim)
                                                        if r_lim is not None else None)))
    return rows


def write_csv(path, rows):
    if not rows:
        open(path, "w").close()
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--n-general", type=int, default=N_GENERAL)
    ap.add_argument("--n-corridor", type=int, default=N_CORRIDOR)
    args = ap.parse_args()
    os.makedirs(args.data_dir, exist_ok=True)
    os.makedirs(args.out_dir, exist_ok=True)
    t_start = time.time()

    earth_fn, ephem = make_earth_fn()
    log("ephemeris: " + ephem)
    u_A = sky.radec_to_vec(*AKARI_RADEC)
    anchor = (earth_fn(MJD_AKARI), u_A, sky.mjd_to_year(MJD_AKARI))

    # 1. data
    chip_rows = fetch_chips(args.data_dir)
    exposures = build_exposures(chip_rows, earth_fn)
    log("exposures with chips: %d" % len(exposures))
    meas_rows = fetch_meas(args.data_dir)
    D = build_detections(meas_rows, earth_fn)
    n_meas_rows = len(meas_rows)
    del meas_rows
    log("single-night detections in region: %d" % len(D))
    per_season = defaultdict(lambda: dict(n=0, nights=set(), exposures=set()))
    for i in range(len(D)):
        ps = per_season[D.season[i]]
        ps["n"] += 1
        ps["nights"].add(D.night[i])
        ps["exposures"].add(D.meta[i][1])
    meas_exposures = set(D.meta[i][1] for i in range(len(D)))
    data_summary = dict(
        ephemeris=ephem, n_chip_rows=len(chip_rows), n_exposures=len(exposures),
        n_chip_exposures_matching_meas=sum(1 for ex in exposures if ex.key in meas_exposures),
        n_meas_exposures=len(meas_exposures),
        n_meas_rows=n_meas_rows, n_detections=len(D),
        bands=sorted(set(ex.band for ex in exposures)),
        per_season={str(s): dict(n=v["n"], nights=len(v["nights"]), exposures=len(v["exposures"]))
                    for s, v in sorted(per_season.items())})
    with open(os.path.join(args.out_dir, "data_summary.json"), "w") as f:
        json.dump(data_summary, f, indent=1)

    # 2. kinematics
    krows, ksum = kinematics(anchor, earth_fn, sky.mjd_to_year(MJD_AKARI_JUNE), earth_fn(MJD_AKARI_JUNE))
    write_csv(os.path.join(args.out_dir, "kinematics.csv"), krows)
    log("kinematics: %s" % json.dumps(ksum["scenarios"]))

    # 3. real search
    t0 = time.time()
    real = link.run_search(D, list(range(len(D))), anchor)
    log("real search: %d links, %d tracklets, stats %s (%.0f s)"
        % (len(real["links"]), real["n_tracklets"], real["stats"], time.time() - t0))
    real_links = [describe_link(L, D, anchor, earth_fn) for L in real["links"]]
    with open(os.path.join(args.out_dir, "links_real.json"), "w") as f:
        json.dump(dict(links=real_links, stats=real["stats"], n_tracklets=real["n_tracklets"],
                       strong_tracklets=[dict(t, detections=[D.meta[i] for i in t["ids"]])
                                         for t in real["strong_tracklets"]]), f, indent=1)

    # 4. null (time-shuffled)
    rng = random.Random(SEED)
    Dn = shuffled(D, rng)
    t0 = time.time()
    null = link.run_search(Dn, list(range(len(Dn))), anchor)
    log("null search: %d links (%.0f s)" % (len(null["links"]), time.time() - t0))

    # 5. injections
    tube = TubeIndex(D)
    rng_g = random.Random(SEED + 1)
    gen = run_injections(D, tube, exposures, anchor, "general", args.n_general, rng_g, earth_fn,
                         inject.SOLAR_COLOURS)
    rng_c = random.Random(SEED + 2)
    cor = run_injections(D, tube, exposures, anchor, "corridor", args.n_corridor, rng_c, earth_fn,
                         inject.SOLAR_COLOURS)
    rng_m = random.Random(SEED + 3)
    meth = run_injections(D, tube, exposures, anchor, "general", 100, rng_m, earth_fn,
                          inject.METHANE_COLOURS)
    write_csv(os.path.join(args.out_dir, "recovery_general.csv"), gen)
    write_csv(os.path.join(args.out_dir, "recovery_corridor.csv"), cor)
    write_csv(os.path.join(args.out_dir, "recovery_methane_secondary.csv"), meth)

    # 6. grade
    g = grade.grade(len(D), gen, cor, real["links"], null["links"])
    lim = g["limits"]
    r_lim = lim["corridor_m50"] if lim["corridor_m50"] is not None else lim["general_m50"]
    trows = thermal_table(r_lim)
    write_csv(os.path.join(args.out_dir, "albedo_limits.csv"), trows)
    curve_rows = []
    for name, rows in g["curves"].items():
        for r in rows:
            curve_rows.append(dict(curve=name, lo=r["lo"], hi=r["hi"], n=r["n"], k=r["k"], frac=r["frac"]))
    meth_curve = grade.recovery_curve(meth)
    for r in meth_curve:
        curve_rows.append(dict(curve="methane_secondary", lo=r["lo"], hi=r["hi"], n=r["n"], k=r["k"], frac=r["frac"]))
    write_csv(os.path.join(args.out_dir, "recovery_curve.csv"), curve_rows)
    sel = [r for r in trows if r["flux_band"] == "AKARI_90um" and r["albedo_needed_to_hide"] is not None]
    results = dict(
        project="p9-candidate-des", version="0.1.0",
        question="Is the IRAS-AKARI Planet Nine candidate (Phan et al. 2025) in 2013-2019 DECam data?",
        verdict=g["verdict"], gates=g["gates"], limits=lim, r_lim_used_for_albedo=r_lim,
        albedo_needed_to_hide_max_over_grid=(max(r["albedo_needed_to_hide"] for r in sel) if sel else None),
        albedo_needed_to_hide_min_over_grid=(min(r["albedo_needed_to_hide"] for r in sel) if sel else None),
        kinematics=ksum, data=data_summary,
        real=dict(n_links=len(real["links"]), n_tracklets=real["n_tracklets"], stats=real["stats"],
                  n_strong_single_season=len(real["strong_tracklets"]),
                  links=[{k: v for k, v in L.items() if k != "detections"} for L in real_links]),
        null=dict(n_links=len(null["links"]), n_tracklets=null["n_tracklets"], stats=null["stats"]),
        injections=dict(general=len(gen), corridor=len(cor), methane_secondary=len(meth),
                        methane_secondary_m50=grade.limit_mag(meth_curve, 0.5)),
        runtime_s=time.time() - t_start)
    with open(os.path.join(args.out_dir, "results.json"), "w") as f:
        json.dump(results, f, indent=1)
    log("VERDICT: %s  limits: %s" % (g["verdict"], json.dumps(lim)))


if __name__ == "__main__":
    main()
