#!/usr/bin/env python3
"""p9-candidate-des, part 2: are the two AKARI-only Planet Nine candidates of
Chen et al. (2025) in the public 2013-2019 DECam detections?

MV2 / Munim, Inc. Apache-2.0. Made with AI agents working in MV2's name.

The search, null control, injection-recovery and grading are the published
v0.1.0 code (p9/ and job.py, commit 1c67298) used unchanged. Only the anchor
changes: each candidate's AKARI position and date replace the IRAS-AKARI pair
of part 1. With a single AKARI epoch there is no IRAS corridor, so only the
"general" injection family is used. Rules: PREREGISTRATION-akari-only.md.

Usage: python job_chen.py --candidate J0250 --data-dir /data --out-dir /out
"""
import argparse
import datetime
import json
import math
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def _find_base():
    for cand in (HERE, os.path.join(HERE, "base")):
        if os.path.isdir(os.path.join(cand, "p9")) and os.path.exists(os.path.join(cand, "job.py")):
            return cand
    raise RuntimeError("p9 package not found; run python fetch_p9.py first")


BASE_DIR = _find_base()
if BASE_DIR not in sys.path:
    sys.path.insert(0, BASE_DIR)

import job as base  # noqa: E402  (p9-candidate-des v0.1.0 job, used unchanged)
from p9 import sky, orbit, link, inject, thermal, grade  # noqa: E402

# Chen et al. 2025 (PASA; arXiv:2506.12854), Table 2. Positions J2000 (deg),
# error ellipse 3.5" x 2.3"; two 90 um detections within 24 h on the date given.
CANDIDATES = {
    "J0250": dict(name="FISSSDL J0250422-150114", ra=42.676, dec=-15.021,
                  date="2007-07-28", flux_jy=(0.61, 1.62)),
    "J0301": dict(name="FISSSDL J0301112-164240", ra=45.297, dec=-16.711,
                  date="2006-07-30", flux_jy=(1.27, 0.51)),
}
SEED_OFFSET = {"J0250": 100, "J0301": 200}
N_GENERAL = 300
N_METHANE = 100
REACH_D = (300.0, 400.0, 500.0, 600.0, 700.0, 900.0, 1200.0)
T_GRID = (28.0, 35.0, 40.0, 45.0, 53.0)
D_GRID = (300.0, 400.0, 500.0, 600.0, 700.0, 900.0, 1200.0)
MJD_END = 58500.0   # end of the last DECam season in NSC DR2 (2019-01)


def log(msg):
    print("[%s] %s" % (time.strftime("%H:%M:%S"), msg), flush=True)


def date_to_mjd(s):
    """Mid-day (12h UT) MJD of an ISO date: the scan time within the day is not
    published, and half a day of Earth motion moves the parallax-free anchor by
    less than 6 arcsec at 300 au (well inside the 60 arcsec anchor tolerance)."""
    y, m, d = (int(x) for x in s.split("-"))
    return float(datetime.date(y, m, d).toordinal() - datetime.date(1858, 11, 17).toordinal()) + 0.5


def configure(cand_key):
    """Point the unchanged v0.1.0 job functions at one candidate."""
    c = CANDIDATES[cand_key]
    base.AKARI_RADEC = (c["ra"], c["dec"])
    base.MJD_AKARI = date_to_mjd(c["date"])
    return c


def reach_rows(t_A, t_end, search_radius_deg, ds=REACH_D):
    """How far (deg) a body that sat at the anchor at t_A can be at t_end:
    circular or escape tangential speed plus a full 1 au parallax."""
    rows = []
    dt = t_end - t_A
    for d in ds:
        par = 1.0 / d
        circ = (orbit.v_circular(d) / d * dt + par) / sky.DEG
        esc = (orbit.v_escape(d) / d * dt + par) / sky.DEG
        rows.append(dict(d_au=d, dt_yr=dt, circular_deg=circ, escape_deg=esc,
                         search_radius_deg=search_radius_deg,
                         circular_inside=bool(circ <= search_radius_deg),
                         escape_inside=bool(esc <= search_radius_deg)))
    return rows


def thermal_rows(cand, r_lims):
    """Diameter, r magnitude at albedo 0.4, and the albedo needed to stay
    fainter than each limit, for the smaller and the mean per-scan flux."""
    f = cand["flux_jy"]
    fluxes = (("min_scan", min(f)), ("mean_scan", sum(f) / len(f)))
    rows = []
    for label, flux in fluxes:
        for T in T_GRID:
            for d in D_GRID:
                D_km = 2.0 * thermal.radius_km(flux, 90.0, T, d)
                row = dict(flux_case=label, flux_jy=flux, T_K=T, d_au=d, diameter_km=D_km,
                           diameter_over_neptune=D_km / 49528.0,
                           r_mag_if_albedo_0p4=thermal.r_mag(D_km, 0.4, d, d))
                for name, lim in r_lims:
                    row["albedo_to_hide_" + name] = (thermal.albedo_to_hide(D_km, d, d, lim)
                                                     if lim is not None else None)
                rows.append(row)
    return rows


def describe_link(L, D, anchor):
    E_A, u_A, t_A = anchor
    rA, _ = orbit.propagate(tuple(L["r0"]), tuple(L["v0"]), t_A - L["t0"])
    sep_A = sky.angsep_arcsec(orbit.geo_dir(rA, E_A), u_A)
    dets = []
    for i in L["ids"]:
        m = D.meta[i]
        dets.append(dict(measid=m[0], exposure=m[1], mjd=m[2], ra=m[3], dec=m[4],
                         mag=D.mag[i], band=D.band[i]))
    out = {k: v for k, v in L.items() if k != "ids"}
    out.update(sep_akari_arcsec=sep_A, detections=dets)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", required=True, choices=sorted(CANDIDATES))
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--n-general", type=int, default=N_GENERAL)
    args = ap.parse_args()
    key = args.candidate
    cand = configure(key)
    data_dir = os.path.join(args.data_dir, key)
    out_dir = os.path.join(args.out_dir, key)
    os.makedirs(data_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)
    t_start = time.time()
    log("candidate %s %s at (%.3f, %.3f), MJD %.1f"
        % (key, cand["name"], cand["ra"], cand["dec"], base.MJD_AKARI))

    earth_fn, ephem = base.make_earth_fn()
    log("ephemeris: " + ephem)
    u_A = sky.radec_to_vec(*base.AKARI_RADEC)
    t_A = sky.mjd_to_year(base.MJD_AKARI)
    anchor = (earth_fn(base.MJD_AKARI), u_A, t_A)

    # 1. data (same queries as part 1, centred on this candidate)
    chip_rows = base.fetch_chips(data_dir)
    exposures = base.build_exposures(chip_rows, earth_fn)
    log("exposures with chips: %d" % len(exposures))
    meas_rows = base.fetch_meas(data_dir)
    D = base.build_detections(meas_rows, earth_fn)
    n_meas_rows = len(meas_rows)
    del meas_rows
    log("single-night detections in region: %d" % len(D))
    per_season = {}
    for i in range(len(D)):
        ps = per_season.setdefault(D.season[i], dict(n=0, nights=set(), exposures=set()))
        ps["n"] += 1
        ps["nights"].add(D.night[i])
        ps["exposures"].add(D.meta[i][1])
    meas_exposures = set(D.meta[i][1] for i in range(len(D)))
    data_summary = dict(
        ephemeris=ephem, n_chip_rows=len(chip_rows), n_exposures=len(exposures),
        n_chip_exposures_matching_meas=sum(1 for ex in exposures if ex.key in meas_exposures),
        n_meas_exposures=len(meas_exposures), n_meas_rows=n_meas_rows, n_detections=len(D),
        bands=sorted(set(ex.band for ex in exposures)),
        per_season={str(s): dict(n=v["n"], nights=len(v["nights"]), exposures=len(v["exposures"]))
                    for s, v in sorted(per_season.items())})
    with open(os.path.join(out_dir, "data_summary.json"), "w") as f:
        json.dump(data_summary, f, indent=1)

    # 2. reach of the search region
    reach = reach_rows(t_A, sky.mjd_to_year(MJD_END), base.REGION_RADIUS_DEG)
    base.write_csv(os.path.join(out_dir, "reach.csv"), reach)

    # 3. real search
    t0 = time.time()
    real = link.run_search(D, list(range(len(D))), anchor)
    log("real search: %d links, %d tracklets, stats %s (%.0f s)"
        % (len(real["links"]), real["n_tracklets"], real["stats"], time.time() - t0))
    real_links = [describe_link(L, D, anchor) for L in real["links"]]
    with open(os.path.join(out_dir, "links_real.json"), "w") as f:
        json.dump(dict(links=real_links, stats=real["stats"], n_tracklets=real["n_tracklets"],
                       strong_tracklets=[dict(t, detections=[D.meta[i] for i in t["ids"]])
                                         for t in real["strong_tracklets"]]), f, indent=1)

    # 4. null (time-shuffled)
    seed = base.SEED + SEED_OFFSET[key]
    Dn = base.shuffled(D, random.Random(seed))
    t0 = time.time()
    null = link.run_search(Dn, list(range(len(Dn))), anchor)
    log("null search: %d links (%.0f s)" % (len(null["links"]), time.time() - t0))
    del Dn

    # 5. injections (general family; no IRAS corridor for an AKARI-only candidate)
    tube = base.TubeIndex(D)
    gen = base.run_injections(D, tube, exposures, anchor, "general", args.n_general,
                              random.Random(seed + 1), earth_fn, inject.SOLAR_COLOURS)
    meth = base.run_injections(D, tube, exposures, anchor, "general", N_METHANE,
                               random.Random(seed + 3), earth_fn, inject.METHANE_COLOURS)
    base.write_csv(os.path.join(out_dir, "recovery_general.csv"), gen)
    base.write_csv(os.path.join(out_dir, "recovery_methane_secondary.csv"), meth)

    # 6. grade
    g = grade.grade(len(D), gen, [], real["links"], null["links"])
    lim = g["limits"]
    r_lims = (("general_m50", lim["general_m50"]), ("covered_m50", lim["general_covered_m50"]))
    trows = thermal_rows(cand, r_lims)
    base.write_csv(os.path.join(out_dir, "albedo_limits.csv"), trows)
    curve_rows = []
    for name, rows in g["curves"].items():
        for r in rows:
            curve_rows.append(dict(curve=name, lo=r["lo"], hi=r["hi"], n=r["n"], k=r["k"], frac=r["frac"]))
    meth_curve = grade.recovery_curve(meth)
    for r in meth_curve:
        curve_rows.append(dict(curve="methane_secondary", lo=r["lo"], hi=r["hi"], n=r["n"],
                               k=r["k"], frac=r["frac"]))
    base.write_csv(os.path.join(out_dir, "recovery_curve.csv"), curve_rows)

    def albedo_range(col):
        vals = [r[col] for r in trows if r["flux_case"] == "min_scan" and r[col] is not None]
        return (min(vals), max(vals)) if vals else (None, None)

    a_lo, a_hi = albedo_range("albedo_to_hide_general_m50")
    c_lo, c_hi = albedo_range("albedo_to_hide_covered_m50")
    results = dict(
        project="p9-candidate-des", part="2 (AKARI-only candidates, Chen et al. 2025)",
        version="0.2.0", candidate=key, candidate_name=cand["name"],
        anchor=dict(ra=cand["ra"], dec=cand["dec"], date=cand["date"], mjd=base.MJD_AKARI),
        question="Is %s (Chen et al. 2025) in 2013-2019 DECam data?" % cand["name"],
        verdict=g["verdict"], gates=g["gates"], limits=lim,
        albedo_to_hide_primary=dict(r_lim=lim["general_m50"], min_over_grid=a_lo, max_over_grid=a_hi),
        albedo_to_hide_if_covered=dict(r_lim=lim["general_covered_m50"], min_over_grid=c_lo,
                                       max_over_grid=c_hi),
        reach=reach, data=data_summary,
        real=dict(n_links=len(real["links"]), n_tracklets=real["n_tracklets"], stats=real["stats"],
                  n_strong_single_season=len(real["strong_tracklets"]),
                  links=[{k: v for k, v in L.items() if k != "detections"} for L in real_links]),
        null=dict(n_links=len(null["links"]), n_tracklets=null["n_tracklets"], stats=null["stats"]),
        injections=dict(general=len(gen), methane_secondary=len(meth),
                        methane_secondary_m50=grade.limit_mag(meth_curve, 0.5)),
        base_code="p9-candidate-des v0.1.0 (commit 1c67298), unchanged",
        runtime_s=time.time() - t_start)
    with open(os.path.join(out_dir, "results.json"), "w") as f:
        json.dump(results, f, indent=1)
    log("VERDICT %s: %s  limits: %s" % (key, g["verdict"], json.dumps(lim)))


if __name__ == "__main__":
    main()
