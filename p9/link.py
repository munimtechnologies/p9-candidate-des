"""AKARI-anchored search for slow, distant movers in single-epoch detections.

Part of p9-candidate-des, MV2 / Munim, Inc. Apache-2.0.
Made with AI agents working in MV2's name.

Idea. A body that was at the AKARI position at the AKARI epoch t_A and sits at
barycentric distance d moves, once Earth's parallax is removed for that d,
almost uniformly on the sky. For each trial distance d (grid uniform in 1/d)
every detection i is mapped to its parallax-free direction b_i and to the
angular rate w_i = (b_i - b_A(d)) / (t_i - t_A) it would need. Detections of
one body share w; noise does not. Per season we hash w, fit straight-line
"tracklets" to dense cells, pair tracklets of different seasons with matching
w, then fit a full two-body orbit (6 parameters) and attribute every other
detection that lies within 1 arcsec of the orbit's prediction.
"""
import bisect
import math
from collections import defaultdict

from .sky import (ARCSEC, add, scale, sub, dot, norm, unit, cross, tangent_basis,
                  to_plane, from_plane, season_ref_year)
from .orbit import v_escape, bary_dir, propagate
from .lm import levenberg_marquardt

DEFAULTS = dict(
    d_min=300.0, d_max=1200.0, dinv_step=4.85e-6,
    anchor_tol_arcsec=60.0, cell_arcsec=4.0,
    seed_min_dets=3, seed_min_nights=2, max_group=60,
    inlier_arcsec=1.0, tracklet_rms_arcsec=0.5, rate_slack_arcsec_per_yr=3.0,
    pair_cell_arcsec_per_yr=10.0, pair_extra_arcsec=8.0, max_pairs=50000,
    prefilter_rms_arcsec=3.0, attr_arcsec=1.0, attr_rounds=3,
    link_rms_arcsec=0.5, link_max_arcsec=1.2,
    link_min_dets=8, link_min_nights=5, link_min_seasons=2,
    speed_factor=1.1, d_fit_min=300.0, d_fit_max=2000.0,
    vr_prior_auyr=0.3, season_ref_frac=0.35,
    strong_min_nights=4, strong_rms_arcsec=0.35,
)


class Detections(object):
    """Column store of detections. t in Julian years since J2000, u = unit
    geocentric direction, E = observer (Earth) position in au."""

    def __init__(self):
        self.t = []
        self.night = []
        self.season = []
        self.u = []
        self.E = []
        self.mag = []
        self.band = []
        self.meta = []

    def add(self, t, night, season, u, E, mag=float("nan"), band="", meta=None):
        self.t.append(t)
        self.night.append(night)
        self.season.append(season)
        self.u.append(u)
        self.E.append(E)
        self.mag.append(mag)
        self.band.append(band)
        self.meta.append(meta)
        return len(self.t) - 1

    def __len__(self):
        return len(self.t)


def config(overrides=None):
    c = dict(DEFAULTS)
    if overrides:
        c.update(overrides)
    return c


def d_grid(c):
    inv_hi = 1.0 / c["d_min"]
    inv_lo = 1.0 / c["d_max"]
    n = max(1, int(math.ceil((inv_hi - inv_lo) / c["dinv_step"])))
    return [1.0 / (inv_lo + k * (inv_hi - inv_lo) / n) for k in range(n + 1)]


def relevance_radius(d, dt, c):
    """Largest geocentric angle (rad) from the AKARI position a body at
    distance d can reach dt years after t_A (bound speed, parallax, slack)."""
    return (v_escape(d) / d * c["speed_factor"] * dt + 2.2 / d
            + (c["anchor_tol_arcsec"] + 30.0) * ARCSEC)


def max_relevant_d(sep, dt, c):
    lo, hi = c["d_min"], c["d_max"]
    if relevance_radius(hi, dt, c) >= sep:
        return hi
    if relevance_radius(lo, dt, c) < sep:
        return 0.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if relevance_radius(mid, dt, c) >= sep:
            lo = mid
        else:
            hi = mid
    return lo


def _line_fit(ts, xs, ys):
    n = len(ts)
    if n < 2:
        return None
    tm = sum(ts) / n
    stt = sum((t - tm) ** 2 for t in ts)
    if stt <= 0.0:
        return None
    xm = sum(xs) / n
    ym = sum(ys) / n
    vx = sum((t - tm) * x for t, x in zip(ts, xs)) / stt
    vy = sum((t - tm) * y for t, y in zip(ts, ys)) / stt
    return (tm, xm, ym, vx, vy)


def _resid(fit, t, x, y):
    tm, x0, y0, vx, vy = fit
    return math.hypot(x - (x0 + vx * (t - tm)), y - (y0 + vy * (t - tm)))


def _rms(fit, ts, xs, ys):
    n = len(ts)
    return math.sqrt(sum(_resid(fit, t, x, y) ** 2 for t, x, y in zip(ts, xs, ys)) / n)


def fit_tracklet(group, pts, D, wmax, c, Ds):
    """Robust straight-line fit to one season's candidate group.
    pts[i] = (x, y, wx, wy) in the tangent plane at b_A(d) (radians).
    Ds = season reference time minus t_A (years), used for the rate check."""
    tol = c["inlier_arcsec"] * ARCSEC
    best = None
    g = group
    for a in range(len(g)):
        ia = g[a]
        xa, ya = pts[ia][0], pts[ia][1]
        for b in range(a + 1, len(g)):
            ib = g[b]
            if D.night[ia] == D.night[ib]:
                continue
            dt = D.t[ib] - D.t[ia]
            if dt == 0.0:
                continue
            vx = (pts[ib][0] - xa) / dt
            vy = (pts[ib][1] - ya) / dt
            if math.hypot(vx, vy) > wmax + 2.0 * ARCSEC / abs(dt):
                continue
            inl = []
            ss = 0.0
            for k in g:
                tk = D.t[k] - D.t[ia]
                r = math.hypot(pts[k][0] - (xa + vx * tk), pts[k][1] - (ya + vy * tk))
                if r <= tol:
                    inl.append(k)
                    ss += r * r
            key = (len(inl), -ss)
            if best is None or key > best[0]:
                best = (key, inl)
    if best is None:
        return None
    inl = best[1]
    fit = None
    for _ in range(3):
        fit = _line_fit([D.t[k] for k in inl], [pts[k][0] for k in inl], [pts[k][1] for k in inl])
        if fit is None:
            return None
        new = [k for k in g if _resid(fit, D.t[k], pts[k][0], pts[k][1]) <= tol]
        if set(new) == set(inl):
            break
        inl = new
        if len(inl) < 2:
            return None
    fit = _line_fit([D.t[k] for k in inl], [pts[k][0] for k in inl], [pts[k][1] for k in inl])
    if fit is None:
        return None
    nights = set(D.night[k] for k in inl)
    if len(inl) < c["seed_min_dets"] or len(nights) < c["seed_min_nights"]:
        return None
    rms = _rms(fit, [D.t[k] for k in inl], [pts[k][0] for k in inl], [pts[k][1] for k in inl])
    if rms > c["tracklet_rms_arcsec"] * ARCSEC:
        return None
    wx = sum(pts[k][2] for k in inl) / len(inl)
    wy = sum(pts[k][3] for k in inl) / len(inl)
    # A real body's in-season rate equals its anchor-implied rate up to the
    # anchor error (anchor_tol / Ds), grid slack and measurement noise.
    span = max(D.t[k] for k in inl) - min(D.t[k] for k in inl)
    rate_tol = ((c["anchor_tol_arcsec"] / Ds + c["rate_slack_arcsec_per_yr"]) * ARCSEC
                + 0.6 * ARCSEC / max(span, 1e-3))
    if math.hypot(fit[3] - wx, fit[4] - wy) > rate_tol:
        return None
    return dict(ids=tuple(sorted(inl)), rms=rms / ARCSEC, nights=len(nights), w=(wx, wy))


def season_tracklets_for_d(D, active, d, anchor, c, stats):
    E_A, u_A, t_A = anchor
    bA = bary_dir(E_A, u_A, d)
    basis = tangent_basis(bA)
    wmax = v_escape(d) / d * c["speed_factor"]
    tol = c["anchor_tol_arcsec"] * ARCSEC
    cell = c["cell_arcsec"] * ARCSEC
    cells = defaultdict(list)
    pts = {}
    sref = {}
    for i in active:
        b = bary_dir(D.E[i], D.u[i], d)
        if dot(b, bA) <= 0.5:
            continue
        x, y = to_plane(b, bA, basis)
        dt = D.t[i] - t_A
        if dt <= 0.0:
            continue
        wx = x / dt
        wy = y / dt
        if math.hypot(wx, wy) > wmax + tol / dt:
            continue
        s = D.season[i]
        Ds = sref.get(s)
        if Ds is None:
            Ds = season_ref_year(s, c["season_ref_frac"]) - t_A
            sref[s] = Ds
        cells[(s, int(math.floor(wx * Ds / cell)), int(math.floor(wy * Ds / cell)))].append(i)
        pts[i] = (x, y, wx, wy)
    out = []
    seen = set()
    for (s, a, b_), _members in cells.items():
        group = []
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                m = cells.get((s, a + da, b_ + db))
                if m:
                    group.extend(m)
        if len(group) < c["seed_min_dets"]:
            continue
        nights = set(D.night[k] for k in group)
        if len(nights) < c["seed_min_nights"]:
            continue
        if len(group) > c["max_group"]:
            stats["overcrowded"] += 1
            continue
        fs = frozenset(group)
        if fs in seen:
            continue
        seen.add(fs)
        stats["groups"] += 1
        tr = fit_tracklet(group, pts, D, wmax, c, sref[s])
        if tr is not None:
            tr["d"] = d
            tr["season"] = s
            out.append(tr)
    return out


def _collect_pairs(trs, d, t_A, c, pairs, stats):
    if len(trs) < 2:
        return
    cw = c["pair_cell_arcsec_per_yr"] * ARCSEC
    H = defaultdict(list)
    keys = []
    for k, tr in enumerate(trs):
        key = (int(math.floor(tr["w"][0] / cw)), int(math.floor(tr["w"][1] / cw)))
        keys.append(key)
        H[key].append(k)
    for k, tr in enumerate(trs):
        a, b = keys[k]
        D1 = season_ref_year(tr["season"], c["season_ref_frac"]) - t_A
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                for m in H.get((a + da, b + db), ()):
                    if m <= k:
                        continue
                    t2 = trs[m]
                    if t2["season"] == tr["season"]:
                        continue
                    D2 = season_ref_year(t2["season"], c["season_ref_frac"]) - t_A
                    tol = (c["anchor_tol_arcsec"] * abs(1.0 / D1 - 1.0 / D2)
                           + c["pair_extra_arcsec"] / min(D1, D2)) * ARCSEC
                    if math.hypot(tr["w"][0] - t2["w"][0], tr["w"][1] - t2["w"][1]) > tol:
                        continue
                    key = tuple(sorted(set(tr["ids"]) | set(t2["ids"])))
                    ent = pairs.get(key)
                    if ent is None:
                        if len(pairs) >= c["max_pairs"]:
                            stats["pairs_truncated"] += 1
                            continue
                        pairs[key] = [d]
                        stats["pair_candidates"] += 1
                    else:
                        ent.append(d)


def linear_prefilter(D, ids, d_values):
    """Best straight-line fit of parallax-free positions over trial distances.
    Returns (rms_rad, d, cdir, basis, line) or None."""
    best = None
    ts = [D.t[i] for i in ids]
    for d in d_values:
        bs = [bary_dir(D.E[i], D.u[i], d) for i in ids]
        cdir = unit((sum(b[0] for b in bs), sum(b[1] for b in bs), sum(b[2] for b in bs)))
        basis = tangent_basis(cdir)
        xy = [to_plane(b, cdir, basis) for b in bs]
        xs = [p[0] for p in xy]
        ys = [p[1] for p in xy]
        line = _line_fit(ts, xs, ys)
        if line is None:
            continue
        rms = _rms(line, ts, xs, ys)
        if best is None or rms < best[0]:
            best = (rms, d, cdir, basis, line)
    return best


def state_from_params(p, cdir, basis):
    xi, eta, d0, wx, wy, vr = p
    e_c, n_c = basis
    dirc = from_plane(xi * ARCSEC, eta * ARCSEC, cdir, basis)
    r0 = scale(dirc, d0)
    v0 = add(add(scale(e_c, d0 * wx * ARCSEC), scale(n_c, d0 * wy * ARCSEC)), scale(dirc, vr))
    return r0, v0


def fit_full(D, ids, p0, t0, cdir, basis, c, max_iter=30):
    """Two-body orbit fit (6 parameters) to the detections `ids`."""
    obs = [(D.t[i] - t0, D.E[i], D.u[i], tangent_basis(D.u[i])) for i in ids]
    n = len(obs)
    vr_sig = c["vr_prior_auyr"]

    def fun(p):
        if p[2] < 10.0:
            return [1e6] * (2 * n + 1)
        r0, v0 = state_from_params(p, cdir, basis)
        res = []
        for tau, E, uo, bo in obs:
            r, _ = propagate(r0, v0, tau)
            um = unit(sub(r, E))
            x, y = to_plane(um, uo, bo)
            res.append(x / ARCSEC)
            res.append(y / ARCSEC)
        res.append(p[5] / vr_sig)
        return res

    steps = [0.01, 0.01, 0.1, 0.01, 0.01, 0.01]
    p, r, _cost, JTJ = levenberg_marquardt(fun, p0, steps, max_iter=max_iter)
    rad = [math.hypot(r[2 * k], r[2 * k + 1]) for k in range(n)]
    rms = math.sqrt(sum(x * x for x in rad) / n) if n else float("inf")
    r0, v0 = state_from_params(p, cdir, basis)
    d0 = norm(r0)
    return dict(p=p, t0=t0, cdir=cdir, basis=basis, r0=r0, v0=v0, d=d0,
                speed=norm(v0), vesc=v_escape(d0), rms=rms,
                max=max(rad) if rad else float("inf"), resid=rad, JTJ=JTJ)


def attribute(D, by_time, fit, c):
    tol = c["attr_arcsec"] * ARCSEC
    out = []
    for t, members in by_time.items():
        r, _ = propagate(fit["r0"], fit["v0"], t - fit["t0"])
        um = unit(sub(r, D.E[members[0]]))
        for i in members:
            if norm(sub(D.u[i], um)) <= tol:
                out.append(i)
    return sorted(out)


def accept_link(fit, D, ids, c):
    nights = set(D.night[i] for i in ids)
    seasons = set(D.season[i] for i in ids)
    return (len(ids) >= c["link_min_dets"] and len(nights) >= c["link_min_nights"]
            and len(seasons) >= c["link_min_seasons"]
            and fit["rms"] <= c["link_rms_arcsec"] and fit["max"] <= c["link_max_arcsec"]
            and c["d_fit_min"] <= fit["d"] <= c["d_fit_max"]
            and fit["speed"] <= c["speed_factor"] * fit["vesc"])


def _link_pairs(D, idxs, pairs, c, stats):
    by_time = defaultdict(list)
    for i in idxs:
        by_time[D.t[i]].append(i)
    links = []
    absorbed = []
    for key in sorted(pairs, key=lambda k: (-len(k), k)):
        ids = list(key)
        sk = set(ids)
        if any(sk <= s for s in absorbed):
            continue
        ds = sorted(set(pairs[key]))
        if len(ds) > 25:
            ds = [ds[int(j * (len(ds) - 1) / 24)] for j in range(25)]
        pf = linear_prefilter(D, ids, ds)
        if pf is None or pf[0] > c["prefilter_rms_arcsec"] * ARCSEC:
            continue
        stats["prefilter_pass"] += 1
        rms0, d0, cdir, basis, line = pf
        tm, x0, y0, vx, vy = line
        p0 = [x0 / ARCSEC, y0 / ARCSEC, d0, vx / ARCSEC, vy / ARCSEC, 0.0]
        fit = fit_full(D, ids, p0, tm, cdir, basis, c)
        stats["lm_fits"] += 1
        if fit["rms"] > 3.0 * c["link_rms_arcsec"]:
            continue
        for _ in range(c["attr_rounds"]):
            new_ids = attribute(D, by_time, fit, c)
            if len(new_ids) < 2 or set(new_ids) == set(ids):
                break
            ids = new_ids
            fit = fit_full(D, ids, fit["p"], fit["t0"], fit["cdir"], fit["basis"], c)
            stats["lm_fits"] += 1
        if accept_link(fit, D, ids, c):
            absorbed.append(set(ids))
            links.append(dict(
                ids=list(ids), n=len(ids),
                nights=len(set(D.night[i] for i in ids)),
                seasons=sorted(set(D.season[i] for i in ids)),
                rms_arcsec=fit["rms"], max_arcsec=fit["max"], d_au=fit["d"],
                speed_auyr=fit["speed"], speed_over_vesc=fit["speed"] / fit["vesc"],
                t0=fit["t0"], r0=list(fit["r0"]), v0=list(fit["v0"]), p=list(fit["p"])))
    links.sort(key=lambda L: (-L["n"], L["rms_arcsec"]))
    final = []
    for L in links:
        s = set(L["ids"])
        if any(len(s & set(F["ids"])) * 2 >= len(s) for F in final):
            continue
        final.append(L)
    return final


def run_search(D, idxs, anchor, overrides=None):
    c = config(overrides)
    E_A, u_A, t_A = anchor
    stats = dict(groups=0, overcrowded=0, tracklets_raw=0, pair_candidates=0,
                 pairs_truncated=0, prefilter_pass=0, lm_fits=0, relevant=0)
    dm = {}
    for i in idxs:
        dt = D.t[i] - t_A
        if dt <= 0.0:
            continue
        sep = math.atan2(norm(cross(D.u[i], u_A)), dot(D.u[i], u_A))
        m = max_relevant_d(sep, dt, c)
        if m > 0.0:
            dm[i] = m
    stats["relevant"] = len(dm)
    order = sorted(dm, key=lambda i: -dm[i])
    negs = [-dm[i] for i in order]
    tracklets = {}
    pairs = {}
    for d in d_grid(c):
        n_act = bisect.bisect_right(negs, -d)
        active = order[:n_act]
        trs = season_tracklets_for_d(D, active, d, anchor, c, stats)
        stats["tracklets_raw"] += len(trs)
        for tr in trs:
            key = tr["ids"]
            old = tracklets.get(key)
            if old is None:
                tracklets[key] = dict(tr, d_lo=d, d_hi=d)
            else:
                old["d_lo"] = min(old["d_lo"], d)
                old["d_hi"] = max(old["d_hi"], d)
                if tr["rms"] < old["rms"]:
                    old["rms"] = tr["rms"]
                    old["d"] = d
        _collect_pairs(trs, d, t_A, c, pairs, stats)
    links = _link_pairs(D, list(dm.keys()), pairs, c, stats)
    strong = [dict(ids=list(tr["ids"]), season=tr["season"], nights=tr["nights"],
                   rms_arcsec=tr["rms"], d_lo=tr["d_lo"], d_hi=tr["d_hi"])
              for tr in tracklets.values()
              if tr["nights"] >= c["strong_min_nights"] and tr["rms"] <= c["strong_rms_arcsec"]]
    return dict(stats=stats, n_tracklets=len(tracklets), links=links, strong_tracklets=strong)
