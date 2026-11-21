"""Synthetic distant bodies injected into real DECam chip coverage.

Part of p9-candidate-des, MV2 / Munim, Inc. Apache-2.0.
Made with AI agents working in MV2's name.
"""
import math

from .sky import (ARCSEC, DEG, dot, unit, scale, add, tangent_basis, to_plane,
                  from_plane, point_in_quad)
from .orbit import v_escape, bary_point, propagate, geo_dir, solve_two_sightlines

# Colours relative to r (magnitude in band = r + colour).
SOLAR_COLOURS = {"g": 0.44, "r": 0.0, "i": -0.11, "z": -0.14, "Y": -0.16}
# Conservative "methane giant" colours: dark in i, z and Y.
METHANE_COLOURS = {"g": -0.10, "r": 0.0, "i": 0.50, "z": 1.50, "Y": 2.50}

COS_CHIP = math.cos(0.25 * DEG)
COS_EXPOSURE = math.cos(1.3 * DEG)


class Exposure(object):
    def __init__(self, key, mjd, t, band, E):
        self.key = key
        self.mjd = mjd
        self.t = t
        self.band = band
        self.E = E
        self.chips = []          # (centre unit vector, quad of 4 unit vectors, depth95)
        self.centre = None

    def finish(self):
        sx = sum(c[0][0] for c in self.chips)
        sy = sum(c[0][1] for c in self.chips)
        sz = sum(c[0][2] for c in self.chips)
        self.centre = unit((sx, sy, sz))

    def depth_at(self, u):
        """depth95 of the chip containing u, or None if u is not on a chip."""
        if self.centre is None or dot(u, self.centre) < COS_EXPOSURE:
            return None
        for cv, quad, depth in self.chips:
            if dot(u, cv) < COS_CHIP:
                continue
            if point_in_quad(u, quad):
                return depth
        return None


def det_prob(m, m50, width=0.2):
    x = (m - m50) / width
    if x > 50.0:
        return 0.0
    return 1.0 / (1.0 + math.exp(x))


def astrometric_sigma(m, m50):
    return min(1.0, 0.02 + 0.14 * 10.0 ** (0.4 * (m - m50)))


def perturb(u, sigma_arcsec, rng):
    basis = tangent_basis(u)
    dx = rng.gauss(0.0, sigma_arcsec) * ARCSEC
    dy = rng.gauss(0.0, sigma_arcsec) * ARCSEC
    return from_plane(dx, dy, u, basis)


def offset_direction(u, radius_arcsec, rng):
    """Uniform random point within radius_arcsec of u."""
    rr = radius_arcsec * ARCSEC * math.sqrt(rng.random())
    th = 2.0 * math.pi * rng.random()
    return from_plane(rr * math.cos(th), rr * math.sin(th), u, tangent_basis(u))


def sample_general_orbit(rng, anchor, d_lo, d_hi, anchor_offset_arcsec=40.0, vmax_frac=0.95):
    """Bound orbit through (near) the AKARI position at t_A."""
    E_A, u_A, t_A = anchor
    d = rng.uniform(d_lo, d_hi)
    u = offset_direction(u_A, anchor_offset_arcsec, rng)
    r_A = bary_point(E_A, u, d)
    rhat = unit(r_A)
    e, n = tangent_basis(rhat)
    ve = v_escape(d)
    while True:
        f = vmax_frac * math.sqrt(rng.random())
        vr_frac = rng.uniform(-0.3, 0.3)
        if f * f + vr_frac * vr_frac < vmax_frac * vmax_frac:
            break
    ph = 2.0 * math.pi * rng.random()
    vt = f * ve
    v = add(add(scale(e, vt * math.cos(ph)), scale(n, vt * math.sin(ph))), scale(rhat, vr_frac * ve))
    return r_A, v, d


def sample_corridor_orbit(rng, anchor, iras_dir, earth_fn, mjd_window, year_fn,
                          d_lo, d_hi, vr_max=0.2, akari_offset_arcsec=40.0,
                          iras_offset_arcsec=40.0, tries=400):
    """Bound orbit through (near) both the AKARI and the IRAS positions.
    Returns (r_A, v, d, mjd_I) or None if no bound orbit was found."""
    E_A, u_A, t_A = anchor
    for _ in range(tries):
        d = rng.uniform(d_lo, d_hi)
        mjd_I = rng.uniform(mjd_window[0], mjd_window[1])
        vr = rng.uniform(-vr_max, vr_max)
        ua = offset_direction(u_A, akari_offset_arcsec, rng)
        ui = offset_direction(iras_dir, iras_offset_arcsec, rng)
        r_A, v = solve_two_sightlines(E_A, ua, t_A, earth_fn(mjd_I), ui, year_fn(mjd_I), d, vr)
        if math.sqrt(dot(v, v)) < v_escape(d):
            return r_A, v, d, mjd_I
    return None


def track(r_A, v, t_A, exposures):
    """Predicted geocentric direction and chip depth (or None) at each exposure."""
    out = []
    for ex in exposures:
        r, _ = propagate(r_A, v, ex.t - t_A)
        u = geo_dir(r, ex.E)
        out.append((ex, u, ex.depth_at(u)))
    return out


def coverage(tr, night_fn, season_fn):
    """Seasons -> set of nights on which the track lands on a chip."""
    cov = {}
    for ex, _u, depth in tr:
        if depth is None:
            continue
        cov.setdefault(season_fn(ex.mjd), set()).add(night_fn(ex.mjd))
    return cov


def is_covered(cov, min_nights=2, min_seasons=2):
    return sum(1 for s in cov.values() if len(s) >= min_nights) >= min_seasons


def synth_detections(tr, mag_r, colours, rng):
    """Detections the survey would have recorded for a body of magnitude mag_r."""
    out = []
    for ex, u, depth in tr:
        if depth is None:
            continue
        col = colours.get(ex.band)
        if col is None:
            continue
        m = mag_r + col
        if rng.random() > det_prob(m, depth):
            continue
        out.append((ex, perturb(u, astrometric_sigma(m, depth), rng), m))
    return out
