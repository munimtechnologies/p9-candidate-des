"""Sky geometry helpers (pure Python standard library).

Part of p9-candidate-des, MV2 / Munim, Inc. Apache-2.0.
Made with AI agents working in MV2's name.

Conventions: unit vectors are 3-tuples in the ICRS / J2000 equatorial frame,
distances in au, times in Julian years since J2000 (see mjd_to_year).
"""
import math

DEG = math.pi / 180.0
ARCSEC = DEG / 3600.0
DAYS_PER_YEAR = 365.25
MJD_J2000 = 51544.5
OBLIQUITY_J2000_DEG = 23.4392911


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def scale(a, s):
    return (a[0] * s, a[1] * s, a[2] * s)


def norm(a):
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def unit(a):
    n = norm(a)
    return (a[0] / n, a[1] / n, a[2] / n)


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def radec_to_vec(ra_deg, dec_deg):
    r = ra_deg * DEG
    d = dec_deg * DEG
    cd = math.cos(d)
    return (cd * math.cos(r), cd * math.sin(r), math.sin(d))


def vec_to_radec(v):
    x, y, z = v
    n = math.sqrt(x * x + y * y + z * z)
    ra = (math.atan2(y, x) / DEG) % 360.0
    dec = math.asin(max(-1.0, min(1.0, z / n))) / DEG
    return ra, dec


def angsep_arcsec(u, v):
    """Angle between two (not necessarily unit) vectors, in arcsec."""
    return math.atan2(norm(cross(u, v)), dot(u, v)) / ARCSEC


def tangent_basis(ref):
    """East and north unit vectors of the tangent plane at unit vector ref."""
    x, y, _ = ref
    h = math.hypot(x, y)
    if h < 1e-12:
        e = (0.0, 1.0, 0.0)
    else:
        e = (-y / h, x / h, 0.0)
    n = cross(ref, e)
    return e, n


def to_plane(v, ref, basis):
    """Gnomonic coordinates (radians) of direction v on the plane tangent at ref."""
    e, n = basis
    w = dot(v, ref)
    return dot(v, e) / w, dot(v, n) / w


def from_plane(xi, eta, ref, basis):
    """Inverse of to_plane: unit vector for gnomonic coordinates (radians)."""
    e, n = basis
    v = (ref[0] + xi * e[0] + eta * n[0],
         ref[1] + xi * e[1] + eta * n[1],
         ref[2] + xi * e[2] + eta * n[2])
    return unit(v)


def mjd_to_year(mjd):
    """Julian years since J2000.0 (MJD 51544.5)."""
    return (mjd - MJD_J2000) / DAYS_PER_YEAR


def year_to_mjd(t):
    return MJD_J2000 + t * DAYS_PER_YEAR


def night_id(mjd):
    """Local night label at CTIO (local noon is about 16:43 UT)."""
    return int(math.floor(mjd - 0.697))


def season_id(mjd):
    """Observing season labelled by the year of the 1 July that starts it."""
    return 2000 + int(math.floor((mjd - 51726.0) / DAYS_PER_YEAR))


def season_ref_year(season, frac=0.35):
    """Reference time (Julian years since J2000) a fraction `frac` into a season."""
    mjd = 51726.0 + DAYS_PER_YEAR * (season - 2000) + frac * DAYS_PER_YEAR
    return mjd_to_year(mjd)


def earth_helio_lowprec(mjd):
    """Low-precision heliocentric Earth position (au), J2000 equatorial frame.

    Astronomical Almanac low-precision solar coordinates (about 0.01 deg),
    with the longitude referred back to the J2000 equinox. Used in tests and
    as a fallback only; job.py uses astropy's barycentric ephemeris.
    """
    n = mjd - MJD_J2000
    L = 280.460 + 0.9856474 * n
    g = (357.528 + 0.9856003 * n) * DEG
    lam = L + 1.915 * math.sin(g) + 0.020 * math.sin(2.0 * g)
    lam -= 1.396971 * (n / 36525.0)          # precession in longitude to J2000
    lam *= DEG
    R = 1.00014 - 0.01671 * math.cos(g) - 0.00014 * math.cos(2.0 * g)
    eps = OBLIQUITY_J2000_DEG * DEG
    sun = (R * math.cos(lam),
           R * math.cos(eps) * math.sin(lam),
           R * math.sin(eps) * math.sin(lam))
    return (-sun[0], -sun[1], -sun[2])


def point_in_quad(v, quad):
    """True if unit vector v lies inside the sky quadrilateral `quad`
    (four unit vectors, any order; the quad is assumed convex)."""
    c = unit((quad[0][0] + quad[1][0] + quad[2][0] + quad[3][0],
              quad[0][1] + quad[1][1] + quad[2][1] + quad[3][1],
              quad[0][2] + quad[1][2] + quad[2][2] + quad[3][2]))
    if dot(v, c) <= 0.0:
        return False
    basis = tangent_basis(c)
    pts = [to_plane(q, c, basis) for q in quad]
    cx = sum(p[0] for p in pts) / 4.0
    cy = sum(p[1] for p in pts) / 4.0
    pts.sort(key=lambda p: math.atan2(p[1] - cy, p[0] - cx))
    px, py = to_plane(v, c, basis)
    inside = False
    j = len(pts) - 1
    for i in range(len(pts)):
        xi, yi = pts[i]
        xj, yj = pts[j]
        if (yi > py) != (yj > py):
            xint = xi + (py - yi) * (xj - xi) / (yj - yi)
            if px < xint:
                inside = not inside
        j = i
    return inside
