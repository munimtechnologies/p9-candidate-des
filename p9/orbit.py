"""Two-body motion of a distant solar-system body (pure Python standard library).

Part of p9-candidate-des, MV2 / Munim, Inc. Apache-2.0.
Made with AI agents working in MV2's name.

Units: au, Julian years, au/yr. The Sun's GM is 4 pi^2 au^3/yr^2. Positions
are taken relative to the origin of the Earth ephemeris that is passed in
(barycentric in job.py); at 400-1200 au the Sun-barycentre offset (<0.01 au)
changes the gravity term negligibly.
"""
import math

from .sky import add, sub, scale, dot, norm, unit

GM_SUN = 4.0 * math.pi ** 2
KMS_TO_AUYR = 365.25 * 86400.0 / 1.495978707e8   # 1 km/s in au per Julian year


def v_escape(d_au):
    return math.sqrt(2.0 * GM_SUN / d_au)


def v_circular(d_au):
    return math.sqrt(GM_SUN / d_au)


def accel(r):
    rr = norm(r)
    return scale(r, -GM_SUN / (rr * rr * rr))


def propagate(r0, v0, tau, max_step=2.0):
    """RK4 two-body propagation by tau years. Returns (r, v)."""
    if tau == 0.0:
        return r0, v0
    n = max(1, int(math.ceil(abs(tau) / max_step)))
    h = tau / n
    r, v = r0, v0
    for _ in range(n):
        k1r = v
        k1v = accel(r)
        r2 = add(r, scale(k1r, 0.5 * h))
        v2 = add(v, scale(k1v, 0.5 * h))
        k2r = v2
        k2v = accel(r2)
        r3 = add(r, scale(k2r, 0.5 * h))
        v3 = add(v, scale(k2v, 0.5 * h))
        k3r = v3
        k3v = accel(r3)
        r4 = add(r, scale(k3r, h))
        v4 = add(v, scale(k3v, h))
        k4r = v4
        k4v = accel(r4)
        r = add(r, scale(add(add(k1r, scale(k2r, 2.0)), add(scale(k3r, 2.0), k4r)), h / 6.0))
        v = add(v, scale(add(add(k1v, scale(k2v, 2.0)), add(scale(k3v, 2.0), k4v)), h / 6.0))
    return r, v


def rho_for_distance(E, u, d):
    """Distance along unit sight line u from observer at E to the point at |r| = d."""
    b = dot(E, u)
    disc = b * b - (dot(E, E) - d * d)
    if disc < 0.0:
        raise ValueError("sight line never reaches that distance")
    return -b + math.sqrt(disc)


def bary_point(E, u, d):
    return add(E, scale(u, rho_for_distance(E, u, d)))


def bary_dir(E, u, d):
    """Direction from the origin to the point at distance d on sight line (E, u)."""
    return scale(bary_point(E, u, d), 1.0 / d)


def geo_dir(r, E):
    return unit(sub(r, E))


def solve_two_sightlines(E_A, u_A, t_A, E_I, u_I, t_I, d_A, v_r, iterations=8):
    """Orbit through two sight lines.

    The body is at distance d_A on sight line (E_A, u_A) at time t_A, has radial
    velocity component v_r (au/yr, along r_A) there, and lies on sight line
    (E_I, u_I) at time t_I under two-body gravity. Returns (r_A, v_A).
    """
    r_A = bary_point(E_A, u_A, d_A)
    rhat = unit(r_A)
    dt = t_I - t_A
    g = (0.0, 0.0, 0.0)
    v = scale(rhat, v_r)
    cu = dot(u_I, rhat)
    for _ in range(iterations):
        P = add(sub(add(r_A, g), E_I), scale(rhat, v_r * dt))
        rho_I = dot(P, rhat) / cu
        w = scale(sub(scale(u_I, rho_I), P), 1.0 / dt)
        v = add(scale(rhat, v_r), w)
        r_pred, _ = propagate(r_A, v, dt)
        g = sub(r_pred, add(r_A, scale(v, dt)))
    return r_A, v
