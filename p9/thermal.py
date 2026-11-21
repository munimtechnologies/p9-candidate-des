"""Far-infrared flux -> size -> optical brightness (pure Python standard library).

Part of p9-candidate-des, MV2 / Munim, Inc. Apache-2.0.
Made with AI agents working in MV2's name.

Same thermal assumptions as Phan et al. (2025): a blackbody of temperature T
with emissivity 0.7 (Bond albedo 0.3). Reflected light uses the standard
H-D-albedo relation D = 1329 km / sqrt(p) * 10^(-H/5) and zero phase angle.
"""
import math

H_PLANCK = 6.62607015e-34
C_LIGHT = 2.99792458e8
K_BOLTZ = 1.380649e-23
AU_M = 1.495978707e11
JANSKY = 1e-26
V_MINUS_R_SUN = 0.17   # solar V - r (SDSS-like r)


def planck_nu(nu_hz, T):
    x = H_PLANCK * nu_hz / (K_BOLTZ * T)
    return 2.0 * H_PLANCK * nu_hz ** 3 / C_LIGHT ** 2 / math.expm1(x)


def radius_km(flux_jy, lam_um, T, delta_au, emissivity=0.7):
    nu = C_LIGHT / (lam_um * 1e-6)
    B = planck_nu(nu, T)
    R2 = flux_jy * JANSKY * (delta_au * AU_M) ** 2 / (emissivity * math.pi * B)
    return math.sqrt(R2) / 1000.0


def h_v(D_km, p):
    return 5.0 * math.log10(1329.0 / (D_km * math.sqrt(p)))


def v_mag(D_km, p, r_au, delta_au):
    return h_v(D_km, p) + 5.0 * math.log10(r_au * delta_au)


def r_mag(D_km, p, r_au, delta_au):
    return v_mag(D_km, p, r_au, delta_au) - V_MINUS_R_SUN


def albedo_to_hide(D_km, r_au, delta_au, r_lim):
    """Geometric albedo at which the body has r magnitude r_lim; any darker
    body is fainter than r_lim."""
    x = (5.0 * math.log10(1329.0 / D_km) + 5.0 * math.log10(r_au * delta_au)
         - V_MINUS_R_SUN - r_lim) / 5.0
    return (10.0 ** x) ** 2
