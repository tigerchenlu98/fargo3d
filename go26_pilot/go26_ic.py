"""Reference implementation of the GO26 pilot initial conditions.

This mirrors setups/go26/condinit.c in Python, so that the profiles
FARGO3D writes at t = 0 can be checked against an independent
evaluation, and so that the initial disc can be plotted without running
the code.

Units are FARGO3D's scale-free units: G = M_star = 1, length unit 1 au,
so surface density is in M_sun / au^2 and one year is 2*pi time units.

Disc (Greenfield & Owen 2026, Sec. 2.1):
    Sigma_bg(R) = Sigma0 / (R / 1 au)
    h(R)        = 0.02 (R / 1 au)^0.25
    nu          = alpha c_s H = alpha h^2 R^2 Omega_K   (proportional to R)
Gap seed (Duffell 2020, eqs. 9, 10, 13, 16, 23, 24), one factor per
planet, evaluated with that planet's q, the run's alpha and h(a_i):
    M     = 1/h(a_i)
    q_NL  = 1.04 M^-3
    q_w   = 34 q_NL (alpha M)^(1/2)
    D     = 7 M^(3/2) / alpha^(1/4)
    qt(R) = q / (1 + D^3 ((R/a_i)^(1/6) - 1)^6)^(1/3)
    delta = 1                                   if qt < q_NL
            (qt/q_NL)^(-1/2) + (qt/q_w)^3       otherwise
    f_i   = 1 / (1 + (0.45/(3 pi)) qt^2 M^5 / alpha * delta)
Pilot overlap rule:
    Sigma_init = max(Sigma_floor, Sigma_bg * min(1, f_1, f_2, f_3))
Optional cap (NOT part of the pilot plan; GapDepthCap = 1): Duffell's
eq. 14 depth for the unstable regime, f_i >= 0.015 exp(-600 q).
"""

import csv
import math
import os

import numpy as np

# ---------------------------------------------------------------- constants
MJ_MSUN = 0.00095459            # 1 Jupiter mass in solar masses (pilot convention)
MSUN_G = 1.98847e33             # solar mass [g]
AU_CM = 1.495978707e13          # astronomical unit [cm]
SIGMA_UNIT_CGS = MSUN_G / AU_CM**2          # 1 M_sun/au^2 in g/cm^2 (8.885e6)
FLOOR_CGS = 1.0e-4                           # GO26 Sec. 2.3 floor [g/cm^2]
SIGMA_FLOOR = 1.1255e-11                     # = FLOOR_CGS / SIGMA_UNIT_CGS, rounded as in the plan
H0 = 0.02
FLARING = 0.25
R_IN, R_OUT = 1.0, 75.0
NY, NX = 1368, 1990
DAMPING_ZONE = 1.15             # period ratio
TAU_DAMP = 0.3                  # in units of 1/Omega_K

HERE = os.path.dirname(os.path.abspath(__file__))
CSV_PATH = os.path.join(HERE, "GO26-pilot.csv")


def load_runs(path=CSV_PATH):
    """Rows of GO26-pilot.csv as dicts with numeric fields converted."""
    runs = []
    with open(path) as f:
        for row in csv.DictReader(f):
            r = dict(row)
            for k, v in row.items():
                try:
                    r[k] = float(v)
                except ValueError:
                    pass
            runs.append(r)
    return runs


def aspect_ratio(r, h0=H0, flaring=FLARING):
    return h0 * np.power(r, flaring)


def sigma_bg(r, sigma0, slope=1.0):
    return sigma0 * np.power(r, -slope)


def duffell_factor(r, a, q, alpha, h_a, cap=False):
    """Duffell (2020) depletion factor Sigma/Sigma0 for one planet."""
    r = np.asarray(r, dtype=float)
    mach = 1.0 / h_a
    q_nl = 1.04 * mach**-3
    q_w = 34.0 * q_nl * math.sqrt(alpha * mach)
    d = 7.0 * mach**1.5 / alpha**0.25
    x6 = (np.power(r / a, 1.0 / 6.0) - 1.0)**6
    qt = q / np.cbrt(1.0 + d**3 * x6)
    delta = np.where(qt < q_nl, 1.0, (qt / q_nl)**-0.5 + (qt / q_w)**3)
    f = 1.0 / (1.0 + (0.45 / (3.0 * math.pi)) * qt**2 * mach**5 / alpha * delta)
    if cap:
        f = np.maximum(f, 0.015 * math.exp(-600.0 * q))
    return f


def gap_factors(r, run, cap=False):
    """List of the three per-planet factors f_i(r)."""
    q = run["q_each"]
    alpha = run["alpha"]
    out = []
    for key in ("a1_au", "a2_au", "a3_au"):
        a = run[key]
        out.append(duffell_factor(r, a, q, alpha, float(aspect_ratio(a)), cap=cap))
    return out


def sigma_init(r, run, cap=False, floor=SIGMA_FLOOR):
    fmin = np.minimum.reduce([np.ones_like(np.asarray(r, dtype=float))] + gap_factors(r, run, cap))
    return np.maximum(floor, sigma_bg(r, run["sigma0_msun_per_au2"]) * fmin)


def vphi_init(r, run, cap=False, eps=1e-4):
    """Pressure-supported azimuthal velocity (inertial frame), as in condinit.c."""
    r = np.asarray(r, dtype=float)
    sp = sigma_init(r * math.exp(eps), run, cap)
    sm = sigma_init(r * math.exp(-eps), run, cap)
    dlnsig = (np.log(sp) - np.log(sm)) / (2.0 * eps)
    h = aspect_ratio(r)
    v2 = (1.0 / r) * (1.0 + h * h * (dlnsig + 2.0 * FLARING - 1.0))
    return np.sqrt(v2), v2


def vr_visc(run):
    """Steady viscous inflow -3 nu / (2R), constant for h ~ R^0.25."""
    return -1.5 * run["alpha"] * H0**2


def kappa2_over_omega2(r, vphi):
    """Epicyclic frequency squared over Omega_K^2, from R^4 Omega^2."""
    r = np.asarray(r, dtype=float)
    l2 = (r * vphi)**2                     # specific angular momentum squared = r^4 Omega^2
    dl2 = np.gradient(l2, r)
    return dl2 / r**3 / (1.0 / r**3)


def fargo_grid(ymin=R_IN, ymax=R_OUT, ny=NY):
    """Radial cell edges and centres of FARGO3D's log grid (active cells)."""
    edges = ymin * np.exp(np.arange(ny + 1) * math.log(ymax / ymin) / ny)
    return edges, 0.5 * (edges[1:] + edges[:-1])


def ring_mass(sigma_c, edges):
    return np.sum(sigma_c * math.pi * (edges[1:]**2 - edges[:-1]**2))


def damping_limits():
    return R_IN * DAMPING_ZONE**(2.0 / 3.0), R_OUT * DAMPING_ZONE**(-2.0 / 3.0)


if __name__ == "__main__":
    edges, rc = fargo_grid()
    runs = load_runs()
    print("Sigma unit = %.6g g/cm^2, floor = %.6g g/cm^2 -> %.6g code units (plan: 1.1255e-11)"
          % (SIGMA_UNIT_CGS, FLOOR_CGS, FLOOR_CGS / SIGMA_UNIT_CGS))
    print("damping zones: inner %.6f-%.6f au, outer %.6f-%.6f au" % ((R_IN, damping_limits()[0]) + (damping_limits()[1], R_OUT)))
    print("h at planets:", [round(float(aspect_ratio(a)), 5) for a in (6.0, 11.5, 23.0)],
          " cells per H at 2.5 au: %.2f" % (float(aspect_ratio(2.5)) / math.log(R_OUT / R_IN) * NY))
    hdr = "%-4s %-3s %6s %5s | %-26s | %-26s | %10s %10s | %8s %8s" % (
        "run", "dsk", "alpha", "MJ", "depth at a1,a2,a3 (plan)", "depth at a1,a2,a3 (cap)", "M_smooth", "M_init", "floor%", "min k2")
    print(hdr)
    for run in runs:
        s_smooth = sigma_bg(rc, run["sigma0_msun_per_au2"])
        line = []
        for cap in (False, True):
            f = np.minimum.reduce(gap_factors(rc, run, cap))
            dep = [float(np.interp(a, rc, f)) for a in (6.0, 11.5, 23.0)]
            line.append(",".join("%.1e" % d for d in dep))
        s = sigma_init(rc, run)
        vphi, _ = vphi_init(rc, run)
        k2 = kappa2_over_omega2(rc, vphi)
        print("%-4s %-3s %6.0e %5.0f | %-26s | %-26s | %10.4e %10.4e | %8.2f %8.3f" % (
            run["run_id"], run["disk_id"], run["alpha"], run["mp1_mj"], line[0], line[1],
            ring_mass(s_smooth, edges), ring_mass(s, edges),
            100.0 * np.mean(s <= SIGMA_FLOOR * (1 + 1e-12)), float(np.min(k2))))
