"""Gaia's own 27 single-visit velocities = pulsation (light-time corrected) + orbit with the shape and phase of the DR4 astrometry.
Fitted: zero point, pulsation shape (harmonics), pulsation frequency in a narrow window, velocity amplitude K1."""
import csv
import numpy as np

csv.field_size_limit(10**9)
R = [r for r in csv.DictReader(open("data/gaia_epoch_velocities.csv")) if r["rv_validity_flag"] == "true"]
JD = 2455197.5 + np.array([float(r["obs_time_rv"]) for r in R])
v, ev = (np.array([float(r[k]) for r in R]) for k in ("radial_velocity", "radial_velocity_error"))
# DR4 orbit: period, eccentricity, argument of periastron, periastron time
P, ECC, OMEGA, TP = 1176.34, 0.2072, np.radians(93.47), 2457936.875 - 345.78


def orbit(jd, shift=0.0):
    """Velocity shape (times K1) and light time in days"""
    M = 2 * np.pi * ((jd - TP) / P - shift)
    E = M.copy()
    for _ in range(50):
        E -= (E - ECC * np.sin(E) - M) / (1 - ECC * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + ECC) * np.sin(E / 2), np.sqrt(1 - ECC) * np.cos(E / 2))
    r = 1.01 * (1 - ECC**2) / (1 + ECC * np.cos(nu))
    return np.cos(nu + OMEGA) + ECC * np.cos(OMEGA), r * np.sin(nu + OMEGA) * 0.0057755


def fit(harmonics, with_orbit=True, sign=1, shift=0.0):
    s, light = orbit(JD, shift)
    tt = JD - sign * light * with_orbit
    best = None
    for f in 8.29635 + np.arange(-6e-4, 6e-4, 2e-6):
        ph = 2 * np.pi * f * (tt - JD.mean())
        D = np.c_[np.ones(len(v)), *([sign * s] if with_orbit else []),
                  *[g(h * ph) for h in range(1, harmonics + 1) for g in (np.cos, np.sin)]] / ev[:, None]
        q, *_ = np.linalg.lstsq(D, v / ev, rcond=None)
        c = ((v / ev - D @ q) ** 2).sum()
        if best is None or c < best[0]:
            best = c, q[1], np.sqrt(np.linalg.inv(D.T @ D)[1, 1])
    return best


for h in (3, 4, 5):
    c, K, sK = fit(h)
    print("%d harmonics, %d degrees of freedom: K1 %.2f +- %.2f km/s, chi-square %.1f | without orbit %.0f | orbit reversed %.0f | orbit shifted by 5%% of a period %.0f" % (
        h, len(v) - 3 - 2 * h, K, sK, c, fit(h, False)[0], fit(h, sign=-1)[0], min(fit(h, shift=x)[0] for x in (-0.05, 0.05))))
