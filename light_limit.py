"""Share of the Gaia G light that can come from the companion, and the masses from the DR4 orbit alone.
Light from the companion would make the orbit of the photocenter smaller than the orbit of the pulsating star."""
import csv
import numpy as np
from tilt_and_mass import companion

rng, N = np.random.default_rng(0), 100000
row, src = (next(csv.DictReader(open("data/" + f))) for f in ("gaia_nss_two_body_orbit.csv", "gaia_source.csv"))
draw = lambda k: rng.normal(float(row[k]), float(row[k + "_error"]), N)
plx, a0, P, e, inc = draw("parallax") - float(src["tentative_parallax_bias"]), draw("semi_major_axis"), draw("period"), draw("eccentricity"), np.radians(draw("inclination"))
size = a0 / plx                                                  # au, photocenter orbit
AU_KM = 149597870.7
print("parallax without bias %.3f mas; photocenter orbit times sin(tilt) %.3f +- %.3f au" % (np.median(plx), np.median(size * np.sin(inc)), (size * np.sin(inc)).std()))
K = 2 * np.pi * size * AU_KM * np.sin(inc) / (P * 86400 * np.sqrt(1 - e**2))
print("predicted K1 if the companion is dark %.2f +- %.2f km/s (published 9.51 +- 0.09)" % (np.median(K), K.std()))
for m1 in (1.57, 1.83, 2.0):
    print("pulsating star %.2f Msun: companion %.2f Msun from the DR4 orbit alone, if dark" % (m1, np.median(companion(size**3 / (P / 365.25) ** 2, m1))))
Kv, Pv, ev = rng.normal(9.51, 0.09, N), rng.normal(1188.51, 7.59, N), rng.normal(0.186, 0.009, N)
star = Kv * Pv * 86400 * np.sqrt(1 - ev**2) / (2 * np.pi * AU_KM)   # au, orbit of the pulsating star times sin(tilt)
M2 = companion(1.0361e-7 * Kv**3 * Pv * (1 - ev**2) ** 1.5 / np.sin(inc) ** 3, 1.83)
for name, a in (("velocities", star), ("pulsation timing", rng.normal(1.01, 0.02, N))):
    share = 100 * (1 - size * np.sin(inc) / a) * M2 / (1.83 + M2)
    print("share of the light, from %s: %.1f%% (95%%: below %.1f%%)" % (name, np.median(share), np.percentile(share, 95)))
G = 9.433 + 5 * np.log10(np.median(plx) / 100)
print("a companion of M_G 5.3 to 5.7 (about 0.9 Msun on the main sequence) would give %.1f to %.1f%%" % tuple(100 / (1 + 10 ** (0.4 * (x - G))) for x in (5.7, 5.3)))
