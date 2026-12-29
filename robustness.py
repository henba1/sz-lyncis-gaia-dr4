"""Two tests of the tilt: thirds of the Gaia visits left out, and the preprint's tilt with period and eccentricity almost free."""
from multiprocessing import Pool
import numpy as np
from scipy.optimize import least_squares
from tilt_and_mass import Fit, PUBLISHED, t


def third(k):
    n, order = len(t), np.argsort(np.argsort(t))
    return Fit(~((order >= k * n // 3) & (order < (k + 1) * n // 3))).free(8)


def wide(job):
    seed, tilt = job
    fit, rng, best = Fit(), np.random.default_rng(seed), None
    for _ in range(25):
        r = least_squares(fit.residuals, [rng.choice([1.18, rng.uniform(0.6, 2.8)]), rng.uniform(0, 0.97), *rng.uniform(0, 6.28, 3)],
                          args=(np.cos(np.radians(tilt)),), bounds=([0.5, 0, -30, -30, -30], [3.0, 0.99, 30, 30, 30]),
                          max_nfev=200, x_scale=[0.02, 0.03, 1, 1, 1])
        if best is None or r.cost < best.cost:
            best = r
    return tilt, 2 * best.cost, best.x[0] * 1000, best.x[1]


if __name__ == "__main__":
    with Pool(3) as pool:
        for name, r in zip(("first", "middle", "last"), pool.map(third, range(3))):
            print("without the %s third: tilt %.2f deg, period %.0f d, eccentricity %.3f, chi-square %.1f" % (name, *r))
        jobs = [(s, z) for z in (PUBLISHED, 180 - PUBLISHED) for s in range(3)]
        found = pool.map(wide, jobs, chunksize=1)
    for z in (PUBLISHED, 180 - PUBLISHED):
        print("tilt %.2f deg, period 500-3000 d, eccentricity up to 0.99: lowest chi-square %.0f (period %.0f d, eccentricity %.2f)" % min(
            (r for r in found if r[0] == z), key=lambda r: r[1]))
