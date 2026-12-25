import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize_scalar

from proof_check import C, curves


def cell(job):
    name, n1, n0, reps = job
    F0, F1 = curves[name]
    H = lambda c: F1.cdf(c) ** 2 + F0.sf(c) ** 2
    c = minimize_scalar(H, bounds=(0.2, 9 if name == "skewed" else 2.5), method="bounded", options={"xatol": 1e-10}).x
    q1, q0 = F1.cdf(c), F0.sf(c)
    slope = lambda x: 2 * F1.cdf(x) * F1.pdf(x) - 2 * F0.sf(x) * F0.pdf(x)
    h = (slope(c + 1e-4) - slope(c - 1e-4)) / 2e-4
    g = q1 * F1.pdf(c)
    b = q1 / n1 + q0 / n0
    size = C * (4 * g * b) ** (2 / 3) * h ** (-1 / 3) * (1 / n1 + 1 / n0) / (2 * b)
    rng = np.random.default_rng([8095, n1, n0, len(name)])
    y = np.r_[np.ones(n1), np.zeros(n0)]
    out = np.empty((reps, 2))
    worst = 0
    for r in range(reps):
        x = np.r_[F1.rvs(n1, random_state=rng), F0.rvs(n0, random_state=rng)]
        o = np.argsort(-x)
        se, fp = np.cumsum(y[o]) / n1, np.cumsum(1 - y[o]) / n0
        k = np.argmin((1 - se) ** 2 + fp ** 2 + 1e-11 * rng.random(o.size))
        q = x[o[k:k + 2]].mean()
        s0, f0 = (y * (x > c)).sum() / n1, ((1 - y) * (x > c)).sum() / n0
        out[r] = se[k] - F1.sf(q) - s0 + F1.sf(c), F0.sf(q) - fp[k] + f0 - F0.sf(c)
        if r < 200:
            G1, G0 = F1.sf(c) - s0, F0.sf(c) - f0
            d1, d0 = F1.cdf(q) - q1, F0.cdf(q) - 1 + q0
            v, u = out[r]
            left = H(c) * 0 + (1 - s0) ** 2 + f0 ** 2 - (1 - se[k]) ** 2 - fp[k] ** 2
            right = H(c) - H(q) + 2 * q1 * v + 2 * q0 * u - 2 * (G1 * d1 + G0 * d0) + 2 * (G1 + d1) * v - 2 * (G0 + d0) * u - v * v - u * u
            worst = max(worst, abs(left - right))
    m = out.mean(0)
    return f"{name:6s} {n1:5d} {n0:5d} | {m.sum():.5f} ({out.sum(1).std() / reps ** 0.5:.5f}) {size:.5f} {m.sum() / size:.3f} | {m[0] / m.sum():.3f} {n0 / (n0 + n1):.3f} | {worst:.1e}"


if __name__ == "__main__":
    print("nearest the corner. curves sick well | excess (error) formula ratio | share rule | worst gap in the expansion")
    jobs = [(n, a, b, r) for n in curves for a, b, r in ((100, 900, 6000), (500, 500, 6000), (1000, 9000, 3000), (5000, 5000, 3000))]
    with Pool(8) as pool:
        print(*pool.map(cell, jobs, chunksize=1), sep="\n")
