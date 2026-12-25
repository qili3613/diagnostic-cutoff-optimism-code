import numpy as np
from multiprocessing import Pool
from scipy.optimize import brentq, minimize_scalar
from scipy.special import airy
from scipy.stats import gamma, norm


def chernoff_variance():
    u = np.linspace(-60, 60, 24001)
    a = 1 / airy(1j * 2 ** (-1 / 3) * u)[0]
    z = np.linspace(-3, 3, 1201)
    g = np.array([np.trapezoid(np.exp(-1j * x * u) * a, u).real for x in z]) / (2 ** (2 / 3) * np.pi)
    f = g * g[::-1] / 2
    return np.trapezoid(f, z), np.trapezoid(z ** 2 * f, z)


curves = {"bell": (norm(0, 1), norm(1.6, 1)), "skewed": (gamma(4), gamma(9))}
C = 2 * 2 ** (4 / 3) * 0.26355964


def cell(job):
    name, w, n1, n0, reps = job
    F0, F1 = curves[name]
    crit = lambda c: w * F1.sf(c) + (1 - w) * F0.cdf(c)
    c = minimize_scalar(lambda x: -crit(x), bounds=(0.2, 9 if name == "skewed" else 2.5), method="bounded", options={"xatol": 1e-10}).x
    e = 1e-4
    slope = lambda x: (1 - w) * F0.pdf(x) - w * F1.pdf(x)
    h = -(slope(c + e) - slope(c - e)) / (2 * e)
    g = w * F1.pdf(c)
    a = g * (w / n1 + (1 - w) / n0)
    size = C * a ** (2 / 3) * h ** (-1 / 3) * (1 / n1 + 1 / n0) / (w / n1 + (1 - w) / n0)
    rng = np.random.default_rng([8093, int(100 * w), n1, n0, len(name)])
    y = np.r_[np.ones(n1), np.zeros(n0)]
    out = np.empty((reps, 2))
    for r in range(reps):
        x = np.r_[F1.rvs(n1, random_state=rng), F0.rvs(n0, random_state=rng)]
        o = np.argsort(-x)
        se, fp = np.cumsum(y[o]) / n1, np.cumsum(1 - y[o]) / n0
        k = np.argmax(w * se - (1 - w) * fp + 1e-11 * rng.random(o.size))
        q = x[o[k:k + 2]].mean()
        out[r] = (se[k] - F1.sf(q) - (y * (x > c)).sum() / n1 + F1.sf(c),
                  F0.sf(q) - fp[k] + ((1 - y) * (x > c)).sum() / n0 - F0.sf(c))
    m, s = out.mean(0), out.sum(1).std() / reps ** 0.5
    return name, w, n1, n0, m.sum(), s, size, m[0] / m.sum(), n0 / (n0 + n1)


if __name__ == "__main__":
    total, var = chernoff_variance()
    m = 1.5 * 2 ** (4 / 3) * var
    print(f"Chernoff density adds to {total:.6f}, variance {var:.6f}, published 0.263560")
    print(f"mean maximum {m:.6f}, constant C {4 * m / 3:.6f}\n")
    jobs = [(n, w, a, b, r) for n in curves for w in (0.5, 0.3)
            for a, b, r in ((100, 900, 6000), (500, 500, 6000), (1000, 9000, 3000), (5000, 5000, 3000))]
    with Pool(10) as pool:
        rows = pool.map(cell, jobs, chunksize=1)
    print("curves weight sick well | excess (error) formula ratio | share rule")
    for n, w, a, b, x, s, f, q, u in rows:
        print(f"{n:6s} {w} {a:5d} {b:5d} | {x:.5f} ({s:.5f}) {f:.5f} {x / f:.3f} | {q:.3f} {u:.3f}")
    rng = np.random.default_rng(8094)
    print("\ninverse-variance weights, no picking, no spread")
    for p, n in ((0.8, 100), (0.9, 100), (0.8, 400)):
        x = rng.binomial(n, p, 4_000_000) / n
        ok = x < 1
        x = x[ok]
        z = 1 / (x * (1 - x))
        print(f"  p {p} n {n}: pushed up by {(z @ x) / z.sum() - p:.5f}, formula {(2 * p - 1) / n:.5f}")
    print("\nsensitivity at least 90%, cutoff on the case score")
    for n1, n0 in ((10, 90), (25, 75), (50, 50)):
        R, k = 200_000, int(np.ceil(0.9 * n1 - 1e-9))
        X = np.sort(rng.normal(1.6, 1, (R, n1)), 1)[:, n1 - k]
        sp = rng.binomial(n0, norm.cdf(X)) / n0
        d1, d0 = k / n1 - norm.sf(X - 1.6), sp - norm.cdf(X)
        print(f"  {n1} {n0}: sens {d1.mean():.5f} (error {d1.std() / R ** 0.5:.5f}) exact {k / (n1 * (n1 + 1)):.5f}, spec {d0.mean():.5f} (error {d0.std() / R ** 0.5:.5f}) exact 0")
