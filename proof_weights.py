import numpy as np
from scipy.stats import binom

print("exact push from inverse-variance weights, no picking, no spread, tables with an empty cell left out")
print("accuracy people | exact, formula, ratio, (ratio - 1) times people")
for p in (0.8, 0.9):
    for n in (100, 200, 400, 1600, 6400):
        k = np.arange(1, n)
        x, w = k / n, binom.pmf(k, n, p)
        z = w / (x * (1 - x))
        e, f = (z @ x) / z.sum() - p, (2 * p - 1) / n
        print(f"{p} {n:5d} | {e:.6f} {f:.6f} {e / f:.3f} {n * (e / f - 1):.1f}")
