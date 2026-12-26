from itertools import product
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.stats import norm

D = 1.6


def youden(c):
    return norm.cdf(c) - norm.cdf(c - D)


def studies(job):
    n, reps, seed = job
    rng = np.random.default_rng(seed)
    size = max(1, 400000 // (2 * n))
    out = []
    for _ in range(-(-reps // size)):
        x = np.concatenate([rng.normal(D, 1, (size, n)), rng.normal(0, 1, (size, n))], axis=1)
        order = np.argsort(x, axis=1)
        x_sorted = np.take_along_axis(x, order, axis=1)
        j = np.concatenate([np.zeros((size, 1), int), np.cumsum(np.where(order < n, -1, 1), axis=1)], axis=1)
        best = np.where(j == j.max(axis=1, keepdims=True), rng.random(j.shape), -1).argmax(axis=1)
        rows = np.arange(size)
        cut = (x_sorted[rows, np.clip(best - 1, 0, None)] + x_sorted[rows, np.clip(best, None, 2 * n - 1)]) / 2
        cut = np.where(best == 0, np.nextafter(x_sorted[:, 0], -np.inf), cut)
        at_best = (x[:, n:] <= D / 2).mean(axis=1) - (x[:, :n] <= D / 2).mean(axis=1)
        out.append(np.column_stack([j.max(axis=1) / n - at_best, youden(D / 2) - youden(cut)]))
    return np.vstack(out)


RULES = {
    "Youden": lambda se, sp: se + sp,
    "weight 0.8 on sensitivity": lambda se, sp: 0.8 * se + 0.2 * sp,
    "nearest corner": lambda se, sp: -((1 - se) ** 2) - (1 - sp) ** 2,
}


def exact_errors(p1, p0, n1, n0, rule):
    m = len(p1)
    true_se, true_sp = 1 - np.cumsum(p1)[:-1], np.cumsum(p0)[:-1]
    total = np.zeros(2)
    for cases in product(range(m), repeat=n1):
        for controls in product(range(m), repeat=n0):
            a, b = np.array(cases), np.array(controls)
            se = np.array([(a > c).mean() for c in range(m - 1)])
            sp = np.array([(b <= c).mean() for c in range(m - 1)])
            score = np.round(rule(se, sp), 12)
            top = score == score.max()
            total += p1[a].prod() * p0[b].prod() * np.array([(se - true_se)[top].mean(), (sp - true_sp)[top].mean()])
    return total


if __name__ == "__main__":
    lines = []
    with Pool() as pool:
        for n, reps in ((500, 100000), (50000, 20000)):
            z = np.vstack(pool.map(studies, [(n, reps // 20, 1000 * n + i) for i in range(20)], chunksize=1))
            gain, loss = z.mean(axis=0)
            share = gain / (gain + loss)
            se = np.std((1 - share) * z[:, 0] - share * z[:, 1]) / np.sqrt(len(z)) / (gain + loss)
            lines.append(f"{n:6d} people in each group, {len(z)} studies: gain {100 * share:.1f}% of the total, standard error {100 * se:.2f}")
    rng = np.random.default_rng(1)
    worst = dict.fromkeys(RULES, np.inf)
    for _ in range(400):
        m = rng.integers(2, 5)
        p1, p0 = rng.dirichlet(np.full(m, 0.6)), rng.dirichlet(np.full(m, 0.6))
        n1, n0 = rng.integers(1, 4, 2)
        for name, rule in RULES.items():
            worst[name] = min(worst[name], exact_errors(p1, p0, n1, n0, rule).min())
    lines += [f"Smallest expected error in 400 discrete cases, {name}: {value:.1e}" for name, value in worst.items()]
    text = "\n".join(lines)
    print(text)
    Path(__file__).with_suffix(".txt").write_text(text + "\n")
