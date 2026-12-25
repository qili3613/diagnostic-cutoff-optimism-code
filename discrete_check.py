import numpy as np

rng = np.random.default_rng(8300)


def cells(gap, n):
    j = 0.5 - np.asarray(gap(n), float)
    f0 = np.array([0.60, 0.72, 0.80, 0.90])
    return f0, f0 - j


def study(f0, f1, n0, n1, m):
    a = np.cumsum(rng.multinomial(n0, np.diff(np.r_[0, f0, 1]), m), 1)[:, :4] / n0
    b = np.cumsum(rng.multinomial(n1, np.diff(np.r_[0, f1, 1]), m), 1)[:, :4] / n1
    score = np.round(a - b, 12) + rng.random((m, 4)) * 1e-13
    k = score.argmax(1)
    i = np.arange(m)
    best = (f0 - f1).argmax()
    se = (f1[k] - b[i, k]) - (f1[best] - b[:, best])
    sp = (a[i, k] - f0[k]) - (a[:, best] - f0[best])
    return se, sp, k != best


cases = {
    "exactly tied": lambda n: [0, 0, 0, 0],
    "nearly tied": lambda n: np.array([0, 0.5, 1.0, 0.3]) / np.sqrt(n),
}
for name, gap in cases.items():
    for n in (200, 1000, 10000, 100000):
        for share in (0.1, 0.4):
            n1 = round(share * n)
            se, sp, _ = study(*cells(gap, n), n - n1, n1, 1000000)
            total = (se + sp).mean()
            part = se.mean() / total
            noise = np.std(se - part * (se + sp)) / np.sqrt(len(se)) / total
            ok = "" if n < 10000 else ("pass" if abs(part - (1 - share)) < max(0.01, 4 * noise) else "FAIL")
            print(f"{name:13s} N {n:6d} with disease {share:.0%}  excess {100 * total:.3f}  root N times excess {np.sqrt(n) * total:.3f}  share {part:.3f} (limit {1 - share:.1f}) {ok}")

for n in (200, 500, 1000, 2000, 4000):
    n1 = round(0.1 * n)
    f0, f1 = cells(lambda n: [0.06, 0, 0.05, 0.08], n)
    se, sp, other = study(f0, f1, n - n1, n1, 1000000)
    bound = sum(np.exp(-2 * g**2 / (1 / n1 + 1 / (n - n1))) for g in (0.06, 0.05, 0.08))
    print(f"one clear best N {n:5d}  other cutoff {other.mean():.5f}  bound {bound:.5f}  excess {100 * (se + sp).mean():.4f}  {'pass' if other.mean() <= bound else 'FAIL'}")
