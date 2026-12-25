import numpy as np
import pandas as pd

import figures_python as f

f.style()
checks = 0


def same(drawn, saved, what, tolerance=1e-9):
    global checks
    np.testing.assert_allclose(np.asarray(drawn, float), np.asarray(saved, float), atol=tolerance, err_msg=what)
    checks += 1


d = pd.read_csv(f.HERE / "figure1.csv")
d["n"] = d.sick + d.well
for ax in f.figure1().axes:
    for line in ax.lines:
        percent, column = line.get_gid().split()
        g = d[(100 * d.sick / d.n).round() == int(percent)]
        at = [np.abs(line.get_xdata() / n - 1).argmin() for n in g.n] if column in ("excess", "share") else None
        if at is None:
            drawn = np.exp(np.interp(np.log(g.n), np.log(line.get_xdata()), np.log(line.get_ydata())))
            same(drawn, 100 * g[column], line.get_gid(), 1e-3)
        else:
            same(line.get_xdata()[at], g.n, line.get_gid())
            same(line.get_ydata()[at], 100 * g[column], line.get_gid())

s = pd.read_csv(f.PAPER / "sim/main/summary.csv")
names = {label: key for key, label in f.LABELS.items()}
for draw, column in ((f.figure2, "off"), (f.figure3, "coverage")):
    fig = draw()
    fig.canvas.draw()
    row = {tick: names[text.get_text()] for tick, text in zip(fig.axes[0].get_yticks(), fig.axes[0].get_yticklabels())}
    for ax, part in zip(fig.axes, ("sensitivity", "specificity")):
        for points in ax.collections:
            xy = points.get_offsets()
            g = s[(s.method == points.get_gid()) & (s.part == part)].set_index("setting")
            same(xy[:, 0], g.loc[[row[y] for y in xy[:, 1]], column], f"{column} {part} {points.get_gid()}")
            low, high = sorted(ax.get_xlim())
            assert len(xy) == 26 and xy[:, 0].min() >= low and xy[:, 0].max() <= high, "a point is outside the axis"

saved = pd.read_csv(f.HERE / "figure4.csv")
for ax, group in zip(f.figure4().axes, ("well", "sick")):
    g = saved[saved.group == group]
    same([b.get_height() for b in ax.patches], 100 * g.real, group)
    same(ax.lines[0].get_ydata(), 100 * g.model, group, 1e-3)
print(checks, "checks pass")
