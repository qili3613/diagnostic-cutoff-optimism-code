import sys
import tempfile
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from fontTools.ttLib import TTCollection
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.optimize import brentq
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
from theme_dg import DG_INK, HAIRLINE, apply_theme, save_dg

PRINTED, PAGE = 9, 16.6 / 2.54
TEXT, FOREST = PRINTED * 6.5 / (0.8 * PAGE), PRINTED * 7 / PAGE
BLUE, ORANGE, RED, GREEN = "#0F7BA2", "#FAB255", "#DD5129", "#43B284"
PALE_BLUE = "#A5CEDC"
GUIDE = "#ECEFF1"
SPAN = "#A9B4BD"

METHODS = {
    "new, noise range": ("Corrected", BLUE, "o", 24),
    "equal weights, no correction": ("Uncorrected", ORANGE, "^", 28),
    "bivariate": ("Bivariate", RED, "s", 22),
    "threshold model": ("Threshold", GREEN, "D", 17),
}
LABELS = {
    "base": "Base case", "5 studies": "5 studies", "10 studies": "10 studies", "30 studies": "30 studies",
    "few cases": "8 to 12 with disease", "large studies": "Large studies", "few sick, many well": "Low prevalence",
    "very mixed sizes": "Very mixed sizes", "weak test": "Weak test", "strong test": "Strong test",
    "no spread": "No heterogeneity", "wide spread": "Wide heterogeneity", "score 0 to 12": "Score 0 to 12",
    "continuous score": "Continuous score", "corner rule, known": "Corner rule",
    "sensitivity 90% rule, known": "Sensitivity 90% rule", "half preset": "Half preset",
    "big studies preset": "Large studies preset", "five cutoffs printed": "Five cutoffs reported",
    "continuous, scale assumed wrongly": "Wrong scale", "skewed curves": "Skewed scores",
    "unequal spread of scores": "Unequal variances", "two humps": "Bimodal scores",
    "corner rule, not known": "Corner rule, unknown", "sensitivity 90% rule, not known": "Sensitivity 90%, unknown",
    "half preset, four mislabelled": "Four mislabelled",
}
BROKEN = 19


def text_font():
    try:
        source = font_manager.findfont("Helvetica Neue", fallback_to_default=False)
        folder = Path(tempfile.mkdtemp())
        for face in TTCollection(source).fonts:
            if face["name"].getDebugName(4) in ("Helvetica Neue", "Helvetica Neue Bold"):
                file = folder / f"{face['name'].getDebugName(6)}.ttf"
                face.save(file)
                font_manager.fontManager.addfont(file)
        font_manager.fontManager.ttflist = [f for f in font_manager.fontManager.ttflist if f.fname != source]
        return ["Helvetica Neue"]
    except ValueError:
        return []


def style():
    apply_theme()
    mpl.rcParams.update({
        "font.sans-serif": text_font() + ["Arial", "Liberation Sans", "DejaVu Sans"], "axes.unicode_minus": True,
        **{k: TEXT for k in ("font.size", "axes.labelsize", "xtick.labelsize", "ytick.labelsize", "legend.fontsize", "legend.title_fontsize")},
    })


def figure1():
    d = pd.read_csv(HERE / "figure1.csv")
    d["n"] = d.sick + d.well
    d["percent"] = (100 * d.sick / d.n).round().astype(int)
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.5, 3))
    for colour, (percent, g) in zip((BLUE, GREEN, ORANGE), d.groupby("percent")):
        for ax, line, point in ((a, "formula", "excess"), (b, "rule", "share")):
            n = np.geomspace(g.n.min(), g.n.max(), 200)
            y = np.exp(np.interp(np.log(n), np.log(g.n), np.log(g[line])))
            ax.plot(n, 100 * y, color=colour, lw=0.9, gid=f"{percent} {line}")
            ax.plot(g.n, 100 * g[point], "o", color=colour, ms=4.6, mec="white", mew=0.6, clip_on=False, zorder=3, gid=f"{percent} {point}")
    for ax, top, step, name, tag in ((a, 18, 5, "Optimism in sum (points)", "A"), (b, 100, 25, "Share on sensitivity (%)", "B")):
        ax.set(xscale="log", xlim=(80, 12500), ylim=(0, top), xlabel="People in the study", ylabel=name)
        ax.set_yticks(np.arange(0, top + 0.1, step))
        ax.set_xticks([100, 1000, 10000], ["100", "1,000", "10,000"])
        ax.minorticks_off()
        ax.grid(axis="y", color=GUIDE, lw=0.4)
        ax.set_axisbelow(True)
        ax.set_title(tag, loc="left", fontsize=TEXT, fontweight="bold", x=-0.2)
    handles = [Line2D([], [], color=c, lw=0.9, marker="o", ms=4.6, mec="white", mew=0.6, label=f"{p}%") for c, p in zip((BLUE, GREEN, ORANGE), (10, 25, 50))]
    a.legend(handles=handles, title="With disease", loc="upper right", alignment="left", handlelength=1.8, borderaxespad=0)
    return fig


def rows(value, line, name, axes):
    s = pd.read_csv(PAPER / "sim/main/summary.csv")
    s = s[s.method.isin(METHODS)]
    keys = list(LABELS)
    place = {k: i + (1.6 if i >= BROKEN else 0) for i, k in enumerate(keys)}
    fig, panels = plt.subplots(1, 2, figsize=(7, 6.6), sharey=True, width_ratios=[a[2] for a in axes])
    for ax, part, (limits, ticks, _) in zip(panels, ("sensitivity", "specificity"), axes):
        q = s[s.part == part]
        for k in keys:
            v = q[q.setting == k][value]
            ax.plot(limits, [place[k]] * 2, color=GUIDE, lw=0.4, zorder=0)
            ax.plot([v.min(), v.max()], [place[k]] * 2, color=SPAN, lw=0.8, solid_capstyle="round", zorder=1)
        ax.axvline(line, color=DG_INK, lw=HAIRLINE, zorder=1.5)
        for z, (m, (_, colour, marker, size)) in enumerate(reversed(METHODS.items())):
            g = q[q.method == m].set_index("setting").loc[keys]
            ax.scatter(g[value], [place[k] for k in keys], s=size, color=colour, marker=marker, edgecolor="white", linewidth=0.5, zorder=3 + z, clip_on=False, gid=m)
        ax.set_xlim(limits)
        ax.set_xticks(ticks)
        ax.set_title(part.capitalize(), fontsize=FOREST, fontweight="bold", pad=6)
        ax.tick_params(labelsize=FOREST)
        ax.tick_params(axis="y", length=0)
    top = panels[0]
    top.set_yticks([place[k] for k in keys], [LABELS[k] for k in keys])
    top.set_ylim(place[keys[-1]] + 0.7, -1.6)
    for k, text in ((keys[0], "Assumptions hold"), (keys[BROKEN], "Assumptions broken")):
        top.annotate(text, (0, place[k] - 1), xytext=(-5, 0), xycoords=("axes fraction", "data"), textcoords="offset points", va="center", ha="right", fontsize=FOREST, fontweight="bold")
    fig.supxlabel(name, fontsize=FOREST)
    fig.get_layout_engine().set(rect=(0.005, 0, 0.985, 1), wspace=0.07)
    handles = [Line2D([], [], ls="", marker=m, color=c, mec="white", mew=0.5, ms=np.sqrt(size) + 0.8, label=n) for n, c, m, size in METHODS.values()]
    fig.legend(handles=handles, loc="outside upper center", ncols=4, fontsize=FOREST, handletextpad=0.2, columnspacing=1.8)
    return fig


def figure2():
    a = ((-4, 12), range(-4, 13, 4), 1)
    return rows("off", 0, "Bias (percentage points)", (a, a))


def figure3():
    return rows("coverage", 95, "Coverage of the 95% interval (%)", (((0, 100), range(0, 101, 25), 1), ((70, 100), range(70, 101, 10), 1)))


def phq_shares():
    x = pd.read_csv(PAPER / "example-phq9/scores.csv")
    real = [x.well / x.well.sum(), x.sick / x.sick.sum()]
    best = (real[0].cumsum() - real[1].cumsum())[:27].max()
    edges = np.arange(27) + 0.5
    cdf = lambda d: norm.cdf((edges - 5) / 4 - d)
    d = brentq(lambda d: (cdf(0) - cdf(d)).max() - best, 0.2, 3.4)
    model = [np.diff(np.concatenate([[0], cdf(m), [1]])) for m in (0, d)]
    return real, model


def figure4():
    real, model = phq_shares()
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 3), sharey=True)
    for ax, r, m, name in zip(axes, real, model, ("Without major depression", "With major depression")):
        ax.bar(range(28), 100 * r, width=0.82, color=PALE_BLUE, gid="real")
        ax.plot(range(28), 100 * m, "-o", color=RED, lw=0.9, ms=2.2, mew=0, gid="model")
        ax.set_title(name, fontsize=TEXT, fontweight="bold")
        ax.set_xticks(range(0, 26, 5))
        ax.set_xlim(-0.8, 27.8)
        ax.grid(axis="y", color=GUIDE, lw=0.4)
        ax.set_axisbelow(True)
    axes[0].set(ylabel="People (%)", ylim=(0, 23), yticks=range(0, 21, 5))
    fig.supxlabel("PHQ-9 score", fontsize=TEXT)
    axes[1].legend(handles=[Patch(color=PALE_BLUE, label="Real scores"), Line2D([], [], color=RED, lw=0.9, marker="o", ms=2.2, mew=0, label="Working model")], loc="upper right", borderaxespad=0)
    return fig


if __name__ == "__main__":
    style()
    for f in (figure1, figure2, figure3, figure4):
        save_dg(f(), f.__name__, HERE)
