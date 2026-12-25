from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

DG_INK = "#1d1d1b"
DG_PALETTES = {
    "set1": ["#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00", "#a65628"],
    "npg": ["#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85"],
    "lancet": ["#00468B", "#ED0000", "#42B540", "#0099B4", "#925E9F", "#FDAF91", "#AD002A", "#ADB6B6", "#1B1919"],
    "nejm": ["#BC3C29", "#0072B5", "#E18727", "#20854E", "#7876B1", "#6F99AD", "#FFDC91", "#EE4C97"],
    "jama": ["#374E55", "#DF8F44", "#00A1D5", "#B24745", "#79AF97", "#6A6599", "#80796B"],
    "wong": ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000"],
    "petroff": ["#3F90DA", "#FFA90E", "#BD1F01", "#94A4A2", "#832DB6", "#A96B59", "#E76300", "#B9AC70", "#717581", "#92DADD"],
    "petroff6": ["#5790FC", "#F89C20", "#E42536", "#964A8B", "#9C9CA1", "#7A21DD"],
    "petroff8": ["#1845FB", "#FF5E02", "#C91F16", "#C849A9", "#ADAD7D", "#86C8DD", "#578DFF", "#656364"],
    "seq6": ["#5790FC", "#A8530C", "#E6BEB1", "#6A567E", "#ABA5DD", "#55815F"],
    "seq8": ["#5790FC", "#A8530C", "#E6BEB1", "#6A567E", "#ABA5DD", "#55815F", "#7BCC57", "#D189A6"],
    "r4": ["#000000", "#DF536B", "#61D04F", "#2297E6", "#28E2E5", "#CD0BBC", "#F5C710", "#9E9E9E"],
    "tableau": ["#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC"],
    "dark3": ["#E16A86", "#C7821C", "#909800", "#00A846", "#00AD9A", "#00A2D3", "#9183E6", "#D766C9"],
    "nored6": ["#3C78D8", "#E4B2D7", "#804D75", "#2AC28A", "#9D8CCC", "#A9779D"],
    "nored8": ["#3C78D8", "#E4B2D7", "#804D75", "#2AC28A", "#9D8CCC", "#2C7556", "#A9779D", "#879BF6"],
}
DG_SET1 = DG_PALETTES["set1"]
HAIRLINE = 0.5


def apply_theme(palette="petroff6"):
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 12,
        "text.color": DG_INK,
        "axes.edgecolor": DG_INK,
        "axes.labelcolor": DG_INK,
        "axes.labelsize": 12,
        "axes.linewidth": HAIRLINE,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.prop_cycle": mpl.cycler(color=DG_PALETTES[palette]),
        "xtick.color": DG_INK,
        "ytick.color": DG_INK,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "xtick.major.width": HAIRLINE,
        "ytick.major.width": HAIRLINE,
        "legend.frameon": False,
        "legend.fontsize": 12,
        "legend.title_fontsize": 12,
        "lines.linewidth": 1.9,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "figure.figsize": (6, 4),
        "figure.constrained_layout.use": True,
        "savefig.dpi": 300,
    })


def save_dg(fig, name, out_dir):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{name}_py.pdf")
    plt.close(fig)
