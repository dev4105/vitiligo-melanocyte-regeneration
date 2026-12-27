"""
Shared look and command line for the figures. Not run directly.

Every plot_0X_*.py reads only the result tables of the script with the same
number, so a figure can be redrawn without re-running any analysis:

    python plots/plot_03_differential_expression.py --results ../results --data ../data --out ../figures
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import common as C  # noqa: E402,F401

RESPONDING, NONRESPONDING = "#2a78d6", "#c8500f"
DOWN, UP, NEUTRAL, INK = "#2a78d6", "#c8500f", "#8a8a86", "#222222"
MUTED = "#5f5f5b"
TISSUE = {   # colour, marker, label: never colour alone
    "healthy_control": ("#1b8f64", "D", "healthy control"),
    "non_lesional": ("#c98900", "s", "non-lesional"),
    "perilesional": ("#6250d6", "^", "perilesional"),
    "lesional": ("#c9302f", "o", "lesional"),
}
WIDTH = 7.2          # inches: a full page width

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.titlelocation": "left", "axes.titleweight": "regular",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "figure.dpi": 150, "savefig.dpi": 300,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.05, "axes.axisbelow": True,
})


def num(x, fmt="+.2f"):
    """A signed number with a real minus sign."""
    return format(x, fmt).replace("-", "\u2212")


def pval(p):
    """p to two figures, never as a bare zero."""
    if p < 0.00095:
        m, e = f"{p:.0e}".split("e")
        return f"{m}×10$^{{{int(e)}}}$"
    return f"{p:.2g}" if p < 0.095 else f"{p:.2f}"


def letter(ax, s, dx=-0.02, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold",
            ha="right", va="bottom")


def panel_title(ax, s, dx=0.0):
    ax.set_title(s, pad=8, x=dx)


WORDS = {"ifn": "IFN", "myc": "MYC", "e2f": "E2F", "g2m": "G2M", "rrna": "rRNA", "mrna": "mRNA",
         "tcr": "TCR", "iga": "IgA", "dna": "DNA", "nk": "NK", "v1": "V1", "v2": "V2", "hiv": "HIV",
         "g1": "G1", "sars": "SARS", "cov": "CoV", "gpr143": "GPR143", "pd": "PD", "b": "B", "t": "T"}


def pretty(name, width=44):
    """MSigDB set name to words, with its source in brackets."""
    src, _, rest = name.partition("_")
    s = " ".join(WORDS.get(w, w) for w in rest.lower().split("_"))
    if s.split(" ")[0] not in WORDS.values():
        s = s[:1].upper() + s[1:]
    s = s.replace("G1 s transition", "G1/S transition").replace("SARS CoV 2", "SARS-CoV-2")
    return (s if len(s) <= width else s[:width - 1].rstrip() + "…") + f" ({src})"


def run(build, name):
    ap = argparse.ArgumentParser(description=f"Draw {name}")
    ap.add_argument("--results", default="../results")
    ap.add_argument("--data", default="../data")
    ap.add_argument("--out", default="../figures")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    fig = build(Path(a.results), Path(a.data))
    fig.savefig(out / name)
    plt.close(fig)
    print(f"   {out / name}")
