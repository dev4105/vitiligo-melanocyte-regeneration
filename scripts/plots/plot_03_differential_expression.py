"""Figure for step 03: what changes in a lesion, and DEG counts against the paper."""
import numpy as np
import pandas as pd
from _style import DOWN, INK, MUTED, NEUTRAL, UP, WIDTH, letter, panel_title, plt, run

# gene: label offset in points, and side
LABELS = {"TRPM1": (-5, 0, "right"), "DCT": (0, 6, "center"), "BCAN": (-5, 0, "right"),
          "TYRP1": (-5, 3, "right"), "PMEL": (-5, -3, "right"), "MLANA": (-5, 0, "right"),
          "CXCL13": (-5, 0, "right"), "HBA2": (-5, 0, "right"), "HBM": (-5, 0, "right"),
          "POSTN": (5, 0, "left"), "LGR6": (5, 0, "left")}
ORDER = ["lesional_vs_healthy_control", "perilesional_vs_healthy_control",
         "non_lesional_vs_healthy_control", "lesional_vs_non_lesional",
         "lesional_vs_perilesional", "perilesional_vs_non_lesional"]


def build(res, data):
    d = res / "03_differential_expression"
    de = pd.read_csv(d / "DE_lesional_vs_non_lesional_paired_symbols.csv.gz", index_col=0)
    summ = pd.read_csv(d / "summary.csv")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(WIDTH, 3.7),
                                 gridspec_kw=dict(width_ratios=[1.12, 1], wspace=0.72))
    y = -np.log10(de.pvalue)
    hit = (de.padj_BH < 0.05) & (de.log2FC.abs() >= 1)
    up, dn = hit & (de.log2FC > 0), hit & (de.log2FC < 0)
    ax.scatter(de.log2FC[~hit], y[~hit], s=3, color="#c4c4bf", lw=0, rasterized=True)
    ax.scatter(de.log2FC[dn], y[dn], s=14, color=DOWN, marker="v", lw=0)
    ax.scatter(de.log2FC[up], y[up], s=14, color=UP, marker="^", lw=0)
    ax.axvline(0, color=NEUTRAL, lw=0.6)
    for x in (-1, 1):
        ax.axvline(x, color=NEUTRAL, lw=0.6, ls=":")
    for g, (dx, dy, ha) in LABELS.items():
        if g in de.index and hit[g]:
            ax.annotate(g, (de.log2FC[g], y[g]), xytext=(dx, dy), textcoords="offset points",
                        fontsize=8, style="italic", ha=ha, va="center")
    lim = np.ceil(de.log2FC.abs().max()) + 1
    ax.set(xlim=(-lim, lim), ylim=(-0.3, y.max() * 1.2),
           xlabel="log2 fold change, lesional vs own non-lesional", ylabel="−log10 p")
    ax.text(0.02, 0.98, f"{dn.sum()} named genes down", transform=ax.transAxes, va="top", color=DOWN, fontsize=9)
    ax.text(0.98, 0.98, f"{up.sum()} up", transform=ax.transAxes, va="top", ha="right", color=UP, fontsize=9)
    panel_title(ax, "Pigment genes fall furthest in a lesion")
    letter(ax, "a", dx=-0.12)

    pos = {c: i for i, c in enumerate(ORDER)}
    sty = {"unpaired": ("o", "#c4c4bf", "ours, unpaired", -0.2),
           "plate_adjusted": ("s", "#7d7d78", "ours, plate-adjusted", 0.0),
           "paired": ("D", DOWN, "ours, paired", 0.2)}
    for i in range(5):
        bx.axhline(i + 0.5, color="#e3e3de", lw=0.8, zorder=0)
    for m, (mk, c, lab, off) in sty.items():
        s = summ[summ.model == m]
        bx.scatter(s.DEG, s.contrast.map(pos) + off, marker=mk, s=26, color=c, label=lab, zorder=3)
    p = summ.drop_duplicates("contrast")
    bx.scatter(p.published, p.contrast.map(pos), marker="|", s=230, color=INK, lw=1.8,
               label="published", zorder=4)
    names = {"healthy_control": "control", "non_lesional": "non-lesional"}
    lab = []
    for c in ORDER:
        a, b = c.split("_vs_")
        lab.append(f"{names.get(a, a)}\nvs {names.get(b, b)}")
    bx.set(yticks=range(6), ylim=(5.6, -0.6), xlim=(-14, 480),
           xlabel="genes at FDR < 0.05 and |log2FC| ≥ 1")
    bx.set_yticklabels(lab)
    bx.legend(loc="lower right", handletextpad=0.3, borderaxespad=0.2, labelspacing=0.35)
    panel_title(bx, "Our gene counts against the paper's")
    letter(bx, "b", dx=-0.36)
    return fig


if __name__ == "__main__":
    run(build, "03_differential_expression.png")
