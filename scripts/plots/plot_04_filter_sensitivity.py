"""Figure for step 04: how far the unstated gene filter moves the DEG count."""
import pandas as pd
from _style import DOWN, INK, MUTED, UP, WIDTH, panel_title, plt, run


def build(res, data):
    g = pd.read_csv(res / "04_filter_sensitivity/filter_sensitivity_grid.csv")
    fig, ax = plt.subplots(figsize=(WIDTH, 3.8))
    ql_r = g[(g.test == "glmQLFTest") & g.robust]
    ql_n = g[(g.test == "glmQLFTest") & ~g.robust]
    lrt = g[g.test == "glmLRT"]
    for f, s in g.groupby("filter"):
        ax.plot([s.genes_tested.iloc[0]] * 2, [s.DEG.min(), s.DEG.max()], color="#c4c4bf", lw=1.2, zorder=1)
    ax.scatter(ql_n.genes_tested, ql_n.DEG, marker="s", s=34, facecolors="white", edgecolors=DOWN,
               lw=1.3, label="quasi-likelihood F", zorder=3)
    ax.scatter(ql_r.genes_tested, ql_r.DEG, marker="o", s=26, color=DOWN,
               label="quasi-likelihood F, robust", zorder=4)
    ax.scatter(lrt.genes_tested, lrt.DEG, marker="^", s=34, color=UP, label="likelihood ratio", zorder=3)
    pub = int(g.published.iloc[0])
    ax.axhline(pub, color=INK, lw=1.2, ls="--")
    ax.text(39800, pub - 4, f"published: {pub}", ha="right", va="top", fontsize=8)
    short = {"filterByExpr (default)": "edgeR default\n(used in step 3)",
             "filterByExpr min.count=5": "edgeR,\nmin.count 5",
             "CPM>1 in >=12 samples": "CPM > 1\nin ≥ 12",
             "CPM>0.5 in >=6 samples": "CPM > 0.5\nin ≥ 6", "any count > 0 (no filter)": "no filter"}
    for f, s in g.groupby("filter"):
        x = s.genes_tested.iloc[0]
        if "default" in f:
            ax.text(x - 600, s.DEG.mean() + 3, short[f], ha="right", va="center", fontsize=8)
        else:
            ax.text(x, s.DEG.max() + 7, short[f], ha="center", va="bottom", fontsize=8)
    ax.set(xlabel="genes left after filtering", ylabel="differentially expressed genes",
           xlim=(6500, 41000), ylim=(0, 240))
    ax.set_xticks(range(10000, 40001, 5000), [f"{k}k" for k in range(10, 41, 5)])
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.2), handletextpad=0.3)
    panel_title(ax, "The gene filter sets the count, and no combination reaches the published 40"
                if not (g.DEG == pub).any() else "Some combinations reach the published count")
    return fig


if __name__ == "__main__":
    run(build, "04_filter_sensitivity.png")
