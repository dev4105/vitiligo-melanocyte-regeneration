"""Figure for step 01: are the 2024 candidates measured ratios or detection gaps?"""
import numpy as np
import pandas as pd
from _style import NEUTRAL, INK, NONRESPONDING, WIDTH, letter, panel_title, plt, run


def build(res, data):
    d = res / "01_candidate_audit"
    top = pd.read_csv(d / "top10_detection.csv", index_col=0)
    null = pd.read_csv(d / "allornothing_null.csv")
    wnt = pd.read_csv(d / "wnt_test.csv")
    member = pd.read_csv(d / "wnt_membership.csv")

    fig = plt.figure(figsize=(WIDTH, 6.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.55, wspace=0.42)

    # a. raw reads per sample
    ax = fig.add_subplot(gs[0, :])
    cols = [f"P{i}_R_reads" for i in range(1, 5)] + [f"P{i}_NR_reads" for i in range(1, 5)]
    M = top[cols].values
    x = np.r_[np.arange(4), np.arange(4) + 4.35]
    v = np.log2(M + 1) / np.log2(M.max() + 1)
    for i in range(M.shape[0]):
        for j in range(8):
            zero = M[i, j] == 0
            ax.add_patch(plt.Rectangle((x[j] - 0.48, i - 0.44), 0.96, 0.88, lw=0.5,
                         ec="#cfcfca", fc="white" if zero else plt.cm.Blues(0.12 + 0.75 * v[i, j])))
            ax.text(x[j], i, str(int(M[i, j])), ha="center", va="center", fontsize=8,
                    color="white" if (not zero and v[i, j] > 0.62) else (NEUTRAL if zero else INK))
    ax.set(xlim=(-0.6, 7.95), ylim=(9.6, -0.6), yticks=range(10), xticks=x)
    ax.set_yticklabels(top.index, style="italic", fontsize=8)
    ax.set_xticklabels([f"P{i}" for i in (1, 2, 3, 4)] * 2)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    ax.text(1.5, 11.15, "responding lesions", ha="center", fontsize=9)
    ax.text(5.85, 11.15, "non-responding lesions", ha="center", fontsize=9)
    panel_title(ax, "Every top-ten candidate is read in one group and at zero in the other (raw reads)")
    letter(ax, "a", dx=-0.09)

    # b. label swaps
    ax = fig.add_subplot(gs[1, 0])
    s = null.sort_values("total")
    y = np.arange(len(s))
    obs = s.config.eq("OBSERVED").values
    ax.barh(y, s.total, height=0.62, color=np.where(obs, NONRESPONDING, "#c4c4bf"))
    ax.scatter(s.expected_from_detection_rates, y, marker="|", s=90, color=INK, lw=1.6,
               label="expected from each\nsample's detection rate", zorder=3)
    for yy, t in zip(y, s.total):
        ax.text(t + 0.8 if t > 12 else t + 0.8, yy, str(t), va="center", fontsize=7,
                bbox=dict(fc="white", ec="none", pad=0.6), zorder=4)
    ax.set_yticks(y, ["true labels" if o else c.replace("swap P", "swap P").replace(",", ", P")
                      for o, c in zip(obs, s.config)])
    ax.set(xlabel="all-or-nothing genes", xlim=(0, 62), ylim=(-0.6, 7.6))
    ax.legend(loc="lower right", handletextpad=0.3, borderaxespad=0)
    rank = int((null.total >= null.total[0]).sum())
    panel_title(ax, f"True labels rank {rank} of 8 against shuffled labels")
    letter(ax, "b", dx=-0.24)

    # c. WNT
    ax = fig.add_subplot(gs[1, 1])
    k, o = wnt.wnt_genes_in_random_list, int(wnt.observed[0])
    share = 100 * wnt.draws / wnt.draws.sum()
    ax.bar(k, share, width=0.7, color=np.where(k >= o, NONRESPONDING, "#c4c4bf"))
    for a, b in zip(k, share):
        if b >= 0.5:
            ax.text(a, b + 1.2, f"{b:.0f}%", ha="center", fontsize=7)
    ax.set(xlabel="WNT-annotated genes in a list of ten", ylabel="random lists (%)",
           ylim=(0, share.max() * 1.2), xticks=range(int(k.max()) + 1))
    names = ", ".join(f"$\\it{{{g}}}$" for g in member.gene[member.in_curated_WNT_set])
    ax.text(0.98, 0.93, f"the ten candidates hold {o}:\n{names}\np = {wnt.p[0]:.2f}",
            transform=ax.transAxes, ha="right", va="top", fontsize=8)
    panel_title(ax, "WNT genes: "
                    + ("not clearly above chance" if wnt.p[0] > 0.05 else "more than chance"))
    letter(ax, "c", dx=-0.15)
    return fig


if __name__ == "__main__":
    run(build, "01_candidate_audit.png")
