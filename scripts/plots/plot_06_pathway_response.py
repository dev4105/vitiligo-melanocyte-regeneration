"""Figure for step 06: do the 27 candidates point to any pathway?"""
import numpy as np
import pandas as pd
from _style import DOWN, INK, NEUTRAL, NONRESPONDING, UP, WIDTH, letter, panel_title, plt, pretty, run


def build(res, data):
    d = res / "06_pathway_response"
    m = pd.read_csv(d / "ORA_matched_null_counts.csv")
    s = pd.read_csv(d / "ORA_label_swap_null.csv")
    g = pd.read_csv(d / "GSEA_ranked_list.csv.gz")

    fig = plt.figure(figsize=(WIDTH, 6.3))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.3], hspace=0.5, wspace=0.42)
    ax = fig.add_subplot(gs[0, 0])
    o, p = int(m.observed[0]), m.empirical_p[0]
    full = np.repeat(m.sets_called.values, m.draws.values)
    cap = int(np.percentile(full, 99))
    bins = np.arange(0, cap + 3, 2)
    share = np.histogram(np.minimum(full, cap + 1), bins=bins)[0] / len(full) * 100
    ax.bar(bins[:-1], share, width=1.8, align="edge", color="#c4c4bf")
    ax.axvline(o, color=NONRESPONDING, lw=2)
    ax.set_ylim(0, share.max() * 1.25)
    ax.text(0.97, 0.93, f"real list: {o} sets\np = {p:.2f}", transform=ax.transAxes,
            ha="right", va="top", fontsize=8)
    ax.set(xlabel=f"gene sets at p < 0.01 (top 1% of lists stacked at {cap}+)", ylabel="random lists (%)")
    panel_title(ax, "No more pathway hits than random lists")
    letter(ax, "a", dx=-0.13)

    ax = fig.add_subplot(gs[0, 1])
    s = s.sort_values("sets_p<0.01")
    y, obs = np.arange(len(s)), s.config.eq("OBSERVED").values
    v = s["sets_p<0.01"].values
    ax.barh(y, v, height=0.62, color=np.where(obs, NONRESPONDING, "#c4c4bf"))
    for a, b in zip(y, v):
        ax.text(b + 0.4, a, str(b), va="center", fontsize=7)
    ax.set_yticks(y, ["true labels" if q else c.replace(",", ", P") for q, c in zip(obs, s.config)])
    ax.set(xlabel="gene sets at p < 0.01", xlim=(0, v.max() * 1.15))
    rank = int((v >= v[obs][0]).sum())
    panel_title(ax, f"True labels rank {rank} of 8")
    letter(ax, "b", dx=-0.27)

    ax = fig.add_subplot(gs[1, :])
    q = g[g["FDR q-val"] < 0.25].copy()
    q["a"] = q.NES.abs()
    n = len(q)
    q = q.sort_values("a", ascending=False).head(12).sort_values("NES")
    y = np.arange(len(q))
    c = np.where(q.NES < 0, DOWN, UP)
    ax.hlines(y, 0, q.NES, color="#c4c4bf", lw=1.4)
    for mk, sel in (("v", q.NES.values < 0), ("^", q.NES.values > 0)):
        ax.scatter(q.NES.values[sel], y[sel], marker=mk, s=38, color=c[sel], zorder=3)
    for yy, (_, r) in zip(y, q.iterrows()):
        ax.text(r.NES + (0.07 if r.NES > 0 else -0.07), yy, f"{r['FDR q-val']:.2f}",
                va="center", ha="left" if r.NES > 0 else "right", fontsize=7)
    ax.axvline(0, color=NEUTRAL, lw=0.8)
    ax.set_yticks(y, [pretty(t, 52) for t in q.Term])
    ax.set(xlabel="normalised enrichment score (positive = higher in non-responding); number = FDR",
           xlim=(-2.7, 2.7), ylim=(-0.7, len(q) - 0.3))
    panel_title(ax, f"Rank-based test: {n} sets at the loose FDR < 0.25"
                    + (", strongest 12 shown" if n > 12 else ""), dx=-0.62)
    letter(ax, "c", dx=-0.64)
    fig.subplots_adjust(left=0.13)
    pos = ax.get_position()
    ax.set_position([0.46, pos.y0, 0.44, pos.height])
    return fig


if __name__ == "__main__":
    run(build, "06_pathway_response.png")
