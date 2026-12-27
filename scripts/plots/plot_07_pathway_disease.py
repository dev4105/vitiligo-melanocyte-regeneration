"""Figure for step 07: which pathways fall and rise in a lesion."""
import numpy as np
import pandas as pd
from _style import DOWN, INK, MUTED, NEUTRAL, UP, WIDTH, letter, panel_title, plt, pretty, run


def build(res, data):
    d = res / "07_pathway_disease"
    nul = pd.read_csv(d / "ORA_random_null.csv").set_index("stratum")
    g = pd.read_csv(d / "GSEA.csv.gz")
    both = pd.read_csv(d / "GSEA_both_datasets.csv")

    fig = plt.figure(figsize=(WIDTH, 6.6))
    axA = fig.add_axes([0.24, 0.70, 0.27, 0.23])
    axC = fig.add_axes([0.66, 0.70, 0.27, 0.23])
    axB = fig.add_axes([0.46, 0.07, 0.47, 0.51])

    keep = ["down in lesional [whole]", "down in lesional [melanocyte-only]",
            "down in lesional [melanocyte-free]", "up in lesional [whole]"]
    lab = ["down, all", "down, melanocyte genes", "down, melanocyte-free", "up, all"]
    q = nul.loc[keep]
    y = np.arange(4)
    axA.barh(y, q.n_sets_BH_sig, height=0.6, color=[DOWN] * 3 + [UP])
    axA.scatter(q.random_95th, y, marker="|", s=170, color=INK, lw=1.8, zorder=3,
                label="95th percentile\nof random lists")
    for yy, v in zip(y, q.n_sets_BH_sig):
        axA.text(v + 1.4, yy, str(int(v)), va="center", fontsize=8)
    axA.set_yticks(y, [f"{a}\n({int(k)} genes)" for a, k in zip(lab, q.n_genes)])
    axA.set(ylim=(3.6, -0.6), xlim=(-1.5, q.n_sets_BH_sig.max() * 1.25), xlabel="gene sets at FDR < 0.05")
    axA.legend(loc="lower right", handletextpad=0.1, borderaxespad=0.1)
    panel_title(axA, "Enriched sets in the lesional gene list", dx=-0.62)
    letter(axA, "a", dx=-0.70)

    r = np.corrcoef(both.NES_GSE311770, both.NES_GSE256271)[0, 1]
    axC.axhline(0, color=NEUTRAL, lw=0.7)
    axC.axvline(0, color=NEUTRAL, lw=0.7)
    axC.scatter(both.NES_GSE311770, both.NES_GSE256271, s=5, color="#a9a9a3", lw=0)
    sig = both[(both["FDR q-val_GSE311770"] < 0.25) & (both["FDR q-val_GSE256271"] < 0.25)]
    axC.scatter(sig.NES_GSE311770, sig.NES_GSE256271, s=22, color=INK, marker="D",
                label=f"FDR < 0.25 in both: {len(sig)}")
    axC.legend(loc="upper left", bbox_to_anchor=(-0.03, 0.93), handletextpad=0.1, borderaxespad=0)
    axC.set(xlabel="lesional vs non-lesional (NES)", ylabel="non-responding vs\nresponding (NES)",
            xlim=(-3, 3), ylim=(-2.6, 4.2))
    axC.text(0.03, 0.97, f"r = {r:+.2f}, {len(both)} sets",
             transform=axC.transAxes, va="top", fontsize=8)
    panel_title(axC, "The two cohorts barely agree", dx=-0.1)
    letter(axC, "b", dx=-0.2)

    s = g[g["FDR q-val"] < 0.05]
    neg = s[s.NES < 0].sort_values("NES").head(9)
    pos = s[s.NES > 0].sort_values("NES", ascending=False).head(7)
    show = pd.concat([pos, neg.iloc[::-1]]).iloc[::-1]
    y = np.arange(len(show))
    axB.hlines(y, 0, show.NES, color="#c4c4bf", lw=1.4)
    for mk, col, sel in (("v", DOWN, show.NES.values < 0), ("^", UP, show.NES.values > 0)):
        axB.scatter(show.NES.values[sel], y[sel], marker=mk, s=36, color=col, zorder=3)
    axB.axvline(0, color=NEUTRAL, lw=0.8)
    axB.set_yticks(y, [pretty(t, 44) for t in show.Term])
    axB.set(xlabel="normalised enrichment score, lesional vs own non-lesional", xlim=(-3, 3),
            ylim=(-0.7, len(show) - 0.3))
    n_neg, n_pos = int((s.NES < 0).sum()), int((s.NES > 0).sum())
    panel_title(axB, f"Strongest sets at FDR < 0.05 ({n_neg} fall, {n_pos} rise): top 9 and top 7", dx=-0.86)
    letter(axB, "c", dx=-0.90)
    return fig


if __name__ == "__main__":
    run(build, "07_pathway_disease.png")
