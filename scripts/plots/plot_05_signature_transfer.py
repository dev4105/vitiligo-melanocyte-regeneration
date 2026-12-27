"""Figure for step 05: is the lesional signature lower in lesions that failed?"""
import numpy as np
import pandas as pd
from _style import INK, NEUTRAL, NONRESPONDING, WIDTH, letter, num, panel_title, plt, pval, run

MARK = ["o", "s", "^", "D"]


def build(res, data):
    d = res / "05_signature_transfer"
    dec = pd.read_csv(d / "melanocyte_decomposition.csv").set_index("signature")
    hist = pd.read_csv(d / "random_set_null_hist.csv")
    parts = ["whole", "melanocyte-only", "melanocyte-free"]
    rows = [dec.loc[f"DISEASE down in lesional [{p}]"] for p in parts]

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(WIDTH, 3.4), gridspec_kw=dict(wspace=0.3))
    for i, r in enumerate(rows):
        v = [r[f"P{k}_NR_minus_R"] for k in range(1, 5)]
        ax.plot([i - 0.27, i + 0.27], [r.diff_NR_minus_R] * 2, color=INK, lw=2.2, zorder=2)
        for k, x in enumerate(v):
            ax.scatter(i - 0.18 + 0.12 * k, x, marker=MARK[k], s=34, color=NONRESPONDING,
                       edgecolors="white", lw=0.6, zorder=3, label=f"P{k+1}" if i == 0 else None)
    ax.axhline(0, color=NEUTRAL, lw=0.8)
    ax.set(xticks=range(3), xlim=(-0.5, 2.5), ylabel="score, non-responding\nminus responding (mean z)")
    ax.set_xticklabels([f"{p}\n{int(r.n_genes)} genes\n{int(r.n_patients_NR_lower)} of 4 lower\np = {r.signflip_p:.3g}"
                        for p, r in zip(["whole", "melanocyte", "melanocyte-free"], rows)], fontsize=8)
    ax.set_xlabel("p: exact sign-flip over 4 patients (0.125 is its floor)", fontsize=8)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, max(hi, 0.35))
    ax.legend(loc="lower right", ncol=2, handletextpad=0.1, columnspacing=0.8, title="patient",
              title_fontsize=8)
    panel_title(ax, "Lesional signature, patient by patient")
    letter(ax, "a", dx=-0.17)

    key = "DISEASE down in lesional [melanocyte-free]"
    h, r = hist[hist.signature == key], dec.loc[key]
    bx.bar(h.left, h.draws / 1000, width=h.right - h.left, align="edge", color="#c4c4bf")
    bx.axvline(r.diff_NR_minus_R, color=NONRESPONDING, lw=2)
    top = h.draws.max() / 1000
    bx.set_ylim(0, top * 1.22)
    bx.annotate(f"signature {num(r.diff_NR_minus_R)}\nrandom-set p = {pval(r.random_set_p)}",
                (r.diff_NR_minus_R, top * 1.16), xytext=(6, 0), textcoords="offset points",
                va="top", fontsize=8)
    bx.set(xlabel="score, non-responding minus responding (mean z)", ylabel="random lists (thousands)")
    bx.axvline(0, color=NEUTRAL, lw=0.8)
    panel_title(bx, f"Melanocyte-free part vs random lists")
    letter(bx, "b", dx=-0.12)
    return fig


if __name__ == "__main__":
    run(build, "05_signature_transfer.png")
