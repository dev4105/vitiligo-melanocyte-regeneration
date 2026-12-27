"""Figure for step 08: does each patient's own lesion show the shift?"""
import numpy as np
import pandas as pd
from _style import C, DOWN, INK, MUTED, NEUTRAL, UP, WIDTH, panel_title, plt, run


def build(res, data):
    d = res / "08_marker_panels"
    t = pd.read_csv(d / "panels_paired.csv")
    t = t[t.contrast == "lesional - non_lesional"].set_index("panel")
    sc = pd.read_csv(d / "panel_scores_per_sample.csv", index_col=0)
    w = {k: sc[sc.tissue == k].set_index("patient") for k in ("lesional", "non_lesional")}
    pts = sorted(set(w["lesional"].index) & set(w["non_lesional"].index))
    t = t.sort_values("mean_change")
    fig, ax = plt.subplots(figsize=(WIDTH * 0.97, 4.7))
    rng = np.random.default_rng(1)
    for i, (p, r) in enumerate(t.iterrows()):
        x = (w["lesional"].loc[pts, p] - w["non_lesional"].loc[pts, p]).values
        sig = r.BH < 0.05
        col = (DOWN if r.mean_change < 0 else UP) if sig else "#a3a39d"
        jit = rng.uniform(-0.17, 0.17, len(x))
        for mk, s in (("v", x < 0), ("^", x > 0)):
            ax.scatter(x[s], i + jit[s], marker=mk, s=15, color=col, alpha=0.65, lw=0)
        ax.plot([r.mean_change] * 2, [i - 0.33, i + 0.33], color=INK, lw=2.2)
        ax.text(3.3, i, f"{int(r.n_down)} down, {int(r.n_up)} up", va="center", fontsize=8)
        ax.text(5.35, i, f"{r.BH:.2g}" if r.BH >= 0.001 else f"{r.BH:.0e}".replace("e-0", "e−"),
                va="center", fontsize=8, fontweight="bold" if sig else "normal")
    ax.axvline(0, color=NEUTRAL, lw=0.8)
    names = {"immune / IFN": "immune / interferon", "PDE": "phosphodiesterase",
             "adhesion / BM": "adhesion / basement membrane", "KC differentiation": "keratinocyte differentiation",
             "HF structure": "hair-follicle structure"}
    ax.set_yticks(range(len(t)), [names.get(p, p) for p in t.index], fontsize=8)
    ax.set(xlim=(-4.2, 6.2), ylim=(len(t) - 0.4, -1.2),
           xlabel="change in panel score, lesional minus own non-lesional (mean z); bar = mean")
    ax.xaxis.set_label_coords(0.36, -0.09)
    ax.set_xticks([-4, -3, -2, -1, 0, 1, 2, 3])
    ax.spines["bottom"].set_bounds(-4, 3)
    ax.text(3.3, -0.85, f"patients (n = {len(pts)})", fontsize=8, color=MUTED)
    ax.text(5.35, -0.85, "FDR", fontsize=8, color=MUTED)
    panel_title(ax, "Per patient, pigment and immune genes fall in the lesion; proliferation rises")
    return fig


if __name__ == "__main__":
    run(build, "08_marker_panels.png")
