"""Figure for step 02: where every sample sat, and which skin each patient gave."""
import numpy as np
import pandas as pd
from _style import MUTED, TISSUE, WIDTH, letter, panel_title, plt, run


def build(res, data):
    ss = pd.read_csv(data / "GSE311770_sample_sheet.csv")
    fig = plt.figure(figsize=(WIDTH, 4.9))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.5, 0.62], hspace=0.78, wspace=0.14)
    for k, plate in enumerate(["plate_1", "plate_2"]):
        ax = fig.add_subplot(gs[0, k])
        s = ss[ss.plate == plate]
        gx, gy = np.meshgrid(range(1, 13), range(8))
        ax.scatter(gx, gy, s=72, facecolors="none", edgecolors="#dcdcd7", lw=0.6)
        for t, (c, m, lab) in TISSUE.items():
            q = s[s.tissue == t]
            ax.scatter(q.well_col, q.well_row.map(lambda r: ord(r) - 65), s=46, color=c,
                       marker=m, label=lab)
        ax.set(xlim=(0.3, 12.7), ylim=(7.7, -0.7), xticks=range(1, 13), yticks=range(8))
        ax.set_yticklabels(list("ABCDEFGH") if k == 0 else [])
        ax.tick_params(length=0)
        ax.spines[:].set_visible(False)
        n = s.tissue.value_counts()
        panel_title(ax, f"Plate {k+1}: {len(s)} samples, {n['lesional']} lesional, "
                        f"{n['healthy_control']} control")
        ax.set_xlabel("well column")
        if k == 0:
            letter(ax, "a", dx=-0.07)
            h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 0.4),
               handletextpad=0.2, columnspacing=1.6)

    ax = fig.add_subplot(gs[1, :])
    v = ss[ss.tissue != "healthy_control"]
    regions = ["lesional", "perilesional", "non_lesional"]
    have = v.assign(x=1).pivot_table(index="patient", columns="tissue", values="x", fill_value=0)
    have = have[regions]
    have = have.loc[have.sum(axis=1).sort_values(ascending=False, kind="stable").index]
    for r, t in enumerate(regions):
        c, m, lab = TISSUE[t]
        on = have[t].values == 1
        ax.scatter(np.flatnonzero(on), [r] * on.sum(), s=44, color=c, marker=m)
        ax.scatter(np.flatnonzero(~on), [r] * (~on).sum(), s=30, marker="x", color=MUTED, lw=1)
        ax.text(len(have) - 0.2, r, f"{on.sum()} of {len(have)}", va="center", fontsize=8)
    ax.set(xlim=(-0.8, len(have) + 1.6), ylim=(2.6, -0.6), yticks=range(3),
           xlabel="28 patients (one column each; × = not sampled)")
    ax.set_yticklabels([TISSUE[t][2] for t in regions], fontsize=8)
    ax.set_xticks([])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    full = int((have.sum(axis=1) == 3).sum())
    panel_title(ax, f"{full} of {len(have)} patients gave all three skin regions")
    letter(ax, "b", dx=-0.1)
    return fig


if __name__ == "__main__":
    run(build, "02_sample_sheet.png")
