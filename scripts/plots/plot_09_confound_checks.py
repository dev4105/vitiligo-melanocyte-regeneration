"""Figure for step 09: can something duller explain the immune result?"""
import numpy as np
import pandas as pd
from _style import DOWN, INK, NEUTRAL, NONRESPONDING, WIDTH, letter, num, panel_title, plt, pval, run


def build(res, data):
    d = res / "09_confound_checks"
    ch = pd.read_csv(d / "lesional_cohort_changes.csv", index_col=0)
    rg = pd.read_csv(d / "lesional_cohort_regressions.csv").set_index("confound")
    ck = pd.read_csv(d / "response_cohort_checks.csv").set_index("check")
    hist = pd.read_csv(d / "detection_matched_null_hist.csv")

    fig = plt.figure(figsize=(WIDTH, 5.5))
    gs = fig.add_gridspec(1, 3, top=0.95, bottom=0.60, wspace=0.16)
    gb = fig.add_gridspec(1, 2, top=0.42, bottom=0.08, wspace=0.34)
    spec = [("melanocyte loss", "melanocyte", "melanocyte change"),
            ("blood content", "haemoglobin", "haemoglobin change"),
            ("follicle content", "bulge stem cell", "bulge-gene change")]
    y = ch["immune / IFN"]
    for i, (k, col, lab) in enumerate(spec):
        ax = fig.add_subplot(gs[0, i])
        r, x = rg.loc[k], ch[col]
        ax.axhline(0, color=NEUTRAL, lw=0.7)
        ax.axvline(0, color=NEUTRAL, lw=0.7)
        xx = np.array([min(x.min(), 0), max(x.max(), 0)])
        ax.plot(xx, r.immune_change_at_zero + r.slope * xx, color=INK, lw=1.3)
        ax.scatter(x, y, s=16, color=DOWN, lw=0)
        ax.scatter([0], [r.immune_change_at_zero], marker="D", s=34, facecolors="white",
                   edgecolors=INK, lw=1.4, zorder=4)
        ax.set(xlabel=lab + " (mean z)", ylim=(y.min() - 0.25, 1.45))
        ax.margins(x=0.08)
        if i == 0:
            ax.set_ylabel("immune change (mean z)")
            letter(ax, "a", dx=-0.22)
        else:
            ax.set_yticklabels([])
        panel_title(ax, f"{k.capitalize()}: R² = {r.R2:.2f}")
        ax.text(0.03, 0.97, f"at zero change: {num(r.immune_change_at_zero)}\np = {pval(r.p_immune_change_at_zero)}",
                transform=ax.transAxes, ha="left", va="top", fontsize=8,
                bbox=dict(fc="white", ec="none", pad=1))

    ax = fig.add_subplot(gb[0, 0])
    h, r = hist[hist.check == "random lists, detection-matched"], ck.loc["random lists, detection-matched"]
    ax.bar(h.left, h.draws / 1000, width=h.right - h.left, align="edge", color="#c4c4bf")
    ax.axvline(r.diff_NR_minus_R, color=NONRESPONDING, lw=2)
    ax.set(ylim=(0, h.draws.max() / 1000 * 1.45), ylabel="random lists (thousands)",
           xlabel="non-responding minus responding (mean z)")
    ax.text(0.98, 0.97, f"random mean {num(r.random_set_mean)}\nsignature {num(r.diff_NR_minus_R)}, p = {pval(r.random_set_p)}\n"
            f"without patient 1, p = {ck.loc['without patient P1'].random_set_p:.2f}",
            transform=ax.transAxes, ha="right", va="top", fontsize=8)
    panel_title(ax, "Signature against matched random lists")
    letter(ax, "b", dx=-0.14)

    ax = fig.add_subplot(gb[0, 1])
    pp = pd.read_csv(d / "response_cohort_per_patient.csv")
    x = np.arange(len(pp))
    ax.bar(x, pp["matched_random_97.5pct"] - pp["matched_random_2.5pct"], bottom=pp["matched_random_2.5pct"],
           width=0.55, color="#d9d9d4", label="95% of matched\nrandom lists")
    ax.scatter(x, pp.signature, s=46, color=NONRESPONDING, marker="D", zorder=3, label="signature")
    ax.axhline(0, color=NEUTRAL, lw=0.7)
    ax.set_xticks(x, [f"patient {k+1}" for k in x], fontsize=8)
    lo = min(pp.signature.min(), pp["matched_random_2.5pct"].min())
    hi = max(pp.signature.max(), pp["matched_random_97.5pct"].max())
    ax.set_ylim(lo - 0.12, hi + 0.42)
    ax.legend(loc="upper left", ncol=2, handletextpad=0.4, borderaxespad=0, columnspacing=1.2)
    ax.set_ylabel("change (mean z)", labelpad=1)
    panel_title(ax, f"Patient 1 carries {100 * pp.share_of_excess[0]:.0f}% of the excess")
    letter(ax, "c", dx=-0.12)
    return fig


if __name__ == "__main__":
    run(build, "09_confound_checks.png")
