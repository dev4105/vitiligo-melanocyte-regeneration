"""
08_marker_panels.py - per-patient marker panel scoring in GSE311770.

Why this is a separate step
---------------------------
A panel mean can be carried by one or two extreme genes. The stricter question
is whether EACH patient's own lesion shows the shift, and several panels that
look significant on the pooled mean fail it. This script asks that question for
every panel and reports both directions explicitly.

On direction columns
--------------------
An earlier version of this table carried a single `n_down` column. Read beside
a positive mean change that is actively misleading: `n_down = 7/24` on a panel
that rose means 17 of 24 patients went UP, not 7. That mislabel propagated into
the summary tables and understated the proliferation result threefold. This
version writes `n_up`, `n_down` and `n_consistent_with_mean`, so the direction
cannot be misread.

Comparisons made
----------------
  paired, within patient   lesional vs non-lesional, perilesional vs non-lesional,
                           lesional vs perilesional
  unpaired, vs control     each patient tissue against the healthy controls

Usage
-----
  python 08_marker_panels.py \
      --counts ../data/GSE311770_rsem_gene_counts.tsv.gz \
      --sample-sheet ../data/GSE311770_sample_sheet.csv \
      --annotation ../data/annotation/ensembl_to_symbol.csv.gz \
      --out ../results/08_marker_panels
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st

import common as C

PANELS = {
    "melanocyte": ["TYR", "TYRP1", "DCT", "PMEL", "MLANA", "MITF", "KIT", "SOX10",
                   "OCA2", "TRPM1", "SLC24A5"],
    "immune / IFN": ["CXCL9", "CXCL10", "CXCL11", "CXCL13", "STAT1", "IRF1", "GZMB",
                     "CD8A", "CD3G", "CD247", "CD28", "KLRD1", "TIGIT", "CD226",
                     "C1QB", "IL32", "GBP4", "GBP5", "WARS", "TNFRSF1B"],
    "proliferation": ["MKI67", "MYC", "E2F1", "CCNB1", "CDK1", "PCNA", "TOP2A",
                      "AURKA", "BUB1", "CCNA2", "MCM2", "RRM2"],
    "bulge stem cell": ["KRT15", "KRT19", "SOX9", "LHX2", "NFATC1", "CD200", "LGR5",
                        "LGR6", "CD34", "FZD1"],
    "HF structure": ["KRT25", "KRT27", "KRT28", "KRT31", "KRT32", "KRT33A", "KRT35",
                     "KRT71", "KRT75", "KRT85", "DSG4", "TCHH", "LGALS7", "SHH",
                     "GLI1", "WNT10B", "MSX2", "HOXC13"],
    "adhesion / BM": ["ITGB1", "ITGA6", "ITGA3", "COL4A1", "COL4A2", "LAMA3", "LAMB3",
                      "LAMC2", "COL17A1", "CD151", "DST", "PLEC"],
    "Notch": ["NOTCH1", "NOTCH2", "HES1", "HEY1", "JAG1", "DLL1", "DLK2", "DLX1",
              "MAML1", "RBPJ"],
    "KC differentiation": ["KRT1", "KRT10", "FLG", "LOR", "IVL", "TGM1", "TGM3",
                           "HRNR", "SPRR1B", "CASP14"],
    "senescence": ["CDKN1A", "CDKN2A", "GLB1", "IL6", "IL1B", "SERPINE1", "TP53"],
    "WNT": ["WNT5A", "AXIN2", "LEF1", "TCF7", "CTNNB1", "DKK1", "DKK3", "SFRP1",
            "WIF1", "DACT1"],
    "PDE": ["PDE4B", "PDE4A", "PDE4D", "PDE3B", "PDE1B", "PDE7A", "PDE8A"],
    "haemoglobin": ["HBA1", "HBA2", "HBM", "HBB", "HBD", "ALAS2", "AHSP", "SLC4A1"],
}

PAIRED = [("lesional", "non_lesional"), ("perilesional", "non_lesional"),
          ("lesional", "perilesional")]


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--sample-sheet", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--out", default="results/08_marker_panels")
    return ap.parse_args()


def main():
    a = parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    ct = pd.read_csv(a.counts, sep="\t", index_col=0)
    ss = pd.read_csv(a.sample_sheet)
    m = pd.read_csv(a.annotation)
    sym = dict(zip(m.ensembl_id.astype(str), m.gene_symbol.astype(str)))
    ct.index = [sym.get(str(g).split(".")[0], str(g)) for g in ct.index]
    ct = ct.groupby(level=0).sum()
    cpm = np.log2(ct / ct.sum() * 1e6 + 1)
    print(f"{ct.shape[0]:,} genes x {ct.shape[1]} samples")

    def score(genes):
        g = sorted(set(x for x in genes if x in cpm.index))   # dedupe
        if not g:
            return None, 0
        z = cpm.loc[g]
        return ((z.T - z.mean(axis=1)) / z.std(axis=1).replace(0, np.nan)).T.mean(), len(g)

    groups = {t: ss.loc[ss.tissue == t, "sample"].tolist() for t in ss.tissue.unique()}
    print({k: len(v) for k, v in groups.items()})

    # ---- paired, within patient -------------------------------------------
    rows = []
    for nm, panel in PANELS.items():
        s, n = score(panel)
        if s is None:
            continue
        for a_t, b_t in PAIRED:
            pr = (ss[ss.tissue.isin([a_t, b_t])]
                  .pivot_table(index="patient", columns="tissue",
                               values="sample", aggfunc="first").dropna())
            if not len(pr):
                continue
            d = s[pr[a_t]].values - s[pr[b_t]].values
            d = d[np.isfinite(d)]
            if len(d) < 3:
                continue
            t = st.ttest_1samp(d, 0)
            w = st.wilcoxon(d) if len(d) > 5 else None
            n_up, n_dn = int((d > 0).sum()), int((d < 0).sum())
            rows.append({
                "panel": nm, "contrast": f"{a_t} - {b_t}", "n_genes": n,
                "n_patients": len(d), "mean_change": d.mean(),
                "n_up": n_up, "n_down": n_dn,
                "n_consistent_with_mean": n_up if d.mean() > 0 else n_dn,
                "direction": "up" if d.mean() > 0 else "down",
                "t": t.statistic, "p_ttest": t.pvalue,
                "p_wilcoxon": w.pvalue if w else np.nan,
            })
    paired = pd.DataFrame(rows)
    for c in paired["contrast"].unique():
        msk = paired["contrast"] == c
        paired.loc[msk, "BH"] = C.bh(paired.loc[msk, "p_ttest"].values)
    paired = paired.sort_values(["contrast", "p_ttest"])
    paired.to_csv(out / "panels_paired.csv", index=False)

    for c in paired["contrast"].unique():
        sub = paired[paired["contrast"] == c]
        print(f"\n=== {c} (paired, within patient) ===")
        print(sub[["panel", "n_genes", "mean_change", "n_up", "n_down",
                   "direction", "p_ttest", "BH"]].to_string(
            index=False, formatters={"mean_change": "{:+.3f}".format,
                                     "p_ttest": "{:.3g}".format, "BH": "{:.3g}".format}))

    # ---- unpaired, each tissue vs healthy control --------------------------
    rows = []
    hc_name = "healthy_control"
    if hc_name in groups:
        for nm, panel in PANELS.items():
            s, n = score(panel)
            if s is None:
                continue
            hc = s[groups[hc_name]].dropna()
            for t_name in [g for g in groups if g != hc_name]:
                x = s[groups[t_name]].dropna()
                tt = st.ttest_ind(x, hc, equal_var=False)
                u = st.mannwhitneyu(x, hc, alternative="two-sided")
                rows.append({
                    "panel": nm, "tissue": t_name, "n_genes": n,
                    "mean_tissue": x.mean(), "mean_control": hc.mean(),
                    "difference": x.mean() - hc.mean(),
                    "direction": "up" if x.mean() > hc.mean() else "down",
                    "t_welch": tt.statistic, "p_welch": tt.pvalue,
                    "p_mannwhitney": u.pvalue,
                })
        vs = pd.DataFrame(rows)
        for t_name in vs["tissue"].unique():
            msk = vs["tissue"] == t_name
            vs.loc[msk, "BH"] = C.bh(vs.loc[msk, "p_welch"].values)
        vs = vs.sort_values(["tissue", "p_welch"])
        vs.to_csv(out / "panels_vs_control.csv", index=False)
        print("\n=== each tissue vs healthy control (unpaired) ===")
        print(vs[["panel", "tissue", "difference", "direction",
                  "p_welch", "p_mannwhitney", "BH"]].to_string(
            index=False, formatters={"difference": "{:+.3f}".format,
                                     "p_welch": "{:.3g}".format,
                                     "p_mannwhitney": "{:.3g}".format,
                                     "BH": "{:.3g}".format}))

    # ---- per-sample scores, for plotting downstream ------------------------
    sc = {}
    for nm, panel in PANELS.items():
        s, n = score(panel)
        if s is not None:
            sc[nm] = s
    sheet = ss.set_index("sample")
    scores = pd.DataFrame(sc)
    scores["tissue"] = sheet["tissue"].reindex(scores.index)
    scores["patient"] = sheet["patient"].reindex(scores.index)
    scores.to_csv(out / "panel_scores_per_sample.csv")

    print(f"\nWritten to {out.resolve()}")


if __name__ == "__main__":
    main()
