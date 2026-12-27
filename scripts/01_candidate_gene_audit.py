"""
01_candidate_gene_audit.py  -  Task 1: audit ALL of the Goldstein et al. candidates,
not just PDE4B.

The question this script answers
--------------------------------
The paper highlighted PDE4B (and WNT10B, CSF2). Its Figure 3a lists ten top
candidates, and 27 transcripts passed the authors' FDR threshold. The natural
next step is "look at the other candidates too, find their pathways, and connect
those pathways to the result".

Before doing that, this script asks whether that candidate list is a list of
biology or a list of a technical artifact. The test is simple and decisive:

  For each candidate, how many of the 4 responding and 4 non-responding samples
  detected it at all?

If a gene is detected in 4/4 of one group and 0/4 of the other, its enormous
fold change (log2FC of 7-9, i.e. hundreds-fold) is a division by zero, not a
measured ratio. In a library where 40-66% of genes are zero, that pattern also
arises by chance. So the script compares the number of such genes under the
true labels with the number under every within-patient label swap, which is the
exact null for a paired design with 4 pairs (8 configurations, 2 of them
mirror images of each other).

It then tests the "the top candidates are all WNT-related" reading directly:
how many of the top 10 are actual members of curated WNT gene sets, and how
often would a random set of 10 genes score as well?

Inputs
------
  GSE256271_normalized_expression.csv.gz   (GEO supplementary table)
  gene set .gmt files in --gmt-dir

Outputs (written to --out)
--------------------------
  candidate_table.csv      every FDR-significant gene, fully annotated
  top10_detection.csv      the Figure 3a candidates, per-sample counts
  allornothing_null.csv    observed vs every label swap, with the count that
                           per-sample detection rates alone predict
  wnt_membership.csv       curated WNT membership of the ten candidates
  wnt_test.csv             that count against random gene lists
  plotted by plots/plot_01_candidate_audit.py

Usage
-----
  python 01_candidate_gene_audit.py \
      --table ../data/GSE256271_normalized_expression.csv.gz \
      --gmt-dir ../data/genesets --out ../results/01_candidate_audit
"""

from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

import common as C


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, help="GSE256271 supplementary CSV(.gz)")
    ap.add_argument("--out", default="results", help="output folder")
    ap.add_argument("--gmt-dir", default=None, help="folder of .gmt gene set files")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--n-random", type=int, default=20000)
    return ap.parse_args()


def load(table):
    """Load GSE256271 and split it into per-sample values and author statistics."""
    df, notes = C.read_gse_table(table)
    for n in notes:
        print(f"   note: {n}")
    samples = [c for c in df.columns if c.startswith("Patient_")]
    R = [c for c in samples if c.endswith("_Responding")]
    NR = [c for c in samples if c.endswith("NonResponding")]
    values = df[samples].astype(float)
    counts, size_factors = C.recover_raw_counts(values)
    author = df[[c for c in ("Ave Resp", "Ave Non", "log2FoldChange", "lfcSE",
                             "stat", "pvalue", "padj") if c in df.columns]]
    return df, values, counts, size_factors, author, R, NR


def classify(counts, R, NR):
    """Label each gene by its detection pattern across the two groups."""
    dR, dNR = (counts[R] > 0).sum(axis=1), (counts[NR] > 0).sum(axis=1)
    pattern = pd.Series("graded", index=counts.index, dtype=object)
    pattern[(dR == len(R)) & (dNR == 0)] = "R only (4/4 vs 0/4)"
    pattern[(dNR == len(NR)) & (dR == 0)] = "NR only (4/4 vs 0/4)"
    pattern[(dR == 0) & (dNR == 0)] = "never detected"
    partial = (pattern == "graded") & ((dR == 0) | (dNR == 0))
    pattern[partial] = "one group all-zero, other partial"
    return pattern, dR, dNR


def allornothing_null(counts, R, NR):
    """Count 4/4-vs-0/4 genes under the true labels and every label swap."""
    det = counts > 0
    pairs = list(zip(R, NR))
    rows = []
    # g1 holds the samples labelled non-responding under a configuration, g2 the
    # ones labelled responding. Under the true labels these are the real groups.
    for f in C.flip_configs(len(pairs)):
        g1 = [nr if s > 0 else r for (r, nr), s in zip(pairs, f)]
        g2 = [r if s > 0 else nr for (r, nr), s in zip(pairs, f)]
        a = det[g1].all(axis=1) & ~det[g2].any(axis=1)
        b = det[g2].all(axis=1) & ~det[g1].any(axis=1)
        rows.append({
            "config": ("OBSERVED" if (f > 0).all() else
                       "swap P" + ",".join(str(i + 1) for i, s in enumerate(f) if s < 0)),
            "only_in_NR_as_labelled": int(a.sum()), "only_in_R_as_labelled": int(b.sum()),
            "total": int(a.sum() + b.sum())})
    tab = pd.DataFrame(rows)

    # What each configuration would collect if detection were only a matter of
    # how complete each library is: every sample detects a gene independently at
    # its own rate. The expected counts are scaled to the same total.
    rate = det.mean()
    w = []
    for f in C.flip_configs(len(pairs)):
        g1 = [nr if s > 0 else r for (r, nr), s in zip(pairs, f)]
        g2 = [r if s > 0 else nr for (r, nr), s in zip(pairs, f)]
        w.append(rate[g1].prod() * (1 - rate[g2]).prod()
                 + rate[g2].prod() * (1 - rate[g1]).prod())
    w = np.array(w)
    tab["expected_from_detection_rates"] = w / w.sum() * tab["total"].sum()
    return tab


def wnt_membership(libs, candidates, universe, n_random, seed=0):
    """Are the candidates really WNT genes, or does any gene list look WNT-ish?

    Counts curated WNT set membership for the candidate list, then draws random
    lists of the same size from the same universe to see how unusual that is.
    """
    wnt_sets = C.find_sets(libs, C.WNT_SET_PATTERN)
    if not wnt_sets:
        return None
    wnt_genes = set()
    for _, _, genes in wnt_sets:
        wnt_genes |= set(genes)
    wnt_genes &= set(universe)
    cand = [g for g in candidates if g in universe]
    obs = sum(1 for g in cand if g in wnt_genes)
    rng = np.random.default_rng(seed)
    pool = np.array(sorted(universe))
    null = np.array([np.isin(rng.choice(pool, len(cand), replace=False),
                             list(wnt_genes)).sum() for _ in range(n_random)])
    p = (1 + int(np.sum(null >= obs))) / (1 + n_random)
    detail = pd.DataFrame({
        "gene": cand,
        "in_curated_WNT_set": [g in wnt_genes for g in cand],
        "sets": [", ".join(sorted({n for _, n, gs in wnt_sets if g in gs}))[:200]
                 for g in cand]})
    return obs, p, detail, len(wnt_genes), null, len(wnt_sets)


def main():
    a = parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    print("=== Load ===")
    df, values, counts, size_factors, author, R, NR = load(a.table)
    print(f"   {len(df):,} genes, {len(R)} responding + {len(NR)} non-responding samples")
    if counts is None:
        raise SystemExit("could not recover raw counts; cannot judge detection")
    print("   raw counts recovered from the normalized values "
          f"(size factors {size_factors.min():.3f}-{size_factors.max():.3f}; "
          f"every library downsampled to ~{counts.sum().mean()/1e6:.1f}M reads)")
    zeros = (counts == 0).sum()
    print(f"   zero genes per sample: {zeros.min():,}-{zeros.max():,} "
          f"of {len(counts):,} ({100*zeros.min()/len(counts):.0f}-"
          f"{100*zeros.max()/len(counts):.0f}%)")

    print("\n=== Candidate genes ===")
    pattern, dR, dNR = classify(counts, R, NR)
    sig = author[author["padj"] < a.fdr].index if "padj" in author else []
    sig = list(sig)
    print(f"   {len(sig)} genes at the authors' FDR < {a.fdr}")

    tab = pd.DataFrame(index=sig)
    tab["rank_by_pvalue"] = (author.loc[sig, "pvalue"].rank(method="first").astype(int)
                             if "pvalue" in author else np.nan)
    for c in ("Ave Resp", "Ave Non", "log2FoldChange", "pvalue", "padj"):
        if c in author:
            tab[c] = author.loc[sig, c]
    tab["detected_in_R"] = dR[sig].astype(str) + "/4"
    tab["detected_in_NR"] = dNR[sig].astype(str) + "/4"
    tab["detection_pattern"] = pattern[sig]
    for i, (r, nr) in enumerate(zip(R, NR), start=1):
        tab[f"P{i}_R_reads"] = counts.loc[sig, r]
        tab[f"P{i}_NR_reads"] = counts.loc[sig, nr]
    tab = tab.sort_values("pvalue" if "pvalue" in tab else "rank_by_pvalue")
    tab.to_csv(out / "candidate_table.csv")

    counts_by_pattern = tab["detection_pattern"].value_counts()
    print("\n   detection pattern of the FDR-significant genes:")
    for k, v in counts_by_pattern.items():
        print(f"     {v:3d}  {k}")
    n_allnone = int(tab["detection_pattern"].str.contains("4/4 vs 0/4").sum())
    print(f"   -> {n_allnone} of {len(tab)} are all-or-nothing: their fold change is a "
          "division by zero, not a measured ratio")

    top10 = list(tab.index[:10])
    print(f"\n   the ten top-ranked candidates (Figure 3a): {', '.join(top10)}")
    show = ["Ave Resp", "Ave Non", "log2FoldChange", "pvalue", "padj",
            "detected_in_R", "detected_in_NR", "detection_pattern"]
    print(tab.loc[top10, [c for c in show if c in tab]].to_string(
        formatters={"pvalue": "{:.2e}".format, "padj": "{:.3f}".format,
                    "log2FoldChange": "{:+.2f}".format,
                    "Ave Resp": "{:.1f}".format, "Ave Non": "{:.1f}".format}))
    tab.loc[top10].to_csv(out / "top10_detection.csv")

    print("\n=== Is the all-or-nothing pattern more than chance dropout? ===")
    null = allornothing_null(counts, R, NR)
    null.to_csv(out / "allornothing_null.csv", index=False)
    print(null.to_string(index=False))
    obs = int(null.loc[0, "total"])
    swaps = null["total"].iloc[1:]
    rank = int((null["total"] >= obs).sum())
    k4 = int(((counts > 0).sum(axis=1) == 4).sum())
    print(f"\n   observed {obs}; label swaps {swaps.min()}-{swaps.max()}; "
          f"chance alone predicts about {k4 * 2 / 70:.0f}")
    print(f"   the true labels rank {rank} of {len(null)} -> "
          + ("NOT distinguishable from chance dropout" if rank > 1
             else "more extreme than every swap"))
    from scipy import stats
    x_u = stats.chisquare(null["total"])
    x_r = stats.chisquare(null["total"], null["expected_from_detection_rates"])
    print(f"   {null['total'].sum()} genes split over the 8 configurations: "
          f"chi-square vs an even split {x_u.statistic:.1f} (p = {x_u.pvalue:.3f}), "
          f"vs per-sample detection rates {x_r.statistic:.1f} (p = {x_r.pvalue:.3f})")

    if a.gmt_dir:
        print("\n=== Are the top candidates really WNT genes? ===")
        libs = C.load_gene_sets(a.gmt_dir)
        if not libs:
            print("   no .gmt files found; skipped")
        else:
            print("   libraries: " + ", ".join(f"{k} ({len(v)} sets)"
                                               for k, v in libs.items()))
            universe = set(counts.index[(counts > 0).any(axis=1)])
            res = wnt_membership(libs, top10, universe, a.n_random)
            if res is None:
                print("   no WNT gene sets in these libraries; skipped")
            else:
                obs_w, p_w, detail, n_wnt, nulldist, n_sets = res
                detail.to_csv(out / "wnt_membership.csv", index=False)
                k, freq = np.unique(nulldist, return_counts=True)
                pd.DataFrame({"wnt_genes_in_random_list": k, "draws": freq,
                              "observed": obs_w, "p": p_w, "n_wnt_sets": n_sets,
                              "n_wnt_genes_detected": n_wnt,
                              "n_genes_detected": len(universe)}
                             ).to_csv(out / "wnt_test.csv", index=False)
                print(f"   {n_sets} WNT / beta-catenin gene sets")
                print(detail.to_string(index=False))
                print(f"\n   {obs_w} of {len(detail)} top candidates are members of a "
                      f"curated WNT/beta-catenin gene set")
                print(f"   {n_wnt:,} of {len(universe):,} detected genes ({100*n_wnt/len(universe):.1f}%) "
                      "are in one of those sets")
                print(f"   random sets of the same size reach this or more "
                      f"{100*p_w:.1f}% of the time (p = {p_w:.3f})")

    print(f"\nWritten to {out.resolve()}")
    return dict(tab=tab, null=null, counts=counts, values=values, author=author,
                R=R, NR=NR, pattern=pattern, top10=top10)


if __name__ == "__main__":
    main()
