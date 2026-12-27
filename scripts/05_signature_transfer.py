"""
05_signature_transfer.py  -  does the lesional signature carry over into lesions
that fail to repigment?

The two cohorts cannot be merged: different patients, platforms and tissue
compartments. What can travel between them is a SIGNATURE - a gene list with a
direction - scored per sample.

The test
--------
GSE311770 (script 03) gives genes that go down, and genes that go up, in lesional
skin relative to the same patient's non-lesional skin. Each list is scored in
GSE256271, and the non-responding lesion is compared with the responding lesion
of the same patient.

The problem this script is built around
---------------------------------------
The lesional signature is dominated by melanocyte genes, because a lesion is
defined by missing melanocytes. A non-responding lesion is still depigmented, so
it has fewer melanocytes by definition, and "the signature is stronger in
non-responding lesions" would be guaranteed. Every signature is therefore scored
three ways: whole, melanocyte-only, and melanocyte-free. Only the third can say
something that counting melanocytes does not.

Two tests that answer different questions
-----------------------------------------
  signflip_p     exact sign-flip over the 4 patients. Do patients show it?
                 The smallest attainable value is 0.125.
  random_set_p   is this list more extreme than arbitrary lists of its size?
                 It says nothing about patients, and it is not a substitute.

One scale
---------
Every column of the result tables is on the z-score scale: a gene's paired
difference divided by its SD over the 8 samples. The random-set null is run on
the same quantity, so diff_NR_minus_R and random_set_p describe one statistic.
The same test on raw log2 differences is kept apart, in its own file.

Which genes enter the signature
-------------------------------
Only genes passing FDR (default 0.05) in script 03, at most --top-n per
direction, duplicates collapsed to their most significant row.

Inputs
------
  --target       GSE256271 table (responding vs non-responding)
  --disease-de   DE_lesional_vs_non_lesional_paired_symbols.csv.gz (script 03)
  --gmt-dir      folder of .gmt gene set files

Outputs (written to --out)
--------------------------
  signature_tests.csv            every signature, z-score scale
  melanocyte_decomposition.csv   whole vs melanocyte-only vs melanocyte-free
  raw_log2_sensitivity.csv       the same null on raw log2 differences
  signature_genes.csv            every signature gene with its per-patient change
  signature_scores.csv           per-sample scores
  random_set_null_hist.csv       binned null draws, for the plot
  plotted by plots/plot_05_signature_transfer.py

Usage
-----
  python 05_signature_transfer.py \
      --target ../data/GSE256271_normalized_expression.csv.gz \
      --disease-de ../results/03_differential_expression/DE_lesional_vs_non_lesional_paired_symbols.csv.gz \
      --gmt-dir ../data/genesets --out ../results/05_signature_transfer
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import common as C


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--target", required=True)
    ap.add_argument("--disease-de", required=True)
    ap.add_argument("--out", default="results/05_signature_transfer")
    ap.add_argument("--gmt-dir", required=True)
    ap.add_argument("--top-n", type=int, default=200,
                    help="genes per direction taken from the disease contrast")
    ap.add_argument("--n-random", type=int, default=20000)
    ap.add_argument("--fdr", type=float, default=0.05,
                    help="FDR threshold genes must pass to enter the signature")
    ap.add_argument("--no-fdr-filter", action="store_true",
                    help="rank by raw p-value only (reproduces the older, weaker behaviour)")
    return ap.parse_args()


def load_target(path):
    """GSE256271: per-sample values, raw counts, and the R/NR pairing."""
    df, notes = C.read_gse_table(path)
    for n in notes:
        print(f"   note: {n}")
    samples = [c for c in df.columns if c.startswith("Patient_")]
    R = sorted(c for c in samples if c.endswith("_Responding"))
    NR = sorted(c for c in samples if c.endswith("NonResponding"))
    values = df[samples].astype(float)
    counts, _ = C.recover_raw_counts(values)
    return values, counts, R, NR


def signature_from_de(path, top_n, fdr=0.05, fdr_only=True):
    """Take the strongest up and down genes from a differential expression table.

    Ranking by raw p-value alone fills a signature with genes that no
    multiple-testing correction would keep, and they then travel into the
    transfer test as if they were real findings. So the default is to draw only
    from genes passing FDR, capped at top_n per direction, and to say how many
    were available. Duplicate symbols are collapsed to their most significant
    row before anything is chosen.
    """
    de = pd.read_csv(path, index_col=0)
    de = de.dropna(subset=["pvalue"]).sort_values("pvalue")
    n_raw = len(de)
    de = de[~de.index.duplicated(keep="first")]      # keep the most significant row
    if n_raw != len(de):
        print(f"   collapsed {n_raw - len(de)} duplicate gene symbols")

    pool = de
    if fdr_only:
        if "padj_BH" not in de.columns:
            print("   WARNING: no padj_BH column; falling back to raw p-value ranking")
        else:
            pool = de[de["padj_BH"] < fdr]
            print(f"   {len(pool):,} of {len(de):,} genes pass FDR < {fdr}")

    up = list(dict.fromkeys(pool[pool["log2FC"] > 0].index[:top_n]))
    dn = list(dict.fromkeys(pool[pool["log2FC"] < 0].index[:top_n]))
    print(f"   signature: {len(up)} up, {len(dn)} down "
          f"(cap {top_n} per direction)")
    for lab, g in (("up", up), ("down", dn)):
        if len(g) < 10:
            print(f"   WARNING: only {len(g)} {lab} genes available - "
                  f"that side of the signature is thin")
    return up, dn, de


def test_signature(label, genes, Lg, DZ, R, NR, n_random, seed=0):
    """Score a gene set per sample and test it across the 4 patient pairs."""
    genes = [g for g in dict.fromkeys(genes) if g in DZ.index]
    if len(genes) < 3:
        return None
    score, n = C.score_signature(Lg, genes)
    d = np.array([score[nr] - score[r] for r, nr in zip(R, NR)])
    obs, p_rand, _, null = C.random_set_null(DZ, genes, n_random, seed)
    # The null and the reported difference must be one quantity on one scale.
    assert np.isclose(obs, d.mean()), (label, obs, d.mean())
    row = {
        "signature": label, "n_genes": n,
        "mean_score_R": float(np.mean([score[r] for r in R])),
        "mean_score_NR": float(np.mean([score[nr] for nr in NR])),
        "diff_NR_minus_R": float(d.mean()),
        "direction": "lower in NR" if d.mean() < 0 else "higher in NR",
        "n_patients_NR_lower": int((d < 0).sum()),
        "n_patients_NR_higher": int((d > 0).sum()),
        "signflip_p": C.signflip_p(d),
        "random_set_mean": float(null.mean()),
        "random_set_p": p_rand,
    }
    for i, x in enumerate(d, 1):
        row[f"P{i}_NR_minus_R"] = float(x)
    return row, score, null


def show(tab):
    cols = ["signature", "n_genes", "diff_NR_minus_R", "n_patients_NR_lower",
            "n_patients_NR_higher", "signflip_p", "random_set_mean", "random_set_p"]
    print(tab[cols].to_string(index=False, formatters={
        "diff_NR_minus_R": "{:+.3f}".format, "random_set_mean": "{:+.3f}".format,
        "signflip_p": "{:.3f}".format, "random_set_p": "{:.5f}".format}))


def main():
    a = parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    print("=== Target cohort: GSE256271 (responding vs non-responding) ===")
    values, counts, R, NR = load_target(a.target)
    dup = values.index.str.contains("__dup")
    values, counts = values[~dup], counts[~dup]
    print(f"   {int(dup.sum())} rows with a repeated label removed")
    Lg = np.log2(values + 1)
    detected = (counts > 0).sum(axis=1)
    Lg = Lg[detected >= 2]
    print(f"   {len(Lg):,} genes detected in >= 2 of 8 samples (a cell type that is "
          "absent shows up as zeros, so genes with zeros are kept)")
    D = pd.DataFrame({f"P{i+1}": Lg[nr] - Lg[r] for i, (r, nr) in
                      enumerate(zip(R, NR))}, index=Lg.index)
    DZ = C.zscore_differences(Lg, D)
    print(f"   paired differences: non-responding minus responding, {D.shape[1]} patients")

    print("\n=== Signatures ===")
    up, dn, de = signature_from_de(a.disease_de, a.top_n, fdr=a.fdr,
                                   fdr_only=not a.no_fdr_filter)
    assert not set(up) & set(dn), "a gene is in both directions"
    sigs = {"DISEASE up in lesional": up, "DISEASE down in lesional": dn}
    libs = C.load_gene_sets(a.gmt_dir)
    for lib, name, genes in C.find_sets(
            libs, r"^HALLMARK_(INTERFERON_GAMMA_RESPONSE|INFLAMMATORY_RESPONSE|"
                  r"WNT_BETA_CATENIN_SIGNALING|TNFA_SIGNALING_VIA_NFKB)$|"
                  r"^KEGG_MELANOGENESIS$|SEN_MAYO"):
        sigs[f"{lib}: {name}"] = genes

    rows, scores = [], {}
    for label, genes in sigs.items():
        res = test_signature(label, genes, Lg, DZ, R, NR, a.n_random)
        if res:
            rows.append(res[0])
            scores[label] = res[1]
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "signature_tests.csv", index=False)
    print("\n   non-responding minus responding, z-score scale "
          "(negative = lower in lesions that failed):")
    show(tab)
    print(f"\n   with {len(R)} pairs the smallest attainable sign-flip p is "
          f"{2/2**len(R):.3f}, so no result here can be strongly significant")

    print("\n=== Melanocyte decomposition ===")
    rows, raw, hists = [], [], []
    for label in ["DISEASE down in lesional", "DISEASE up in lesional"]:
        genes = [g for g in sigs[label] if g in DZ.index]
        mel = [g for g in genes if g in C.MELANOCYTE_GENES]
        free = [g for g in genes if g not in C.MELANOCYTE_GENES]
        for part, gl in (("whole", genes), ("melanocyte-only", mel),
                         ("melanocyte-free", free)):
            res = test_signature(f"{label} [{part}]", gl, Lg, DZ, R, NR, a.n_random)
            if not res:
                continue
            row, score, null = res
            rows.append(row)
            scores[row["signature"]] = score
            h = C.histogram_table(null, row["diff_NR_minus_R"])
            h.insert(0, "signature", row["signature"])
            hists.append(h)
            obs, p, n, null = C.random_set_null(D, gl, a.n_random)
            raw.append({"signature": row["signature"], "n_genes": n,
                        "mean_log2_NR_minus_R": obs,
                        "random_set_mean_log2": float(null.mean()),
                        "random_set_p_on_log2": p})
    dec = pd.DataFrame(rows)
    dec.to_csv(out / "melanocyte_decomposition.csv", index=False)
    pd.DataFrame(raw).to_csv(out / "raw_log2_sensitivity.csv", index=False)
    pd.concat(hists).to_csv(out / "random_set_null_hist.csv", index=False)
    pd.DataFrame(scores).T.to_csv(out / "signature_scores.csv")
    show(dec)
    print("\n   the same null on raw log2 differences (sensitivity check only):")
    print(pd.DataFrame(raw).to_string(index=False, formatters={
        "random_set_p_on_log2": "{:.5f}".format}))

    # Every signature gene, so that any gene quoted anywhere can be looked up.
    rows = []
    for direction, gl in (("down in lesional", dn), ("up in lesional", up)):
        for g in gl:
            if g not in D.index:
                continue
            r = {"gene": g, "signature": direction,
                 "melanocyte_gene": g in C.MELANOCYTE_GENES,
                 "disease_log2FC": de.loc[g, "log2FC"],
                 "disease_FDR": de.loc[g, "padj_BH"],
                 "log2_NR_minus_R": D.loc[g].mean(),
                 "n_patients_NR_lower": int((D.loc[g] < 0).sum()),
                 "n_patients_NR_higher": int((D.loc[g] > 0).sum()),
                 "detected_in_R": int((counts.loc[g, R] > 0).sum()),
                 "detected_in_NR": int((counts.loc[g, NR] > 0).sum())}
            r.update({f"{c}_log2": D.loc[g, c] for c in D.columns})
            rows.append(r)
    gt = pd.DataFrame(rows).sort_values(["signature", "log2_NR_minus_R"])
    gt.to_csv(out / "signature_genes.csv", index=False)

    free = dec[dec["signature"] == "DISEASE down in lesional [melanocyte-free]"].iloc[0]
    print("\n=== Reading of the result ===")
    print(f"   melanocyte-free signature: diff {free['diff_NR_minus_R']:+.3f}; "
          f"lower in {free['n_patients_NR_lower']} of {len(R)} patients")
    print(f"   as a gene list: random-set p = {free['random_set_p']:.5f}")
    print(f"   across patients: sign-flip p = {free['signflip_p']:.3f}, "
          "which is not significant")
    print(f"\nWritten to {out.resolve()}")


if __name__ == "__main__":
    main()
