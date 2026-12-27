"""
05_signature_transfer.py  -  Task 4: do the disease and treatment signatures
carry over into lesions that fail to repigment?

This is the step that makes the project more than three separate re-analyses.
The three cohorts cannot be merged: different patients, different platforms,
different tissue compartments. What can travel between them is a SIGNATURE -
a gene list with a direction - scored per sample.

The test
--------
From GSE311770 (script 02) we have genes that go down, and genes that go up,
in lesional vitiligo skin relative to the patient's own non-lesional skin.
If non-responding lesions are "still diseased" while responding lesions have
recovered, then in GSE256271 the disease signature should be MORE pronounced
in the non-responding lesion of each patient.

The problem this script is built around
---------------------------------------
The vitiligo disease signature is dominated by melanocyte genes, because the
defining feature of a lesion is that its melanocytes are gone. A non-responding
lesion is by definition still depigmented, so it still has fewer melanocytes.
Finding "the disease signature is stronger in non-responding lesions" would
therefore be guaranteed, and would say nothing about mechanism.

So every signature is scored THREE ways:
  whole            the signature as it comes
  melanocyte-only  only its melanocyte/pigmentation genes
  melanocyte-free  the signature with every melanocyte gene removed
Only the third can tell you something that melanocyte counting does not.

Each score is tested with:
  exact sign-flip p over the 4 patient pairs (smallest attainable value 0.125)
  a random-gene-set null of the same size, which asks whether this particular
  gene list beats an arbitrary one

Inputs
------
  --target       GSE256271 supplementary CSV(.gz)       (responding vs non-responding)
  --disease-de   results/03_differential_expression/DE_lesional_vs_non_lesional_paired_symbols.csv.gz             (from script 03)
  --gmt-dir      folder of .gmt gene set files

Outputs (written to --out)
--------------------------
  04_signature_scores.csv        per-sample score for every signature
  04_signature_tests.csv         the test table, the main result
  04_melanocyte_decomposition.csv  whole vs melanocyte-only vs melanocyte-free

Usage
-----
  python 05_signature_transfer.py --target GSE256271_....csv.gz \
         --disease-de results/03_differential_expression/DE_lesional_vs_non_lesional_paired_symbols.csv.gz --out results/05_signature_transfer/ --gmt-dir data/genesets/
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import common as C

# Genes whose level in bulk skin mostly reports how many melanocytes are present.
MELANOCYTE_GENES = {
    "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "MITF", "KIT", "SOX10", "PAX3",
    "EDNRB", "MC1R", "OCA2", "SLC45A2", "GPR143", "TRPM1", "SLC24A5", "PCSK2",
    "BCAN", "PLP1", "LGI3", "CAPN3", "VEPH1", "KIF1A", "RAB38", "GPNMB",
    "MLPH", "RAB27A", "SLC24A4", "TYRP2", "SILV", "APOD", "S100B", "CDH19",
    "ERBB3", "PLEKHB1", "MATP", "ATP10A", "GJB1", "SCN7A", "COL9A3",
}


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--target", required=True)
    ap.add_argument("--disease-de", required=True)
    ap.add_argument("--out", default="results/05_signature_transfer")
    ap.add_argument("--gmt-dir", default=None)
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


def test_signature(label, genes, Lg, D, R, NR, n_random, seed=0):
    """Score a gene set per sample and test it across the 4 patient pairs."""
    genes = [g for g in genes if g in Lg.index]
    if len(genes) < 3:
        return None
    score, n = C.score_signature(Lg, genes)
    d = [score[nr] - score[r] for r, nr in zip(R, NR)]
    obs, p_rand, n_used = C.random_set_null(D, genes, n_random, seed)
    # Two different scales live in this row and must stay labelled as such:
    # the score columns are mean z-scores across samples, while the random-set
    # null works on raw per-gene log2 differences. They are not comparable to
    # each other and must never be read as one quantity.
    return {
        "signature": label, "n_genes_measured": n,
        "mean_score_R_zscore": float(np.mean([score[r] for r in R])),
        "mean_score_NR_zscore": float(np.mean([score[nr] for nr in NR])),
        "diff_NR_minus_R_zscore": float(np.mean(d)),
        "patients_NR_higher": f"{int(np.sum(np.array(d) > 0))}/{len(d)}",
        "exact_signflip_p": C.signflip_p(d),
        "mean_log2FC_of_genes_raw": obs,
        "random_set_p": p_rand,
    }, score


def main():
    a = parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    print("=== Target cohort: GSE256271 (responding vs non-responding) ===")
    values, counts, R, NR = load_target(a.target)
    Lg = np.log2(values + 1)
    detected = (counts > 0).sum(axis=1) if counts is not None else (values > 0).sum(axis=1)
    Lg = Lg[detected >= 2]
    print(f"   {len(Lg):,} genes detected in >= 2 of 8 samples (a cell type that is "
          "absent shows up as zeros, so genes with zeros are kept)")
    D = pd.DataFrame({f"P{i+1}": Lg[nr] - Lg[r] for i, (r, nr) in
                      enumerate(zip(R, NR))}, index=Lg.index)
    print(f"   paired differences: non-responding minus responding, {D.shape[1]} patients")

    print("\n=== Signatures ===")
    up, dn, de = signature_from_de(a.disease_de, a.top_n, fdr=a.fdr,
                                   fdr_only=not a.no_fdr_filter)
    print(f"   disease (GSE311770 lesional vs non-lesional): "
          f"{'FDR-filtered, ' if not a.no_fdr_filter else 'raw p-ranked, '}"
          f"cap {a.top_n} each way")
    sigs = {
        "DISEASE up in lesional": up,
        "DISEASE down in lesional": dn,
    }

    if a.gmt_dir:
        libs = C.load_gene_sets(a.gmt_dir)
        for lib, name, genes in C.find_sets(
                libs, r"^HALLMARK_(INTERFERON_GAMMA_RESPONSE|INFLAMMATORY_RESPONSE|"
                      r"WNT_BETA_CATENIN_SIGNALING|TNFA_SIGNALING_VIA_NFKB)$|"
                      r"^KEGG_MELANOGENESIS$|SEN_MAYO"):
            sigs[f"{lib}: {name}"] = genes

    rows, scores = [], {}
    for label, genes in sigs.items():
        res = test_signature(label, genes, Lg, D, R, NR, a.n_random)
        if res:
            rows.append(res[0])
            scores[label] = res[1]
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "signature_tests.csv", index=False)
    pd.DataFrame(scores).T.to_csv(out / "signature_scores.csv")
    print("\n   score of each signature in non-responding minus responding lesions:")
    print("   (a positive difference means the signature is stronger in NON-responding)")
    print(tab.to_string(index=False, formatters={
        "mean_score_R_zscore": "{:+.2f}".format, "mean_score_NR_zscore": "{:+.2f}".format,
        "diff_NR_minus_R_zscore": "{:+.2f}".format, "exact_signflip_p": "{:.3f}".format,
        "mean_log2FC_of_genes_raw": "{:+.2f}".format, "random_set_p": "{:.4f}".format}))
    print(f"\n   with {len(R)} pairs the smallest attainable sign-flip p is "
          f"{2/2**len(R):.3f}, so no result here can be strongly significant")

    print("\n=== Melanocyte decomposition ===")
    print("   The disease signature is mostly melanocyte loss. Splitting it tells you")
    print("   whether anything SURVIVES removing the melanocyte genes.")
    rows = []
    for label in ["DISEASE down in lesional", "DISEASE up in lesional"]:
        if label not in sigs:
            continue
        genes = [g for g in sigs[label] if g in Lg.index]
        mel = [g for g in genes if g in MELANOCYTE_GENES]
        free = [g for g in genes if g not in MELANOCYTE_GENES]
        for part, gl in (("whole", genes), ("melanocyte-only", mel),
                         ("melanocyte-free", free)):
            res = test_signature(f"{label} [{part}]", gl, Lg, D, R, NR, a.n_random)
            if res:
                rows.append(res[0])
    dec = pd.DataFrame(rows)
    dec.to_csv(out / "melanocyte_decomposition.csv", index=False)
    print(dec.to_string(index=False, formatters={
        "mean_score_R_zscore": "{:+.2f}".format, "mean_score_NR_zscore": "{:+.2f}".format,
        "diff_NR_minus_R_zscore": "{:+.2f}".format, "exact_signflip_p": "{:.3f}".format,
        "mean_log2FC_of_genes_raw": "{:+.2f}".format, "random_set_p": "{:.4f}".format}))

    print("\n=== Reading of the result ===")
    whole = dec[dec["signature"].str.contains(r"down in lesional \[whole\]")]
    free = dec[dec["signature"].str.contains(r"down in lesional \[melanocyte-free\]")]
    if len(whole) and len(free):
        w, f = whole.iloc[0], free.iloc[0]
        print(f"   whole disease-down signature:   diff {w['diff_NR_minus_R_zscore']:+.2f}, "
              f"random-set p {w['random_set_p']:.4f}")
        print(f"   melanocyte-free version:        diff {f['diff_NR_minus_R_zscore']:+.2f}, "
              f"random-set p {f['random_set_p']:.4f}")
        if f["random_set_p"] > 0.05:
            print("   -> once melanocyte genes are removed, the disease signature no longer")
            print("      separates responding from non-responding lesions. What travels")
            print("      between the cohorts is melanocyte content, not a disease program.")
        else:
            print("   -> the signature survives removing melanocyte genes, so something")
            print("      other than melanocyte number differs. Worth pursuing.")

    print(f"\nWritten to {out.resolve()}")


if __name__ == "__main__":
    main()
