"""
06_pathway_annotation_response.py  -  full pathway annotation of the Goldstein candidates,
with the controls that sparse detection and n = 4 make necessary.

What this adds to script 01
---------------------------
Script 01 tested one specific claim: "the top ten candidates are WNT genes".
This script does the general job you asked for:

  1. ANNOTATE every one of the 27 FDR-significant genes against GO, Reactome,
     KEGG, WikiPathways, BioCarta, PID and Hallmark. One row per gene per set,
     so nothing is hidden behind a summary.

  2. OVER-REPRESENTATION (ORA) of the 27 as a set, by Fisher's exact test
     against every gene set, BH-corrected within each library.

  3. Two controls, because step 2 on its own will mislead here:

     (a) DETECTION-MATCHED BACKGROUND. 23 of the 27 genes were selected because
         they are present in 4 samples and absent from 4. Genes with that
         detection profile are not a random sample of the transcriptome: they
         sit in a particular expression band, and that band has its own pathway
         composition. So the same ORA is run against a background of genes
         detected in exactly 4 of 8 samples. A pathway that survives the naive
         test but not this one was telling you about detection, not biology.

     (b) LABEL-SWAP LISTS. With 4 pairs there are 8 distinct ways to assign the
         responding / non-responding labels. Each produces its own list of
         all-or-nothing genes. Running the identical ORA on all 8 answers the
         question that matters: does a list built from MEANINGLESS labels give
         as many enriched pathways as the real one?

  4. PRERANKED GSEA on the whole ranked gene list, which uses no cutoff and so
     does not inherit the candidate list's selection problem. Ranked by the
     paired moderated t-statistic over genes detected in all 8 samples.

  5. A GSEA CALIBRATION CHECK: the same preranked GSEA under each of the 8 label
     configurations, on Hallmark + KEGG, counting how many sets each calls
     significant.

Nothing here is treated as definitive. The point of 3 and 5 is to put a number
on how much of any enrichment is real.

Inputs
------
  --table    GSE256271 supplementary CSV(.gz)
  --gmt-dir  folder of .gmt files (GO, Reactome, KEGG, WikiPathways,
             BioCarta, PID, Hallmark, SenMayo)

Outputs (written to --out)
--------------------------
  gene_annotation_long.csv       every gene x every set it belongs to
  gene_annotation_summary.csv    sets per gene per library, and top terms
  ORA_naive.csv.gz               Fisher vs all detected genes
  ORA_detection_matched.csv.gz   the same, with how often a matched random list
                                 also calls each set
  ORA_matched_null_counts.csv    how many sets each matched random list calls
  ORA_label_swap_null.csv        enriched-pathway counts for all 8 label sets
  GSEA_ranked_list.csv.gz        preranked GSEA, all libraries
  GSEA_label_swap_null.csv       GSEA calibration across the 8 configurations
  LIMITATIONS.txt, run_log.txt   written automatically from the run
  plotted by plots/plot_06_pathway_response.py

Usage
-----
  python 06_pathway_annotation_response.py \\
      --table ../data/GSE256271_normalized_expression.csv.gz \\
      --gmt-dir ../data/genesets --out ../results/06_pathway_response
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

import common as C


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True)
    ap.add_argument("--gmt-dir", required=True)
    ap.add_argument("--out", default="results/06_pathway_response")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--min-set", type=int, default=5)
    ap.add_argument("--max-set", type=int, default=500)
    ap.add_argument("--n-draws", type=int, default=2000)
    ap.add_argument("--gsea-perm", type=int, default=1000)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--skip-gsea", action="store_true")
    return ap.parse_args()


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------
def load(table):
    df, notes = C.read_gse_table(table)
    for n in notes:
        print(f"   note: {n}")
    samples = [c for c in df.columns if c.startswith("Patient_")]
    R = sorted(c for c in samples if c.endswith("_Responding"))
    NR = sorted(c for c in samples if c.endswith("NonResponding"))
    values = df[samples].astype(float)
    counts, _ = C.recover_raw_counts(values)
    return df, values, counts, R, NR


def allornothing_list(det, R, NR, flip):
    """The all-or-nothing genes for one assignment of the labels."""
    g1 = [nr if s > 0 else r for (r, nr), s in zip(zip(R, NR), flip)]
    g2 = [r if s > 0 else nr for (r, nr), s in zip(zip(R, NR), flip)]
    a = det[g1].all(axis=1) & ~det[g2].any(axis=1)
    b = det[g2].all(axis=1) & ~det[g1].any(axis=1)
    return list(det.index[a | b])


# --------------------------------------------------------------------------
# Over-representation
# --------------------------------------------------------------------------
def build_matrix(libs, universe, min_set, max_set):
    """Sparse genes x sets membership matrix, restricted to the universe."""
    uni = sorted(universe)
    idx = {g: i for i, g in enumerate(uni)}
    names, lib_of, cols = [], [], []
    for lib, sets in libs.items():
        for name, genes in sets.items():
            rows = [idx[g] for g in set(genes) if g in idx]
            if min_set <= len(rows) <= max_set:
                names.append(name)
                lib_of.append(lib)
                cols.append(rows)
    data, ri, ci = [], [], []
    for j, rows in enumerate(cols):
        ri.extend(rows)
        ci.extend([j] * len(rows))
        data.extend([1] * len(rows))
    M = sparse.csc_matrix((data, (ri, ci)), shape=(len(uni), len(names)), dtype=np.int32)
    return M, np.array(names), np.array(lib_of), uni, idx


def ora(M, names, lib_of, uni, idx, gene_list, label):
    """Fisher's exact test of a gene list against every set in M."""
    hits = np.zeros(len(uni), dtype=np.int32)
    present = [idx[g] for g in gene_list if g in idx]
    hits[present] = 1
    overlap = np.asarray(hits @ M).ravel()
    set_size = np.asarray(M.sum(axis=0)).ravel()
    N, K = len(uni), len(present)
    p = np.array([stats.hypergeom.sf(o - 1, N, m, K) if o > 0 else 1.0
                  for o, m in zip(overlap, set_size)])
    res = pd.DataFrame({"library": lib_of, "set": names, "set_size": set_size,
                        "overlap": overlap, "pvalue": p, "background": label})
    res["padj_BH_within_library"] = np.nan
    for lib in res["library"].unique():
        m = res["library"] == lib
        res.loc[m, "padj_BH_within_library"] = C.bh(res.loc[m, "pvalue"].values)
    return res.sort_values("pvalue"), K


def sig_threshold_table(N, K, set_sizes, alpha):
    """Smallest overlap that reaches p < alpha, per set size. Lets a draw be
    scored by counting, instead of running a Fisher test per set per draw."""
    thr = {}
    for m in np.unique(set_sizes):
        x = 1
        while x <= min(m, K):
            if stats.hypergeom.sf(x - 1, N, int(m), K) < alpha:
                break
            x += 1
        thr[m] = x if x <= min(m, K) else K + 1
    return np.array([thr[m] for m in set_sizes])


def matched_null(M, uni, idx, pool, K, n_draws, alpha, seed=0):
    """How many sets would a random detection-matched list of the same size call
    enriched? Counting against a precomputed threshold, so no Fisher per draw."""
    set_sizes = np.asarray(M.sum(axis=0)).ravel()
    thr = sig_threshold_table(len(uni), K, set_sizes, alpha)
    rng = np.random.default_rng(seed)
    pool_idx = np.array([idx[g] for g in pool if g in idx])
    counts = np.zeros(n_draws, dtype=np.int32)
    per_set = np.zeros(len(set_sizes), dtype=np.int32)
    for d in range(n_draws):
        pick = rng.choice(pool_idx, K, replace=False)
        v = np.zeros(len(uni), dtype=np.int32)
        v[pick] = 1
        ov = np.asarray(v @ M).ravel()
        hit = ov >= thr
        counts[d] = hit.sum()
        per_set += hit
    return counts, per_set / n_draws, thr


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main():
    a = parse_args()
    if not a.skip_gsea:
        # Fail before any work is done. Carrying on without gseapy would leave
        # a results folder that looks complete and has no GSEA in it.
        try:
            import gseapy  # noqa: F401
        except ImportError:
            raise SystemExit("gseapy is not installed: pip install -r requirements.txt "
                             "(or pass --skip-gsea to leave GSEA out on purpose)")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    log = []

    def say(s=""):
        print(s)
        log.append(str(s))

    say("=== Load ===")
    df, values, counts, R, NR = load(a.table)
    det = counts > 0
    universe = set(counts.index[det.any(axis=1)])
    say(f"   {len(counts):,} genes; {len(universe):,} detected in >= 1 sample "
        "(this is the ORA universe)")

    sig = list(df.index[df["padj"] < a.fdr]) if "padj" in df else []
    say(f"   {len(sig)} candidate genes at the authors' FDR < {a.fdr}")

    libs = C.load_gene_sets(a.gmt_dir)
    say("\n=== Gene set libraries ===")
    for k, v in libs.items():
        say(f"   {k:16s} {len(v):6,} sets")

    M, names, lib_of, uni, idx = build_matrix(libs, universe, a.min_set, a.max_set)
    say(f"   {len(names):,} sets with {a.min_set}-{a.max_set} measured genes are testable")

    # ---------------------------------------------------------------- 1. annotate
    say("\n=== 1. Per-gene annotation ===")
    rows = []
    for g in sig:
        if g not in idx:
            rows.append({"gene": g, "library": "(not detected)", "set": "", "set_size": np.nan})
            continue
        j = M[idx[g]].nonzero()[1]
        if len(j) == 0:
            rows.append({"gene": g, "library": "(no annotation)", "set": "", "set_size": np.nan})
        for jj in j:
            rows.append({"gene": g, "library": lib_of[jj], "set": names[jj],
                         "set_size": int(M[:, jj].sum())})
    ann = pd.DataFrame(rows)
    ann.to_csv(out / "gene_annotation_long.csv", index=False)

    wide = (ann[ann["set"] != ""].groupby(["gene", "library"]).size()
            .unstack(fill_value=0))
    for lib in libs:
        if lib not in wide.columns:
            wide[lib] = 0
    wide = wide[sorted(libs)]
    wide["total_sets"] = wide.sum(axis=1)
    top = (ann[ann["set"] != ""].sort_values("set_size")
           .groupby("gene")["set"].apply(lambda s: "; ".join(s.head(3))))
    wide["smallest_sets_it_belongs_to"] = top
    order = [g for g in sig if g in wide.index] + [g for g in sig if g not in wide.index]
    wide = wide.reindex(order)
    wide.to_csv(out / "gene_annotation_summary.csv")
    say(f"   {ann['set'].ne('').sum():,} gene-set memberships across the 27 genes")
    say(wide[sorted(libs) + ["total_sets"]].fillna(0).astype(int).to_string())
    unannot = [g for g in sig if g not in wide.index or wide.loc[g, "total_sets"] == 0]
    if unannot:
        say(f"   genes with no annotation in any library: {', '.join(unannot)}")

    # ---------------------------------------------------------------- 2. ORA naive
    say("\n=== 2. Over-representation against all detected genes ===")
    res_naive, K = ora(M, names, lib_of, uni, idx, sig, "all detected genes")
    res_naive.to_csv(out / "ORA_naive.csv.gz", index=False)
    n_sig_naive = int((res_naive["padj_BH_within_library"] < 0.05).sum())
    say(f"   {K} of the {len(sig)} candidates are in the universe and testable")
    say(f"   sets at BH < 0.05 within their library: {n_sig_naive}")
    say(f"   sets at nominal p < 0.01: {int((res_naive['pvalue'] < 0.01).sum())}")
    cols = ["library", "set", "set_size", "overlap", "pvalue", "padj_BH_within_library"]
    say("   top 15 by p:")
    say(res_naive.head(15)[cols].to_string(
        index=False, formatters={"pvalue": "{:.2e}".format,
                                 "padj_BH_within_library": "{:.3f}".format}))

    # -------------------------------------------------- 3a. detection-matched null
    say("\n=== 3a. Detection-matched background ===")
    pool = list(counts.index[det.sum(axis=1) == 4])
    say(f"   {len(pool):,} genes are detected in exactly 4 of 8 samples; "
        "the candidates are drawn almost entirely from this band")
    say(f"   drawing {a.n_draws:,} random sets of {K} genes from it")
    nullc, per_set_rate, thr = matched_null(M, uni, idx, pool, K, a.n_draws, 0.01)
    obs_nominal = int((res_naive["pvalue"] < 0.01).sum())
    emp_p = (1 + int(np.sum(nullc >= obs_nominal))) / (1 + len(nullc))
    k, freq = np.unique(nullc, return_counts=True)
    pd.DataFrame({"sets_called": k, "draws": freq, "observed": obs_nominal,
                  "empirical_p": emp_p}
                 ).to_csv(out / "ORA_matched_null_counts.csv", index=False)
    say(f"   sets at p < 0.01 - observed {obs_nominal}; "
        f"matched random lists {nullc.min()}-{nullc.max()} (median {np.median(nullc):.0f})")
    say(f"   empirical p for the whole enrichment profile: {emp_p:.3f}")
    res_m = res_naive.copy()
    rate = pd.Series(per_set_rate, index=names)
    res_m["rate_in_matched_random_lists"] = res_m["set"].map(rate)
    res_m = res_m.sort_values("pvalue")
    res_m.to_csv(out / "ORA_detection_matched.csv.gz", index=False)
    say("   top 10 with how often a matched random list also calls them enriched:")
    say(res_m.head(10)[["library", "set", "overlap", "pvalue",
                        "rate_in_matched_random_lists"]].to_string(
        index=False, formatters={"pvalue": "{:.2e}".format,
                                 "rate_in_matched_random_lists": "{:.3f}".format}))

    # ------------------------------------------------------ 3b. label-swap lists
    say("\n=== 3b. The same ORA on all 8 label configurations ===")
    rows = []
    for flip in C.flip_configs(len(R)):
        gl = allornothing_list(det, R, NR, flip)
        name = ("OBSERVED" if (flip > 0).all() else
                "swap P" + ",".join(str(i + 1) for i, s in enumerate(flip) if s < 0))
        r, k = ora(M, names, lib_of, uni, idx, gl, name)
        rows.append({"config": name, "n_genes": len(gl),
                     "sets_p<0.01": int((r["pvalue"] < 0.01).sum()),
                     "sets_BH<0.05": int((r["padj_BH_within_library"] < 0.05).sum()),
                     "top_set": r.iloc[0]["set"][:52],
                     "top_p": r.iloc[0]["pvalue"]})
    swap = pd.DataFrame(rows)
    swap.to_csv(out / "ORA_label_swap_null.csv", index=False)
    say(swap.to_string(index=False, formatters={"top_p": "{:.2e}".format}))
    o = swap.iloc[0]
    rank = int((swap["sets_p<0.01"] >= o["sets_p<0.01"]).sum())
    say(f"   the true labels rank {rank} of {len(swap)} on enriched-pathway count")

    # ---------------------------------------------------------------- 4. GSEA
    if not a.skip_gsea:
        say("\n=== 4. Preranked GSEA on the whole ranked list ===")
        L = np.log2(values[R + NR] + 1)
        keep = det.all(axis=1)
        L = L[keep]
        D = pd.DataFrame({f"P{i+1}": L[nr] - L[r]
                          for i, (r, nr) in enumerate(zip(R, NR))}, index=L.index)
        A = L.mean(axis=1).values
        dbar, t, p, d0 = C.moderated_t(D.values, A, True)
        rnk = pd.Series(t, index=L.index).sort_values(ascending=False)
        rnk = rnk[~rnk.index.duplicated()]
        say(f"   ranking {len(rnk):,} genes detected in all 8 samples by the paired "
            "moderated t (positive = higher in non-responding)")
        import gseapy as gp
        allr = []
        for lib, sets in libs.items():
            u = set(rnk.index)
            sf = {k: [g for g in v if g in u] for k, v in sets.items()}
            sf = {k: v for k, v in sf.items() if 15 <= len(v) <= a.max_set}
            if not sf:
                continue
            pre = gp.prerank(rnk=rnk, gene_sets=sf, permutation_num=a.gsea_perm,
                             min_size=15, max_size=a.max_set, seed=42,
                             threads=a.threads, outdir=None, no_plot=True,
                             verbose=False)
            r = pre.res2d.copy()
            for c in ("NES", "NOM p-val", "FDR q-val"):
                r[c] = pd.to_numeric(r[c], errors="coerce")
            r.insert(0, "library", lib)
            allr.append(r)
            say(f"   {lib:16s} {len(r):5,} sets tested, "
                f"{int((r['FDR q-val'] < 0.25).sum()):4d} at FDR<0.25, "
                f"{int((r['NOM p-val'] < 0.05).sum()):4d} at nominal p<0.05")
        if allr:
            g = pd.concat(allr, ignore_index=True).sort_values("NOM p-val")
            g.to_csv(out / "GSEA_ranked_list.csv.gz", index=False)
            say("   top 15 by nominal p across all libraries:")
            say(g.head(15)[["library", "Term", "NES", "NOM p-val", "FDR q-val"]]
                .to_string(index=False,
                           formatters={"NES": "{:+.2f}".format,
                                       "NOM p-val": "{:.4f}".format,
                                       "FDR q-val": "{:.3f}".format}))

            say("\n=== 5. GSEA calibration across the 8 label configurations ===")
            cal_libs = {k: v for k, v in libs.items() if k in ("Hallmark", "KEGG")}
            rows = []
            for flip in C.flip_configs(len(R)):
                _, tt, _, _ = C.moderated_t(D.values * flip, A, True)
                rk = pd.Series(tt, index=L.index).sort_values(ascending=False)
                rk = rk[~rk.index.duplicated()]
                nm = ("OBSERVED" if (flip > 0).all() else
                      "swap P" + ",".join(str(i + 1) for i, s in enumerate(flip) if s < 0))
                sub = []
                for lib, sets in cal_libs.items():
                    u = set(rk.index)
                    sf = {k: [g for g in v if g in u] for k, v in sets.items()}
                    sf = {k: v for k, v in sf.items() if 15 <= len(v) <= a.max_set}
                    pr = gp.prerank(rnk=rk, gene_sets=sf, permutation_num=500,
                                    min_size=15, max_size=a.max_set, seed=42,
                                    threads=a.threads, outdir=None, no_plot=True,
                                    verbose=False).res2d
                    pr["NOM p-val"] = pd.to_numeric(pr["NOM p-val"], errors="coerce")
                    pr["FDR q-val"] = pd.to_numeric(pr["FDR q-val"], errors="coerce")
                    sub.append(pr)
                s = pd.concat(sub)
                rows.append({"config": nm,
                             "sets_nominal_p<0.05": int((s["NOM p-val"] < 0.05).sum()),
                             "sets_FDR<0.25": int((s["FDR q-val"] < 0.25).sum())})
            cal = pd.DataFrame(rows)
            cal.to_csv(out / "GSEA_label_swap_null.csv", index=False)
            say(cal.to_string(index=False))
            rk_obs = int((cal["sets_nominal_p<0.05"] >=
                          cal.iloc[0]["sets_nominal_p<0.05"]).sum())
            say(f"   the true labels rank {rk_obs} of {len(cal)} "
                "(Hallmark + KEGG, 500 permutations)")

    # ---------------------------------------------------------------- limitations
    say("\n=== LIMITATIONS ===")
    lim = [
        f"Selection. 23 of the {len(sig)} candidates were significant because they are "
        "detected in all 4 samples of one group and none of the other. Any pathway "
        "enrichment of this list is an enrichment of a detection pattern first and a "
        "biological group second.",
        "Detection band. The candidates come almost entirely from genes seen in exactly "
        "4 of 8 samples, a narrow expression band. The detection-matched background in "
        "section 3a is the honest comparison; the naive ORA in section 2 is reported "
        "only so the two can be compared.",
        "Label swaps. With 4 pairs there are 8 distinct label configurations, so the "
        "finest achievable rank is 1 in 8 (0.125). Section 3b shows what a meaningless "
        "gene list achieves on the same machinery.",
        "Multiple testing across libraries. BH is applied within each library, not "
        "across all of them together; a set significant in one library is often the "
        "same biology as one in another, so these are not independent tests.",
        "GSEA permutation. Gene-label permutation is used because sample permutation "
        "is impossible at this n. It does not preserve gene-gene correlation and is "
        "anti-conservative, which is why FDR < 0.25 is the usual threshold.",
        "Annotation bias. Well-studied genes belong to many more sets than poorly "
        "studied ones, so an enrichment can reflect how much a gene has been written "
        "about. Several candidates here have no annotation at all in any library.",
        "Nothing in this script is evidence that a pathway is involved in "
        "repigmentation. At best it generates hypotheses for a dataset with more "
        "than 4 pairs.",
    ]
    for i, s in enumerate(lim, 1):
        say(f"  {i}. {s}")
    (out / "LIMITATIONS.txt").write_text("\n\n".join(lim))
    (out / "run_log.txt").write_text("\n".join(log))
    say(f"\nWritten to {out.resolve()}")


if __name__ == "__main__":
    main()
