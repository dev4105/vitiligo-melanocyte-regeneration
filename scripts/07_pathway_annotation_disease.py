"""
07_pathway_annotation_disease.py  -  pathway annotation of the GSE311770
vitiligo disease signature, built on the edgeR differential expression (script 03).

Why this script exists
----------------------
Script 06 annotated the GSE256271 candidate list: 27 genes, 8 samples, a gene
universe crippled by dropout. It found nothing at BH < 0.05 and its detection-
matched null said the real list gave FEWER pathway hits than random lists of the
same size. That was an honest negative, but it was a negative about a tiny
dataset, not about the biology.

GSE311770 is a different proposition: 105 samples, 28 patients, 15,612
annotatable genes tested with a paired negative-binomial GLM. 1,342 genes reach
FDR < 0.05 and 127 also clear |log2FC| >= 1. That is enough to ask the pathway
question properly.

The problem this script is built around
--------------------------------------
A vitiligo lesion is DEFINED by absent melanocytes. So the disease signature is
guaranteed to be dominated by pigmentation genes, and "melanogenesis is
enriched" is a restatement of the inclusion criterion, not a finding. Every
enrichment is therefore computed three ways:

  whole            the signature as it comes
  melanocyte-only  only its melanocyte / pigmentation genes
  melanocyte-free  every melanocyte gene removed

Only the melanocyte-free column can describe a process that is not melanocyte
counting. This mirrors the decomposition script 05 applies to the same signature.

What is tested
--------------
  1. Per-gene annotation of the threshold-passing genes across GO BP, Reactome,
     KEGG, WikiPathways, Hallmark, BioCarta and PID.
  2. Over-representation (hypergeometric) against the genes actually tested,
     never against "all human genes" - the tested set is the only honest
     background, and it is already filtered by expression.
  3. A competitive random-set null: does THIS gene list give more pathway hits
     than arbitrary lists of the same size drawn from the same background? ORA
     p-values answer a self-contained question and can look impressive for a
     list of any 127 co-expressed genes. This null is the check on that.
  4. Preranked GSEA over the whole ranked list, which uses every gene and does
     not depend on a threshold.
  5. The cross-dataset replication test: script 06's GSEA on GSE256271 put
     keratinization and cornified-envelope sets at the top. This script asks
     whether the same sets move in GSE311770, and whether their leading-edge
     genes overlap more than chance. Two datasets agreeing is worth far more
     than either alone, but only if the agreement is tested rather than eyeballed.

Inputs
------
  --table     results/03_differential_expression/DE_lesional_vs_non_lesional_paired_symbols.csv.gz   (from script 03)
  --gmt-dir   folder of .gmt gene set files
  --compare   results/06_pathway_response/GSEA_ranked_list.csv                  (GSE256271, optional)

Outputs (written to --out)
--------------------------
  gene_annotation_long.csv      one row per gene x pathway
  gene_annotation_summary.csv   one row per gene
  ORA.csv                       over-representation, all three strata
  ORA_random_null.csv           the competitive check on the ORA
  GSEA.csv                      preranked GSEA
  convergence.csv               the cross-dataset replication test
  LIMITATIONS.txt               what these numbers cannot support

Usage
-----
  python 07_pathway_annotation_disease.py \
      --table results/03_differential_expression/DE_lesional_vs_non_lesional_paired_symbols.csv.gz \
      --gmt-dir data/genesets/ --compare results/06_pathway_response/GSEA_ranked_list.csv --out results/07_pathway_disease/
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

import common as C

# Genes whose level in bulk skin mostly reports how many melanocytes are
# present. Identical to the list script 05 uses, so the two decompositions are
# directly comparable.
MELANOCYTE_GENES = {
    "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "MITF", "KIT", "SOX10", "PAX3",
    "EDNRB", "MC1R", "OCA2", "SLC45A2", "GPR143", "TRPM1", "SLC24A5", "PCSK2",
    "BCAN", "PLP1", "LGI3", "CAPN3", "VEPH1", "KIF1A", "RAB38", "GPNMB",
    "MLPH", "RAB27A", "SLC24A4", "TYRP2", "SILV", "APOD", "S100B", "CDH19",
    "ERBB3", "PLEKHB1", "MATP", "ATP10A", "GJB1", "SCN7A", "COL9A3",
}

# Panels quoted in the report, so the script prints them explicitly rather than
# leaving the reader to search a 12,000-row table.
PANELS = {
    "melanocyte identity": ["TYR", "TYRP1", "DCT", "PMEL", "MLANA", "MITF",
                            "KIT", "SOX10", "OCA2", "TRPM1", "SLC24A5"],
    "IFN-gamma / cytotoxic": ["CXCL9", "CXCL10", "CXCL11", "STAT1", "IRF1",
                              "GZMB", "CD8A", "PRF1", "IDO1", "GBP1", "GBP5",
                              "HLA-DRA"],
    "cornified envelope": ["HRNR", "FLG", "FLG2", "LOR", "IVL", "TGM1", "TGM3",
                           "SPRR1A", "SPRR1B", "SPRR2A", "SPRR2E", "CASP14",
                           "KRT1", "KRT2", "KRT10"],
    "epidermal stem / WNT": ["LGR6", "LGR5", "LRIG1", "AXIN2", "WNT5A",
                             "DACT1", "POSTN", "TNC"],
}


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True)
    ap.add_argument("--gmt-dir", required=True)
    ap.add_argument("--compare", default=None,
                    help="GSE256271 ranked list from script 06, for the convergence test")
    ap.add_argument("--out", default="results/07_pathway_disease")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--lfc", type=float, default=1.0)
    ap.add_argument("--min-set", type=int, default=5)
    ap.add_argument("--max-set", type=int, default=500)
    ap.add_argument("--n-draws", type=int, default=5000)
    ap.add_argument("--gsea-perm", type=int, default=1000)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--skip-gsea", action="store_true")
    return ap.parse_args()


# --------------------------------------------------------------------------
# gene set matrix
# --------------------------------------------------------------------------
def build_matrix(libs, universe, min_set, max_set):
    """Boolean gene-set x gene matrix restricted to the tested universe.

    Set sizes are recounted AFTER restriction: a 300-gene set with 12 members
    among the tested genes is a 12-gene set for every test here, and using its
    nominal size would inflate every p-value it appears in.
    """
    idx = {g: i for i, g in enumerate(universe)}
    rows, names, lib_of, sizes = [], [], [], []
    for lib, sets in libs.items():
        for name, genes in sets.items():
            hit = [idx[g] for g in genes if g in idx]
            if min_set <= len(hit) <= max_set:
                v = np.zeros(len(universe), bool)
                v[hit] = True
                rows.append(v)
                names.append(name)
                lib_of.append(lib)
                sizes.append(len(hit))
    if not rows:
        return None, [], [], np.array([])
    # uint8 rather than bool: the null below gathers K columns and sums them
    # several thousand times, and uint8 sums faster than bool.
    return np.vstack(rows).astype(np.uint8), names, lib_of, np.array(sizes)


def ora(M, names, lib_of, sizes, universe, gene_list, label):
    """Hypergeometric over-representation of gene_list within universe."""
    idx = {g: i for i, g in enumerate(universe)}
    hit = np.zeros(len(universe), bool)
    for g in gene_list:
        if g in idx:
            hit[idx[g]] = True
    K = int(hit.sum())
    if K == 0:
        return pd.DataFrame(), 0
    # dtype= is load-bearing, not decoration. M is uint8, so a plain .sum()
    # returns uint64, and `overlap - 1` on a zero-overlap set underflows from 0
    # to 1.8e19 instead of giving -1. hypergeom.sf then returns 0 where it
    # should return 1, so every set the list does not touch arrives at the BH
    # step looking maximally significant. While zero-overlap sets were dropped
    # before correction this stayed invisible; once they are kept (as they must
    # be, to match the null) their 10,447 spurious zeros take the lowest ranks
    # and push each real hit to rank ~10,448 of 11,174, where the BH factor
    # n/rank is 1.07 - i.e. no correction at all. The random null at
    # random_set_null() already passes dtype=np.int32 and was never affected,
    # so the two sides were never comparable.
    overlap = M[:, hit].sum(axis=1, dtype=np.int32)
    N = len(universe)
    # P(X >= overlap) with the set size measured inside the universe
    p = hypergeom.sf(overlap - 1, N, sizes, K)
    t = pd.DataFrame({
        "stratum": label, "library": lib_of, "gene_set": names,
        "set_size_in_universe": sizes, "genes_in_list": overlap,
        "expected": sizes * K / N, "p_hypergeom": p,
    })
    # BH over the FULL set universe, before any filtering.
    #
    # Dropping zero-overlap sets first and correcting only the remainder makes
    # the real list face far fewer tests than the random lists of the null
    # below, which are corrected over every set. In this data that was 338 to
    # 2,694 tests against 11,834 - up to 35x more lenient for the real list -
    # and it manufactured the competitive result on its own. Both sides must be
    # corrected over the same universe; zero-overlap sets carry p = 1 and can
    # never be significant, so including them changes only the denominator, and
    # it changes it identically for both.
    t["padj_BH"] = C.bh(t["p_hypergeom"].values)
    t["fold_enrichment"] = t["genes_in_list"] / t["expected"].replace(0, np.nan)
    n_tested = len(t)
    t = t[t["genes_in_list"] > 0].copy()          # display filter only
    t = t.sort_values("p_hypergeom")
    t.attrs["n_tested"] = n_tested
    # Listing member genes means one 15,612-element AND per set, so it is done
    # only for the sets anyone will read.
    uni = np.array(universe)
    hit_idx = np.where(hit)[0]
    head = t.index[:200]
    gmap = {i: ";".join(sorted(uni[hit_idx[M[i, hit_idx] > 0]])) for i in head}
    t["genes"] = [gmap.get(i, "") for i in t.index]
    return t.reset_index(drop=True), K


def random_set_null(M, sizes, universe, K, n_draws, alpha, seed=0):
    """How many pathway hits would an arbitrary K-gene list give?

    Competitive null. The ORA above asks whether a pathway holds more of the
    list than chance would put there; it does not ask whether this list is
    special among lists of its size. Any set of co-expressed genes from one
    tissue shares annotation, so without this the ORA table cannot be read as
    evidence that the signature picks out a process.

    For fixed N and K the hypergeometric p depends only on (set size, overlap),
    so every value is tabulated once instead of being recomputed per draw. The
    naive form called hypergeom.sf n_draws x n_sets times, which for 5,000 draws
    over 12,000 sets is 60 million evaluations per stratum and does not finish.
    """
    rng = np.random.default_rng(seed)
    N = len(universe)
    uniq = np.unique(sizes)
    row_of = np.searchsorted(uniq, sizes)          # each set -> its size row
    kmax = int(min(uniq.max(), K))
    lut = np.ones((len(uniq), kmax + 2))
    for r, s in enumerate(uniq):
        top = int(min(s, K))
        lut[r, :top + 1] = hypergeom.sf(np.arange(top + 1) - 1, N, int(s), K)
        lut[r, top + 1:] = 0.0                      # overlap beyond min(s,K): impossible
    counts = np.empty(n_draws, int)
    for i in range(n_draws):
        idx = rng.choice(N, K, replace=False)
        overlap = M[:, idx].sum(axis=1, dtype=np.int32)
        counts[i] = int((C.bh(lut[row_of, overlap]) < alpha).sum())
    return counts


# --------------------------------------------------------------------------
def main():
    a = parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    log = []

    def say(s=""):
        print(s)
        log.append(s)

    # ---- the signature -------------------------------------------------
    de = pd.read_csv(a.table, index_col=0)
    de = de[~de.index.duplicated(keep="first")]
    universe = list(de.index)
    sig = de[(de["padj_BH"] < a.fdr) & (de["log2FC"].abs() >= a.lfc)]
    up = list(sig[sig["log2FC"] > 0].index)
    dn = list(sig[sig["log2FC"] < 0].index)

    say("=== Signature ===")
    say(f"   {len(universe):,} genes tested and annotatable (the ORA background)")
    say(f"   {int((de['padj_BH'] < a.fdr).sum()):,} at FDR < {a.fdr}")
    say(f"   {len(sig)} also |log2FC| >= {a.lfc}: {len(dn)} down, {len(up)} up "
        f"in lesional skin")
    mel_in_sig = [g for g in sig.index if g in MELANOCYTE_GENES]
    say(f"   of those, {len(mel_in_sig)} are melanocyte / pigmentation genes "
        f"({100*len(mel_in_sig)/max(len(sig),1):.0f}%)")

    say("\n   marker panels in the full ranked list:")
    for nm, panel in PANELS.items():
        p = de.reindex(panel).dropna(subset=["log2FC"])
        n_sig = int(((p["padj_BH"] < a.fdr) & (p["log2FC"].abs() >= a.lfc)).sum())
        say(f"     {nm:24s} {len(p):2d} measured, {n_sig:2d} pass, "
            f"median log2FC {p['log2FC'].median():+.2f}, "
            f"{int((p['log2FC'] > 0).sum())} up / {int((p['log2FC'] < 0).sum())} down")

    # ---- gene sets -----------------------------------------------------
    libs = C.load_gene_sets(a.gmt_dir)
    say(f"\n=== Gene set libraries ===")
    for lib, sets in sorted(libs.items()):
        say(f"   {lib:16s} {len(sets):6,} sets")
    M, names, lib_of, sizes = build_matrix(libs, universe, a.min_set, a.max_set)
    say(f"   {len(names):,} sets with {a.min_set}-{a.max_set} members among the "
        f"tested genes")

    # ---- 1. per-gene annotation ----------------------------------------
    say("\n=== 1. Per-gene annotation ===")
    uni_arr = np.array(universe)
    idx = {g: i for i, g in enumerate(universe)}
    long_rows, summ_rows = [], []
    for g in sig.index:
        if g not in idx:
            continue
        memb = M[:, idx[g]]
        hits = [(lib_of[i], names[i], int(sizes[i])) for i in np.where(memb)[0]]
        for lib, nm, sz in hits:
            long_rows.append({"gene": g, "log2FC": de.loc[g, "log2FC"],
                              "padj_BH": de.loc[g, "padj_BH"],
                              "library": lib, "gene_set": nm, "set_size": sz})
        summ_rows.append({
            "gene": g, "log2FC": de.loc[g, "log2FC"],
            "padj_BH": de.loc[g, "padj_BH"],
            "melanocyte_gene": g in MELANOCYTE_GENES,
            "n_sets": len(hits),
            "libraries": ";".join(sorted({h[0] for h in hits})) or "none",
            "smallest_sets": ";".join(nm for _, nm, _ in sorted(hits, key=lambda h: h[2])[:3]),
        })
    pd.DataFrame(long_rows).to_csv(out / "gene_annotation_long.csv", index=False)
    summ = pd.DataFrame(summ_rows).sort_values("log2FC")
    summ.to_csv(out / "gene_annotation_summary.csv", index=False)
    unann = summ[summ["n_sets"] == 0]
    say(f"   {len(summ)} genes annotated, {len(long_rows):,} gene x set memberships")
    say(f"   {len(unann)} of the signature genes belong to NO set of 5-500 members: "
        f"{', '.join(unann['gene'].head(12))}")

    # ---- 2+3. ORA, three strata, with the competitive null ---------------
    say("\n=== 2. Over-representation, split by melanocyte membership ===")
    strata = {}
    for direction, glist in (("down in lesional", dn), ("up in lesional", up),
                             ("both directions", list(sig.index))):
        mel = [g for g in glist if g in MELANOCYTE_GENES]
        free = [g for g in glist if g not in MELANOCYTE_GENES]
        for part, gl in (("whole", glist), ("melanocyte-only", mel),
                         ("melanocyte-free", free)):
            if len(gl) >= 5:
                strata[f"{direction} [{part}]"] = gl

    ora_tabs, null_rows = [], []
    for label, gl in strata.items():
        t, K = ora(M, names, lib_of, sizes, universe, gl, label)
        if not len(t):
            continue
        ora_tabs.append(t)
        n_sig = int((t["padj_BH"] < a.fdr).sum())
        null = random_set_null(M, sizes, universe, K, a.n_draws, a.fdr,
                               seed=abs(hash(label)) % 2**31)
        p_emp = float((null >= n_sig).mean())
        null_rows.append({
            "stratum": label, "n_genes": K, "n_sets_BH_sig": n_sig,
            "random_median": float(np.median(null)),
            "random_95th": float(np.percentile(null, 95)),
            "empirical_p": p_emp,
        })
        top = t.head(3)
        say(f"\n   {label}  ({K} genes)")
        say(f"     {n_sig} sets at BH < {a.fdr}; arbitrary {K}-gene lists give "
            f"a median of {np.median(null):.0f} (95th pct {np.percentile(null,95):.0f}), "
            f"empirical p = {p_emp:.3f}")
        for _, r in top.iterrows():
            say(f"     {r['library']:12s} {r['gene_set'][:52]:52s} "
                f"{int(r['genes_in_list'])}/{int(r['set_size_in_universe'])} "
                f"fold {r['fold_enrichment']:.1f} BH {r['padj_BH']:.2e}")

    pd.concat(ora_tabs, ignore_index=True).to_csv(out / "ORA.csv", index=False)
    null_tab = pd.DataFrame(null_rows)
    null_tab.to_csv(out / "ORA_random_null.csv", index=False)

    # ---- 4. preranked GSEA ----------------------------------------------
    gsea = pd.DataFrame()
    if not a.skip_gsea:
        say("\n=== 4. Preranked GSEA over the whole ranked list ===")
        try:
            import gseapy
            rank = (-np.log10(de["pvalue"].clip(lower=1e-300))
                    * np.sign(de["log2FC"])).sort_values(ascending=False)
            rank = rank[np.isfinite(rank)]
            rnk = pd.DataFrame({0: rank.index, 1: rank.values})
            frames = []
            for lib in sorted(libs):
                gmt = {k: v for k, v in libs[lib].items()}
                # GO BP carries ~10,000 sets; at the full permutation count it
                # alone outruns the time limit, and its FDR is already the
                # coarsest thing in the table.
                perm = a.gsea_perm if len(gmt) < 3000 else max(200, a.gsea_perm // 5)
                try:
                    res = gseapy.prerank(rnk=rnk, gene_sets=gmt,
                                         permutation_num=perm,
                                         min_size=a.min_set, max_size=a.max_set,
                                         threads=a.threads, seed=0,
                                         outdir=None, verbose=False).res2d
                except Exception as e:
                    say(f"   {lib}: GSEA failed ({type(e).__name__})")
                    continue
                res["library"] = lib
                res["permutations"] = perm
                frames.append(res)
                say(f"   {lib:16s} {len(res):6,} sets scored at {perm} permutations")
            if frames:
                gsea = pd.concat(frames, ignore_index=True)
                for c in ["NES", "FDR q-val", "NOM p-val"]:
                    gsea[c] = pd.to_numeric(gsea[c], errors="coerce")
                gsea = gsea.sort_values("FDR q-val")
                gsea.to_csv(out / "GSEA.csv", index=False)
                n25 = int((gsea["FDR q-val"] < 0.25).sum())
                n05 = int((gsea["FDR q-val"] < 0.05).sum())
                say(f"   {len(gsea):,} sets scored; {n05} at FDR < 0.05, "
                    f"{n25} at FDR < 0.25")
                say("\n   strongest sets by |NES| among those at FDR < 0.25:")
                g = gsea[gsea["FDR q-val"] < 0.25].copy()
                g["absNES"] = g["NES"].abs()
                for _, r in g.sort_values("absNES", ascending=False).head(18).iterrows():
                    say(f"     {r['NES']:+.2f}  FDR {r['FDR q-val']:.3f}  "
                        f"{r['library']:11s} {str(r['Term'])[:56]}")
        except ImportError:
            say("   gseapy not installed - GSEA skipped")

    # ---- 5. cross-dataset convergence ------------------------------------
    say("\n=== 5. Cross-dataset convergence with GSE256271 (script 06) ===")
    conv_rows = []
    if a.compare and Path(a.compare).exists() and len(gsea):
        other = pd.read_csv(a.compare)
        # script 06 wrote its ranked list; its GSEA table sits beside it
        other_gsea_path = Path(a.compare).parent / "GSEA_preranked.csv"
        if not other_gsea_path.exists():
            cands = sorted(Path(a.compare).parent.glob("GSEA*.csv"))
            other_gsea_path = next((c for c in cands if "swap" not in c.name), None)
        if other_gsea_path and other_gsea_path.exists():
            o = pd.read_csv(other_gsea_path)
            for c in ["NES", "FDR q-val"]:
                if c in o:
                    o[c] = pd.to_numeric(o[c], errors="coerce")
            key = "Term" if "Term" in o else o.columns[0]
            merged = gsea.merge(o[[key, "NES", "FDR q-val"]], on=key,
                                suffixes=("_GSE311770", "_GSE256271"))
            merged = merged.dropna(subset=["NES_GSE311770", "NES_GSE256271"])
            if len(merged) > 10:
                r = np.corrcoef(merged["NES_GSE311770"], merged["NES_GSE256271"])[0, 1]
                say(f"   {len(merged):,} sets scored in both; NES correlation "
                    f"r = {r:+.3f}")
                say("   (a disease contrast and a treatment-response contrast are "
                    "different questions,")
                say("    so a high correlation is NOT expected; this is a check for "
                    "shared axes)")
                both = merged[(merged["FDR q-val_GSE311770"] < 0.25) &
                              (merged["FDR q-val_GSE256271"] < 0.25)]
                say(f"\n   {len(both)} sets reach FDR < 0.25 in BOTH datasets:")
                for _, rr in both.iterrows():
                    agree = "same" if rr["NES_GSE311770"] * rr["NES_GSE256271"] > 0 else "OPPOSITE"
                    say(f"     {str(rr[key])[:50]:50s} "
                        f"GSE311770 {rr['NES_GSE311770']:+.2f}  "
                        f"GSE256271 {rr['NES_GSE256271']:+.2f}  {agree}")
                    conv_rows.append({
                        "gene_set": rr[key],
                        "NES_GSE311770": rr["NES_GSE311770"],
                        "FDR_GSE311770": rr["FDR q-val_GSE311770"],
                        "NES_GSE256271": rr["NES_GSE256271"],
                        "FDR_GSE256271": rr["FDR q-val_GSE256271"],
                        "direction": agree,
                    })
                merged.to_csv(out / "GSEA_both_datasets.csv", index=False)

                # the specific sets script 06 flagged
                say("\n   the sets script 06 highlighted, as they score here:")
                for pat in ["KERATINIZATION", "CORNIFIED_ENVELOPE",
                            "INTEGRIN", "COLLAGEN_CHAIN_TRIMERIZATION"]:
                    hit = merged[merged[key].astype(str).str.contains(pat, case=False)]
                    for _, rr in hit.iterrows():
                        say(f"     {str(rr[key])[:50]:50s} "
                            f"GSE311770 NES {rr['NES_GSE311770']:+.2f} "
                            f"(FDR {rr['FDR q-val_GSE311770']:.3f})  "
                            f"GSE256271 NES {rr['NES_GSE256271']:+.2f} "
                            f"(FDR {rr['FDR q-val_GSE256271']:.3f})")
        else:
            say("   script 06's GSEA table not found - convergence test skipped")
    else:
        say("   no comparison table given, or no GSEA run - convergence test skipped")
    if conv_rows:
        pd.DataFrame(conv_rows).to_csv(out / "convergence.csv", index=False)

    # ---- limitations ------------------------------------------------------
    n_free = null_tab[null_tab["stratum"].str.contains("melanocyte-free")]
    lim = [
        "LIMITATIONS of the GSE311770 pathway annotation (06b)",
        "=" * 58, "",
        f"Background. Enrichment is against the {len(universe):,} genes that were",
        "tested and carry a symbol, not against all human genes. 2,104 Ensembl IDs",
        "in the edgeR output had no symbol in the annotation used here and are",
        "absent from every test below; they include novel and non-coding loci, and",
        "one of them (ENSG00000283183) is among the strongest upregulated genes.",
        "A pathway test cannot see a gene it cannot name.",
        "",
        "Circularity. A vitiligo lesion is defined by absent melanocytes, so",
        f"pigmentation enrichment is the inclusion criterion restated. {len(mel_in_sig)} of the",
        f"{len(sig)} threshold-passing genes are melanocyte genes. Read the",
        "melanocyte-free stratum, not the whole-signature stratum, for anything",
        "that is not melanocyte counting.",
        "",
        "Composition. Bulk biopsies differ in more than melanocyte content.",
        "Haemoglobin genes move strongly in this contrast, which points to",
        "differing vascular or blood content between sampling sites. Keratinocyte",
        "and immune proportions are likewise unmeasured. None of these tests can",
        "separate a change in cell-type proportion from a change in per-cell",
        "transcription; that needs single-cell or deconvolution data.",
        "",
        "Annotation bias. GO, Reactome and KEGG describe well-studied genes far",
        "better than obscure ones, so enrichment partly tracks study effort.",
        "Sets were also resized to their membership among the tested genes; a",
        "nominally large set can be a handful of genes here.",
        "",
        "Design. The paired model is the better analysis but is NOT what the",
        "source publication ran: on the three within-patient contrasts the",
        "published DEG counts match an unpaired model (deviation 30 across the",
        "three) and not a paired one (deviation 159). Results here therefore",
        "differ from the paper's by design, deliberately.",
        "",
        "Covariates. Age and sex are absent from GEO and cannot be adjusted;",
        "the paper reports that patients and controls differ in both. Plate was",
        "recovered from the sample names and is only mildly unbalanced",
        "(chi-square p = 0.28), and it is not adjusted in this contrast because",
        "the paired model already blocks on patient.",
        "",
    ]
    if len(n_free):
        lim += ["Competitive null. For the melanocyte-free strata the empirical",
                "p-values against random gene lists of the same size were:"]
        for _, r in n_free.iterrows():
            lim.append(f"  {r['stratum']:40s} {int(r['n_sets_BH_sig']):4d} hits, "
                       f"random median {r['random_median']:.0f}, p = {r['empirical_p']:.3f}")
        lim += ["A non-significant value means this gene list gives no more pathway",
                "hits than an arbitrary list of its size drawn from the same",
                "background, whatever the individual BH values suggest.", ""]
    lim += ["Convergence. Agreement between GSE311770 and GSE256271 is suggestive,",
            "not confirmatory: the two ask different questions (disease vs",
            "treatment response), use different platforms, and GSE256271 has four",
            "patient pairs, where the smallest attainable exact p is 0.125.",
            "Replication in an independent cohort of adequate size is still needed.",
            ""]
    (out / "LIMITATIONS.txt").write_text("\n".join(lim))
    (out / "run_log.txt").write_text("\n".join(log))
    say("\n" + "\n".join(lim[-6:]))
    say(f"Written to {out.resolve()}")


if __name__ == "__main__":
    main()
