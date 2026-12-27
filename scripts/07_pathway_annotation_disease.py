"""
07_pathway_annotation_disease.py  -  pathway annotation of the lesional signature
in GSE311770, built on the paired edgeR result of script 03.

The problem this script is built around
--------------------------------------
A vitiligo lesion is DEFINED by absent melanocytes, so its signature is bound to
contain pigmentation genes, and "melanogenesis is enriched" restates the
inclusion criterion. Every over-representation test is therefore run on the
whole list, on its melanocyte genes only, and with every melanocyte gene removed.

What is tested
--------------
  1. Per-gene annotation of the genes at FDR < 0.05 and |log2FC| >= 1.
  2. Over-representation (hypergeometric) against the genes actually tested.
     Benjamini-Hochberg runs over EVERY gene set, including those the list does
     not touch, exactly as it does for the random lists in 3.
  3. A competitive null: how many sets does an arbitrary list of the same size
     call significant under the identical procedure?
  4. Preranked GSEA over the whole ranked list, which needs no threshold. The GO
     collection (10,461 sets) is left out of GSEA for memory (--gsea-exclude) and
     is included in 1 to 3.
  5. Cross-cohort comparison with script 06's GSEA of GSE256271.

Inputs
------
  --table     DE_lesional_vs_non_lesional_paired_symbols.csv.gz  (script 03)
  --gmt-dir   folder of .gmt gene set files
  --compare   GSEA_ranked_list.csv.gz from script 06

Outputs (written to --out)
--------------------------
  gene_annotation_long.csv.gz   one row per gene x pathway
  gene_annotation_summary.csv   one row per gene
  ORA.csv.gz                    over-representation, all strata
  ORA_random_null.csv           the competitive null
  GSEA.csv.gz                   preranked GSEA
  GSEA_both_datasets.csv        sets scored in both cohorts
  convergence.csv               sets at FDR < 0.25 in both cohorts
  LIMITATIONS.txt, run_log.txt  written automatically from the run
  plotted by plots/plot_07_pathway_disease.py

Usage
-----
  python 07_pathway_annotation_disease.py \
      --table ../results/03_differential_expression/DE_lesional_vs_non_lesional_paired_symbols.csv.gz \
      --gmt-dir ../data/genesets \
      --compare ../results/06_pathway_response/GSEA_ranked_list.csv.gz \
      --out ../results/07_pathway_disease
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

import common as C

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


# Name patterns behind "immune sets" and "proliferation sets" in the documents.
THEMES = {
    "immune": (r"INTERFERON|INTERLEUKIN|(?:^|_)IL\d|CYTOKINE|CHEMOKINE|COMPLEMENT|"
               r"ALLOGRAFT|GRAFT_VERSUS|IMMUN|INFLAMM|T_CELL|B_CELL|(?:^|_)TCR|(?:^|_)BCR|"
               r"NK_CELL|NATURAL_KILLER|PD_1|CTLA4|CD28|ANTIGEN|TOLL_LIKE|LEUKOCYTE|"
               r"LYMPHO|NEUTROPHIL|MACROPHAGE|ASTHMA|LUPUS|LEISHMANIA|AUTOIMMUN"),
    "proliferation": (r"(?:^|_)MYC(?:_|$)|E2F|G2M|CELL_CYCLE|MITOTIC|DNA_REPLICATION|"
                      r"RETINOBLASTOMA|RRNA|S_PHASE|G1_S|DNA_STRAND_ELONGATION|"
                      r"RIBOSOME_BIOGENESIS"),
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
    ap.add_argument("--gsea-exclude", nargs="*", default=["GO"],
                    help="libraries left out of GSEA (memory); still used in ORA")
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
    # M is uint8. Without dtype= the sum is unsigned, "overlap - 1" wraps round
    # to 1.8e19 for a set the list does not touch, and its p comes out as 0
    # instead of 1.
    overlap = M[:, hit].sum(axis=1, dtype=np.int32)
    N = len(universe)
    # P(X >= overlap) with the set size measured inside the universe
    p = hypergeom.sf(overlap - 1, N, sizes, K)
    t = pd.DataFrame({
        "stratum": label, "library": lib_of, "gene_set": names,
        "set_size_in_universe": sizes, "genes_in_list": overlap,
        "expected": sizes * K / N, "p_hypergeom": p,
    })
    # BH over every set, before anything is dropped. The random lists below are
    # corrected over every set too; dropping untouched sets first would give the
    # real list a much smaller penalty than the lists it is compared with.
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
    if not a.skip_gsea:
        # Fail before any work is done. Carrying on without gseapy would leave
        # a results folder that looks complete and has no GSEA in it.
        try:
            import gseapy
        except ImportError:
            raise SystemExit("gseapy is not installed: pip install -r requirements.txt "
                             "(or pass --skip-gsea to leave GSEA out on purpose)")
    if a.compare and not Path(a.compare).exists():
        raise SystemExit(f"--compare file not found: {a.compare} (run script 06 first)")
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
    # how many tested genes have no symbol, and so cannot appear below
    ens = Path(str(a.table).replace("_symbols", ""))
    n_unnamed, top_unnamed = None, ""
    if ens != Path(a.table) and ens.exists():
        e = pd.read_csv(ens)
        no = e[e["symbol"].isna()]
        n_unnamed = len(no)
        hit = no[(no["FDR"] < a.fdr) & (no["logFC"].abs() >= a.lfc)]
        top_unnamed = ", ".join(hit["gene"].astype(str))
    sig = de[(de["padj_BH"] < a.fdr) & (de["log2FC"].abs() >= a.lfc)]
    up = list(sig[sig["log2FC"] > 0].index)
    dn = list(sig[sig["log2FC"] < 0].index)

    say("=== Signature ===")
    say(f"   {len(universe):,} genes tested and annotatable (the ORA background)")
    say(f"   {int((de['padj_BH'] < a.fdr).sum()):,} at FDR < {a.fdr}")
    say(f"   {len(sig)} also |log2FC| >= {a.lfc}: {len(dn)} down, {len(up)} up "
        f"in lesional skin")
    mel_in_sig = [g for g in sig.index if g in C.MELANOCYTE_GENES]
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
            "melanocyte_gene": g in C.MELANOCYTE_GENES,
            "n_sets": len(hits),
            "libraries": ";".join(sorted({h[0] for h in hits})) or "none",
            "smallest_sets": ";".join(nm for _, nm, _ in sorted(hits, key=lambda h: h[2])[:3]),
        })
    pd.DataFrame(long_rows).to_csv(out / "gene_annotation_long.csv.gz", index=False)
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
        mel = [g for g in glist if g in C.MELANOCYTE_GENES]
        free = [g for g in glist if g not in C.MELANOCYTE_GENES]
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
                               seed=C.stable_seed(label))
        p_emp = (1 + int((null >= n_sig).sum())) / (1 + a.n_draws)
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
            f"empirical p = {p_emp:.4f}")
        for _, r in top.iterrows():
            say(f"     {r['library']:12s} {r['gene_set'][:52]:52s} "
                f"{int(r['genes_in_list'])}/{int(r['set_size_in_universe'])} "
                f"fold {r['fold_enrichment']:.1f} BH {r['padj_BH']:.2e}")

    pd.concat(ora_tabs, ignore_index=True).to_csv(out / "ORA.csv.gz", index=False)
    null_tab = pd.DataFrame(null_rows)
    null_tab.to_csv(out / "ORA_random_null.csv", index=False)

    # ---- 4. preranked GSEA ----------------------------------------------
    gsea = pd.DataFrame()
    if not a.skip_gsea:
        say("\n=== 4. Preranked GSEA over the whole ranked list ===")
        rank = (-np.log10(de["pvalue"].clip(lower=1e-300))
                * np.sign(de["log2FC"])).sort_values(ascending=False)
        rank = rank[np.isfinite(rank)]
        rnk = pd.DataFrame({0: rank.index, 1: rank.values})
        frames = []
        for lib in sorted(libs):
            if lib in a.gsea_exclude:
                say(f"   {lib:16s} left out (--gsea-exclude)")
                continue
            res = gseapy.prerank(rnk=rnk, gene_sets=dict(libs[lib]),
                                 permutation_num=a.gsea_perm,
                                 min_size=a.min_set, max_size=a.max_set,
                                 threads=a.threads, seed=0,
                                 outdir=None, verbose=False).res2d
            res["library"] = lib
            frames.append(res)
            say(f"   {lib:16s} {len(res):6,} sets scored at {a.gsea_perm} permutations")
        gsea = pd.concat(frames, ignore_index=True)
        for c in ["NES", "FDR q-val", "NOM p-val"]:
            gsea[c] = pd.to_numeric(gsea[c], errors="coerce")
        gsea = gsea.sort_values(["FDR q-val", "NES"])
        gsea.to_csv(out / "GSEA.csv.gz", index=False)
        n25 = int((gsea["FDR q-val"] < 0.25).sum())
        s05 = gsea[gsea["FDR q-val"] < 0.05]
        say(f"   {len(gsea):,} sets scored; {len(s05)} at FDR < 0.05 "
            f"({int((s05['NES'] < 0).sum())} negative, {int((s05['NES'] > 0).sum())} "
            f"positive), {n25} at FDR < 0.25")
        # Two themes, each defined by a pattern on the set names written down here,
        # so the counts quoted in the documents can be reproduced.
        for theme, pat in THEMES.items():
            th = s05[s05["Term"].str.contains(pat, case=False, regex=True)]
            say(f"   {theme}: {len(th)} sets at FDR < 0.05, "
                f"{int((th['NES'] < 0).sum())} negative, {int((th['NES'] > 0).sum())} positive")
        say("\n   strongest sets by |NES| among those at FDR < 0.05:")
        g = s05.assign(absNES=s05["NES"].abs()).sort_values("absNES", ascending=False)
        for _, r in g.head(18).iterrows():
            say(f"     {r['NES']:+.2f}  FDR {r['FDR q-val']:.3f}  "
                f"{r['library']:11s} {str(r['Term'])[:56]}")

    # ---- 5. cross-dataset convergence ------------------------------------
    say("\n=== 5. Cross-dataset convergence with GSE256271 (script 06) ===")
    conv_rows = []
    if a.compare and len(gsea):
        o = pd.read_csv(a.compare)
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
        say("   no comparison table given, or no GSEA run - convergence test skipped")
    pd.DataFrame(conv_rows, columns=["gene_set", "NES_GSE311770", "FDR_GSE311770",
                                     "NES_GSE256271", "FDR_GSE256271", "direction"]
                 ).to_csv(out / "convergence.csv", index=False)

    # ---- limitations ------------------------------------------------------
    n_free = null_tab[null_tab["stratum"].str.contains("melanocyte-free")]
    lim = [
        "LIMITATIONS of the GSE311770 pathway annotation (script 07)",
        "=" * 58, "",
        f"Background. Enrichment is against the {len(universe):,} genes that were",
        "tested and carry a symbol, not against all human genes."
        + (f" {n_unnamed:,} tested genes" if n_unnamed is not None else ""),
        ("have no symbol in the annotation used and are absent from every test below"
         + (f", among them {top_unnamed}, which passes both thresholds" if top_unnamed else "")
         + ".") if n_unnamed is not None else "",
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
        "Design. The paired model is the one the source publication states for",
        "its within-patient comparisons. The DEG counts still differ from the",
        "published ones; script 04 shows how far the unstated gene filter moves them.",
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
                       f"random median {r['random_median']:.0f}, p = {r['empirical_p']:.4f}")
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
