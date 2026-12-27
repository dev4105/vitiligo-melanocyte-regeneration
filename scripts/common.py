"""
common.py - shared helpers for the vitiligo integrated analysis.

Every task script imports this. Nothing here is specific to one dataset.

Contents
  loading        read_gse_table, recover_raw_counts, collapse_to_symbols
  statistics     moderated_t (limma-style empirical Bayes), bh, signflip_p,
                 paired_moderated, group_moderated
  nulls          flip_configs, label_swap_null, random_set_null, stable_seed
  gene lists     MELANOCYTE_GENES, MARKER_PANELS (one copy, used by every script)
  gene sets      read_gmt, load_gene_sets, score_signature
  plotting       PALETTE and style_axes (colours validated for colour-vision
                 deficiency; see the project README)

Which test is used where: the 4-pair cohort (GSE256271) is ranked with a
moderated t-test on log2 values, which is well behaved at that size. The large
cohort (GSE311770) has raw counts and is tested with edgeR in script 03.
"""

from __future__ import annotations

import gzip
import itertools
import re
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import special, stats

# --------------------------------------------------------------------------
# Colours. Categorical slots validated for colour-vision deficiency.
# --------------------------------------------------------------------------
PALETTE = {
    "blue": "#2a78d6", "orange": "#eb6834", "aqua": "#1baf7a", "yellow": "#eda100",
    "magenta": "#e87ba4", "green": "#008300", "violet": "#6250d6", "red": "#e34948",
    "grey": "#b5b4ae", "ink": "#0b0b0b", "ink2": "#52514e", "grid": "#e6e5e1",
}
# Condition colours used across every figure in this project
C_HEALTHY, C_NONLESIONAL = "#1baf7a", "#eda100"
C_PERILESIONAL, C_LESIONAL = "#6250d6", "#e34948"
C_R, C_NR = "#2a78d6", "#eb6834"
C_UP, C_DOWN, C_NS = "#e34948", "#2a78d6", "#b5b4ae"
INK, INK2, GRID = PALETTE["ink"], PALETTE["ink2"], PALETTE["grid"]


def style_axes(ax):
    """Recessive grid and axes, no top/right spines."""
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


# --------------------------------------------------------------------------
# Gene lists. Each is written once, here, so that no two scripts can disagree.
# --------------------------------------------------------------------------
# Genes whose level in bulk skin mostly reports how many melanocytes are present.
MELANOCYTE_GENES = {
    "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "MITF", "KIT", "SOX10", "PAX3",
    "EDNRB", "MC1R", "OCA2", "SLC45A2", "GPR143", "TRPM1", "SLC24A5", "PCSK2",
    "BCAN", "PLP1", "LGI3", "CAPN3", "VEPH1", "KIF1A", "RAB38", "GPNMB",
    "MLPH", "RAB27A", "SLC24A4", "APOD", "S100B", "CDH19", "ERBB3", "PLEKHB1",
    "ATP10A", "GJB1", "SCN7A", "COL9A3",
}

# Marker panels scored per patient by scripts 08 and 09.
MARKER_PANELS = {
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
for _name, _genes in MARKER_PANELS.items():
    assert len(_genes) == len(set(_genes)), f"duplicate gene in panel {_name}"

# Gene-set names use underscores, and "_" is a word character, so \bWNT\b never
# matches KEGG_WNT_SIGNALING_PATHWAY. Match on underscore boundaries instead.
WNT_SET_PATTERN = r"(?:^|_)WNT(?:_|\d|$)|CATENIN"


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------
EXCEL_DATE_RE = re.compile(
    r"^\d{1,2}-(jan|feb|mar|apr|may|jun|jul|aug|sep|oct|nov|dec)$", re.I)


def make_unique(index):
    """Make a gene index unique without silently dropping rows."""
    seen, out = {}, []
    for g in index:
        seen[g] = seen.get(g, 0) + 1
        out.append(g if seen[g] == 1 else f"{g}__dup{seen[g]}")
    return out


def read_gse_table(path, index_col=0, sep=None):
    """Read a GEO supplementary table (plain or gzipped), index made unique.

    Returns (dataframe, notes) where notes lists anything odd that was found,
    such as Excel-mangled gene names. Nothing is dropped silently.
    """
    notes = []
    df = pd.read_csv(path, index_col=index_col, sep=sep,
                     engine="python" if sep is None else "c")
    df.index = df.index.astype(str).str.strip()
    mangled = sorted({g for g in df.index if EXCEL_DATE_RE.match(g)})
    if mangled:
        notes.append(f"{len(mangled)} Excel-mangled gene names (MARCHF/MTARC/SEPTIN "
                     f"family, unrecoverable): {', '.join(mangled)}")
    n_dup = int(pd.Index(df.index).duplicated().sum())
    if n_dup:
        notes.append(f"{n_dup} duplicated row labels made unique with __dup suffixes")
        df.index = make_unique(df.index)
    return df, notes


def recover_raw_counts(values: pd.DataFrame):
    """Recover raw counts from DESeq2-normalized values.

    DESeq2 divides each raw count by one per-sample size factor, so every value
    in a column is a whole multiple of (1 / size factor). If that holds for
    >= 99.9% of non-zero values in every column, the raw counts are recoverable.

    Returns (counts, size_factors) or (None, None) if the pattern does not hold.
    """
    units = {}
    for c in values.columns:
        v = values[c][values[c] > 0]
        if v.empty:
            return None, None
        ratio = v / v.min()
        if np.mean(np.abs(ratio - ratio.round()) < 1e-3) < 0.999:
            return None, None
        units[c] = v.min()
    counts = pd.DataFrame(
        {c: (values[c] / units[c]).round().astype(int) for c in values.columns},
        index=values.index)
    return counts, pd.Series({c: 1 / u for c, u in units.items()})


def collapse_to_symbols(df: pd.DataFrame, symbols: pd.Series, how="sum"):
    """Collapse probe/transcript rows to one row per gene symbol."""
    out = df.copy()
    out.index = pd.Index(symbols.values).str.upper()
    if how == "sum":
        return out.groupby(level=0).sum()
    return out.groupby(level=0).max()


# --------------------------------------------------------------------------
# Statistics: limma-style empirical Bayes moderated t-test
# --------------------------------------------------------------------------
def trigamma_inverse(x):
    if x > 1e7:
        return 1 / np.sqrt(x)
    if x < 1e-6:
        return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y += dif
        if -dif / y < 1e-8:
            break
    return y


def fit_fdist(s2, df, covariate=None):
    """Smyth (2004) moment estimates of prior df (d0) and prior variance.

    With a covariate (mean log-expression) the prior variance follows a lowess
    trend on abundance, which is limma-trend.
    """
    s2 = np.asarray(s2, float)
    pos = s2[s2 > 0]
    if pos.size == 0:
        return np.inf, np.full(len(s2), 1.0)
    s2 = np.maximum(s2, np.median(pos) * 1e-5)
    e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2)
    n = len(e)
    if covariate is None:
        emean = np.full(n, e.mean())
        evar = np.sum((e - e.mean()) ** 2) / (n - 1)
    else:
        from statsmodels.nonparametric.smoothers_lowess import lowess
        cov = np.asarray(covariate, float)
        emean = lowess(e, cov, frac=0.4, delta=0.01 * np.ptp(cov), return_sorted=False)
        evar = np.sum((e - emean) ** 2) / (n - 4)
    evar -= special.polygamma(1, df / 2)
    if evar > 0:
        d0 = 2 * trigamma_inverse(evar)
        s0sq = np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0, s0sq = np.inf, np.exp(emean)
    return d0, s0sq


def moderated_t(D, A=None, trend=True):
    """Moderated one-sample t-test on a matrix of per-unit differences.

    D : genes x units matrix of log2 differences (paired design) or residuals.
    A : mean log2 expression per gene, for the variance trend.

    Returns (mean_diff, t, p, d0).
    """
    D = np.asarray(D, float)
    n = D.shape[1]
    df = n - 1
    dbar = D.mean(axis=1)
    s2 = D.var(axis=1, ddof=1)
    d0, s0sq = fit_fdist(s2, df, A if trend and A is not None else None)
    if np.isinf(d0):
        s2post, dft = s0sq, np.inf
    else:
        s2post, dft = (d0 * s0sq + df * s2) / (d0 + df), df + d0
    t = dbar / np.sqrt(s2post / n)
    p = 2 * (stats.norm.sf(np.abs(t)) if np.isinf(dft) else stats.t.sf(np.abs(t), dft))
    return dbar, t, p, d0


def moderated_two_group(L, g1, g2, trend=True):
    """Moderated two-sample t-test (unpaired), limma-trend style.

    L : genes x samples log2 expression. g1, g2 : column lists.
    Returns a DataFrame with log2FC (g1 - g2), t, p, padj.
    """
    X1, X2 = L[g1].values, L[g2].values
    n1, n2 = X1.shape[1], X2.shape[1]
    df = n1 + n2 - 2
    m1, m2 = X1.mean(axis=1), X2.mean(axis=1)
    s2 = ((X1.var(axis=1, ddof=1) * (n1 - 1) + X2.var(axis=1, ddof=1) * (n2 - 1)) / df)
    A = np.concatenate([X1, X2], axis=1).mean(axis=1)
    d0, s0sq = fit_fdist(s2, df, A if trend else None)
    if np.isinf(d0):
        s2post, dft = s0sq, np.inf
    else:
        s2post, dft = (d0 * s0sq + df * s2) / (d0 + df), df + d0
    se = np.sqrt(s2post * (1 / n1 + 1 / n2))
    t = (m1 - m2) / se
    p = 2 * (stats.norm.sf(np.abs(t)) if np.isinf(dft) else stats.t.sf(np.abs(t), dft))
    return pd.DataFrame({"log2FC": m1 - m2, "t": t, "pvalue": p,
                         "padj_BH": bh(p), "mean_log2expr": A,
                         "mean_g1": m1, "mean_g2": m2}, index=L.index)


def bh(p):
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, float)
    ok = ~np.isnan(p)
    out = np.full(len(p), np.nan)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return out
    order = np.argsort(pv)
    q = np.minimum.accumulate((pv[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    adj = np.empty(n)
    adj[order] = np.minimum(q, 1)
    out[ok] = adj
    return out


def signflip_p(d):
    """Exact two-sided sign-flip p-value for a paired difference vector.

    With k pairs the smallest attainable value is 2 / 2**k (0.125 at k = 4).
    """
    d = np.asarray(d, float)
    obs = abs(d.mean())
    sums = [abs((d * np.array(s)).mean())
            for s in itertools.product([1, -1], repeat=len(d))]
    return float(np.mean(np.array(sums) >= obs - 1e-12))


# --------------------------------------------------------------------------
# Nulls
# --------------------------------------------------------------------------
def flip_configs(n):
    """Every within-pair label swap, one per mirror pair (first pair fixed)."""
    return [np.array((1,) + f) for f in itertools.product([1, -1], repeat=n - 1)]


def label_swap_null(D, A, stat_fn, trend=True):
    """Apply stat_fn to the observed labels and to every within-pair swap.

    D : genes x pairs differences. stat_fn : p-values -> a scalar summary.
    Returns a DataFrame with one row per configuration, observed first.
    """
    rows = []
    for f in flip_configs(D.shape[1]):
        _, _, p, _ = moderated_t(D * f, A, trend)
        label = ("OBSERVED" if (f > 0).all()
                 else "swap " + ",".join(str(i + 1) for i, s in enumerate(f) if s < 0))
        rows.append({"config": label, **stat_fn(p)})
    return pd.DataFrame(rows)


def stable_seed(label):
    """A seed from a string that is the same in every run.

    Python's own hash() of a string changes from one process to the next, so a
    null seeded with it can never be reproduced.
    """
    return zlib.crc32(str(label).encode()) % 2**31


def zscore_differences(L, D):
    """Per-gene paired differences divided by that gene's SD across samples.

    This puts the differences on the scale score_signature uses, so the mean of
    a gene set here equals the difference of its signature scores exactly.
    Genes that never vary carry no information and are dropped.
    """
    sd = L.std(axis=1)
    keep = sd > 0
    return D.loc[keep].div(sd[keep], axis=0)


def random_set_null(diff_matrix, genes, n_random=20000, seed=0, strata=None):
    """Compare a gene set's mean difference with random sets of the same size.

    Answers: is this set's shift larger than you would get from any arbitrary
    set of the same size drawn from the same genes? Ignores gene-gene
    correlation, so it is optimistic; treat it as a floor, not a proof.

    The result is on whatever scale diff_matrix is on. With strata (a Series of
    bin labels per gene) each random set copies the gene set's own make-up over
    those bins, which is how a detection-matched null is drawn.

    Returns (observed, p, n_genes, null_draws). p = (1 + hits) / (1 + draws), so
    it can never be reported as zero.
    """
    rng = np.random.default_rng(seed)
    genes = [g for g in dict.fromkeys(genes) if g in diff_matrix.index]
    if not genes:
        return np.nan, np.nan, 0, np.array([])
    row_mean = diff_matrix.mean(axis=1)
    obs = float(row_mean[genes].mean())
    vals = row_mean.values
    null = np.zeros(n_random)
    if strata is None:
        for i in range(n_random):
            null[i] = vals[rng.choice(len(vals), len(genes), replace=False)].mean()
    else:
        s = strata.reindex(diff_matrix.index)
        need = s[genes].value_counts()
        pools = {b: np.flatnonzero(s.values == b) for b in need.index}
        for i in range(n_random):
            null[i] = sum(vals[rng.choice(pools[b], k, replace=False)].sum()
                          for b, k in need.items()) / len(genes)
    p = (1 + int(np.sum(np.abs(null) >= abs(obs)))) / (1 + n_random)
    return obs, p, len(genes), null


def histogram_table(draws, observed, bins=60):
    """Binned null draws, so a plot can be redrawn without re-running the null."""
    lo, hi = min(draws.min(), observed), max(draws.max(), observed)
    n, edges = np.histogram(draws, bins=bins, range=(lo, hi))
    return pd.DataFrame({"left": edges[:-1], "right": edges[1:], "draws": n})


# --------------------------------------------------------------------------
# Gene sets
# --------------------------------------------------------------------------
def read_gmt(path):
    """Read a GMT file into {set_name: [gene symbols]}."""
    opener = gzip.open if str(path).endswith(".gz") else open
    sets = {}
    with opener(path, "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > 2:
                sets[parts[0]] = list(dict.fromkeys(g.upper() for g in parts[2:] if g))
    return sets


def load_gene_sets(folder):
    """Load every GMT in a folder as {library_name: {set: [genes]}}.

    Accepts both .gmt and .gmt.gz, so a repository can ship the libraries
    compressed without the caller needing to know which form is on disk.
    """
    libs = {}
    for f in sorted(Path(folder).glob("*.gmt*")):
        if f.suffix not in (".gmt", ".gz"):
            continue
        name = f.name[:-7] if f.name.endswith(".gmt.gz") else f.stem
        libs[name] = read_gmt(f)
    return libs


def find_sets(libs, pattern):
    """Every (library, set_name, genes) whose name matches a regex."""
    out = []
    for lib, sets in libs.items():
        for name, genes in sets.items():
            if re.search(pattern, name, re.I):
                out.append((lib, name, genes))
    return out


def score_signature(L, genes, samples=None):
    """Mean z-score across a gene set, per sample.

    Each gene is z-scored across the samples given, then averaged. Genes absent
    from L are dropped. Returns (scores, n_genes_used).
    """
    cols = samples if samples is not None else list(L.columns)
    genes = [g for g in genes if g in L.index]
    if len(genes) < 3:
        return None, len(genes)
    sub = L.loc[genes, cols]
    sd = sub.std(axis=1).replace(0, np.nan)
    z = sub.sub(sub.mean(axis=1), axis=0).div(sd, axis=0)
    return z.mean(axis=0), len(genes)


# --------------------------------------------------------------------------
# Small helpers
# --------------------------------------------------------------------------
def detection_table(counts, groups, min_count=1):
    """How many samples of each group detect each gene."""
    det = counts >= min_count
    return pd.DataFrame({g: det[cols].sum(axis=1) for g, cols in groups.items()})


def fmt_p(p):
    if pd.isna(p):
        return "NA"
    return "<1e-300" if p < 1e-300 else f"{p:.2e}"
