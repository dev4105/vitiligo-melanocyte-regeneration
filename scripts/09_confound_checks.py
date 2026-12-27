"""
09_confound_checks.py  -  can something duller than biology explain steps 5 and 8?

Step 8 says a lesion has less immune signal than the same patient's uninvolved
skin. Step 5 says the melanocyte-free part of the lesional signature is lower
again in lesions that failed to repigment. This script tries to explain each away.

Part A, lesional cohort (GSE311770, 24 patients with both tissues)
  The per-patient immune change is regressed on the per-patient change of
    melanocyte panel     is the immune drop just the melanocyte drop?
    haemoglobin panel    is it differing blood content of the biopsies?
    bulge panel          is it differing hair-follicle content?
  The intercept is the immune change expected in a patient whose other panel did
  not change at all. If it stays clearly below zero, that confound does not
  explain the immune drop.

Part B, response cohort (GSE256271, 4 patients)
  detection-matched null   Non-responding samples detect fewer genes overall, so
                           sparsely detected genes look "lower" in them for a
                           technical reason. Random lists are therefore drawn with
                           the signature's own make-up of detection frequency and
                           expression level. This is the fair version of step 5's
                           random-set test.
  always-detected genes    only genes seen in all 8 samples
  no all-or-nothing genes  drop genes seen in 4/4 of one group and 0/4 of the other
  per patient              each patient's change next to what detection-matched
                           random lists do in that same patient. A signature that
                           only follows its library has no excess of its own.
  leave one patient out    does one patient carry it?
  library completeness     fraction of genes detected, per sample

Inputs
------
  --panel-scores     panel_scores_per_sample.csv   (script 08)
  --signature-genes  signature_genes.csv           (script 05)
  --target           GSE256271 table

Outputs (written to --out)
--------------------------
  lesional_cohort_regressions.csv   part A
  lesional_cohort_changes.csv       per-patient panel changes behind it
  response_cohort_checks.csv        part B
  response_cohort_per_patient.csv   part B, patient by patient
  response_cohort_detection.csv     library completeness per sample
  detection_matched_null_hist.csv   binned null draws, for the plot
  plotted by plots/plot_09_confound_checks.py

Usage
-----
  python 09_confound_checks.py \
      --panel-scores ../results/08_marker_panels/panel_scores_per_sample.csv \
      --signature-genes ../results/05_signature_transfer/signature_genes.csv \
      --target ../data/GSE256271_normalized_expression.csv.gz \
      --out ../results/09_confound_checks
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st

import common as C


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel-scores", required=True)
    ap.add_argument("--signature-genes", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--out", default="results/09_confound_checks")
    ap.add_argument("--n-random", type=int, default=20000)
    return ap.parse_args()


# --------------------------------------------------------------------------
# Part A
# --------------------------------------------------------------------------
def regress(y, x):
    """y = a + b x by least squares, with a test of the intercept."""
    r = st.linregress(x, y)
    n = len(x)
    t = r.intercept / r.intercept_stderr
    return {"slope": r.slope, "r": r.rvalue, "R2": r.rvalue ** 2, "p_slope": r.pvalue,
            "immune_change_at_zero": r.intercept,
            "p_immune_change_at_zero": 2 * st.t.sf(abs(t), n - 2)}


def part_a(path, out):
    sc = pd.read_csv(path, index_col=0)
    w = {t: sc[sc.tissue == t].set_index("patient").drop(columns="tissue")
         for t in ("lesional", "non_lesional")}
    both = sorted(set(w["lesional"].index) & set(w["non_lesional"].index))
    d = w["lesional"].loc[both] - w["non_lesional"].loc[both]
    d.to_csv(out / "lesional_cohort_changes.csv")
    imm = d["immune / IFN"]
    t = st.ttest_1samp(imm, 0)
    print(f"   {len(both)} patients; immune change {imm.mean():+.3f}, "
          f"{int((imm < 0).sum())} down / {int((imm > 0).sum())} up, p = {t.pvalue:.2g}")
    rows = [{"confound": name, "n_patients": len(both), "mean_immune_change": imm.mean(),
             **regress(imm.values, d[panel].values)}
            for name, panel in (("melanocyte loss", "melanocyte"),
                                ("blood content", "haemoglobin"),
                                ("follicle content", "bulge stem cell"))]
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "lesional_cohort_regressions.csv", index=False)
    print(tab.to_string(index=False, float_format="{:.3g}".format))


# --------------------------------------------------------------------------
# Part B
# --------------------------------------------------------------------------
def part_b(target, sig_path, out, n_random):
    df, _ = C.read_gse_table(target)
    df = df[~df.index.str.contains("__dup")]
    samples = [c for c in df.columns if c.startswith("Patient_")]
    R = sorted(c for c in samples if c.endswith("_Responding"))
    NR = sorted(c for c in samples if c.endswith("NonResponding"))
    values = df[samples].astype(float)
    counts, _ = C.recover_raw_counts(values)

    # Completeness over the genes seen in at least one sample.
    seen = counts[(counts > 0).any(axis=1)]
    det = (seen > 0).mean()
    comp = pd.DataFrame({"patient": [f"P{i+1}" for i in range(len(R))],
                         "detected_R": det[R].values, "detected_NR": det[NR].values})
    comp["NR_minus_R"] = comp["detected_NR"] - comp["detected_R"]
    comp.to_csv(out / "response_cohort_detection.csv", index=False)
    print("\n   fraction of genes detected per sample:")
    print(comp.to_string(index=False, float_format="{:.3f}".format))
    print(f"   mean {comp['NR_minus_R'].mean():+.3f}, "
          f"sign-flip p = {C.signflip_p(comp['NR_minus_R']):.3f}")

    L = np.log2(values + 1)
    n_det = (counts > 0).sum(axis=1)
    L, n_det = L[n_det >= 2], n_det[n_det >= 2]
    D = pd.DataFrame({f"P{i+1}": L[nr] - L[r] for i, (r, nr) in enumerate(zip(R, NR))})
    DZ = C.zscore_differences(L, D)
    n_det = n_det[DZ.index]

    g = pd.read_csv(sig_path)
    g = g[(g.signature == "down in lesional") & ~g.melanocyte_gene]
    genes = [x for x in g.gene if x in DZ.index]
    aon = ((g.detected_in_R == 4) & (g.detected_in_NR == 0)) | \
          ((g.detected_in_R == 0) & (g.detected_in_NR == 4))
    aon = set(g.gene[aon])

    # Bins: number of samples detecting the gene x expression quintile within it.
    level = L.loc[DZ.index].mean(axis=1)
    quint = level.groupby(n_det).transform(
        lambda s: pd.qcut(s.rank(method="first"), 5, labels=False))
    strata = n_det.astype(str) + "_" + quint.astype(int).astype(str)

    rows, hist = [], []

    def add(label, gl, pool, strat=None, cols=None, keep_hist=False):
        M = DZ.loc[pool] if cols is None else DZ.loc[pool, cols]
        d = M.loc[gl].mean()
        obs, p, n, null = C.random_set_null(M, gl, n_random, 0, strat)
        rows.append({"check": label, "n_genes": n, "diff_NR_minus_R": obs,
                     "n_patients_NR_lower": int((d < 0).sum()), "n_patients": M.shape[1],
                     "signflip_p": C.signflip_p(d.values),
                     "random_set_mean": null.mean(),
                     "excess_over_random": obs - null.mean(),
                     # one-sided: how often is a random list at least this low?
                     "random_set_p_lower": (1 + int((null <= obs).sum())) / (1 + n_random),
                     "random_set_p": p})
        if keep_hist:
            h = C.histogram_table(null, obs)
            h.insert(0, "check", label)
            hist.append(h)

    every = DZ.index
    add("random lists, any gene (step 5)", genes, every, keep_hist=True)
    add("random lists, detection-matched", genes, every, strata, keep_hist=True)
    always = n_det.index[n_det == 8]
    add("genes detected in all 8 samples", [x for x in genes if x in set(always)], always)
    add("without all-or-nothing genes", [x for x in genes if x not in aon], every, strata)
    for c in DZ.columns:
        add(f"without patient {c}", genes, every, strata,
            cols=[x for x in DZ.columns if x != c])
    per = []
    for c in DZ.columns:
        obs, _, _, null = C.random_set_null(DZ[[c]], genes, n_random, 0, strata)
        per.append({"patient": c, "signature": obs, "matched_random_mean": null.mean(),
                    "matched_random_2.5pct": np.percentile(null, 2.5),
                    "matched_random_97.5pct": np.percentile(null, 97.5),
                    "excess": obs - null.mean()})
    per = pd.DataFrame(per)
    per["share_of_excess"] = per["excess"] / per["excess"].sum()
    per.to_csv(out / "response_cohort_per_patient.csv", index=False)
    print("\n   patient by patient, against detection-matched random lists:")
    print(per.to_string(index=False, float_format="{:+.3f}".format))

    tab = pd.DataFrame(rows)
    tab.to_csv(out / "response_cohort_checks.csv", index=False)
    pd.concat(hist).to_csv(out / "detection_matched_null_hist.csv", index=False)
    print(f"\n   melanocyte-free signature, {len(genes)} genes, z-score scale "
          f"({len(always):,} of {len(every):,} genes are detected in all 8 samples; "
          f"{len(aon)} signature genes are all-or-nothing: {', '.join(sorted(aon)) or 'none'})")
    print(tab.to_string(index=False, float_format="{:.4g}".format))


def main():
    a = parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    print("=== A. Lesional cohort: what else changes with the immune panel? ===")
    part_a(a.panel_scores, out)
    print("\n=== B. Response cohort: is the lower signature technical? ===")
    part_b(a.target, a.signature_genes, out, a.n_random)
    print(f"\nWritten to {out.resolve()}")


if __name__ == "__main__":
    main()
