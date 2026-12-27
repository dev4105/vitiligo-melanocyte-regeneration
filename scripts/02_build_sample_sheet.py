"""
02_build_sample_sheet.py  -  build and verify the GSE311770 sample sheet.

Every later step reads this sheet, and a mislabelled sample would not raise an
error anywhere downstream, so the labels are checked here.

What it recovers from the count-matrix column names
---------------------------------------------------
Columns look like `13_VP_008_01_perilesioneel_huid_E2`:

  13          run index, 1..53, repeated once per plate
  VP_008_01   subject
  perilesioneel  region, in Dutch
  E2          96-well position

Three things have to be right:

1. REGION. "perilesioneel" CONTAINS "lesioneel" as a substring, so the longer
   word must be matched first or every perilesional sample is relabelled
   lesional. Dutch "gezond" (healthy) on a VP subject means that patient's own
   non-lesional skin, not a healthy control. Controls are spelled both
   "Control" and "Controle", and one of them also carries the word "gezond".

2. SUBJECT. `VP_008_01` and `VP_008_01_X` are listed as SEPARATE samples in
   GEO, with distinct titles ("VP-008_01, perilesional skin biopsy" versus
   "2-VP-008-01-X, perilesional skin biopsy"). Treating them as one subject
   gives 27 vitiligo patients; keeping them apart gives 28, which is the number
   the paper reports. The earlier parser merged them and then dropped the
   duplicated rows, which quietly removed real samples from the paired
   contrasts.

3. PLATE. The run index and well position together encode two 96-well plates
   filled in opposite directions: plate 1 from column 12 downward, plate 2 from
   column 1 upward. For run index i the expected row is chr(65 + (i-1) %% 8) and
   the expected column is 12 - (i-1)//8 on plate 1 and 1 + (i-1)//8 on plate 2.
   Every one of the 105 samples fits that scheme, which is strong evidence the
   scheme is real rather than a coincidence. Plate is not in the GEO metadata
   and the paper does not model it.

The script asserts the group sizes against the published design (24 lesional,
27 perilesional, 27 non-lesional, 27 control, 28 patients) and fails loudly if
they do not match, so this class of bug cannot pass silently again.

Usage
  python 02_build_sample_sheet.py \\
      --counts ../data/GSE311770_rsem_gene_counts.tsv.gz \\
      --geo-meta ../data/GSE311770_geo_sample_metadata.csv \\
      --out ../data/GSE311770_sample_sheet.csv
"""

from __future__ import annotations

import argparse
import gzip
import re

import numpy as np
import pandas as pd

# ORDER MATTERS: the longer word first.
REGION_WORDS = [("perilesioneel", "perilesional"),
                ("perilesional", "perilesional"),
                ("lesioneel", "lesional"),
                ("lesional", "lesional"),
                ("gezond", "non_lesional")]

EXPECTED = {"lesional": 24, "perilesional": 27, "non_lesional": 27,
            "healthy_control": 27}
EXPECTED_PATIENTS = 28


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--geo-meta", default=None,
                    help="optional GEO sample table, for cross-checking titles")
    ap.add_argument("--out", default="GSE311770_sample_sheet.csv")
    ap.add_argument("--no-assert", action="store_true",
                    help="warn instead of failing when the design does not match")
    return ap.parse_args()


def read_columns(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        return fh.readline().rstrip("\n").split("\t")[1:]


def parse_column(c):
    low = c.lower()
    m_idx = re.match(r"^(\d+)_", c)
    m_well = re.search(r"_([A-H])(\d{1,2})_*$", c)
    out = {"sample": c,
           "run_index": int(m_idx.group(1)) if m_idx else None,
           "well_row": m_well.group(1) if m_well else None,
           "well_col": int(m_well.group(2)) if m_well else None}
    if re.search(r"contro", low):                      # Control and Controle
        n = re.search(r"contro(?:l|le)_(\d+)", low)
        out["patient"] = "C" + n.group(1) if n else None
        out["tissue"] = "healthy_control"
    else:
        mp = re.search(r"vp_(\d+(?:_\d+)?)(_x)?_", low)
        out["patient"] = ("VP" + mp.group(1).replace("_", "-")
                          + ("X" if mp.group(2) else "")) if mp else None
        out["tissue"] = next((v for k, v in REGION_WORDS if k in low), None)
    return out


def assign_plate(ss):
    blk = (ss["run_index"] - 1) // 8
    exp_row = [chr(65 + ((i - 1) % 8)) for i in ss["run_index"]]
    ok_row = [a == b for a, b in zip(ss["well_row"], exp_row)]
    plate = np.where(ss["well_col"] == 12 - blk, "plate_1",
                     np.where(ss["well_col"] == 1 + blk, "plate_2", "unresolved"))
    return plate, np.array(ok_row)


def main():
    a = parse_args()
    cols = read_columns(a.counts)
    ss = pd.DataFrame([parse_column(c) for c in cols])
    ss["plate"], ok_row = assign_plate(ss)

    print(f"{len(ss)} columns parsed")
    bad = ss[ss["patient"].isna() | ss["tissue"].isna()]
    if len(bad):
        raise SystemExit("unparsed columns:\n" + bad["sample"].to_string())
    print(f"   well row consistent with run index: {ok_row.sum()}/{len(ss)}")
    print(f"   plate: {ss['plate'].value_counts().to_dict()}")
    if (ss["plate"] == "unresolved").any():
        print("   WARNING: some plates unresolved; the two-plate scheme may be wrong")

    print("\n   group sizes:", ss["tissue"].value_counts().to_dict())
    n_pat = ss[ss.tissue != "healthy_control"]["patient"].nunique()
    print(f"   vitiligo patients: {n_pat}  (paper reports {EXPECTED_PATIENTS})")

    problems = [f"{k}: got {int((ss['tissue'] == k).sum())}, expected {v}"
                for k, v in EXPECTED.items() if int((ss["tissue"] == k).sum()) != v]
    if n_pat != EXPECTED_PATIENTS:
        problems.append(f"patients: got {n_pat}, expected {EXPECTED_PATIENTS}")
    if problems:
        msg = "design does not match the publication:\n   " + "\n   ".join(problems)
        if a.no_assert:
            print("WARNING: " + msg)
        else:
            raise SystemExit("STOP: " + msg)
    else:
        print("   design matches the publication exactly")

    print("\n   tissue x plate (a confound for the unpaired contrasts):")
    print(pd.crosstab(ss["tissue"], ss["plate"]).to_string())

    per = (ss[ss.tissue != "healthy_control"].groupby("patient")["tissue"]
           .agg(n="count", tissues=lambda x: ",".join(sorted(x))))
    print(f"\n   patients contributing all three regions: {(per['n'] == 3).sum()}")
    print("   patients with fewer:")
    print(per[per["n"] < 3].to_string())

    if a.geo_meta:
        gm = pd.read_csv(a.geo_meta)
        print(f"\n   GEO lists {len(gm)} samples; count matrix has {len(ss)}")
        if len(gm) != len(ss):
            print("   WARNING: counts differ between GEO and the matrix")
        for key in ("008",):
            sub = gm[gm["title"].str.contains(key, na=False)]
            print(f"   GEO titles containing '{key}' ({len(sub)}):")
            for t in sub["title"]:
                print(f"      {t}")

    ss.to_csv(a.out, index=False)
    print(f"\nwritten to {a.out}")


if __name__ == "__main__":
    main()
