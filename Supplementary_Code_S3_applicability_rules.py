"""Supplementary Code S3: decision rules of the method-applicability audit (Table 3).

Reads Supplementary Data S3 (one row per public dataset; every value is taken
from a repository record or publication, with its evidence in the row; no
expression data are read) and applies the rules below. Prints, for each
analysis, the datasets that meet its rule.

Inputs recorded by hand from the sources (see the evidence columns):
  open_per_sample_counts  yes / no / unclear: a count matrix for each sample
                          can be downloaded without application
  myeloid_labelled        yes / no: the publication labels a macrophage,
                          monocyte or myeloid cluster. This shows that myeloid
                          cells were captured and can be located; it does not
                          validate the authors' subclusters as states, which
                          is what the marker test itself examines.
  min_donors_per_group    fewest independent donors in any compared group
  same_source             yes / no: compared groups come from the same
                          clinical source (procedure or post-mortem setting)
  group1_ages, group2_ages  age range "lo-hi" of each compared group, or NR
  modic_pos_donors, modic_neg_donors  donors with and without Modic changes

Rules (each rule states all of its conditions)
  A1  Marker-specificity and state test (roadmap step 1, Section 3.3):
      open per-sample counts AND myeloid cells labelled.
  A2  Donor-level comparison between groups (Section 5.2):
      open per-sample counts AND >= 3 donors in each compared group.
  A2i A2 AND myeloid cells labelled (immune comparison possible).
  A2p A2 AND >= 8 donors per group: a benchmark, the largest size in Figure 3
      (power 64-73% for a two-fold shift), not a guarantee of adequate power.
  A3  First check of comparability with tissue source and age (overlapping
      ranges do not remove age confounding):
      A2i AND same clinical source AND the two age ranges overlap
      (computed here; a range not reported fails the rule).
  A4  Degeneration grade recorded per sample.
  A5  Modic contrast: open per-sample counts AND >= 3 donors with and
      >= 3 without Modic changes.
  A5p Pain contrast: pain status recorded per donor AND A2.
  A6  >= 2 compartments profiled from the same donor.
  A6m A6 AND the compartments include vertebral marrow or blood (roadmap step 2).
  A7  Quantitative imaging (e.g. STIR oedema) or clinical outcome per donor
      (roadmap step 3).
"""
import csv
import sys


def num(x):
    try:
        return int(x)
    except ValueError:
        return None


def age_range(x):
    try:
        lo, hi = (int(v) for v in x.split("-"))
        return lo, hi
    except ValueError:
        return None


def overlap(a, b):
    ra, rb = age_range(a), age_range(b)
    if ra is None or rb is None:
        return False
    return ra[0] <= rb[1] and rb[0] <= ra[1]


def rules(r):
    open_ = r["open_per_sample_counts"] == "yes"
    mye = r["myeloid_labelled"] == "yes"
    k = num(r["min_donors_per_group"])
    a2 = open_ and k is not None and k >= 3
    a2i = a2 and mye
    pos, neg = num(r["modic_pos_donors"]), num(r["modic_neg_donors"])
    a6 = r["same_donor_compartments"] not in ("no", "NR")
    return {
        "A1": open_ and mye,
        "A2": a2,
        "A2i": a2i,
        "A2p": a2 and k >= 8,
        "A3": a2i and r["same_source"] == "yes" and overlap(r["group1_ages"], r["group2_ages"]),
        "A4": r["grade_per_sample"] == "yes",
        "A5": open_ and pos is not None and neg is not None and pos >= 3 and neg >= 3,
        "A5p": r["pain_per_donor"] == "yes" and a2,
        "A6": a6,
        "A6m": a6 and r["marrow_or_blood"] == "yes",
        "A7": r["quant_imaging_or_outcome"] == "yes",
    }


path = sys.argv[1] if len(sys.argv) > 1 else "Supplementary_Data_S3_applicability_audit.csv"
rows = list(csv.DictReader(open(path, encoding="utf-8")))
results = [(r["dataset"], rules(r)) for r in rows]
qc = [r for r in rows if r["cell_count_basis"] == "after QC"]
print(f"{len(rows)} datasets; cells reported {sum(num(r['cells_reported']) for r in rows):,} "
      f"(after QC in {len(qc)} datasets; sequenced or captured in {len(rows) - len(qc)})")
for n in ["A1", "A2", "A2i", "A2p", "A3", "A4", "A5", "A5p", "A6", "A6m", "A7"]:
    hits = [d for d, res in results if res[n]]
    print(f"{n:4s} {len(hits):2d}  {', '.join(hits)}")
