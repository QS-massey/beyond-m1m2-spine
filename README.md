# Beyond M1/M2 in the spine: supplementary code and data

Code and data for the Review:

Shi Q, Li L, Zhai S, Xu X, Zhang F, Wang T, Hu C, Xu J, Xu A, Song Y.
*Beyond M1/M2: computational systems immunology across the disc–endplate–marrow axis in lumbar degenerative disease.*
Submitted to *Frontiers in Immunology* (Systems Immunology), 2026.

No patient data are included. Figure 3 is based on simulated data, and Table 3 is based on repository records and publications only.

## Files

| File | What it is |
|---|---|
| `Supplementary_Code_S1_pseudoreplication_simulation.py` | Simulation behind Figure 3 (type I error and power of cell-level versus donor-level tests). Writes `Supplementary_Data_S1_simulation_results.csv`. |
| `Supplementary_Code_S2_sensitivity.py` | Sensitivity analysis of the Figure 3 simulation. Writes `Supplementary_Data_S2_sensitivity_results.csv`. |
| `Supplementary_Code_S3_applicability_rules.py` | Applies the decision rules of Section 4.3 to `Supplementary_Data_S3_applicability_audit.csv` and lists the datasets that meet each rule. |
| `Supplementary_Data_S1_simulation_results.csv` | Type I error rates and power for each simulated setting. |
| `Supplementary_Data_S2_sensitivity_results.csv` | Type I error rates for each sensitivity setting. |
| `Supplementary_Data_S3_applicability_audit.csv` | Method-applicability audit of 14 public disc and endplate scRNA-seq datasets (Table 3), with evidence and access dates. |

## How to run

Requires Python 3 with NumPy and SciPy (tested with NumPy 2.5 and SciPy 1.18).

```
pip install -r requirements.txt
python Supplementary_Code_S1_pseudoreplication_simulation.py
python Supplementary_Code_S2_sensitivity.py
python Supplementary_Code_S3_applicability_rules.py
```

Codes S1 and S2 use fixed random seeds and each runs in under a minute on a laptop; rerunning them reproduces the supplied CSV files exactly. Code S3 reads no expression data.
