"""Supplementary Code S1: pseudoreplication at the scale of disc atlases.

Simulates one gene in two groups of K donors with m myeloid cells per donor and
compares a cell-level Wilcoxon test with a donor-level (pseudobulk) Welch t-test.

Model (per donor):
  log mean      = log(base) + donor effect ~ Normal(0, sd_donor) [+ lfc in group 1]
  size factor s ~ LogNormal(0, 0.3) per cell
  counts y      ~ Negative binomial with dispersion theta and mean exp(log mean) * s
Cell-level value: log1p(y / s); Wilcoxon (Mann-Whitney U) test on all cells.
Donor-level value: log((sum y + 0.5) / sum s); Welch t-test on donors.

Settings: K = 3, 5, 8; m = 30, 100, 300; base = 1, theta = 2, sd_donor = 0.5.
False-positive rate: lfc = 0, 1,000 runs per setting.
Power: lfc = 0.7 (natural log, about 2.0-fold), 500 runs per setting.
Fixed seed 20261228. Tested with Python 3, NumPy 2.5 and SciPy 1.18;
runs in well under a minute on a laptop.

Output: Supplementary_Data_S1_simulation_results.csv in the working directory
(the file supplied with the article was produced by this script).
"""
import csv

import numpy as np
from scipy import stats

rng = np.random.default_rng(20261228)


def sim(K, m, lfc, reps, sd_donor=0.5, theta=2.0, base=1.0):
    """Return (cell-level rejection rate, donor-level rejection rate) at p < 0.05."""
    cell_p, donor_p = [], []
    for _ in range(reps):
        X, g = [], []
        pb = {0: [], 1: []}
        for grp in (0, 1):
            for k in range(K):
                mu = np.log(base) + rng.normal(0, sd_donor) + (lfc if grp == 1 else 0.0)
                s = rng.lognormal(0, 0.3, m)
                mean = np.exp(mu) * s
                p = theta / (theta + mean)
                y = rng.negative_binomial(theta, p)
                X.append(np.log1p(y / s))
                g += [grp] * m
                pb[grp].append(np.log((y.sum() + 0.5) / s.sum()))
        X = np.concatenate(X)
        g = np.array(g)
        cell_p.append(stats.mannwhitneyu(X[g == 0], X[g == 1]).pvalue)
        donor_p.append(stats.ttest_ind(pb[0], pb[1], equal_var=False).pvalue)
    return float(np.mean(np.array(cell_p) < .05)), float(np.mean(np.array(donor_p) < .05))


out = []
for K in (3, 5, 8):
    for m in (30, 100, 300):
        fc, fd = sim(K, m, 0.0, 1000)
        pc, pd = sim(K, m, 0.7, 500)
        out.append(dict(K=K, m=m, fpr_cell=fc, fpr_donor=fd, pow_cell=pc, pow_donor=pd))
        print(out[-1], flush=True)

with open('Supplementary_Data_S1_simulation_results.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['K', 'm', 'fpr_cell', 'fpr_donor', 'pow_cell', 'pow_donor'])
    w.writeheader()
    w.writerows(out)
