"""Supplementary Code S2: sensitivity of the Figure 3 simulation.

Same model and tests as Supplementary Code S1 (negative binomial counts with
variance mu + mu^2/theta, donor random effect on the log mean, per-cell
log-normal size factors; cell-level Wilcoxon vs donor-level pseudobulk Welch
t-test), under no true difference (lfc = 0), 1,000 runs per setting.

Varied one at a time from the main setting (sd_donor = 0.5, theta = 2,
100 cells per donor), for K = 3 and 8 donors per group:
  between-donor SD: 0, 0.25, 1.0
  theta (NB size): 0.5, 10
  unequal cells per donor: m ~ round(LogNormal(log 30, 1)), at least 3
    (median 30 cells; roughly 5-150 for most donors)
Fixed seed 20261229.
Output: Supplementary_Data_S2_sensitivity_results.csv in the working directory.
"""
import csv

import numpy as np
from scipy import stats

rng = np.random.default_rng(20261229)


def sim(K, reps, sd_donor=0.5, theta=2.0, m=100, unequal=False, base=1.0):
    cell_p, donor_p = [], []
    for _ in range(reps):
        X, g = [], []
        pb = {0: [], 1: []}
        for grp in (0, 1):
            for k in range(K):
                mk = max(3, int(round(rng.lognormal(np.log(30), 1.0)))) if unequal else m
                mu = np.log(base) + rng.normal(0, sd_donor)
                s = rng.lognormal(0, 0.3, mk)
                mean = np.exp(mu) * s
                y = rng.negative_binomial(theta, theta / (theta + mean))
                X.append(np.log1p(y / s))
                g += [grp] * mk
                pb[grp].append(np.log((y.sum() + 0.5) / s.sum()))
        X = np.concatenate(X)
        g = np.array(g)
        cell_p.append(stats.mannwhitneyu(X[g == 0], X[g == 1]).pvalue)
        donor_p.append(stats.ttest_ind(pb[0], pb[1], equal_var=False).pvalue)
    return float(np.mean(np.array(cell_p) < .05)), float(np.mean(np.array(donor_p) < .05))


settings = (
    [dict(label=f'sd_donor={v}', sd_donor=v) for v in (0.0, 0.25, 1.0)]
    + [dict(label=f'theta={v}', theta=v) for v in (0.5, 10.0)]
    + [dict(label='unequal cells (median 30)', unequal=True)]
)
out = []
for st in settings:
    kw = {k: v for k, v in st.items() if k != 'label'}
    for K in (3, 8):
        fc, fd = sim(K, 1000, **kw)
        out.append(dict(setting=st['label'], K=K, fpr_cell=fc, fpr_donor=fd))
        print(out[-1], flush=True)

with open('Supplementary_Data_S2_sensitivity_results.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['setting', 'K', 'fpr_cell', 'fpr_donor'])
    w.writeheader()
    w.writerows(out)
