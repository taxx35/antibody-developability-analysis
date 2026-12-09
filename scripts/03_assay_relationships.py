"""Relationships between developability assays in the Jain clinical-stage panel (2017, n = 137; 2023 assays on 131 shared antibodies).

Questions: which assays measure the same thing, how many independent axes there are, how much one assay is predictable from the
others, whether 'worst-decile' flags agree across assays and across flag thresholds.  Assay values are oriented so that larger =
less favourable using the direction stated in FLAb's README (DNP in 2023 has none and is excluded from flag analyses).
Writes results/assay_relationships.json and CSV tables.  Nothing here uses sequence or clinical status.
"""
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dev_common as C

B = 1000
rng = np.random.default_rng(1)
os.makedirs(C.RES, exist_ok=True)
w17, w23 = C.load_wide("2017"), C.load_wide("2023")
a17 = [k for k in C.ASSAYS if k.startswith("2017")]
a23 = [k for k in C.ASSAYS if k.startswith("2023")]
bad17 = pd.DataFrame({k: C.badness(w17[k], k) for k in a17})
n = len(bad17)
out = {"n_2017": n, "assays_2017": a17}


def rank_corr(M):
    return np.corrcoef(stats.rankdata(M, axis=0), rowvar=False)


# 1. Spearman matrix with bootstrap intervals (resampling antibodies)
R = rank_corr(bad17.values)
boots = np.array([rank_corr(bad17.values[rng.integers(0, n, n)]) for _ in range(B)])
lo, hi = np.quantile(boots, 0.025, axis=0), np.quantile(boots, 0.975, axis=0)
rows = []
for i, j in itertools.combinations(range(len(a17)), 2):
    rows.append(dict(a=a17[i], b=a17[j], rho=R[i, j], lo=lo[i, j], hi=hi[i, j]))
pairs = pd.DataFrame(rows).sort_values("rho", ascending=False)
pairs.to_csv(os.path.join(C.RES, "assay_pairs_2017.csv"), index=False)
pd.DataFrame(R, index=a17, columns=a17).to_csv(os.path.join(C.RES, "assay_corr_2017.csv"))
out["corr_pairs_top"] = pairs.head(10).round(3).to_dict("records")
out["corr_pairs_bottom"] = pairs.tail(5).round(3).to_dict("records")
out["median_abs_rho"] = float(np.median(np.abs(pairs.rho)))
out["n_pairs_ci_excludes_zero"] = int(((pairs.lo > 0) | (pairs.hi < 0)).sum())
out["n_pairs"] = len(pairs)

# 2. clustering on 1-|rho| (average linkage), stability under resampling at a fixed cut
def clusters(Rm, cut=0.5):
    d = 1 - np.abs(Rm)
    np.fill_diagonal(d, 0)
    z = linkage(squareform(d, checks=False), "average")
    return fcluster(z, t=cut, criterion="distance"), z


lab, z = clusters(R)
out["clusters_cut_1_minus_abs_rho_0.5"] = {int(c): [a17[i] for i in np.where(lab == c)[0]] for c in np.unique(lab)}
co = np.zeros((len(a17), len(a17)))
for b in boots:
    l, _ = clusters(b)
    co += (l[:, None] == l[None, :])
co /= B
out["cocluster_prob_ge_0.9"] = [[a17[i], a17[j], round(float(co[i, j]), 3)] for i, j in itertools.combinations(range(len(a17)), 2) if co[i, j] >= 0.9]

# 3. principal components of the rank-normalised oriented matrix; effective dimensionality (participation ratio)
Z = stats.rankdata(bad17.values, axis=0)
Z = (Z - Z.mean(0)) / Z.std(0)
ev = np.linalg.eigvalsh(np.cov(Z, rowvar=False))[::-1]
pr = lambda e: float(e.sum() ** 2 / (e ** 2).sum())
pr_b = []
pc1_b = []
for _ in range(B):
    Zb = Z[rng.integers(0, n, n)]
    e = np.linalg.eigvalsh(np.cov(Zb, rowvar=False))[::-1]
    pr_b.append(pr(e))
    pc1_b.append(e[0] / e.sum())
out["pca"] = dict(variance_share=(ev / ev.sum()).round(3).tolist()[:5], pc1_ci=np.quantile(pc1_b, [.025, .975]).round(3).tolist(),
                  participation_ratio=round(pr(ev), 2), participation_ratio_ci=np.quantile(pr_b, [.025, .975]).round(2).tolist())
w, v = np.linalg.eigh(np.cov(Z, rowvar=False))
out["pca"]["pc1_loadings"] = dict(zip(a17, np.round(v[:, -1] * np.sign(v[:, -1].sum()), 3)))
out["pca"]["pc2_loadings"] = dict(zip(a17, np.round(v[:, -2], 3)))

# 4. how much of each assay is predictable from the other eleven (repeated 5-fold CV R2 of ranks, OLS)
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import KFold
pred_r2 = {}
for k in a17:
    others = [x for x in a17 if x != k]
    X = stats.rankdata(bad17[others].values, axis=0)
    y = stats.rankdata(bad17[k].values)
    r2 = []
    for rep in range(10):
        pred = np.zeros(n)
        for tr, te in KFold(5, shuffle=True, random_state=rep).split(X):
            Xm, Xs = X[tr].mean(0), X[tr].std(0)
            m = LinearRegression().fit((X[tr] - Xm) / Xs, y[tr])
            pred[te] = m.predict((X[te] - Xm) / Xs)
        r2.append(1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum())
    pred_r2[k] = round(float(np.mean(r2)), 3)
out["cv_r2_rank_from_other_2017_assays"] = pred_r2

# 5. 2023 assays against 2017 assays on the shared antibodies
shared = w17.index.intersection(w23.index)
out["n_shared_2017_2023"] = len(shared)
rows = []
for k in a23:
    s23 = C.badness(w23.loc[shared, k], k) if C.ASSAYS[k][3] else w23.loc[shared, k]
    for j in a17:
        rows.append(dict(a2023=k, a2017=j, n=int(s23.notna().sum()), rho=C.spearman(s23, bad17.loc[shared, j])))
cross = pd.DataFrame(rows)
cross.to_csv(os.path.join(C.RES, "assay_cross_2023_vs_2017.csv"), index=False)
best = cross.loc[cross.groupby("a2023").rho.apply(lambda s: s.abs().idxmax())]
out["best_2017_partner_for_each_2023_assay"] = best.round(3).to_dict("records")
b23 = pd.DataFrame({k: (C.badness(w23.loc[shared, k], k) if C.ASSAYS[k][3] else w23.loc[shared, k]) for k in a23})
c23 = b23.corr(method="spearman")
iu = np.triu_indices(len(a23), 1)
out["within_2023_median_rho"] = round(float(np.nanmedian(c23.values[iu])), 3)
out["within_2023_min_rho"] = round(float(np.nanmin(c23.values[iu])), 3)

# 6. flag agreement: worst fraction q per assay; observed overlap against independent flags (permutation null)
def flags(M, q):
    thr = np.quantile(M, 1 - q, axis=0, method="higher")
    return M >= thr


fl_out = {}
for q in (0.10, 0.20, 0.30):
    F = flags(bad17.values, q)
    jac = []
    for i, j in itertools.combinations(range(len(a17)), 2):
        u = (F[:, i] | F[:, j]).sum()
        jac.append((F[:, i] & F[:, j]).sum() / u)
    cnt = F.sum(1)
    null_ge2, null_any, null_jac = [], [], []
    for _ in range(2000):
        Fp = np.column_stack([rng.permutation(F[:, k]) for k in range(F.shape[1])])
        c = Fp.sum(1)
        null_ge2.append((c >= 2).sum())
        null_any.append((c >= 1).sum())
        null_jac.append(np.mean([(Fp[:, i] & Fp[:, j]).sum() / (Fp[:, i] | Fp[:, j]).sum() for i, j in itertools.combinations(range(len(a17)), 2)]))
    fl_out[str(q)] = dict(flags_per_assay=F.sum(0).tolist(), mean_pairwise_jaccard=round(float(np.mean(jac)), 3),
                          null_mean_pairwise_jaccard=round(float(np.mean(null_jac)), 3),
                          n_flagged_by_any=int((cnt >= 1).sum()), n_flagged_by_ge2=int((cnt >= 2).sum()), n_flagged_by_ge4=int((cnt >= 4).sum()),
                          null_ge2_mean=round(float(np.mean(null_ge2)), 1), null_any_mean=round(float(np.mean(null_any)), 1),
                          max_flags_one_antibody=int(cnt.max()))
out["flag_agreement"] = fl_out
# single assay flag (worst 10%) vs the other eleven: AUC for being flagged by >= 3 of the others
F = flags(bad17.values, 0.10)
auc = {}
for i, k in enumerate(a17):
    oth = np.delete(F, i, axis=1).sum(1)
    pos = oth >= 3
    auc[k] = None if pos.sum() < 3 else round(float(stats.mannwhitneyu(bad17[k][pos], bad17[k][~pos]).statistic / (pos.sum() * (~pos).sum())), 3)
out["auc_assay_value_for_flagged_by_ge3_other_assays_worst10pct"] = auc
out["n_positive_for_that_auc"] = int((np.delete(F, 0, axis=1).sum(1) >= 3).sum())
json.dump(out, open(os.path.join(C.RES, "assay_relationships.json"), "w"), indent=1, default=float)
print(json.dumps({k: out[k] for k in ("n_2017", "median_abs_rho", "n_pairs_ci_excludes_zero", "n_pairs", "pca", "cv_r2_rank_from_other_2017_assays", "n_shared_2017_2023", "within_2023_median_rho", "flag_agreement")}, indent=1, default=float))
print("clusters:", json.dumps(out["clusters_cut_1_minus_abs_rho_0.5"]))
print("top pairs:", pairs.head(8).round(2).to_dict("records"))
print("bottom pairs:", pairs.tail(4).round(2).to_dict("records"))
print("co-clustering>=0.9:", out["cocluster_prob_ge_0.9"])
print("2023 best partners:", [(r["a2023"], r["a2017"], round(r["rho"], 2)) for r in out["best_2017_partner_for_each_2023_assay"]])
print("AUC flagged by >=3 others:", auc, "| positives:", out["n_positive_for_that_auc"])
