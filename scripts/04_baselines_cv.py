"""Interpretable sequence baselines for developability assays under matched random and sequence-grouped validation.

Targets: the 2017 and 2023 Jain assays with >= 100 antibodies.  Features: 15 interpretable descriptors (dev_common.FEATURES),
computed from sequence only.  Models: (a) a-priori single feature (Fv pI), (b) single feature chosen on the training fold
(largest |Spearman|, sign from training data), (c) ridge on all features (alpha by internal CV), (d) small random forest.
All preprocessing, feature choice and hyper-parameters use the training fold only.

Partitions (all five-fold except the last, same antibodies, same models, same metric):
  random        10 repeated random 5-fold splits
  cdr_cluster   10 repeated 5-fold splits grouped by an average-linkage dendrogram cut at distance 0.4 (not strict exclusion)
  vh_family     leave-one-VH-family-out (IGHV1, IGHV3, IGHV4, other)
Metric: Spearman correlation between pooled out-of-fold predictions and observed values, mean over repeats; bootstrap 95 %
interval over antibodies on the repeat-averaged predictions.  Shuffled-label ridge runs give the null spread of the metric.
Clinical status, target and indication are not available in these tables and are not used.
"""

import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dev_common as C

REPEATS, K, NBOOT = 10, 5, 1000
w17, w23 = C.load_wide("2017"), C.load_wide("2023")
wide = w17.join(
    w23.drop(columns=["heavy", "light"]), how="outer"
)  # one row per antibody; 2017 and 2023 assays side by side
only23 = wide.heavy.isna()
wide.loc[only23, ["heavy", "light"]] = w23.loc[wide.index[only23], ["heavy", "light"]].values
assert len(wide) == len(w17) + int((~w23.index.isin(w17.index)).sum()) and wide.heavy.notna().all()
wide = wide.sort_index()
num = C.numbered()
feat = C.feature_table(wide, num)
X_all = feat[C.FEATURES]
# group labels come from sequences only
cl, dist = C.cdr_clusters(list(feat.cdr_string), 0.6)
fam = feat.vh_gene.map(
    lambda g: re.match(r"IGHV(\d+)", g).group(1) if isinstance(g, str) and re.match(r"IGHV(\d+)", g) else "x"
)
fam = fam.map(lambda f: f"IGHV{f}" if f in ("1", "3", "4") else "other")
targets = [k for k in C.ASSAYS if k[:4] in ("2017", "2023") and wide[k].notna().sum() >= 100]
part = os.environ.get("CV_PART")
if part:
    idx, total = map(int, part.split("/"))
    targets = targets[idx::total]
    C.RES = os.path.join(C.RES, "parts", str(idx))
    os.makedirs(C.RES, exist_ok=True)
y_all = wide[targets]


from models import fit_predict

MODELS = ["pI", "single_best", "ridge", "forest"]
rows, preds_store, similarity_rows = [], {}, []
for t in targets:
    ok = y_all[t].notna().values
    X, y = X_all[ok].values, y_all[t][ok].values
    cluster, family = cl[ok], fam[ok].values
    n = len(y)
    schemes = {}
    for rep in range(REPEATS):
        r = np.random.default_rng(1000 + rep)
        schemes.setdefault("random", []).append(C.random_folds(n, K, r))
        schemes.setdefault("cdr_cluster", []).append(
            C.balanced_group_folds(cluster, K, np.random.default_rng(2000 + rep))
        )
    schemes["vh_family"] = [pd.factorize(family)[0]]
    for sch, fold_list in schemes.items():
        dsub = dist[np.ix_(ok, ok)]
        for ri, folds in enumerate(fold_list):
            nearest = C.nearest_train_similarity(dsub, folds)
            similarity_rows.append(
                dict(
                    assay=t,
                    scheme=sch,
                    repeat=ri,
                    n=n,
                    median=float(np.median(nearest)),
                    q90=float(np.quantile(nearest, 0.9)),
                    max=float(nearest.max()),
                    fraction_ge_60=float(np.mean(nearest >= 0.6)),
                )
            )
        inner_group = cluster if sch == "cdr_cluster" else family if sch == "vh_family" else None
        for mname in MODELS:
            oof = np.zeros((len(fold_list), n))
            for ri, folds in enumerate(fold_list):
                for f in np.unique(folds):
                    te = folds == f
                    oof[ri, te] = fit_predict(
                        mname,
                        X[~te],
                        y[~te],
                        X[te],
                        ri,
                        groups=None if inner_group is None else inner_group[~te],
                    )
            per_rep = [C.spearman(oof[i], y) for i in range(len(fold_list))]
            ens = stats.rankdata(oof, axis=1).mean(0)  # repeat-averaged out-of-fold prediction
            lo, hi = C.boot_ci(lambda ix: C.spearman(ens[ix], y[ix]), n, B=NBOOT, seed=3)
            glo, ghi = C.grouped_boot_ci(lambda ix: C.spearman(ens[ix], y[ix]), cluster, B=NBOOT, seed=3)
            rows.append(
                dict(
                    assay=t,
                    scheme=sch,
                    model=mname,
                    n=n,
                    rho_mean=float(np.mean(per_rep)),
                    rho_sd=float(np.std(per_rep)),
                    ens_rho=C.spearman(ens, y),
                    ci_lo=lo,
                    ci_hi=hi,
                    cluster_ci_lo=glo,
                    cluster_ci_hi=ghi,
                )
            )
            preds_store[(t, sch, mname)] = ens
    # shuffled-label null for ridge on random partitions
    nulls = []
    for s in range(20):
        yp = np.random.default_rng(500 + s).permutation(y)
        folds = C.random_folds(n, K, np.random.default_rng(900 + s))
        o = np.zeros(n)
        for f in range(K):
            te = folds == f
            o[te] = fit_predict("ridge", X[~te], yp[~te], X[te], s)
        nulls.append(C.spearman(o, yp))
    rows.append(
        dict(
            assay=t,
            scheme="random",
            model="ridge_shuffled_labels",
            n=n,
            rho_mean=float(np.mean(nulls)),
            rho_sd=float(np.std(nulls)),
            ens_rho=np.nan,
            ci_lo=float(np.quantile(nulls, 0.025)),
            ci_hi=float(np.quantile(nulls, 0.975)),
        )
    )
    print(t, "n", n, "done", flush=True)

pd.DataFrame(similarity_rows).to_csv(os.path.join(C.RES, "nearest_training_similarity.csv"), index=False)
res = pd.DataFrame(rows)
res.to_csv(os.path.join(C.RES, "baselines_cv.csv"), index=False)
# paired comparisons on repeat-averaged predictions: ridge minus best single feature; random minus grouped
cmp_rows = []
for t in targets:
    ok = y_all[t].notna().values
    y = y_all[t][ok].values
    n = len(y)
    for sch in ("random", "cdr_cluster", "vh_family"):
        a, b = preds_store[(t, sch, "ridge")], preds_store[(t, sch, "single_best")]
        d = lambda ix: C.spearman(a[ix], y[ix]) - C.spearman(b[ix], y[ix])
        lo, hi = C.boot_ci(d, n, B=NBOOT, seed=5)
        glo, ghi = C.grouped_boot_ci(d, cl[ok], B=NBOOT, seed=5)
        cmp_rows.append(
            dict(
                assay=t,
                scheme=sch,
                contrast="ridge_minus_single_best",
                est=C.spearman(a, y) - C.spearman(b, y),
                lo=lo,
                hi=hi,
                cluster_lo=glo,
                cluster_hi=ghi,
            )
        )
    for mname in ("ridge", "single_best"):
        a, b = preds_store[(t, "random", mname)], preds_store[(t, "cdr_cluster", mname)]
        d = lambda ix: C.spearman(a[ix], y[ix]) - C.spearman(b[ix], y[ix])
        lo, hi = C.boot_ci(d, n, B=NBOOT, seed=6)
        glo, ghi = C.grouped_boot_ci(d, cl[ok], B=NBOOT, seed=6)
        cmp_rows.append(
            dict(
                assay=t,
                scheme="random_vs_cdr_cluster",
                contrast=f"{mname}_random_minus_grouped",
                est=C.spearman(a, y) - C.spearman(b, y),
                lo=lo,
                hi=hi,
                cluster_lo=glo,
                cluster_hi=ghi,
            )
        )
cmp = pd.DataFrame(cmp_rows)
cmp.to_csv(os.path.join(C.RES, "baselines_cv_contrasts.csv"), index=False)
# descriptive feature-assay Spearman on the full 2017 panel (not used for model selection)
fa = pd.DataFrame(
    {
        t: [C.spearman(X_all.loc[w17.index, f], w17[t]) for f in C.FEATURES]
        for t in targets
        if t.startswith("2017")
    },
    index=C.FEATURES,
)
fa.to_csv(os.path.join(C.RES, "feature_assay_spearman_2017.csv"))
print(
    res[res.model.isin(["ridge", "single_best", "pI", "forest"])]
    .pivot_table(index="assay", columns=["scheme", "model"], values="rho_mean")
    .round(2)
    .to_string()
)
print(
    res[res.model == "ridge_shuffled_labels"][["assay", "rho_mean", "rho_sd", "ci_lo", "ci_hi"]]
    .round(3)
    .to_string(index=False)
)
