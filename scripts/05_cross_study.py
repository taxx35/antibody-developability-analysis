"""Cross-study transfer: models trained on the clinical-stage panels (Jain 2017; 2023 for heparin RT) are tested on the independent
Jain 2024 germline-Fv panel (43 antibodies, no heavy or light chain shared with 2017 or 2023).

Assays are matched by name and nominal readout, not by protocol: 2017 HIC RT -> 2024 HIC RT, AC-SINS -> AC-SINS, CIC retention time ->
CIC column K, PSR -> PSR, Fab Tm -> Fab Tm, 2023 heparin RT -> 2024 heparin RT.  Protocol, instrument and construct differences
are not controlled, so these are tests of whether sequence-descriptor relationships transfer, not of assay agreement.
All fitting uses the training study only; the test study is never used for feature choice or hyper-parameters.
Writes results/cross_study.csv and results/cross_study_shift.csv.
"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dev_common as C

PAIRS = [
    ("2017_HIC", "2024_HIC"),
    ("2017_ACSINS", "2024_ACSINS"),
    ("2017_CIC", "2024_CIC"),
    ("2017_PSR", "2024_PSR"),
    ("2017_Tm", "2024_Tm"),
    ("2023_HEP", "2024_HEP"),
]
w = {c: C.load_wide(c) for c in ("2017", "2023", "2024")}
num = C.numbered()
F = {c: C.feature_table(w[c], num)[C.FEATURES] for c in w}
# no sequence shared between training and test studies (checked, not assumed)
for c in ("2017", "2023"):
    assert not (set(w[c].heavy) & set(w["2024"].heavy)) and not (
        set(w[c].light) & set(w["2024"].light)
    ), "sequence overlap"
print("heavy/light chains shared between 2024 and 2017/2023: 0")


from models import fit_predict as predict

rows = []
for src, dst in PAIRS:
    ctr, cte = src[:4], dst[:4]
    ok_tr, ok_te = w[ctr][src].notna(), w[cte][dst].notna()
    Xtr, ytr = F[ctr][ok_tr].values, w[ctr][src][ok_tr].values
    Xte, yte = F[cte][ok_te].values, w[cte][dst][ok_te].values
    n = len(yte)
    chosen = int(np.argmax(np.nan_to_num([abs(C.spearman(Xtr[:, j], ytr)) for j in range(Xtr.shape[1])])))
    for m in ("pI", "single_best", "ridge", "forest"):
        p = predict(m, Xtr, ytr, Xte, n_trees=300)
        lo, hi = C.boot_ci(lambda ix: C.spearman(p[ix], yte[ix]), n, B=2000, seed=11)
        # within-study reference: five-fold CV on the 43 test antibodies themselves, 10 repeats (what a study-specific model would give)
        cv = []
        for rep in range(10):
            folds = C.random_folds(n, 5, np.random.default_rng(rep))
            o = np.zeros(n)
            for f in range(5):
                te = folds == f
                o[te] = predict(m, Xte[~te], yte[~te], Xte[te], n_trees=300)
            cv.append(C.spearman(o, yte))
        rows.append(
            dict(
                train=src,
                test=dst,
                model=m,
                n_train=len(ytr),
                n_test=n,
                rho_transfer=C.spearman(p, yte),
                ci_lo=lo,
                ci_hi=hi,
                rho_within_test_cv=float(np.mean(cv)),
                single_best_feature=C.FEATURES[chosen] if m == "single_best" else "",
            )
        )
res = pd.DataFrame(rows)
res.to_csv(os.path.join(C.RES, "cross_study.csv"), index=False)
print(res.round(2).to_string(index=False))
# covariate shift between studies (standardised mean difference of each feature, 2024 minus 2017)
sh = pd.DataFrame(
    {
        "feature": C.FEATURES,
        "smd_2024_minus_2017": [
            (F["2024"][f].mean() - F["2017"][f].mean())
            / np.sqrt((F["2024"][f].var() + F["2017"][f].var()) / 2)
            for f in C.FEATURES
        ],
        "mean_2017": [F["2017"][f].mean() for f in C.FEATURES],
        "mean_2024": [F["2024"][f].mean() for f in C.FEATURES],
    }
)
sh.to_csv(os.path.join(C.RES, "cross_study_shift.csv"), index=False)
print(sh.round(2).to_string(index=False))
# sign consistency of single-feature associations between studies
agree = []
for src, dst in PAIRS:
    ctr, cte = src[:4], dst[:4]
    for f in C.FEATURES:
        r1 = C.spearman(F[ctr][f][w[ctr][src].notna()], w[ctr][src].dropna())
        r2 = C.spearman(F[cte][f][w[cte][dst].notna()], w[cte][dst].dropna())
        agree.append(dict(pair=f"{src}->{dst}", feature=f, rho_train=r1, rho_test=r2))
ag = pd.DataFrame(agree)
strong = ag[ag.rho_train.abs() >= 0.3]
print(
    "features with |rho| >= 0.3 in the training study:",
    len(strong),
    "| same sign in 2024:",
    int((np.sign(strong.rho_train) == np.sign(strong.rho_test)).sum()),
    "| same sign and |rho| >= 0.3 in 2024:",
    int(((np.sign(strong.rho_train) == np.sign(strong.rho_test)) & (strong.rho_test.abs() >= 0.3)).sum()),
)
ag.to_csv(os.path.join(C.RES, "cross_study_feature_sign.csv"), index=False)
print(strong.round(2).to_string(index=False))
