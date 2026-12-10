"""Training-only, scale-compatible rank predictions and group-aware ridge tuning."""

import numpy as np
from scipy import stats
from sklearn.model_selection import GroupKFold, KFold
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestRegressor
import dev_common as C

ALPHAS = np.logspace(-2, 3, 12)


def signed_percentile(train, test, sign):
    # Midrank of unseen values against the *training* distribution; preserves ties.
    train = np.sort(sign * np.asarray(train))
    test = sign * np.asarray(test)
    return (np.searchsorted(train, test, side="left") + np.searchsorted(train, test, side="right")) / (
        2 * len(train)
    )


def sign(a, b):
    r = C.spearman(a, b)
    return 1.0 if not np.isfinite(r) or r == 0 else float(np.sign(r))


def best_feature(X, y):
    return int(np.argmax(np.nan_to_num([abs(C.spearman(X[:, j], y)) for j in range(X.shape[1])])))


def inner_splits(X, seed, groups=None):
    if groups is None:
        return list(KFold(n_splits=min(5, len(X)), shuffle=True, random_state=seed).split(X))
    n = len(np.unique(groups))
    if n < 2:
        raise ValueError("Group-aware tuning requires >=2 inner training groups")
    return list(GroupKFold(n_splits=min(5, n)).split(X, groups=groups))


def ridge_predictions(Xtr, ytr, Xte):
    scaler = StandardScaler().fit(Xtr)
    x = scaler.transform(Xtr)
    z = scaler.transform(Xte)
    y = np.asarray(ytr)
    mu = y.mean()
    # Simultaneous solutions for all alpha values. No feature scaling outside this fit.
    lam, V = np.linalg.eigh(x.T @ x)
    beta = V @ ((V.T @ (x.T @ (y - mu)))[:, None] / (lam[:, None] + ALPHAS[None, :]))
    return z @ beta + mu


def fit_predict(name, Xtr, ytr, Xte, seed=0, groups=None, n_trees=100):
    if name in ("pI", "single_best"):
        j = 0 if name == "pI" else best_feature(Xtr, ytr)
        return signed_percentile(Xtr[:, j], Xte[:, j], sign(Xtr[:, j], ytr))
    y = stats.rankdata(ytr) / len(ytr)
    if name == "ridge":
        losses = np.zeros(len(ALPHAS))
        for tr, va in inner_splits(Xtr, seed, groups):
            # rank target for tuning is computed against inner-training values.
            inner_y = stats.rankdata(ytr[tr]) / len(tr)
            val_y = signed_percentile(ytr[tr], ytr[va], 1.0)
            p = ridge_predictions(Xtr[tr], inner_y, Xtr[va])
            losses += ((p - val_y[:, None]) ** 2).sum(axis=0)
        return ridge_predictions(Xtr, y, Xte)[:, int(np.argmin(losses))]
    if name == "forest":
        return (
            RandomForestRegressor(
                n_estimators=n_trees, min_samples_leaf=3, max_features=0.5, random_state=seed, n_jobs=2
            )
            .fit(Xtr, y)
            .predict(Xte)
        )
    raise ValueError(name)
