"""Shared code for the developability analysis of the Jain clinical-stage (2017, 2023) and germline-Fv (2024) panels.

Data are fetched by 01_fetch_flab.py and verified against manifests/flab-pinned-sha256.json before every load (fail closed).
Chains are numbered by 02_number_chains.py (IMGT, ANARCI).  No clinical status, target or indication information is used or
available in these tables; only Fv sequences and assay values.
"""

import hashlib
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FLAB = os.path.join(ROOT, "data", "flab")
DERIVED = os.path.join(ROOT, "data", "derived")
RES = os.path.join(ROOT, "results")

# key -> (campaign, FLAb category, file stem, favourable direction as stated in FLAb's README: 'low', 'high' or None)
ASSAYS = {
    "2017_HIC": ("2017", "aggregation", "jain2017biophyscial_HICRT", "low"),
    "2017_ACSINS": ("2017", "aggregation", "jain2017biophysical_ACSINS", "low"),
    "2017_CSIBLI": ("2017", "aggregation", "jain2017biophysical_CSIBLI", "low"),
    "2017_SAS": ("2017", "aggregation", "jain2017biophysical_SAS", "low"),
    "2017_SGACSINS": ("2017", "aggregation", "jain2017biophysical_SGACSINS", "high"),
    "2017_HEK": ("2017", "expression", "jain2017biophysical_HEK", "high"),
    "2017_BVP": ("2017", "polyreactivity", "jain2017biophysical_BVPELISA", "low"),
    "2017_CIC": ("2017", "polyreactivity", "jain2017biophysical_CICRT", "low"),
    "2017_ELISA": ("2017", "polyreactivity", "jain2017biophysical_ELISA", "low"),
    "2017_PSR": ("2017", "polyreactivity", "jain2017biophysical_PSR", "low"),
    "2017_SMAC": ("2017", "polyreactivity", "jain2017biophysical_SMACRT", "low"),
    "2017_Tm": ("2017", "thermostability", "jain2017biophysical_Tm", "high"),
    "2023_FcRn": ("2023", "pharmacokinetics", "jain2023identifying_FcRnRelRT3", "low"),
    "2023_HEP": ("2023", "pharmacokinetics", "jain2023identifying_HEPRT3", "low"),
    "2023_DNP": ("2023", "polyreactivity", "jain2023identifying_DNP", None),
    "2023_FA2": ("2023", "polyreactivity", "jain2023identifying_FA2", "low"),
    "2023_FeC3": ("2023", "polyreactivity", "jain2023identifying_FVC32", "low"),
    "2023_FeFVIII": ("2023", "polyreactivity", "jain2023identifying_FvFVIII2", "low"),
    "2023_FeLysM": ("2023", "polyreactivity", "jain2023identifying_FvLysM2", "low"),
    "2023_Heme": ("2023", "polyreactivity", "jain2023identifying_Heme2", "low"),
    "2023_HemeC3": ("2023", "polyreactivity", "jain2023identifying_HemeC32", "low"),
    "2023_HemeFVIII": ("2023", "polyreactivity", "jain2023identifying_HemeFVIII2", "low"),
    "2023_HemeLysM": ("2023", "polyreactivity", "jain2023identifying_HemeLysM2", "low"),
    "2024_HIC": ("2024", "aggregation", "jain2024assessment_HIC", "low"),
    "2024_ACSINS": ("2024", "aggregation", "jain2024assessment_ACSINS", "low"),
    "2024_CIC": ("2024", "aggregation", "jain2024assessment_CIC", "low"),
    "2024_CSSINS": ("2024", "aggregation", "jain2024assessment_CSSINS", None),
    "2024_FabpI": ("2024", "aggregation", "jain2024assessment_Fab_pI", None),
    "2024_SEC": ("2024", "aggregation", "jain2024assessment_SEC", None),
    "2024_cIEF": ("2024", "aggregation", "jain2024assessment_cIEF", None),
    "2024_HEP": ("2024", "polyreactivity", "jain2024assessment_Herapin_RT", "low"),
    "2024_PSR": ("2024", "polyreactivity", "jain2024assessment_PSR", "low"),
    "2024_Tm": ("2024", "thermostability", "jain2024assessment_Tm", "high"),
}


def verify_checksums():
    """Verify every file against manifests/flab-pinned-sha256.json."""
    exp = json.load(open(os.path.join(ROOT, "manifests", "flab-pinned-sha256.json")))
    for rel, h in exp.items():
        p = os.path.join(FLAB, rel)
        if not os.path.exists(p):
            raise RuntimeError(f"missing data file {rel}; run 01_fetch_flab.py")
        if hashlib.sha256(open(p, "rb").read()).hexdigest() != h:
            raise RuntimeError(f"checksum mismatch for {rel}; refusing to analyse unverified data")
    return len(exp)


def pair_id(heavy, light):
    return hashlib.sha1(f"{heavy}|{light}".encode()).hexdigest()[:10]


def load_wide(campaign):
    """One row per unique heavy/light pair measured in the campaign; one column per assay (raw values)."""
    verify_checksums()
    out = None
    for key, (c, cat, stem, _) in ASSAYS.items():
        if c != campaign:
            continue
        d = pd.read_csv(os.path.join(FLAB, "data", cat, stem + ".csv"))
        val = [x for x in d.columns if x not in ("heavy", "light", "fitness")][0]
        if d.duplicated(["heavy", "light"]).any():
            raise ValueError(f"{stem}: duplicate heavy/light pair")
        if not d[val].map(np.isfinite).all():
            raise ValueError(f"{stem}: non-finite assay value")
        d = d[["heavy", "light", val]].rename(columns={val: key})
        out = d if out is None else out.merge(d, on=["heavy", "light"], how="outer")
    out.insert(0, "id", [pair_id(h, l) for h, l in zip(out.heavy, out.light)])
    if out.id.duplicated().any():
        raise ValueError("pair id collision")
    return out.set_index("id")


def badness(series, key):
    """Orient so that larger = less favourable, using the direction stated in FLAb's README; None if unstated."""
    d = ASSAYS[key][3]
    if d is None:
        return None
    return series if d == "low" else -series


# ------------------------------------------------------------------ sequence features
KD = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "Q": -3.5,
    "E": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}


def numbered():
    d = pd.read_csv(os.path.join(DERIVED, "numbered_chains.csv"))
    return d.set_index("seq")


def _protparam():
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    return ProteinAnalysis


def two_chain_pi(heavy, light):
    """pH at zero summed chain charge; each isolated variable chain retains its termini.

    This sequence-only estimate is not an experimental intact-IgG pI.
    """
    from scipy.optimize import brentq

    PA = _protparam()
    h, l = PA(heavy), PA(light)
    return brentq(lambda ph: h.charge_at_pH(ph) + l.charge_at_pH(ph), 0, 14)


def feature_table(wide, num=None):
    """Interpretable sequence descriptors from the Fv sequence and its IMGT regions."""
    PA = _protparam()
    num = numbered() if num is None else num
    rows = []
    for i, r in wide.iterrows():
        h, l = num.loc[r.heavy], num.loc[r.light]
        cdr_h = h.CDR1 + h.CDR2 + h.CDR3
        cdr_l = l.CDR1 + l.CDR2 + l.CDR3
        cdr = cdr_h + cdr_l
        qh, ql = PA(r.heavy).charge_at_pH(7.4), PA(r.light).charge_at_pH(7.4)
        f = dict(
            id=i,
            pI_fv=two_chain_pi(r.heavy, r.light),
            charge_fv=qh + ql,
            charge_vh=qh,
            charge_vl=ql,
            charge_product=qh * ql,
            cdr_charge=sum(c in "KR" for c in cdr) - sum(c in "DE" for c in cdr),
            cdr_hydro=np.mean([KD[c] for c in cdr]),
            cdr_arom=np.mean([c in "FWY" for c in cdr]),
            cdr_len=len(cdr),
            cdr3h_len=len(h.CDR3),
            cdr3h_hydro=np.mean([KD[c] for c in h.CDR3]),
            cdr3h_charge=sum(c in "KR" for c in h.CDR3) - sum(c in "DE" for c in h.CDR3),
            n_trp_cdr=cdr.count("W"),
            n_arg_cdr=cdr.count("R"),
            lambda_light=float(l.chain == "L"),
            vh_gene=h.v_gene,
            vl_gene=l.v_gene,
            cdr_string="|".join([h.CDR1, h.CDR2, h.CDR3, l.CDR1, l.CDR2, l.CDR3]),
        )
        rows.append(f)
    return pd.DataFrame(rows).set_index("id")


FEATURES = [
    "pI_fv",
    "charge_fv",
    "charge_vh",
    "charge_vl",
    "charge_product",
    "cdr_charge",
    "cdr_hydro",
    "cdr_arom",
    "cdr_len",
    "cdr3h_len",
    "cdr3h_hydro",
    "cdr3h_charge",
    "n_trp_cdr",
    "n_arg_cdr",
    "lambda_light",
]


# ------------------------------------------------------------------ statistics
def spearman(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 4 or np.ptp(a[ok]) == 0 or np.ptp(b[ok]) == 0:
        return np.nan
    x, y = stats.rankdata(a[ok]), stats.rankdata(b[ok])
    x -= x.mean()
    y -= y.mean()
    return float((x @ y) / np.sqrt((x @ x) * (y @ y)))


def boot_ci(fn, n, B=2000, seed=0, alpha=0.05):
    """Percentile bootstrap over units 0..n-1 of the statistic fn(index_array)."""
    rng = np.random.default_rng(seed)
    v = np.array([fn(rng.integers(0, n, n)) for _ in range(B)], float)
    v = v[np.isfinite(v)]
    return float(np.quantile(v, alpha / 2)), float(np.quantile(v, 1 - alpha / 2))


def identity(a, b):
    """Global-alignment identity of two strings = matches / max(len), BLOSUM62-free (match 1, mismatch 0, gap -1)."""
    from Bio import Align

    al = Align.PairwiseAligner()
    al.mode = "global"
    al.match_score, al.mismatch_score, al.open_gap_score, al.extend_gap_score = 1, 0, -1, -1
    aln = al.align(a, b)[0]
    ident = 0  # identities counted over the aligned blocks
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        ident += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
    return ident / max(len(a), len(b))


def cdr_clusters(cdr_strings, min_identity):
    """Average-linkage clusters of the concatenated CDRs, including the separators between CDRs.
    The cut constrains cluster-average linkage, not every train/test pair."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    n = len(cdr_strings)
    dist = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            dist[i, j] = dist[j, i] = 1 - identity(cdr_strings[i], cdr_strings[j])
    z = linkage(squareform(dist, checks=False), "average")
    return fcluster(z, t=1 - min_identity, criterion="distance"), dist


def balanced_group_folds(groups, k, rng):
    """Assign whole groups to k folds, largest first into the currently smallest fold (random tie-breaks); returns fold per sample."""
    groups = np.asarray(groups)
    ug, counts = np.unique(groups, return_counts=True)
    order = np.lexsort((rng.random(len(ug)), -counts))
    size = np.zeros(k)
    fold_of = {}
    for g in ug[order]:
        f = int(np.argmin(size + rng.random(k) * 1e-6))
        fold_of[g] = f
        size[f] += counts[list(ug).index(g)]
    return np.array([fold_of[g] for g in groups])


def random_folds(n, k, rng):
    f = np.arange(n) % k
    rng.shuffle(f)
    return f


def nearest_train_similarity(distance, folds):
    """For each held-out row, maximum identity to any training row in its fold."""
    distance = np.asarray(distance)
    folds = np.asarray(folds)
    return np.array([1 - distance[i, folds != f].min() for i, f in enumerate(folds)])


def grouped_boot_ci(fn, groups, B=1000, seed=0):
    """Resample CDR clusters as blocks; predictions are fixed, not refitted."""
    groups = np.asarray(groups)
    unique = np.unique(groups)
    blocks = {g: np.flatnonzero(groups == g) for g in unique}
    rng = np.random.default_rng(seed)
    v = np.array(
        [
            fn(np.concatenate([blocks[g] for g in rng.choice(unique, len(unique), replace=True)]))
            for _ in range(B)
        ]
    )
    v = v[np.isfinite(v)]
    return tuple(np.quantile(v, [0.025, 0.975])) if len(v) else (np.nan, np.nan)
