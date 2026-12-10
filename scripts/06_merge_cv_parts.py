from pathlib import Path
import sys
import pandas as pd

RESULTS = Path(__file__).resolve().parents[1] / "results"
N = int(sys.argv[1]) if len(sys.argv) > 1 else 4
for name in (
    "baselines_cv.csv",
    "baselines_cv_contrasts.csv",
    "nearest_training_similarity.csv",
    "feature_assay_spearman_2017.csv",
):
    files = [RESULTS / "parts" / str(i) / name for i in range(N)]
    if not all(f.exists() for f in files):
        raise FileNotFoundError(name)
    if name.startswith("feature"):
        d = pd.concat([pd.read_csv(p, index_col=0) for p in files], axis=1)
        if d.columns.duplicated().any() or len(d.columns) != 12:
            raise ValueError("Invalid feature table")
        d.to_csv(RESULTS / name)
    else:
        d = pd.concat([pd.read_csv(p) for p in files], ignore_index=True)
        if d.assay.nunique() != 23:
            raise ValueError("Missing assay")
        keys = {
            "baselines_cv.csv": ["assay", "scheme", "model"],
            "baselines_cv_contrasts.csv": ["assay", "scheme", "contrast"],
            "nearest_training_similarity.csv": ["assay", "scheme", "repeat"],
        }[name]
        if d.duplicated(keys).any():
            raise ValueError("Overlapping parts")
        d.sort_values(keys).to_csv(RESULTS / name, index=False)
