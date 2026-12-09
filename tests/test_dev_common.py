"""Unit tests of the developability helpers (synthetic inputs)."""
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
import dev_common as C  # noqa: E402


def test_spearman_handles_missing_constant_and_short_inputs():
    assert C.spearman([1, 2, 3, 4], [1, 2, 3, 4]) == pytest.approx(1.0)
    assert C.spearman([1, 2, 3, 4], [4, 3, 2, 1]) == pytest.approx(-1.0)
    assert np.isnan(C.spearman([1, 1, 1, 1], [1, 2, 3, 4]))
    assert np.isnan(C.spearman([1, 2, 3], [1, 2, 3]))                 # fewer than four pairs
    assert C.spearman([1, 2, 3, 4, np.nan], [1, 2, 3, 4, 5]) == pytest.approx(1.0)


def test_badness_follows_the_stated_direction():
    s = pd.Series([1.0, 2.0, 3.0])
    assert (C.badness(s, "2017_HIC") == s).all()                      # lower is favourable -> larger value is worse
    assert (C.badness(s, "2017_Tm") == -s).all()                      # higher is favourable -> flipped
    assert C.badness(s, "2023_DNP") is None                           # direction not stated


def test_pair_id_is_deterministic_and_order_sensitive():
    assert C.pair_id("AAA", "BBB") == C.pair_id("AAA", "BBB")
    assert C.pair_id("AAA", "BBB") != C.pair_id("BBB", "AAA")


def test_bootstrap_interval_contains_the_estimate_for_a_stable_statistic():
    x = np.random.default_rng(0).normal(size=200)
    lo, hi = C.boot_ci(lambda ix: float(np.mean(x[ix])), len(x), B=500, seed=1)
    assert lo < x.mean() < hi and hi - lo < 0.6


def test_random_folds_partition_all_samples_evenly():
    f = C.random_folds(23, 5, np.random.default_rng(0))
    assert sorted(np.unique(f)) == [0, 1, 2, 3, 4] and np.bincount(f).max() - np.bincount(f).min() <= 1


def test_group_folds_keep_groups_whole_and_balance_sizes():
    groups = np.repeat(np.arange(12), [8, 6, 5, 5, 4, 3, 3, 2, 2, 1, 1, 1])
    f = C.balanced_group_folds(groups, 4, np.random.default_rng(0))
    for g in np.unique(groups):
        assert len(set(f[groups == g])) == 1                           # no group split across folds
    sizes = np.bincount(f)
    assert sizes.max() - sizes.min() <= 3


def test_identity_of_known_strings():
    pytest.importorskip("Bio")
    assert C.identity("ABCDE", "ABCDE") == pytest.approx(1.0)
    assert C.identity("AAAA", "BBBB") == pytest.approx(0.0)
    assert C.identity("ABCDE", "ABXDE") == pytest.approx(0.8)
    assert 0.5 < C.identity("ABCDEFGH", "ABCDEFGHIJ") <= 0.8          # gap counts against identity (matches / longer length)


def test_cdr_clusters_group_near_identical_strings_only():
    pytest.importorskip("Bio")
    s = ["ARDYYGMDV|AAAAA", "ARDYYGMDV|AAAAA", "ARDYYGMDV|AAAAB", "WWPPQQRRKK|LLLMM"]
    cl, _ = C.cdr_clusters(s, 0.8)
    assert cl[0] == cl[1] == cl[2] and cl[3] != cl[0]


def test_checksum_verification_fails_closed(tmp_path, monkeypatch):
    f = tmp_path / "data" / "x.csv"
    f.parent.mkdir()
    f.write_text("a,b\n1,2\n")
    (tmp_path / "CHECKSUMS.json").write_text(json.dumps({"data/x.csv": hashlib.sha256(f.read_bytes()).hexdigest()}))
    monkeypatch.setattr(C, "FLAB", str(tmp_path))
    monkeypatch.setattr(C, "ROOT", str(tmp_path))
    (tmp_path / "manifests").mkdir()
    (tmp_path / "CHECKSUMS.json").replace(tmp_path / "manifests" / "flab-pinned-sha256.json")
    assert C.verify_checksums() == 1
    f.write_text("a,b\n1,3\n")                                          # tampered
    with pytest.raises(RuntimeError, match="checksum mismatch"):
        C.verify_checksums()
    f.unlink()
    with pytest.raises(RuntimeError, match="missing data file"):
        C.verify_checksums()


def test_every_assay_has_a_known_campaign_and_direction():
    for k, (campaign, cat, stem, d) in C.ASSAYS.items():
        assert k.startswith(campaign) and d in ("low", "high", None)
