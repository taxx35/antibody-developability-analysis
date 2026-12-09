import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
import numpy as np
import dev_common as C
from models import signed_percentile, inner_splits, ridge_predictions, ALPHAS
from Bio.SeqUtils.ProtParam import ProteinAnalysis

def test_two_chain_pI():
    h,l="KRRDAA","DEAGAA"
    p=C.two_chain_pi(h,l)
    assert abs(ProteinAnalysis(h).charge_at_pH(p)+ProteinAnalysis(l).charge_at_pH(p))<1e-8

def test_training_percentile_ties():
    assert np.allclose(signed_percentile([1,2,2,4],[0,2,5],1),[0,.5,1])
    assert np.allclose(signed_percentile([1,2,2,4],[0,2,5],-1),[1,.5,0])

def test_inner_groups_never_overlap():
    g=np.repeat(np.arange(4),3)
    for a,b in inner_splits(np.zeros((12,2)),0,g):assert not set(g[a])&set(g[b])

def test_ridge_solutions():
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import Ridge
    rng=np.random.default_rng(4);x=rng.normal(size=(20,4));y=rng.normal(size=20);z=rng.normal(size=(4,4))
    p=ridge_predictions(x,y,z)
    for i,a in enumerate(ALPHAS):
        assert np.allclose(p[:,i],make_pipeline(StandardScaler(),Ridge(alpha=a)).fit(x,y).predict(z))

def test_nearest_training_excludes_held_out_fold():
    d=np.array([[0,.1,.7],[.1,0,.6],[.7,.6,0]])
    assert np.allclose(C.nearest_train_similarity(d,[0,0,1]),[.3,.4,.4])
