"""Invented example data generated without reading or fitting any study data."""
import numpy as np
from .analysis import Study, expit

SYNTHETIC_SEED = 20261116


def make_example(profile='compact'):
    if profile not in ('compact','long'):
        raise ValueError('Unknown synthetic profile')
    rng = np.random.default_rng(SYNTHETIC_SEED)
    n, pool_size, dimensions, n_cal = (240,48,4,160) if profile=='compact' else (480,180,6,320)
    # Four correlated latent dimensions, with two or three cross-loadings per
    # item. These parameters are invented, not fitted to empirical responses.
    common = rng.normal(size=(n,1))
    traits = np.sqrt(.25)*common + np.sqrt(.75)*rng.normal(size=(n,dimensions))
    loadings = np.zeros((pool_size,dimensions))
    for j in range(pool_size):
        active = rng.choice(dimensions,size=2+j%2,replace=False)
        loadings[j,active] = rng.uniform(.2,.65,len(active))
    latent = rng.normal(0,.6,n)
    baseline = np.linspace(-1.8, .2, pool_size)
    # Each scale below mixes several item clusters; items can belong to more
    # than one scale. The binary values are scored indicators, not answers to
    # protected item wording. There is no item key or reverse-scoring table.
    logits = baseline + latent[:,None] + traits @ loadings.T
    raw = (rng.random((n,pool_size)) < expit(logits)).astype(float)
    raw[rng.random(raw.shape) < .015] = np.nan
    raw[-1,:] = np.nan  # Explicitly exercise the manuscript omission convention.
    calibration = np.arange(n) < n_cal
    invented_group = rng.integers(0,2,n)
    index_sets = [np.arange(0,12),np.arange(8,20),np.arange(0,24),
                  np.arange(12,36),np.arange(24,48)]
    if profile=='long':
        index_sets = [np.arange(0,24),np.arange(12,36)] + [np.arange(i,i+60) for i in range(0,121,30)]
    scales = []
    for i,idx in enumerate(index_sets):
        scales.append(dict(name=f'toy_scale_{i+1}',indices=idx,
                           responses=raw[:,idx].copy(),
                           threshold=len(idx)*.42+invented_group*.35))
    criterion_a = latent+traits[:,0]*.4+rng.normal(0,.8,n) > .4
    criterion_b = latent+traits[:,2]*.4+rng.normal(0,.9,n) > .3
    features = rng.normal(0,1,(n,11)) + latent[:,None]*.4
    return dict(scales=scales,calibration=calibration,pool_size=pool_size,
                criterion_a=criterion_a,criterion_b=criterion_b,features=features,
                feature_decimals=[2]*9+[1,1])


def make_study():
    return Study(**make_example())
