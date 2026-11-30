"""Codex finding C4, extended. Codex's toy (review_checks/codex/ordinal_interval_probe.py)
measured coverage of the percentile and bias-corrected intervals for the
MEDIAN-anchor net bias. This repeats it and adds the BALANCED (mean) anchor,
whose statistic is smooth, and 5- and 8-item versions.

Toy: common loading 1, residual and factor variance 1, thresholds (-1, 0, 1);
only the intercepts are uncertain, estimated as N(truth, se^2 I); intervals from
1500 normal parameter draws around the estimate, as in hitop_cfa.effect_size.
"""
import sys
from pathlib import Path
import numpy as np
from scipy.special import ndtr
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
from hitop_cfa.effect_size import _bc_interval

rng = np.random.default_rng(20261130)
thr, sd = np.array([-1., 0., 1.]), np.sqrt(2.)

def net(nu, anchor):
    a = np.median(nu, axis=-1) if anchor == 'median' else nu.mean(axis=-1)
    p = nu.shape[-1]
    return (ndtr((nu[..., None] - thr) / sd).sum(axis=(-1, -2))
            - p * ndtr((a[..., None] - thr) / sd).sum(axis=-1))

cases = [('3 items, one shifted', np.array([0., 0., .3])),
         ('3 items, spread', np.array([-.6, 0., .6])),
         ('3 items, no DIF', np.zeros(3)),
         ('5 items, one shifted', np.array([0., 0., 0., 0., .5])),
         ('8 items, mixed', np.array([-.4, -.2, 0., 0., 0., .1, .3, .6]))]
N, B, se = 2000, 1500, .3
print(f'{"case":24s} {"anchor":9s} {"truth":>7s} {"percentile":>10s} {"BC":>6s}')
for label, truth in cases:
    for anchor in ('balanced', 'median'):
        target, hit = net(truth, anchor), np.zeros(2)
        for _ in range(N):
            x = truth + se * rng.normal(size=truth.size)
            point = net(x, anchor)
            draws = net(x + se * rng.normal(size=(B, truth.size)), anchor)
            lo, hi = np.percentile(draws, [2.5, 97.5]); hit[0] += lo <= target <= hi
            lo, hi = _bc_interval(draws, point, 2.5, 97.5); hit[1] += lo <= target <= hi
        print(f'{label:24s} {anchor:9s} {target:7.3f} {hit[0]/N:10.3f} {hit[1]/N:6.3f}', flush=True)
