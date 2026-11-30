"""Audit extension of N4 (second review): how do the 'CI excludes zero' counts move with the interval
method, over all 48 cells, for net bias and item signed bias under each anchor? Uses the capture hook of
review_checks/second_review/n4_interval_methods.py on the repo's own parameter draws (percentile,
bias-corrected, basic and normal intervals). Since 2026-11-24 dif_effect_sizes reports the bias-corrected
intervals itself; this script is the independent check of those counts.
Run from the repo root (~2 min):  python review_checks/audit/n4_all_cells.py"""
import os, sys, types
from pathlib import Path
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np, pandas as pd
from scipy import stats
import hitop_cfa
from hitop_cfa.r_env import silence_r
from hitop_cfa.scales import ORIG_ITEMS, OTHER_SCALES
silence_r()
SRC = Path('src/hitop_cfa/effect_size.py').read_text()
HOOK = '        sims = [compute(v) for v in draws]\n'
assert SRC.count(HOOK) == 1
SRC = SRC.replace(HOOK, HOOK + '        _CAP.update(point=point, sims=sims)\n')
mod = types.ModuleType('es_capture'); mod.__package__ = 'hitop_cfa'; mod._CAP = {}
exec(compile(SRC, 'effect_size_capture', 'exec'), mod.__dict__)
fin = Path('data/finaldata')
val, gp, en = (pd.read_csv(fin / f) for f in ['dat_val.csv', 'dat_gp_grid1st_full.csv', 'dat_en_grid1st_full.csv'])
PAIR = {'val_gp': pd.concat([val, gp]), 'val_en': pd.concat([val, en]), 'gp_en': pd.concat([gp, en])}
F = {**ORIG_ITEMS, **OTHER_SCALES}
tmp = Path(os.environ['TMPDIR']) / 'n4all_model.csv'
def ivs(pt, x):
    lo, hi = np.percentile(x, [2.5, 97.5]); share = np.clip((x < pt).mean(), 1e-3, 1 - 1e-3); z0 = stats.norm.ppf(share)
    bc = np.percentile(x, 100 * stats.norm.cdf(2 * z0 + stats.norm.ppf([.025, .975])))
    ex = lambda a, b: bool(a > 0 or b < 0)
    return dict(pct=ex(lo, hi), bc=ex(*bc), basic=ex(2 * pt - hi, 2 * pt - lo), normal=ex(pt - 1.96 * x.std(), pt + 1.96 * x.std()), share_below=float((x < pt).mean()))
rows, irows = [], []
keys = None
for pair, data in PAIR.items():
    for scale in (list(OTHER_SCALES) + list(ORIG_ITEMS) if pair == 'gp_en' else list(ORIG_ITEMS)):
        items = F[scale].split('=~', 1)[1].strip().split(' + ')
        mod.dif_effect_sizes(scale, items, data, tmp)
        P, S = mod._CAP['point'], mod._CAP['sims']
        if keys is None: keys = [k for k in P if isinstance(P[k], dict) and 'net' in P[k]]; print('anchor keys:', keys, '| fields:', list(P[keys[0]].keys()), flush=True)
        for k in keys:
            rows.append(dict(pair=pair, scale=scale, anchor=k, pt=P[k]['net'], **ivs(P[k]['net'], np.array([s[k]['net'] for s in S]))))
            fld = 'signed' if 'signed' in P[k] else None
            if fld:
                for j, it in enumerate(items):
                    irows.append(dict(pair=pair, scale=scale, anchor=k, item=it, **ivs(P[k][fld][j], np.array([s[k][fld][j] for s in S]))))
r = pd.DataFrame(rows); i = pd.DataFrame(irows)
print('\nnet-bias intervals excluding zero, 48 cells, by anchor and interval method:')
print(r.groupby('anchor')[['pct', 'bc', 'basic', 'normal']].sum().to_string())
print('cells by method (balanced / median):'); 
for k in keys:
    for m in ['pct', 'bc', 'basic', 'normal']:
        s = r[(r.anchor == k) & r[m]]; print(f'  {k:5s} {m:7s}', [f'{p}/{sc}' for p, sc in zip(s.pair, s.scale)])
if len(i):
    print('\nitem signed-bias intervals excluding zero (48 cells, %d items per anchor):' % (len(i) // len(keys)))
    print(i.groupby('anchor')[['pct', 'bc', 'basic', 'normal']].sum().to_string())
    print('median |share of draws below point - .5| : net', (r.share_below - .5).abs().groupby(r.anchor).median().round(3).to_dict(), ' items', (i.share_below - .5).abs().groupby(i.anchor).median().round(3).to_dict())
