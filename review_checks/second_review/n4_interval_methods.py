"""N4: does the one balanced-DIF net-bias CI that excludes zero survive other interval methods?

Loads src/hitop_cfa/effect_size.py with one line added to keep the simulated parameter
draws, refits PHQ-8 gp_en (or the scales given as arguments) and compares the percentile
interval used in the repo with bias-corrected, basic and normal intervals on the same draws.

Run from the repo root (pixi env on PATH, R_HOME set):
    python review_checks/second_review/n4_interval_methods.py [scale ...]
Stated in the handoff for phq_sum gp_en: point +0.304, percentile [0.070, 0.767],
draw median 0.365, BC [-0.039, 0.582], basic [-0.159, 0.539], normal [-0.045, 0.654].
"""
import os, sys, types
from pathlib import Path
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np, pandas as pd
from scipy import stats
import hitop_cfa
from hitop_cfa.scales import ORIG_ITEMS, OTHER_SCALES

SRC = Path('src/hitop_cfa/effect_size.py').read_text()
HOOK = '        sims = [compute(v) for v in draws]\n'
assert SRC.count(HOOK) == 1, 'effect_size.py changed: capture hook not found'
SRC = SRC.replace(HOOK, HOOK + '        _CAP.update(point=point, sims=sims)\n')
mod = types.ModuleType('es_capture'); mod.__package__ = 'hitop_cfa'; mod._CAP = {}
exec(compile(SRC, 'effect_size_capture', 'exec'), mod.__dict__)

fin = Path('data/finaldata')
d = pd.concat([pd.read_csv(fin / 'dat_gp_grid1st_full.csv'), pd.read_csv(fin / 'dat_en_grid1st_full.csv')])
F = {**ORIG_ITEMS, **OTHER_SCALES}
tmp = Path(os.environ.get('TMPDIR', '/tmp')) / 'n4_model.csv'
for scale in (sys.argv[1:] or ['phq_sum']):
    items = F[scale].split('=~', 1)[1].strip().split(' + ')
    _, s = mod.dif_effect_sizes(scale, items, d, tmp)
    pt = mod._CAP['point']['bal']['net']
    x = np.array([q['bal']['net'] for q in mod._CAP['sims']])
    lo, hi = np.percentile(x, [2.5, 97.5])
    z0 = stats.norm.ppf((x < pt).mean())
    bc = np.percentile(x, 100 * stats.norm.cdf(2 * z0 + stats.norm.ppf([.025, .975])))
    print(f'{scale} gp_en  net point {pt:+.3f}  draws {len(x)}  median {np.median(x):.3f}  '
          f'share below point {(x < pt).mean():.3f}')
    print(f'  percentile [{lo:.3f}, {hi:.3f}]   (table: {s.get("net_ci")})')
    print(f'  bias-corrected [{bc[0]:.3f}, {bc[1]:.3f}]')
    print(f'  basic [{2 * pt - hi:.3f}, {2 * pt - lo:.3f}]')
    print(f'  normal [{pt - 1.96 * x.std():.3f}, {pt + 1.96 * x.std():.3f}]')
