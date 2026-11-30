"""Checks behind the bootstrap tests added for Codex finding C2.

1. _auc and _spearman agree with scikit-learn / scipy on the real data.
2. Why mutual information is not bootstrapped: the kNN estimate on a
   with-replacement resample is inflated by duplicated respondents.
3. bootstrap_divergent on the GP-EN scoring (2000 resamples, timing).
4. D3 and base rates: mutual information of two indicators that a score
   predicts equally well (same AUC) at base rates of 15% and 50%, under an
   equal-variance binormal model.
"""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'src'))
from hitop_cfa.convdiv import (ANX_SCALES, DEP_SCALES, HITOP_SUM_SCALES, MI_HYPS,
                               _auc, _mi, _pna_mask, _spearman, add_core_aliases,
                               add_core_sum_columns, bootstrap_divergent,
                               prepare_divergent_data, resolve_cores)
from hitop_cfa.scales import OTHER_SCALES

D = ROOT / 'data'
gp = pd.read_csv(D / 'finaldata/dat_gp_grid1st_full.csv')
en = pd.read_csv(D / 'finaldata/dat_en_grid1st_full.csv')
d = pd.concat([gp, en], ignore_index=True)
sw = pd.read_pickle(D / 'cfa_gp_en/stepwise_scalar.pkl')
cores = pd.DataFrame([dict(scale=f'hitop_{r.scale}__invcore' if len(r.removed_nos) else r.scale,
                           core_level=r.core_level, item_nos=list(r.item_nos),
                           reduced=len(r.removed_nos) > 0)
                      for r in sw.itertuples() if isinstance(r.core_level, str)])
resolution, _ = resolve_cores(cores)
add_core_sum_columns([d], cores); add_core_aliases([d], resolution)
osw = pd.read_pickle(D / 'cfa_other_gp_en/stepwise_scalar.pkl').set_index('scale')
items = lambda s: OTHER_SCALES[s].split('=~', 1)[1].strip().split(' + ')
d['phq_sum'] = d[list(osw.loc['phq_sum', 'item_nos'])].sum(axis=1)
d['baars_sum'] = d[list(osw.loc['baars_inattention_sum', 'item_nos'])
                   + items('baars_hyperactivity_sum') + items('baars_impulsivity_sum')].sum(axis=1)
my = prepare_divergent_data(d, [f'hitop_{s}__core' for s in HITOP_SUM_SCALES],
                            [f'hitop_{s}__core' for s in DEP_SCALES],
                            [f'hitop_{s}__core' for s in ANX_SCALES])

print('1. helper agreement')
print('   auc     ', abs(_auc(my.mood_bothered, my.hitop_all_depression__core)
                         - roc_auc_score(my.mood_bothered.astype(int), my.hitop_all_depression__core)))
print('   spearman', abs(_spearman(my.gad_phq_sum, my.hitop_sum_invcores)
                         - stats.spearmanr(my.gad_phq_sum, my.hitop_sum_invcores)[0]))

print('2. kNN mutual information on with-replacement resamples (GP-EN cores, 200 resamples)')
sub = my.loc[~_pna_mask(my, ['mood_pna', 'anxiety_pna'])].reset_index(drop=True)
rng = np.random.default_rng(1)
for dh in ('d4', 'd5'):
    feat, la, lb = MI_HYPS[dh][:3]
    obs = [_mi(sub[feat].values, sub[l].values, 20) for l in (la, lb)]
    bs = []
    for _ in range(200):
        ix = rng.integers(0, len(sub), len(sub))
        bs.append([_mi(sub[feat].values[ix], sub[l].values[ix], 5) for l in (la, lb)])
    bs = np.array(bs)
    print(f'   {dh}: MI observed {obs[0]:.3f} / {obs[1]:.3f}; mean over resamples '
          f'{bs[:,0].mean():.3f} / {bs[:,1].mean():.3f}; difference observed {obs[0]-obs[1]:+.3f}, '
          f'resample mean {np.mean(bs[:,0]-bs[:,1]):+.3f}')

print('3. bootstrap_divergent, GP-EN scoring, 2000 resamples')
t = time.time()
b = bootstrap_divergent(my, n_boot=2000)
print(f'   {time.time()-t:.0f} s')
print(b[b['sample'] == 'pooled'].drop(columns=['sample', 'n_boot', 'statistic']).round(4).to_string(index=False))

print('4. D3: MI implied by equal AUCs at unequal base rates (binormal model)')
from scipy import integrate
from scipy.stats import norm
def mi_binormal(p, dprime):
    f1 = lambda x: norm.pdf(x, dprime, 1)
    f0 = lambda x: norm.pdf(x, 0, 1)
    fm = lambda x: p * f1(x) + (1 - p) * f0(x)
    g = lambda x: (p * f1(x) * np.log(f1(x) / fm(x))
                   + (1 - p) * f0(x) * np.log(f0(x) / fm(x)))
    return integrate.quad(g, -12, 14, limit=400)[0]
dprime = np.sqrt(2) * norm.ppf(0.847)
print(f'   AUC .847 -> d\' = {dprime:.3f}; MI at base rate .15 = {mi_binormal(.15, dprime):.4f}, '
      f'at .50 = {mi_binormal(.50, dprime):.4f}, difference = '
      f'{mi_binormal(.15, dprime) - mi_binormal(.50, dprime):+.4f} (observed D3: -0.084)')
