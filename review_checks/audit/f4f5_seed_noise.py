"""Audit F4/F5: (1) base rates, entropy-normalised MI, AUC; (2) jitter noise of the kNN MI estimator;
(3) does the subsample SD follow sqrt((1-f)/f) across subsampling fractions for the MI statistics;
(4) a with-replacement bootstrap for comparison. Full-scale scoring, built exactly as NB_core_effects.run_validity."""
import os, io, contextlib, warnings, time
warnings.filterwarnings('ignore')
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
from scipy import stats
from sklearn.feature_selection import mutual_info_classif
from sklearn.metrics import roc_auc_score
from hitop_cfa.convdiv import (ALL_HITOP_SCALES, ANX_SCALES, DEP_SCALES, HITOP_SUM_SCALES, COLS_FOR_D, DH_NAMES,
                               add_core_aliases, resolve_cores, prepare_divergent_data, calc_dhs)
fin = 'data/finaldata/'
dgp = pd.read_csv(fin + 'dat_gp_grid1st_full.csv'); den = pd.read_csv(fin + 'dat_en_grid1st_full.csv')
dcomb = pd.concat([dgp, den])
full_cores = pd.DataFrame([dict(scale=s, core_level='full_scale', item_nos=[], reduced=False) for s in ALL_HITOP_SCALES])
with contextlib.redirect_stdout(io.StringIO()):
    res, _ = resolve_cores(full_cores)
add_core_aliases([dcomb], res)
my = prepare_divergent_data(dcomb, [f'hitop_{s}__core' for s in HITOP_SUM_SCALES],
                            [f'hitop_{s}__core' for s in DEP_SCALES], [f'hitop_{s}__core' for s in ANX_SCALES])
my = my.dropna(subset=COLS_FOR_D).reset_index(drop=True)
print('n', len(my), my.sample_type.value_counts().to_dict())
H = lambda p: 0 if p in (0, 1) else -(p * np.log(p) + (1 - p) * np.log(1 - p))
labs = ['moodanxiety_bothered', 'attention_bothered', 'mood_bothered', 'anxiety_bothered']
for c in labs:
    p = my[c].astype(float).mean()
    print(f'  {c:22s} base rate {p:.3f}  H={H(p):.3f} nats   by sample_type: ' + ', '.join(f'{k}: {v:.3f}' for k, v in my.groupby('sample_type')[c].apply(lambda s: s.astype(float).mean()).items()))
print('  n distinct values: hitop_sum', my.hitop_sum_invcores.nunique(), ' baars', my.baars_sum_d3.nunique(), ' dep', my.hitop_all_depression__core.nunique(), ' anx', my.hitop_all_anxiety__core.nunique())
obs = calc_dhs(my[['subject_id', 'sample_type'] + COLS_FOR_D], pid=-1)
print('observed', {k: round(obs[k], 4) for k in DH_NAMES})
pairs = {'D2': ('hitop_sum_invcores', 'moodanxiety_bothered', 'attention_bothered', 'hitop_v_mab', 'hitop_v_ab'),
         'D3': ('baars_sum_d3', 'attention_bothered', 'moodanxiety_bothered', 'baars_v_ab', 'baars_v_mab'),
         'D4': ('hitop_all_depression__core', 'mood_bothered', 'anxiety_bothered', 'hitopdep_v_mb', 'hitopdep_v_ab'),
         'D5': ('hitop_all_anxiety__core', 'anxiety_bothered', 'mood_bothered', 'hitopanx_v_ab', 'hitopanx_v_mb')}
print('\nMI, MI/H(label), AUC (pooled) and AUC within each sample_type:')
for nm, (x, la, lb, ka, kb) in pairs.items():
    ha, hb = H(my[la].astype(float).mean()), H(my[lb].astype(float).mean())
    aa, ab = roc_auc_score(my[la].astype(int), my[x]), roc_auc_score(my[lb].astype(int), my[x])
    w = []
    for st, g in my.groupby('sample_type'):
        w.append(f"st{st}: {roc_auc_score(g[la].astype(int), g[x]):.3f} vs {roc_auc_score(g[lb].astype(int), g[x]):.3f}")
    print(f'  {nm}: MI {obs[ka]:.3f} vs {obs[kb]:.3f} (diff {obs[ka]-obs[kb]:+.3f}) | MI/H {obs[ka]/ha:.3f} vs {obs[kb]/hb:.3f} (diff {obs[ka]/ha-obs[kb]/hb:+.3f}) | AUC {aa:.3f} vs {ab:.3f} | ' + '; '.join(w))

# (2) jitter noise: same data, different random_state for the tie-breaking noise
t0 = time.time()
base = my[['subject_id', 'sample_type'] + COLS_FOR_D]
jit = pd.DataFrame([calc_dhs(base, pid=s, random_state=1000 + s) for s in range(200)])
print(f'\njitter-only SD over 200 random_state values (full sample, no resampling) [{time.time()-t0:.0f}s]:')
print(jit[DH_NAMES + ['hitop_v_mab', 'hitop_v_ab', 'baars_v_ab', 'baars_v_mab']].std().round(4).to_string())
# row-order sensitivity with the pipeline's fixed random_state (jitter vector is tied to row position)
rngp = np.random.default_rng(7)
ordr = pd.DataFrame([calc_dhs(base.iloc[rngp.permutation(len(base))].reset_index(drop=True), pid=s) for s in range(200)])
print('row-order-only SD (fixed random_state, rows shuffled as whole rows):')
print(ordr[DH_NAMES].std().round(4).to_string())

# (3) subsample SD vs fraction
rng = np.random.default_rng(12345)
out = {}
for f in [0.5, 0.65, 0.8, 0.9]:
    t0 = time.time()
    r = pd.DataFrame([calc_dhs(base.groupby('sample_type').sample(frac=f, replace=False, random_state=rng).reset_index(), pid=b) for b in range(500)])
    out[f] = r
    sd = r[DH_NAMES].std(); mean = r[DH_NAMES].mean()
    print(f'\nf={f}: [{time.time()-t0:.0f}s] subsample mean  ' + ' '.join(f'{k}={mean[k]:+.4f}' for k in DH_NAMES))
    print(f'        subsample SD    ' + ' '.join(f'{k}={sd[k]:.4f}' for k in DH_NAMES))
    print(f'        implied full-sample SD = SD*sqrt(f/(1-f)): ' + ' '.join(f'{k}={sd[k]*np.sqrt(f/(1-f)):.4f}' for k in DH_NAMES))
# (4) with-replacement stratified bootstrap
t0 = time.time()
bt = pd.DataFrame([calc_dhs(base.groupby('sample_type').sample(frac=1.0, replace=True, random_state=rng).reset_index(), pid=b) for b in range(500)])
print(f'\nwith-replacement bootstrap [{time.time()-t0:.0f}s]: mean ' + ' '.join(f'{k}={bt[k].mean():+.4f}' for k in DH_NAMES))
print('        SD   ' + ' '.join(f'{k}={bt[k].std():.4f}' for k in DH_NAMES))
long = [jit[DH_NAMES].assign(kind='seed'), ordr[DH_NAMES].assign(kind='roworder'), bt[DH_NAMES].assign(kind='boot')] + \
       [out[f][DH_NAMES].assign(kind=f'sub{f}') for f in out]
pd.concat(long, ignore_index=True).to_csv(os.path.dirname(os.path.abspath(__file__)) + '/f4f5_seed_noise.csv', index=False)
