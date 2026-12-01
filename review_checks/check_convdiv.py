import os, sys, io, contextlib, warnings
warnings.filterwarnings('ignore')
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
from scipy import stats
from hitop_cfa.convdiv import (ALL_HITOP_SCALES, ANX_SCALES, DEP_SCALES, HITOP_SUM_SCALES, COLS_FOR_D,
                               add_core_aliases, resolve_cores, prepare_divergent_data, calc_dhs)
from hitop_cfa.scales import ORIG_ITEMS
fin = 'data/finaldata/'
dgp = pd.read_csv(fin + 'dat_gp_grid1st_full.csv'); den = pd.read_csv(fin + 'dat_en_grid1st_full.csv')
dcomb = pd.concat([dgp, den])
full_cores = pd.DataFrame([dict(scale=s, core_level='full_scale', item_nos=[], reduced=False) for s in ALL_HITOP_SCALES])
with contextlib.redirect_stdout(io.StringIO()):
    res, _ = resolve_cores(full_cores)
add_core_aliases([dcomb], res)
my = prepare_divergent_data(dcomb, [f'hitop_{s}__core' for s in HITOP_SUM_SCALES],
                            [f'hitop_{s}__core' for s in DEP_SCALES], [f'hitop_{s}__core' for s in ANX_SCALES])
print('n rows', len(my), 'rows with NaN in divergent cols', int(my[COLS_FOR_D].isna().any(axis=1).sum()))
my = my.dropna(subset=COLS_FOR_D).reset_index(drop=True)
print('sample_type counts', my.sample_type.value_counts().to_dict())
H = lambda p: 0 if p in (0, 1) else -(p*np.log(p) + (1-p)*np.log(1-p))
print('\nbase rates and label entropy (nats) -- MI(X;Y) <= H(Y):')
for c in ['moodanxiety_bothered', 'attention_bothered', 'mood_bothered', 'anxiety_bothered']:
    p = my[c].astype(float).mean()
    print(f'  {c:22s} p={p:.3f} H={H(p):.3f}   by sample_type: ' +
          ', '.join(f'{k}: {v:.3f}' for k, v in my.groupby("sample_type")[c].apply(lambda s: s.astype(float).mean()).items()))
obs = calc_dhs(my[['subject_id', 'sample_type'] + COLS_FOR_D], pid=-1)
print('\nobserved:', {k: round(obs[k], 4) for k in ['d1','d2','d3','d4','d5','hitop_v_mab','hitop_v_ab','baars_v_ab','baars_v_mab']})
# normalised MI (uncertainty coefficient) = MI / H(label)
for nm, a, b, la, lb in [('D2', 'hitop_v_mab', 'hitop_v_ab', 'moodanxiety_bothered', 'attention_bothered'),
                         ('D3', 'baars_v_ab', 'baars_v_mab', 'attention_bothered', 'moodanxiety_bothered')]:
    ha, hb = H(my[la].astype(float).mean()), H(my[lb].astype(float).mean())
    print(f'  {nm}: MI {obs[a]:.3f} vs {obs[b]:.3f} (diff {obs[a]-obs[b]:+.3f});  MI/H(label) {obs[a]/ha:.3f} vs {obs[b]/hb:.3f} (diff {obs[a]/ha-obs[b]/hb:+.3f})')
from sklearn.metrics import roc_auc_score
for x, lab in [('hitop_sum_invcores','moodanxiety_bothered'),('hitop_sum_invcores','attention_bothered'),('baars_sum_d3','attention_bothered'),('baars_sum_d3','moodanxiety_bothered')]:
    print(f'  AUC {x} -> {lab}: {roc_auc_score(my[lab].astype(int), my[x]):.3f}')
# repo "bootstrap": stratified 80% subsample WITHOUT replacement vs a real stratified bootstrap, for D1
rng = np.random.default_rng(12345)
def d1(df): return stats.spearmanr(df.gad_phq_sum, df.hitop_sum_invcores)[0] - stats.spearmanr(df.baars_sum, df.hitop_sum_invcores)[0]
sub = [d1(my.groupby('sample_type').sample(frac=0.8, replace=False, random_state=rng)) for _ in range(1000)]
boot = [d1(my.groupby('sample_type').sample(frac=1.0, replace=True, random_state=rng)) for _ in range(1000)]
q = lambda v: np.percentile(v, [2.5, 97.5]).round(4)
print(f'\nD1 obs {d1(my):.4f}; repo-style 80% subsample: SD {np.std(sub):.4f}, 95% {q(sub)}; real bootstrap: SD {np.std(boot):.4f}, 95% {q(boot)}; SD ratio {np.std(boot)/np.std(sub):.2f}')
