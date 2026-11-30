"""Audit F6: does excluding prefer-not-to-answer respondents (per hypothesis) change any validity verdict?
Full-scale scoring; exclusions under the handoff's Kleene-OR reading and under the literal prereg reading."""
import os, io, contextlib, warnings
warnings.filterwarnings('ignore')
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
import statsmodels.api as sm, statsmodels.formula.api as smf
from hitop_cfa.convdiv import (ALL_HITOP_SCALES, ANX_SCALES, DEP_SCALES, HITOP_SUM_SCALES, COLS_FOR_D, DH_NAMES,
                               add_core_aliases, resolve_cores, prepare_divergent_data, run_divergent)
fin = 'data/finaldata/'
dcomb = pd.concat([pd.read_csv(fin + 'dat_gp_grid1st_full.csv', low_memory=False), pd.read_csv(fin + 'dat_en_grid1st_full.csv', low_memory=False)])
full_cores = pd.DataFrame([dict(scale=s, core_level='full_scale', item_nos=[], reduced=False) for s in ALL_HITOP_SCALES])
with contextlib.redirect_stdout(io.StringIO()):
    res, _ = resolve_cores(full_cores)
add_core_aliases([dcomb], res)
my = prepare_divergent_data(dcomb, [f'hitop_{s}__core' for s in HITOP_SUM_SCALES], [f'hitop_{s}__core' for s in DEP_SCALES], [f'hitop_{s}__core' for s in ANX_SCALES])
pm = (my.mood_yn == 933) | (my.mood_bothered_orig == 933)
pa = my.anxiety_yn.isin([3, 933]) | (my.anxiety_bothered_orig == 933)
pt = (my.attention_yn == 933) | (my.attention_bothered_orig == 933)
mb, ab = my.mood_bothered.astype(bool), my.anxiety_bothered.astype(bool)
ma_undet = (pm & ~ab) | (pa & ~mb)                     # Kleene: undetermined only if the other component is not True
SUB = {'none (as reported)': {h: pd.Series(True, index=my.index) for h in ['c7', 'd1', 'd23', 'd45']},
       'Kleene OR (handoff)': {'c7': ~ma_undet, 'd1': pd.Series(True, index=my.index), 'd23': ~(ma_undet | pt), 'd45': ~(pm | pa)},
       'literal prereg': {'c7': ~(pm | pa), 'd1': pd.Series(True, index=my.index), 'd23': ~(pm | pa | pt), 'd45': ~(pm | pa)}}
HYP = {'d1': 'd1', 'd2': 'd23', 'd3': 'd23', 'd4': 'd45', 'd5': 'd45', 'exd4': 'd45', 'exd5': 'd45'}
rows = []
cache = {}
for rule, masks in SUB.items():
    d = my[masks['c7']].copy(); d['y'] = d.moodanxiety_bothered.astype(int)
    fit = smf.glm('y ~ hitop_sum_invcores', data=d, family=sm.families.Binomial()).fit()
    rows.append(dict(rule=rule, h='C7', n=len(d), stat=float(fit.tvalues.iloc[1]), p_one=float(fit.pvalues.iloc[1]), p_two=float(fit.pvalues.iloc[1])))
    for key in ['d1', 'd23', 'd45']:
        m = masks[key]; sig = tuple(np.flatnonzero(~m.values))
        if sig not in cache:
            with contextlib.redirect_stdout(io.StringIO()):
                pr, _, _ = run_divergent(my[m].reset_index(drop=True), np.random.default_rng(seed=12345), nperms=1000, nboots=2)
            cache[sig] = pr
        pr = cache[sig]
        for h, k in HYP.items():
            if k != key: continue
            x = pr[h].values; obs = x[0]; pu, pl = (x >= obs).mean(), (x <= obs).mean()
            rows.append(dict(rule=rule, h=h.upper() if not h.startswith('ex') else h, n=int(m.sum()), stat=obs, p_one=pu, p_two=min(1, 2 * min(pu, pl))))
o = pd.DataFrame(rows)
w = o.pivot(index='h', columns='rule', values=['n', 'stat', 'p_one', 'p_two'])
pd.set_option('display.width', 300)
print(w.reindex(['C7', 'D1', 'D2', 'D3', 'D4', 'D5', 'exd4', 'exd5']).round(4).to_string())
