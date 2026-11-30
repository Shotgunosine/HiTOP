"""Review checks that only read saved tables (findings F8-F12 and the wording corrections).
Run from the repo root:  python review_checks/check_tables.py"""
import glob, math
from itertools import combinations
import numpy as np, pandas as pd
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 90)

print('== exhaustive-search coverage (sizes tested / possible; failure reasons) ==')
for f in sorted(glob.glob('data/cfa/exhaustive_progress_*.pkl')) + ['data/cfa_phq8_followup/exhaustive_progress_phq_sum.pkl']:
    st = pd.read_pickle(f)
    items = set(i for (_, com) in st['tested'] for i in com)
    n = {'phq_sum': 8, 'baars_inattention_sum': 9, 'baars_sct_sum': 9}.get(st['scale'])
    if n is None:
        from hitop_cfa.scales import ORIG_ITEMS
        n = len(ORIG_ITEMS[st['scale']].split('=~')[1].split('+'))
    by = {}
    reasons = {}
    for (size, com), rec in st['tested'].items():
        by[size] = by.get(size, 0) + 1
        r = 'success' if rec['status'] == 'success' else (rec.get('fail') or {}).get('reason', '?')
        reasons[r] = reasons.get(r, 0) + 1
    cov = ', '.join(f'{k}: {by.get(k, 0)}/{math.comb(n, k)}' for k in range(n - 1, 2, -1))
    print(f"{f.split('/')[1]:18s} {st['scale']:24s} n={n:2d} complete={st['complete']} success_size={st['success_size']} | {cov} | {reasons}")

print('\n== DMI replicate convergence (RESULTS: "all 500 ... in every transition but one, 497/500") ==')
cal = pd.read_csv('data/cfa_calibrated_criteria/calibrated_screen.csv')
print(cal.dmi_reps_ok.value_counts().sort_index(ascending=False).to_dict())
print(cal[(cal.pair == 'gp_en') & (cal.scale == 'appetite_loss')][['level', 'delta_rmsea', 'dmi_rmsea_p95', 'dmi_reps_ok']].to_string(index=False))

print('\n== core vs full DIF rows (RESULTS: "12 of 41 matched rows") ==')
c = pd.read_csv('data/core_effects/dif_full_vs_core.csv'); have = c[c.gross_pct_full.notna()]
dlt = have.gross_pct_full - have.gross_pct_core
print('matched rows', len(have), '| up', int((dlt < 0).sum()), 'equal', int((dlt == 0).sum()), 'down', int((dlt > 0).sum()), '| mean reduction', round(dlt.mean(), 3))

print('\n== core dimensionality rows (RESULTS: "46 of 70 ... are 3-4 items, structurally excluded") ==')
d = pd.read_csv('data/core_effects/dimensionality_cores.csv')
print(d.groupby(['converged', 'reason'], dropna=False).size().to_string())

print('\n== inattention across the five cells (RESULTS: "inattention tracks gp_t2") ==')
for p in ['gp_en', 'gp1_gp2', 'en1_en2', 'gp1_en2', 'gp2_en1']:
    o = pd.read_csv(f'data/cfa_other_{p}/orig_cfa_res.csv'); print(' ', p, o[o.scale == 'baars_inattention_sum'].drop(columns='scale').to_dict('records')[0])

print('\n== gp_val stepwise outputs (RESULTS: "have not been run") ==')
s = pd.read_pickle('data/cfa_gp_val/stepwise_scalar.pkl')
print(s.core_level.value_counts(dropna=False).to_dict())

print('\n== ICC per sample (RESULTS reports combined-sample values only) ==')
for nm in ['gp', 'en', 'combined']:
    e = pd.read_csv(f'data/icc/result_ICC_origscales_{nm}.csv').set_index('Measure').ICC
    tot = e[['hitop_sum', 'phq_sum', 'baars_sum', 'gad_sum']].round(3).to_dict()
    sub = e[[m for m in e.index if m.startswith('hitop_') and m != 'hitop_sum']]
    print(f'  {nm:9s} totals {tot} | HiTOP subscales {sub.min():.3f}-{sub.max():.3f} | measures < .75: {e[e < .75].round(3).to_dict()}')
print('  core losses by sample (full-scale ICC minus core ICC), largest five per sample:')
for nm in ['gp', 'en', 'combined']:
    e = pd.read_csv(f'data/icc/result_ICC_origscales_{nm}.csv').set_index('Measure').ICC
    i = pd.read_csv(f'data/icc/result_ICC_invariantonly_{nm}.csv').set_index('Measure').ICC
    loss = {m: round(e[m.split('__')[0]] - v, 3) for m, v in i.items() if m.split('__')[0] in e.index}
    print('   ', nm, dict(sorted(loss.items(), key=lambda kv: -kv[1])[:5]))

print('\n== GP-EN reduced cores by size (RESULTS: "the two 3-item cores") ==')
cores = pd.read_pickle('data/icc/cores.pkl')
print(cores.columns.tolist())
