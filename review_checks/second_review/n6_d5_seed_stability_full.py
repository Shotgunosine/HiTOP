"""N6/N8: seed stability of the D4/D5 verdicts (GP-EN cores), redone so that every rerun
matches the reported run. check_d4d5_stability.py requests only d4/d5/exd4/exd5, which
changes the RNG draws (N8), so even its seed-12345 row is not the reported run. Here every
call requests all hypotheses, as NB_core_effects.ipynb does; seed 12345 must reproduce the
saved data/core_effects/convdiv_gp_en.csv. It ends with the p pooled over all seeds.
Run from the repo root (~1 min per seed):
    python review_checks/second_review/n6_d5_seed_stability_full.py
"""
import io, contextlib, os, warnings
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
from hitop_cfa.convdiv import (ALL_HITOP_SCALES, ANX_SCALES, DEP_SCALES, HITOP_SUM_SCALES, add_core_aliases,
                               add_core_sum_columns, divergent_results_table, prepare_divergent_data, resolve_cores, run_divergent)
from hitop_cfa.scales import OTHER_SCALES
fin = 'data/finaldata/'
sw = pd.read_pickle('data/cfa_gp_en/stepwise_scalar.pkl'); osw = pd.read_pickle('data/cfa_other_gp_en/stepwise_scalar.pkl').set_index('scale')
cores = pd.DataFrame([dict(scale=f'hitop_{r.scale}__invcore' if len(r.removed_nos) else r.scale, core_level=r.core_level,
                           item_nos=list(r.item_nos), reduced=len(r.removed_nos) > 0) for r in sw.itertuples() if isinstance(r.core_level, str)])
full = lambda s: OTHER_SCALES[s].split('=~', 1)[1].strip().split(' + ')
phq = list(osw.loc['phq_sum', 'item_nos'])
baars = list(osw.loc['baars_inattention_sum', 'item_nos']) + full('baars_hyperactivity_sum') + full('baars_impulsivity_sum')
frames = [pd.read_csv(fin + 'dat_gp_grid1st_full.csv'), pd.read_csv(fin + 'dat_en_grid1st_full.csv')]
for f in frames:
    f['phq_sum'] = f[phq].sum(axis=1); f['baars_sum'] = f[baars].sum(axis=1)
d = pd.concat(frames)
with contextlib.redirect_stdout(io.StringIO()):
    res, _ = resolve_cores(cores)
    add_core_sum_columns([d], cores); add_core_aliases([d], res)
my = prepare_divergent_data(d, [f'hitop_{s}__core' for s in HITOP_SUM_SCALES], [f'hitop_{s}__core' for s in DEP_SCALES], [f'hitop_{s}__core' for s in ANX_SCALES])
saved = pd.read_csv('data/core_effects/convdiv_gp_en.csv').set_index('hypothesis')
H = ['D4', 'D5', 'exd4', 'exd5']
print('saved table', {h: round(saved.loc[h, 'p_value'], 4) for h in H}, flush=True)
rows = []
for seed in [12345, 1, 2, 3, 4, 5, 6, 7, 8, 9]:
    with contextlib.redirect_stdout(io.StringIO()):
        pr, sr, info = run_divergent(my, np.random.default_rng(seed), n_jobs=max(1, (os.cpu_count() or 2) - 2))
    t = divergent_results_table(pr, sr, info).set_index('hypothesis')
    r = dict(seed=seed, **{f'{h}_p': round(t.loc[h, 'p_value'], 4) for h in H},
             **{f'{h}_lo': round(t.loc[h, 'ci_lower'], 4) for h in ['D4', 'D5']})
    rows.append(r); print(r, flush=True)
df = pd.DataFrame(rows)
for h in H:
    p = df[f'{h}_p']
    print(f'{h}: p range {p.min():.3f}-{p.max():.3f}, median {p.median():.3f}, below .05 in {(p < .05).sum()}/{len(p)} seeds')
# Added 2026-11-24 (audit of section 10): the spread across seeds is the Monte Carlo error of
# a 1000-permutation test. Each two-sided p is 2 x (upper-tail count / 1001); pooling the
# counts over the seeds gives the p from 10 x 1001 permutations with its binomial interval.
from scipy import stats
NPERM = 1001                      # 1000 permutations + the observed statistic, as the pipeline counts
for h in H:
    p = df[f'{h}_p'].values
    k = np.round(p / 2 * NPERM).sum(); n = NPERM * len(p)
    lo, hi = stats.beta.ppf([.025, .975], [k, k + 1], [n - k + 1, n - k])
    se1 = 2 * np.sqrt((k / n) * (1 - k / n) / NPERM)
    print(f'{h}: pooled over {n} permutations two-sided p = {2 * k / n:.4f} (95% Monte Carlo interval {2 * lo:.4f}-{2 * hi:.4f}); '
          f'SD of p across seeds {p.std(ddof=1):.4f} vs {se1:.4f} expected from 1000 permutations')
