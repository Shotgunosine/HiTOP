"""Post-fix check: how stable are the D4 / D5 verdicts under the GP-EN cores?
Reruns the divergent tests for the gp_en core scoring with different permutation seeds and
with more tie-breaking noise draws per MI (50 instead of 20).

Corrected 2026-11-24. This script used to request only d4/d5/exd4/exd5. run_divergent draws
its permutations row set by row set from one generator and skips row sets with no requested
hypothesis, so those calls did not reproduce the reported run even at seed 12345 (D5 p .052
instead of .036). Every call now requests all hypotheses, so the (12345, 20) row is the
reported run. For the ten-seed comparison and the pooled p see
review_checks/second_review/n6_d5_seed_stability_full.py. The spread across permutation
seeds is the Monte Carlo error of a 1000-permutation test (SE about .009 at p = .04), not
instability of the result.
Run from the repo root:  python review_checks/check_d4d5_stability.py"""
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
rows = []
for seed, n_seeds in [(12345, 20), (1, 20), (2, 20), (3, 20), (12345, 50), (7, 50)]:
    with contextlib.redirect_stdout(io.StringIO()):
        pr, sr, info = run_divergent(my, np.random.default_rng(seed), n_jobs=max(1, (os.cpu_count() or 2) - 2), n_seeds=n_seeds)
    t = divergent_results_table(pr, sr, info).set_index('hypothesis')
    rows.append(dict(perm_seed=seed, mi_noise_draws=n_seeds, **{f'{h}_{k}': round(t.loc[h, c], 4) for h in ['D4', 'D5'] for k, c in [('stat', 'statistic'), ('p', 'p_value'), ('lo', 'ci_lower'), ('hi', 'ci_upper')]}))
    print(rows[-1], flush=True)
