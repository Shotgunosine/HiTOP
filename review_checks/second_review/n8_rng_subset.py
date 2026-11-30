"""N8: run_divergent draws all permutation and half-sample indices from one RNG, row set
by row set, and skips row sets with no requested hypothesis. A call restricted to some
hypotheses therefore does not reproduce the full run's D4/D5 results with the same seed.

This rebuilds the GP-EN core scoring (as review_checks/check_d4d5_stability.py does) and
runs run_divergent with seed 12345 twice: all hypotheses (as NB_core_effects.ipynb does),
and only d4/d5/exd4/exd5 (as check_d4d5_stability.py does). Compare with the saved
data/core_effects/convdiv_gp_en.csv. Run from the repo root:
    python review_checks/second_review/n8_rng_subset.py
Stated in the handoff: reported D4 p .004, D5 p .036; the subset call gives different
p-values with identical observed statistics (.0437, .0162).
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
cols = [('statistic', 'stat'), ('p_value', 'p'), ('ci_lower', 'lo'), ('ci_upper', 'hi')]
print('saved table   ', {f'{h}_{k}': round(saved.loc[h, c], 4) for h in ['D4', 'D5'] for c, k in cols})
for label, hyps in [('all hypotheses', None), ('d4/d5/exd4/exd5', ['d4', 'd5', 'exd4', 'exd5'])]:
    with contextlib.redirect_stdout(io.StringIO()):
        pr, sr, info = run_divergent(my, np.random.default_rng(12345), n_jobs=max(1, (os.cpu_count() or 2) - 2), hyps=hyps)
    t = divergent_results_table(pr, sr, info).set_index('hypothesis')
    print(f'{label:14s}', {f'{h}_{k}': round(t.loc[h, c], 4) for h in ['D4', 'D5'] for c, k in cols}, flush=True)
