"""Audit F7: (a) df and chi-square of 3-item configural models and what the 'rescue' indices return at df = 0;
(b) degenerate-fit scan of every baseline ladder fit (48 cells x 5 levels) and every stepwise core (all core sets)."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
from hitop_cfa.r_env import ro, localconverter, pandas2ri, set_seeds, silence_r
from hitop_cfa.fit import push_model_to_r, check_secondary_criteria
from hitop_cfa.measeq import fit_measeq_level, WU_ESTABROOK_LEVELS, fit_is_converged
from hitop_cfa.scales import ORIG_ITEMS, OTHER_SCALES
silence_r()
OUT = sys.argv[1]
fin = 'data/finaldata/'
val = pd.read_csv(fin + 'dat_val.csv'); gp = pd.read_csv(fin + 'dat_gp_grid1st_full.csv'); en = pd.read_csv(fin + 'dat_en_grid1st_full.csv')
PAIR = {'val_gp': pd.concat([val, gp]), 'val_en': pd.concat([val, en]), 'gp_en': pd.concat([gp, en])}
FORM = {**ORIG_ITEMS, **OTHER_SCALES}
items_of = lambda s: FORM[s].split('=~', 1)[1].strip().split(' + ')
tmp = os.environ['TMPDIR'] + '/audit_f7.csv'

def fit_stats(label, scale, items, pair, level, ge):
    set_seeds(12345)
    push_model_to_r(scale, list(items), PAIR[pair], tmp)
    fit_measeq_level(list(items), ge, r_fit_name='fz')
    conv = fit_is_converged('fz')
    row = dict(set=label, scale=scale, pair=pair, level=level, k=len(items), converged=conv)
    if not conv: return row
    with localconverter(ro.default_converter + pandas2ri.converter):
        pt = ro.conversion.rpy2py(ro.r('as.data.frame(lavaan::parameterTable(fz))'))
    fm = ro.r('suppressWarnings(lavaan::fitMeasures(fz, c("chisq","df","cfi.robust","tli.robust","rmsea.robust")))')
    lam = pt[pt.op == '=~'].est; th = pt[(pt.op == '~~') & (pt.lhs == pt.rhs) & (pt.lhs != scale)].est; psi = pt[(pt.op == '~~') & (pt.lhs == scale)].est
    se = pt[pt.free > 0].se
    row.update(chisq=float(fm[0]), df=float(fm[1]), cfi_rob=float(fm[2]), tli_rob=float(fm[3]), rmsea_rob=float(fm[4]),
               max_abs_lam=float(lam.abs().max()), min_lam=float(lam.min()), min_theta=float(th.min()), max_theta=float(th.max()),
               min_psi=float(psi.min()), max_psi=float(psi.max()), n_na_se=int(se.isna().sum()), max_se=float(se.max()),
               post_check=bool(ro.r('suppressWarnings(lavaan::lavInspect(fz, "post.check"))')[0]))
    return row

rows = []
t0 = time.time()
# (a) + (b) baselines: all 48 cells, 5 levels
cells = [(s, p) for p in ['val_gp', 'val_en'] for s in ORIG_ITEMS] + [(s, 'gp_en') for s in list(OTHER_SCALES) + list(ORIG_ITEMS)]
for s, p in cells:
    for level, ge in WU_ESTABROOK_LEVELS:
        try: rows.append(fit_stats('baseline', s, items_of(s), p, level, ge))
        except Exception as e: rows.append(dict(set='baseline', scale=s, pair=p, level=level, k=len(items_of(s)), converged=False, error=repr(e)[:120]))
print(f'baselines done {time.time()-t0:.0f}s', flush=True)
# cores
core_sets = {'triple': ('data/cfa/stepwise_scalar.pkl', ['val_gp', 'val_en', 'gp_en']), 'gp_en': ('data/cfa_gp_en/stepwise_scalar.pkl', ['gp_en']),
             'gp_en_other': ('data/cfa_other_gp_en/stepwise_scalar.pkl', ['gp_en']), 'en_val': ('data/cfa_en_val/stepwise_scalar.pkl', ['val_en'])}
inv = []
for cs, (path, pairs) in core_sets.items():
    sw = pd.read_pickle(path)
    for r in sw.itertuples():
        if not isinstance(r.core_level, str): inv.append(dict(set=cs, scale=r.scale, core_level='none', k=0, reduced=None)); continue
        items = list(r.item_nos); reduced = len(list(r.removed_nos)) > 0
        inv.append(dict(set=cs, scale=r.scale, core_level=r.core_level, k=len(items), reduced=reduced, items=' '.join(items)))
        if not reduced: continue          # full-scale cores are already in the baseline scan
        top = ['configural', 'thresholds', 'metric', 'scalar'] if r.core_level == 'scalar' else ['configural', 'thresholds', 'metric']
        for p in pairs:
            for level, ge in WU_ESTABROOK_LEVELS:
                if level not in top: continue
                try: rows.append(fit_stats('core_' + cs, r.scale, items, p, level, ge))
                except Exception as e: rows.append(dict(set='core_' + cs, scale=r.scale, pair=p, level=level, k=len(items), converged=False, error=repr(e)[:120]))
print(f'cores done {time.time()-t0:.0f}s', flush=True)
pd.DataFrame(rows).to_csv(OUT + '/f7_scan.csv', index=False); pd.DataFrame(inv).to_csv(OUT + '/f7_core_inventory.csv', index=False)
