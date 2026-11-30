"""Review check for item 3: compute the omega-H attenuation for EVERY scale x group with >= 5 items
(the notebook only has it for scales that failed configural somewhere), then redo the 'atten90'
and composite definitions and see how the rule comparison changes."""
import os, warnings
warnings.filterwarnings('ignore')
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
from hitop_cfa.r_env import silence_r
from hitop_cfa.efa import dimensionality_effect_sizes
from hitop_cfa.scales import ORIG_ITEMS, OTHER_SCALES
silence_r()
fin = 'data/finaldata/'
G = {'validation': pd.read_csv(fin + 'dat_val.csv'), 'genpop': pd.read_csv(fin + 'dat_gp_grid1st_full.csv'),
     'enriched': pd.read_csv(fin + 'dat_en_grid1st_full.csv')}
tmp = os.environ['TMPDIR'] + '/att_tmp.csv'
rows = []
for scale, f in {**ORIG_ITEMS, **OTHER_SCALES}.items():
    items = f.split('=~', 1)[1].strip().split(' + ')
    for g, d in G.items():
        if scale in OTHER_SCALES and g == 'validation':
            continue
        r = dimensionality_effect_sizes(scale, items, d, tmp, verbose=False)
        rows.append(dict(scale=scale, group=g, k=len(items), converged=r.get('converged'), reason=r.get('reason'),
                         phi=r.get('phi'), omega_h=r.get('omega_h'), att=r.get('attenuation')))
A = pd.DataFrame(rows)
print(A.groupby(['converged', 'reason'], dropna=False).size().to_string())
att = A[A.converged == True].set_index(['scale', 'group']).att
cells = pd.read_csv('data/practical_significance/cells_effects_and_rules.csv')
pg = {'val_gp': ('validation', 'genpop'), 'val_en': ('validation', 'enriched'), 'gp_en': ('genpop', 'enriched')}
def full_att(p, s):
    v = [att.get((s, g), np.nan) for g in pg[p]]; v = [x for x in v if pd.notna(x)]
    return min(v) if v else np.nan
cells['att_all'] = [full_att(p, s) for p, s in zip(cells.pair, cells.scale)]
cells['k'] = cells.n_items
old = cells.attenuation.fillna(1) <= .90; new = cells.att_all.fillna(1) <= .90
print('\ncells with an attenuation value: notebook', int(cells.attenuation.notna().sum()), '| all scales>=5 items', int(cells.att_all.notna().sum()),
      '| cells not assessable (<5 items or EFA nonconverged in both groups)', int(cells.att_all.isna().sum()))
print('atten<=.90: notebook', int(old.sum()), '| computed for all', int(new.sum()))
print('\natten<=.90 (computed for all) by permutation verdict:')
print(pd.crosstab(cells.perm_fail, new).to_string())
print('\ncells newly <= .90 that the notebook treated as not consequential:')
print(cells[new & ~old][['pair', 'scale', 'perm_fail', 'att_all']].round(3).to_string(index=False))
dif = (cells.max_dmacs >= .40) | (cells.gross_bias_pct >= 5) | cells.net_ci_excl0.astype(bool)
for name, ps in [('notebook composite', dif | old), ('composite, attenuation for all', dif | new), ('DIF measures only', dif)]:
    print(f'\n== {name}: {int(ps.sum())} of {len(cells)} consequential ==')
    for r in ['conv', 'rmsea_d_08', 'dmi05', 'perm']:
        fl = cells[f'flag_{r}'].astype(bool)
        tp = int((fl & ps).sum()); fp = int((fl & ~ps).sum()); fn = int((~fl & ps).sum()); tn = int((~fl & ~ps).sum())
        n = len(cells); po = (tp + tn) / n; pe = ((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn)) / n ** 2
        print(f'  {r:11s} flagged {tp+fp:2d}  precision {tp/(tp+fp):.2f}  recall {tp/(tp+fn):.2f}  kappa {(po-pe)/(1-pe):+.2f}')
print('\npermutation min-p ties: p == 0:', int((cells.perm_min_p == 0).sum()), ' p <= .001:', int((cells.perm_min_p <= .001).sum()),
      ' distinct values:', cells.perm_min_p.nunique(), 'of', len(cells))
A.to_csv(os.path.dirname(os.path.abspath(__file__)) + '/check_atten_out.csv', index=False)
