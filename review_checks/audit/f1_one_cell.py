"""Audit F1 (independent of review_checks/check_dif.py): inspect the fitted W-E metric model for one cell
and compare lavaan's own model-implied category probabilities with (a) the repo's curve and (b) the theta2 curve."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
from scipy import stats
from hitop_cfa.r_env import ro, localconverter, pandas2ri, set_seeds, silence_r
from hitop_cfa.fit import push_model_to_r
from hitop_cfa.measeq import fit_measeq_level, WU_ESTABROOK_LEVELS, fit_is_converged
from hitop_cfa.scales import ORIG_ITEMS, OTHER_SCALES
silence_r()
GE = dict(WU_ESTABROOK_LEVELS)
fin = 'data/finaldata/'
val = pd.read_csv(fin + 'dat_val.csv'); gp = pd.read_csv(fin + 'dat_gp_grid1st_full.csv'); en = pd.read_csv(fin + 'dat_en_grid1st_full.csv')
scale, pairname = sys.argv[1], sys.argv[2]
data = {'val_gp': pd.concat([val, gp]), 'val_en': pd.concat([val, en]), 'gp_en': pd.concat([gp, en])}[pairname]
items = {**ORIG_ITEMS, **OTHER_SCALES}[scale].split('=~', 1)[1].strip().split(' + ')
tmp = os.environ['TMPDIR'] + '/audit_f1.csv'
set_seeds(12345)
push_model_to_r(scale, items, data, tmp)
fit_measeq_level(items, GE['metric'], r_fit_name='fm')
print('converged', fit_is_converged('fm'))
with localconverter(ro.default_converter + pandas2ri.converter):
    pt = ro.conversion.rpy2py(ro.r('as.data.frame(lavaan::parameterTable(fm))'))
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 400)
print('group labels', list(ro.r('lavaan::lavInspect(fm, "group.label")')))
print('\n--- group 2 rows of the parameter table (free>0 means estimated) ---')
print(pt[pt.group == 2][['lhs', 'op', 'rhs', 'group', 'free', 'label', 'est']].round(4).to_string(index=False))
print('\n--- group 1 non-threshold rows ---')
print(pt[(pt.group == 1) & (pt.op != '|')][['lhs', 'op', 'rhs', 'group', 'free', 'label', 'est']].round(4).to_string(index=False))
print('\nconstraint rows:', (pt.op == '==').sum(), ' npar (max free):', int(pt.free.max()), ' len(coef):', len(ro.r('lavaan::coef(fm)')))
# same free index shared by equality-constrained params?
l1 = pt[(pt.op == '=~') & (pt.group == 1)].free.values; l2 = pt[(pt.op == '=~') & (pt.group == 2)].free.values
print('loading free idx g1', l1, 'g2', l2)
# closed form implied marginal category probabilities, group 2
g2 = pt[pt.group == 2]
lam = g2[g2.op == '=~'].set_index('rhs').est
nu = g2[g2.op == '~1'].set_index('lhs').est
th2 = g2[(g2.op == '~~') & (g2.lhs != scale)].set_index('lhs').est
psi2 = float(g2[(g2.op == '~~') & (g2.lhs == scale)].est.iloc[0])
kappa2 = float(nu.get(scale, 0.0))
lab = list(ro.r('lavaan::lavInspect(fm, "group.label")'))
d2 = data[data.whichdata == lab[1]]
lo = int(min(data[items].min()))
print(f'\npsi2={psi2:.4f} kappa2={kappa2:.4f}')
tot_obs = tot_repo = tot_theta = 0
for i in items:
    taus = np.sort(g2[(g2.op == '|') & (g2.lhs == i)].est.values)
    # P(Y > k) summed over thresholds = expected item score (0-based)
    e_repo = stats.norm.cdf((nu[i] + lam[i] * kappa2 - taus) / np.sqrt(1.0 + lam[i] ** 2 * psi2)).sum()
    e_theta = stats.norm.cdf((nu[i] + lam[i] * kappa2 - taus) / np.sqrt(th2[i] + lam[i] ** 2 * psi2)).sum()
    e_obs = float((d2[i] - lo).mean())
    tot_obs += e_obs; tot_repo += e_repo; tot_theta += e_theta
    print(f'{i:10s} lam={lam[i]:.3f} nu2={nu[i]:+.3f} theta2={th2[i]:.3f} | obs mean {e_obs:.3f}  implied(theta2) {e_theta:.3f}  implied(theta2:=1, repo) {e_repo:.3f}')
print(f'SUM: obs {tot_obs:.3f}  implied with theta2 {tot_theta:.3f}  implied repo-style {tot_repo:.3f}')
