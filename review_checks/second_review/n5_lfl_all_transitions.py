"""N5: the 'like-for-like' rank comparison in NB_practical_significance.ipynb (cell 10)
restricts every rule to the transitions the permutation ladder tested. This recomputes
the Spearman rho of each fit-index severity with gross bias and max dMACS (balanced DIF)
on the same 37 cells, both restricted (like-for-like) and over all four transitions.
Saved tables only, no R. Run from the repo root:
    python review_checks/second_review/n5_lfl_all_transitions.py
Stated in the handoff: all transitions dCFI .68/.79, RMSEA_D .66/.68, LRT .62/.71,
DMI .68/.80; restricted .14-.46; permutation .34/.40; dCFI minimum inside the tested
set in 24 of 37 cells; tested transitions per cell 1:6, 2:8, 3:13, 4:10.
"""
import pandas as pd, numpy as np
from scipy import stats
from pathlib import Path
dat_dir=Path('data')
es=pd.read_csv(dat_dir/'practical_significance'/'dif_all_cells.csv')

cal = pd.read_csv(dat_dir / 'cfa_calibrated_criteria' / 'calibrated_screen.csv')
cal['dmi_cfi_margin'] = cal.delta_cfi - cal.dmi_cfi_p05
cal['dmi_rmsea_margin'] = cal.delta_rmsea - cal.dmi_rmsea_p95
perm = pd.concat([pd.read_csv(dat_dir/'cfa'/'orig_cfa_res.csv'), pd.read_csv(dat_dir/'cfa_other_gp_en'/'orig_cfa_res.csv')], ignore_index=True)
perm['pair'] = perm['pair'].map({'V_GP': 'val_gp', 'V_EN': 'val_en', 'GP_EN': 'gp_en'})
plong = perm.melt(id_vars=['pair','scale'], value_vars=['pthresholds','pmetric','pscalar','pstrict'], var_name='level', value_name='perm_p')
plong['level']=plong.level.str[1:]; plong['perm_p']=pd.to_numeric(plong.perm_p, errors='coerce')
tested = cal.merge(plong, on=['pair','scale','level'], how='left'); tested=tested[tested.perm_p.notna()]
tested['perm_logp'] = -np.log10(tested.perm_p.clip(lower=1/1001))
cal['lrt_logp'] = -np.log10(cal.p_lrt.clip(lower=1e-12)); tested['lrt_logp'] = -np.log10(tested.p_lrt.clip(lower=1e-12))
AGG = dict(min_delta_cfi=('delta_cfi','min'), max_rmsea_d=('rmsea_d','max'), max_lrt_logp=('lrt_logp','max'), min_dmi_cfi_margin=('dmi_cfi_margin','min'))
lfl = tested.groupby(['pair','scale']).agg(max_perm_logp=('perm_logp','max'), n=('level','size'), **AGG).reset_index()
allt = cal.groupby(['pair','scale']).agg(**AGG).reset_index()
cells = lfl[['pair','scale','max_perm_logp','n']]
d_all37 = es[es.converged==True].merge(cells,on=['pair','scale']).merge(allt,on=['pair','scale'])
d_lfl = es[es.converged==True].merge(lfl,on=['pair','scale'])
print(len(d_all37), len(d_lfl), d_lfl.n.value_counts().to_dict())
for col,sign in [('min_delta_cfi',-1),('max_rmsea_d',1),('max_lrt_logp',1),('min_dmi_cfi_margin',-1)]:
    for e in ['gross_bias_pct','max_dMACS']:
        print(col,e,'all37 %.2f'%stats.spearmanr(sign*d_all37[col],d_all37[e])[0],'lfl %.2f'%stats.spearmanr(sign*d_lfl[col],d_lfl[e])[0])
for e in ['gross_bias_pct','max_dMACS']: print('perm',e,'%.2f'%stats.spearmanr(d_lfl.max_perm_logp,d_lfl[e])[0])
# does the fit index peak at the failing (last tested) transition?
# fraction of cells where all-transition extreme of dCFI lies within tested set
m = d_lfl[['pair','scale']].merge(cal,on=['pair','scale'])
idx = m.loc[m.groupby(['pair','scale']).delta_cfi.idxmin(),['pair','scale','level']]
idx=idx.merge(tested[['pair','scale','level']].assign(t=1),how='left'); print('dCFI min within tested set:', idx.t.notna().sum(),'/',len(idx))
# correlate permutation lfl with all-transition dCFI 
print('perm vs allt dCFI', stats.spearmanr(d_all37.max_perm_logp, -d_all37.min_delta_cfi)[0])
