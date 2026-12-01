from pathlib import Path
import pandas as pd,numpy as np,json
from hitop_cfa.r_env import ro
out=Path('review_checks/codex')
print('R package versions',list(ro.r('c(as.character(packageVersion("lavaan")),as.character(packageVersion("semTools")))')))
for f in ['permuteMeasEq','measEq.syntax']:
 s='\n'.join(ro.r(f'deparse(semTools::{f})'));(out/(f+'_installed.R')).write_text(s)
# Check previous implementation claims against actual local backups.
for bname in ['_backup_pre_n_fixes_20261124','_backup_pre_review_fixes_20261113']:
 b=Path('data',bname);n=0;different=[]
 for p in b.rglob('*.csv'):
  rel=p.relative_to(b);current=Path('data',rel)
  if not current.exists() or rel.parts[0] not in ['effect_sizes','core_effects','practical_significance','cfa_sr_subsets','icc','finaldata']:continue
  x=pd.read_csv(p);y=pd.read_csv(current);shared=x.columns.intersection(y.columns)
  n+=1
  if len(x)!=len(y) or not x[shared].equals(y[shared]):different.append(str(rel))
 print('backup comparisons',bname,'n',n,'different shared columns',different)
# table source age and point-level wave dependence
v=pd.read_excel('data/ValSample/inters23.xlsx');print('validation age',len(v),v.age.mean())
for sample in ['gp','en']:
 d=pd.read_csv('data/finaldata/dat_'+sample+'_gridall_full.csv');print('wave paired rows',sample,len(d),'unique',d.subject_id.nunique())
 for c in ['phq_sum','gad_sum','baars_sum']:
  x=d[c].values;y=d[c+'_recontact'].values;n=len(x);ind=np.sqrt((np.var(x,ddof=1)+np.var(y,ddof=1))/n);paired=np.std(y-x,ddof=1)/np.sqrt(n);print('wave dependence',sample,c,'Pearson',np.corrcoef(x,y)[0,1],'SE_independent',ind,'SE_paired',paired,'ratio',ind/paired)
# inspect old round-trip completeness and status labels without mutation
for p in Path('data').glob('cfa*/**/*cfa_res.csv'):
 d=pd.read_csv(p)
 if 'n_items' in d and 'config_status' in d:
  x=d[(d.n_items==3)&~d.config_status.isin(['not_testable','nonconverged'])]
  if len(x):print('unexpected three item statuses',p,x.to_dict('records'))
