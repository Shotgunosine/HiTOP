from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import ndtr
from scipy.stats import norm
R=lambda p:pd.read_csv('data/'+p)
# Formula and quantiles: check every stored simulation cutoff against its draws.
a=R('cfa_calibrated_criteria/calibrated_screen.csv');nulls=pd.read_pickle('data/cfa_calibrated_criteria/dmi_null_draws.pkl');errors=[]
for r in a.itertuples():
 x=nulls[(r.pair,r.scale,r.level)];x=x[~np.isnan(x).any(axis=1)]
 vals=np.r_[np.percentile(x[:,0],[5,1]),np.percentile(x[:,1],[95,99])];saved=[r.dmi_cfi_p05,r.dmi_cfi_p01,r.dmi_rmsea_p95,r.dmi_rmsea_p99]
 if not np.allclose(vals,saved,atol=.00005001) or len(x)!=r.dmi_reps_ok:errors.append((r.pair,r.scale,r.level))
print('DMI cutoffs recomputed from saved nulls',len(a),'mismatches',errors)
# Demonstrate that ordinal loading-only differences change means and RMS curves.
t=np.linspace(-6,6,10001);w=norm.pdf(t);w/=w.sum();tau=np.array([-1.,0.,1.]);e1=ndtr(t[:,None]-tau).sum(1);e2=ndtr(2*t[:,None]-tau).sum(1);w2=norm.pdf(t,loc=1,scale=1);w2/=w2.sum()
print('ordinal loading only at t=1',ndtr(1-tau).sum(),ndtr(2-tau).sum(),'expected bias over N(1,1)',(e2-e1)@w2,'RMS difference over N(0,1)',np.sqrt(((e2-e1)**2)@w))
# Untraceable historical seed-noise statement can be checked from local audit table.
a=pd.read_csv('review_checks/audit/f4f5_seed_noise.csv');print('audit noise shape/columns',a.shape,a.columns.tolist());print(a.head().to_string(index=False))
# Totals and shape claims in crosswalk.
a=R('hitopsr_crosswalk.csv');print('crosswalk columns',a.columns.tolist());print(a.select_dtypes(exclude='number').nunique().to_dict());print(a.iloc[:,0].value_counts().head().to_dict())
# small simulation rates, no rerun of forbidden permutation tests.
for p in Path('review_checks').glob('sim_*.csv'):
 a=pd.read_csv(p);print('small calibration',p,a.shape,a.columns.tolist());print(a.head(1).to_dict('records'))
# SR ICCs independently, all 21.
l=R('cfa_sr_subsets/sr_cfa_res.csv').drop_duplicates('scale').set_index('scale');a=R('cfa_sr_subsets/icc_sr_subsets.csv')
import ast
exec(compile(ast.Module(body=[n for n in ast.parse(Path('review_checks/codex/validation_checks.py').read_text()).body if isinstance(n,ast.FunctionDef) and n.name=='icc'],type_ignores=[]),'validation_checks.py','exec'))
gp=R('finaldata/dat_gp_gridall_full.csv');en=R('finaldata/dat_en_gridall_full.csv');errs=[]
for r in a.itertuples():
 items=l.loc[r.subset,'items'];items=ast.literal_eval(items) if items.startswith('[') or items.startswith('(') else items.split();d={'gp':gp,'en':en,'combined':pd.concat([gp,en])}[r.sample];x=d[items].sum(1);y=d[[i+'_recontact' for i in items]].sum(1);z=icc(np.c_[x,y]);
 if abs(z-r.icc)>.00005001:errs.append((r.subset,r.sample,z,r.icc))
print('SR ICC independently recomputed',len(a),'mismatches',errs)
