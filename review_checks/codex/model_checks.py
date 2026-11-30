from pathlib import Path
import numpy as np
import pandas as pd
from hitop_cfa.effect_size import dif_effect_sizes,summary_row,scalar_residual_bias
from hitop_cfa.scales import ORIG_ITEMS,OTHER_SCALES
from hitop_cfa.r_env import ro,localconverter,pandas2ri
from hitop_cfa.fit import push_model_to_r,PERMUTE_CALLS,take_permute_usage
from hitop_cfa.measeq import fit_measeq_level,fit_is_converged,fit_df,WU_ESTABROOK_LEVELS
out=Path('review_checks/codex');temp=out/'model_temp.csv'
gp=pd.read_csv('data/finaldata/dat_gp_grid1st_full.csv');en=pd.read_csv('data/finaldata/dat_en_grid1st_full.csv');val=pd.read_csv('data/finaldata/dat_val.csv')
for scale,dat in [('phq_sum',pd.concat([gp,en])),('appetite_loss',pd.concat([gp,en]))]:
 items={**ORIG_ITEMS,**OTHER_SCALES}[scale].split('=~')[1].strip().split(' + ')
 pi,s=dif_effect_sizes(scale,items,dat,temp);print(scale,summary_row(s,pi),flush=True);pi.to_csv(out/(scale+'_rerun_items.csv'),index=False)
 # retain covariance/parameters solely in review directory for diagnostics
 with localconverter(ro.default_converter+pandas2ri.converter):pt=ro.conversion.rpy2py(ro.r('lavaan::parameterTable(fit_metric_es)'))
 theta=np.asarray(ro.r('lavaan::coef(fit_metric_es)'));V=np.asarray(ro.r('lavaan::lavInspect(fit_metric_es,"vcov")'));pt.to_csv(out/(scale+'_parameter_table.csv'),index=False);np.savez(out/(scale+'_params.npz'),theta=theta,V=V)
for pair,dat in [('val_en',pd.concat([val,en])),('gp_en',pd.concat([gp,en]))]:
 items=['hitop160','hitop254','hitop261'];push_model_to_r('insomnia',items,dat,temp);fit_measeq_level(items,None,r_fit_name='fit_probe');print('insomnia',pair,'convergence guarded',fit_is_converged('fit_probe'),'raw',bool(ro.r('lavaan::lavInspect(fit_probe,"converged")')[0]),flush=True)
 if bool(ro.r('lavaan::lavInspect(fit_probe,"converged")')[0]):print('loadings',list(ro.r('lavaan::parameterEstimates(fit_probe)$est[lavaan::parameterEstimates(fit_probe)$op=="=~"]')),flush=True)
items=['hitop16','hitop165','hitop247'];s=scalar_residual_bias('situational_phobia',items,pd.concat([gp,en]),temp);print('scalar residual probe',{k:v for k,v in s.items() if k!='per_item'},flush=True)
# exercise the bookkeeping reducer without executing any permutation code
print('mock usage empty',take_permute_usage());PERMUTE_CALLS.extend([(8,'none'),(4,'half_workers'),(0,'serial')]);print('mock usage mixed',take_permute_usage());print('mock usage reset',take_permute_usage())
