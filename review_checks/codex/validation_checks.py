from pathlib import Path
import numpy as np,pandas as pd
from hitop_cfa.convdiv import *
from hitop_cfa.scales import ORIG_ITEMS,OTHER_SCALES
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
out=Path('review_checks/codex');R=lambda p:pd.read_csv('data/'+p)
# ICC ANOVA formula independent of pingouin implementation.
def icc(x):
 n,k=x.shape;grand=x.mean();msr=k*((x.mean(1)-grand)**2).sum()/(n-1);msc=n*((x.mean(0)-grand)**2).sum()/(k-1);mse=((x-x.mean(1)[:,None]-x.mean(0)+grand)**2).sum()/((n-1)*(k-1));return (msr-mse)/(msr+(k-1)*mse+k*(msc-mse)/n)
gp=R('finaldata/dat_gp_gridall_full.csv');en=R('finaldata/dat_en_gridall_full.csv');cores=pd.read_pickle('data/icc/cores.pkl');fails=[];nchecks=0
for sample,dat in [('gp',gp),('en',en),('combined',pd.concat([gp,en]))]:
 dat=dat.copy();add_core_sum_columns([dat],cores)
 for kind in ['origscales','invariantonly']:
  a=R('icc/result_ICC_'+kind+'_'+sample+'.csv')
  for r in a.itertuples():
   value=icc(dat[[r.Measure,r.Measure+'_recontact']].to_numpy());nchecks+=1
   if abs(value-r.ICC)>5.01e-5:fails.append((sample,r.Measure,value,r.ICC))
 a=R('icc/result_ICC_origscales_by_retest_gap.csv')
 for lim in ['7','14','all']:
  sub=dat if lim=='all' else dat[dat.days_between<=int(lim)]
  for r in a[(a['sample']==sample)&(a.max_days==lim)].itertuples():
   value=icc(sub[[r.Measure,r.Measure+'_recontact']].to_numpy());nchecks+=1
   if abs(value-r.ICC)>5.01e-5:fails.append((sample,lim,r.Measure,value,r.ICC))
 print('ICC sample',sample,'n',len(dat),'unique caseids',dat.subject_id.nunique(),'mean hitop',dat.hitop_sum.mean(),flush=True)
 if sample!='combined':print('gap',sample,dat.days_between.describe().to_dict(),'over7',int((dat.days_between>7).sum()),'over14',int((dat.days_between>14).sum()),flush=True)
print('ICC independently recomputed',nchecks,'mismatches',fails,flush=True)
print('between sample ID overlap',len(set(gp.subject_id)&set(en.subject_id)),flush=True)
# Verify scoring, categories, missingness from finaldata.
for sample in ['gp','en']:
 for suffix in ['grid1st_full','gridall_full']:
  dat=R('finaldata/dat_'+sample+'_'+suffix+'.csv');errs=[]
  for scale,formula in {**ORIG_ITEMS,**OTHER_SCALES}.items():
   items=formula.split('=~')[1].strip().split(' + ');col='hitop_'+scale if scale in ORIG_ITEMS else scale
   for wave in ['', '_recontact'] if suffix=='gridall_full' else ['']:
    if not np.array_equal(dat[[i+wave for i in items]].sum(axis=1),dat[col+wave]):errs.append(col+wave)
  print('score reconstruction',sample,suffix,'errors',errs,flush=True)
# Current exclusions + validity stats under all four scorings, read-only.
gp=R('finaldata/dat_gp_grid1st_full.csv');en=R('finaldata/dat_en_grid1st_full.csv')
for cs,folder in [('full_scale',None),('gp_en','cfa_gp_en'),('triple','cfa'),('en_val','cfa_en_val')]:
 d=pd.concat([gp,en],ignore_index=True).copy()
 if folder:
  sw=pd.read_pickle('data/'+folder+'/stepwise_scalar.pkl');rows=[]
  for r in sw.itertuples():
   if isinstance(r.core_level,str):rows.append(dict(scale='hitop_'+r.scale+'__invcore' if len(r.removed_nos)>0 else r.scale,core_level=r.core_level,item_nos=list(r.item_nos),reduced=len(r.removed_nos)>0))
  c=pd.DataFrame(rows);resolution,_=resolve_cores(c);add_core_sum_columns([d],c);add_core_aliases([d],resolution)
 else:
  for s in ALL_HITOP_SCALES:d['hitop_'+s+'__core']=d['hitop_'+s]
 if cs=='gp_en':
  sw=pd.read_pickle('data/cfa_other_gp_en/stepwise_scalar.pkl').set_index('scale');d['phq_sum']=d[list(sw.loc['phq_sum','item_nos'])].sum(axis=1);items=list(sw.loc['baars_inattention_sum','item_nos'])+OTHER_SCALES['baars_hyperactivity_sum'].split('=~')[1].strip().split(' + ')+OTHER_SCALES['baars_impulsivity_sum'].split('=~')[1].strip().split(' + ');d['baars_sum']=d[items].sum(axis=1)
 cols=['hitop_'+s+'__core' for s in HITOP_SUM_SCALES];dep=['hitop_'+s+'__core' for s in DEP_SCALES];anx=['hitop_'+s+'__core' for s in ANX_SCALES]
 conv=check_convergent_hypotheses(d.copy(),cols);saved=R('core_effects/convdiv_'+cs+'.csv').set_index('hypothesis');print('convergent rerun max error',cs,(conv.set_index('hypothesis').statistic-saved.statistic).abs().max(),flush=True)
 d=prepare_divergent_data(d,cols,dep,anx);auc=divergent_auc_table(d);print('AUC rerun max error',cs,np.max(np.abs(auc[['auc_predicted','auc_other']].to_numpy()-R('core_effects/convdiv_auc_'+cs+'.csv')[['auc_predicted','auc_other']].to_numpy())),flush=True)
 from hitop_cfa.convdiv import HYP_ROWSETS,_pna_mask,calc_dhs
 for name,hyps,flags in HYP_ROWSETS:
  sub=d.loc[~_pna_mask(d,flags)];obs=calc_dhs(sub,hyps=hyps,n_seeds=20);print('observed divergent errors',cs,name,{h:obs[h]-saved.loc[h.upper() if not h.startswith('ex') else h,'statistic'] for h in hyps},flush=True)
 if cs=='gp_en':
  # Measure remaining jitter under core scoring, without changing permutations.
  sub=d.loc[~_pna_mask(d,['mood_pna','anxiety_pna'])]
  from hitop_cfa.convdiv import _mi
  for h in ['d4','d5']:
   feat,la,lb=MI_HYPS[h][:3]
   for ns in [1,20]:
    vals=[_mi(sub[feat],sub[la],ns,seed)-_mi(sub[feat],sub[lb],ns,seed) for seed in range(100)]
    print('core seed noise',h,ns,'mean/SD',np.mean(vals),np.std(vals,ddof=1),flush=True)
  p,s,info=run_divergent(d,np.random.default_rng(12345),n_jobs=4)
  result=divergent_results_table(p,s,info);result.to_csv(out/'gp_en_validity_rerun.csv',index=False);print('FULL SEEDED GP_EN RERUN\n',result.to_string(index=False),flush=True)
