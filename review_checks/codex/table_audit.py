"""Read-only independent table audit. Run from repository root."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
pd.set_option('display.max_rows',250);pd.set_option('display.max_columns',30);pd.set_option('display.width',240)
def read(p):return pd.read_csv('data/'+p)
def show(name,x):print('\n###',name,'\n',x.to_string(index=False) if isinstance(x,pd.DataFrame) else x)
# Independent ladder reader, including the saturated-model convention.
levels=['configural','thresholds','metric','scalar','strict']; pcs=['pconfig','pthresholds','pmetric','pscalar','pstrict']
def fail(r):
 if r.get('config_status') in ['fail','nonconverged']:return 'configural'
 for l,p in zip(levels,pcs):
  if l=='configural' and r.get('config_status') in ['rescued','not_testable','assumed']:continue
  if pd.isna(r[p]) or float(r[p])<.05:return l
 return 'passes strict'
for d in ['cfa','cfa_gp_en','cfa_en_val','cfa_gp_val','cfa_other_gp_en','cfa_other_gp1_gp2','cfa_other_en1_en2','cfa_other_gp1_en2','cfa_other_gp2_en1','cfa_sr_subsets']:
 f=Path('data',d,'sr_cfa_res.csv' if d=='cfa_sr_subsets' else 'orig_cfa_res.csv');a=pd.read_csv(f);a['fail']=a.apply(fail,axis=1);show(d,a[['scale','pair','fail']]);
for d in ['cfa','cfa_gp_en','cfa_en_val','cfa_gp_val','cfa_other_gp_en']:
 a=pd.read_pickle(Path('data',d,'stepwise_scalar.pkl'));a['n']=a.item_nos.map(lambda x:len(x) if isinstance(x,list) else 0);show(d+' cores',a[['scale','core_level','n']])
show('inventory',read('core_effects/core_inventory.csv'))
for d,s,p in [('effect_sizes','pairwise_dif_summary.csv','gp_pairwise_dif_per_item.csv'),('core_effects','dif_cores_summary.csv','dif_cores_per_item.csv'),('cfa_sr_subsets','sr_dif_summary.csv','sr_dif_per_item.csv')]:
 a=read(d+'/'+s);b=read(d+'/'+p)
 show(d+' DIF',dict(rows=len(a),items=len(b),pairs=a.pair.value_counts().to_dict(),flags=a[['net_ci_excl0','net_median_ci_excl0','net_ci_bc_excl0','net_median_ci_bc_excl0','n_items_ci_excl0','n_items_ci_excl0_median','n_items_ci_bc_excl0','n_items_ci_bc_excl0_median']].sum().to_dict(),gross_median=a.gross_bias_pct.median(),gross_max=a.gross_bias_pct.max(),max_dmacs=a.max_dMACS.max(),theta_min=a.theta2_min.min(),theta_max=a.theta2_max.max(),max_mean_miss=a[['mean_miss_g1','mean_miss_g2']].abs().max().to_dict(),anchors_span_zero=int(((a.net_anchor_min_pct<=0)&(a.net_anchor_max_pct>=0)).sum()),anchor_width=(a.net_anchor_max_pct-a.net_anchor_min_pct).median()))
 show(d+' flagged nets',a.loc[a.net_ci_excl0|a.net_median_ci_excl0|a.net_ci_bc_excl0|a.net_median_ci_bc_excl0,['scale','pair','net_bias_pts','net_lo','net_hi','net_bc_lo','net_bc_hi','net_median_pts','net_median_lo','net_median_hi','net_median_bc_lo','net_median_bc_hi']]);
 if d=='effect_sizes':show('DIF highlighted cells',a.loc[a.scale.isin(['phq_sum','situational_phobia','appetite_gain','social_anxiety']),:]);show('PHQ items',b[b.scale=='phq_sum']);show('overlapping item flags',int((((b.signed_lo>0)|(b.signed_hi<0))&((b.signed_median_lo>0)|(b.signed_median_hi<0))).sum()))
show('matched DIF',read('core_effects/dif_full_vs_core.csv')[['core_set','scale','pair','gross_pct_core','gross_pct_full']])
a=read('core_effects/dif_full_vs_core.csv').dropna(subset=['gross_pct_full']);v=a.gross_pct_core-a.gross_pct_full;show('matched DIF summary',dict(n=len(v),mean=v.mean(),down=int((v<0).sum()),same=int((v==0).sum()),up=int((v>0).sum())))
a=read('core_effects/scalar_core_residual_bias.csv');show('scalar residual all',a);show('scalar residual summary',a.describe().to_string())
for f in ['effect_sizes/configural_efa_summary.csv','effect_sizes/dimensionality_effect_sizes.csv','core_effects/dimensionality_cores.csv','practical_significance/dimensionality_all_scales.csv','cfa_sr_subsets/sr_dimensionality.csv']:
 a=read(f);show(f,a)
for cs in ['full_scale','gp_en','triple','en_val']:
 a=read('core_effects/convdiv_'+cs+'.csv');show('validity '+cs,a[['hypothesis','statistic','p_value','ci_lower','ci_upper','supported','n','perm_null_mean','perm_null_sd','half_sample_sd']]);
 # independently recompute every saved divergent p and interval
 p=pd.read_pickle('data/core_effects/divergent_perm_res_'+cs+'.pkl');s=pd.read_pickle('data/core_effects/divergent_subsample_res_'+cs+'.pkl')
 for _,r in a[a.test_type=='permutation'].iterrows():pass
 for h in ['d1','d2','d3','d4','d5','exd4','exd5']:
  row=a[a.hypothesis==h.upper() if not h.startswith('ex') else a.hypothesis==h].iloc[0];x=p[h].values;obs=x[0];q=min(1.,2*min(np.mean(x>=obs),np.mean(x<=obs)));ci=obs+np.percentile(s[h]-s[h].mean(),[2.5,97.5]);assert np.allclose([obs,q,*ci],[row.statistic,row.p_value,row.ci_lower,row.ci_upper])
 show('AUC '+cs,read('core_effects/convdiv_auc_'+cs+'.csv'))
show('enriched PHQ fallback',read('core_effects/convdiv_enriched_only_phq.csv'))
for cs in ['full_scale','gp_en']:show('PNA sensitivity '+cs,read('core_effects/convdiv_'+cs+'_pna_three_valued.csv'))
for sample in ['combined','gp','en']:
 show('ICC '+sample,read('icc/result_ICC_origscales_'+sample+'.csv')[['Measure','ICC','lci','uci']]);show('core ICC '+sample,read('icc/result_ICC_invariantonly_'+sample+'.csv')[['Measure','ICC']])
show('gap ICC',read('icc/result_ICC_origscales_by_retest_gap.csv')[['sample','max_days','n','Measure','ICC']])
show('SR ICC',read('cfa_sr_subsets/icc_sr_subsets.csv'))
show('calibrated summary',read('cfa_calibrated_criteria/summary_vs_permutation.csv'));a=read('cfa_calibrated_criteria/calibrated_screen.csv');show('calibration convergence',a.dmi_reps_ok.value_counts());show('calibrated highlighted',a[(a.scale=='appetite_loss')&(a.pair=='gp_en')]);
a=read('practical_significance/cells_effects_and_rules.csv');show('all-cell effects',a[['gross_bias_pct','gross_median_pct','max_dMACS','max_dMACS_median']].describe());show('rule effects',read('practical_significance/effects_by_rule_flag.csv'));show('rank correlations',read('practical_significance/spearman_severity_vs_effect.csv'));show('dMACS threshold counts',(a[['max_dMACS','max_dMACS_median']]>=.2).sum())
for f in ['sample_summary','floor_gaps']:show('distributions '+f,read('item_distributions/'+f+'.csv'))
for f in ['hitopsr_crosswalk.csv','hitopsr_crosswalk_scales.csv']:show(f,read(f))
for p in Path('data/cfa').glob('exhaustive_progress*.pkl'):
 a=pd.read_pickle(p);show(str(p),{k:v for k,v in a.items() if k not in ['tested','successes']});show('progress evidence',dict(tested=len(a['tested']),successes=list(a['successes']),statuses=pd.Series([r['status'] for r in a['tested'].values()]).value_counts().to_dict()))
