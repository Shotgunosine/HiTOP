from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats
R=lambda p:pd.read_csv('data/'+p)
pd.set_option('display.width',220);pd.set_option('display.max_rows',150)
for sample in ['combined','gp','en']:
 f=R('icc/result_ICC_origscales_'+sample+'.csv').set_index('Measure').ICC;c=R('icc/result_ICC_invariantonly_'+sample+'.csv')
 for suffix in ['__invcore','__3way_invcore','__enval_invcore']:
  a=c[c.Measure.str.startswith('hitop_')&c.Measure.str.endswith(suffix)]; loss=np.array([f[r.Measure.removesuffix(suffix)]-r.ICC for r in a.itertuples()]);print('ICC loss',sample,suffix,'n',len(a),'max/median',loss.max(),np.median(loss),'range',a.ICC.min(),a.ICC.max())
 if sample!='combined':
  a=R('icc/result_ICC_origscales_by_retest_gap.csv');print('gap groups',a.groupby(['sample','max_days']).n.first().to_dict())
  for days in [7,14]:
   v=a[(a['sample']==sample)&(a.max_days==str(days))].set_index('Measure').ICC-f;print('gap change',sample,days,v.min(),v.max(),v.median())
for name in ['gp','en']:
 a=R('finaldata/dat_'+name+'_grid1st_full.csv');b=R('finaldata/dat_'+name+'_gridall_full.csv');print('demographics',name,len(a),len(b),'age',2023-a.birthyr.mean(),'means',a.filter(regex='^hitop_sum$|^phq_sum$').mean().to_dict());print('dates',[x for x in b if 'date' in x or 'time' in x or 'gap' in x])
print('validation age not in saved finaldata')
a=R('effect_sizes/dimensionality_effect_sizes.csv');v=a[a.converged];u=v[v.omega_h.between(.7,.86)];print('dimension n moderate',len(u),'ranges',u[['omega_h','attenuation','n_inflation','attenuation_vs_unidim','n_inflation_vs_unidim']].agg(['min','max']).to_dict())
print('nonconverged',a[~a.converged][['scale','pair','group']].to_string(index=False))
a=R('core_effects/dimensionality_cores.csv');print('core dimension reasons',a.reason.value_counts().to_dict())
a=R('core_effects/scalar_core_residual_bias.csv').merge(R('core_effects/dif_cores_summary.csv')[['core_set','scale','pair','passes_strict','gross_bias_pct']],on=['core_set','scale','pair']);print('scalar residual strict groups',a.groupby('passes_strict').resid_only_gross_pct.agg(['size','median','max']).to_string());print('metric same scalar rows',a.gross_bias_pct.median(),a.gross_bias_pct.max());print('scalar flags',a[(a.resid_only_net_lo>0)|(a.resid_only_net_hi<0)][['core_set','scale','pair']].to_string(index=False))
# Recompute every rule summary directly from 192 transitions.
a=R('cfa_calibrated_criteria/calibrated_screen.csv');levels=['thresholds','metric','scalar','strict'];rules={'conv':(a.delta_cfi<-.01)|(a.delta_rmsea>.015),'lrt':a.p_lrt<.05,'rmsea_d_05':a.rmsea_d>.05,'rmsea_d_08':a.rmsea_d>.08,'dmi05':(a.delta_cfi<a.dmi_cfi_p05)|(a.delta_rmsea>a.dmi_rmsea_p95),'dmi05_cfi':a.delta_cfi<a.dmi_cfi_p05,'dmi05_rmsea':a.delta_rmsea>a.dmi_rmsea_p95,'dmi01':(a.delta_cfi<a.dmi_cfi_p01)|(a.delta_rmsea>a.dmi_rmsea_p99)}
v=R('cfa_calibrated_criteria/verdicts_by_method.csv').set_index(['pair','scale']);
for name,flag in rules.items():
 failures=a[flag].copy();failures['rank']=failures.level.map({l:i for i,l in enumerate(levels)});first=failures.sort_values('rank').drop_duplicates(['pair','scale']).set_index(['pair','scale']).level;expected=first.reindex(v.index).fillna('pass');bad=expected!=v[name];print('rounded-value verdict diagnostic (see REVIEW for DMI equality)' ,name,int(bad.sum()));
 if bad.any():print(pd.DataFrame({'raw':expected[bad],'saved':v.loc[bad,name]}))
# ranks independently from raw tables, compare to summary values.
e=R('practical_significance/dif_all_cells.csv');a['dmi_cfi_margin']=a.delta_cfi-a.dmi_cfi_p05;a['dmi_rmsea_margin']=a.delta_rmsea-a.dmi_rmsea_p95;a['lrt_logp']=-np.log10(a.p_lrt.clip(lower=1e-12));p=pd.concat([R('cfa/orig_cfa_res.csv'),R('cfa_other_gp_en/orig_cfa_res.csv')]);p['pair']=p.pair.map({'V_GP':'val_gp','V_EN':'val_en','GP_EN':'gp_en'});p=p.melt(id_vars=['pair','scale'],value_vars=['pthresholds','pmetric','pscalar','pstrict'],var_name='level',value_name='perm_p');p['level']=p.level.str[1:];t=a.merge(p,on=['pair','scale','level']).dropna(subset=['perm_p']);t['perm_logp']=-np.log10(t.perm_p.clip(lower=1/1001));keys=['pair','scale'];same=t[keys].drop_duplicates();agg={'delta_cfi':'min','delta_rmsea':'max','rmsea_d':'max','lrt_logp':'max','dmi_cfi_margin':'min','dmi_rmsea_margin':'max'};sev=[('all four transitions (no permutation row possible)',a.groupby(keys).agg(agg).reset_index()),('all four transitions, like-for-like cells only',a.merge(same,on=keys).groupby(keys).agg(agg).reset_index()),('like-for-like (transitions the permutation ladder tested)',t.groupby(keys).agg({**agg,'perm_logp':'max'}).reset_index())];print('tested cells',len(same),'zero-floor cells',t[t.perm_p==0][keys].drop_duplicates().shape[0]);s=R('practical_significance/spearman_severity_vs_effect.csv');names={'conventional: -min dCFI':('delta_cfi',-1),'conventional: max dRMSEA':('delta_rmsea',1),'LRT: -log10 min p':('lrt_logp',1),'RMSEA_D: max':('rmsea_d',1),'DMI: -min dCFI margin':('dmi_cfi_margin',-1),'DMI: max dRMSEA margin':('dmi_rmsea_margin',1),'permutation: -log10 min p':('perm_logp',1)};effects={'gross % (balanced)':'gross_bias_pct','gross % (median anchor)':'gross_median_pct','max dMACS (balanced)':'max_dMACS','max dMACS (median anchor)':'max_dMACS_median','|net| % (balanced)':'abs_net_bias_pct','|net| % (median anchor)':'abs_net_median_pct'};errors=[]
for label,se in sev:
 b=e.merge(se,on=keys)
 for name,(col,sign) in names.items():
  if col not in b:continue
  for ef,ec in effects.items():
   rho=round(stats.spearmanr(sign*b[col],b[ec]).statistic,3);saved=s[(s.comparison==label)&(s.severity==name)&(s.effect==ef)].iloc[0].spearman_rho
   if abs(rho-saved)>1e-9:errors.append((label,name,ef,rho,saved))
print('rank recomputation mismatches',errors)
# Exhaustive evidence counts, no refits.
records=[]
for p in Path('data/cfa').glob('exhaustive_progress*.pkl'):
 d=pd.read_pickle(p)
 for items,pairs in d['successes'].items():
  qs=[float(x) for ps in pairs.values() for x in ps[:4] if str(x)!='NA' and pd.notna(x)];testable=[float(x) for ps in pairs.values() for x in ps[(1 if len(items)==3 else 0):4] if str(x)!='NA' and pd.notna(x)];records.append((d['scale'],items,min(qs),min(testable)))
print('success counts',len(records),'p<.1 including config',sum(r[2]<.1 for r in records),'testable only',sum(r[3]<.1 for r in records));print('successes',records)
