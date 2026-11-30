"""Reproduce the PHQ draw median from model_checks.py's saved parameter fit."""
import ast
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
m=ast.parse(Path('src/hitop_cfa/effect_size.py').read_text());ns={'np':np,'stats':stats}
exec(compile(ast.Module(body=[n for n in m.body if isinstance(n,ast.FunctionDef) and n.name in ['_draw_params','_curves_given_alpha']],type_ignores=[]),'effect_size.py','exec'),ns)
p=pd.read_csv('review_checks/codex/phq_sum_parameter_table.csv');a=np.load('review_checks/codex/phq_sum_params.npz');V=a['V'];theta=a['theta'];items=['phq_'+str(i) for i in range(1,9)]
def ix(op,lhs=None,rhs=None,group=2):
 s=p[(p.op==op)&(p.group==group)]
 if lhs:s=s[s.lhs==lhs]
 if rhs:s=s[s.rhs==rhs]
 return (s.free.astype(int)-1).values
li=np.concatenate([ix('=~',rhs=i,group=1) for i in items]);ni=np.concatenate([ix('~1',lhs=i) for i in items]);ti=np.concatenate([ix('~~',lhs=i,rhs=i) for i in items]);taus=[ix('|',lhs=i,group=1) for i in items];pi=ix('~~',lhs='phq_sum',rhs='phq_sum')[0];wi=np.linalg.inv(V[np.ix_(ni,ni)])
vals=[]
for v in ns['_draw_params'](theta,V,1000,12345):
 l=v[li];nu=v[ni];alpha=(l@wi@nu)/(l@wi@l)
 vals.append(ns['_curves_given_alpha'](l,nu,np.clip(v[ti],1e-3,None),[v[j] for j in taus],max(v[pi],1e-4),alpha,np.ones(8),401)['net'])
print('Median net draw =',np.median(vals),'; share below point .304 =',np.mean(np.array(vals)<.304))
