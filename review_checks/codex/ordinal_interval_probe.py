"""Coverage under Gaussian intercept estimates, exact ordinal expected-score net bias.
All nuisance parameters known: lambda=theta=psi=1; thresholds -1,0,1.
No model fitting, permutation code, or data writes outside this review.
"""
import ast
from pathlib import Path
import numpy as np
from scipy import stats
from scipy.special import ndtr
m=ast.parse(Path('src/hitop_cfa/effect_size.py').read_text());ns={'np':np,'stats':stats};exec(compile(ast.Module(body=[n for n in m.body if isinstance(n,ast.FunctionDef) and n.name=='_bc_interval'],type_ignores=[]),'effect_size.py','exec'),ns)
rng=np.random.default_rng(20261130);thresholds=np.array([-1.,0.,1.]);sd=np.sqrt(2.)
def g(nu):
 alpha=np.median(nu,axis=-1)
 return ndtr((nu[...,None]-thresholds)/sd).sum(axis=(-1,-2))-3*ndtr((alpha[...,None]-thresholds)/sd).sum(axis=-1)
for truth,se in [(np.array([0.,0.,.3]),.3),(np.array([-.6,0.,.6]),.3),(np.array([0.,0.,0.]),.3)]:
 target=g(truth);counts=np.zeros(2);N=2500;B=1500
 for k in range(N):
  x=truth+se*rng.normal(size=3);point=g(x);draws=g(x+se*rng.normal(size=(B,3)))
  for j,(lo,hi) in enumerate([np.percentile(draws,[2.5,97.5]),ns['_bc_interval'](draws,point,2.5,97.5)]):counts[j]+=lo<=target<=hi
 print('nu',truth,'SE',se,'true net bias',target,'coverage percentile/BC',counts/N,'outer',N,'inner',B,flush=True)
