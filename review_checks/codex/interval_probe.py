"""Coverage diagnostic for median-anchor parameter-draw intervals; no R/permutations."""
import ast
from pathlib import Path
import numpy as np
from scipy import stats
module=ast.parse(Path('src/hitop_cfa/effect_size.py').read_text()); ns={'np':np,'stats':stats}
exec(compile(ast.Module(body=[n for n in module.body if isinstance(n,ast.FunctionDef) and n.name=='_bc_interval'],type_ignores=[]),'effect_size.py','exec'),ns)
rng=np.random.default_rng(20261130)
for truth in [np.zeros(3),np.array([0.,0.,1.]),np.array([-2.,0.,2.])]:
 n_outer=4000;n_inner=2000
 g=lambda x:np.sum(x,axis=-1)-3*np.median(x,axis=-1)
 target=g(truth);counts=np.zeros(2);lens=np.zeros(2)
 for k in range(n_outer):
  observed=truth+rng.normal(size=3);point=g(observed);sims=g(observed+rng.normal(size=(n_inner,3)))
  intervals=[np.percentile(sims,[2.5,97.5]),ns['_bc_interval'](sims,point,2.5,97.5)]
  for j,(lo,hi) in enumerate(intervals):counts[j]+=lo<=target<=hi;lens[j]+=hi-lo
 print('truth',truth,'target',target,'coverage percentile/BC',counts/n_outer,'mean width',lens/n_outer,'MCSE<=',.5/np.sqrt(n_outer))
