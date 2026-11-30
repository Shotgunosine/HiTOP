"""Inspect semTools argument normalization only. NEVER runs permutations."""
import pandas as pd
from hitop_cfa.fit import push_model_to_r
from hitop_cfa.measeq import fit_measeq_level
from hitop_cfa.r_env import ro
x=pd.concat([pd.read_csv('data/finaldata/dat_gp_grid1st_full.csv'),pd.read_csv('data/finaldata/dat_en_grid1st_full.csv')]);items=['hitop280','hitop283','hitop109'];push_model_to_r('probe',items,x,'review_checks/codex/worker_temp.csv');fit_measeq_level(items,None,r_fit_name='worker_probe_fit')
print('Sandbox detectCores:',list(ro.r('parallel::detectCores()')),flush=True)
# The sandbox returns NA. Exercise the actual installed checker with just
# this environmental query replaced by a controlled, ordinary 16-core host.
ro.r("""checker <- getFromNamespace('checkPermArgs','semTools')
body(checker) <- parse(text=gsub('parallel::detectCores()', '16L',
 paste(deparse(body(checker)),collapse='\\n'),fixed=TRUE))[[1]]""")
ro.r('set.seed(12345)')
for workers in [1,2,9999]:
 result=ro.r(f'''local({{
 args <- list(nPermute=1000L,modelType="mgcfa",con=worker_probe_fit,
 uncon=NULL,null=NULL,param=NULL,freeParam=NULL,covariates=NULL,AFIs=NULL,
 moreAFIs=NULL,maxSparse=10L,maxNonconv=10L,showProgress=TRUE,warn=-1L,
 parallelType="multicore",ncpus={workers}L,
 cl=NULL,iseed=12345L)
 a <- do.call(checker,args)
 c(requested={workers},detected=16L,actual_ncpus=a$ncpus,
 actual_parallelType=a$parallelType,actual_showProgress=a$showProgress)
 }})''');print(list(result),flush=True)
print('Wrapper appends (requested_ncpus,"none") on return without inspecting these normalized arguments (fit.py:104).')
