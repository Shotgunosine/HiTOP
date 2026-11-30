import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import pandas as pd, numpy as np
from hitop_cfa.r_env import ro, silence_r, set_seeds
from hitop_cfa.fit import push_model_to_r, check_secondary_criteria
from hitop_cfa.measeq import fit_measeq_level, fit_is_converged
silence_r()
fin = 'data/finaldata/'
d = pd.concat([pd.read_csv(fin + 'dat_val.csv'), pd.read_csv(fin + 'dat_gp_grid1st_full.csv')])
tmp = os.environ['TMPDIR'] + '/c3b.csv'
for scale, items in [('anhedonic_depression', ['hitop92', 'hitop157', 'hitop246']), ('well_being', ['hitop9', 'hitop106', 'hitop149']),
                     ('well_being', ['hitop54', 'hitop244', 'hitop250'])]:
    set_seeds(12345)
    push_model_to_r(scale, items, d, tmp)
    fit = fit_measeq_level(items, None, r_fit_name='fit_configural')
    fm = ro.r('lavaan::fitMeasures(fit_configural, c("chisq","df","cfi.robust","tli.robust","rmsea.robust","cfi.scaled","rmsea.scaled"))')
    est = ro.r('pe <- lavaan::parameterEstimates(fit_configural); pe[pe$op=="=~", "est"]')
    print(items, 'converged', fit_is_converged('fit_configural'), '| chisq %.3e df %.0f' % (fm[0], fm[1]),
          '| robust cfi/tli/rmsea', [float(x) for x in fm[2:5]], '| secondary pass', check_secondary_criteria(fit)[0])
    print('   loadings (g1 then g2):', np.round(np.asarray(est), 2).tolist(),
          ' post.check:', bool(ro.r('suppressWarnings(lavaan::lavInspect(fit_configural, "post.check"))')[0]))
