"""Codex finding C1: the within-sample wave comparisons (gp1_gp2, en1_en2) treat
the two visits of the same respondents as independent groups, and semTools
shuffles group labels over all rows.

This script compares, for one scale and cohort, two permutation schemes for the
same test statistics (unscaled DWLS chi-square of the configural model, and the
chi-square difference at each later Wu-Estabrook level, as in permuteMeasEq):

  rows    : labels shuffled over all 2n visit rows (what semTools does)
  within  : for each person, the two visits swap labels with probability 1/2
            (valid under the null that the waves are exchangeable within person)

Usage: python c1_paired_permutation.py <cohort gp|en> <scale> [n_perm]
Writes c1_<cohort>_<scale>.csv next to this file. No saved result is touched.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'src'))
from hitop_cfa.r_env import ro                                  # noqa: E402
from hitop_cfa.fit import push_model_to_r                       # noqa: E402
from hitop_cfa.measeq import WU_ESTABROOK_LEVELS, build_measeq_model  # noqa: E402
from hitop_cfa.scales import OTHER_SCALES                       # noqa: E402

cohort, scale = sys.argv[1], sys.argv[2]
n_perm = int(sys.argv[3]) if len(sys.argv) > 3 else 200
items = OTHER_SCALES[scale].split('=~', 1)[1].strip().split(' + ')
df = pd.read_csv(ROOT / 'data' / 'finaldata' / f'dat_{cohort}_gridall_full.csv')
w1 = df[items].copy()
w2 = df[[f'{i}_recontact' for i in items]].copy()
w2.columns = items
n = len(df)
w1['whichdata'], w2['whichdata'] = 't1', 't2'
pair = pd.concat([w1, w2], ignore_index=True)       # row i and row n+i: same person
tmp = Path(__file__).with_name(f'_c1_tmp_{cohort}_{scale}.csv')
push_model_to_r(scale, items, pair, str(tmp))

levels = [name for name, _ in WU_ESTABROOK_LEVELS]
for name, ge in WU_ESTABROOK_LEVELS:
    build_measeq_model(items, ge, 'theta', 'std.lv', r_syntax_name=f'syn_{name}')
ro.globalenv['items_r'] = ro.StrVector(items)
ro.globalenv['levels_r'] = ro.StrVector(levels)
ro.globalenv['n_person'] = n
ro.r('''
stats_for <- function(lab) {
  d <- rdata; d$whichdata <- lab
  chis <- sapply(levels_r, function(lv) tryCatch({
    f <- lavaan::cfa(get(paste0("syn_", lv)), data = d, group = "whichdata",
                     ordered = items_r, parameterization = "theta",
                     estimator = "WLSMV")
    if (!lavaan::lavInspect(f, "converged")) NA else
      as.numeric(lavaan::fitMeasures(f, "chisq"))
  }, error = function(e) NA, warning = function(w) NA))
  c(chis[1], diff(chis))
}
obs_lab <- as.character(rdata$whichdata)
perm_rows <- function() sample(obs_lab)
perm_within <- function() {
  swap <- rep(runif(n_person) < 0.5, 2)
  ifelse(swap, ifelse(obs_lab == "t1", "t2", "t1"), obs_lab)
}
''')
obs = np.array(ro.r('stats_for(obs_lab)'))
ro.r('set.seed(20261130)')
rows = np.array([np.array(ro.r('stats_for(perm_rows())')) for _ in range(n_perm)])
ro.r('set.seed(20261130)')
within = np.array([np.array(ro.r('stats_for(perm_within())')) for _ in range(n_perm)])

out = []
for j, lv in enumerate(levels):
    for scheme, arr in (('rows', rows), ('within', within)):
        v = arr[:, j]; v = v[~np.isnan(v)]
        out.append(dict(cohort=cohort, scale=scale, level=lv, scheme=scheme,
                        observed=obs[j], n_valid=len(v), null_mean=v.mean(),
                        null_sd=v.std(ddof=1), p=float((v >= obs[j]).mean())))
res = pd.DataFrame(out)
res.to_csv(Path(__file__).with_name(f'c1_{cohort}_{scale}.csv'), index=False)
tmp.unlink(missing_ok=True)
print(res.round(4).to_string(index=False))
