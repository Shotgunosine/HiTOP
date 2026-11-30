"""Review check: re-derive the DIF effect sizes of hitop_cfa.effect_size for all 48 cells,
(a) as the repo computes them (group-2 residual variances ignored),
(b) with the fitted group-2 residual variances in the group-2 item curves,
(c) under leave-one-out anchor identification instead of the GLS alpha,
and compare model-implied group-2 mean sum scores against the observed ones."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
from scipy import stats
import hitop_cfa
from hitop_cfa.r_env import ro, localconverter, pandas2ri, set_seeds, silence_r
from hitop_cfa.fit import push_model_to_r
from hitop_cfa.measeq import fit_measeq_level, WU_ESTABROOK_LEVELS, fit_is_converged
from hitop_cfa.scales import OTHER_SCALES, ORIG_ITEMS
silence_r()
GE = dict(WU_ESTABROOK_LEVELS)
fin = 'data/finaldata/'
val = pd.read_csv(fin + 'dat_val.csv'); gp = pd.read_csv(fin + 'dat_gp_grid1st_full.csv'); en = pd.read_csv(fin + 'dat_en_grid1st_full.csv')
datasets = {'val_gp': pd.concat([val, gp]), 'val_en': pd.concat([val, en]), 'gp_en': pd.concat([gp, en])}
tmp = os.environ['TMPDIR'] + '/chk_tmp.csv'
ALL = list(OTHER_SCALES.items()) + list(ORIG_ITEMS.items())
rows = []
for pair, data in datasets.items():
    for scale, formula in (ALL if pair == 'gp_en' else list(ORIG_ITEMS.items())):
        items = formula.split('=~', 1)[1].strip().split(' + ')
        set_seeds(12345)
        push_model_to_r(scale, items, data, tmp)
        fit_measeq_level(items, GE['metric'], r_fit_name='fm')
        if not fit_is_converged('fm'):
            continue
        with localconverter(ro.default_converter + pandas2ri.converter):
            pt = ro.conversion.rpy2py(ro.r('lavaan::parameterTable(fm)'))
            V = np.asarray(ro.r('lavaan::lavInspect(fm, "vcov")'))
        glab = list(ro.r('lavaan::lavInspect(fm, "group.label")'))
        g = lambda op, grp: pt[(pt.op == op) & (pt.group == grp)]
        lam = np.array([g('=~', 1).set_index('rhs').est[i] for i in items])
        nu = np.array([g('~1', 2).set_index('lhs').est[i] for i in items])
        nu_free = np.array([int(g('~1', 2).set_index('lhs').free[i]) - 1 for i in items])
        th2 = np.array([pt[(pt.op == '~~') & (pt.group == 2) & (pt.lhs == i) & (pt.rhs == i)].est.iloc[0] for i in items])
        psi2 = float(pt[(pt.op == '~~') & (pt.group == 2) & (pt.lhs == scale) & (pt.rhs == scale)].est.iloc[0])
        taus = [np.sort(pt[(pt.op == '|') & (pt.group == 1) & (pt.lhs == i)].est.values) for i in items]
        W = V[np.ix_(nu_free, nu_free)]; Winv = np.linalg.pinv(W)
        alpha_gls = float(lam @ Winv @ nu) / float(lam @ Winv @ lam)
        smax = sum(len(t) for t in taus)
        d2 = data[data.whichdata == glab[1]]; d1 = data[data.whichdata == glab[0]]
        lo = min(data[items].min())
        obs2 = float((d2[items] - lo).sum(axis=1).mean()); obs1 = float((d1[items] - lo).sum(axis=1).mean())

        def bias(alpha, use_theta):
            sd2 = np.sqrt(psi2)
            t = np.linspace(min(-4.0, alpha - 4 * sd2), max(4.0, alpha + 4 * sd2), 801)
            w2 = stats.norm.pdf(t, loc=alpha, scale=sd2); w2 /= w2.sum()
            w1 = stats.norm.pdf(t); w1 /= w1.sum()
            d = nu - lam * alpha
            signed = []; e2tot = 0.0; e1tot = 0.0
            for j in range(len(items)):
                s = np.sqrt(th2[j]) if use_theta else 1.0
                e_g2 = stats.norm.cdf((lam[j] * t[:, None] + d[j] - taus[j][None, :]) / s).sum(axis=1)
                e_ref = stats.norm.cdf(lam[j] * t[:, None] - taus[j][None, :]).sum(axis=1)
                signed.append(float((e_g2 - e_ref) @ w2)); e2tot += float(e_g2 @ w2); e1tot += float(e_ref @ w1)
            signed = np.array(signed)
            return signed.sum(), np.abs(signed).sum(), e2tot, e1tot

        net0, gross0, m2_0, m1 = bias(alpha_gls, False)
        net1, gross1, m2_1, _ = bias(alpha_gls, True)
        anchors = [bias(nu[j] / lam[j], False)[0] for j in range(len(items))]
        # pooled-within SD vs total SD (dMACS denominator)
        sd_tot = data[items].std()
        n1, n2 = len(d1), len(d2)
        sd_pw = np.sqrt(((n1 - 1) * d1[items].var() + (n2 - 1) * d2[items].var()) / (n1 + n2 - 2))
        rows.append(dict(pair=pair, scale=scale, k=len(items), smax=smax, ref=glab[0], focal=glab[1],
                         alpha=alpha_gls, psi2=psi2, theta2_min=th2.min(), theta2_max=th2.max(),
                         obs_mean_ref=obs1, model_mean_ref=m1,
                         obs_mean_focal=obs2, model_mean_focal_repo=m2_0, model_mean_focal_theta=m2_1,
                         net_repo_pct=100 * net0 / smax, gross_repo_pct=100 * gross0 / smax,
                         net_theta_pct=100 * net1 / smax, gross_theta_pct=100 * gross1 / smax,
                         net_anchor_min_pct=100 * min(anchors) / smax, net_anchor_max_pct=100 * max(anchors) / smax,
                         sd_ratio_med=float((sd_tot / sd_pw).median()), sd_ratio_max=float((sd_tot / sd_pw).max())))
        print(pair, scale, 'done', flush=True)
out = pd.DataFrame(rows)
out.to_csv(os.path.dirname(os.path.abspath(__file__)) + '/check_dif_out.csv', index=False)
pd.set_option('display.width', 300); pd.set_option('display.max_columns', 50)
print(out.round(3).to_string(index=False))
