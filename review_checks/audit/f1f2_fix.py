"""Audit of F1/F2 and of the PROPOSED FIX. Scratch re-implementation of hitop_cfa.effect_size.dif_effect_sizes
with (a) a 'repo' mode that must reproduce the saved tables, (b) the proposed theta2 fix, (c) alternative
anchoring rules for alpha, all with CIs from the same parameter draws the repo uses."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
from scipy import stats
from hitop_cfa.r_env import ro, localconverter, pandas2ri, set_seeds, silence_r
from hitop_cfa.fit import push_model_to_r
from hitop_cfa.measeq import fit_measeq_level, WU_ESTABROOK_LEVELS, fit_is_converged
from hitop_cfa.scales import ORIG_ITEMS, OTHER_SCALES
from hitop_cfa.effect_size import dif_effect_sizes
silence_r()
GE = dict(WU_ESTABROOK_LEVELS)
OUT = sys.argv[1]
fin = 'data/finaldata/'
val = pd.read_csv(fin + 'dat_val.csv'); gp = pd.read_csv(fin + 'dat_gp_grid1st_full.csv'); en = pd.read_csv(fin + 'dat_en_grid1st_full.csv')
gp_all = pd.read_csv(fin + 'dat_gp_gridall_full.csv'); en_all = pd.read_csv(fin + 'dat_en_gridall_full.csv')
FORM = {**ORIG_ITEMS, **OTHER_SCALES}
items_of = lambda s: FORM[s].split('=~', 1)[1].strip().split(' + ')
_other = [i for f in OTHER_SCALES.values() for i in f.split('=~', 1)[1].strip().split(' + ')]
def wave(df, w, label):
    o = df[_other].copy() if w == 1 else df[[f'{i}_recontact' for i in _other]].copy()
    o.columns = _other; o['whichdata'] = label; return o
PAIR = {'val_gp': pd.concat([val, gp]), 'val_en': pd.concat([val, en]), 'gp_en': pd.concat([gp, en]),
        'gp1_gp2': pd.concat([wave(gp_all, 1, 'gp_t1'), wave(gp_all, 2, 'gp_t2')]),
        'en1_en2': pd.concat([wave(en_all, 1, 'en_t1'), wave(en_all, 2, 'en_t2')]),
        'gp1_en2': pd.concat([wave(gp_all, 1, 'gp_t1'), wave(en_all, 2, 'en_t2')]),
        'gp2_en1': pd.concat([wave(gp_all, 2, 'gp_t2'), wave(en_all, 1, 'en_t1')])}
tmp = os.environ['TMPDIR'] + '/audit_f1f2.csv'

def analyse(scale, pair, n_draws=1000, seed=12345, grid_points=401):
    items = items_of(scale); data = PAIR[pair]
    set_seeds(seed)
    push_model_to_r(scale, items, data, tmp)
    fit_measeq_level(items, GE['metric'], r_fit_name='fit_metric_es')
    if not fit_is_converged('fit_metric_es'):
        return None
    glab = list(ro.r('lavaan::lavInspect(fit_metric_es, "group.label")'))
    with localconverter(ro.default_converter + pandas2ri.converter):
        pt = ro.conversion.rpy2py(ro.r('lavaan::parameterTable(fit_metric_es)'))
        V = np.asarray(ro.r('lavaan::lavInspect(fit_metric_es, "vcov")'))
    theta = np.asarray(ro.r('lavaan::coef(fit_metric_es)'))
    fi = lambda rows: (rows.free.values - 1).astype(int)
    lam_ix = np.array([int(fi(pt[(pt.op == '=~') & (pt.rhs == i) & (pt.group == 1)])[0]) for i in items])
    thr_ix = [fi(pt[(pt.op == '|') & (pt.lhs == i) & (pt.group == 1)].sort_values('rhs')) for i in items]
    nu_ix = np.array([int(fi(pt[(pt.op == '~1') & (pt.lhs == i) & (pt.group == 2)])[0]) for i in items])
    th2_ix = np.array([int(fi(pt[(pt.op == '~~') & (pt.lhs == i) & (pt.rhs == i) & (pt.group == 2)])[0]) for i in items])
    psi_ix = int(fi(pt[(pt.op == '~~') & (pt.lhs == scale) & (pt.rhs == scale) & (pt.group == 2)])[0])
    W = V[np.ix_(nu_ix, nu_ix)]
    try: Winv = np.linalg.inv(W)
    except np.linalg.LinAlgError: Winv = np.linalg.pinv(W)
    d1, d2 = data[data.whichdata == glab[0]], data[data.whichdata == glab[1]]
    sd_tot = np.array([float(data[i].std()) for i in items])
    n1, n2 = len(d1), len(d2)
    sd_pw = np.array([np.sqrt(((n1 - 1) * d1[i].var() + (n2 - 1) * d2[i].var()) / (n1 + n2 - 2)) for i in items])
    smax = float(sum(len(t) for t in thr_ix))
    lo = int(min(data[items].min()))
    obs1 = float((d1[items] - lo).sum(axis=1).mean()); obs2 = float((d2[items] - lo).sum(axis=1).mean())
    k = len(items)

    def compute(vec, mode, use_theta):
        lam = vec[lam_ix]; nu = vec[nu_ix]; psi2 = max(float(vec[psi_ix]), 1e-4)
        th2 = np.maximum(vec[th2_ix], 1e-4) if use_theta else np.ones(k)
        if mode == 'gls': alpha = float(lam @ Winv @ nu) / float(lam @ Winv @ lam)
        elif mode == 'median': alpha = float(np.median(nu / lam))
        else: alpha = float(nu[mode] / lam[mode])          # single-item anchor
        d = nu - lam * alpha
        sd2 = np.sqrt(psi2)
        t = np.linspace(min(-4.0, alpha - 4 * sd2), max(4.0, alpha + 4 * sd2), grid_points)
        w2 = stats.norm.pdf(t, loc=alpha, scale=sd2); w2 = w2 / w2.sum()
        w1 = stats.norm.pdf(t); w1 = w1 / w1.sum()
        signed = np.empty(k); rms = np.empty(k); m2 = 0.0; m1 = 0.0; e_inv_sum = np.zeros_like(t)
        for j in range(k):
            taus = vec[thr_ix[j]]
            e_dif = stats.norm.cdf((lam[j] * t[:, None] + d[j] - taus[None, :]) / np.sqrt(th2[j])).sum(axis=1)
            e_inv = stats.norm.cdf(lam[j] * t[:, None] - taus[None, :]).sum(axis=1)
            e_inv_sum += e_inv
            diff = e_dif - e_inv
            signed[j] = float(diff @ w2); rms[j] = float(np.sqrt((diff ** 2) @ w2))
            m2 += float(e_dif @ w2); m1 += float(e_inv @ w1)
        return dict(alpha=alpha, d=d, signed=signed, rms=rms, net=float(signed.sum()), gross=float(np.abs(signed).sum()),
                    m1=m1, m2=m2, real_gap=float(e_inv_sum @ w2 - e_inv_sum @ w1))

    rng = np.random.default_rng(seed)       # identical draw scheme to the repo
    try: draws = rng.multivariate_normal(theta, V, size=n_draws, method='cholesky'); how = 'cholesky'
    except np.linalg.LinAlgError:
        evals, evecs = np.linalg.eigh((V + V.T) / 2); evals = np.clip(evals, 0, None)
        draws = (rng.standard_normal((n_draws, len(theta))) * np.sqrt(evals)) @ evecs.T + theta; how = 'eigh'
    pct = lambda v: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))
    res = dict(scale=scale, pair=pair, k=k, smax=smax, ref=glab[0], focal=glab[1], obs1=obs1, obs2=obs2, draw_method=how,
               th2_min=float(theta[th2_ix].min()), th2_max=float(theta[th2_ix].max()),
               sdratio_med=float(np.median(sd_tot / sd_pw)), sdratio_max=float((sd_tot / sd_pw).max()))
    item_rows = []
    for tag, mode, use_theta in [('repo', 'gls', False), ('fix', 'gls', True), ('fixmed', 'median', True)]:
        p = compute(theta, mode, use_theta); sims = [compute(v, mode, use_theta) for v in draws]
        net_ci = pct([s['net'] for s in sims]); gross_ci = pct([s['gross'] for s in sims])
        res.update({f'{tag}_alpha': p['alpha'], f'{tag}_net': p['net'], f'{tag}_net_lo': net_ci[0], f'{tag}_net_hi': net_ci[1],
                    f'{tag}_gross': p['gross'], f'{tag}_gross_lo': gross_ci[0], f'{tag}_gross_hi': gross_ci[1],
                    f'{tag}_m1': p['m1'], f'{tag}_m2': p['m2'], f'{tag}_real_gap': p['real_gap'],
                    f'{tag}_maxdmacs_totsd': float((p['rms'] / sd_tot).max()), f'{tag}_maxdmacs_pwsd': float((p['rms'] / sd_pw).max())})
        for j, it in enumerate(items):
            dci = pct([s['d'][j] for s in sims]); sci = pct([s['signed'][j] for s in sims])
            item_rows.append(dict(scale=scale, pair=pair, item=it, tag=tag, d=p['d'][j], d_lo=dci[0], d_hi=dci[1],
                                  signed=p['signed'][j], s_lo=sci[0], s_hi=sci[1],
                                  dmacs_tot=p['rms'][j] / sd_tot[j], dmacs_pw=p['rms'][j] / sd_pw[j]))
    # leave-one-out single-item anchors (with theta2): envelope of net and gross, point and per-draw
    anc_pt = [compute(theta, j, True) for j in range(k)]
    res['anc_net_min'] = min(a['net'] for a in anc_pt); res['anc_net_max'] = max(a['net'] for a in anc_pt)
    res['anc_gross_min'] = min(a['gross'] for a in anc_pt); res['anc_gross_max'] = max(a['gross'] for a in anc_pt)
    sub = draws[:300]
    anc_s = np.array([[compute(v, j, True)['net'] for j in range(k)] for v in sub])
    res['anc_net_min_lo'] = float(np.percentile(anc_s.min(axis=1), 2.5)); res['anc_net_max_hi'] = float(np.percentile(anc_s.max(axis=1), 97.5))
    return res, item_rows

if __name__ == '__main__':
    cells = [(s, p) for p in ['val_gp', 'val_en'] for s in ORIG_ITEMS] + [(s, 'gp_en') for s in list(OTHER_SCALES) + list(ORIG_ITEMS)]
    summ = pd.read_csv('data/effect_sizes/pairwise_dif_summary.csv')
    wave_cells = [(r.scale, r.pair) for r in summ.itertuples() if r.pair not in ('val_gp', 'val_en', 'gp_en')]
    rows, irows = [], []
    for s, p in cells + wave_cells:
        t0 = time.time(); out = analyse(s, p)
        if out is None: print(s, p, 'NONCONVERGED', flush=True); continue
        rows.append(out[0]); irows += out[1]
        print(f'{p} {s} done {time.time() - t0:.1f}s', flush=True)
        pd.DataFrame(rows).to_csv(OUT + '/f1f2_cells.csv', index=False); pd.DataFrame(irows).to_csv(OUT + '/f1f2_items.csv', index=False)
    # direct call of the repo function on three cells to prove the 'repo' mode is the repo
    for s, p in [('situational_phobia', 'val_gp'), ('phq_sum', 'gp_en'), ('well_being', 'val_gp')]:
        pi, sm = dif_effect_sizes(s, items_of(s), PAIR[p], tmp)
        print('REPO FUNCTION', s, p, 'net', round(sm['net_sum_bias_points'], 4), 'ci', np.round(sm['net_ci'], 4), 'gross', round(sm['gross_abs_bias_points'], 4), 'maxdMACS', round(pi.dMACS.max(), 4))
