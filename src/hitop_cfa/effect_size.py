"""Effect sizes of measurement non-invariance, with uncertainty.

Quantifies how much a scale's non-invariance distorts observed scores
between two groups, from the Wu-Estabrook METRIC model. In that model the
loadings and thresholds are common, and in group 2 the item intercepts nu,
the item residual variances theta2 and the factor variance psi2 are all
free (group 1: intercepts 0, residual variances 1, factor variance 1; both
latent means 0). Everything below is a function of that single fit.

Item curves (theta parameterization). With t the latent level on the
group-1 scale:

    reference (group-1 measurement):  E1[Y|t] = sum_k Phi(lambda*t - tau_k)
    group 2:  E2[Y|t] = sum_k Phi((lambda*t + d - tau_k) / sqrt(theta2))

where d = nu - lambda*alpha and alpha is the group-2 latent mean on the
group-1 scale. Group-2 curves therefore differ from the reference through
TWO sources: the intercept shift d (the scalar level of the ladder) and
the residual variance theta2 (the strict level). For ordinal items both
change the expected item score at a given latent level, so only strict
invariance equates observed sums. The headline quantities use both
sources; an "intercept-only" variant (theta2 set to 1) is reported beside
them so the two levels can be read separately.

IDENTIFICATION -- read this before interpreting net bias. alpha is NOT a
parameter of the metric model: any alpha reproduces the data identically,
with d absorbing the difference. One assumption has to be added to
separate "real severity gap" from "DIF", and net sum-score bias depends
monotonically on it. Three choices are reported:

- balanced (headline): alpha is the precision-weighted (GLS) projection of
  nu on lambda, using the robust vcov block of nu as weights. This imposes
  lambda' W^-1 d = 0, i.e. it ASSUMES DIF balances out across items, and
  forces net bias toward zero. It is, to first order, the latent mean of
  the scalar model.
- median: alpha = median_i(nu_i / lambda_i). Assumes most items are
  DIF-free. (For a 3-item scale this is simply the middle item.)
- single-item anchors: alpha = nu_j / lambda_j for each item j in turn
  (item j assumed DIF-free). Reported as the min-max range of the point
  estimates: the outer envelope of what the data allow, not a set of
  plausible estimates.

What IS identified: that the items' shifts differ from one another. Which
items carry the DIF, how many, and the sign and size of the net bias are
not identified without one of these assumptions.

Other quantities:

- dMACS (Nye & Drasgow 2011): RMS curve difference over the group-2 latent
  distribution, divided by the pooled within-group item SD.
- CIs: free parameters are simulated from N(theta_hat, V_robust) (lavaan's
  vcov for the WLSMV fit; singular under equality constraints, so an
  eigen-decomposition is used) and every quantity is recomputed per draw.
  The headline intervals are percentile-based. Because the quantities are
  nonlinear in the parameters, the draws are not centred on the point
  estimate (for the median anchor in particular), so bias-corrected (BC)
  percentile intervals are reported beside them for the net and item
  biases (``*_bc_*``); whether an interval excludes zero can depend on
  which is used. Both carry sampling error only, not the identification
  uncertainty above.
- Self-check: the model-implied mean sum score of each group must match
  the observed mean within ``mean_tol`` points. The group-2 implied mean
  does not depend on alpha, so this checks the curves themselves.

Caveat: when configural invariance already fails, the metric model is an
approximation and these are order-of-magnitude quantifications.
"""
import numpy as np
import pandas as pd
from scipy import stats

from .r_env import localconverter, pandas2ri, ro, set_seeds
from .fit import push_model_to_r
from .measeq import WU_ESTABROOK_LEVELS, fit_is_converged, fit_measeq_level

_GE = dict(WU_ESTABROOK_LEVELS)


def _draw_params(theta, V, n_draws, seed):
    """Draws from N(theta, V). V is singular under the equality
    constraints, so draw through its eigen-decomposition (a Cholesky factor
    does not exist)."""
    rng = np.random.default_rng(seed)
    evals, evecs = np.linalg.eigh((V + V.T) / 2)
    evals = np.clip(evals, 0, None)
    return (rng.standard_normal((n_draws, len(theta)))
            * np.sqrt(evals)) @ evecs.T + theta


def _bc_interval(vals, point, lo, hi):
    """Bias-corrected percentile interval (Efron): the percentile levels
    are shifted by twice the normal quantile of the share of draws below
    the point estimate, so the interval is re-centred on the point."""
    vals = np.asarray(vals, dtype=float)
    n = len(vals)
    share = ((vals < point).sum() + 0.5 * (vals == point).sum()) / n
    share = min(max(share, 0.5 / n), 1 - 0.5 / n)
    z0 = stats.norm.ppf(share)
    levels = stats.norm.cdf(2 * z0 + stats.norm.ppf([lo / 100, hi / 100]))
    q = np.percentile(vals, 100 * levels)
    return (float(q[0]), float(q[1]))


def _curves_given_alpha(lam, nu, th2, taus, psi2, alpha, sd_within,
                        grid_points, use_theta2=True):
    """Bias quantities for one parameter vector and one choice of alpha.

    lam, nu, th2 : arrays over items (common loadings; group-2 intercepts
        and residual variances). taus : list of threshold arrays.
    use_theta2 : False sets the group-2 residual SD to 1 (intercept-only
        part of the bias).
    """
    sd2 = np.sqrt(psi2)
    t = np.linspace(min(-4.0, alpha - 4 * sd2), max(4.0, alpha + 4 * sd2),
                    grid_points)
    w2 = stats.norm.pdf(t, loc=alpha, scale=sd2)
    w2 = w2 / w2.sum()
    w1 = stats.norm.pdf(t)
    w1 = w1 / w1.sum()
    d = nu - lam * alpha
    n_items = len(lam)
    signed = np.empty(n_items)
    dmacs = np.empty(n_items)
    e_ref_sum = np.zeros_like(t)
    e_g2_sum = np.zeros_like(t)
    for j in range(n_items):
        s = np.sqrt(th2[j]) if use_theta2 else 1.0
        e_g2 = stats.norm.cdf((lam[j] * t[:, None] + d[j]
                               - taus[j][None, :]) / s).sum(axis=1)
        e_ref = stats.norm.cdf(lam[j] * t[:, None]
                               - taus[j][None, :]).sum(axis=1)
        diff = e_g2 - e_ref
        signed[j] = float(diff @ w2)
        dmacs[j] = float(np.sqrt((diff ** 2) @ w2) / sd_within[j])
        e_ref_sum += e_ref
        e_g2_sum += e_g2
    return dict(alpha=float(alpha), d=d, signed=signed, dmacs=dmacs,
                net=float(signed.sum()), gross=float(np.abs(signed).sum()),
                real_gap=float(e_ref_sum @ w2 - e_ref_sum @ w1),
                mean_g1=float(e_ref_sum @ w1), mean_g2=float(e_g2_sum @ w2))


def dif_effect_sizes(scalename, list_of_items, data_pair, temp_path,
                     parameterization="theta", n_draws=1000, seed=12345,
                     grid_points=401, ci=95.0, mean_tol=0.05):
    """Compute non-invariance effect sizes for one scale on one 2-group
    dataset (``data_pair`` must contain both groups and the 'whichdata'
    column; group 1 = first group encountered, the reference).

    See the module docstring for the model, the two sources of bias and
    the identification assumptions.

    Returns (per_item : pd.DataFrame, summary : dict).

    per_item columns: item, lam, nu2, theta2, d (+ d_lo/d_hi),
    signed_bias (+ signed_lo/signed_hi), dMACS (+ dMACS_lo/dMACS_hi) --
    all under the balanced assumption with both bias sources;
    signed_bias_intercept_only (theta2 set to 1);
    signed_bias_median (+ signed_median_lo/signed_median_hi) and
    dMACS_median under the median anchor.

    summary keys: group_labels, converged, ci_ok, n_draws,
    scale_max_points, psi2, theta2_min, theta2_max;
    balanced anchor: alpha (+ alpha_ci), real_gap_points (+ real_gap_ci),
    net_sum_bias_points (+ net_ci), gross_abs_bias_points (+ gross_ci);
    intercept-only part: net_intercept_only_points (+ _ci),
    gross_intercept_only_points (+ _ci);
    median anchor: alpha_median, real_gap_median_points,
    net_median_points (+ net_median_ci), gross_median_points
    (+ gross_median_ci);
    single-item anchors (point estimates): net_anchor_min_points,
    net_anchor_max_points, net_anchor_min_item, net_anchor_max_item,
    gross_anchor_min_points, gross_anchor_max_points;
    self-check: mean_obs_g1, mean_implied_g1, mean_obs_g2,
    mean_implied_g2.
    Bias-corrected companions of the percentile intervals: per_item
    signed_bc_lo/hi and signed_median_bc_lo/hi; summary net_ci_bc,
    net_intercept_only_ci_bc, net_median_ci_bc.

    Raises RuntimeError if an implied group mean misses the observed one
    by more than ``mean_tol`` points (pass None to disable).
    """
    set_seeds(seed)
    items = list(list_of_items)
    push_model_to_r(scalename, items, data_pair, temp_path)
    fit_measeq_level(items, _GE['metric'],
                     parameterization=parameterization,
                     r_fit_name='fit_metric_es')
    if not fit_is_converged('fit_metric_es'):
        return None, dict(converged=False)
    group_labels = list(ro.r('lavaan::lavInspect(fit_metric_es, "group.label")'))
    with localconverter(ro.default_converter + pandas2ri.converter):
        pt = ro.conversion.rpy2py(ro.r('lavaan::parameterTable(fit_metric_es)'))
        V = np.asarray(ro.r('lavaan::lavInspect(fit_metric_es, "vcov")'))
    theta = np.asarray(ro.r('lavaan::coef(fit_metric_es)'))

    def free_idx(rows):
        # lavaan 'free' is 1-based into coef()/vcov(). Equality-constrained
        # parameters have SEPARATE indices in the two groups (tied by '=='
        # rows) and equal values, so reading the group-1 index is enough.
        fr = rows.free.values
        assert len(fr) > 0 and (fr > 0).all(), 'expected free parameters'
        return (fr - 1).astype(int)

    lam_ix = np.array([int(free_idx(pt[(pt.op == '=~') & (pt.rhs == i)
                                       & (pt.group == 1)])[0])
                       for i in items])
    thr_ix = [free_idx(pt[(pt.op == '|') & (pt.lhs == i)
                          & (pt.group == 1)].sort_values('rhs'))
              for i in items]
    nu_ix = np.array([int(free_idx(pt[(pt.op == '~1') & (pt.lhs == i)
                                      & (pt.group == 2)])[0])
                      for i in items])
    th2_ix = np.array([int(free_idx(pt[(pt.op == '~~') & (pt.lhs == i)
                                       & (pt.rhs == i)
                                       & (pt.group == 2)])[0])
                       for i in items])
    psi_ix = int(free_idx(pt[(pt.op == '~~') & (pt.lhs == scalename)
                             & (pt.rhs == scalename)
                             & (pt.group == 2)])[0])

    W = V[np.ix_(nu_ix, nu_ix)]
    try:
        Winv = np.linalg.inv(W)
    except np.linalg.LinAlgError:
        Winv = np.linalg.pinv(W)

    # observed quantities: pooled WITHIN-group item SD (dMACS denominator)
    # and the mean sum score of each group (self-check)
    g1 = data_pair[data_pair['whichdata'] == group_labels[0]]
    g2 = data_pair[data_pair['whichdata'] == group_labels[1]]
    n1, n2 = len(g1), len(g2)
    sd_within = np.sqrt(((n1 - 1) * g1[items].var().values
                         + (n2 - 1) * g2[items].var().values)
                        / (n1 + n2 - 2))
    base = data_pair[items].min().values      # lowest category code
    n_cats = np.array([len(ix) + 1 for ix in thr_ix])
    assert ((data_pair[items].max().values - base + 1) == n_cats).all(), \
        'observed categories do not match the number of thresholds'
    scale_max = float((n_cats - 1).sum())
    mean_obs_g1 = float((g1[items].values - base).sum(axis=1).mean())
    mean_obs_g2 = float((g2[items].values - base).sum(axis=1).mean())

    def unpack(vec):
        lam = vec[lam_ix]
        nu = vec[nu_ix]
        th2 = np.clip(vec[th2_ix], 1e-3, None)
        psi2 = max(float(vec[psi_ix]), 1e-4)
        taus = [vec[ix] for ix in thr_ix]
        return lam, nu, th2, psi2, taus

    def compute(vec, anchors=False):
        lam, nu, th2, psi2, taus = unpack(vec)
        a_bal = float(lam @ Winv @ nu) / float(lam @ Winv @ lam)
        a_med = float(np.median(nu / lam))
        args = (lam, nu, th2, taus, psi2)
        out = dict(
            psi2=psi2, th2=th2,
            bal=_curves_given_alpha(*args, a_bal, sd_within, grid_points),
            io=_curves_given_alpha(*args, a_bal, sd_within, grid_points,
                                   use_theta2=False),
            med=_curves_given_alpha(*args, a_med, sd_within, grid_points))
        if anchors:
            out['anchors'] = [
                _curves_given_alpha(*args, float(nu[j] / lam[j]), sd_within,
                                    grid_points)
                for j in range(len(items))]
        return out

    point = compute(theta, anchors=True)

    miss1 = point['bal']['mean_g1'] - mean_obs_g1
    miss2 = point['bal']['mean_g2'] - mean_obs_g2
    if mean_tol is not None and max(abs(miss1), abs(miss2)) > mean_tol:
        raise RuntimeError(
            f'{scalename}: model-implied mean sum misses the observed mean '
            f'({group_labels[0]}: {miss1:+.3f}, {group_labels[1]}: '
            f'{miss2:+.3f} points; tolerance {mean_tol}). The item curves '
            f'do not reproduce the data -- do not trust these effect sizes.')

    ci_ok = True
    try:
        draws = _draw_params(theta, V, n_draws, seed)
        sims = [compute(v) for v in draws]
    except Exception:
        ci_ok = False
        sims = []

    lo, hi = (100 - ci) / 2, 100 - (100 - ci) / 2

    def pct(which, key, j=None):
        if not ci_ok:
            return (np.nan, np.nan)
        vals = np.array([s[which][key] if j is None else s[which][key][j]
                         for s in sims])
        return (float(np.percentile(vals, lo)), float(np.percentile(vals, hi)))

    def bc(which, key, j=None):
        # bias-corrected companion of pct(), on the same draws
        if not ci_ok:
            return (np.nan, np.nan)
        vals = np.array([s[which][key] if j is None else s[which][key][j]
                         for s in sims])
        pt = point[which][key] if j is None else point[which][key][j]
        return _bc_interval(vals, float(pt), lo, hi)

    bal, io, med = point['bal'], point['io'], point['med']
    rows = []
    for j, item in enumerate(items):
        d_lo, d_hi = pct('bal', 'd', j)
        s_lo, s_hi = pct('bal', 'signed', j)
        m_lo, m_hi = pct('bal', 'dmacs', j)
        sm_lo, sm_hi = pct('med', 'signed', j)
        sb_lo, sb_hi = bc('bal', 'signed', j)
        smb_lo, smb_hi = bc('med', 'signed', j)
        rows.append(dict(item=item, lam=float(theta[lam_ix[j]]),
                         nu2=float(theta[nu_ix[j]]),
                         theta2=float(point['th2'][j]),
                         d=float(bal['d'][j]), d_lo=d_lo, d_hi=d_hi,
                         signed_bias=float(bal['signed'][j]),
                         signed_lo=s_lo, signed_hi=s_hi,
                         dMACS=float(bal['dmacs'][j]),
                         dMACS_lo=m_lo, dMACS_hi=m_hi,
                         signed_bias_intercept_only=float(io['signed'][j]),
                         signed_bias_median=float(med['signed'][j]),
                         signed_median_lo=sm_lo, signed_median_hi=sm_hi,
                         dMACS_median=float(med['dmacs'][j]),
                         signed_bc_lo=sb_lo, signed_bc_hi=sb_hi,
                         signed_median_bc_lo=smb_lo,
                         signed_median_bc_hi=smb_hi))
    per_item = pd.DataFrame(rows)

    a_net = np.array([a['net'] for a in point['anchors']])
    a_gross = np.array([a['gross'] for a in point['anchors']])
    summary = dict(
        group_labels=group_labels, converged=True, ci_ok=ci_ok,
        n_draws=n_draws, scale_max_points=scale_max,
        psi2=point['psi2'],
        theta2_min=float(point['th2'].min()),
        theta2_max=float(point['th2'].max()),
        # balanced-DIF assumption, both bias sources (headline)
        alpha=bal['alpha'], alpha_ci=pct('bal', 'alpha'),
        real_gap_points=bal['real_gap'], real_gap_ci=pct('bal', 'real_gap'),
        net_sum_bias_points=bal['net'], net_ci=pct('bal', 'net'),
        net_ci_bc=bc('bal', 'net'),
        gross_abs_bias_points=bal['gross'], gross_ci=pct('bal', 'gross'),
        # intercept-only part (group-2 residual variances set to 1)
        net_intercept_only_points=io['net'],
        net_intercept_only_ci=pct('io', 'net'),
        net_intercept_only_ci_bc=bc('io', 'net'),
        gross_intercept_only_points=io['gross'],
        gross_intercept_only_ci=pct('io', 'gross'),
        # median anchor
        alpha_median=med['alpha'],
        real_gap_median_points=med['real_gap'],
        net_median_points=med['net'], net_median_ci=pct('med', 'net'),
        net_median_ci_bc=bc('med', 'net'),
        gross_median_points=med['gross'], gross_median_ci=pct('med', 'gross'),
        # single-item anchors: outer envelope of the point estimates
        net_anchor_min_points=float(a_net.min()),
        net_anchor_max_points=float(a_net.max()),
        net_anchor_min_item=items[int(a_net.argmin())],
        net_anchor_max_item=items[int(a_net.argmax())],
        gross_anchor_min_points=float(a_gross.min()),
        gross_anchor_max_points=float(a_gross.max()),
        # self-check
        mean_obs_g1=mean_obs_g1, mean_implied_g1=bal['mean_g1'],
        mean_obs_g2=mean_obs_g2, mean_implied_g2=bal['mean_g2'])
    return per_item, summary


def summary_row(summary, per_item):
    """Flatten a ``dif_effect_sizes`` result into one table row (points and
    % of scale range), shared by every notebook/script that tabulates
    these effect sizes so the columns stay consistent."""
    s = summary
    smax = s['scale_max_points']
    pc = lambda x: 100 * x / smax

    def excl0(ci_pair):
        return bool(ci_pair[0] > 0 or ci_pair[1] < 0)

    return dict(
        n_items=len(per_item), scale_max=smax,
        theta2_min=round(s['theta2_min'], 3),
        theta2_max=round(s['theta2_max'], 3),
        alpha=round(s['alpha'], 3),
        alpha_lo=round(s['alpha_ci'][0], 3),
        alpha_hi=round(s['alpha_ci'][1], 3),
        real_gap_pts=round(s['real_gap_points'], 2),
        # balanced-DIF assumption (headline; intercept + residual variance)
        net_bias_pts=round(s['net_sum_bias_points'], 3),
        net_lo=round(s['net_ci'][0], 3), net_hi=round(s['net_ci'][1], 3),
        net_ci_excl0=excl0(s['net_ci']),
        gross_bias_pts=round(s['gross_abs_bias_points'], 3),
        gross_lo=round(s['gross_ci'][0], 3),
        gross_hi=round(s['gross_ci'][1], 3),
        net_bias_pct=round(pc(s['net_sum_bias_points']), 2),
        gross_bias_pct=round(pc(s['gross_abs_bias_points']), 2),
        # intercept-only part
        net_intercept_only_pts=round(s['net_intercept_only_points'], 3),
        net_intercept_only_pct=round(pc(s['net_intercept_only_points']), 2),
        gross_intercept_only_pct=round(
            pc(s['gross_intercept_only_points']), 2),
        # median anchor
        alpha_median=round(s['alpha_median'], 3),
        net_median_pts=round(s['net_median_points'], 3),
        net_median_lo=round(s['net_median_ci'][0], 3),
        net_median_hi=round(s['net_median_ci'][1], 3),
        net_median_ci_excl0=excl0(s['net_median_ci']),
        net_median_pct=round(pc(s['net_median_points']), 2),
        gross_median_pct=round(pc(s['gross_median_points']), 2),
        # single-item anchors (outer envelope)
        net_anchor_min_pct=round(pc(s['net_anchor_min_points']), 2),
        net_anchor_max_pct=round(pc(s['net_anchor_max_points']), 2),
        gross_anchor_min_pct=round(pc(s['gross_anchor_min_points']), 2),
        gross_anchor_max_pct=round(pc(s['gross_anchor_max_points']), 2),
        # item-level
        max_dMACS=round(float(per_item.dMACS.max()), 3),
        max_dMACS_item=per_item.loc[per_item.dMACS.idxmax(), 'item'],
        max_dMACS_median=round(float(per_item.dMACS_median.max()), 3),
        n_items_ci_excl0=int(((per_item.signed_lo > 0)
                              | (per_item.signed_hi < 0)).sum()),
        n_items_ci_excl0_median=int(((per_item.signed_median_lo > 0)
                                     | (per_item.signed_median_hi < 0)).sum()),
        mean_miss_g1=round(s['mean_implied_g1'] - s['mean_obs_g1'], 3),
        mean_miss_g2=round(s['mean_implied_g2'] - s['mean_obs_g2'], 3),
        # bias-corrected companions of the percentile intervals
        net_bc_lo=round(s['net_ci_bc'][0], 3),
        net_bc_hi=round(s['net_ci_bc'][1], 3),
        net_ci_bc_excl0=excl0(s['net_ci_bc']),
        net_median_bc_lo=round(s['net_median_ci_bc'][0], 3),
        net_median_bc_hi=round(s['net_median_ci_bc'][1], 3),
        net_median_ci_bc_excl0=excl0(s['net_median_ci_bc']),
        n_items_ci_bc_excl0=int(((per_item.signed_bc_lo > 0)
                                 | (per_item.signed_bc_hi < 0)).sum()),
        n_items_ci_bc_excl0_median=int(
            ((per_item.signed_median_bc_lo > 0)
             | (per_item.signed_median_bc_hi < 0)).sum()))


def scalar_residual_bias(scalename, list_of_items, data_pair, temp_path,
                         parameterization="theta", n_draws=1000, seed=12345,
                         grid_points=401, ci=95.0):
    """Sum-score bias that residual variances ALONE leave in a
    scalar-invariant item set.

    Fits the Wu-Estabrook SCALAR model (common thresholds, loadings and
    intercepts; group-2 latent mean alpha, factor variance psi2 and item
    residual variances theta2 free). With the intercepts invariant the item
    shift d is zero by construction, so the group-2 curve differs from the
    reference only through theta2:

        E2[Y|t] = sum_k Phi((lambda*t - tau_k) / sqrt(theta2))

    and alpha is an identified model parameter here (no anchoring
    assumption is needed). This is the bias a scalar core can still carry
    in observed sums; it is zero under strict invariance. It is NOT the
    difference between the metric-model totals with and without theta2,
    which mixes in the (non-zero) estimated intercept shifts.

    Returns a dict: converged, group_labels, scale_max_points, alpha, psi2,
    theta2_min, theta2_max, net_points (+ net_ci, net_ci_bc), gross_points
    (+ gross_ci), max_dMACS, mean_obs_g1/g2 and mean_implied_g1/g2 (the
    scalar model is constrained, so the implied means need not match
    exactly), per_item (DataFrame: item, lam, theta2, signed_bias).
    """
    set_seeds(seed)
    items = list(list_of_items)
    push_model_to_r(scalename, items, data_pair, temp_path)
    fit_measeq_level(items, _GE['scalar'], parameterization=parameterization,
                     r_fit_name='fit_scalar_es')
    if not fit_is_converged('fit_scalar_es'):
        return dict(converged=False)
    group_labels = list(ro.r('lavaan::lavInspect(fit_scalar_es, "group.label")'))
    with localconverter(ro.default_converter + pandas2ri.converter):
        pt = ro.conversion.rpy2py(ro.r('lavaan::parameterTable(fit_scalar_es)'))
        V = np.asarray(ro.r('lavaan::lavInspect(fit_scalar_es, "vcov")'))
    theta = np.asarray(ro.r('lavaan::coef(fit_scalar_es)'))

    def free_idx(rows):
        fr = rows.free.values
        assert len(fr) > 0 and (fr > 0).all(), 'expected free parameters'
        return (fr - 1).astype(int)

    lam_ix = np.array([int(free_idx(pt[(pt.op == '=~') & (pt.rhs == i)
                                       & (pt.group == 1)])[0])
                       for i in items])
    thr_ix = [free_idx(pt[(pt.op == '|') & (pt.lhs == i)
                          & (pt.group == 1)].sort_values('rhs'))
              for i in items]
    th2_ix = np.array([int(free_idx(pt[(pt.op == '~~') & (pt.lhs == i)
                                       & (pt.rhs == i)
                                       & (pt.group == 2)])[0])
                       for i in items])
    psi_ix = int(free_idx(pt[(pt.op == '~~') & (pt.lhs == scalename)
                             & (pt.rhs == scalename)
                             & (pt.group == 2)])[0])
    alpha_ix = int(free_idx(pt[(pt.op == '~1') & (pt.lhs == scalename)
                               & (pt.group == 2)])[0])

    g1 = data_pair[data_pair['whichdata'] == group_labels[0]]
    g2 = data_pair[data_pair['whichdata'] == group_labels[1]]
    n1, n2 = len(g1), len(g2)
    sd_within = np.sqrt(((n1 - 1) * g1[items].var().values
                         + (n2 - 1) * g2[items].var().values)
                        / (n1 + n2 - 2))
    base = data_pair[items].min().values
    scale_max = float(sum(len(ix) for ix in thr_ix))

    def compute(vec):
        lam = vec[lam_ix]
        alpha = float(vec[alpha_ix])
        th2 = np.clip(vec[th2_ix], 1e-3, None)
        psi2 = max(float(vec[psi_ix]), 1e-4)
        taus = [vec[ix] for ix in thr_ix]
        # nu = lambda * alpha makes the item shift d exactly zero
        return _curves_given_alpha(lam, lam * alpha, th2, taus, psi2, alpha,
                                   sd_within, grid_points)

    point = compute(theta)
    lo, hi = (100 - ci) / 2, 100 - (100 - ci) / 2
    try:
        sims = [compute(v) for v in _draw_params(theta, V, n_draws, seed)]
        net = np.array([s['net'] for s in sims])
        gross = np.array([s['gross'] for s in sims])
        net_ci = (float(np.percentile(net, lo)), float(np.percentile(net, hi)))
        net_ci_bc = _bc_interval(net, point['net'], lo, hi)
        gross_ci = (float(np.percentile(gross, lo)),
                    float(np.percentile(gross, hi)))
    except Exception:
        net_ci = net_ci_bc = gross_ci = (np.nan, np.nan)
    th2 = np.clip(theta[th2_ix], 1e-3, None)
    per_item = pd.DataFrame(dict(item=items, lam=theta[lam_ix], theta2=th2,
                                 signed_bias=point['signed']))
    return dict(
        converged=True, group_labels=group_labels,
        scale_max_points=scale_max, alpha=point['alpha'],
        psi2=max(float(theta[psi_ix]), 1e-4),
        theta2_min=float(th2.min()), theta2_max=float(th2.max()),
        net_points=point['net'], net_ci=net_ci, net_ci_bc=net_ci_bc,
        gross_points=point['gross'], gross_ci=gross_ci,
        max_dMACS=float(point['dmacs'].max()),
        mean_obs_g1=float((g1[items].values - base).sum(axis=1).mean()),
        mean_implied_g1=point['mean_g1'],
        mean_obs_g2=float((g2[items].values - base).sum(axis=1).mean()),
        mean_implied_g2=point['mean_g2'],
        per_item=per_item)
