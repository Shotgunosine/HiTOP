"""Preregistered convergent (C1-C7) and divergent (D1-D5) validity tests.

Started as an extraction of the analysis code embedded in
notebooks/NB_4_convdiv.ipynb so other notebooks (NB_core_effects) can run
the same tests against different invariant-core sets. The preregistered
statistics are unchanged (Spearman via pingouin, logistic GLM for C7,
scikit-learn's mutual_info_classif with k = 3, permutations stratified by
sample_type). Following the 2026-11 review and audit
(HANDOFF_review_findings_and_fixes.md, HANDOFF_review_audit_addendum.md)
this module now differs from NB_4 in five ways:

1. TWO-SIDED tests, as preregistered. p = min(1, 2 * min(upper tail, lower
   tail)) (equal-tail; the permutation null is not centred on zero).
   A hypothesis is "supported" when 2 * upper-tail p < .05 and "significant
   in the unpredicted direction" when 2 * lower-tail p < .05.
2. SEED-AVERAGED mutual information. The sum scores are integers with many
   ties; scikit-learn breaks ties with random noise, so a single-seed MI
   depends materially on an arbitrary seed (SD .010-.016 against a
   permutation-null SD of about .02). Every MI is the mean over
   N_MI_SEEDS independent noise draws, for observed, permuted and
   subsampled data alike. The prereg fixes the function and k, not the
   seed.
3. HALF-SAMPLE intervals. Intervals are the observed statistic plus the
   2.5/97.5 percentiles of the deviations of 50% subsamples (without
   replacement, within sample_type) from their mean. At a 50% fraction the
   subsample spread equals the sampling spread with no scale factor. (A
   with-replacement bootstrap duplicates points, which breaks the
   nearest-neighbour MI estimator; the earlier 80% subsamples gave
   intervals roughly half to two-thirds of the correct width.)
4. PREFER-NOT-TO-ANSWER exclusions, per hypothesis, as preregistered:
   anyone who refused a question that an indicator requires is dropped
   from the analyses using that indicator (flags *_pna from NB_1). D1 uses
   no indicator and keeps everyone.
5. Correlation r and p are no longer rounded before the significance test.

Mutual information is bounded by the entropy of the label, so an MI
DIFFERENCE between a common and a rare indicator is partly a base-rate
effect. divergent_auc_table() reports AUCs, pooled and within sample, as
a base-rate-free companion; the preregistered MI statistic stays primary.
"""
import pandas as pd
import numpy as np
from scipy import stats
from sklearn.feature_selection import mutual_info_classif
from sklearn.metrics import roc_auc_score
import pingouin as pg
import statsmodels.api as sm
import statsmodels.formula.api as smf

# Substantive domain groupings (theory, not analysis outcomes): which HiTOP
# scales count as depression vs anxiety. well_being is in neither and is
# excluded from the HiTOP sum per the prereg.
DEP_SCALES = ['anhedonic_depression', 'appetite_gain', 'appetite_loss',
              'cognitive_problems', 'hyposomnia', 'indecisiveness',
              'insomnia', 'shame_guilt']
ANX_SCALES = ['anxious_worry', 'panic', 'separation_insecurity',
              'situational_phobia', 'social_anxiety']
HITOP_SUM_SCALES = DEP_SCALES + ANX_SCALES          # excludes well_being
ALL_HITOP_SCALES = HITOP_SUM_SCALES + ['well_being']


def resolve_core_col(scale, core_names, core_level_by_name):
    """Column holding this scale's core sum score, plus how it was resolved.

    Priority: confirmatory stepwise core > full-scale confirmatory core >
    exhaustive alternate > full scale with no invariant core (prereg:
    enriched-sample-only hypotheses for these)."""
    invcore = f'hitop_{scale}__invcore'
    ex_invcore = f'hitop_{scale}__ex_invcore'
    if invcore in core_names:
        return invcore, 'confirmatory_reduced', core_level_by_name[invcore]
    if scale in core_names:  # full-scale core rows keep the bare scale name
        return f'hitop_{scale}', 'confirmatory_full_scale', core_level_by_name[scale]
    if ex_invcore in core_names:
        return ex_invcore, 'exhaustive_alternate', core_level_by_name[ex_invcore]
    return f'hitop_{scale}', 'no_invariant_core', None


def resolve_cores(cores, scales=ALL_HITOP_SCALES):
    """Resolution table mapping every scale to its core sum-score column.

    `cores` follows the cores.pkl convention: reduced cores carry scale
    names like 'hitop_{scale}__invcore', full-scale cores the bare scale
    name; columns scale / core_level / item_nos / reduced.
    Returns (core_resolution dict, core_resolution_df)."""
    core_names = set(cores.scale)
    core_level_by_name = dict(zip(cores.scale, cores.core_level))
    core_resolution = {}
    for scale in scales:
        col, how, level = resolve_core_col(scale, core_names,
                                           core_level_by_name)
        core_resolution[scale] = dict(column=col, resolution=how,
                                      core_level=level)
    core_resolution_df = pd.DataFrame(core_resolution).T
    no_core = core_resolution_df.index[
        core_resolution_df.resolution == 'no_invariant_core'].tolist()
    if no_core:
        print(f"\nWARNING: no invariant core for {no_core} -- the full scale "
              f"is used; per the prereg, hypotheses involving these scales "
              f"should be tested in the enriched sample only.")
    return core_resolution, core_resolution_df


def add_core_sum_columns(data_frames, cores):
    """Sum scores for the REDUCED cores (full-scale cores keep the bare
    hitop_{scale} columns that already exist in the data)."""
    for data in data_frames:
        for row in cores.loc[cores.reduced, :].itertuples():
            tmp_items = list(row.item_nos)
            data[row.scale] = data.loc[:, tmp_items].sum(axis=1)
            tmp_recontact = [f'{ti}_recontact' for ti in tmp_items]
            if all(c in data.columns for c in tmp_recontact):
                data[f'{row.scale}_recontact'] = (
                    data.loc[:, tmp_recontact].sum(axis=1))


def add_core_aliases(data_frames, core_resolution):
    """Canonical alias columns: all hypothesis code uses hitop_{scale}__core."""
    for data in data_frames:
        for scale, info in core_resolution.items():
            data[f'hitop_{scale}__core'] = data[info['column']]


def do_correlation(col1, col2):
    corr_result = pg.corr(col1, col2, method='spearman')
    # floats, unrounded: rounding p to 3 decimals before comparing with .05
    # would misread e.g. p = .0496
    my_r = float(corr_result.iloc[0]['r'])
    my_ci = corr_result.iloc[0]['CI95']
    my_ci_1 = my_ci[0]
    my_ci_2 = my_ci[1]
    my_p = float(corr_result.iloc[0]['p_val'])
    return (my_p, my_r, my_ci_1, my_ci_2)


def _pna_mask(data, flags, pna_rule='literal'):
    """Rows to EXCLUDE for an analysis that uses the indicators behind
    ``flags`` (a list of *_pna column names created in NB_1).

    pna_rule='literal' (primary; the prereg text): drop anyone who answered
    "Prefer not to answer" to any required question. 'three_valued'
    (sensitivity): for moodanxiety_bothered only, keep a respondent who
    refused one of mood/anxiety but is True on the other, since the OR is
    then determined."""
    missing = [f for f in flags if f not in data.columns]
    if missing:
        raise KeyError(
            f"exclusion flag column(s) {missing} not found. Re-run "
            f"NB_1_preprocess_and_descriptive.ipynb to regenerate "
            f"data/finaldata with the *_pna columns.")
    mask = np.zeros(len(data), dtype=bool)
    for f in flags:
        col = data[f].astype(bool).values
        if f == 'moodanxiety_pna' and pna_rule == 'three_valued':
            col = col & ~data['moodanxiety_bothered'].astype(bool).values
        mask |= col
    return mask


def check_convergent_hypotheses(mydata, hitop_sum_cols, pna_rule='literal'):
    '''
    tests convergent hypotheses; for hitop scales we use inv cores when
    appropriate (mydata must carry the hitop_{scale}__core alias columns)

    Returns
    -------
    pd.DataFrame
        One row per test with columns:
        hypothesis, test_type, variables, statistic, p_value,
        ci_lower, ci_upper, significant, supported
    '''
    results = []  # collect one dict per test

    def record_correlation(hypothesis, var1_name, var2_name, p, r, ci1, ci2,
                           expected_direction):
        '''Helper: store a correlation test result and determine support.'''
        significant = float(p) < 0.05
        if not significant:
            supported = False
        elif expected_direction == 'positive':
            supported = float(r) > 0
        elif expected_direction == 'negative':
            supported = float(r) < 0
        else:  # any direction
            supported = True
        results.append({
            'hypothesis': hypothesis,
            'test_type': 'spearman_correlation',
            'variables': f'{var1_name} ~ {var2_name}',
            'statistic': float(r),
            'p_value': float(p),
            'ci_lower': float(ci1),
            'ci_upper': float(ci2),
            'significant': significant,
            'supported': supported,
            'n': int(len(mydata)),
        })
        return significant, supported

    print('\n --- CONV ANALYSIS START --- \n')

    print('\n-----> HYPOTHESIS C1 <-----\n')
    (p, r, ci1, ci2) = do_correlation(mydata.hitop_anhedonic_depression__core,
                                      mydata.phq_sum)
    sig, sup = record_correlation('C1', 'hitop_anhedonic_depression__core',
                                  'phq_sum', p, r, ci1, ci2,
                                  expected_direction='positive')
    print(f"p-val = {p:.3g} and r = {r:.2f}({ci1}, {ci2}); "
          f"significant={sig}, supported={sup}")

    print('\n-----> HYPOTHESIS C2 <-----\n')
    (p, r, ci1, ci2) = do_correlation(mydata.hitop_well_being__core,
                                      mydata.phq_sum)
    sig, sup = record_correlation('C2', 'hitop_well_being__core', 'phq_sum',
                                  p, r, ci1, ci2,
                                  expected_direction='negative')
    print(f"p-val = {p:.3g} and r = {r:.2f}({ci1}, {ci2}); "
          f"significant={sig}, supported={sup}")

    print('\n-----> HYPOTHESIS C3 <-----\n')
    (p, r, ci1, ci2) = do_correlation(mydata.hitop_anxious_worry__core,
                                      mydata.gad_sum)
    sig, sup = record_correlation('C3', 'hitop_anxious_worry__core',
                                  'gad_sum', p, r, ci1, ci2,
                                  expected_direction='positive')
    print(f"p-val = {p:.3g} and r = {r:.2f}({ci1}, {ci2}); "
          f"significant={sig}, supported={sup}")

    print('\n-----> HYPOTHESIS C4 <-----\n')
    mydata['hitop_appetite_sum'] = (mydata['hitop_appetite_gain__core']
                                    + mydata['hitop_appetite_loss__core'])
    (p, r, ci1, ci2) = do_correlation(mydata.hitop_appetite_sum, mydata.phq_5)
    sig, sup = record_correlation('C4', 'hitop_appetite_sum', 'phq_5',
                                  p, r, ci1, ci2,
                                  expected_direction='positive')
    print(f"p-val = {p:.3g} and r = {r:.2f}({ci1}, {ci2}); "
          f"significant={sig}, supported={sup}")

    print('\n-----> HYPOTHESIS C5 <-----\n')
    (p, r, ci1, ci2) = do_correlation(mydata.hitop_cognitive_problems__core,
                                      mydata.phq_7)
    sig, sup = record_correlation('C5', 'hitop_cognitive_problems__core',
                                  'phq_7', p, r, ci1, ci2,
                                  expected_direction='positive')
    print(f"p-val = {p:.3g} and r = {r:.2f}({ci1}, {ci2}); "
          f"significant={sig}, supported={sup}")

    print('\n-----> HYPOTHESIS C6 <-----\n')
    (p, r, ci1, ci2) = do_correlation(mydata.hitop_insomnia__core,
                                      mydata.phq_3)
    sig, sup = record_correlation('C6', 'hitop_insomnia__core', 'phq_3',
                                  p, r, ci1, ci2,
                                  expected_direction='positive')
    print(f"p-val = {p:.3g} and r = {r:.2f}({ci1}, {ci2}); "
          f"significant={sig}, supported={sup}")

    print('\n-----> HYPOTHESIS C7 <-----\n')
    mydata['hitop_sum_new'] = mydata.loc[:, hitop_sum_cols].sum(axis=1)
    mydata['moodanxiety_bothered_int'] = (
        mydata.moodanxiety_bothered.astype(int))
    # prereg (Missing data): respondents who answered "Prefer not to
    # answer" to a question the indicator requires are excluded from C7
    n_before = len(mydata)
    mydata = mydata.loc[~_pna_mask(mydata, ['moodanxiety_pna'], pna_rule)]
    print(f'C7: excluded {n_before - len(mydata)} of {n_before} respondents '
          f'(prefer not to answer; rule = {pna_rule})')
    formula = 'moodanxiety_bothered_int ~ hitop_sum_new'
    model = smf.glm(formula=formula, data=mydata,
                    family=sm.families.Binomial())
    result = model.fit()
    print(result.summary())
    coef = result.params.iloc[1]
    z_stat = result.tvalues.iloc[1]
    p_val_hitop_sum_float = result.pvalues.iloc[1]
    conf_int = result.conf_int()
    significant_c7 = p_val_hitop_sum_float < 0.05
    results.append({
        'hypothesis': 'C7',
        'test_type': 'logistic_regression',
        'variables': formula,
        'statistic': float(z_stat),  # z-statistic for hitop_sum_new coef
        'p_value': float(p_val_hitop_sum_float),
        'ci_lower': float(conf_int.iloc[1, 0]),  # CI on the coefficient
        'ci_upper': float(conf_int.iloc[1, 1]),
        'significant': significant_c7,
        'supported': significant_c7 and coef > 0,
        'n': int(len(mydata)),
    })
    print(f"C7 p-val = {p_val_hitop_sum_float:.6f}; "
          f"significant={significant_c7}")

    print('some exploratory C7 tests')
    for sample_label, sample_query in [
            ('C7_exploratory_sample1', 'sample_type==1'),
            ('C7_exploratory_sample2', 'sample_type==2')]:
        model = smf.glm(formula=formula, data=mydata.query(sample_query),
                        family=sm.families.Binomial())
        result = model.fit()
        print(result.summary())
        conf_int = result.conf_int()
        results.append({
            'hypothesis': sample_label,
            'test_type': 'logistic_regression',
            'variables': f'{formula} [{sample_query}]',
            'statistic': float(result.tvalues.iloc[1]),
            'p_value': float(result.pvalues.iloc[1]),
            'ci_lower': float(conf_int.iloc[1, 0]),
            'ci_upper': float(conf_int.iloc[1, 1]),
            'significant': result.pvalues.iloc[1] < 0.05,
            'supported': (result.pvalues.iloc[1] < 0.05
                          and result.params.iloc[1] > 0),
            'n': int(len(mydata.query(sample_query))),
        })

    print('\n --- CONV ANALYSIS DONE ---')
    return pd.DataFrame(results)


# ---------------------------------------------------------------------------
# Divergent hypotheses
# ---------------------------------------------------------------------------
MI_SEED = 2342393490     # base seed of the tie-breaking noise (as in NB_4)
N_MI_SEEDS = 20          # independent noise draws averaged per MI estimate

# statistic = MI(feature, predicted label) - MI(feature, other label):
#   name -> (feature, predicted label, other label, name of a, name of b)
MI_HYPS = {
    # D2: HiTOP sum predicts moodanxiety_bothered better than attention_bothered
    'd2': ('hitop_sum_invcores', 'moodanxiety_bothered', 'attention_bothered',
           'hitop_v_mab', 'hitop_v_ab'),
    # D3: BAARS-IV total predicts attention_bothered better than moodanxiety
    'd3': ('baars_sum_d3', 'attention_bothered', 'moodanxiety_bothered',
           'baars_v_ab', 'baars_v_mab'),
    # D4: HiTOP mood-scale sum predicts mood_bothered better than anxiety
    'd4': ('hitop_all_depression__core', 'mood_bothered', 'anxiety_bothered',
           'hitopdep_v_mb', 'hitopdep_v_ab'),
    # D5: HiTOP anxiety-scale sum predicts anxiety_bothered better than mood
    'd5': ('hitop_all_anxiety__core', 'anxiety_bothered', 'mood_bothered',
           'hitopanx_v_ab', 'hitopanx_v_mb'),
    # exploratory 4 / 5: a single scale instead of the domain sum
    'exd4': ('hitop_anhedonic_depression__core', 'mood_bothered',
             'anxiety_bothered', 'hitopanhdep_v_mb', 'hitopanhdep_v_ab'),
    'exd5': ('hitop_anxious_worry__core', 'anxiety_bothered',
             'mood_bothered', 'hitopanxwor_v_ab', 'hitopanxwor_v_mb'),
}
DH_NAMES = ['d1', 'd2', 'd3', 'd4', 'd5', 'exd4', 'exd5']

# Which respondents each hypothesis may use (prereg, Missing data): the
# exclusion flags of every indicator the hypothesis needs.
HYP_ROWSETS = [
    ('all', ['d1'], []),
    ('moodanx_attn', ['d2', 'd3'], ['moodanxiety_pna', 'attention_pna']),
    ('moodanx', ['d4', 'd5', 'exd4', 'exd5'], ['mood_pna', 'anxiety_pna']),
]

COLS_FOR_D = [
    'gad_phq_sum',
    'hitop_sum_invcores',
    'baars_sum',
    'baars_sum_d3',
    'moodanxiety_bothered',
    'mood_bothered',
    'anxiety_bothered',
    'attention_bothered',
    'hitop_all_depression__core',
    'hitop_all_anxiety__core',
    'hitop_anhedonic_depression__core',
    'hitop_anxious_worry__core'
]
PERMED_COLS = [
    'gad_phq_sum',
    'baars_sum',
    'moodanxiety_bothered',
    'attention_bothered',
    'mood_bothered',
    'anxiety_bothered'
]
COLS_TO_Z = [
    'gad_phq_sum',
    'hitop_sum_invcores',
    'baars_sum',
    'baars_sum_d3',
    'hitop_all_depression__core',
    'hitop_all_anxiety__core'
]
PNA_FLAGS = ['mood_pna', 'anxiety_pna', 'attention_pna', 'moodanxiety_pna']


def _mi(x, y, n_seeds=1, random_state=MI_SEED):
    """scikit-learn mutual_info_classif (continuous feature, k = 3), averaged
    over ``n_seeds`` independent draws of its tie-breaking noise.

    The feature is passed as ``n_seeds`` identical columns: scikit-learn adds
    independent noise to each column, so one call returns ``n_seeds``
    estimates that differ only in how ties are broken. With n_seeds=1 this
    is exactly the original single-seed call."""
    X = np.repeat(np.asarray(x, dtype=float).reshape(-1, 1), n_seeds, axis=1)
    return float(mutual_info_classif(X, np.asarray(y), n_neighbors=3,
                                     random_state=random_state).mean())


def calc_dhs(df, pid=0, random_state=MI_SEED, cols_to_z=None, hyps=None,
             n_seeds=1):
    """Divergent statistics for one dataset (observed, permuted or
    subsampled). ``hyps`` restricts which hypotheses are computed (default
    all); ``n_seeds`` is the number of tie-breaking noise draws averaged per
    MI (1 reproduces the original single-seed behaviour)."""
    if cols_to_z is None:
        cols_to_z = COLS_TO_Z
    if hyps is None:
        hyps = DH_NAMES
    df = df.copy()
    for cc in cols_to_z:
        if cc in df.columns:
            df[cc] = (df[cc] - df[cc].mean()) / df[cc].std()
    out = dict(pid=pid)
    if 'd1' in hyps:
        # D1: stronger correlation of HiTOP sum with GAD-7+PHQ-8 than BAARS-IV
        out['gad_phq_v_hitop'] = stats.spearmanr(df.gad_phq_sum,
                                                 df.hitop_sum_invcores)[0]
        out['baars_v_hitop'] = stats.spearmanr(df.baars_sum,
                                               df.hitop_sum_invcores)[0]
        out['d1'] = out['gad_phq_v_hitop'] - out['baars_v_hitop']
    for dh, (feat, lab_a, lab_b, name_a, name_b) in MI_HYPS.items():
        if dh not in hyps:
            continue
        out[name_a] = _mi(df[feat].values, df[lab_a].values, n_seeds,
                          random_state)
        out[name_b] = _mi(df[feat].values, df[lab_b].values, n_seeds,
                          random_state)
        out[dh] = out[name_a] - out[name_b]
    return out


def prepare_divergent_data(data_combined, hitop_sum_cols, dep_scales,
                           anx_scales):
    """Derived sums NB_4 builds before the divergent tests (mydata cell)."""
    mydata = data_combined.reset_index(drop=True)
    mydata['gad_phq_sum'] = mydata['gad_sum'] + mydata['phq_sum']
    mydata['hitop_sum_invcores'] = mydata.loc[:, hitop_sum_cols].sum(axis=1)
    mydata['hitop_all_depression__core'] = (
        mydata.loc[:, dep_scales].sum(axis=1))
    mydata['hitop_all_anxiety__core'] = mydata.loc[:, anx_scales].sum(axis=1)
    # doubling baars_sum because it needs to be permuted for d1, but not d3
    mydata['baars_sum_d3'] = mydata.baars_sum.copy()
    return mydata


# data shared with forked workers (set in run_divergent before the pool
# starts, so nothing large is pickled per task)
_SHARED = {}


def _divergent_task(task):
    kind, pid, index = task
    frame = _SHARED['frame']
    if kind == 'perm':
        frame = frame.copy()
        for col in PERMED_COLS:      # column by column: keeps each dtype
            frame[col] = frame[col].values[index]
    elif kind == 'sub':
        frame = frame.iloc[index]
    return calc_dhs(frame, pid=pid, hyps=_SHARED['hyps'],
                    n_seeds=_SHARED['n_seeds'])


def run_divergent(mydata, rng, nperms=1000, n_subsamples=1000,
                  n_seeds=N_MI_SEEDS, subsample_frac=0.5, n_jobs=1,
                  pna_rule='literal', hyps=None):
    """Observed D statistics, stratified permutation nulls and half-sample
    replicates, per hypothesis row set.

    For each row set in HYP_ROWSETS the respondents carrying an exclusion
    flag are dropped first; the indicators and criterion sums (PERMED_COLS)
    are then shuffled jointly against the HiTOP/BAARS predictors within
    sample_type. The prereg says the indicators are shuffled "between
    individuals" and does not mention strata; shuffling within sample is an
    implementation choice (it keeps the between-sample association in the
    null, which is why the nulls are not centred on zero). All permutation
    and subsample index sets are drawn up front from ``rng`` in a fixed
    order, so results do not depend on ``n_jobs``.

    They DO depend on ``hyps``: one generator is consumed row set by row
    set, and a row set with no requested hypothesis is skipped, so a call
    restricted to some hypotheses draws different permutations and
    half-samples from a full call with the same seed. To reproduce a
    reported run, request every hypothesis (``hyps=None``). With 1000
    permutations a two-sided p near .04 has a Monte Carlo standard error of
    about .009, which is the size of these differences.

    Returns (perm_res, sub_res, info):
        perm_res : DataFrame, row 0 (pid = -1) observed, then one row per
            permutation; columns for every hypothesis computed.
        sub_res : DataFrame, one row per half-sample (column 'sid').
        info : {hypothesis: dict(rowset, n, n_excluded)}.
    """
    import multiprocessing as mp
    hyps_wanted = DH_NAMES if hyps is None else list(hyps)
    perm_parts, sub_parts, info = [], [], {}
    for name, rs_hyps, flags in HYP_ROWSETS:
        rs_hyps = [h for h in rs_hyps if h in hyps_wanted]
        if not rs_hyps:
            continue
        drop = _pna_mask(mydata, flags, pna_rule)
        frame = (mydata.loc[~drop, ['sample_type'] + COLS_FOR_D]
                 .reset_index(drop=True))
        if frame[COLS_FOR_D].isna().any().any():
            raise ValueError('missing values in the divergent-test columns')
        for h in rs_hyps:
            info[h] = dict(rowset=name, n=int(len(frame)),
                           n_excluded=int(drop.sum()))
        st = frame.sample_type.values
        strata = [np.flatnonzero(st == v) for v in pd.unique(st)]
        tasks = [('obs', -1, None)]
        for pid in range(nperms):
            ix = np.arange(len(frame))
            for rows in strata:
                ix[rows] = rng.permutation(rows)
            tasks.append(('perm', pid, ix))
        for sid in range(n_subsamples):
            ix = np.sort(np.concatenate([
                rng.choice(rows, size=int(round(subsample_frac * len(rows))),
                           replace=False) for rows in strata]))
            tasks.append(('sub', sid, ix))
        _SHARED.update(frame=frame, hyps=rs_hyps, n_seeds=n_seeds)
        if n_jobs and n_jobs > 1:
            with mp.get_context('fork').Pool(int(n_jobs)) as pool:
                res = pool.map(_divergent_task, tasks, chunksize=8)
        else:
            res = [_divergent_task(t) for t in tasks]
        perm_parts.append(pd.DataFrame(res[:1 + nperms]).set_index('pid'))
        sub_parts.append(pd.DataFrame(res[1 + nperms:])
                         .rename(columns={'pid': 'sid'}).set_index('sid'))
        print(f"row set {name!r}: n = {len(frame)} "
              f"({int(drop.sum())} excluded) for {rs_hyps}")
    perm_res = pd.concat(perm_parts, axis=1).reset_index()
    sub_res = pd.concat(sub_parts, axis=1).reset_index()
    return perm_res, sub_res, info


def divergent_results_table(perm_res, sub_res, info, ci=95.0):
    """Tidy one-row-per-hypothesis frame.

    p_half_sample (last column) tests "difference = 0" from the half-sample
    distribution; see bootstrap_divergent for the bootstrap counterpart.

    p_value is the equal-tail two-sided permutation p (the observed row is
    counted in the reference set, so the smallest possible value is
    2/(nperms+1)). ``supported`` = significant in the predicted direction
    (2 * upper-tail p < .05); ``significant_unpredicted`` = significant in
    the other direction (2 * lower-tail p < .05). Direction is judged by
    tail, not by the sign of the statistic, because the permutation null is
    not centred on zero. ci_lower/ci_upper are half-sample intervals:
    observed + percentiles of (subsample - subsample mean)."""
    lo, hi = (100 - ci) / 2, 100 - (100 - ci) / 2
    rows = []
    for dh in DH_NAMES:
        if dh not in perm_res.columns:
            continue
        x = perm_res[dh].values
        obs = float(x[0])
        p_up = float((x >= obs).mean())
        p_lo = float((x <= obs).mean())
        dev = sub_res[dh].values - sub_res[dh].values.mean()
        rows.append(dict(
            hypothesis=dh.upper() if not dh.startswith('ex') else dh,
            statistic=obs,
            p_value=min(1.0, 2 * min(p_up, p_lo)),
            p_upper_tail=p_up, p_lower_tail=p_lo,
            ci_lower=obs + float(np.percentile(dev, lo)),
            ci_upper=obs + float(np.percentile(dev, hi)),
            significant=bool(2 * min(p_up, p_lo) < 0.05),
            supported=bool(2 * p_up < 0.05),
            significant_unpredicted=bool(2 * p_lo < 0.05),
            perm_null_mean=float(x[1:].mean()),
            perm_null_sd=float(x[1:].std(ddof=1)),
            half_sample_sd=float(sub_res[dh].values.std(ddof=1)),
            n=info[dh]['n'], n_excluded=info[dh]['n_excluded'],
            # two-sided p of "difference = 0" from the same half-sample
            # distribution as the interval (share of obs + deviation on the
            # far side of zero, doubled). Unlike p_value it is a test of
            # equality of the two associations, not of independence.
            p_half_sample=min(1.0, 2 * min(
                (np.sum(obs + dev <= 0) + 1) / (dev.size + 1),
                (np.sum(obs + dev >= 0) + 1) / (dev.size + 1))),
        ))
    return pd.DataFrame(rows)


def divergent_auc_table(mydata, pna_rule='literal'):
    """Base-rate-free companion to the MI hypotheses: AUC of each predictor
    for the predicted and the other indicator, pooled and within each
    sample_type (pooled AUCs mix in the difference between samples). Same
    respondents as the corresponding MI test."""
    rows = []
    for name, rs_hyps, flags in HYP_ROWSETS:
        d = mydata.loc[~_pna_mask(mydata, flags, pna_rule)]
        for dh in rs_hyps:
            if dh not in MI_HYPS:
                continue
            feat, lab_a, lab_b = MI_HYPS[dh][:3]
            subsets = [('pooled', d)] + [
                (f'sample_type_{v}', d[d.sample_type == v])
                for v in pd.unique(d.sample_type)]
            for label, sub in subsets:
                ya = sub[lab_a].astype(int).values
                yb = sub[lab_b].astype(int).values
                rows.append(dict(
                    hypothesis=dh.upper() if not dh.startswith('ex') else dh,
                    sample=label, n=int(len(sub)), predictor=feat,
                    predicted_label=lab_a, other_label=lab_b,
                    base_rate_predicted=float(ya.mean()),
                    base_rate_other=float(yb.mean()),
                    auc_predicted=float(roc_auc_score(ya, sub[feat].values)),
                    auc_other=float(roc_auc_score(yb, sub[feat].values))))
    out = pd.DataFrame(rows)
    out['auc_difference'] = out.auc_predicted - out.auc_other
    return out


# ---------------------------------------------------------------------------
# Bootstrap tests of "the two associations are equal" (exploratory)
# ---------------------------------------------------------------------------
def _auc(y, x):
    """AUC from ranks (ties get average ranks); equals roc_auc_score."""
    y = np.asarray(y, dtype=bool)
    n1 = int(y.sum())
    n0 = y.size - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    return (stats.rankdata(x)[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def _spearman(x, y):
    return float(np.corrcoef(stats.rankdata(x), stats.rankdata(y))[0, 1])


def _pair_stats(cols, dh):
    """(association with the predicted criterion, with the other one)."""
    if dh == 'd1':
        return (_spearman(cols['gad_phq_sum'], cols['hitop_sum_invcores']),
                _spearman(cols['baars_sum'], cols['hitop_sum_invcores']))
    feat, lab_a, lab_b = MI_HYPS[dh][:3]
    return _auc(cols[lab_a], cols[feat]), _auc(cols[lab_b], cols[feat])


def bootstrap_divergent(mydata, n_boot=10000, seed=12345, pna_rule='literal',
                        hyps=None, ci=95.0):
    """Bootstrap tests of the divergent hypotheses (exploratory; not in the
    prereg).

    The preregistered permutation test (run_divergent) shuffles the criteria
    against the predictor, so its null is "the predictor is unrelated to
    both criteria". The hypotheses are about a DIFFERENCE between two real
    associations. This resamples respondents with replacement, within
    sample_type, and asks whether that difference is distinguishable from
    zero:

        D1          Spearman(HiTOP, GAD+PHQ) - Spearman(HiTOP, BAARS)
        D2-D5, exd  AUC(predictor, predicted indicator)
                    - AUC(predictor, other indicator)

    AUC replaces mutual information for two reasons. The k-nearest-neighbour
    MI estimator cannot be bootstrapped: a resample contains each respondent
    about 1.6 times on average among those drawn, and a duplicate is its own
    nearest neighbour with the same label, which inflates the estimate (the
    half-sample p of divergent_results_table is the MI-scale test instead).
    And AUC does not depend on the base rate of the indicator, which is what
    drives the D3 result on the MI scale.

    Same respondents per hypothesis as run_divergent (HYP_ROWSETS). Each row
    set has its own generator, so results do not depend on ``hyps``. Rows
    are given for the pooled sample (the preregistered analysis population)
    and within each sample_type, from the same resamples.

    Returns one row per hypothesis x sample: the two associations, their
    difference, bootstrap SE, percentile interval, and p_boot, the two-sided
    p of "difference = 0" (twice the share of resampled differences on the
    far side of zero). ``supported_boot`` = interval above zero.
    """
    hyps_wanted = DH_NAMES if hyps is None else list(hyps)
    lo, hi = (100 - ci) / 2, 100 - (100 - ci) / 2
    rows = []
    for k, (name, rs_hyps, flags) in enumerate(HYP_ROWSETS):
        rs_hyps = [h for h in rs_hyps if h in hyps_wanted]
        if not rs_hyps:
            continue
        frame = (mydata.loc[~_pna_mask(mydata, flags, pna_rule),
                            ['sample_type'] + COLS_FOR_D]
                 .reset_index(drop=True))
        st = frame.sample_type.values
        cols = {c: frame[c].values for c in COLS_FOR_D}
        strata = [np.flatnonzero(st == v) for v in pd.unique(st)]
        samples = [('pooled', np.ones(len(frame), dtype=bool))] + [
            (f'sample_type_{v}', st == v) for v in pd.unique(st)]

        def stats_for(index):
            res = []
            for label, mask in samples:
                ix = index if label == 'pooled' else index[mask[index]]
                c = {key: val[ix] for key, val in cols.items()}
                res.append([_pair_stats(c, dh) for dh in rs_hyps])
            return np.array(res, dtype=float)      # sample x hyp x 2

        obs = stats_for(np.arange(len(frame)))
        rng = np.random.default_rng([int(seed), k])
        boot = np.empty((n_boot,) + obs.shape)
        for b in range(n_boot):
            boot[b] = stats_for(np.concatenate(
                [rng.choice(r, size=r.size, replace=True) for r in strata]))
        for si, (label, mask) in enumerate(samples):
            for hi_, dh in enumerate(rs_hyps):
                d_obs = obs[si, hi_, 0] - obs[si, hi_, 1]
                d = boot[:, si, hi_, 0] - boot[:, si, hi_, 1]
                d = d[~np.isnan(d)]
                p = min(1.0, 2 * min((np.sum(d <= 0) + 1) / (d.size + 1),
                                     (np.sum(d >= 0) + 1) / (d.size + 1)))
                ci_lo, ci_hi = np.percentile(d, [lo, hi])
                rows.append(dict(
                    hypothesis=dh.upper() if not dh.startswith('ex') else dh,
                    sample=label, n=int(mask.sum()),
                    statistic=('spearman_difference' if dh == 'd1'
                               else 'auc_difference'),
                    predicted=float(obs[si, hi_, 0]),
                    other=float(obs[si, hi_, 1]),
                    difference=float(d_obs),
                    boot_mean=float(d.mean()), boot_se=float(d.std(ddof=1)),
                    ci_lower=float(ci_lo), ci_upper=float(ci_hi),
                    p_boot=float(p),
                    supported_boot=bool(ci_lo > 0),
                    significant_unpredicted_boot=bool(ci_hi < 0),
                    n_boot=int(d.size)))
    return pd.DataFrame(rows)
