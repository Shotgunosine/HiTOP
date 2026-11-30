"""Second-review table checks (section 10 of HANDOFF_review_findings_and_fixes.md):
findings N1-N3, N6, N7, N9, N13-N20. Reads saved tables only (no R, no hitop_cfa).
Run from the repo root:  python review_checks/second_review/check_tables_n.py"""
import glob, os
import numpy as np, pandas as pd
pd.set_option('display.width', 250)

RESULTS = []


def check(label, got, stated, tol=None):
    """Print recomputed vs stated; tol None = exact equality, else abs tolerance."""
    ok = (got == stated) if tol is None else bool(np.all(np.abs(np.array(got, float) - np.array(stated, float)) <= tol))
    RESULTS.append((label, ok))
    print(f'  [{"PASS" if ok else "FAIL"}] {label}: recomputed={got}  stated={stated}')


def N1():
    print('== N1: PHQ-8 metric core ==')
    ci = pd.read_csv('data/core_effects/core_inventory.csv')
    r = ci[(ci.core_set == 'gp_en_other') & (ci.scale == 'phq_sum')].iloc[0]
    check('phq_sum core_level', r.core_level, 'metric')
    check('phq_sum n_core / n_full', (int(r.n_core), int(r.n_full)), (5, 8))
    check('phq_sum items', r['items'].split(), ['phq_1', 'phq_3', 'phq_4', 'phq_6', 'phq_7'])
    g = ci[ci.core_set.isin(['gp_en', 'gp_en_other']) & (ci.scale != 'phq_sum')]
    check('all other GP-EN cores scalar', sorted(g.core_level.unique()), ['scalar'])
    print(f'    (other GP-EN cores: {len(g)})')


def N2():
    print('== N2: configural_ablation_starting in main-phase history rows ==')
    stated = {
        'data/cfa': {'anhedonic_depression', 'anxious_worry', 'hyposomnia', 'panic',
                     'separation_insecurity', 'social_anxiety', 'well_being'},
        'data/cfa_gp_en': {'anhedonic_depression', 'social_anxiety', 'well_being'},
        'data/cfa_other_gp_en': {'inattention', 'sct', 'phq'},
    }
    for d, exp in stated.items():
        got = set()
        for f in sorted(glob.glob(f'{d}/*_history.pkl')):
            h = pd.read_pickle(f)
            if not isinstance(h, pd.DataFrame):
                h = pd.DataFrame(h)
            m = h[h.phase == 'main'] if 'phase' in h.columns else h
            if 'action' in m.columns and (m.action == 'configural_ablation_starting').any():
                got.add(os.path.basename(f).replace('_history.pkl', ''))
        # other-scale files may be named baars_inattention_sum etc.; match by key words
        if d == 'data/cfa_other_gp_en':
            got = {k for k in ('inattention', 'sct', 'phq') if any(k in g for g in got)}
        print(f'    raw files: {sorted(got)}')
        # a scale can have a second, scalar-stage history file (e.g. well_being_scalar_history.pkl); count scales
        got = {g.replace('_scalar', '') for g in got}
        check(f'{d} (scales)', sorted(got), sorted(exp))


def N3():
    print('== N3: PHQ-8 provenance ==')
    # The finding was fixed on 2026-11-24: the follow-up notebook now calls dif_effect_sizes and its
    # table was regenerated. The pre-fix table the finding describes is kept in the backup.
    old = pd.read_csv('data/_backup_pre_n_fixes_20261124/cfa_phq8_followup/phq8_effect_sizes.csv').set_index('item')
    cur = pd.read_csv('data/cfa_phq8_followup/phq8_effect_sizes.csv').set_index('item')
    new = pd.read_csv('data/effect_sizes/gp_pairwise_dif_per_item.csv')
    new = new[(new.scale == 'phq_sum') & (new.pair == 'gp_en')].set_index('item')
    check('old phq_7 signed_bias/dMACS', (round(old.loc['phq_7', 'signed_bias'], 3), round(old.loc['phq_7', 'dMACS'], 3)), (.213, .200), 6e-4)
    check('old phq_2 signed_bias', round(old.loc['phq_2', 'signed_bias'], 3), .119, 6e-4)
    check('new phq_7 signed_bias/dMACS', (round(new.loc['phq_7', 'signed_bias'], 3), round(new.loc['phq_7', 'dMACS'], 3)), (.245, .263), 6e-4)
    check('new phq_2 signed_bias/dMACS', (round(new.loc['phq_2', 'signed_bias'], 3), round(new.loc['phq_2', 'dMACS'], 3)), (.154, .171), 6e-4)
    print(f"    (old phq_2 dMACS {old.loc['phq_2','dMACS']:.3f} vs stated .115)")
    check('old phq_2 dMACS', round(old.loc['phq_2', 'dMACS'], 3), .115, 6e-4)
    check('regenerated follow-up table now equals the main table (phq_7, phq_2 signed_bias and dMACS)',
          tuple(round(cur.loc[i, c], 3) for i in ('phq_7', 'phq_2') for c in ('signed_bias', 'dMACS')),
          tuple(round(new.loc[i, c], 3) for i in ('phq_7', 'phq_2') for c in ('signed_bias', 'dMACS')), 6e-4)


def N6():
    print('== N6: D5 GP-EN ==')
    d = pd.read_csv('data/core_effects/convdiv_gp_en.csv')
    d5 = d[d.hypothesis == 'D5'].iloc[0]; d4 = d[d.hypothesis == 'D4'].iloc[0]
    check('D5 statistic', round(d5.statistic, 4), .0162, 5e-5)
    check('D5 p', round(d5.p_value, 3), .036, 5e-4)
    check('D5 supported', bool(d5.supported), True)
    check('D4 p', round(d4.p_value, 3), .004, 5e-4)


def N7():
    print('== N7: days_between ==')
    for nm, st in [('gp', (398, 6, 8, 28, 255, 40)), ('en', (255, 6, 7, 20, 110, 12))]:
        x = pd.read_csv(f'data/finaldata/dat_{nm}_gridall_full.csv', usecols=['days_between']).days_between
        got = (int(x.notna().sum()), x.min(), x.median(), x.max(), int((x > 7).sum()), int((x > 14).sum()))
        check(f'{nm} n,min,median,max,>7,>14', got, st, 0)


def N9():
    print('== N9: exd4/exd5 intervals ==')
    rows = []
    for f in ['full_scale', 'gp_en', 'triple', 'en_val']:
        d = pd.read_csv(f'data/core_effects/convdiv_{f}.csv')
        rows.append(d[d.hypothesis.isin(['exd4', 'exd5'])].assign(src=f))
    r = pd.concat(rows)
    incl = (r.ci_lower <= 0) & (r.ci_upper >= 0)
    print('    zero-including:', list(zip(r.src[incl], r.hypothesis[incl])))
    check('intervals total', len(r), 8)
    check('intervals including zero', int(incl.sum()), 5)
    check('max p (<= .032)', round(r.p_value.max(), 3), .032, 5e-4)


def N13():
    print('== N13: scalar-core gross vs intercept-only ==')
    d = pd.read_csv('data/core_effects/dif_cores_summary.csv')
    s = d[d.core_level == 'scalar']
    check('scalar rows', len(s), 28)
    check('gross_bias_pct median/max', (round(s.gross_bias_pct.median(), 2), round(s.gross_bias_pct.max(), 2)), (1.41, 2.69), 6e-3)
    check('gross_intercept_only_pct median/max', (round(s.gross_intercept_only_pct.median(), 2), round(s.gross_intercept_only_pct.max(), 2)), (1.55, 2.85), 6e-3)
    check('gross < intercept-only rows', int((s.gross_bias_pct < s.gross_intercept_only_pct).sum()), 17)


def N14():
    print('== N14: metric cores tested at strict ==')
    d = pd.read_csv('data/cfa/final_cores_strict_report.csv')
    m = d[(d.core_level == 'metric') & d.pstrict.notna()]
    print(m[['scale', 'pair', 'pstrict']].to_string(index=False))
    check('number of metric rows with pstrict', len(m), 2)
    for sc, pr, p in [('anxious_worry', 'GP_EN', .297), ('appetite_gain', 'V_GP', .441)]:
        v = m[(m.scale == sc) & (m.pair == pr)].pstrict
        check(f'{sc} {pr} pstrict', round(v.iloc[0], 3) if len(v) else None, p, 5e-4)


def N15():
    print('== N15: exhaustive successes with min p < .10 ==')
    a = pd.concat([pd.read_pickle('data/cfa/exhaustive_scalar.pkl'), pd.read_pickle('data/cfa/other_scales_exhaustive.pkl')], ignore_index=True)
    a['key'] = a.scale + '|' + a.item_nos.map(lambda t: ','.join(sorted(t)))
    check('distinct successes', a.key.nunique(), 21)
    pc = [c for c in a.columns if c.split('__')[-1] in ('config', 'thresholds', 'metric', 'scalar') and '__' in c]
    nc = [c for c in pc if not c.endswith('__config')]
    allmin = a[pc].min(axis=1)
    check('min p < .10 (all p)', int((allmin < .10).sum()), 16)
    ex = a[nc].min(axis=1).where(a.n_items > 3, np.inf)
    # for 3-item sets use only non-config p; for larger sets use all p
    ex = np.where(a.n_items > 3, allmin, a[nc].min(axis=1))
    check('min p < .10 (3-item config p excluded)', int((ex < .10).sum()), 15)
    pn = a[(a.scale == 'panic') & (a.n_items == 3) & a.item_nos.map(lambda t: set(t) == {'hitop104', 'hitop211', 'hitop215'})]
    print(f'    panic {{104,211,215}} rows: {len(pn)}')
    if len(pn):
        r = pn.iloc[0]
        ps = {c: r[c] for c in pc}
        print('    ', {k: v for k, v in ps.items() if pd.notna(v) and v < .10})
        low = r.gp_en__config
        rest = min(v for k, v in ps.items() if k != 'gp_en__config' and pd.notna(v))
        check('panic gp_en config p / next-lowest p', (round(low, 3), round(rest, 3)), (.040, .267), 5e-4)


def N16():
    print('== N16: well_being tiebreak ==')
    h = pd.read_pickle('data/cfa/well_being_history.pkl')
    r = h[(h.phase == 'main') & (h.iteration == 6)]
    r = r[r.removal_reason.notna()].iloc[0] if r.removal_reason.notna().any() else r.iloc[0]
    check('iteration 6 removal_reason', r.removal_reason, 'rmsea_tiebreaker')
    check('cfi/tli tied counts', (int(r.cfi_tied_count), int(r.tli_tied_count)), (4, 4))
    hits = []
    fs = glob.glob('data/**/*history*.pkl', recursive=True)
    for f in fs:
        x = pd.read_pickle(f)
        s = x.astype(str) if isinstance(x, pd.DataFrame) else pd.DataFrame(x).astype(str)
        if s.apply(lambda c: c.str.contains('arbitrary_first_of_ties')).values.any():
            hits.append(f)
    check(f'files with arbitrary_first_of_ties (of {len(fs)} history pkls)', hits, [])


def N17():
    print('== N17: ICC combined < max(GP, EN) ==')
    e = {n: pd.read_csv(f'data/icc/result_ICC_origscales_{n}.csv').set_index('Measure').ICC for n in ['gp', 'en', 'combined']}
    df = pd.DataFrame(e)
    bad = df[df.combined < df[['gp', 'en']].max(axis=1)]
    print(bad.round(3).to_string())
    check('measures', sorted(bad.index), sorted(['hitop_appetite_gain', 'hitop_hyposomnia', 'hitop_well_being']))
    check('appetite gain EN/combined', (round(bad.loc['hitop_appetite_gain', 'en'], 3), round(bad.loc['hitop_appetite_gain', 'combined'], 3)), (.846, .827), 6e-4)
    check('hyposomnia GP/combined', (round(bad.loc['hitop_hyposomnia', 'gp'], 3), round(bad.loc['hitop_hyposomnia', 'combined'], 3)), (.807, .766), 6e-4)
    check('well-being GP/combined', (round(bad.loc['hitop_well_being', 'gp'], 3), round(bad.loc['hitop_well_being', 'combined'], 3)), (.874, .865), 6e-4)


def N18():
    print('== N18: eig2 enriched vs non-enriched ==')
    e = pd.read_csv('data/effect_sizes/configural_efa_summary.csv')
    enr = {'enriched', 'en_t1', 'en_t2'}
    w = e.pivot_table(index=['scale', 'pair'], columns='group', values='eig2', aggfunc='first')
    rows = []
    for (sc, pr), r in w.iterrows():
        g = r.dropna()
        if len(g) != 2: continue
        ge = [k for k in g.index if k in enr]
        if pr != 'val_gp' and len(ge) == 1:
            ne = [k for k in g.index if k not in enr][0]
            rows.append((sc, pr, 'enr>non', g[ge[0]] > g[ne]))
        elif pr == 'val_gp':
            rows.append((sc, pr, 'val>gp', g['validation'] > g['genpop']))
    t = pd.DataFrame(rows, columns=['scale', 'pair', 'cmp', 'larger'])
    enr_c = t[t.cmp == 'enr>non']; val_c = t[t.cmp == 'val>gp']
    check('enriched-vs-non cells / enriched larger', (len(enr_c), int(enr_c.larger.sum())), (13, 13))
    check('val_gp cells / validation larger', (len(val_c), int(val_c.larger.sum())), (5, 4))
    ex = val_c[~val_c.larger].scale.tolist()
    check('val_gp exception', ex, ['hyposomnia'])
    g = w.loc[('hyposomnia', 'val_gp')]
    check('hyposomnia val/gp eig2', (g['validation'], g['genpop']), (.487, .684), 5e-4)


def N19():
    print('== N19: convdiv null / half-sample SD ==')
    d = pd.concat([pd.read_csv(f'data/core_effects/convdiv_{f}.csv') for f in ['full_scale', 'gp_en', 'triple', 'en_val']])
    d = d[d.hypothesis.isin(['D2', 'D3', 'D4', 'D5'])]
    check('perm_null_sd min/max', (round(d.perm_null_sd.min(), 3), round(d.perm_null_sd.max(), 3)), (.011, .019), 5e-4)
    check('half_sample_sd min/max', (round(d.half_sample_sd.min(), 3), round(d.half_sample_sd.max(), 3)), (.023, .029), 5e-4)


def N20():
    print('== N20: three-valued sensitivity n ==')
    for f in ['gp_en', 'full_scale']:
        lit = pd.read_csv(f'data/core_effects/convdiv_{f}.csv').set_index('hypothesis')
        tv = pd.read_csv(f'data/core_effects/convdiv_{f}_pna_three_valued.csv').set_index('hypothesis')
        for h, st in [('C7', (787, 782)), ('D2', (783, 779)), ('D3', (783, 779))]:
            check(f'{f} {h} n three-valued/literal', (int(tv.loc[h, 'n']), int(lit.loc[h, 'n'])), st)
    check('gp_en D2 literal/three-valued', (round(pd.read_csv('data/core_effects/convdiv_gp_en.csv').set_index('hypothesis').loc['D2', 'statistic'], 3),
          round(pd.read_csv('data/core_effects/convdiv_gp_en_pna_three_valued.csv').set_index('hypothesis').loc['D2', 'statistic'], 3)), (.160, .153), 5e-4)


for fn in [N1, N2, N3, N6, N7, N9, N13, N14, N15, N16, N17, N18, N19, N20]:
    fn()
print('\n== TALLY ==')
bad = [l for l, ok in RESULTS if not ok]
print(f'{len(RESULTS) - len(bad)} PASS, {len(bad)} FAIL of {len(RESULTS)}')
for l in bad:
    print('  FAIL:', l)
