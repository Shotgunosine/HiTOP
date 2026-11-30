"""Audit summaries: reproduces the numbers quoted in HANDOFF_review_audit_addendum.md from the audit
outputs in this folder and the saved tables under data/. No R needed.
Run from the repo root:  python review_checks/audit/summaries.py"""
import os
import numpy as np, pandas as pd
from scipy import stats

H = os.path.dirname(os.path.abspath(__file__)) + '/'
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 60); pd.set_option('display.max_rows', 200)
DH = ['d1', 'd2', 'd3', 'd4', 'd5', 'exd4', 'exd5']
MAIN = ['val_gp', 'val_en', 'gp_en']
excl0 = lambda lo, hi: (lo > 0) | (hi < 0)


def f1f2():
    print('=' * 20, 'F1 / F2: DIF effect sizes (repo = as coded; fix = theta2 in group-2 curves; fixmed = fix + median anchor)')
    c = pd.read_csv(H + 'f1f2_cells.csv'); it = pd.read_csv(H + 'f1f2_items.csv')
    m = c[c.pair.isin(MAIN)].merge(pd.read_csv('data/practical_significance/dif_all_cells.csv'), on=['pair', 'scale'])
    print('repo mode vs saved dif_all_cells.csv, max abs diff: net %.1e, CI %.1e, gross %.1e, max dMACS %.1e' % (
        (m.repo_net - m.net_bias_pts).abs().max(), max((m.repo_net_lo - m.net_lo).abs().max(), (m.repo_net_hi - m.net_hi).abs().max()),
        (m.repo_gross - m.gross_bias_pts).abs().max(), (m.repo_maxdmacs_totsd - m.max_dmacs).abs().max()))
    print('theta2 range %.2f-%.2f | implied minus observed focal mean (points): repo max %.3f median %.3f; with theta2 max %.3f; reference max %.3f' % (
        c.th2_min.min(), c.th2_max.max(), (c.repo_m2 - c.obs2).abs().max(), (c.repo_m2 - c.obs2).abs().median(),
        (c.fix_m2 - c.obs2).abs().max(), (c.fix_m1 - c.obs1).abs().max()))
    f = c[c.pair.isin(MAIN)].copy()
    viol = pd.read_csv('data/effect_sizes/pairwise_dif_summary.csv')[['scale', 'pair']]
    v = viol.merge(c, on=['scale', 'pair'])
    for tag in ['repo', 'fix', 'fixmed']:
        ex = excl0(f[f'{tag}_net_lo'], f[f'{tag}_net_hi']); g = 100 * f[f'{tag}_gross'] / f.smax; n = 100 * f[f'{tag}_net'] / f.smax
        dm = f[f'{tag}_maxdmacs_totsd'] if tag == 'repo' else f[f'{tag}_maxdmacs_pwsd']
        print(f'\n[{tag}] net CI excludes 0: {int(ex.sum())}/48 cells, {int(excl0(v[tag + "_net_lo"], v[tag + "_net_hi"]).sum())}/49 violations | '
              f'gross % median {g.median():.2f} max {g.max():.2f} (>=5%: {int((g >= 5).sum())}) | |net| % median {n.abs().median():.2f} max {n.abs().max():.2f} | '
              f'max dMACS {dm.max():.3f} (cells >= .40: {int((dm >= .40).sum())}, >= .20: {int((dm >= .20).sum())})')
        print(f[ex].assign(net_pct=n[ex])[['pair', 'scale', f'{tag}_net', f'{tag}_net_lo', f'{tag}_net_hi', 'net_pct']].round(3).to_string(index=False))
        s = it[it.tag == tag].merge(viol, on=['scale', 'pair'])
        print(f'   49 violations: item d CI excludes 0 in {int(excl0(s.d_lo, s.d_hi).sum())}/{len(s)}; signed-bias CI in {int(excl0(s.s_lo, s.s_hi).sum())}/{len(s)}')
        cons = (dm >= .40) | (g >= 5) | ex
        print('   F3 DIF-only "consequential" cells:', [f'{p}/{sc}' for p, sc in zip(f.pair[cons], f.scale[cons])])
    f['lo'] = 100 * f.anc_net_min / f.smax; f['hi'] = 100 * f.anc_net_max / f.smax; f['w'] = f.hi - f.lo
    print(f'\nsingle-item anchor range of net bias (% of range, with theta2): contains 0 in {int(((f.lo < 0) & (f.hi > 0)).sum())}/48; narrowest and widest:')
    print(f.sort_values('w')[['pair', 'scale', 'k', 'lo', 'hi']].round(2).iloc[[0, -2, -1]].to_string(index=False))


def f3():
    print('\n' + '=' * 20, 'F3: composition of the practical-significance composite (saved table)')
    c = pd.read_csv('data/practical_significance/cells_effects_and_rules.csv')
    dif = (c.max_dmacs >= .40) | (c.gross_bias_pct >= 5) | c.net_ci_excl0.astype(bool); att = c.attenuation.fillna(1.0) <= .90
    print('any %d = DIF criteria %d + attenuation only %d | attenuation available for %d cells | configural failures %d, of which atten <= .90: %d' % (
        (dif | att).sum(), dif.sum(), (att & ~dif).sum(), c.attenuation.notna().sum(), (c.perm_fail == 'configural').sum(), ((c.perm_fail == 'configural') & att).sum()))
    print('atten <= .90 but not a configural failure in its own pair:', [f'{p}/{s} ({v})' for p, s, v in zip(c.pair[att], c.scale[att], c.perm_fail[att]) if v != 'configural'])


def f4f5():
    print('\n' + '=' * 20, 'F4 / F5: p-values and intervals from the saved permutation and subsample tables')
    rows = []
    for s in ['full_scale', 'gp_en', 'triple', 'en_val']:
        pr = pd.read_pickle(f'data/core_effects/divergent_perm_res_{s}.pkl').reset_index(drop=True)
        bt = pd.read_pickle(f'data/core_effects/divergent_boot_res_{s}.pkl')
        for h in DH:
            x = pr[h].values; obs = x[0]; pu, pl = (x >= obs).mean(), (x <= obs).mean(); dev = bt[h].values - bt[h].mean()
            rows.append(dict(scoring=s, h=h, obs=obs, null_mean=x[1:].mean(), null_sd=x[1:].std(ddof=1), p_one=pu, p_equal_tail=min(1, 2 * min(pu, pl)),
                             p_abs=(np.abs(x) >= abs(obs)).mean(), repo_lo=np.percentile(bt[h], 2.5), repo_hi=np.percentile(bt[h], 97.5),
                             x2_lo=obs + 2 * np.percentile(dev, 2.5), x2_hi=obs + 2 * np.percentile(dev, 97.5),
                             sup_sign=(min(1, 2 * min(pu, pl)) < .05) and obs > 0, sup_tail=2 * pu < .05, rev_tail=2 * pl < .05))
    o = pd.DataFrame(rows)
    print(o[['scoring', 'h', 'obs', 'null_mean', 'null_sd', 'p_one', 'p_equal_tail', 'p_abs', 'repo_lo', 'repo_hi', 'x2_lo', 'x2_hi', 'sup_tail', 'rev_tail']].round(4).to_string(index=False))
    print('rows where "sign of statistic" and "which tail" support rules differ:', int((o.sup_sign != o.sup_tail).sum()),
          '| intervals excluding 0: repo', int(excl0(o.repo_lo, o.repo_hi).sum()), ' x2', int(excl0(o.x2_lo, o.x2_hi).sum()), 'of', len(o))


def seed_noise():
    print('\n' + '=' * 20, 'A1: tie-breaking (seed) noise of the MI statistics, full-scale scoring; and the F5 scale factor')
    e = pd.read_csv(H + 'f4f5_seed_noise.csv'); seed = e[e.kind == 'seed']
    pr = pd.read_pickle('data/core_effects/divergent_perm_res_full_scale.pkl').reset_index(drop=True); obs = pr.iloc[0]; perm = pr.iloc[1:]
    fs = [0.5, 0.65, 0.8, 0.9]; rows = []
    for h in DH:
        x = perm[h].values
        pu = np.array([(1 + (x >= v).sum()) / (1 + len(x)) for v in seed[h]]); pl = np.array([(1 + (x <= v).sum()) / (1 + len(x)) for v in seed[h]])
        var = [e[e.kind == f'sub{f}'][h].var() for f in fs]; a, b = np.polyfit([(1 - f) / f for f in fs], var, 1)
        tot = np.sqrt(max(a, 0) + max(b, 0)); half = e[e.kind == 'sub0.5'][h]; s80 = e[e.kind == 'sub0.8'][h]
        hl, hh = obs[h] + np.percentile(half - half.mean(), [2.5, 97.5])
        rows.append(dict(h=h, reported=obs[h], seed_mean=seed[h].mean(), seed_sd=seed[h].std(), roworder_sd=e[e.kind == 'roworder'][h].std(), null_sd=x.std(),
                         one_sided_sup=(pu < .05).mean(), two_sided_sup=(2 * pu < .05).mean(), two_sided_rev=(2 * pl < .05).mean(),
                         sampling_sd=np.sqrt(max(a, 0)), noise_sd_fit=np.sqrt(max(b, 0)), total_sd=tot, repo_sd=s80.std(), x2_sd=2 * s80.std(), half_sd=half.std(),
                         boot_sd=e[e.kind == 'boot'][h].std(), repo_over_total=s80.std() / tot, x2_over_total=2 * s80.std() / tot, half_over_total=half.std() / tot,
                         half_lo=hl, half_hi=hh))
    o = pd.DataFrame(rows)
    print(o[['h', 'reported', 'seed_mean', 'seed_sd', 'roworder_sd', 'null_sd', 'one_sided_sup', 'two_sided_sup', 'two_sided_rev']].round(4).to_string(index=False))
    print(o[['h', 'sampling_sd', 'noise_sd_fit', 'total_sd', 'repo_sd', 'x2_sd', 'half_sd', 'boot_sd', 'repo_over_total', 'x2_over_total', 'half_over_total', 'half_lo', 'half_hi']].round(4).to_string(index=False))
    print('implied full-sample SD = subsample SD * sqrt(f/(1-f)) at f = .5/.65/.8/.9 (flat if the scaling law holds):')
    for h in DH: print('  ', h, ' '.join('%.4f' % (e[e.kind == f'sub{f}'][h].std() * np.sqrt(f / (1 - f))) for f in fs))


def f6():
    print('\n' + '=' * 20, 'F6: prefer-not-to-answer counts and exclusions per analysis')
    for nm, fn in [('GP', 'data/finaldata/dat_gp_grid1st_full.csv'), ('EN', 'data/finaldata/dat_en_grid1st_full.csv')]:
        d = pd.read_csv(fn, low_memory=False)
        pm = (d.mood_yn == 933) | (d.mood_bothered_orig == 933); pa = d.anxiety_yn.isin([3, 933]) | (d.anxiety_bothered_orig == 933)
        pt = (d.attention_yn == 933) | (d.attention_bothered_orig == 933); mb, ab = d.mood_bothered.astype(bool), d.anxiety_bothered.astype(bool)
        und = (pm & ~ab) | (pa & ~mb)
        print(f'{nm} n={len(d)}: non-answer mood {int(pm.sum())}, anxiety {int(pa.sum())} (anxiety_yn==3: {int((d.anxiety_yn == 3).sum())}), attention {int(pt.sum())}, any {int((pm | pa | pt).sum())} | '
              f'excluded C7: three-valued OR {int(und.sum())}, literal {int((pm | pa).sum())} | D2/D3: OR {int((und | pt).sum())}, literal {int((pm | pa | pt).sum())} | D4/D5: {int((pm | pa).sum())}')


def f7():
    print('\n' + '=' * 20, 'F7: 3-item configural fits and the degenerate-fit scan')
    s = pd.read_csv(H + 'f7_scan.csv'); c = s[s.converged]; t = c[(c.k == 3) & (c.level == 'configural')]
    print('fits', len(s), s.set.value_counts().to_dict(), '| non-converged', int((~s.converged).sum()))
    print('3-item configural fits: %d, df %s, max chisq %.1e, robust CFI/TLI/RMSEA %s/%s/%s' % (len(t), sorted(t.df.unique()), t.chisq.max(), t.cfi_rob.unique(), t.tli_rob.unique(), t.rmsea_rob.unique()))
    print(c[c.set == 'baseline'].groupby(['k', 'level']).df.first().unstack().reindex(columns=['configural', 'thresholds', 'metric', 'scalar', 'strict']).astype(int).to_string())
    flag = (c.max_abs_lam > 10) | (c.min_theta <= .02) | (c.max_theta > 25) | (c.min_psi <= .02) | (c.max_psi > 25) | (c.n_na_se > 0) | (~c.post_check) | (c.min_lam < 0)
    print('flagged as possibly degenerate: %d of %d | max |loading| %.2f, residual variances %.2f-%.2f, factor variances %.2f-%.2f, max SE %.2f' % (
        flag.sum(), len(c), c.max_abs_lam.max(), c.min_theta.min(), c.max_theta.max(), c.min_psi.min(), c.max_psi.max(), c.max_se.max()))


def sim():
    print('\n' + '=' * 20, 'Section 8: permutation simulation, rejections at .05 per 100 replicates (configural, thresholds, metric, scalar, strict)')
    k = N = 0
    for cnd in ['control', 'gp_en', 'val_gp']:
        d = pd.read_csv(f'review_checks/sim_{cnd}.csv').dropna(); r = (d < .05).sum()
        print(f'{cnd:8s} n={len(d)} | permutation {[int(r[c]) for c in d.columns if c.startswith("perm_")]} | parametric {[int(r[c]) for c in d.columns if c.startswith("param_")]}')
        if cnd != 'control':
            pc = [c for c in d.columns if c.startswith('perm_')][1:]; k += int((d[pc] < .05).sum().sum()); N += d[pc].size
    print('delta steps pooled over the two non-exchangeable conditions: %d/%d = %.3f (one-sided binomial p vs .05 = %.3f, ignoring dependence within replicates)' % (k, N, k / N, stats.binom.sf(k - 1, N, .05)))


if __name__ == '__main__':
    f1f2(); f3(); f4f5(); seed_noise(); f6(); f7(); sim()
