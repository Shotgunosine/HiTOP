"""Review check (finding F4): one-sided vs two-sided permutation p-values for the divergent
hypotheses, recomputed from the saved permutation tables (row 0 / pid == -1 is the observed
statistic; it is counted in the reference set, as the pipeline does).
Run from the repo root:  python review_checks/check_twosided.py"""
import numpy as np, pandas as pd
DH = ['d1', 'd2', 'd3', 'd4', 'd5', 'exd4', 'exd5']
rows = []
for s in ['full_scale', 'gp_en', 'triple', 'en_val']:
    pr = pd.read_pickle(f'data/core_effects/divergent_perm_res_{s}.pkl').reset_index(drop=True)
    bt = pd.read_pickle(f'data/core_effects/divergent_boot_res_{s}.pkl')
    assert pr.loc[0, 'pid'] == -1
    for h in DH:
        obs, x = pr.loc[0, h], pr[h].values
        p_up, p_lo = (x >= obs).mean(), (x <= obs).mean()
        rows.append(dict(scoring=s, h=h, obs=obs, perm_mean=x[1:].mean(),
                         p_one_sided=p_up,                              # as reported
                         p_two_equal_tail=min(1.0, 2 * min(p_up, p_lo)),  # proposed
                         p_two_abs=(np.abs(x) >= abs(obs)).mean(),      # assumes a null centred on 0
                         p_two_centred=(np.abs(x - x[1:].mean()) >= abs(obs - x[1:].mean())).mean(),
                         subsample_sd=bt[h].std(), ci_lo=bt[h].quantile(.025), ci_hi=bt[h].quantile(.975)))
out = pd.DataFrame(rows)
pd.set_option('display.width', 250)
print(out.round(4).to_string(index=False))
a = .05
out['sig_one'] = (out.p_one_sided < a) & (out.obs > 0)
for c in ['p_two_equal_tail', 'p_two_abs', 'p_two_centred']:
    out['sig'] = out[c] < a
    ch = out[(out.sig != out.sig_one)]
    print(f'\nverdict changes vs one-sided under {c}:')
    print(ch[['scoring', 'h', 'obs', 'p_one_sided', c]].round(4).to_string(index=False) if len(ch) else '  none')
