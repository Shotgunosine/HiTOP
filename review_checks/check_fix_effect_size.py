"""Post-fix check: run the NEW hitop_cfa.dif_effect_sizes on all 48 cells and compare with
the auditor's independent re-implementation (review_checks/audit/f1f2_cells.csv).
Run from the repo root:  python review_checks/check_fix_effect_size.py"""
import os, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
from hitop_cfa import dif_effect_sizes, summary_row
from hitop_cfa.r_env import silence_r
from hitop_cfa.scales import OTHER_SCALES, ORIG_ITEMS
silence_r()
fin = 'data/finaldata/'
val = pd.read_csv(fin + 'dat_val.csv'); gp = pd.read_csv(fin + 'dat_gp_grid1st_full.csv'); en = pd.read_csv(fin + 'dat_en_grid1st_full.csv')
datasets = {'val_gp': pd.concat([val, gp]), 'val_en': pd.concat([val, en]), 'gp_en': pd.concat([gp, en])}
tmp = os.environ['TMPDIR'] + '/fixchk.csv'
rows = []; t0 = time.time()
for pair, data in datasets.items():
    for scale, f in ({**OTHER_SCALES, **ORIG_ITEMS} if pair == 'gp_en' else ORIG_ITEMS).items():
        items = f.split('=~', 1)[1].strip().split(' + ')
        pi, s = dif_effect_sizes(scale, items, data, tmp)
        rows.append(dict(pair=pair, scale=scale, **summary_row(s, pi)))
new = pd.DataFrame(rows)
print(f'{len(new)} cells in {time.time() - t0:.0f}s; worst mean miss g1 {new.mean_miss_g1.abs().max()}, g2 {new.mean_miss_g2.abs().max()}')
a = pd.read_csv('review_checks/audit/f1f2_cells.csv')
m = new.merge(a, on=['pair', 'scale'])
print('matched cells', len(m))
for mine, theirs, scale_by in [('net_bias_pts', 'fix_net', 1), ('gross_bias_pts', 'fix_gross', 1), ('alpha', 'fix_alpha', 1),
                               ('net_lo', 'fix_net_lo', 1), ('net_hi', 'fix_net_hi', 1), ('net_median_pts', 'fixmed_net', 1),
                               ('max_dMACS', 'fix_maxdmacs_pwsd', 1)]:
    print(f'  max |{mine} - {theirs}| = {(m[mine] - m[theirs]).abs().max():.4f}')
print('  anchor range: max diff', (m.net_anchor_min_pct - 100 * m.anc_net_min / m.scale_max).abs().max().round(3),
      (m.net_anchor_max_pct - 100 * m.anc_net_max / m.scale_max).abs().max().round(3), '(pct of range; audit units assumed points)')
pd.set_option('display.width', 250)
print('\nnet-bias CIs excluding zero (balanced):'); print(new[new.net_ci_excl0][['pair', 'scale', 'net_bias_pts', 'net_lo', 'net_hi']].to_string(index=False))
print('net-bias CIs excluding zero (median anchor):'); print(new[new.net_median_ci_excl0][['pair', 'scale', 'net_median_pts', 'net_median_lo', 'net_median_hi']].to_string(index=False))
print('anchor range spans zero in', int(((new.net_anchor_min_pct < 0) & (new.net_anchor_max_pct > 0)).sum()), 'of', len(new), 'cells')
print('gross % median/max', new.gross_bias_pct.median(), new.gross_bias_pct.max(), '| cells >= 5%:', int((new.gross_bias_pct >= 5).sum()),
      '| |net| % median/max', new.net_bias_pct.abs().median(), new.net_bias_pct.abs().max(), '| max dMACS', new.max_dMACS.max())
