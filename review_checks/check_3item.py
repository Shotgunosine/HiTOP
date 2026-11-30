import os, glob
os.environ.setdefault("OMP_NUM_THREADS", "1")
import pandas as pd, numpy as np
import hitop_cfa
from hitop_cfa.r_env import ro, silence_r, set_seeds
from hitop_cfa.fit import push_model_to_r, permute_measeq_with_retry, extract_p
from hitop_cfa.measeq import fit_measeq_level
silence_r()
fin = 'data/finaldata/'
gp = pd.read_csv(fin + 'dat_gp_grid1st_full.csv'); en = pd.read_csv(fin + 'dat_en_grid1st_full.csv'); val = pd.read_csv(fin + 'dat_val.csv')
tmp = os.environ['TMPDIR'] + '/c3.csv'
for label, data, items in [('appetite_loss gp_en', pd.concat([gp, en]), ['hitop280', 'hitop283', 'hitop109']),
                           ('panic{104,211,215} gp_en', pd.concat([gp, en]), ['hitop104', 'hitop211', 'hitop215']),
                           ('indecisiveness val_gp', pd.concat([val, gp]), ['hitop21', 'hitop90', 'hitop95'])]:
    set_seeds(12345)
    push_model_to_r('f', items, data, tmp)
    fit = fit_measeq_level(items, None, r_fit_name='fit_configural')
    fm = ro.r('lavaan::fitMeasures(fit_configural, c("chisq","df","chisq.scaled","cfi.robust","tli.robust","rmsea.robust"))')
    out = permute_measeq_with_retry(200, 8, con=fit)
    ro.globalenv['o'] = out
    dist = np.asarray(ro.r('o@AFI.dist[,1]'))
    print(f"{label}: chisq={fm[0]:.3e} df={fm[1]:.0f} cfi.rob={fm[3]} tli.rob={fm[4]} rmsea.rob={fm[5]} | perm p={extract_p(out):.3f}; "
          f"perm chisq range [{np.nanmin(dist):.2e}, {np.nanmax(dist):.2e}]")
# how often did 3-item combos get a configural verdict in the exhaustive searches?
rows = []
for f in sorted(glob.glob('data/cfa/exhaustive_progress_*.pkl')):
    st = pd.read_pickle(f)
    for (size, com), rec in st['tested'].items():
        if size != 3: continue
        for r in rec.get('records') or []:
            if r['level'] == 'configural':
                rows.append(dict(scale=st['scale'], pair=r['pair'], status=r['status'], perm_p=r['perm_p']))
d = pd.DataFrame(rows)
print('\n3-item configural records in exhaustive searches:', len(d))
print(d.groupby('status').size().to_string())
p = d.perm_p.dropna().astype(float)
print('perm p < .05 share:', round((p < .05).mean(), 3), ' quantiles:', p.quantile([.05, .25, .5, .75, .95]).round(3).tolist())
print(d[d.status != 'pass'].groupby(['scale', 'pair', 'status']).size().to_string())
