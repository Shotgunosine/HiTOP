#!/usr/bin/env python
"""Remove the YouGov case ID and unused demographic fields from the two survey exports.

The exports as delivered by YouGov carry `caseid` (YouGov's panel case number),
`inputstate` (state of residence), and education, marital status, family income and
children under 18. No analysis uses them: `caseid` served only as the subject label
for the ICCs and the others are not read anywhere. Removing them lowers the chance
that a respondent could be singled out from the demographic fields. This script
writes the versions that are tracked in the repository:

    caseid      replaced by `subject_id`, an arbitrary label (gp0001..., en0001...)
                in the row order of the export; it carries no information
    inputstate, educ, marstat, faminc_new, child18
                dropped

Row order is unchanged (the seeded permutation tests depend on it). Everything else
is byte-for-byte the delivered value.

It needs the original exports, which are NOT in the repository, in
data/_original_identified/. It is kept as the record of what was changed.

    python notebooks/deidentify_raw_exports.py
"""
from pathlib import Path

import pandas as pd

DATA = Path(__file__).resolve().parents[1] / 'data'
SRC = DATA / '_original_identified'
FILES = {'gp': 'NIMH0007_genpop_num_OUTPUT_public.csv',
         'en': 'NIMH0007_mental_health_num_OUTPUT_public.csv'}
DROP = ['inputstate', 'educ', 'marstat', 'faminc_new', 'child18']


def main():
    for prefix, name in FILES.items():
        # read everything as text so no value is reformatted on the way through
        d = pd.read_csv(SRC / name, dtype=str, keep_default_na=False)
        assert d.caseid.is_unique and len(d) < 10000
        ids = [f'{prefix}{i + 1:04d}' for i in range(len(d))]
        out = d.drop(columns=DROP).rename(columns={'caseid': 'subject_id'})
        out['subject_id'] = ids
        out.to_csv(DATA / name, index=False)
        print(f'{name}: {len(out)} rows, {d.shape[1]} -> {out.shape[1]} columns; '
              f'dropped {DROP}, caseid -> subject_id')


if __name__ == '__main__':
    main()
