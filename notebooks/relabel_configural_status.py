#!/usr/bin/env python
"""Add an explicit configural status to the SAVED ladder tables (no model is refit).

Background (HANDOFF_review_findings_and_fixes.md F7; HANDOFF_review_audit_addendum.md):
a one-factor model on three items is saturated (df = 0), so its configural permutation
p-value compares floating-point residue. The ladder code now skips that test and records
'not_testable' (hitop_cfa.fit / stepwise_* / exhaustive), but the tables saved before that
change still carry a meaningless pconfig for every 3-item set. This script adds two columns
to each saved table, leaving every existing column untouched:

    n_items        number of items in the set that was tested
    config_status  pass | rescued | fail | not_testable | nonconverged
                   (see hitop_cfa.ladder)

For 'not_testable' rows the recorded pconfig is kept for the record but must not be
reported; read these tables through hitop_cfa.ladder.first_failing_level.
Idempotent. Tables written by the pipeline after the fix already carry config_status and
are left as they are.

Run inside pixi:  pixi run python notebooks/relabel_configural_status.py
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from hitop_cfa.ladder import configural_status  # noqa: E402
from hitop_cfa.scales import ORIG_ITEMS, OTHER_SCALES  # noqa: E402
from run_sr_subsets import SR_SUBSETS  # noqa: E402

DATA = ROOT / 'data'
FULL = {s: len(f.split('=~', 1)[1].split('+')) for s, f in {**ORIG_ITEMS, **OTHER_SCALES}.items()}


def relabel(path, n_items_of):
    df = pd.read_csv(path)
    if 'config_status' in df.columns and 'n_items' in df.columns and df.config_status.notna().all():
        print(f'{path.relative_to(ROOT)}: already labelled')
        return
    df['n_items'] = [n_items_of(s) for s in df.scale]
    df = df.drop(columns=['config_status'], errors='ignore')
    df['config_status'] = [configural_status(r, n_items=r['n_items']) for _, r in df.iterrows()]
    df.to_csv(path, index=False)
    print(f'{path.relative_to(ROOT)}: {df.config_status.value_counts().to_dict()}')


def main():
    for path in sorted(DATA.glob('cfa*/orig_cfa_res.csv')) + [DATA / 'cfa' / 'other_orig_cfa_res.csv']:
        relabel(path, lambda s: FULL[s])
    for path in sorted(DATA.glob('cfa*/final_cores_strict_report.csv')):
        cores = pd.read_pickle(path.parent / 'stepwise_scalar.pkl')
        sizes = {r.scale: len(r.item_nos) for r in cores.itertuples() if isinstance(r.core_level, str)}
        relabel(path, lambda s, sizes=sizes: sizes[s])
    relabel(DATA / 'cfa_sr_subsets' / 'sr_cfa_res.csv', lambda s: len(SR_SUBSETS[s]['items']))


if __name__ == '__main__':
    main()
