"""Reading a saved invariance ladder: one shared definition of the configural
status and of the first failing level.

Before the 2026-11 review three notebooks inferred these separately from the
pattern of p-values, in three slightly different ways. They agreed only
because no baseline row happened to be rescued by the secondary criteria.
Use these functions instead.

A ladder row has the permutation p-values pconfig, pthresholds, pmetric,
pscalar, pstrict (NaN = not tested) and, in tables written after the review,
an explicit ``config_status`` column:

    pass          configural permutation p >= .05
    rescued       p < .05 but robust CFI/TLI/RMSEA met the secondary criteria,
                  so the ladder continued
    fail          p < .05 and the secondary criteria failed
    not_testable  the configural model is saturated (df = 0: a one-factor
                  model on three items). No permutation is run; the level is
                  an assumption, not a result, and the ladder continues
    nonconverged  the configural model did not converge (or was degenerate)
"""
import pandas as pd

LEVELS = ['configural', 'thresholds', 'metric', 'scalar', 'strict']
PCOLS = dict(zip(LEVELS, ['pconfig', 'pthresholds', 'pmetric', 'pscalar',
                          'pstrict']))
CONFIG_CONTINUES = ('pass', 'rescued', 'not_testable', 'assumed')


def _get(row, key):
    try:
        v = row[key]
    except (KeyError, IndexError):
        return None
    if v is None or (isinstance(v, str) and v.strip() in ('', 'NA')):
        return None          # 'NA' is how untested levels are recorded
    return None if (not isinstance(v, str) and pd.isna(v)) else v


def configural_status(row, n_items=None):
    """Configural status of a ladder row (see module docstring).

    Uses the row's ``config_status`` when present. Otherwise infers it:
    a 3-item set (``n_items`` argument or the row's ``n_items``) is
    'not_testable' whatever p was recorded for it; a missing pconfig is
    'nonconverged'; p >= .05 is 'pass'; p < .05 is 'rescued' if the
    thresholds level was tested and 'fail' if not."""
    status = _get(row, 'config_status')
    if status is not None:
        return status
    k = n_items if n_items is not None else _get(row, 'n_items')
    p = _get(row, 'pconfig')
    thresholds_tested = _get(row, 'pthresholds') is not None
    if p is None:
        return 'not_testable' if (k == 3 and thresholds_tested) else 'nonconverged'
    if k is not None and int(k) == 3:
        return 'not_testable'
    if float(p) >= 0.05:
        return 'pass'
    return 'rescued' if thresholds_tested else 'fail'


def first_failing_level(row, max_level='strict', n_items=None, alpha=0.05):
    """First level at which the ladder stops, or None if every level up to
    ``max_level`` was tested and passed. A level that was reached but has no
    p-value (model non-convergence mid-ladder) counts as failing."""
    if configural_status(row, n_items) not in CONFIG_CONTINUES:
        return 'configural'
    for level in LEVELS[1:LEVELS.index(max_level) + 1]:
        p = _get(row, PCOLS[level])
        if p is None or float(p) < alpha:
            return level
    return None


def highest_level_passed(row, n_items=None, alpha=0.05):
    """Number of levels passed, 0 (fails configural) to 5 (passes strict).
    A 'not_testable' configural level counts as passed-by-assumption."""
    fail = first_failing_level(row, n_items=n_items, alpha=alpha)
    return len(LEVELS) if fail is None else LEVELS.index(fail)
