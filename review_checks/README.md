# review_checks

Scripts and small outputs behind the 2026-11 code review, its audit, and the fixes that
followed. See `HANDOFF_review_findings_and_fixes.md`, `HANDOFF_review_audit_addendum.md`
and the "Provenance" section of `RESULTS.md`.

Run from the repository root with the pixi environment on the path:

    export PATH="$PWD/.pixi/envs/default/bin:$PATH" R_HOME="$PWD/.pixi/envs/default/lib/R"

- **Pre-fix evidence** (`check_dif.py`, `check_atten.py`, `check_convdiv.py`,
  `check_twosided.py`, `check_tables.py`, `check_3item*.py`, `perm_sim.R`, and `audit/`).
  These document the state of the code and tables *before* the fixes. Several read
  result tables that have since been regenerated with different columns, so they will not
  all run against the current `data/`; the tables they were run on are in
  `data/_backup_pre_review_fixes_20261113/`. Exception: `audit/n4_all_cells.py` (added
  2026-11-24) runs against the current code.
- **Post-fix checks**: `check_fix_effect_size.py` (the corrected effect-size function
  against the auditor's independent implementation, all 48 cells) and
  `check_d4d5_stability.py` (D4/D5 over permutation seeds and tie-breaking noise draws;
  corrected 2026-11-24 to request every hypothesis, so that its seed-12345 row is the
  reported run -- see finding N8).
- **tools/**: `nbpatch.py` (scripted edits to notebook cell sources), `nbout.py` (print a
  notebook's stored outputs), and `run_notebook_inprocess.py` (execute a notebook without a
  Jupyter kernel, for environments where a kernel cannot open a socket).
- **Second review, after the fixes** (`second_review/`; findings N1–N20 in section 10 of
  `HANDOFF_review_findings_and_fixes.md`), all against the current `data/`:
  `check_tables_n.py` (N1–N3, N6, N7, N9, N13–N20 from saved tables, no R),
  `n4_interval_methods.py` (percentile vs bias-corrected, basic and normal intervals for the
  PHQ-8 gp_en net bias, on the repo's own parameter draws; ~10 s),
  `n5_lfl_all_transitions.py` (like-for-like vs all-transition rank correlations; saved
  tables only), `n6_d5_seed_stability_full.py` (D4/D5/exd seed stability over ten
  seeds with every hypothesis requested, so seed 12345 reproduces the reported run; it ends
  with the p pooled over the ten seeds and its Monte Carlo interval, added 2026-11-24;
  ~11 min)
  and `n8_rng_subset.py` (full vs restricted `run_divergent` calls with the
  same seed; ~1 min on 14 workers).

- **Audit of the second review and its fixes (2026-11-24)**: section 10 of
  `HANDOFF_review_audit_addendum.md`. `audit/n4_all_cells.py` extends the N4 interval check
  to all 48 cells, both anchors and the item-level counts (percentile, bias-corrected, basic
  and normal intervals on the repo's own draws; ~2 min). The tables as they stood before
  these fixes are in `data/_backup_pre_n_fixes_20261124/`.

- **Third review (2026-11-30)**: `codex/REVIEW.md` (findings C1-C5, by an independent
  reviewer) with its scripts and outputs in `codex/`. Checks of those findings, in `audit/`:
  `c1_paired_permutation.py <gp|en> <scale> [n_perm]` (row-shuffle vs within-person
  permutation for the wave comparisons; a few minutes per cell at 300 permutations;
  writes `c1_<cohort>_<scale>.csv`), `c2_bootstrap_check.py` (helpers behind
  `bootstrap_divergent`, why mutual information is not bootstrapped, and the D3 base-rate
  calculation; ~1 min) and `c4_interval_coverage.py` (coverage of percentile and
  bias-corrected intervals under the balanced and median anchors in a simple simulation;
  ~1 min). The validity tables as they stood before the bootstrap tests were added are in
  `data/_backup_pre_codex_fixes_20261130/`.
