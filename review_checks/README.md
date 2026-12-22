# review_checks

Scripts that back specific numbers in `RESULTS.md` or constants in `hitop_cfa`,
and small tools for running and editing the notebooks. The full record of the
2026-11 code reviews (findings, audits and their check scripts) is at the git
tag `PreCut`.

Run from the repository root with the pixi environment on the path:

    export PATH="$PWD/.pixi/envs/default/bin:$PATH" R_HOME="$PWD/.pixi/envs/default/lib/R"
    unset R_LIBS   # a personal R library here would shadow the project packages

| File | What it supports |
|---|---|
| `c2_bootstrap_check.py` | The D3 base-rate calculation (binormal model) and checks of the bootstrap tests of equality |
| `n6_d5_seed_stability_full.py` | D4/D5 over ten permutation seeds, and the pooled p-values (about 11 min) |
| `f7_scan.py <output dir>` | Largest loading in every baseline and core fit; basis of `DEGENERATE_LOADING_BOUND` in `hitop_cfa.measeq`. Needs `TMPDIR` set |
| `perm_sim.R`, `perm_sim_summary.R` | Calibration simulation of the permutation ladder, and its summary. The full-size run on Biowulf is described in `hpc/HANDOFF_perm_calibration.md` |
| `tools/run_notebook_inprocess.py` | Executes a notebook without a Jupyter kernel |
| `tools/nbpatch.py`, `tools/nbout.py` | Scripted edits to notebook cells; print a notebook's stored outputs |
