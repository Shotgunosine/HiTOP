
# HiTOP_validation_submission

This is a repo for code accompanying the manuscript "Test-Retest reliability and measurement invariance of a subset of the HiTOP internalizing scales with a two-week time window"

# Authors

[Marie Zelenina](https://github.com/mariezelenina)

Francisco Pereira

[Dylan M. Nielson](https://github.com/Shotgunosine)

# Preregistration

- https://osf.io/xpa7v/

# Abstract

This is the repository for the code used for the manuscript "Test-Retest reliability and measurement invariance of a subset of the HiTOP internalizing scales with a two-week time window". 

The Hierarchical Taxonomy of Psychopathology (HiTOP) is a novel way of measuring psychopathology, which addresses problems of existing measures.
The validated HiTOP scales have a 1-year assessment window. This poses a challenge for relating them to individual performance on cognitive tasks collected in a single day, 
as is common in research. We created a version of the scales more relevant for computational psychiatry by assessing symptoms over 2 weeks, using a subset of scales that were most relevant for depression and anxiety.
We confirmed that the scales measure the same underlying constructs as the original, 1-year scales, with confirmatory factor analysis (CFA); analyzed their test-retest reliability with intracalss correlations (ICC), 
and tested their convergent and divergent validity against existing robust scales.

# How to run the code

All preprocessing and analyses were conducted in Python, using Jupyter Notebooks. See below for instructions on obtaining the data and installing dependencies.

Start with **RESULTS.md**: it states every reported result, names the notebook that produced it, and lists the deviations from the preregistration. The record of corrections is in `HANDOFF_measeq_fix.md` (the Wu–Estabrook invariance models) and, for the 2026-11 code reviews and their audits, at the git tag `PreCut`. Scripts that back individual numbers are in `review_checks/`.

The shared analysis code is the `hitop_cfa` package under `src/` (installed editable by pixi). Notebooks, in the order they depend on each other:

+ **NB_1_preprocess_and_descriptive.ipynb** preprocesses the raw data, writes `data/finaldata/`, and collects descriptive statistics.
+ **NB_2_cfa_as_reg.ipynb** runs the confirmatory invariance ladders (validation / general population / enriched, three pairs), the stepwise searches for invariant cores, and the strict-level report. The per-pair variants are **NB_2_cfa_as_reg_{gp_en,en_val,gp_val}.ipynb**, and **NB_2_cfa_as_reg_other_gp_en.ipynb** runs the PHQ-8, GAD-7 and BAARS-IV scales between the general-population and enriched samples; **NB_2_cfa_exploratory.ipynb** runs the exhaustive subset searches. These take hours to days (1000 permutations per test).
+ **NB_3_ICC.ipynb** computes test-retest reliability; **NB_icc_plots.ipynb** draws the ICC figure.
+ **NB_core_effects.ipynb** runs the preregistered convergent and divergent validity hypotheses under each scoring. (**NB_4_convdiv.ipynb** is the original validity notebook, kept as a paper trail and superseded.)
+ **NB_phq8_gp_en_followup.ipynb**, **NB_item_distributions.ipynb** and **NB_invariance_plot.ipynb** are the exploratory analyses and figures described in RESULTS.md; `notebooks/build_hitopsr_crosswalk.py` and `notebooks/run_sr_subsets.py` produce the HiTOP-SR crosswalk and subset results.
+ **NB_5_compare_to_archived.ipynb** compares against the archived pre-correction results on OSF; its equality checks are expected to fail.

The result tables that RESULTS.md cites are tracked under `data/`, alongside the inputs. Row-level temp files written during model fitting, backups and run logs are not tracked.

## Analyses removed from this version

The repository was cut back on 2026-12-01 to the analyses reported in RESULTS.md. Earlier exploratory work is preserved at the git tag `PreCut`, with its notebooks, package code, result tables and figures: the wave and crossed-wave invariance comparisons, the effect sizes of the invariance violations and of the invariant cores, the conventional ΔCFI/ΔRMSEA screen, the calibrated alternatives (RMSEA_D and dynamic cutoffs), and the comparison of decision rules with effect size. To see it:

`git checkout PreCut`

If you come across an issue, please submit it in this repository or reach out to [Marie Zelenina](https://github.com/mariezelenina) or [Dylan Nielson](https://github.com/Shotgunosine) with questions.

# Where/how to get the data

Everything the notebooks read is in `./data`; nothing needs to be downloaded:

+ the two survey exports (`NIMH0007_*_OUTPUT_public.csv`), the questionnaire and the codebook files;
+ the HiTOP validation sample and its scoring syntax (`ValSample/`);
+ the preprocessed analysis datasets written by NB_1 (`finaldata/`);
+ the result tables written by the other notebooks.

The survey exports are de-identified copies of the files as delivered. The panel case ID is replaced by an arbitrary `subject_id`, and state of residence, education, marital status, family income and number of children are removed; no analysis uses those fields. `notebooks/deidentify_raw_exports.py` is the record of that change (it needs the original files, which are not in the repository).

**NB_5_compare_to_archived.ipynb** additionally needs `archived_results.zip` from [OSF](https://osf.io/xpa7v), which is not tracked.

## How to install dependencies

We use the following python libraries: 

*jupyter notebook, pandas, numpy, matplotlib, sklearn (scikit-learn), scipy, itertools, openpyxl, contextlib, random, math, seaborn, datetime, csv, pingouin, statsmodels, pathlib, rpy2*

and the following R packages (for CFA analysis):

*lavaan, semTools, stringr, reticulate (+ base and utils)*

The CFA code uses a mix of python and R libraries, so it might get tricky. The pinned versions are in `pixi.toml` / `pixi.lock` (rpy2 3.5.1) and `hpc/install_r_libraries.R` (lavaan 0.7-2 and the patched semTools 0.5-8 fork).

### Pixi instructions (recommended):

Install (pixi)[https://pixi.prefix.dev/latest/#quick-demo] if you don't have it.
Use pixi to run the `install_r_libraries.py` script. For some reason the compatible versions of some packages we need aren't on conda-forge, so we have to  `install.packages` instead.
`pixi run python ./install_r_libraries.py`

After that, you can run a jupyter lab session and execute our notebooks.
`pixi run jupyter lab`

### Conda instructions:
You can create a conda environment with:

`conda env create -p ./env -f environment_hitop.yml`

Then activate the conda environment. BE SURE YOU HAVE ACTIVATED YOUR ENV. The following command is going to install some r libraries, if you haven't activated your conda env, they could get installed who knows where. The run this command:
`python ./install_r_libraries.py`

Note that install_r_libraries is installing a version of `semTools` that fixes a rare intermittent bug in the permutation function.
Also, I'm setting the following environmental variables in pixi.toml:
```
OPENBLAS_NUM_THREADS = "1"
MKL_NUM_THREADS = "1"
OMP_NUM_THREADS = "1"
```
If you aren't using pixi, you'll need to set those yourself.

