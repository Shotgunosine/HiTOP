# Handoff: calibrate the permutation ladder on Biowulf

You are an agent running on Biowulf in a fresh clone of this repository
(branch `scale-back`). Run the simulation described here, check it, and
report the results. The code is written and tested; you should not need to
change it.

## Why

Every invariance result in `RESULTS.md` rests on a permutation test. When
the groups differ in latent mean and variance, as ours do, group labels are
not strictly exchangeable even if measurement is invariant, so the test's
false-positive rate has to be checked by simulation. The first check used
100 replicates, 100 permutations and 5 items, which rules out only gross
problems (see "Calibration of the permutation ladder" under Pending in
`RESULTS.md`). This run uses 1000 replicates and 1000 permutations.

## Design

- **9 cells:** 3 group conditions x 3, 5 or 10 items. Strict invariance
  holds exactly in all of them, so every rejection is a false positive.
  - `control`: identical groups. The permutation test is valid here by
    construction, so this cell checks the code.
  - `gp_en`, `val_gp`: groups that differ in latent mean and variance, sized
    like those sample pairs.
- **5 levels per data set:** configural, thresholds, metric, scalar, strict.
  With 3 items configural has 0 df and is recorded as NA.
- **180 array tasks:** 9 cells x 20 chunks of 50 replicates, 10 cores each.
- **No participant data is read.** All data are simulated.

| File | Role |
|---|---|
| `review_checks/perm_sim.R` | one chunk of one cell |
| `hpc/perm_calibration.sbatch` | the job array |
| `review_checks/perm_sim_summary.R` | checks completeness and tabulates |

Each replicate seeds itself from its cell and number, so results do not
depend on chunking, core count or resubmission.

## Where you are running

You are in an `spersist` session, which is itself a Slurm job. Confirm with
`hostname` and `echo $SLURM_JOB_ID`, and see its cores, memory and time left
with `scontrol show job $SLURM_JOB_ID`.

- Run the container check (step 2) and the summary (step 5) directly in the
  session. Build the container there only if it has enough memory and
  scratch space; otherwise use a batch job.
- Submit the pilot and the full run with `sbatch`. They are separate jobs
  and keep running if the session ends. Never run the full simulation inside
  the session.
- The session may end before the array does. After submitting, append the job
  ID, time and exact command to `logs/STATUS.md`, and update it at each step.
- **If you are resuming,** read `logs/STATUS.md`, then check `squeue --me`
  and count the files in `perm_calibration_chunks/` (180 when complete)
  before submitting anything.

## Rules

- If you find you are on a login node after all, do not run simulations or
  build the container there.
- Do not change the design, seeds, replicate count or permutation count. If
  something seems wrong with them, stop and ask.
- Do not edit `RESULTS.md`, and do not push. The user does both.
- Biowulf details here (module names, node constraint, limits) come from an
  earlier job and may be out of date. Check them; you may change resource
  directives (`--constraint`, `--time`, `--mem`, the `%25` limit) but keep
  `--threads-per-core=1`.
- Do not initialise the `paper` submodule. It is private and not needed.

## Steps

### 1. Container

Only R 4.2.3, lavaan 0.7-2 and the patched semTools 0.5.8.903 are needed.
Ask the user whether they still have `hitop-cfa.sif` from the exhaustive
searches; any build of it works. Otherwise build it as in `HPC.md`,
section 1. Then set its full path:

    export SIF=/full/path/to/hitop-cfa.sif

### 2. Verify it (about 1 minute, in the session)

    apptainer exec --bind "$PWD" "$SIF" bash -c '
      source /opt/hitop/activate.sh
      unset R_LIBS R_LIBS_SITE; export R_LIBS_USER=/nonexistent OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
      Rscript -e "stopifnot(packageVersion(\"lavaan\") == \"0.7.2\", packageVersion(\"semTools\") == \"0.5.8.903\")"
      Rscript review_checks/perm_sim.R control 5 1 6 8 2 perm_check.csv'

The `perm_*` columns of `perm_check.csv` should equal these values from the
development machine (8 permutations, so multiples of .125):

| rep | configural | thresholds | metric | scalar | strict |
|---|---|---|---|---|---|
| 1 | 0.625 | 0.375 | 0.125 | 0.500 | 0.375 |
| 2 | 0.375 | 1.000 | 0.625 | 0.125 | 0.250 |
| 3 | 0.875 | 0.125 | 0.250 | 1.000 | 0.625 |
| 4 | 0.000 | 0.000 | 0.625 | 0.125 | 0.500 |
| 5 | 0.000 | 0.000 | 0.875 | 0.375 | 1.000 |
| 6 | 0.375 | 0.375 | 0.875 | 0.875 | 0.625 |

A single value off by .125 may be a numerical tie and is acceptable. More
than that means the environment differs: stop and report. Delete
`perm_check.csv` afterwards.

### 3. Pilot (one task per item count)

    mkdir -p logs
    sbatch --array=0,60,120 --export=ALL,SIF=$SIF,NPERM=20,OUT=$PWD/perm_calibration_pilot hpc/perm_calibration.sbatch

Check that all three write a CSV with 50 rows, nearly all with status `ok`,
and look at memory use. Multiply the elapsed times in the logs by 50 to
predict the full tasks. Expected at full size: roughly 50-65 minutes (3
items), 60-80 (5 items) and 105-140 (10 items). If a prediction exceeds
about 6 hours, raise `--time` before going on.

Keep pilot output in its own directory. The summary script rejects a mix.

### 4. Full run

    sbatch --export=ALL,SIF=$SIF hpc/perm_calibration.sbatch

Expect about 2,100-2,800 core-hours: 8-11 hours at 25 tasks at once, plus
queue time. Record the job ID in
`logs/STATUS.md` and tell the user. Poll sparingly (every 30 minutes or
more).

If tasks fail, read their logs, fix the cause and submit the same command
again. Finished chunks are skipped and only missing ones run. Wait until the
first array has ended before resubmitting, so that two tasks never write the
same file.

### 5. Summarise

In the container, as in step 2:

    Rscript review_checks/perm_sim_summary.R perm_calibration_chunks data/perm_calibration

It must end with "Complete: every cell has replicates 1 to 1000 at 1000
permutations." It writes `rejection_rates.csv` and `replicates.csv`.

### 6. Check, then report

1. **Control cells first.** Their `perm` rates should be close to 5%. With
   1000 replicates, 95% of estimates of a true 5% rate fall within about
   3.6-6.4%, so of the 14 control rates about one may fall outside by
   chance. A larger or consistent departure points to a bug: say so and do
   not interpret the other cells.
2. **Lost replicates.** Report every status other than `ok` by cell, and the
   smallest `nperm_ok_*`. More than about 2% lost in a cell could bias it.
3. **`gp_en` and `val_gp` `perm` rates.** Give all 28 with intervals. Say
   which intervals exclude 5%, in which direction, and whether departures
   follow a pattern (level, item count, condition) or look like chance among
   28 comparisons.
4. **`any_level`.** The share of truly invariant data sets rejected at one or
   more levels. It is expected to be well above 5%, because the ladder tests
   up to five levels. It ignores the pipeline's rescue of configural failures
   by secondary fit criteria, so it slightly overstates the pipeline's rate.
5. **`param` rows** are the scaled parametric tests on the same data, for
   comparison only.

Commit `data/perm_calibration/` on a new branch, `perm-calibration`, and
tell the user it is ready to push. Leave the chunk directory in place until
they confirm.

Limits to state in the report: one loading pattern, equal thresholds across
items, normal latent variables, and a direct implementation of the
permutation test rather than a call to `semTools::permuteMeasEq`.
