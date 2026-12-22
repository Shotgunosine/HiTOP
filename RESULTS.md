# Results: Test–retest reliability and measurement invariance of HiTOP internalizing scales (2-week window)

All analyses use the corrected Wu–Estabrook measurement-invariance pipeline
(`src/hitop_cfa/`; see `HANDOFF_measeq_fix.md` for the correction record).
Every number below names the notebook that generated it, and every figure
caption names the notebook that drew it. Confirmatory vs exploratory status
follows the preregistration (`prereg.txt`); deviations from the
preregistered methods are listed explicitly in
[Methods deviations](#methods-deviations-from-the-preregistration).

**Revised in November 2026** after three independent code reviews, and
**scaled back on 2026-12-01** to the analyses outlined in the
preregistration plus a small set of exploratory extensions (the
validation–enriched pair, the triple and EN–VAL cores, the exhaustive
subset searches, the PHQ-8 follow-up, and the HiTOP-SR crosswalk and
subsets). Everything removed is preserved at the git tag `PreCut`; see
[Provenance and pending items](#provenance-and-pending-items).

## Top-level findings

1. **Cross-sample invariance broadly fails.** Under permutation-tested
   Wu–Estabrook ladders (1000 permutations, WLSMV), every one of the 14
   HiTOP subscales fails full invariance somewhere across the three sample
   pairs (validation–GP, validation–EN, GP–EN). Of the PHQ-8, GAD-7 and
   BAARS-IV scales, tested between GP and EN, three fail at the configural
   level (PHQ-8, inattention, SCT) and three pass through strict (GAD-7,
   hyperactivity, impulsivity) (`NB_2_cfa_as_reg.ipynb`,
   `NB_2_cfa_as_reg_other_gp_en.ipynb`).
2. **Stepwise item removal restores invariance.** Between GP and EN, all
   14 HiTOP subscales reach a scalar-invariant core (5 already at full
   scale). Across all three samples simultaneously, 10 of 14 get a core
   (3 scalar-level, 7 metric-level fallback)
   (`NB_2_cfa_as_reg_gp_en.ipynb`, `NB_2_cfa_as_reg.ipynb`). Two limits
   on what a core licenses: with ordered-category items, scalar invariance
   makes *latent* means comparable but only strict invariance equates
   observed sum scores, and 12 of the 14 GP–EN cores also pass strict (2
   of the 3 triple scalar cores); and a three-item core's configural level
   cannot be tested, because a one-factor model on three items is
   saturated.
3. **Convergent validity is robust to core scoring; the divergent results
   are mixed and partly scoring-dependent.** All seven convergent
   hypotheses (C1–C7) are supported under the original full scales, the
   GP–EN cores, the triple cores and the EN–VAL cores. With the
   preregistered two-sided tests, D1 and D2 are supported under every
   scoring. D3 is significant in the *unpredicted* direction under every
   scoring; that is a base-rate effect of the mutual-information statistic,
   and by AUC the BAARS total predicts the two indicators equally (.85 vs
   .85; bootstrap difference .00, 95% CI −.04 to .04). D4 and D5 meet the
   preregistered test under the confirmatory GP–EN cores only (D4
   p = .004; D5 p = .036, a borderline value that is .041 when ten
   permutation seeds are pooled; under the other scorings p = .06–.13 for
   D4 and .42–.83 for D5), and for both the half-sample interval of the
   difference includes zero. The preregistered permutation test asks
   whether the score is unrelated to both criteria, not whether the two
   associations differ; exploratory bootstrap tests of the difference
   (Spearman for D1, AUC for D2–D5) agree with it for D1 and D2, support
   D4 under every scoring (GP–EN cores: AUC difference .028, 95% CI .003
   to .053), and find no difference for D5 under any (.002, −.020 to
   .025). Within the general-population sample D2 is not
   borne out by AUC (.83 vs .83) (`NB_core_effects.ipynb`).
4. **Test–retest reliability is good in the pooled and general-population
   samples and lower in the enriched sample; it mostly survives item
   removal.** Combined-sample ICC(2,1): instrument totals .87–.93; HiTOP
   subscales .77–.90. Pooling inflates the totals and most subscales
   through the severity gap between samples (three subscales are not
   highest in the pooled sample): within GP the totals are .86–.93 and subscales
   .77–.90; within the enriched sample the totals are .76–.84 and
   subscales .72–.85, with three measures below .75. In the combined
   sample, cores lose at most .07 ICC under the GP–EN and triple sets
   (median ≈ .02); within a sample the largest loss is .16 (triple
   well-being core, enriched) (`NB_3_ICC.ipynb`).

## Confirmatory vs exploratory

Per `prereg.txt`, the confirmatory analyses are:

| Analysis | Status | Where |
|---|---|---|
| Invariance ladder, validation vs GP wave 1 | **Confirmatory** | `NB_2_cfa_as_reg.ipynb` (V_GP rows) |
| Invariance ladder, GP wave 1 vs EN wave 1 | **Confirmatory** | `NB_2_cfa_as_reg.ipynb` (GP_EN rows), `NB_2_cfa_as_reg_gp_en.ipynb` |
| Invariance of PHQ-8 / GAD-7 / BAARS-IV subscales (GP–EN) | **Confirmatory** | `NB_2_cfa_as_reg_other_gp_en.ipynb` |
| Stepwise removal to a scalar-invariant core | **Confirmatory** (procedure modified; see deviations) | stepwise sections of the pipeline notebooks |
| ICC(2,1) per scale, GP / EN / combined, full scales and cores | **Confirmatory** (quantification only — no hypotheses) | `NB_3_ICC.ipynb`, `NB_icc_plots.ipynb` |
| C1–C7 convergent and D1–D5 divergent hypotheses with GP–EN cores | **Confirmatory** | `NB_core_effects.ipynb` (gp_en core set) |

Everything else is **exploratory**: the validation–EN pair; the 5-level
thresholds tier itself (see deviations); the exhaustive invariant-subset
searches (`NB_2_cfa_exploratory.ipynb`,
`notebooks/run_exhaustive_scale.py`); the PHQ-8 follow-up
(`NB_phq8_gp_en_followup.ipynb`); the HiTOP-SR crosswalk and
SR-composition subsets (`notebooks/build_hitopsr_crosswalk.py`,
`notebooks/run_sr_subsets.py`); and the triple-core and EN–VAL-core
variants of the ICCs and the validity hypotheses (`NB_3_ICC.ipynb`,
`NB_core_effects.ipynb` — sensitivity analyses; the prereg specifies
GP–EN cores).

## Methods deviations from the preregistration

1. **Model identification.** The prereg specified the first item of each
   subscale as the marker item. The pipeline instead uses Wu & Estabrook
   (2016) identification for ordinal indicators
   (`semTools::measEq.syntax`, `ID.cat = "Wu.Estabrook.2016"`,
   `ID.fac = "std.lv"`, theta parameterization), which is the
   psychometrically correct identification for ordered-categorical
   invariance testing. Reason and record: `HANDOFF_measeq_fix.md`.
2. **Five-level ladder.** The prereg named four levels (configural,
   metric, scalar, strict). With ordinal indicators, threshold invariance
   is a distinct, prior level; the pipeline tests
   configural → thresholds → metric → scalar → strict.
3. **Permutation machinery at scalar/strict.** Wu–Estabrook encodes
   scalar/strict constraints by *fixing* parameters rather than equality
   constraints, so `permuteMeasEq`'s parameter-targeted tests are
   undefined there; the pipeline uses the parameter-free omnibus
   permutation test at those levels, and `lavaan::modindices()` score
   tests (rather than "permuted maximum modification index") to choose
   stepwise removals at the scalar tier. At the thresholds and metric
   tiers the item removed is the one with the largest observed
   modification index among the newly constrained parameters (the largest
   per item, summed over the failing pairs), not the one with the smallest
   permutation p for the maximum MI; within a single pair the two give the
   same order.
4. **Scales without an invariant core in the validity tests.** The prereg
   says such scales' hypotheses should be tested in the enriched sample
   only; the analysis code instead falls back to the full scale with a
   printed warning (affects the triple core set only:
   appetite_loss, cognitive_problems, indecisiveness, shame_guilt — see
   the resolution table printed in `NB_core_effects.ipynb`). Under the
   confirmatory GP–EN core set every HiTOP scale has a scalar core, so no
   fallback is triggered for the HiTOP scales there. The PHQ-8 is the
   exception (deviation 11).
5. **Secondary fit criteria.** The prereg's "RMSEA < 0.6" is treated as
   the evident typo for .06; the pipeline reads robust CFI/TLI > .95 and
   robust RMSEA < .06 via `fitMeasures`.
6. **Configural level for three-item sets.** A one-factor model on three
   four-category items is saturated (0 df), so there is nothing to test:
   its χ² is zero up to optimiser precision and a permutation p compares
   numerical residue. Such sets are recorded as "configural not testable"
   and the ladder continues at thresholds (`hitop_cfa.ladder`). This
   covers the two three-item scales (appetite loss, indecisiveness), 12 of
   the 24 HiTOP cores in the triple and GP–EN sets, and four SR subsets.
7. **Scalar invariance and observed scores.** The prereg states that
   scalar invariance licenses comparisons of observed mean scores. For
   ordered-category indicators under Wu–Estabrook that is true of latent
   means only: residual variances stay free until the strict level and
   change the expected item score at a given latent level, so only strict
   invariance equates observed sums.
8. **Mutual-information estimation (D2–D5).** The prereg fixes
   scikit-learn's `mutual_info_classif` with k = 3 but not its random
   seed. The sum scores are integers with many ties, the estimator breaks
   ties with random noise, and a single-seed estimate moves by SD
   .010–.016 with the seed (comparable to the single-seed permutation
   null's SD of about .02; the seed-averaged nulls reported here have SDs
   of .011–.019).
   Every mutual-information estimate is therefore the average over 20
   independent noise draws, for observed, permuted and subsampled data
   alike.
9. **Intervals for the divergent statistics** are not preregistered. They
   are half-sample intervals (50% subsamples without replacement within
   sample; the observed statistic plus the 2.5 and 97.5 percentiles of
   the subsample deviations), not bootstrap intervals, because resampling
   with replacement duplicates points and breaks the nearest-neighbour
   estimator (on these data each mutual-information estimate rises by
   about .04 in a bootstrap resample). Two exploratory tests of "the
   difference is zero" are reported beside the preregistered permutation
   test: a p-value from the same half-sample distribution, and a
   bootstrap test on statistics that can be bootstrapped (the Spearman
   difference for D1 and the AUC difference for D2–D5; 10,000 resamples
   within sample). Neither is preregistered.
10. **Attention checks and exclusion-sensitivity analyses.** The first-page
    grid check added in the August 2023 update was enforced by YouGov at
    fielding, so it removes no delivered respondent; the analysis samples
    are defined by the two remaining grid checks. The prereg's two
    exclusion-sensitivity analyses (requiring all five checks; allowing a
    failed third check without straight-lining) have not been run.
11. **PHQ-8 metric core in the validity tests.** The PHQ-8 has no
    scalar-invariant GP–EN core, only a metric-level one
    {phq_1, phq_3, phq_4, phq_6, phq_7}. The prereg defines a core as
    scalar invariant and says the hypotheses for a scale without one are
    tested in the enriched sample only. The GP–EN scoring instead builds
    the PHQ-8 total from the metric core and pools both samples. That
    affects C1, C2 and D1; C4–C6 use single PHQ items (item 5, used by C4,
    is not in the core). The preregistered fallback gives the same
    verdicts: in the enriched sample alone (n = 305) with the full PHQ-8,
    C1 r = .62 with the GP–EN anhedonic-depression core (.76 full scale),
    C2 r = −.33 (−.37), and D1 Δρ = .17, p = .002 (.19, p = .002)
    (`data/core_effects/convdiv_enriched_only_phq.csv`).
12. **Item removal after a configural failure.** The prereg removes items
    one at a time by the permuted maximum modification index. A configural
    failure has no modification indices to rank, so the pipeline instead
    searches combinations: it finds the smallest number of items whose
    removal lets every pair pass configural, and among the candidate
    subsets of that size keeps the one with the highest minimum robust CFI
    across pairs, then the highest TLI, then the lowest RMSEA
    (`hitop_cfa.stepwise_metric`). It can therefore drop several items in
    one step. This rule produced 7 of the 10 triple cores (anhedonic
    depression, anxious worry, hyposomnia, panic, separation insecurity,
    social anxiety, well-being), the GP–EN cores for anhedonic depression,
    social anxiety and well-being, and the PHQ-8, inattention and SCT
    cores. When the candidates are three-item subsets the cascade cannot
    separate them (see Invariant cores).
13. **Retest interval.** The prereg planned to retest "within one week".
    The realised gap was 6–28 days in GP (median 8; 255 of 398 over 7
    days, 40 over 14) and 6–20 days in the enriched sample (median 7; 110
    of 255 over 7 days, 12 over 14). No timing criterion was
    preregistered, so the ICCs use everyone; ICCs restricted to gaps of
    at most 7 and at most 14 days are reported beside them.
14. **Permutation within sample.** The prereg says the scores (D1) or
    indicators (D2–D5) are permuted between individuals and does not
    mention strata. The pipeline permutes within sample (GP, enriched),
    which keeps the association that runs through sample membership in
    the null; that is why the nulls are not centred on zero (D1 null mean
    +.025 to +.031).

## Samples

From `NB_1_preprocess_and_descriptive.ipynb`: validation sample n = 496
(Watson et al., 2022; mean age 31.7). YouGov general-population sample:
500 recruited → 497 retained for the CFA analyses (grid attention check at
first visit) and 398 for ICC (grid checks at both visits); mean age 51.1.
Enriched sample (screened for diagnosed, currently bothersome
depression/anxiety/ADHD): 310 → 305 (CFA) and 255 (ICC); mean age 41.0.
Mean retest gap ≈ 9.5 days (GP) and 8.5 days (EN).

Item response distributions (`NB_item_distributions.ipynb`; tables in
`data/item_distributions/`), supporting the preregistered WLSMV choice:
every item has four ordered categories, all observed in every sample. GP
items are floor-heavy and right-skewed (wave 1: median 55% of HiTOP
responses in the lowest category; 49/83 items with |skew| > 1). Validation
and EN items are near-symmetric but flat (median skew .23 / .20, excess
kurtosis ≈ −1.0), so the prereg's "non-normal" premise holds for the
validation sample as platykurtosis rather than skew. The same HiTOP item
draws a median ~28 percentage points more lowest-category responses in GP
than in validation (~29 more than in EN), which is the case for ordinal
over continuous models in every ladder involving GP (Lubke & Muthén, 2004).

## Full-scale invariance across samples (3-way)

Baselines in `data/cfa/orig_cfa_res.csv`, generated in
`NB_2_cfa_as_reg.ipynb` (1000-permutation Wu–Estabrook ladders; a level
"fails" at permutation p < .05; configural failures may continue via the
secondary fit criteria). First failing level per scale × pair:

| scale | V_GP (confirmatory) | GP_EN (confirmatory) | V_EN (exploratory) |
|---|---|---|---|
| anhedonic_depression | configural | thresholds | metric |
| anxious_worry | thresholds | metric | metric |
| appetite_gain | metric | scalar | scalar |
| appetite_loss | thresholds | **passes strict** | scalar |
| cognitive_problems | scalar | **passes strict** | thresholds |
| hyposomnia | configural | thresholds | metric |
| indecisiveness | scalar | strict | metric |
| insomnia | **passes strict** | scalar | scalar |
| panic | configural | **passes strict** | scalar |
| separation_insecurity | configural | **passes strict** | scalar |
| shame_guilt | metric | scalar | strict |
| situational_phobia | scalar | scalar | scalar |
| social_anxiety | configural | configural | configural |
| well_being | metric | thresholds | configural |

![Invariance ladder heatmap](figures/invariance_ladder_heatmap.png)

*Highest invariance level passed per scale × sample pair. Generated in
`notebooks/NB_invariance_plot.ipynb`.*

No HiTOP subscale passes strict invariance across all three pairs;
validation–GP (the time-window comparison) is the most damaging pair, with
five configural failures. That pair differs in more than the time window
(population, mean age 31.7 vs 51.1, and administration context), so its
failures cannot be attributed to the window alone.

Appetite loss and indecisiveness have three items, so their configural
level is not testable (deviation 6); their entries above start at the
thresholds level. The saved tables carry an explicit `config_status`
column (`notebooks/relabel_configural_status.py`), and no configural
failure in this table was "rescued" by the secondary fit criteria.

## GP–EN and the other instruments

The two-way GP–EN run (`NB_2_cfa_as_reg_gp_en.ipynb`, results in
`data/cfa_gp_en/`) reuses the 3-way GP_EN baselines and continues stepwise
per-pair: **all 14 HiTOP subscales reach a scalar-invariant core**, five of
them (appetite_loss, cognitive_problems, indecisiveness, panic,
separation_insecurity) at the full scale.

PHQ-8 / GAD-7 / BAARS-IV between GP and EN
(`NB_2_cfa_as_reg_other_gp_en.ipynb`, `data/cfa_other_gp_en/`):

- **Fail**: PHQ-8 (configural), inattention (configural), SCT
  (configural).
- **Pass through strict**: GAD-7, hyperactivity, impulsivity.
- Stepwise cores: PHQ-8 reaches only a metric-level fallback core
  {phq_1, phq_3, phq_4, phq_6, phq_7}; inattention a 6-item scalar core;
  SCT a 6-item scalar core.

The PHQ-8's GP–EN failure is notable because the PHQ-8 is routinely summed
across clinical and non-clinical strata; see the PHQ-8 follow-up section.

## Invariant cores

Full inventory (items kept/removed per core, both sets, with strict-level
status): `data/core_effects/core_inventory.csv`, generated in
`NB_core_effects.ipynb`. Both core sets are **stepwise-only** (author
decision; exhaustive refinements are reported below as exploratory
alternatives but not consumed downstream).

- **Triple cores** (invariant across validation, GP, and EN;
  `data/cfa/stepwise_scalar.pkl`, from `NB_2_cfa_as_reg.ipynb`): scalar
  cores for insomnia (3 items), panic (3), separation_insecurity (6);
  metric-level fallback cores for anhedonic_depression (6), anxious_worry
  (3), appetite_gain (3), hyposomnia (4), situational_phobia (5 = full
  scale), social_anxiety (6), well_being (3). No core for appetite_loss,
  cognitive_problems, indecisiveness, shame_guilt (3–4-item scales cannot
  drop below the 3-item floor).
- **GP–EN cores** (`data/cfa_gp_en/stepwise_scalar.pkl` and
  `data/cfa_other_gp_en/stepwise_scalar.pkl`): scalar cores for all 14
  HiTOP subscales, plus inattention (6 items) and SCT (6); PHQ-8 gets the
  stepwise **metric** fallback {phq_1, phq_3, phq_4, phq_6, phq_7}.

Three qualifications apply to every use of a core:

- **Strict level.** With ordered-category items only strict invariance
  equates observed sum scores (deviation 7). Of the scalar-level cores,
  those that also pass strict in every pair of their set are: GP–EN, 12 of
  14 (all except indecisiveness, strict p = .004, and situational_phobia,
  p = .009); the other-instrument cores, 5 of 5 (GAD-7, inattention,
  hyperactivity, impulsivity, SCT); triple, 2 of 3 (insomnia and panic;
  separation_insecurity fails strict in all three pairs). Metric-level
  cores cannot pass strict as a set, because they fail scalar in at least
  one pair; where a pair did reach scalar the strict step was run (triple
  anxious worry, GP_EN, p = .30; triple appetite gain, V_GP, p = .44).
- **Three-item cores.** Five of the ten triple cores and seven of the
  fourteen GP–EN cores have three items, so their configural level is an
  assumption, not a test (deviation 6). Reducing any scale to three items
  "passes" configural whatever the items are.
- **One arbitrary item choice.** When the configural ablation reaches
  three-item candidates they all tie on CFI, TLI and RMSEA and the code
  kept the first in list order. The triple well-being core
  {hitop23, hitop149, hitop250} was fixed this way: from
  {hitop9, hitop23, hitop149, hitop250} all four candidates tied and
  hitop9 was dropped. The saved search history still labels that step
  `rmsea_tiebreaker`; the code now records such a pick as
  `arbitrary_first_of_ties`, but only in future runs, and the core was not
  re-derived. The same unlabelled tie occurred once outside the reported
  cores: panic in the gp_val run (iteration 1).

Reporting rule carried on every core row (`core_level`, `passes_strict`):
observed-score comparisons across samples should use cores that pass
strict; latent mean comparisons need scalar-level cores; metric-level
cores are adequate for correlations and reliability.

## Exhaustive invariant-subset searches (exploratory)

The exhaustive search (val_gp-first early abandon, calibrated parametric
delta screen α = .005, stepwise configural-certificate size caps; driven by
`NB_2_cfa_exploratory.ipynb` / `notebooks/run_exhaustive_scale.py`,
progress pickles in `data/cfa/`) targets scalar invariance across all
three pairs. It descends from the largest subset size and **stops at the
first size that yields a success**, so each result below is the largest
invariant subset found, not a census of all invariant subsets. Status:
complete for all 14 scales (social_anxiety and well_being ran on Biowulf
per `HPC.md`, pickles copied home 2026-08; anhedonic_depression completed
locally 2026-09-28).

How to read "passes" and "none found": a subset passes only if no test
rejects at .05 across up to 12 tests (three pairs × four delta levels,
plus configural where it is testable); a subset is set aside if any one
rejects, or if the parametric pre-screen rejects at .005, or if a model
does not converge. With that many tests a truly invariant subset can be
set aside by chance, and a subset that passes has been selected from many
candidates. Most successes are marginal: 15 of the 21 distinct successes
carry at least one testable p below .10 (16 counting the panic subset
{hitop104, hitop211, hitop215}, whose only such p is the untestable
three-item configural p of .040).

- **Largest triply scalar-invariant subset found**, 6 scales:
  insomnia (3 items; all four 3-item subsets searched), panic (four
  3-item subsets, after all 5- and 4-item subsets failed; one of the four,
  {hitop104, hitop211, hitop215}, has an untestable configural level
  that the earlier code scored as a pass via the secondary criteria),
  separation_insecurity (**7 items** — one more than the stepwise core
  retained; only the eight 7-item subsets were searched), situational_phobia
  (3 items), social_anxiety (one 4-item subset:
  {hitop114, hitop117, hitop129, hitop204}; sizes 8 to 4 searched, 837
  subsets, with size 9 excluded by the stepwise configural ablation and
  size 3 not searched; its smallest p-values are .096 and .059), well_being
  (two 3-item subsets: {hitop54, hitop244, hitop250} and
  {hitop106, hitop244, hitop250}).
- **No subset of the sizes searched passed every test**:
  anhedonic_depression, anxious_worry, appetite_gain, cognitive_problems,
  hyposomnia, shame_guilt (every size from n − 1 down to 3). For
  anhedonic_depression, 117 of the 967 subsets (all of sizes 9 and 8 and
  62 of size 7) were carried over from the log of an interrupted run and
  have no stored p-values; 850 have stored evidence. appetite_loss and
  indecisiveness are three-item scales with nothing to search; their full
  scales fail in the baseline ladder.
- The social_anxiety result sharpens the SR contrast below: the full
  scale and the SR's 5-item composition fail configural in every pair,
  yet a 4-item subset passes — it shares only hitop114 and hitop129 with
  the SR selection.
- **Other scales (gp_en-only searches; completed 2026-09-29,
  `data/cfa/other_scales_exhaustive.pkl`)**: for PHQ-8, all 7- and 6-item
  subsets fail and exactly one 5-item subset passes, {phq_1, 2, 4, 6, 8}
  (configural p = .064); 4- and 3-item subsets were not searched. The
  stepwise metric fallback {phq_1, 3, 4, 6, 7} fails at scalar.
  Inattention has eight 6-item scalar subsets (all 8- and 7-item subsets
  fail; the stepwise core is among the eight); SCT has two (the stepwise
  core {sct_1, 3, 4, 5, 6, 8} and {sct_1, 3, 4, 5, 7, 9}); sizes 5 to 3
  were not searched for either. GAD-7, hyperactivity, and impulsivity pass
  strict at full scale and need no search. Cores remain stepwise-only
  downstream; the exhaustive choices are documentation.
- The PHQ-8 search in `NB_phq8_gp_en_followup.ipynb` is a seed-identical
  rerun of the same search over sizes 6 and 5 (every shared entry is
  identical), not an independent reproduction.

## Test–retest reliability (ICC)

ICC(2,1) with 95% CIs, computed in `NB_3_ICC.ipynb` on the recontact
cohort (GP n = 398, EN n = 255, and the two combined; tables in
`data/icc/`). The preregistration promises all three.

| Measure | Combined | GP | Enriched |
|---|---|---|---|
| HiTOP total | .93 [.92, .94] | .93 | .84 [.80, .87] |
| PHQ-8 | .91 | .89 | .83 |
| BAARS total | .90 | .89 | .83 |
| GAD-7 | .87 | .86 | .76 |
| HiTOP subscales (range) | .77–.90 | .77–.90 | .72–.85 |

For the instrument totals and most subscales the combined value is the
highest, because pooling adds the severity gap between the samples to the
between-person variance (HiTOP total means 121 in GP and 176 in the
enriched sample). Three subscales are exceptions: hyposomnia (GP .81,
combined .77), well-being (GP .87, combined .87 to two decimals, .874 vs
.865) and appetite gain (enriched .85, combined .83). Reliability is good to excellent in
the pooled and GP samples. In the enriched sample no measure reaches .90
and three fall below .75: hyposomnia (.72), indecisiveness (.72) and
BAARS hyperactivity (.72). The retest gap ranged from 6 to 28 days
(median 8 in GP, 7 in EN), so for most respondents the two "last two
weeks" windows overlap. The gap is longer than the planned one week for
255 of 398 GP and 110 of 255 enriched respondents (deviation 13), but it
makes little difference to the ICCs. Restricted to gaps of at most 7 days
(GP n = 143, enriched n = 145) the totals are .88–.93 in GP and .73–.86
in the enriched sample, against .86–.93 and .76–.84 for everyone; across
all measures the ICC changes by −.06 to +.05, median +.01. Restricted to
at most 14 days (n = 358 and 243) it changes by −.01 to +.04
(`data/icc/result_ICC_origscales_by_retest_gap.csv`).

Core ICCs are reported for **three core sets**. The **GP–EN cores** are
the preregistered set for this analysis (the prereg ties combined-sample
core ICCs to GP–EN invariance): in the combined sample the 9 reduced cores
span .70–.88, with the largest drops for hyposomnia (.77 → .70),
situational phobia (.80 → .74) and anhedonic depression (.90 → .85); five
of the nine reduced cores have three items, and three of those lose less
than .01. The other five scales are full-scale invariant between GP and
EN, so their full-scale ICCs stand. The **triply invariant cores**
(exploratory here; stricter derivation) span .75–.88, largest drops
well_being .87 → .80 and panic .86 → .80. The **EN–VAL pairwise cores**
(exploratory; from `NB_2_cfa_as_reg_en_val.ipynb`) span .68–.87, the
lowest being the 3-item hyposomnia core (.77 → .68) and anhedonic
depression's 3-item core (.90 → .81). The other-scale cores barely move
(PHQ-8 .91 → .90, inattention .88 → .86, SCT .88 → .86).

Reliability lost to item removal (full-scale ICC minus core ICC; largest
and median across the reduced cores of each set):

| Sample | GP–EN cores | Triple cores | EN–VAL cores |
|---|---|---|---|
| Combined | .07 / .02 | .07 / .02 | .09 / .03 |
| GP | .10 / .02 | .07 / .03 | .11 / .04 |
| Enriched | .06 / .03 | .16 / .02 | .09 / .02 |

The largest single loss is the triple well-being core in the enriched
sample (.79 → .63).

![ICC forest plot](figures/icc_forest.png)

*ICC(2,1) with 95% CIs, combined GP+EN sample: full scales vs the
preregistered GP–EN cores, the triply invariant cores, and the EN–VAL
pairwise cores, with Koo–Li interpretive bands. Generated in
`notebooks/NB_icc_plots.ipynb`.*

## Convergent and divergent validity with invariant cores

`NB_core_effects.ipynb` runs the preregistered hypotheses (via
`hitop_cfa.convdiv`) four times: with the confirmatory **GP–EN cores**
(criterion sums also core-based: PHQ-8 from its metric core, BAARS total
using the inattention core), with the exploratory **triple cores** and
**EN–VAL pairwise cores** (criteria full-scale in both), and with the
**original full scales** (no core substitution) as the reference scoring.
Tables: `data/core_effects/convdiv_{gp_en,triple,en_val,full_scale}.csv`
and `convdiv_auc_*.csv`.

How the tests are run (the first four follow the review and audit):

- **Two-sided**, as preregistered: equal-tail permutation p from 1000
  permutations (smallest attainable value .002). The permutations are
  made within sample, which the prereg does not specify (deviation 14). A
  hypothesis is "supported" when it is significant in the predicted
  direction.
- **Mutual information averaged over 20 tie-breaking noise draws**
  (deviation 8).
- **Half-sample intervals** (deviation 9).
- **"Prefer not to answer" exclusions**, as preregistered: anyone who
  refused a question that an indicator requires is dropped from the tests
  using that indicator. C7, D4 and D5 use n = 782 (20 excluded); D2 and D3
  n = 779 (23 excluded); D1 uses no indicator and keeps all 802. Keeping
  respondents who refused one of the mood/anxiety questions but are
  bothered on the other (5 enriched respondents for C7, 4 for D2 and D3)
  changes no verdict (C7 z = 14.55; D2 and D3 p = .002; the GP–EN D2
  statistic moves from .160 to .153).
- **A caution about what the permutation test tests.** As
  preregistered, it shuffles the criteria against the predictor, so its
  null is "the score is unrelated to both criteria", not "the two
  associations are equal". For D2–D5, when both associations are real,
  that null is narrower (SD .011–.019) than the sampling spread of the
  difference (half-sample SD .023–.029), so a small permutation p can sit
  beside an interval that includes zero. For D1 the same mismatch runs
  the other way: the permutation null (SD .017–.018) is wider than the
  sampling spread of the correlation difference (.012–.013), so that test
  is conservative. The tests of equality below address this directly.

**Convergent (all seven supported under all four scorings):** C1
anhedonic depression ~ PHQ-8 Spearman r = .90 (full) / .88 (triple) / .80
(gp_en cores) / .78 (en_val cores); C2 well-being ~ PHQ-8 r = −.55 / −.53
/ −.53 / −.49; C3 anxious worry ~ GAD-7 r = .90 / .88 / .89 / .87; C4
appetite ~ PHQ item 5 r = .74–.77; C5 cognitive problems ~ PHQ item 7
r = .81 (all); C6 insomnia ~ PHQ item 3 r = .71 (full) / .74 (all cores);
C7 HiTOP sum predicting mood/anxiety-bothered, z ≈ 14.3–14.5, p < 1e-45
(and within each sample separately). C1, C2 and D1 use the PHQ-8 total,
which under the GP–EN scoring comes from a metric-level core; run as the
prereg specifies for that case, in the enriched sample alone with the
full PHQ-8, all three are also supported (deviation 11).

**Divergent** (statistic, two-sided p; intervals in the tables):

| hypothesis | full scales | gp_en cores | triple cores | en_val cores | verdict |
|---|---|---|---|---|---|
| D1 HiTOP↔GAD/PHQ > HiTOP↔BAARS | Δρ = .105, p = .002 | Δρ = .101, p = .004 | Δρ = .100, p = .002 | Δρ = .092, p = .002 | **supported** |
| D2 HiTOP → mood/anx-bothered > attention-bothered | ΔMI = .205, p = .002 | ΔMI = .160, p = .002 | ΔMI = .165, p = .002 | ΔMI = .154, p = .002 | **supported** (pooled sample; see AUCs) |
| D3 BAARS → attention > mood/anx | ΔMI = −.084, p = .002 | ΔMI = −.085, p = .002 | ΔMI = −.084, p = .002 | ΔMI = −.084, p = .002 | **not supported**; significant in the unpredicted direction on the MI scale, a base-rate effect (no difference in AUC) |
| D4 HiTOP-mood → mood > anxiety | ΔMI = .035, p = .060 | ΔMI = .044, p = .004 | ΔMI = .028, p = .12 | ΔMI = .027, p = .13 | **supported under the confirmatory GP–EN cores only** |
| D5 HiTOP-anx → anxiety > mood | ΔMI = −.006, p = .83 | ΔMI = .016, p = .036 | ΔMI = .001, p = .42 | ΔMI = −.001, p = .48 | **supported under the confirmatory GP–EN cores only**, borderline |

- **D3.** The negative mutual-information difference is a base-rate
  effect, not evidence that the BAARS total predicts mood/anxiety better.
  Mood/anxiety-bothered is true for 50% of respondents and
  attention-bothered for 15%. By AUC the BAARS total predicts the two
  equally in the pooled sample (.847 vs .846; bootstrap difference .001,
  95% CI −.038 to .039), and two indicators predicted equally well at
  those base rates differ in mutual information by about −.09 under a
  binormal model, against −.084 observed
  (`review_checks/audit/c2_bootstrap_check.py`). Within the
  general-population sample the BAARS total predicts attention-bothered
  better (.92 vs .81; difference .11, 95% CI .07 to .16), as
  hypothesised, and within the enriched sample slightly worse (.69 vs
  .73; −.04, −.15 to .07).
- **D2** is supported by the preregistered test under every scoring, but
  the support comes from the pooled and enriched samples (AUC .865 vs .773 pooled; .78 vs .59 enriched). Within the general-population sample the
  HiTOP sum predicts the two indicators equally (.83 vs .83).
- **D4** reaches significance only with the GP–EN cores, the
  preregistered scoring (p = .004; .006 when ten permutation seeds are
  pooled). Its half-sample interval there, −.006 to .094, still includes
  zero. The direction is consistent within both samples (AUC .84
  vs .81 in GP; .76 vs .68 enriched, full scales).
- **D5** also meets the preregistered test with the GP–EN cores
  (p = .036) and under no other scoring. The value is borderline, and a
  1000-permutation p near .04 carries a Monte Carlo standard error of
  about .009: rerun with nine other permutation seeds it ranges from .028
  to .054, and pooling the ten runs (10,010 permutations) gives p = .041,
  with a 95% Monte Carlo interval of .036 to .047
  (`review_checks/second_review/n6_d5_seed_stability_full.py`). Its
  half-sample interval, −.029 to .060, includes zero, so the size of the
  difference is not pinned down. An earlier version of this section called
  D5 "not established" on the strength of a seed check that did not
  reproduce the reported run; that requirement was not preregistered and
  has been dropped.
- The exploratory single-scale variants exd4 (anhedonic depression alone
  → mood specificity) and exd5 (anxious worry alone → anxiety
  specificity) are supported under all four scorings (p ≤ .032), with
  the same caveat as D4 and D5: 5 of their 8 half-sample intervals
  include zero (both under the full scales and under the GP–EN cores, and
  exd4 under the EN–VAL cores).

**Tests of equality (exploratory, not preregistered).** The hypotheses
say one association is stronger than another. Two tests of "the
difference is zero" are set beside the preregistered permutation p, for
the pooled sample (`convdiv_three_tests.csv`, `convdiv_bootstrap_*.csv`):
the half-sample p uses the preregistered statistic and the half-sample
distribution behind the intervals; the bootstrap resamples respondents
within sample 10,000 times and uses the Spearman difference for D1 and
the difference in AUC for D2–D5. Mutual information itself cannot be
bootstrapped (deviation 9), and AUC does not depend on base rates.

GP–EN cores (the confirmatory scoring):

| hypothesis | permutation p | half-sample p | bootstrap difference [95% CI] | bootstrap p |
|---|---|---|---|---|
| D1 | .004 | .002 | Δρ = .101 [.076, .127] | < .001 |
| D2 | .002 | .002 | ΔAUC = .089 [.049, .129] | < .001 |
| D3 | .002 (unpredicted) | .002 (unpredicted) | ΔAUC = −.002 [−.040, .037] | .93 |
| D4 | .004 | .10 | ΔAUC = .028 [.003, .053] | .029 |
| D5 | .036 | .48 | ΔAUC = .002 [−.020, .025] | .83 |
| exd4 | .032 | .21 | ΔAUC = .020 [−.007, .048] | .14 |
| exd5 | .002 | .13 | ΔAUC = .022 [−.002, .045] | .070 |

Across the four scorings:

| hypothesis | bootstrap p (full / gp_en / triple / en_val) | half-sample p (same order) |
|---|---|---|
| D1 | < .001 in all | .002 in all |
| D2 | < .001 in all | .002 in all |
| D3 | .98 / .93 / .98 / .98 | .008 / .002 / .008 / .008 (unpredicted) |
| D4 | .011 / .029 / .011 / .014 | .15 / .10 / .29 / .27 |
| D5 | .78 / .83 / .87 / .85 | .80 / .48 / 1.0 / .94 |
| exd4 | .022 / .14 / .006 / .088 | .094 / .21 / .038 / .11 |
| exd5 | .048 / .070 / .011 / .002 | .070 / .13 / .018 / .006 |

- **D1 and D2** hold under every test and scoring. For D1 the bootstrap
  interval matches the half-sample interval (.075 to .126).
- **D3** shows no difference in AUC under any scoring. The significant
  mutual-information difference in the unpredicted direction is the
  base-rate effect described above.
- **D4** is supported by the AUC bootstrap under all four scorings
  (difference .028–.034), though not within either sample alone (GP .026,
  95% CI −.012 to .064; enriched .054, −.032 to .141), and not by the
  half-sample test on the mutual-information scale (p = .10–.29).
- **D5** shows no difference under any test of equality or scoring (AUC
  .857 vs .855 with the GP–EN cores). Its permutation p of .036 says the
  anxiety sum is related to the indicators, not that it is specific to
  anxiety.
- **exd4 and exd5** are mixed: each is supported by the bootstrap under
  some scorings and not others (exd5 under three of four).

Fourteen of the sixteen hypothesis rows have the same outcome under all
four scorings; D4 and D5 are the two that differ. Core scoring changes no
convergent conclusion. For the divergent hypotheses it matters: the
confirmatory GP–EN scoring supports D4 where full-scale scoring does not
quite (p = .060), and supports D5 where no other scoring comes close.

![Validity hypotheses under the four scorings](figures/convdiv_core_comparison.png)

*Point estimates with 95% CIs per hypothesis × scoring (original full
scales, GP–EN cores, triple cores, EN–VAL cores; colors match the ICC
forest). Generated in `notebooks/NB_core_effects.ipynb`.*

## PHQ-8 follow-up (exploratory)

From `NB_phq8_gp_en_followup.ipynb` (`data/cfa_phq8_followup/`).

- **Conventional delta criteria see nothing for these instruments.**
  Under the ΔCFI ≥ −.01 / ΔRMSEA ≤ .015 screen, every PHQ/GAD/BAARS
  scale — including the three permutation-test failures — passes every
  delta level between GP and EN (their failures are configural, where
  delta criteria do not apply).
- **The two groups arrange the misfit differently.** A single factor
  fits poorly in both (robust CFI .90 in each). The enriched group carries
  more of a second dimension (second eigenvalue .98 vs .62; a 2-factor
  model reaches CFI .975 there and .935 in GP).
- **Item wording.** Item 2 was fielded as "Feeling down, depressed,
  irritable or hopeless", the PHQ-A wording, not the standard PHQ-8 item.
- **The largest scalar-invariant subset found has five items**:
  {phq_1, phq_2, phq_4, phq_6, phq_8} (configural p = .064). All 7- and
  6-item subsets fail; 4- and 3-item subsets were not searched (see the
  exhaustive-search section).

## HiTOP-SR item crosswalk (exploratory)

The 83 fielded Phase-1 HiTOP items compared against the current HiTOP-SR
(jmgirard/hitop package, vendored under `external/`, gitignored; commit
recorded in the script). Generated by
`notebooks/build_hitopsr_crosswalk.py`; tables:
`data/hitopsr_crosswalk.csv` (item level — every fielded item plus all
369 never-fielded SR items as `sr_only` rows) and
`data/hitopsr_crosswalk_scales.csv` (scale level). Matching is by
normalized item text only: the SR's `Original` HiTOP_### ids come from a
different master pool than the internalizing-pool `hitopNN` ids used
here.

- **36 of 83 fielded items carried into the SR** (33 verbatim + 3
  curated content rewrites: hitop268 → "I had trouble falling asleep",
  hitop124 → "I got anxious when others were watching me",
  hitop220 → "I was ashamed of myself").
- **SR (sub)scales composed entirely of fielded items**: Insomnia (4/4,
  one rewrite), Situational Phobias (4/4), Anxious Worry (3/3),
  Appetite Loss (3/3 — identical to the fielded scale), Shame/Guilt
  (3/3, one rewrite), Social Anxiety (5/5, one rewrite); Well-being is
  4/5 (SR's "I felt motivated" was not fielded), Panic 3/5, Cognitive
  Problems 2/5, Manic Energy 2/7.
- **Constructs without an SR counterpart**: appetite_gain,
  indecisiveness, separation_insecurity. anhedonic_depression survives
  only as one item in each of the Anhedonia / Depressed Mood / Lassitude
  subscales of Distress-Dysphoria; hyposomnia's two mania-flavored items
  moved to Manic Energy (Internalizing-Thought Disorder spectrum); Social
  Anxiety and Well-being now sit under Detachment.
- **Invariance cores vs the consortium's retention choices** (cf.
  `data/core_effects/core_inventory.csv`): convergent for hyposomnia
  (the GP–EN stepwise removed exactly the two items — hitop181,
  hitop231 — that the SR reassigned to Manic Energy) and appetite_loss
  (unchanged in the SR, fully GP–EN invariant here); opposed for
  anhedonic_depression (the GP–EN scalar core shares zero items with the
  three SR survivors hitop84/93/157, which the stepwise removed) and
  panic (triple scalar core {104, 126, 215} vs SR-retained
  {126, 211, 257}).
- **Administration format is identical** (same prompt structure, same
  4-point Not at all / A little / Moderately / A lot options); only the
  reporting window differs (SR: last 12 months; fielded: last two
  weeks), so the fielded data speak directly to the SR item sets under a
  2-week window.

## HiTOP-SR-composition subsets: invariance and ICC (exploratory)

For every SR (sub)scale with >= 3 fielded items, the SR item composition
was scored from the fielded data and run through the same
1000-permutation Wu-Estabrook ladders (three pairs, WLSMV, strict max
level) and ICC(2,1) machinery as the main analysis. Script:
`notebooks/run_sr_subsets.py` (rehearsed at 50 permutations in
`data/rehearsal_sr_subsets/` first); results:
`data/cfa_sr_subsets/sr_cfa_res.csv` and
`data/cfa_sr_subsets/icc_sr_subsets.csv`. Rewritten SR items are proxied
by their fielded ancestors (hitop124, hitop220; sr_insomnia_verbatim
instead drops the rewritten item); SR Appetite Loss is item-identical to
the fielded appetite_loss scale and is not rerun. Not runnable
(< 3 fielded items): Cognitive Problems, Manic Energy, and the three
Distress-Dysphoria mood subscales.

First failing level per subset x pair (same convention as the main
table). Four subsets have three items (sr_anxious_worry,
sr_insomnia_verbatim, sr_shame_guilt, sr_panic_partial), so their
configural level is not testable (deviation 6) and their entries start at
thresholds:

| SR subset (items) | V_GP | V_EN | GP_EN |
|---|---|---|---|
| sr_anxious_worry (3) | scalar | scalar | scalar |
| sr_situational_phobia (4) | scalar | scalar | scalar |
| sr_insomnia_verbatim (3) | scalar | configural (non-convergent) | configural (non-convergent) |
| sr_social_anxiety (5, 1 proxy) | configural | configural | configural |
| sr_shame_guilt (3, 1 proxy) | **passes strict** | **passes strict** | scalar |
| sr_well_being_partial (4 of 5) | metric | metric | metric |
| sr_panic_partial (3 of 5) | metric | scalar | **passes strict** |

Notable cells:

- **sr_shame_guilt passes strict invariance in both time-window
  comparisons** (V_GP p = .42, V_EN p = .87) — the SR's 3-item
  Shame/Guilt composition survives the 1-year-to-2-week change intact —
  but fails scalar between GP and EN (p = .031).
- **sr_insomnia_verbatim {hitop160, hitop254, hitop261} does not converge for V_EN or GP_EN** (the three-item model is
  saturated, so non-convergence usually signals an inadmissible solution;
  this was not examined further), whereas the stepwise core
  {160, 254, 268} was triply scalar-invariant: the item the SR retained
  verbatim (261, early waking) is the one the stepwise search removed,
  and the item the SR rewrote (268, sleep-onset) is the one that made
  the fielded core work.
- sr_social_anxiety fails configural everywhere (permutation p = .001 to
  .028 with robust RMSEA .18-.22), mirroring the full fielded scale —
  the SR's 5-item selection does not repair the structure, although a
  repair exists: the exhaustive search (above) found a triply
  scalar-invariant 4-item subset sharing only two items with the SR
  selection.
- The scalar wall dominates otherwise: sr_anxious_worry and
  sr_situational_phobia are metric-invariant in every pair but fail
  scalar in every pair, so under a 2-week window these SR compositions
  support correlational/reliability use but not mean comparisons across
  these populations (observed-mean comparisons would in any case need
  strict invariance; deviation 7).
- sr_panic_partial (the 3 fielded of 5 SR panic items) passes strict
  between GP and EN, like the full fielded panic scale.

ICC(2,1), combined GP+EN recontact sample (n = 653; per-sample values in
the CSV): sr_social_anxiety .87, sr_anxious_worry .86, sr_shame_guilt
.85, sr_well_being_partial .84, sr_panic_partial .82,
sr_insomnia_verbatim .81, sr_situational_phobia .79 — all in the "good" range and closely tracking the parent full scales
(.77-.90). As for the full scales, the pooled values are inflated by the
severity gap between samples; the enriched-sample values are lower (the
lowest are .70).

## Provenance and pending items

### Revision history

- **November 2026 reviews.** Three independent code reviews and audits of
  them (2026-11-13, 2026-11-24, 2026-11-30;
  `HANDOFF_review_findings_and_fixes.md`,
  `HANDOFF_review_audit_addendum.md`, `review_checks/codex/REVIEW.md`) led
  to corrections. The invariance ladders, the invariant cores and the ICC
  values did not change. The divergent validity tests were recomputed
  (two-sided, as preregistered; mutual information averaged over 20
  tie-breaking draws; half-sample intervals; "prefer not to answer"
  exclusions per hypothesis), tests of equality were added beside them,
  and several claims were narrowed: the configural level of three-item
  sets is not testable, each core's strict status is reported, and
  per-sample ICCs are given. The saved ladder tables were given
  `config_status` and `n_items` columns by
  `notebooks/relabel_configural_status.py`; no saved ladder was rerun.
- **Scale-back, 2026-12-01.** The report was cut back to the
  preregistered outline plus the exploratory extensions named at the top.
  Removed, with their notebooks, scripts, package code
  (`hitop_cfa.effect_size`, `hitop_cfa.efa`), tables and figures: the wave
  and crossed-wave comparisons; the effect sizes of the invariance
  violations; the effects in the invariant cores; the conventional
  ΔCFI/ΔRMSEA screen; the calibrated alternatives (RMSEA_D, DMI); the
  comparison of decision rules with effect size; and the effect-size
  passages of the PHQ-8 follow-up and the SR-subset section. No retained
  result changed: the kept cells of `NB_core_effects.ipynb` were
  re-executed after its effect-size section was removed, and every
  validity table is identical to its previous copy.

The full revision notes, and everything removed, are in the version at
the git tag `PreCut` (`git checkout PreCut`).

### Standing notes

- `NB_5_compare_to_archived.ipynb` is the pre-measEq regression harness;
  its equality assertions are *expected to fail* against the corrected
  pipeline and it is retained only as the refactor paper trail.
- `NB_4_convdiv.ipynb` keeps the original validity code as a paper trail
  and is superseded by `NB_core_effects.ipynb`; it still has the
  one-sided, single-seed tests and must not be used for reporting.
- The en_val two-way stepwise run (`NB_2_cfa_as_reg_en_val.ipynb`,
  results in `data/cfa_en_val/`) completed 2026-08: 12 of 14 scales reach
  a pair-specific core (10 scalar-level — including insomnia's 3-item
  core {160, 254, 268}, identical to the 3-way core — 2 metric;
  cognitive_problems and indecisiveness none). Four of its nine reduced
  cores have three items; one of them (anxious worry) had a configural
  p of .017 that the earlier code passed through the secondary criteria
  and is now recorded as not testable.
- The gp_val two-way run (`NB_2_cfa_as_reg_gp_val.ipynb`,
  `data/cfa_gp_val/`, 2026-09-30) is complete: its baseline ladders are
  identical to the 3-way V_GP rows, and 12 of 14 scales reach a
  pair-specific core (9 scalar, 3 metric; none for appetite_loss and
  shame_guilt). It is not used downstream.
- All exhaustive searches (14 HiTOP 3-way + the 3 gp_en other-scale
  failures) are complete and consolidated: `NB_2_cfa_exploratory.ipynb`
  rerun 2026-09-29, producing `data/cfa/exhaustive_scalar.pkl` and
  `data/cfa/other_scales_exhaustive.pkl`.
- The divergent-validity permutations and half-samples are drawn from one
  random stream, row set by row set, so a call to `run_divergent` that
  requests only some hypotheses does not reproduce a full run with the
  same seed. Reported runs request every hypothesis.
- Permutation p-values are computed by semTools as the share of
  permutations at or above the observed statistic, with no +1
  correction, so a recorded 0 means p < .001. They are reproducible for a
  given number of worker processes; the Biowulf and local runs used
  different numbers.

### Pending

- **Open from the 2026-11-30 review** (`review_checks/codex/REVIEW.md`):
  - *C5.* The worker record stores the requested worker count when
    semTools silently runs serially (one worker) or caps the count.
  - Small corrections: the exhaustive searches test three delta levels
    plus configural per pair; the pooled ten-seed p uses 10,000
    permutations plus ten copies of the observed statistic.
- **`NB_2_cfa_as_reg.ipynb` is committed without outputs.** It is the
  main confirmatory notebook; its results are in `data/cfa/`. Re-executing
  it takes days and would rewrite those tables.
- **Data in the repository.** Since 2026-12-01 the result tables cited
  here, the preprocessed datasets and the inputs are tracked under
  `data/`. The survey exports are de-identified copies (case ID replaced
  by an arbitrary `subject_id`; state, education, marital status, income
  and number of children removed; `notebooks/deidentify_raw_exports.py`).
  No result changed: the regenerated datasets match the originals in
  every remaining column and the ICC tables are byte-identical.
- **Calibration of the permutation ladder.** A small simulation
  (`review_checks/perm_sim.R`: 5 items, 100 replicates per condition,
  strict invariance holding while latent means and variances differ as in
  gp_en and val_gp) gave rejection rates of 4–12% at a nominal 5%, and
  3–9% in an exchangeable control that shares its random seeds. That rules
  out gross miscalibration only. At least 1000 replicates per condition,
  with 3- and 10-item designs, are needed before the paper leans on it.
- **The prereg's two exclusion-sensitivity analyses** have not been run
  (deviation 10).
- **The triple well-being core** rests on an arbitrary tie-break (see
  Invariant cores); re-deriving it means rerunning that stepwise search.
- The notebooks re-executed for the November revisions and the scale-back
  were run with
  `review_checks/tools/run_notebook_inprocess.py` (cell by cell in one
  process), not through a Jupyter kernel. A normal re-execution should
  reproduce them.
