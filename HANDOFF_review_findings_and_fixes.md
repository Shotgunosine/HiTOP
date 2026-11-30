# Review findings and proposed fixes (for audit before any change is made)

Date: 2026-11-13. Reviewer: Claude (Fable 5.2), at the request of Dylan Nielson.

**Update, 2026-11-13 (later the same day): the fixes have since been implemented**, as
amended by the audit (`HANDOFF_review_audit_addendum.md`) and with the author's decisions
on its six open questions (all accepted as the audit recommended). The record of what
changed is in `RESULTS.md`, "Provenance and pending items". The text below is the review
as it stood before implementation.

**Update, 2026-11-20:** a second review of the repository after the fixes is in
section 10 (findings N1–N20). Sections 1–9 are unchanged.

**Update, 2026-11-24: the section 10 fixes have been implemented**, as amended by the
audit of that section (`HANDOFF_review_audit_addendum.md`, section 10) and with the
author's choices on its open points. The record of what changed is in `RESULTS.md`,
"Provenance and pending items", revision of 2026-11-24; line numbers in section 10 refer
to `RESULTS.md` as it stood before that revision. Two prereg citations in N1 and N2 were
corrected (the core definition and the item-removal rule are at prereg line 209).

**Status at the time of writing: nothing in the analysis has been changed.** This document lists what a
review of the repository found, the evidence for each finding, and the proposed
fix. It is written for an independent auditor who has not seen the review
conversation. The only files added to the repository are this document and the
`review_checks/` directory (scripts and small outputs that reproduce the
evidence). No existing file was modified.

The audit task: for each finding, confirm or refute it, and say whether the
proposed fix is correct and sufficient. Section 9 lists the points where the
reviewer is least sure.

## 1. Scope and overall result

The review covered `src/hitop_cfa/`, the notebooks that produce the numbers in
`RESULTS.md`, and the saved result tables under `data/` (gitignored; present on
the author's machine).

- **The saved tables reproduce `RESULTS.md` almost everywhere.** All cells of
  the 3-way first-failing-level table (42), the wave table (30) and the
  SR-subset table (21) match, as do the cell counts (48 cells: 40 fail, of which
  29 at a delta level and 11 at configural; 8 pass strict) and nearly all
  effect-size, ICC and validity numbers.
- **The ladder machinery is sound.** Wu–Estabrook model generation, the df
  guard, per-level model symbols and p-value extraction are correct. ICC is a
  true ICC(2,1); all 52 saved ICCs were recomputed independently to four
  decimals. Scale construction matches the validation scoring syntax.
- **The problems are in three places:** the effect-size and validity code behind
  top-level findings 4, 6 and 8; a set of claims worded more strongly than the
  evidence supports; and reproducibility from a clean checkout.

## 2. Decisions already made by the author

| # | Question | Decision |
|---|---|---|
| D1 | How to present net sum-score bias, which is not identified (finding F2) | Report it under several stated assumptions |
| D2 | Divergent hypotheses are tested one-sided; the prereg says two-sided (F4) | Switch to two-sided |
| D3 | "Prefer not to answer" is coded as not-bothered (F6) | Exclude those respondents, as preregistered |
| D4 | Exhaustive searches stop at the first size with a success (F8) | Do not extend the search; narrow the claim to "the largest invariant subset found by exhaustive search" |

## 3. How to reproduce the evidence

From the repository root:

```
export PATH="$PWD/.pixi/envs/default/bin:$PATH" R_HOME="$PWD/.pixi/envs/default/lib/R" MPLCONFIGDIR="$TMPDIR/mpl"
python review_checks/<script>.py
```

Calling the pixi Python directly without `R_HOME` fails on `import hitop_cfa`.
Installed versions at review time: lavaan 0.7.2, semTools 0.5.8.903.

| Script | Supports | What it does | Runtime |
|---|---|---|---|
| `check_dif.py` → `check_dif_out.csv` | F1, F2, F3-dMACS | Refits the metric model for all 48 cells; recomputes net/gross bias as the repo does, with group-2 residual variances, and under leave-one-out anchors; compares model-implied with observed group means | ~1 min |
| `check_atten.py` → `check_atten_out.csv` | F3 | Computes the attenuation measure for every scale with ≥ 5 items and redoes the rule comparison under three definitions | ~1 min |
| `check_twosided.py` | F4, F5 | One-sided and three two-sided p-values from the saved permutation tables | seconds |
| `check_convdiv.py` | F4, F5 | Label base rates, normalised MI, AUCs; subsample versus real bootstrap SD for D1 | ~1 min |
| `check_3item.py`, `check_3item_b.py` | F7 | Shows df = 0 and χ² ≈ 1e-12 for 3-item configural models; inspects the two unrescued 3-item fits | ~2 min |
| `check_tables.py` | F8–F10, section 6 | Exhaustive-search coverage, per-sample ICCs, and the small numeric corrections, from saved tables only | seconds |
| `perm_sim.R` → `sim_*.csv` | Section 8 | Type I error simulation for the permutation ladder (`Rscript review_checks/perm_sim.R <gp_en\|val_gp\|control> 100 100 10 out.csv`) | ~9 min per condition on 10 cores |

The `.csv` outputs are gitignored by the repository's `*.csv` rule.

## 4. Summary of findings

"Verified" means the reviewer reran or recomputed it directly. Severity is the
reviewer's judgement of how much a reported conclusion depends on it.

| ID | Finding | Affects | Severity | Verified by |
|---|---|---|---|---|
| F1 | DIF effect sizes omit group-2 residual variances | Findings 4, 8; effect-size, core-effects, SR sections | High | Refit, 48 cells |
| F2 | Net sum-score bias is near zero by construction (not identified) | Findings 4, 8 | High | Algebra + refit |
| F3 | Practical-significance composite is partly circular | Finding 8 | High | Recomputation |
| F4 | Divergent tests are one-sided; D3 "reversal" is a base-rate artifact | Finding 6, D table | Medium | Recomputation |
| F5 | "Bootstrap" CIs are 80% subsamples, about half the correct width | D table CIs, validity figure | Medium | Recomputation |
| F6 | "Prefer not to answer" coded as not-bothered | C7, D2–D5 | Medium | Code read + counts |
| F7 | Configural test is vacuous for 3-item sets; two side effects | Core and SR claims | Medium | Refit |
| F8 | Exhaustive-search claims overstate coverage | Exhaustive and PHQ-8 sections | Medium | Saved tables |
| F9 | ICC statements hold only in the pooled sample | Finding 7, ICC section | Medium | Saved tables |
| F10 | Wording and number errors in `RESULTS.md` | Various | Low | Saved tables |
| F11 | Smaller code issues (retry path, rounding, docstrings, stale cell) | None of the reported numbers | Low | Code read |
| F12 | Not reproducible from a clean checkout | All | Medium | `git ls-files`, notebook metadata |

## 5. Findings in detail

### F1. DIF effect sizes omit the group-2 residual variances

**Where:** `src/hitop_cfa/effect_size.py:109-118` (the `compute` closure). Used
by `NB_invariance_effect_sizes.ipynb`, `NB_core_effects.ipynb` (section B),
`NB_practical_significance.ipynb`, `notebooks/run_sr_effect_sizes.py` and the
PHQ-8 follow-up.

**What is wrong:** the function fits the Wu–Estabrook metric model. In that
model the group-2 item intercepts *and* the group-2 residual variances are free
(the module docstring mentions only the intercepts). The group-2 expected-score
curve is computed as `Φ(λ·t + d − τ)`, i.e. with residual SD 1. The
model-implied curve is `Φ((λ·t + d − τ)/√θ₂)`. Fitted θ₂ values are far from 1,
for example 0.63 to 2.68 for situational phobia, validation–GP.

**Evidence (`check_dif.py`):**

- The script reproduces the repo's numbers exactly when θ₂ is ignored (for
  example situational phobia val_gp net −1.90% of range; gp_en gross 5.12%).
- With θ₂ ignored, the implied group-2 mean sum misses the observed mean; with
  θ₂ included it matches to about .003 points in every cell. Situational phobia
  val_gp: observed 1.988, repo curves 1.707, with θ₂ 1.990.
- Effect on results (net bias, % of scale range, repo → with θ₂):
  situational phobia val_gp −1.90 → −0.01; hyposomnia val_gp −0.76 → +0.44;
  situational phobia val_en −0.79 → +1.41; appetite loss val_gp +0.70 → +1.27;
  PHQ-8 gp_en +0.75 → +1.27. Gross bias moves less (5.12 → 4.14 at most).
- The one "net-bias CI excluding zero" in `RESULTS.md` (situational phobia
  val_gp, −0.29 points) is almost exactly the missing 0.28 points of group-2
  mean. It is expected to disappear after the fix; the CI has not been
  recomputed.

**Proposed fix:**

1. Look up each item's group-2 residual variance index
   (`op == '~~'`, `lhs == rhs == item`, `group == 2`) and divide the group-2
   curve argument by `sqrt(max(θ₂, small positive))`, in the point estimate and
   in every simulated draw.
2. Add a self-check: implied group-1 and group-2 mean sums must match the
   observed means within a tolerance (0.05 points is comfortably loose).
3. Correct the docstring and the comment at line 68 ("equality-constrained
   parameters share one index" is not true in lavaan 0.7; they have separate
   indices and equal values, which the code happens to handle).
4. Use the pooled within-group SD for dMACS (line 92). It currently uses the SD
   of both groups combined, which is 0–15% larger (median ratio up to 1.125 in
   gp_en cells), so dMACS is understated by that much.

**Rerun:** all four consumers; fit-only, minutes, no permutations.

**Audit points:** after this fix "DIF" has two sources (intercept and residual
variance). The proposed code reports their combined effect. Whether to also
report the intercept-only part separately is a presentation choice. The latent
gap α is still defined from the intercepts alone (see F2).

### F2. Net sum-score bias is near zero by construction

**Where:** `effect_size.py:100-101`.

**What is wrong:** the model gives p group-2 intercepts ν_i. The code writes
ν_i = λ_i·α + d_i and needs one extra constraint to separate the latent gap α
from the item DIF d_i. It chooses α by precision-weighted least squares, which
imposes λ′W⁻¹d = 0. Net bias is approximately a positively weighted sum of the
d_i, so it is forced close to zero whatever the true pattern. Any other α fits
the data identically.

**Evidence (`check_dif.py`, columns `net_anchor_min_pct`, `net_anchor_max_pct`):**
treating each item in turn as DIF-free gives net bias ranges such as −9.2% to
+12.1% of range (well-being val_gp, reported −0.5%), −8.1% to +5.7% (anhedonic
depression val_gp), −6.8% to +6.5% (PHQ-8 gp_en). The narrowest is cognitive
problems gp_en, −1.3% to +1.2%. Single-item anchors are the outer envelope, not
plausible estimates. These ranges were computed with the repo's uncorrected
curves and should be regenerated after F1.

**Consequences for `RESULTS.md`:**

- "Only 1 of 49 net-bias CIs excludes zero" (lines 42-46, 382-389) is a property
  of the identification, not evidence that item effects cancel. The CIs carry
  sampling error only.
- "Real severity gaps dwarf the measurement bias" (lines 800-804) restates the
  same assumption.
- Gross bias and dMACS are near their most favourable values, because α
  minimises weighted squared DIF. Treat "never exceeds ~5%" as a lower bound.
- "109 of 328 item DIF estimates exclude zero" stands: differences between
  items' shifts are identified.
- The scalar permutation test has the same blind spot (a shift common to all
  items is indistinguishable from a latent mean difference). For
  validation–GP, a shorter time window plausibly shifts every item together, so
  this is the comparison where the assumption is weakest. This last sentence is
  the reviewer's inference, not a tested result.

**Proposed fix (decision D1):** keep the current estimate, relabelled
"balanced-DIF assumption", and add to `dif_effect_sizes` and its output tables:

- a median-anchored estimate (α = median of ν_i/λ_i; assumes most items are
  DIF-free),
- the leave-one-out anchor range for net and gross bias,
- CIs for each from the same parameter draws.

Reword finding 4 and the effect-size section to say: item-level DIF is real and
heterogeneous; gross bias is at least a few percent of range; net bias in mean
comparisons is not identified without an anchoring assumption and is reported
under the stated ones.

### F3. The practical-significance comparison is partly circular

**Where:** `notebooks/NB_practical_significance.ipynb`, cell 6 (`cell_atten`)
and cell 10 (`PS['atten90']`, `PS['any']`).

**What is wrong:**

- A cell is "consequential" if dMACS ≥ .40, or gross bias ≥ 5%, or the net-bias
  CI excludes zero, or attenuation ≤ .90. Of the 15 consequential cells, 12
  qualify only through attenuation; the three DIF criteria contribute 3.
- Attenuation was computed only for scales the permutation ladder had already
  failed at configural (it reads `dimensionality_effect_sizes.csv`). Every other
  cell is missing and `fillna(1.0)` makes it "not consequential".
- Values are joined by scale and group across pairs. Five of the 12 are not
  configural failures in their own pair; one (separation insecurity, gp_en)
  passes strict.
- Attenuation is a property of one group's structure, not of a between-group
  difference. PHQ-8 gp_en has ωH .77 (GP) and .76 (enriched).
- 21 of 48 cells cannot be assessed (fewer than 5 items, or non-converged EFA)
  and are counted as fine.
- `RESULTS.md` line 619 says "12 (the configural failures)". There are 11
  configural failures, and only 7 of the 12 are among them.

**Evidence (`check_atten.py`):** computing attenuation for every scale with ≥ 5
items gives 20 cells ≤ .90, including 4 of the 8 cells that pass strict.

| Definition of "consequential" | Cells | Conventional (precision / recall / κ) | Permutation (precision / recall / κ) |
|---|---|---|---|
| As in the notebook (reproduced exactly) | 15 | .18 / .27 / −.25 | .35 / .93 / +.10 |
| Attenuation computed for all assessable scales | 22 | .27 / .27 / −.34 | .45 / .82 / −.03 |
| DIF criteria only | 3 | .14 / 1.00 / +.15 | .07 / 1.00 / +.03 |

So "conventional cutoffs do worse than chance, missing 11 of 15" and
"permutation recall .93" both depend on the attenuation component. "All rules
flag far more cells than have a detectable DIF consequence" holds under every
definition, but rests on measures affected by F1 and F2.

A related caveat on the Spearman table (lines 628-642): the permutation
severity is the minimum p up to the first failure, with 11 cells at exactly 0
and only 25 distinct values in 48 cells, while the fit-index severities use all
four transitions. The comparison is not like-for-like. How much of the gap in ρ
this explains was not measured.

**Proposed fix:** remove attenuation from the composite; report it separately
as a per-group dimensionality result for every assessable scale; treat
unassessable cells as missing; rerun the rule comparison on the DIF measures
after F1; rewrite finding 8 accordingly and state that it rests on a handful of
cells.

### F4. Divergent tests are one-sided; the D3 "reversal" is a base-rate artifact

**Where:** `src/hitop_cfa/convdiv.py:421-424` (p-value), `:449` (`supported`).

**What is wrong:** the prereg lists D1–D5 as "(2-sided)" and its August 2023
update says "We will change these hypotheses to 2-sided tests". The code
computes the upper-tail p only. This is not in the deviations list.

**Evidence (`check_twosided.py`):** the script reproduces every reported p from
the saved permutation tables. The permutation null is not centred on zero
(means about +.04 for D2 and −.03 for D3), so the reviewer recommends the
equal-tail definition `p = min(1, 2·min(p_upper, p_lower))`, which assumes
neither symmetry nor centring.

| Hypothesis | Scoring | One-sided (reported) | Equal-tail two-sided | Verdict change |
|---|---|---|---|---|
| D3 | full / triple / en_val | .984 | .034 | significant, reversed direction |
| D3 | gp_en | 1.000 | .002 | significant, reversed direction |
| exd4 | triple | .040 | .080 | loses support |
| D1, D2 | all | .001 | .002 | none |
| D4, D5, exd5 | all | — | — | none |

*Correction to what was relayed during the review:* an earlier summary used
`mean(|perm| ≥ |obs|)`, under which exd5 (not exd4) loses support in two
scorings. The three definitions are tabulated by the script; the auditor should
confirm the choice.

**The D3 reversal is not substantive** (`check_convdiv.py`). Mutual information
is bounded by the entropy of the label. Mood/anxiety-bothered has base rate .49
(entropy .69 nats); attention-bothered has .15 (entropy .43). For the BAARS
total: MI .117 (attention) vs .188 (mood/anxiety), but MI divided by label
entropy is .274 vs .271, and AUC is .846 vs .841. D2 is robust to this (AUC
.857 vs .774).

**Proposed fix (decision D2):** compute the equal-tail two-sided p; keep the
one-sided p as a secondary column; `supported` = two-sided p < .05 and
statistic in the predicted direction. Add AUC (or MI / label entropy) as a
companion column for D2–D5, leaving the preregistered statistic primary. In
`RESULTS.md`, report D3 as a significant difference in the unpredicted
direction that is attributable to label base rates.

### F5. The divergent "bootstrap" CIs are subsampling intervals

**Where:** `convdiv.py:426-432`.

**What is wrong:** each replicate is an 80% sample *without* replacement within
sample type. The spread of such subsamples around the full-sample estimate is
`sqrt((1−f)/f)` = 0.5 times the sampling SD for f = .8, so the percentile
intervals are about half the correct width. They are labelled bootstrap 95% CIs
in `RESULTS.md` (line 353) and in the validity figure.

**Evidence (`check_convdiv.py`):** for D1, subsample SD .0060 versus real
stratified bootstrap SD .0121 (ratio 2.02). Symptom in the saved tables:
full-scale D4 has p = .16 with a CI excluding zero.

**Proposed fix:** keep subsampling (a with-replacement bootstrap creates
duplicate points, which breaks the nearest-neighbour MI estimator). Report the
interval as full-sample estimate + 2 × the 2.5 and 97.5 percentiles of the
subsample deviations from the subsample mean. Rename "bootstrap" to
"subsampling" in code, tables and text.

**Audit point:** confirm the scale factor and the centring choice. Centring on
the subsample mean is proposed because the MI estimator's bias depends on n.

### F6. "Prefer not to answer" is coded as not-bothered

**Where:** `notebooks/NB_1_preprocess_and_descriptive.ipynb`, cell 5:
`clean_mood_diagnosis`, `clean_anxiety_diagnosis`, `clean_attnt_dx`, their
`_recontact` twins, and `moodanxiety_bothered = mood_bothered | anxiety_bothered`
in `load_data`.

**What is wrong:** each indicator is initialised to `False` and set `True` only
where the bothered item equals 1. A non-answer on the diagnosis item or on the
bothered item therefore becomes `False`. The prereg ("Missing data") says such
participants are excluded from analyses using the indicators. The dropna branch
in `NB_core_effects.ipynb` that mentions these exclusions never triggers (0 rows
dropped).

**Evidence (value counts in `data/finaldata/dat_{gp,en}_grid1st_full.csv`):**

| Cohort | n | Mood | Anxiety | Attention |
|---|---|---|---|---|
| GP | 497 | 5 (`mood_yn` = 933) | 8 (`anxiety_yn` = 3) | 2 (`attention_yn` = 933) |
| Enriched | 305 | 7 (2 diagnosis + 5 bothered = 933) | 7 (3 + 4) | 4 (2 + 2) |

A subagent reported 11 GP and 12 enriched respondents with a non-answer on at
least one indicator; the reviewer verified the per-indicator counts above but
not the overlap.

**Proposed fix (decision D3):**

1. In the `clean_*` functions, set the indicator to missing when the diagnosis
   item or the bothered item is a non-answer.
2. `moodanxiety_bothered`: True if either component is True; False if both are
   determined False; otherwise missing.
3. Drop missing rows per hypothesis: C7 on `moodanxiety_bothered`; D2 and D3 on
   mood/anxiety and attention; D4 and D5 on mood and anxiety. D1 uses no
   indicator and should keep everyone. `run_validity` currently drops listwise
   across all D columns, which would also remove these rows from D1.
4. `check_convergent_hypotheses` casts the indicator with `astype(int)`; drop
   missing rows before that line.

**Non-answer codes (confirmed 2026-11-13):** `anxiety_yn` (raw `FNM_Q29`) uses
code 3 for "Prefer not to answer", where `mood_yn` (`FNM_Q24`) and
`attention_yn` (`FNM_34`) use 933. This comes from the survey instrument, not
from the repository's code: the questionnaire in `data/` lists the options for
`FNM_Q29` as 1 Yes / 2 No / 3 Prefer not to answer, and the raw YouGov files
contain the value 3 (GP 8 of 500, enriched 3 of 310; same coding at recontact).
`NB_1` only renames the column and never recodes it. The exclusion must
therefore test `anxiety_yn == 3`, not 933. All three bothered items use 933.

**Audit points:** After the change, confirm that every item column in
`finaldata` is byte-identical to the current files, so that the saved
permutation results remain valid.

**Related:** the prereg's primary exclusion rule is "pass the first three
attention checks". `do_checks` reads two (`FNM_Q8_5`, `FNM_Q22_3`); the added
first-page check `FNM_Q1_attn` equals 4 for everyone, so sample sizes do not
change, but its pass code could not be confirmed because the 8.25.23
questionnaire is not in the repository. The prereg's two exclusion-sensitivity
analyses are not reported in `RESULTS.md`.

### F7. The configural test is vacuous for 3-item sets

**Where:** every ladder entry point: `fit.py:221-252`,
`stepwise_metric.py:57-73`, `stepwise_scalar.py:176-218`,
`exhaustive.py:164-187`; tie-break in `stepwise_metric.py:271-288`.

**What is wrong:** a one-factor model for three 4-category items has 12 sample
statistics and 12 parameters per group, so df = 0 and χ² is zero up to optimiser
precision. The permutation p compares floating-point residue.

**Evidence (`check_3item.py`):** appetite loss gp_en: χ² = 2.5e-12, df = 0;
permuted χ² between 5e-14 and 2e-11. Across the 367 three-item configural
p-values stored in the exhaustive searches the median is .50 and 7.1% are below
.05. When the noise p falls below .05 the secondary criteria rescue it (CFI = 1,
TLI = 1, RMSEA = 0); every configural rescue in the saved results is a 3-item
set (subagent-reported; the reviewer confirmed the mechanism and two cases).
Reported verdicts are therefore unaffected.

Later steps remain real tests for 3-item sets (model df 3, 5, 7, 10 at
thresholds, metric, scalar, strict), with less information than for longer
scales.

**Consequences:**

1. "Passes configural" is an assumption, not a result, for: the 3-item full
   scales (appetite loss, indecisiveness); 5 of the 10 triple cores (anxious
   worry, appetite gain, insomnia, panic, well-being); 5 of the 9 reduced gp_en
   cores (appetite gain, hyposomnia, insomnia, shame/guilt, situational phobia);
   four SR subsets (anxious worry, insomnia, shame/guilt, panic); and every
   size-3 success in the exhaustive search. Shrinking any scale to three items
   "restores" configural invariance regardless of content.
2. The stepwise tie-break becomes arbitrary. When the configural ablation
   reaches 3-item candidates, all pass and all tie on CFI, TLI and RMSEA, and
   `_pick_by_cascade` returns the first in enumeration order. The triple
   well-being core was chosen this way (`data/cfa/well_being_history.pkl`,
   iteration 6: from {9, 23, 149, 250}, all four candidates tied, hitop9
   dropped). Neither scalar-invariant well-being subset found by the exhaustive
   search was among the four, so this did not cost a scalar core. The same
   happened for panic in the gp_val run, which is not reported.
3. `fit_is_converged` passes degenerate fits (`check_3item_b.py`). Two 3-item
   subsets in the exhaustive search (anhedonic depression {92, 157, 246} and
   well-being {9, 106, 149}, val_gp) have one loading near 1e9, χ² of 1.02 and
   0.05 on 0 df, and missing robust indices. They were recorded as configural
   failures, which is defensible, but nothing guards against such fits
   elsewhere. lavaan's `post.check` returned TRUE for both. Whether any larger
   model behind a reported result is degenerate was not checked.

**Proposed fix:**

1. When df = 0, skip the configural permutation and record the level as "not
   testable" (treated as passing so the ladder continues).
2. Store an explicit configural status (pass / rescued / fail / not testable /
   non-converged) in every output table, and replace the three separate
   inferences of it (`NB_invariance_plot` cell 6, `NB_invariance_effect_sizes`
   cell 4, `NB_calibrated_criteria` cell 8) with one shared function. They agree
   today only because no baseline row was rescued.
3. Add a degenerate-fit check after convergence (for example a bound on
   absolute loading size) and treat a hit as a failed, flagged level.
4. For saturated ablation candidates, carry all tied candidates to the
   thresholds test, or at minimum record the pick as arbitrary in the history.
5. Relabel the existing df = 0 rows in the saved tables; no rerun is needed for
   them. Scan the baseline and core fits for degeneracy before deciding whether
   anything needs rerunning. Rerun the well-being triple stepwise search with
   the new tie-break (then its ICC and the triple-core validity scoring), or
   disclose the arbitrary pick.

### F8. Exhaustive-search claims overstate coverage

**Where:** `src/hitop_cfa/exhaustive.py:345-385`; `RESULTS.md` lines 258-300 and
461-466.

**Evidence (`check_tables.py`):**

- The search descends from the largest size and stops at the first size with a
  success. Sizes never tested: PHQ-8 sizes 4 and 3 (126 subsets); separation
  insecurity 6 to 3; social anxiety 3; inattention and SCT 5 to 3.
- "The only scalar-invariant PHQ subset of any size" is therefore unsupported.
  {phq_1, 2, 4, 6, 8} is the only passing subset among sizes 5 to 7.
- Anhedonic depression "967 combinations tested": 117 of the 967 entries (all
  size 9 and 8, 62 of size 7) carry `reason = 'seeded_from_overnight_log'` with
  no stored p-values; the source log is not in the repository.
- Appetite loss and indecisiveness are 3-item scales; their "search" contains 0
  combinations and the refutation is the full-scale baseline.
- "Refuted" means failing any one of up to 12 tests at .05, or the parametric
  pre-screen at .005, or non-convergence. With that many tests a truly invariant
  subset can be refuted by chance.
- Successes are selected from many candidates and several rest on marginal
  p-values (reported by a subagent from the stored `pair_ps`; spot-checked, not
  fully recomputed): social anxiety {114, 117, 129, 204} is 1 of 837 subsets
  tested, with p = .096 and .059 at two steps; PHQ-8 {1, 2, 4, 6, 8} has
  configural p = .064.

**Proposed fix (decision D4):** no further searching. In `RESULTS.md` describe
each success as "the largest invariant subset(s) found by exhaustive search"
and state the sizes searched; replace "proven none exists" with "no subset of
the sizes searched passed every test"; state the 117 seeded entries and the two
empty searches; note the multiplicity and selection caveats.

### F9. ICC statements hold only in the pooled sample

**Evidence (`check_tables.py`, from `data/icc/`):**

| Measure | Combined | GP | Enriched |
|---|---|---|---|
| HiTOP total | .931 | .926 | .837 |
| PHQ-8 | .907 | .885 | .828 |
| BAARS total | .900 | .892 | .825 |
| GAD-7 | .873 | .860 | .756 |
| HiTOP subscales (range) | .77–.90 | .77–.90 | .72–.85 |

- Pooling adds between-sample variance, so combined values are inflated
  relative to either sample.
- In the enriched sample three measures fall below .75 (hyposomnia .715,
  indecisiveness .723, hyperactivity .723), so "good-to-excellent" does not
  hold there.
- Core losses exceed the stated bounds within samples: triple well-being core
  in enriched .790 → .632 (loss .158); EN–VAL anhedonic depression core in GP
  .110; gp_en situational phobia core in GP .096.
- The prereg promises GP, enriched and combined; `RESULTS.md` reports combined
  highlights only.
- "The two 3-item cores" (line 313): five of the nine reduced gp_en cores have
  three items; three of them lose ≤ .008.

**Proposed fix:** report all three samples; state that loss bounds are for the
combined sample; correct the sentence about 3-item cores. No code change to the
ICC computation.

### F10. Wording and number corrections for `RESULTS.md`

All verified with `check_tables.py` unless marked.

| Line(s) | Text | Correction |
|---|---|---|
| 228 | "inattention tracks gp_t2" | Fails in 4 of 5 cells, two of which do not contain gp_t2 (gp_en, gp1_en2) |
| 542-543 | "all 500 replicates converged in every transition but one, 497/500" | 23 of 192 transitions are below 500; minimum 466 |
| 573-574 | appetite loss gp_en null 95th percentile "+.066" | .062 |
| 429 | "12 of 41 matched rows" | 39 matched rows (12 up, 3 equal, 24 down) |
| 432 | "46 of 70 ... are 3–4 items, structurally excluded" | 36 not identified + 10 non-converged |
| 619 | "12 (the configural failures)" | See F3 |
| 834-838 | gp_val stepwise sections "have not been run" | Outputs exist: 9 scalar, 3 metric, 2 none |
| 491-492 | anxious worry "one tier late" | Two tiers (thresholds → scalar); subagent-reported |
| 512-513 | SCT "passes scaled CFI ≥ .95 (.9496)" | .9496 < .95 |
| 45, 389, 617 | gross-bias maximum given as "~5%", "5.1%", "5.2%", and "two exceed 5%" | 5.15% and 5.12%; make consistent (all change after F1) |
| 406-407 | list of the 8 non-converged EFA groups | Omits anhedonic depression val_gp genpop; subagent-reported |
| 403-404 | "ωH .70–.86 ... 1.2–1.5×" for "most groups" | 22 of 32 rows; their inflation range is 1.17–1.42; subagent-reported |
| 56 vs 368 | "three scorings" vs "four" | Four |
| 85, table | cores flagged `confirmatory` in `cores.pkl` do not match the confirmatory/exploratory table | Reconcile; subagent-reported |

### F11. Smaller code issues (no reported number depends on these)

- `fit.py:79-99`: the third fallback passes `parallelType="no"`, which semTools
  silently maps to "none"; that path does not reset the seed, and the first two
  fallbacks change the worker count. Permutation draws depend on worker count
  (`mclapply` streams), so results are not seed-identical across machines or
  after a fallback. Fix the string, log fallbacks, and save the worker count
  with each result.
- `convdiv.py:97,102`: r and p are rounded to strings before the significance
  test; a p of .0496 would be read as .050.
- `efa.py`: the Schmid–Leiman split with equal general loadings is one
  convention, not a unique identity; `n_inflation` compares with an error-free
  general factor, not with a unidimensional scale of the same reliability
  (ωT is .87–.97, so the difference is small); "non-convergence signals a
  worse-than-2-factor structure" is asserted, not shown.
- `NB_3_ICC.ipynb` cell 18 overwrites the combined indecisiveness row with the
  enriched-only value in a file that `NB_icc_plots.ipynb` cells 2–7 still read.
  The saved forest plot and `RESULTS.md` use the correct file.
- semTools returns p = mean(perm ≥ obs) with no +1 correction, so p can be
  exactly 0. Report such values as "< .001".
- The codesheet text for phq_2 includes "irritable" (PHQ-A wording); as
  fielded, not a code issue; subagent-reported, not confirmed by the reviewer.

### F12. Reproducibility

- `notebooks/NB_2_cfa_as_reg.ipynb`, the main confirmatory notebook, is
  committed with no executed cells.
- `NB_1` fails on Run All: cell 13 uses `data_genpop_orig`, first defined in
  cell 14.
- `data/` is gitignored, so none of the tables `RESULTS.md` cites are in the
  repository.
- `README.md` references `NB_2_cfa.ipynb` and old package versions.
- The questionnaire in `data/` is the 8.22.23 version; the prereg cites 8.25.23.
- Importing `hitop_cfa` starts R, so pure-pandas notebooks need a working R.

**Proposed fix:** execute and commit `NB_2_cfa_as_reg.ipynb`; reorder `NB_1`;
make the small result tables available (force-add or archive on OSF and cite);
update the README; add the 8.25.23 questionnaire.

## 6. Order of work and reruns

1. F1 and F2 in `effect_size.py`, with the self-check. Rerun the four
   consumers (minutes).
2. F3 in `NB_practical_significance.ipynb`, after step 1.
3. F6 in `NB_1`; confirm item columns unchanged; then F4 and F5 in `convdiv.py`;
   rerun the validity analyses (minutes).
4. F7 guards; relabel df = 0 rows; degeneracy scan; decide on the well-being
   rerun.
5. F11 items.
6. `RESULTS.md` edits (F2, F3, F4, F7–F10) once the numbers are regenerated.
7. F12.

No step requires rerunning the baseline permutation ladders, provided the
`finaldata` item columns are unchanged after step 3.

## 7. Things that are *not* proposed

- No change to the ICC computation, the ladder models, or the permutation test.
- No extension of the exhaustive searches (decision D4).
- No change to the preregistered statistics for D1–D5; only the sidedness, the
  interval, and added companion statistics.

## 8. What was checked and held up

- **Permutation test error rate (`perm_sim.R`).** Data were simulated with
  strict invariance holding and latent means and variances differing as in
  gp_en and val_gp (5 items, 100 replicates, 100 permutations). Rejection rates
  at .05 were 4–12% (control with exchangeable groups: 3–9%; SE about 2–3
  points). This shows no gross miscalibration. It is too small to rule out
  modest inflation; the largest value was 12% at the metric step in the
  val_gp-like condition. The scaled parametric test rejected 10% at the strict
  step in the gp_en-like condition.
- **semTools internals.** The permuted statistic is the unscaled DWLS χ² (or
  its difference); p-values are read from the correct slot; the seed is reset
  to 12345 on every multicore call.
- **Preprocessing.** Subscale-to-item mapping matches `ORIG_ITEMS` and the
  validation scoring syntax for all 83 items; no reverse-keyed items; HiTOP is
  coded 1–4 in all samples; sums recompute from raw; no missing data at wave 1
  or in the ICC cohort (subagent-verified).

## 9. Where the reviewer is least sure

1. **F1:** whether the residual-variance effect should be reported jointly with
   the intercept effect or separately, and whether α should be redefined once
   residual variances enter the curves.
2. **F4:** the choice among two-sided definitions changes which exploratory
   hypothesis (exd4 or exd5) loses support.
3. **F5:** the factor of 2 is exact only for a smooth statistic under simple
   random subsampling; the MI estimator is not smooth. An empirical check on a
   statistic where a real bootstrap is valid (D1) gave 2.02.
4. **F6:** per-hypothesis versus listwise exclusion. (The meaning of
   `anxiety_yn` = 3 is now confirmed; see F6.)
5. **F7:** whether any reported multi-item fit is degenerate has not been
   checked.
6. **Subagent-reported items** (marked in the text) were produced by delegated
   table recomputation. The reviewer rechecked the ones that drive findings but
   not every number.
7. **The permutation simulation** covers one 5-item design at small scale. It
   does not establish the test's behaviour for 3-item or 10-item scales, or at
   1000 permutations.

## 10. Second review, after the fixes (2026-11-20)

Reviewer: Claude (Opus 5.5), at the request of Dylan Nielson. This section is new;
sections 1–9 above are unchanged.

**Scope.** The repository as it stood after the 2026-11-13 fixes (uncommitted working
tree), looking for (a) errors introduced or left by the fixes and (b) issues not
covered by F1–F12, A1 (audit addendum) or the "Pending" list in `RESULTS.md`. Pending
items were excluded.

**Method.** Five reviewers, each covering one area: effect sizes, validity, the
ladder, `RESULTS.md` text, and ICC/preprocessing/EFA. A separate agent per area tried
to refute each candidate by independent recomputation. A final agent recomputed every
numeric claim from the saved tables: 25 checks, all matched. The prereg and
`RESULTS.md` lines behind N1 and N2 were also reread directly. One candidate was
refuted: the "one net-bias CI" clause at `RESULTS.md:726-729` is qualified in context.
Two reviewers independently reported N14. **Nothing in the analysis was changed by
this review.**

**Summary.** 20 new findings. None changes a computed result, but N6 changes how a
confirmatory verdict should be reported: D5 (GP–EN) meets the preregistered test and
stays significant at 8 of 10 matched permutation seeds, so "not established" is not
supported. Beyond that, the most consequential are two undisclosed prereg deviations
(N1, N2) and a wrong provenance for the corrected PHQ-8 numbers (N3). N14–N20 are
wording and count corrections.

| ID | Finding | Severity |
|---|---|---|
| N1 | PHQ-8 enters the confirmatory validity tests via its metric-level core; deviation 4 says no fallback occurs | Medium |
| N2 | Configural-failure item removal by combinatorial fit-index ablation is an undisclosed deviation | Medium |
| N3 | Corrected PHQ-8 numbers are attributed to a notebook that still has the pre-fix code | Medium |
| N4 | The one balanced-DIF net-bias CI excluding zero depends on the interval method | Low |
| N5 | The "like-for-like" rank comparison truncates fit indices to the permutation ladder's own transitions | Low |
| N6 | D5 (GP–EN) meets the preregistered rule but is reported as not supported; the stability check behind the downgrade does not match the reported run | Low–medium |
| N7 | Retest interval beyond the planned one week is not listed as a deviation | Low |
| N8 | D4/D5 permutation p depends on which hypotheses are requested (shared RNG) | Low |
| N9 | exd4/exd5 "supported under all four scorings" lacks the interval caveat D4 gets | Low |
| N10 | Stratified-by-sample permutation is called "as preregistered" | Low |
| N11 | F11 fix records the requested, not the actual, worker count; fallbacks not persisted | Low |
| N12 | `NB_talk_figures.ipynb` and its figures are pre-fix | Low |
| N13 | The scalar-core "residual-variance part" is not isolated | Low |
| N14–N20 | Wording and number corrections in `RESULTS.md` | Low |

### N1. PHQ-8 metric core used in the confirmatory validity tests

**Where:** `notebooks/NB_core_effects.ipynb` cells 14 and 16;
`data/core_effects/core_inventory.csv` (row `gp_en_other/phq_sum`); `RESULTS.md:166-170`
(deviation 4), 485; prereg lines 209, 213.

**What is wrong:** the PHQ-8 has no scalar-invariant GP–EN core, only a metric-level
5-item core (phq_1/3/4/6/7). The prereg defines a core as scalar invariant (line 209)
and says hypotheses for scales without one are tested in the enriched sample only
(line 213). The notebook instead builds `phq_sum` from the metric core and pools both
samples. It enters C1 and C2, and D1 via `gad_phq_sum`. Deviation 4 states "Under the
confirmatory GP–EN core set every scale has a core, so no fallback is triggered
there," which is false for the PHQ-8. Line 485 mentions "PHQ-8 from its metric core"
but it is not listed as a deviation. Whether the rule extends to the single-item
hypotheses C4 (phq_5, removed by the core) and C6 (phq_3) is a matter of reading.

**Proposed fix:** correct deviation 4 and add the metric-core substitution as a listed
deviation. Optionally run C1, C2 and D1 in the enriched sample only, as the prereg
specifies, as a sensitivity analysis.

### N2. Configural-failure removal by combinatorial ablation is undisclosed

**Where:** `src/hitop_cfa/stepwise_metric.py:13-22, 271-340`
(`_search_combo_ablation`, `_pick_by_cascade`), `stepwise_scalar.py`
(`_search_combo_ablation_scalar`), `measeq.py:243`, `stepwise_metric.py:172`;
`RESULTS.md:151-158` (deviation 3); prereg line 209.

**What is wrong:** the prereg removes items one at a time by the permuted maximum
modification index. After a configural failure the code instead finds the smallest
k-item drop at which every pair passes configural, then picks among those by the
highest minimum robust CFI, then TLI, then RMSEA. It can drop several items at once.
The code predates the fixes (present at HEAD). Saved histories show this removal
built 7 of the 10 triple cores: anhedonic depression, anxious worry, hyposomnia,
panic, separation insecurity, social anxiety and well-being. It also built the GP–EN
anhedonic depression, social anxiety and well-being cores, and the other-scale
inattention, SCT and PHQ cores. None of deviations 1–10 mentions it.

Deviation 3 also says the thresholds tier uses "permuted MIs as preregistered". The
code ranks by raw `MI.obs` X² (max per item) summed across failing pairs. Within one
pair this orders items the same way as the max-MI permutation p, so only the
cross-pair sum differs (minor). The metric (loading) tier's `mi_worst` rule is not
mentioned.

**Proposed fix:** add a deviation describing the configural ablation and its
tie-break cascade, and which cores it produced; reword deviation 3.

### N3. Wrong provenance for the corrected PHQ-8 numbers

**Where:** `RESULTS.md:706, 719-731`; `notebooks/NB_phq8_gp_en_followup.ipynb` cell 13;
`data/cfa_phq8_followup/phq8_effect_sizes.csv`.

**What is wrong:** `RESULTS.md:706` cites `NB_phq8_gp_en_followup.ipynb`
(`data/cfa_phq8_followup/`) for the PHQ-8 item and net-bias numbers. That notebook is
unmodified since 2026-10-22 and was not rerun. It has its own DIF code with no θ₂ in
the curves, uses the combined-group SD for dMACS, and mixes the scalar-model α₂ with
the metric-model intercepts. Its saved table gives phq_7 .213 / dMACS .200 and phq_2
.119. `RESULTS.md` correctly reports .25 / .26 and .15, which come from
`NB_invariance_effect_sizes` (`data/effect_sizes/gp_pairwise_dif_per_item.csv`,
`pairwise_dif_summary.csv`). Rerunning the cited notebook reproduces the pre-fix
numbers.

**Proposed fix:** point line 706 to `NB_invariance_effect_sizes`; replace the
notebook's DIF cell with a call to `dif_effect_sizes` or delete it; add it to the
standing notes on stale notebooks.

### N4. The single "net-bias CI excludes zero" depends on the interval method

**Where:** `src/hitop_cfa/effect_size.py` (`pct()` percentile intervals);
`RESULTS.md:47-48, 612-614, 725-728`.

**Evidence:** PHQ-8 gp_en, balanced DIF: point +0.304, percentile [0.070, 0.767]
(matches the table), draw median 0.365, 35% of draws below the point. Bias-corrected
[−0.039, 0.582], basic [−0.159, 0.539] and normal [−0.045, 0.654] intervals all
include zero. Across 48 cells, interval asymmetry correlates .76 with α. Percentile
Monte Carlo intervals are a standard choice, so this is not a bug; the GLS-ratio
mechanism the reviewer first proposed was not supported (α's draw median barely
moves). Core cells (for example triple well-being val_en +0.13 [0.005, 0.225]), the
median-anchor cells and the item-level counts were not checked.

**Proposed fix:** describe the count as dependent on the interval method, or report
bias-corrected intervals beside the percentile ones.

### N5. The "like-for-like" rank comparison is not neutral

**Where:** `notebooks/NB_practical_significance.ipynb` cell 10 (`sev_lfl`);
`RESULTS.md:935-956`; top-level finding 8.

**What is wrong:** the like-for-like block restricts every rule's severity to the
transitions the permutation ladder tested. That set is chosen by the permutation
outcome, since the ladder stops at its first failure. On the same 37 cells, Spearman ρ
with gross bias / max dMACS over all four transitions is: −min ΔCFI .68/.79,
RMSEA_D .66/.68, LRT .62/.71, DMI .68/.80. Restricted, the fit indices give .14–.46
and the permutation row .34/.40. The fit-index minimum ΔCFI falls inside the tested
set in only 24 of 37 cells. "An artifact" is literally true, but "the permutation p
tracks effect size as well as any fit index" omits that the ladder's stopping rule is
what discards the size information.

**Proposed fix:** add the all-transition ρ on the 37 cells; reword finding 8 and lines
950-954.

### N6. D5 verdict disagrees with the table and the stated rule

**Where:** `RESULTS.md:533, 552-554, 86-90`; `data/core_effects/convdiv_gp_en.csv`
(D5: ΔMI .0162, p .036, `supported=True`); prereg lines 258-260.

**What is wrong:** under the stated rule (`RESULTS.md:496-497`; α = .05, prereg) D5 is
supported in GP–EN. The verdict column says "not supported, except marginally" and
line 554 "treat it as not established", based on a seed-stability check (.046–.076)
that is neither preregistered nor listed as a deviation.

**The stability check itself does not match the reported run.**
`check_d4d5_stability.py` requests only d4/d5/exd4/exd5, which changes the RNG draws
(N8). Its seed-12345 row therefore gives D5 p .052, not the reported .036, and the
reported value lies outside the range it is compared with.
`n6_d5_seed_stability_full.py` redoes the check with every hypothesis requested, as
`NB_core_effects.ipynb` does. Seed 12345 reproduces the saved table exactly (D4 .004,
D5 .036, exd4 .032, exd5 .002). Over ten seeds (12345, 1–9):

| Hypothesis | p range | Median | Seeds with p < .05 |
|---|---|---|---|
| D4 | .002–.012 | .004 | 10/10 |
| D5 | .028–.054 | .038 | 8/10 |
| exd4 | .018–.034 | .025 | 10/10 |
| exd5 | .002 | .002 | 10/10 |

D5 is therefore borderline but significant at most seeds; "not established" overstates
the instability. Its half-sample interval includes zero at every seed (lower bounds
−.027 to −.036), as does D4's (−.003 to −.008).

**Proposed fix:** report D5 as "supported under the preregistered test (p = .036;
.028–.054 across ten permutation seeds, below .05 in 8), half-sample interval includes
zero". Replace the .046–.076 range at `RESULTS.md:552` with the matched-rerun ranges,
and point it to `n6_d5_seed_stability_full.py`. Either drop the stability requirement or
list it as a deviation, and apply it to D4 too. Retire or correct
`check_d4d5_stability.py`, which cannot reproduce the reported run.

### N7. Retest interval longer than planned, not listed as a deviation

**Where:** prereg lines 122-124 ("attempt to retest ... within one week"); `NB_1`
(no `days_between` filter); `NB_3_ICC.ipynb` cell 4; `RESULTS.md:138-203, 212,
443-445`.

**Evidence** (`data/finaldata/dat_{gp,en}_gridall_full.csv`): GP n = 398, gap 6–28
days, median 8; 255 over 7 days, 40 over 14. EN n = 255, gap 6–20 days, median 7; 110
over 7 days, 12 over 14. The gaps are described in `RESULTS.md` but not listed among
the deviations, and no ICC is reported for respondents retested within 7 or 14 days.
The prereg wording is "attempt", and the exclusion rules set no timing criterion.

**Proposed fix:** add deviation 11; optionally report ICCs restricted to ≤ 7 and ≤ 14
days.

### N8. D4/D5 p-values depend on which hypotheses are requested

**Where:** `src/hitop_cfa/convdiv.py:489-511` (`run_divergent`);
`review_checks/check_d4d5_stability.py`; `RESULTS.md:546-553`.

**What is wrong:** one RNG is consumed row set by row set ('all', 'moodanx_attn',
'moodanx'), skipping row sets with no requested hypothesis. A subset call therefore
does not reproduce the full run's permutations or half-samples with the same seed.
`check_d4d5_stability.py` passes `hyps=['d4','d5','exd4','exd5']`, so its seed-12345
row gives D4 p .010 and D5 p .052, against the reported .004 and .036 (observed
statistics identical). The reported run is at the favourable end of those examined.
`n8_rng_subset.py` confirms this directly: with seed 12345 the full call reproduces the
saved table exactly (D4 p .004, D5 p .036) and the restricted call gives D4 p .010, D5
p .052. The D4 half-sample interval includes zero in both (lower bounds −.0057 and
−.0052). An earlier rerun with only 20 half-samples gave positive lower bounds in two
of four seeds, but that is too few half-samples to judge the interval.

**Proposed fix:** seed each row set independently (for example from
`SeedSequence.spawn`), or document the dependence; report the stability ranges as
ranges that include the reported run.

### N9. exd4/exd5 lack the interval caveat

**Where:** `RESULTS.md:554-556`.

5 of the 8 half-sample 95% intervals for exd4/exd5 include zero (full exd4 and exd5,
gp_en exd4 and exd5, en_val exd4), although all p ≤ .032. D4 gets this caveat at lines
548-549. No top-level finding cites exd. **Fix:** add the same qualification.

### N10. Stratified permutation called "as preregistered"

**Where:** `convdiv.py:474-476` (docstring), `:500-507`; `RESULTS.md:494-495`; prereg
lines 241, 245.

The prereg says scores or indicators are permuted between individuals, without
stratification. Stratifying within `sample_type` (present at HEAD) keeps the
between-sample association in the null; for D1 it accounts for the null mean of +.025
to +.031. **Fix:** remove "as preregistered" from the docstring and list the
stratification as an implementation choice among the deviations. No number changes.

### N11. F11 fix: worker count and fallbacks not persisted

**Where:** `src/hitop_cfa/fit.py:93-119, 393`; `stepwise_metric.py`/`stepwise_scalar.py`
history builders; `exhaustive.py:60-72`; `RESULTS.md:1165`.

`run_specific_cfa` saves the *requested* `cpus_to_use`, which is wrong after a
half-worker or serial (unseeded) fallback. `PERMUTE_FALLBACKS` is never read or
written to any table; stepwise histories and exhaustive records store no worker count.
"Permutation fallbacks are logged" holds only for stdout. No saved table is affected.
**Fix:** return the worker count actually used and a fallback flag from
`permute_measeq_with_retry` and store both in every output row.

### N12. Talk figures are pre-fix

**Where:** `notebooks/NB_talk_figures.ipynb` cells 9-11, 24-26;
`figures/talk/fig5_bias_decomposition.png`, `fig12_sitphobia_bias_decomposition.png`.

A fifth consumer of `dif_effect_sizes`, not rerun (unchanged since 2026-08-21). Its own
curve code (cell 10) has no θ₂, so a rerun alone would not fix it. Stored output shows
hitop225 dMACS .488, against .356 now. Not cited in `RESULTS.md` or the README.
**Fix:** add θ₂ to the curve code and rerun, or mark the figures superseded.

### N13. Scalar-core residual-variance part not isolated

**Where:** `notebooks/NB_core_effects.ipynb` cell 7 (`gross_resid_part_pct = gross −
gross_intercept_only`); `RESULTS.md:680-687`.

Both terms come from the metric model with free intercepts. A difference of sums of
absolute values (negative in 17 of 28 scalar-core rows: median 1.41 vs 1.55, max
2.69 vs 2.85) is not the θ₂-only bias. The conclusion that total bias in scalar cores
is small (≤ 2.7%) stands and is conservative, but the bias from θ₂ alone under scalar
constraints was never computed. **Fix:** compute it (scalar model, intercept shift 0,
θ₂ free), or state that only total metric-model bias is reported.

### N14–N20. Wording and number corrections in `RESULTS.md`

All recomputed from saved tables.

| ID | Line(s) | Text | Correction |
|---|---|---|---|
| N14 | 343-344 | "Metric-level cores were never tested at strict" | Tested at strict where they reached scalar: triple anxious worry GP_EN (p .297), triple appetite gain V_GP (p .441) |
| N15 | 381 | "16 of the 21 distinct successes carry at least one p below .10" | 15 when the untestable 3-item configural p is excluded (panic {hitop104, 211, 215}: .040 → next .267) |
| N16 | 354-355 | well-being pick "is now recorded as arbitrary in the search history" | Saved `well_being_history.pkl` iteration 6 still says `rmsea_tiebreaker`; no saved history has `arbitrary_first_of_ties`. Same unlabelled tie in gp_val panic (iteration 1) and gp1_en2 hyperactivity (iteration 0). Reword to "future runs record", or relabel the saved rows |
| N17 | 438; finding 7 (~92) | "The combined values are the highest"; "Pooling inflates these" | Fails for hyposomnia (GP .807 > combined .766), well-being (GP .874 > .865), appetite gain (EN .846 > .827) |
| N18 | 633-637 | extra dimension "almost always lives on the enriched side; hyposomnia the lone exception" | Holds in all 13 cells with an enriched group. In val_gp the validation side has the larger eig2 in 4 of 5 cells; hyposomnia is the exception there |
| N19 | 512-513; 187 | null SD ".013–.019", half-sample SD ".024–.029"; deviation 8 "about .02" | .011–.019 and .023–.029; "about .02" is high for the seed-averaged nulls |
| N20 | 505 | three-valued sensitivity restores "5 enriched respondents" | 5 for C7, 4 for D2/D3; statistics shift slightly (gp_en D2 .160 → .153), verdicts unchanged |

### Checked in this review and held up

- **Effect sizes:** θ₂ index lookup and clipping in the point estimate and every
  draw; equality-constrained copies; pooled within-group SD; median and single-item
  anchor formulas; the mean self-check runs and raises an error.
- **Validity:** seed-averaged MI applied to the observed statistic, the null and the
  half-samples alike; the equal-tail p; per-hypothesis row sets; the rounding fix.
- **Ladder:** the df = 0 rule (3-item one-factor only) in all four entry points;
  `relabel_configural_status.py` on every saved table (all 3-item rows not testable,
  `n_items` correct, no "rescued" rows).
- **ICC:** pingouin ICC2 (two-way random, absolute agreement, single) as
  preregistered; no ID overlap; every full-scale ICC reproduces; the F11 cell-18
  overwrite is removed.
- **`RESULTS.md`:** most effect-size, core-versus-full and decision-rule numbers
  reproduce from the regenerated tables.

**How to reproduce.** Scripts are in `review_checks/second_review/` (see
`review_checks/README.md`); run from the repository root with the pixi environment as in
section 3. `check_tables_n.py` covers N1–N3, N6, N7, N9 and N13–N20 from saved tables;
`n4_interval_methods.py`, `n5_lfl_all_transitions.py`, `n6_d5_seed_stability_full.py`
and `n8_rng_subset.py` cover N4, N5, N6 and N8. N10–N12 rest on code reading (locations given above).
