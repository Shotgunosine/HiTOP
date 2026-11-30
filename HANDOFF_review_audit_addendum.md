# Audit of the review findings and proposed fixes (addendum)

Date: 2026-11-13. Auditor: Claude (Fable 5.2), a separate session from the
reviewer, at the request of Dylan Nielson.

This is the audit that `HANDOFF_review_findings_and_fixes.md` (below, "the
handoff") asks for. Finding IDs (F1–F12), decision IDs (D1–D4) and section
numbers refer to that document, which is unchanged.

**Update, 2026-11-24:** section 10 (at the end) audits the second review
(handoff section 10, findings N1–N20) and records the fixes made for it.
Sections 1–9 are unchanged and describe the repository before any fix.

**Status at the time of writing: nothing in the analysis has been changed.** Files added by the audit:
this document and `review_checks/audit/` (scripts and small outputs). A
`CLAUDE.md` with two session rules was also added at the author's request; it
does not touch the analysis.

## 1. Result

- **All 12 findings are real.** None was refuted. Every number in the handoff
  that was rechecked reproduced, apart from the small corrections in section 5.
- **Eight fixes are adequate as written** (F1, F2, F7–F12), some with
  corrections to what the handoff says will follow from them.
- **Four fixes need changes before they are implemented** (F3, F4, F5, F6).
- **One issue is new** (A1, section 4): the mutual-information statistics behind
  D2–D5 depend materially on an arbitrary random seed. It changes how F4 and F5
  should be fixed.

## 2. How the audit was done, and how to reproduce it

Findings F1–F7 were re-derived with new scripts rather than by rerunning the
reviewer's (the one exception is `check_atten.py`, rerun unchanged with its
output redirected). The proposed F1/F2 fix was implemented in a scratch copy to
see what the corrected numbers are, which the handoff had not done.

Two subagents recomputed the table and code-fact claims (F8, F9, F10, the F7
item lists and history rows, F11). Their scripts were not kept; those results
are marked "subagent-verified" below. Items they did not reach were checked
directly.

From the repository root:

```
export PATH="$PWD/.pixi/envs/default/bin:$PATH" R_HOME="$PWD/.pixi/envs/default/lib/R" MPLCONFIGDIR="$TMPDIR/mpl"
python review_checks/audit/<script>.py
```

| Script | Supports | Runtime |
|---|---|---|
| `f1_one_cell.py <scale> <pair>` | F1: group-2 parameter table and closed-form implied item means for one cell | seconds |
| `f1f2_fix.py review_checks/audit` → `f1f2_cells.csv`, `f1f2_items.csv` | F1, F2, F3: re-implementation of `dif_effect_sizes` as coded, with the fix, and under other anchors, on the same parameter draws (48 cells + 11 wave violations) | ~3 min |
| `f4f5_seed_noise.py` → `f4f5_seed_noise.csv` | A1, F4, F5: base rates, AUCs, 200 re-seeded statistics, subsampling at four fractions, a bootstrap | ~1 min |
| `f6_impact.py` | F6: validity tests rerun with exclusions under two readings of the prereg | ~2 min |
| `f7_scan.py review_checks/audit` → `f7_scan.csv`, `f7_core_inventory.csv` | F7: 240 baseline fits and 173 core fits | ~4 min |
| `summaries.py` | Every number quoted here, from the outputs above and the saved tables (no R needed) | seconds |

## 3. Verdicts

| ID | Real? | Proposed fix | Main correction or change |
|---|---|---|---|
| F1 | Yes | Adequate | The one net-bias interval excluding zero moves to the PHQ-8 rather than vanishing |
| F2 | Yes | Adequate | "109 of 328 stands" is not right: the count depends on the anchor |
| F3 | Yes | Partly | Do not rerun the binary rule comparison; three cells cannot carry it |
| F4 | Yes | Partly | Fix the seed dependence (A1); judge direction by tail |
| F5 | Yes | Partly | The ×2 factor is right for D1 only; use half-samples |
| F6 | Yes | Needs a decision | Literal prereg reading or three-valued OR; use exclusion flags |
| F7 | Yes | Adequate | "Reported verdicts unaffected" has two exceptions; the degeneracy scan is done |
| F8 | Yes | Adequate | The PHQ "independent reproduction" is a seed-identical rerun |
| F9 | Yes | Adequate | None |
| F10 | Yes, all 14 rows | Adequate | None |
| F11 | Yes | Adequate | Two small wording corrections |
| F12 | Yes | Adequate | Two crosswalk tables are tracked in git |

## 4. New issue A1: the MI statistics depend on an arbitrary seed

**Where:** `src/hitop_cfa/convdiv.py:256` (`random_state=2342393490`, passed to
every `mutual_info_classif` call in `calc_dhs`).

**What is wrong:** scikit-learn's estimator adds noise of relative size 1e-10 to
the feature to break ties. The features here are integer sum scores with many
ties (distinct values among 802 respondents: HiTOP sum 171, BAARS 50,
depression sum 95, anxiety sum 94). Which tied neighbours are counted is decided
by that noise, so each mutual-information (MI) estimate depends on the seed, and
on row order, with nothing in the data deciding between them. The prereg fixes
the function and k = 3 (line 245) but not the seed.

**Evidence (`f4f5_seed_noise.py`, full-scale scoring, same data, 200 seeds):**

| Statistic | Reported | Mean over seeds | SD over seeds | Permutation-null SD |
|---|---|---|---|---|
| D1 (Spearman, no MI) | .105 | .105 | 0 | .018 |
| D2 | .196 | .192 | .010 | .021 |
| D3 | −.071 | −.085 | .014 | .019 |
| D4 | .027 | .030 | .012 | .019 |
| D5 | −.002 | .009 | .011 | .019 |
| exd4 | .049 | .028 | .014 | .018 |
| exd5 | .066 | .046 | .016 | .019 |

Shuffling whole rows with the seed held fixed gives the same spread
(.009–.016). The noise is therefore 50–85% as large as the permutation null's
spread.

Share of seeds in which each hypothesis would be called supported, comparing
each re-seeded statistic with the saved permutation null:

| | D1 | D2 | D3 | D4 | D5 | exd4 | exd5 |
|---|---|---|---|---|---|---|---|
| One-sided p < .05 (as coded) | 100% | 100% | 0% | 22% | 12% | 23% | 94% |
| Two-sided, predicted direction | 100% | 100% | 0% | 10% | 2% | 14% | 86% |
| Two-sided, unpredicted direction | 0% | 0% | 88% | 0% | 0% | 0% | 0% |

**Consequences:**

- The preregistered verdicts for D1, D2 and D3 do not depend on the seed. D4
  and D5 are "not supported" under most seeds, not all.
- The reported full-scale exd4 (.049, p = .013) is 1.4 SD above its seed
  average; under most seeds it is not supported. The statement that exd4 is "the
  sole hypothesis whose outcome differs" across scorings, and "15 of 16 agree"
  (`RESULTS.md` lines 56, 363–369), are within this noise.
- Any change to the rows (F6) moves the statistics by a comparable amount.
- The subsample spread used for intervals contains this noise, which is why the
  F5 scale factor is wrong for the MI statistics (section 5, F5).

**Proposed fix:** compute each MI as the mean over R seeds (R ≥ 20 cuts the
noise SD by √R or more) for the observed, permuted and subsampled data alike.
One `calc_dhs` call takes about 16 ms, so 1000 permutations × 20 seeds is about
5 minutes per scoring. Disclose it as an implementation detail the prereg left
open. The lesser alternative is to keep a single seed and report this
sensitivity table next to the results.

## 5. Findings in detail

### F1. DIF effect sizes omit the group-2 residual variances — confirmed

**Evidence:**

- In the fitted metric model the group-2 residual variances are free
  parameters, as are the intercepts. For situational phobia, validation–GP they
  are 0.63, 2.15, 2.68, 1.57 and 1.89 (`f1_one_cell.py`). Equality-constrained
  loadings and thresholds have separate free indices in the two groups plus
  `==` rows, as the handoff's fix item 3 says.
- A closed-form check that needs no numerical integration, P(Y > k) =
  Φ((ν − τ)/√(θ₂ + λ²ψ₂)), gives an implied group-2 mean sum of 1.990 against
  1.988 observed. Setting θ₂ to 1, as the repository does, gives 1.707.
- Over all 59 fitted cells θ₂ ranges from 0.38 to 3.66. The repository's
  curves miss the observed group-2 mean by up to 0.33 points (median 0.04);
  with θ₂ the largest miss is 0.021, and 0.016 in the reference group.
- The re-implementation in "as coded" mode reproduces
  `data/practical_significance/dif_all_cells.csv` exactly (net, interval
  bounds, gross, largest dMACS), so the comparisons below isolate the fix.

**What the fix does to the results (48 cells; `summaries.py`):**

| | As coded | With θ₂ and pooled-within SD |
|---|---|---|
| Gross bias, % of range: median / max | 2.63 / 5.15 | 2.70 / 5.12 |
| Cells with gross ≥ 5% | 2 | 1 |
| Net bias, % of range: median / max of absolute value | 0.37 / 1.90 | 0.29 / 1.41 |
| Largest item dMACS | .49 | .44 |
| Net-bias intervals excluding zero | 1: situational phobia val_gp, −0.29 points [−0.46, −0.05] | 1: PHQ-8 gp_en, +0.30 points [0.06, 0.75] |
| Item signed-bias intervals excluding zero (49 violations) | 109 of 328 | 106 of 328 |

**Is the fix adequate?** Yes for the code. The 0.05-point self-check tolerance
is suitable (2.4 times the worst case at 401 grid points). Four things the
handoff does not say:

1. **The exception does not disappear, it moves.** Situational phobia val_gp
   drops to −0.01% as predicted, but PHQ-8 gp_en becomes the cell whose
   net-bias interval excludes zero. That contradicts the PHQ-8 follow-up text,
   "effects cancel to a negligible net sum bias" (`RESULTS.md` lines 458–460),
   as well as the example in top-level finding 4.
2. **dMACS falls overall.** The pooled-within SD alone would raise the largest
   dMACS from .49 to .51, as the handoff says, but the θ₂ correction lowers the
   worst item, and the net result is .44.
3. **Scalar invariance does not make observed sums comparable.** In the
   Wu–Estabrook ladder the residual variances stay free until the strict level,
   and they change the expected item score at a given latent level. So for
   ordinal items only strict invariance equates observed sums; scalar invariance
   equates latent means. The reporting rule at `RESULTS.md` lines 254–256 is
   fine, but lines 768–772 (and prereg line 43) imply scalar is enough for
   observed-mean comparisons. After the fix the core-effects section will show
   this residual-variance bias in the scalar cores; that was not computed here.
4. **The random-draw fallback always runs.** The parameter covariance matrix is
   singular under equality constraints, so the Cholesky path fails and the
   eigenvalue path was used in all 59 cells. Harmless, but the first branch is
   dead code.

**Handoff section 9, point 1:** keep α defined from the intercepts. That is, to
first order, the latent mean of the Wu–Estabrook scalar model, in which θ₂ is
still free. Report the combined effect as the headline and, if wanted, the
intercept-only part (θ₂ set to 1) beside it; the two parts correspond to the
scalar and strict levels.

### F2. Net sum-score bias is not identified — confirmed

**Evidence:** α is not a parameter of the metric model (the group-2 latent mean
is fixed at 0), the GLS choice imposes λ′W⁻¹d = 0, and net bias falls
monotonically as α rises, so any value can be produced. Numerically, with θ₂
included:

- **Single-item anchors.** The range of net bias across anchors contains zero
  in all 48 cells. It runs from −1.2% to +1.3% of range at the narrowest
  (cognitive problems gp_en) to −9.3% to +12.0% (well-being val_gp).
- **Median anchor** (α = median of ν/λ). Four of 48 net-bias intervals exclude
  zero instead of one: cognitive problems val_gp −0.19 points, separation
  insecurity val_gp +0.35 and val_en +0.30, indecisiveness val_en −0.23. None
  of the four is the cell flagged under the balanced-DIF assumption.

**Is the fix adequate?** Yes: reporting under stated assumptions (D1) is the
right response, and all three estimators run on the same draws. Corrections:

1. **"109 of 328 item DIF estimates exclude zero" does not stand as written.**
   The count is 109 under balanced DIF and 85 under the median anchor, and the
   flagged items differ. What is identified is that the items' shifts differ
   from one another; which items carry the DIF, and how many, is not.
2. **Say what the anchor range shows.** Because it spans zero everywhere, the
   honest summary is that the sign of net bias is not identified in any cell.
3. **Median anchor caveats.** For a 3-item scale it is simply the middle item,
   and the anchor item's own interval is degenerate at zero.
4. **Wording.** The balanced-DIF gross bias is near its minimum over α, not
   strictly a lower bound.

### F3. The practical-significance comparison is partly circular — confirmed

**Evidence:** every count reproduces from
`data/practical_significance/cells_effects_and_rules.csv`: 15 consequential
cells = 12 through attenuation only + 3 through the DIF criteria; attenuation
exists for 17 cells; 11 configural failures, 7 of them among the 12; the five
others are val_en anhedonic depression (fails at metric), panic and separation
insecurity (scalar), gp_en separation insecurity (passes strict) and well-being
(thresholds). Rerunning `check_atten.py` reproduces the handoff's table (27
assessable cells, 20 at or below .90, 4 of the 8 strict-passing cells among
them) and the tie counts for the permutation severity.

**Is the fix adequate?** Partly. Removing attenuation from the composite,
reporting it per group for every assessable scale, and treating unassessable
cells as missing are all right. "Rerun the rule comparison on the DIF measures"
will not give a usable analysis:

- On the DIF criteria alone 3 of 48 cells qualify before the F1 fix and 3
  after, but two of the three are different cells (after: well-being val_gp,
  hyposomnia val_en, PHQ-8 gp_en).
- Under the median anchor 6 cells qualify, and 29 cells rather than 20 have a
  largest dMACS of .20 or more.

Precision, recall and κ computed against three to six positives whose identity
depends on the anchor are not informative. Recommended instead: drop the binary
comparison; show the distribution of effect sizes for flagged and unflagged
cells under each rule; keep the rank-correlation table only with like-for-like
severities, under each anchoring assumption.

### F4. Divergent tests are one-sided — confirmed

**Evidence:**

- The prereg says two-sided (line 5 and lines 271–276). The code computes the
  upper tail only (`convdiv.py:421-424`). All 28 reported p-values reproduce
  from the saved tables, as do the equal-tail values in the handoff.
- Base rates: mood/anxiety-bothered .493 (entropy .693 nats), attention-bothered
  .152 (.426). For D3: MI .117 against .188, MI divided by entropy .274 against
  .271, AUC .846 against .841. The base-rate explanation holds.
- Permutation nulls are not centred on zero: D1 +.025, D2 +.039, D3 −.032.

Equal-tail two-sided p by scoring (full / gp_en / triple / en_val):

| | D1, D2 | D3 | D4 | D5 | exd4 | exd5 |
|---|---|---|---|---|---|---|
| p | .002 in all | .034 / .002 / .034 / .034 | .33 / .22 / .99 / .98 | .72 / .36 / .32 / .64 | .026 / .30 / .080 / .72 | .002 / .026 / .014 / .002 |

No preregistered verdict changes: D1 and D2 supported, D3–D5 not, in all four
scorings.

**Is the fix adequate?** Partly. The equal-tail definition is the right one
(handoff section 9, point 2): all three candidates control error under the
permutation null, but only equal-tail treats a null that is not centred at zero
sensibly. The difference between definitions (exd4 or exd5 losing support) is
smaller than the seed noise in A1. Changes needed:

1. **Fix the seed dependence first** (A1). Otherwise the two-sided p-values for
   D3–D5 and the exploratory hypotheses remain single draws.
2. **Judge direction by tail, not by sign.** Use "supported" when 2 × upper-tail
   p < .05 and "significant in the unpredicted direction" when 2 × lower-tail
   p < .05. With a null centred at +.04, a small positive statistic can be
   significantly below the null. No row differs between the two rules today
   (0 of 28).
3. **Word D3 carefully.** The preregistered permutation shuffles the indicators
   against the predictor, so it tests "unrelated to both indicators", which is
   known to be false here. Suggested: "not supported; the MI difference is
   negative, as unequal label entropy alone would produce (normalised MI .274
   against .271)".
4. **Compute the AUC companion within sample.** Pooled AUC mixes in the
   difference between samples.

| AUC | Pooled | Within GP | Within enriched |
|---|---|---|---|
| D2: HiTOP → mood/anxiety vs attention | .857 vs .774 | .823 vs .834 | .741 vs .589 |
| D3: BAARS → attention vs mood/anxiety | .846 vs .841 | .928 vs .808 | .685 vs .711 |
| D4: HiTOP mood → mood vs anxiety | .848 vs .819 | .835 vs .805 | .727 vs .676 |
| D5: HiTOP anxiety → anxiety vs mood | .852 vs .847 | .834 vs .833 | .741 vs .713 |

So D2 is not "robust" in the general-population sample, and D3 is in the
predicted direction there.

### F5. The "bootstrap" intervals are subsampling intervals — confirmed

**Evidence:** `convdiv.py:426-432` draws 80% without replacement within sample
type. For D1 the subsample SD is .0065 against a bootstrap SD of .0128, the
factor of 2 the handoff reports.

**Is the fix adequate?** Partly. Keeping subsampling, renaming it, and centring
on the subsample mean are right (that is the delete-d jackknife form). The ×2
factor is exact only for D1. For the MI statistics part of the subsample spread
is the seed noise of A1, which does not shrink with the subsampling fraction.
The implied full-sample SD (subsample SD × √(f/(1−f))) should be the same at
every fraction f:

| f | D1 | D2 | D3 | D4 | D5 | exd4 | exd5 |
|---|---|---|---|---|---|---|---|
| .50 | .0125 | .0297 | .0310 | .0262 | .0252 | .0280 | .0279 |
| .65 | .0124 | .0325 | .0328 | .0293 | .0283 | .0329 | .0304 |
| .80 | .0131 | .0353 | .0406 | .0339 | .0333 | .0388 | .0406 |
| .90 | .0133 | .0398 | .0536 | .0428 | .0392 | .0511 | .0508 |

Fitting variance = sampling × (1−f)/f + noise separates the two parts:

| | D1 | D2 | D3 | D4 | D5 | exd4 | exd5 |
|---|---|---|---|---|---|---|---|
| Sampling SD | .0123 | .0281 | .0269 | .0233 | .0226 | .0236 | .0229 |
| Seed-noise SD (fitted; direct in A1) | .002 | .0105 | .0150 | .0123 | .0116 | .0156 | .0157 |
| Correct total SD for a single-seed estimate | .0124 | .0300 | .0308 | .0264 | .0255 | .0283 | .0277 |
| As coded (80% subsample SD), share of correct | 52% | 59% | 66% | 64% | 65% | 68% | 73% |
| Proposed ×2, share of correct | 105% | 118% | 132% | 128% | 131% | 137% | 146% |
| Half-sample SD (f = .5, no factor), share of correct | 100% | 99% | 101% | 99% | 99% | 99% | 100% |

So the intervals as coded are about half the correct width for D1 and about
two-thirds for the MI statistics, and ×2 would overstate the latter by 18–46%.

**Proposed change:** subsample 50% instead of 80%, and report the full-sample
estimate plus the 2.5 and 97.5 percentiles of the half-sample deviations from
the half-sample mean, with no scale factor. This is correct for D1 and for the
MI statistics with or without seed averaging. Keep the four-fraction check as a
diagnostic: the implied SD must be flat in f.

**Why it matters for the write-up:** with ×2 as proposed, D3's interval would
include zero in three of four scorings (−.154 to +.012) while its two-sided p is
.034, and 9 of 28 intervals would exclude zero against 18 as coded. With
half-samples the full-scale intervals are D1 .078 to .130, D2 .141 to .257,
D3 −.127 to −.012, D4 −.028 to .078, D5 −.049 to .049, exd4 −.006 to .105 and
exd5 .008 to .118, which agree with the two-sided p-values except for exd4 at
the margin.

Where both appear, say that the permutation p and the interval answer different
questions: the null's spread (.019) is narrower than the sampling spread of an
MI difference between two real associations (.023–.028).

### F6. "Prefer not to answer" is coded as not-bothered — confirmed

**Evidence:**

- `NB_1` cell 5 sets each indicator to `False` and to `True` only where the
  bothered item is 1; `moodanxiety_bothered` is their OR.
- Counts reproduce (GP 5 / 8 / 2, enriched 7 / 7 / 4 for mood / anxiety /
  attention), including the overlaps the handoff had not verified: 11 GP and 12
  enriched respondents refused at least one question.
- The questionnaire lists `FNM_Q29` as 1 Yes / 2 No / 3 Prefer not to answer,
  and `FNM_Q24` and `FNM_34` with 933. The raw files have `FNM_Q29` = 3 for 8
  of 500 GP and 3 of 310 enriched.

**Is the fix adequate?** In substance yes; per-hypothesis exclusion is what the
prereg says (handoff section 9, point 4), and D1 keeps everyone. Two changes:

1. **A decision is needed on `moodanxiety_bothered`.** The handoff proposes a
   three-valued OR: True if either part is True, even when the other was
   refused. The prereg (line 284) excludes anyone who refused "any of the
   questions required for the binary indicators". The two differ for five
   enriched respondents.

| Excluded from | GP | Enriched, three-valued OR | Enriched, literal reading |
|---|---|---|---|
| C7 | 10 | 5 | 10 |
| D2, D3 | 11 | 8 | 12 |
| D4, D5 | 10 | 10 | 10 |

   The literal reading is the easier one to defend against the prereg text; the
   other can be reported as a sensitivity analysis.
2. **Use exclusion flags, not missing-valued indicators.** The prereg defines
   each indicator as True or "False otherwise" (lines 147–171) and states the
   exclusion separately. Adding `mood_pna`, `anxiety_pna` and `attention_pna`
   columns and filtering on them keeps the indicators boolean, so
   `astype(int)` (`convdiv.py:204-205`), `mutual_info_classif` and the
   `value_counts()[True]` tables in `NB_1` keep working. It also leaves every
   existing column of `finaldata` untouched, which the handoff's audit point
   requires.

**Effect on the results (`f6_impact.py`, full-scale scoring, single seed):**

| | As reported (n = 802) | Three-valued OR | Literal reading |
|---|---|---|---|
| C7, z | 14.54 | 14.55 (n = 787) | 14.51 (n = 782) |
| D2: statistic, one-sided p | .196, .001 | .184, .001 (n = 783) | .200, .001 (n = 779) |
| D3 | −.071, .984 | −.108, 1.000 | −.102, .999 |
| D4 | .027, .163 | .040, .051 (n = 782) | same |
| D5 | −.002, .360 | −.007, .422 | same |
| exd4 | .049, .013 | .033, .091 | same |
| exd5 | .066, .001 | .051, .003 | same |

No preregistered verdict changes under either reading. D4's one-sided p moves
to .051 (two-sided .10) and exd4 loses support; both moves are within the seed
noise of A1.

**"Related" paragraph — confirmed.** `do_checks` uses `FNM_Q8_5` and
`FNM_Q22_3`. `FNM_Q1_attn` is 4 and `FNM_Q8_5` is 3 for all 810 raw rows;
`FNM_Q22_3` is failed by 3 GP and 5 enriched respondents, giving 497 and 305.
`RESULTS.md` does not mention the two preregistered exclusion-sensitivity
analyses. The untracked `NB_4_convdiv_sensitivity.ipynb` is a different
analysis (it filters on agreement between indicators and scores).

### F7. The configural test is vacuous for 3-item sets — confirmed

**Evidence:**

- All 30 three-item configural fits behind reported results (full scales and
  cores) have df = 0, χ² below 1e-11, and robust CFI = TLI = 1 and RMSEA = 0,
  so a noise p below .05 is always rescued (`f7_scan.py`). Model df at the
  later levels are 3, 5, 7 and 10, as stated.
- Subagent-verified: 367 stored three-item configural p-values, median .498,
  7.1% below .05 (23% for 4-item and 33% for 5-item sets); 29 rescues in the
  saved results, all 3-item sets, and none among 1,770 larger-set p-values
  below .05; the tie-break is `min(...)` over candidates in
  `itertools.combinations` order (`stepwise_metric.py:287`); the well-being
  (iteration 6) and gp_val panic cases are as described.

**Is the fix adequate?** Yes. Corrections and additions:

1. **"Reported verdicts are therefore unaffected" has two exceptions.** The
   EN–VAL anxious-worry core {20, 203, 265} has a configural p of .017
   (`data/cfa_en_val/final_cores_strict_report.csv`) and continues only through
   the rescue. The exhaustive panic success {104, 211, 215} has a gp_en
   configural p of .040 and is counted among the "four 3-item subsets"
   (`RESULTS.md` line 271). They are unaffected only because the fix treats
   df = 0 as passing; relabel both.
2. **The consequence list omits the EN–VAL cores.** Four of the nine reduced
   EN–VAL cores have three items (anhedonic depression, anxious worry,
   hyposomnia, insomnia).
3. **A third arbitrary pick exists.** In
   `data/cfa_other_gp1_en2/baars_hyperactivity_sum_history.pkl`, iteration 0,
   ten 3-item candidates were compared, eight tied, the first was taken and
   then failed metric, and the scale was recorded as having no core. The other
   passing candidates were never tested further. No reported number depends on
   it.
4. **The open question is closed (handoff section 9, point 5).** None of the
   240 baseline fits (48 cells × 5 levels) or the 173 fits of the triple,
   GP–EN, other-scale and EN–VAL cores is degenerate: all converged, the
   largest absolute loading is 3.95, residual variances run from 0.38 to 7.84,
   factor variances from 0.44 to 2.51, the largest SE is 2.09, and lavaan's
   `post.check` passes throughout. No rerun is needed on these grounds.
5. **A workable degeneracy guard.** The two known degenerate fits had a loading
   near 1e9 and passed `post.check`, so the guard must bound the estimates. A
   bound of 10 on absolute loadings (or on SEs) separates them cleanly from
   every legitimate fit in the scan.

### F8. Exhaustive-search claims overstate coverage — confirmed (subagent-verified)

All listed gaps are right (PHQ-8 sizes 4 and 3, 126 subsets; separation
insecurity 6–3, 210; social anxiety 3, 120; inattention and SCT 5–3, 336 each),
no size is partly tested, the 117 seeded entries have no stored p-values and no
seeding code or log is in the repository, and the two 3-item "searches" are
empty. The wording fix is adequate. Add:

- **The PHQ result was not independently reproduced.** The two searches share
  84 entries that are identical in every p-value, status and reason: the second
  is a seed-identical rerun (`RESULTS.md` lines 286–288 and 464–466). The
  follow-up search covers sizes 6 and 5 only.
- **Social anxiety size 9 is not in the pickle.** It is covered by the stepwise
  configural ablation (all ten 9-item subsets failed), which the text should
  cite.
- **Most successes are marginal.** 16 of the 21 distinct successes carry at
  least one p below .10.

### F9. ICC statements hold only in the pooled sample — confirmed (subagent-verified)

Every number in the handoff's table and bullets reproduces. Largest and median
loss by sample and core set:

| Sample | GP–EN cores | Triple cores | EN–VAL cores |
|---|---|---|---|
| Combined | .068 / .019 | .068 / .022 | .091 / .030 |
| GP | .096 / .017 | .074 / .027 | .110 / .040 |
| Enriched | .055 / .026 | .158 / .023 | .091 / .017 |

One nit: shame/guilt loses .0082, so "three lose ≤ .008" is true only after
rounding. The fix is adequate.

### F10. Wording and number corrections — all 14 rows confirmed (subagent-verified)

No correction in the handoff's table is wrong. Two further discrepancies in
`RESULTS.md`:

- Three conventional-screen detections flag one tier early (appetite gain gp_en
  and val_en, appetite loss val_en); the mislocalisation paragraph mentions
  only late flags.
- The gp_val baseline file is dated 30 September, not 2026-08-20 (line 835).
  Its values match the 3-way V_GP rows.

### F11. Smaller code issues — confirmed

- **Permutation fallback (subagent-verified by running semTools).** "no" is
  silently mapped to "none"; the multicore path sets the seed to 12345, the
  serial path sets none; 2 and 3 workers give different draws. Wording: there
  are two fallbacks, and only the first halves the worker count.
- **Rounding before the test.** As described (`convdiv.py:97,102,123`). No
  saved correlation p lies between .04 and .06, so no stored verdict changes.
- **`efa.py`.** The three points hold. The claim that non-convergence signals a
  worse structure is made in `NB_invariance_effect_sizes.ipynb` cell 17 and
  `RESULTS.md` lines 406–408, not in `efa.py`; five of the eight non-converged
  rows are 5-item scales, where a 2-factor model has 1 df. Using ωT/ωH instead
  of 1/ωH lowers the required-n inflation by 3–13% (SCT enriched 1.70 becomes
  about 1.54).
- **`NB_3_ICC` cell 18.** As described; the saved forest plot uses the correct
  file.
- **No +1 correction.** Confirmed in the semTools source. Exact zeros: 8 of 131
  stored p-values in `data/cfa/orig_cfa_res.csv` and 7 more in the other-scale
  tables.
- **PHQ item 2.** Confirmed in the questionnaire and the codesheet: "Feeling
  down, depressed, irritable or hopeless". Worth a line in the methods, since
  PHQ-8 results are reported.

The fixes are adequate.

### F12. Reproducibility — confirmed

- `NB_2_cfa_as_reg.ipynb` has 29 code cells and none executed, in the working
  tree and in git HEAD.
- `NB_1` cell 13 uses `data_genpop_orig` (execution count 42); cell 14 defines
  it (count 7).
- `data/` is ignored, with two exceptions: `data/hitopsr_crosswalk.csv` and
  `data/hitopsr_crosswalk_scales.csv` are tracked, and `RESULTS.md` cites them.
  "None of the tables" should read "almost none".
- `README.md` line 35 names `NB_2_cfa.ipynb`.
- The prereg cites the 8.25.23 questionnaire (line 106); `data/` holds 8.22.23.

The fix is adequate.

## 6. Handoff section 8: the permutation simulation

The numbers reproduce from the three CSVs (rejections per 100 replicates at
configural, thresholds, metric, scalar, strict):

| Condition | Permutation | Scaled parametric |
|---|---|---|
| Control (exchangeable groups) | 9, 3, 6, 4, 3 | 2, 3, 6, 5, 4 |
| GP–EN-like | 10, 7, 7, 8, 5 | 4, 3, 4, 6, 10 |
| Validation–GP-like | 9, 5, 12, 4, 4 | 6, 5, 8, 2, 6 |

The handoff's reading ("no gross miscalibration", too small to rule out modest
inflation) is fair. Two observations make it a little weaker than it sounds:

- **The control condition rejects 9% at configural.** With exchangeable groups
  a permutation test is exact by construction, so this is either chance
  (p ≈ .06 on its own) or an artifact of the script, for example failed
  permuted fits being dropped by `na.rm = TRUE`. The same 9–10% appears in the
  other two conditions, so until the control is understood they cannot be read.
- **Pooled delta steps are at 6.5%.** Over the four delta steps in the two
  non-exchangeable conditions, 52 of 800 tests reject (one-sided binomial
  p = .035, ignoring dependence within replicates).

Before the paper leans on the calibration of the permutation test, run at least
1000 replicates per condition, count failed permuted fits, and add 3-item and
10-item designs.

## 7. Decisions for the author

| # | Question | Recommendation |
|---|---|---|
| A | A1: average the MI over seeds, or keep one seed and report the sensitivity? | Average over at least 20 seeds |
| B | F5: interval method | 50% subsamples, no scale factor |
| C | F6: literal prereg reading or three-valued OR for `moodanxiety_bothered`? | Literal reading as primary, the other as sensitivity |
| D | F3: keep any binary rule comparison? | Drop it |
| E | F1: report the residual-variance part separately as well as combined? | Combined as headline, split beside it |
| F | F7: relabel the two rescued results, or rerun them? | Relabel as "configural not testable" |

Decisions D1–D4 in the handoff stand. D2 (two-sided) needs A to be meaningful;
D4 (narrow the exhaustive claims) should also drop "independently reproduced".

## 8. Revised order of work

1. F1 and F2 in `effect_size.py`: θ₂ in the group-2 curves, pooled-within SD,
   median and single-item anchors, the mean self-check. Rerun the four
   consumers.
2. F3 in `NB_practical_significance.ipynb`: attenuation out of the composite
   and reported per group; no binary comparison.
3. F6 in `NB_1`: exclusion flags; confirm the existing `finaldata` columns are
   byte-identical.
4. A1, F4 and F5 together in `convdiv.py`: seed-averaged MI, equal-tail p,
   tail-based support, half-sample intervals, per-hypothesis row sets, AUC
   within sample. Rerun the validity analyses.
5. F7: the df = 0 rule, an explicit configural status, the degeneracy guard,
   the tie-break record; relabel the two rescued results. No degeneracy rerun
   is needed.
6. F11 items.
7. `RESULTS.md`: everything in the handoff's step 6, plus the PHQ-8 follow-up
   text, scalar versus strict for observed sums, the D3 wording, the "15 of 16"
   claim, and "independently reproduced".
8. F12.

As in the handoff, no step requires rerunning the baseline permutation ladders.

## 9. Not checked

- The core and SR-subset effect sizes with the F1 fix (only the 48 cells and
  the 11 wave violations were recomputed).
- The effect of the F6 exclusions under the three core scorings (only the
  full-scale scoring was rerun).
- Seed noise under the core scorings (A1 was measured on the full-scale
  scoring; the mechanism is the same).
- The handoff's statements that the saved tables reproduce `RESULTS.md` and
  that all 52 ICCs were recomputed.
- Whether any saved permutation result came from a fallback path (F11); nothing
  records it.
- The README's package versions.
- The subagent-verified items were not recomputed a second time, and the
  subagents' scripts were not kept.

## 10. Audit of the second review, and the fixes made for it (2026-11-24)

Auditor: Claude (Fable 5.2), same session as sections 1–9. This section
covers section 10 of the handoff (second review, findings N1–N20) and,
unlike sections 1–9, was followed by implementation in the same session.

### 10.1 Result

- **All 20 findings are real.** The second review's evidence reproduces:
  its table script passes every check, and its interval, rank-correlation,
  RNG and ten-seed scripts give the stated numbers.
- **Three fixes were amended** (N6/N8, N4, N1; below). The rest were
  implemented as proposed.
- **Four findings correct things that passed through sections 1–9 of this
  audit**, and they are right to: N5 (the like-for-like rank table
  recommended in section 5, F3, is not a neutral comparison), N13 (the
  intercept-only split suggested under F1 is not a decomposition), N15
  (15 of 21 marginal successes, not 16, once the untestable three-item p is
  left out) and N17 ("pooling inflates" fails for three subscales).
- **One correction to the handoff's section 10:** the prereg's core
  definition and item-removal rule are both at line 209, not 205 and 208
  (now fixed there).

### 10.2 Amended fixes

**N6 and N8 (D5 under the GP–EN cores).** The second review is right that
D5 meets the preregistered test and that "treat it as not established" was
not supported. What it describes as seed instability is the Monte Carlo
error of a 1000-permutation test: the standard error of a two-sided p near
.04 is about .009, and the SD of the D5 p across the ten seeds is .0087.
Pooling the ten seeds (10,010 permutations):

| | Reported run | Range over ten seeds | Pooled p | 95% Monte Carlo interval |
|---|---|---|---|---|
| D4 | .004 | .002–.012 | .006 | .004–.008 |
| D5 | .036 | .028–.054 | .041 | .036–.047 |
| exd4 | .032 | .018–.034 | .025 | .021–.030 |

So the report should give the pooled value, not "8 of 10 seeds". The
half-sample intervals of D4 and D5 still include zero. N8's proposed fix
(reseed each row set independently) would change every reported D2–D5 p
with D5 borderline; the author chose to keep the reported run and document
the dependence instead.

**N4 (interval method).** The finding is broader than stated. On the 48
cells, net-bias intervals excluding zero:

| | Percentile (as reported) | Bias-corrected | Basic | Normal |
|---|---|---|---|---|
| Balanced DIF | 1 | 0 | 0 | 0 |
| Median anchor | 5 | 14 | 16 | 9 |

On the 49 violations the bias-corrected counts are 0 and 15, and PHQ-8
GP–EN is among the 15, so "five do, none of them that cell" was also
method-dependent. Item-level counts move less under balanced DIF (107
percentile, 104 bias-corrected, of 328) than under the median anchor (99
and 106). The author chose to report bias-corrected intervals beside the
percentile ones (`audit/n4_all_cells.py` is the independent check).

**N1 (PHQ-8 metric core).** The preregistered fallback was run rather than
left optional. In the enriched sample alone (n = 305) with the full PHQ-8:
C1 r = .62 with the GP–EN anhedonic-depression core (.76 full scale), C2
r = −.33 (−.37), D1 Δρ = .17, p = .002 (.19, p = .002). All three stay
supported.

### 10.3 What was implemented

The full list is in `RESULTS.md`, "Revision of 2026-11-24". In brief:

| Finding | Change |
|---|---|
| N1 | Enriched-only C1/C2/D1 cell in `NB_core_effects`; deviation 4 corrected; deviation 11 added |
| N2 | Deviation 12 added (configural ablation and its cascade); deviation 3 reworded |
| N3 | `NB_phq8_gp_en_followup` effect-size cells now call `dif_effect_sizes`; table regenerated |
| N4 | Bias-corrected intervals in `effect_size.py` and every table built from it; both counts in the text |
| N5 | All-transition correlations on the 37 like-for-like cells added; finding 8 reworded |
| N6, N8 | D5 reported as supported, borderline, with the pooled p; RNG dependence documented; `check_d4d5_stability.py` corrected |
| N7 | Deviation 13 added; ICCs restricted to gaps ≤ 7 and ≤ 14 days |
| N9 | Interval caveat added for exd4/exd5 |
| N10 | "As preregistered" removed from the stratified shuffle; deviation 14 added |
| N11 | Worker count actually used and fallback stored with each future result |
| N12 | Talk-figure curve code corrected; fig4, 5, 8, 11, 12 regenerated |
| N13 | `scalar_residual_bias` (scalar model, residual variances only) replaces the difference of metric totals |
| N14–N20 | Text corrected; N16 by rewording, not by relabelling saved histories |

Two results are new:

- **Residual-variance bias in scalar cores (N13).** Across the 28
  scalar-core × pair rows the gross bias from residual variances alone is
  0.3% of range in the median and at most 1.9%; it is larger in the 5 rows
  from cores that fail strict (median 0.9%) than in the 23 from cores that
  pass (median 0.3%).
- **Retest gap (N7).** Restricting to gaps of at most 7 days changes the
  ICCs by −.06 to +.05 (median +.01), and to at most 14 days by −.01 to
  +.04.

### 10.4 Verification

- Every pre-existing column of the regenerated effect-size tables
  (`data/effect_sizes/`, `core_effects/`, `practical_significance/`,
  `cfa_sr_subsets/`), every validity table and permutation pickle, and
  every ICC table equals its copy in `data/_backup_pre_n_fixes_20261124/`.
  Only new columns and new files were added.
- `second_review/check_tables_n.py` passes (53 checks; its N3 check now
  reads the pre-fix PHQ-8 table from the backup and also checks the
  regenerated one). `check_fix_effect_size.py` runs clean.
- The worker-count record was tested on one small ladder; in the sandbox
  the multicore path failed and the serial fallback was recorded as such.
- The numbers changed in `RESULTS.md` were recomputed from the saved
  tables by a separate agent.

### 10.5 Not checked

- The "checked and held up" list at the end of the handoff's section 10.
- Whether the 2026-11-13 implementation of the first-round fixes matches
  sections 4–8 of this audit, beyond what the second review covered.
- The bias-corrected interval for the median anchor is itself unstable
  (the median is not a smooth function of the parameters); the two methods
  are reported side by side, not adjudicated.
- `NB_calibrated_criteria` and `NB_conventional_criteria` were not rerun.
