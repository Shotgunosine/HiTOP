# Independent review of the local checkout

Reviewed 2026-11-30, HEAD `f51343b`, with the local, untracked `data/` present. No analysis, tracked file, or file under `data/` was changed. No permutation ladder/search, `permute_measeq_with_retry`, or original notebook was executed. Supporting scripts, temporary model data and outputs are confined to this directory. Files named `NB_*.py` here are source extracts for inspection, **not instructions to execute them**.

## Verdict

**The results are not ready for a paper as written.** Most numerical reporting survives this review, including the cross-sample ladder counts, validity table arithmetic and ICCs. The remaining problems concern what the analyses establish: the within-sample wave tests ignore pairing; the divergent permutation tests do not test the stated equality hypotheses; and the blanket claim that non-invariance is small exceeds what the constrained effect-size models measure. Median-anchor BC intervals also lack credible nominal coverage. These need correction or explicit narrowing before publication. The worker record needs another correction for future reproducibility.

A preregistered algorithm can be faithfully reproduced and still test the wrong scientific null. Conversely, an interval including zero does not by itself override the preregistered algorithm's rejection. Those two points are kept separate below.

## Findings, in order of seriousness

### C1. The within-sample wave analyses treat repeated observations as independent groups

**Status: new. Evidence: code inspection plus executed data checks; corrected invariance p-values not computed.**

**Where:** `notebooks/NB_2_cfa_as_reg_other_gp1_gp2.ipynb:369` and `NB_2_cfa_as_reg_other_en1_en2.ipynb:369` (cell 26 in both); `src/hitop_cfa/measeq.py:155`; `src/hitop_cfa/fit.py:315`; `RESULTS.md:21`, `:343`.

Both notebooks take the two visits of precisely the same respondents, discard subject identity in `_wave_frame`, concatenate visits as separate groups, and invoke the ordinary multigroup pipeline. The generated model contains neither cross-wave factor covariance nor repeated-item residual covariance. The installed semTools `permuteOnce.mgcfa` then executes `d[, G] <- sample(d[, G])`, with no subject blocks. Independent rows are not exchangeable in this design.

Executed evidence (`python review_checks/codex/provenance_checks.py`, output `provenance_checks.txt`): GP has 398 unique people, represented by 796 visit rows; EN has 255 people, represented by 510 visit rows. Wave correlations of the PHQ total are .8852 and .8293. As a concrete illustration of the omitted covariance, the GP PHQ mean-change SE is .13856 using paired differences, versus .40825 assuming independent visits, a factor of 2.946. For EN it is .20066 versus .48531. These are illustrative mean-change calculations, **not replacement invariance tests**.

For a difference of wave estimates, the actual covariance contains `V1 + V2 - C12 - C21`; the independent-group analysis drops the last two terms. Both WLSMV inference and the row-shuffling reference distribution therefore lack a justification here. The small simulation cited in RESULTS uses independent samples and cannot validate this analysis. semTools provides a distinct longitudinal syntax interface with `longFacNames`, `longIndNames`, and repeated-indicator covariances: [maintainer source](https://github.com/simsem/semTools/blob/master/semTools/R/measEq.R).

**Impact:** the saved table has five strict passes out of six scales in each within-sample comparison. Those ten passes, and the two configural failures, are not validated longitudinal tests. Which would change is unknown; none was rerun. Cross-sample comparisons between different people are not affected by this particular problem. In addition, the wave tables contain PHQ/GAD/BAARS only: the opening contrast must not imply longitudinal evidence for the 14 HiTOP subscales.

**Proposed fix:** use an ordinal longitudinal measurement model and inference/resampling that accommodates subjects, with a justified longitudinal null. Do not obtain a replacement by merely shuffling all visit rows again. Until then, withdraw the inferential claim that within-sample invariance holds and restrict the scope of the opening statement.

### C2. The divergent permutation null is not equality of the two associations

**Status: already recorded and left open for D2–D5 (audit F4); the same defect in D1 and the continuing interpretation are additional findings. Evidence: derivation, saved replicates, and a fresh seeded validity run.**

**Where:** `src/hitop_cfa/convdiv.py:454–464`, `:515–519`, `:541–571`; `prereg.txt:239–253`; `RESULTS.md:83–96`, `:582–588`, `:606–639`.

The same permutation index is applied jointly to the two criterion scores/indicators, while the predictor is held fixed, within sample. This generates a null of conditional independence of the predictor from the pair of criteria. It does **not** generate the null `MI(X,A) = MI(X,B)` when both associations are nonzero. For D1 it likewise does not generate the null of equal, nonzero Spearman correlations. A hypothesis of equal associations permits dependent score/criterion distributions that the implemented permutation removes.

RESULTS correctly acknowledges the MI problem at lines 582–588, but still calls D4 and D5 supported scientific hypotheses. The prior audit's instruction to judge direction by permutation tail is appropriate for its generated reference distribution; it does not repair the mismatch with a scientific hypothesis about the sign of an association difference. The D1 version is not disclosed there.

Executed evidence (`validation_checks.py`, `validation_checks.txt`, `gp_en_validity_rerun.csv`): a new 1000-permutation/1000-half-sample GP–EN run with seed 12345 reproduces exactly:

| Hypothesis | Difference | Algorithm's two-sided p | Half-sample interval |
|---|---:|---:|---:|
| D1 | .100949 | .003996 | [.075262, .125848] |
| D2 | .159596 | .001998 | [.104900, .213755] |
| D3 | −.085083 | .001998 | [−.136998, −.034652] |
| D4 | .043682 | .003996 | [−.005720, .094361] |
| D5 | .016213 | .035964 | [−.029129, .059769] |

For D4 and D5 the permutation SDs are .01216 and .01242; their half-sample SDs are .02588 and .02323. This is not an arithmetic discrepancy or merely a seed problem. Equal-tail calculation, the +1/reference-set convention, and the published algorithmic verdicts reproduce.

The accompanying assertion that unequal base rates **alone would produce** the D3 result (`RESULTS.md:608`, `:612–619`) is also stronger than the evidence. `I(X;Y) ≤ H(Y)` supplies an upper bound, not an ordering: a predictor can perfectly predict the rarer label and be independent of the commoner one. Similar AUCs do not identify a base-rate-only explanation either. The AUC values themselves match.

**Impact:** the p-values remain correct descriptions of the implemented, preregistered randomization algorithm. They cannot be presented as calibrated tests of the stated equality nulls. In particular, D4/D5's “supported” conclusion needs this distinction, not just “borderline” for D5. Correct equality-test p-values have not been computed; the interval evidence does not establish positive D4/D5 differences. D1/D2's positive differences and D3's negative difference are descriptive results that survive this review.

**Proposed fix:** preserve the preregistered outputs as such, explicitly disclose that their null differs from the hypothesis (including D1), and add a statistically justified comparison of the dependent associations, labelled as a deviation/exploratory correction. Calibrate an MI method that handles tied discrete scores. Describe base rates as a possible contributor, not an established sole explanation.

### C3. “Small non-invariance everywhere” is not established by imposing the metric model; loading changes can change ordinal sums

**Status: new as a reporting/statistical error; related to F1–F3, whose implemented curve corrections hold up. Evidence: source reading and an executed mathematical counterexample; alternative estimates for the real cells not computed.**

**Where:** `src/hitop_cfa/effect_size.py:183–188`, `:205–220`; `RESULTS.md:109–116`, `:1018–1026`, `:1089–1093`.

Every effect-size fit imposes common thresholds and loadings, including cells where those constraints, or the one-factor configural model, have failed. The curve calculation correctly describes that fitted model. It is not a general estimate of all the violations rejected by the ladder. The mean self-check verifies marginal score means, not the accuracy of the conditional item curves: integrating an incorrect conditional curve can still give the correct marginal mean.

The text attempts to justify the omitted component with “loading-only (metric) violations bias correlations, not sums.” That is false for ordinal observed scores. With invariant residual variance 1 and thresholds (−1,0,1), changing only a loading changes

`E[Y | t] = Σ Φ(λ t − τk)`.

Executed counterexample (`tail_numbers.py`, `tail_numbers.txt`): changing λ from 1 to 2 changes the expected item score at t=1 from 2.318595 to 2.817245, a **.498650-point** difference on a 0–3 item. Integrated over N(1,1), the signed difference is .215636 points; the RMS conditional difference over N(0,1) is .361773 points. No intercept, threshold or residual parameter changed. The analogous observed sum changes by addition. This is not a claim that these exact effects occur in the study.

**Impact:** the reported median/max gross biases (2.7%/5.1%) and dMACS (.19/.44) reproduce **under the stated constrained metric-model approximation**. They do not establish that all sources of non-invariance are small, or validate the decision rules as screens for their total practical effect. The caveat at the end does not rescue the false assertion about loadings or the unconditional headline. How much the real effect estimates change under more appropriate models is unquantified.

**Proposed fix:** remove the loading/sum assertion and narrow the headline and rule comparison to the component quantified under the metric-model approximation. If retaining a claim about total non-invariance, estimate loading/threshold differences under an explicitly linked model that permits them, assess conditional fit, and acknowledge that a common one-factor curve may not be interpretable for configural failures.

### C4. Median-anchor BC intervals can badly undercover, even under the parameter-draw assumption used here

**Status: already recorded and left open in audit §10.5; new executed evidence quantifies the problem. Evidence: direct use of `_bc_interval` in controlled simulations; actual WLSMV coverage not measured.**

**Where:** `src/hitop_cfa/effect_size.py:90–101`, `:254–255`, `:283–305`; `RESULTS.md:709–718`, `:848–849`.

The formula is the standard BC quantile transformation; I found no sign error in it. The problem is treating its application to a nonsmooth estimated median anchor as a nominal 95% confidence procedure, and describing it simply as re-centring on the point. The anchor can switch items across draws. Reporting two methods with very different exclusion counts does not establish coverage for either method.

I first checked a linearized median-anchor net statistic, `Σν − 3 median(ν)` (`interval_probe.py`). I then removed that approximation. `ordinal_interval_probe.py` uses the **exact integrated ordinal curve net bias**, with three items, common λ=1, residual/factor variances 1, thresholds (−1,0,1), and median anchor. The only uncertain parameters are intercepts, estimated exactly N(ν, .3²I). Each simulated estimate receives 1500 normal parameter draws, precisely the assumed form of the repository's uncertainty calculation. Across 2500 outer repetitions:

| True intercepts | True net bias | Percentile coverage | BC coverage |
|---|---:|---:|---:|
| (0,0,.3) | .215322 | 99.96% | **79.80%** |
| (−.6,0,.6) | 0 | 99.52% | **81.08%** |
| (0,0,0) | 0 | 100.00% | **91.80%** |

Output: `ordinal_interval_probe.txt`. Coverage MCSE is at most 1 percentage point. This is an intentionally simple diagnostic of this interval construction, **not** a simulation of the study's full WLSMV estimator and not an estimate of its coverage on the real cells.

A real-data check reproduces the PHQ balanced and median point estimates and all interval endpoints exactly (`model_checks.py`). Thus the 15 median-anchor BC exclusions, versus five percentile exclusions, are reproducible outputs, not proven 95%-level discoveries. The previously open concern is not resolved by adding the BC columns.

**Impact:** no replacement count of real significant net biases is justified by this check. Counts 5/15 and the PHQ median BC interval [.281,.982] must be presented as uncalibrated method sensitivity, not inferential corroboration. The headline that net bias is unidentified remains sound.

**Proposed fix:** validate interval coverage under realistic covariance/anchor configurations, including tied or nearly tied anchor candidates. Until then, avoid nominal-significance interpretations for median-anchor BC intervals. Keep point estimates and identification sensitivity; do not automatically replace BC with the conservative percentile intervals demonstrated above.

### C5. The new worker record still records requests when semTools silently changes execution mode/count

**Status: new residual bug in the N11/F11 fix. Evidence: installed source plus an executed argument-normalization check; no permutation executed.**

**Where:** `src/hitop_cfa/fit.py:100–115`, `:138–158`; `RESULTS.md:1330–1332` (worker-count revision bullet).

The wrapper appends `(int(cpus_to_use), 'none')` after a successful call, or the requested half-count after its first retry. It never inspects semTools' normalized arguments. In the installed `checkPermArgs`, a request ≤1 silently becomes `parallelType='none'`; an overlarge request becomes `detectCores()-1`. The first case takes a serial path without the multicore seed reset, yet the wrapper records it as a successful multicore/no-fallback call. In particular, a failed two-worker call retried with one worker can return serially but be labelled only `half_workers`.

Executed evidence: `worker_probe.py` calls **only the installed argument checker**, with its core-detection query replaced in memory by a controlled value of 16. This substitution is necessary because the actual sandbox reports `detectCores() = NA`; no permutation or worker was started. Output (`worker_probe.txt`), columns requested / detected / normalized ncpus / normalized mode / progress:

```
1     16     1     none        TRUE
2     16     2     multicore   FALSE
9999  16     15    multicore   FALSE
```

The reducer `take_permute_usage` itself correctly computes the documented minimum count, worst fallback and reset behavior (mocked call records in `model_checks.txt`). The error happens before the records enter it. Its minimum-count summary also cannot reconstruct a mixed-count per-level history; it is appropriately documented as a summary.

**Impact:** no current saved p-value is demonstrated to change. Historical tables lack the actual execution record, so old fallback usage cannot be reconstructed reliably. Future `workers_used=1, permute_fallback='none'` can incorrectly imply the reproducibility promised by the docstring; an overlarge request can record a worker count never used.

**Proposed fix:** normalize/validate arguments explicitly, record the execution mode/count semTools actually uses, and explicitly seed serial execution. Ideally retain per-test execution records rather than only the row minimum. Do not claim existing records establish historical worker use.

## Numbers pass: mismatches and traceability

The pass covered every RESULTS section, not a selection. Numerical output is in `table_audit.txt`, `additional_numbers.txt`, `tail_numbers.txt`, `validation_checks.txt`, `model_checks.txt`, and `provenance_checks.txt`. Values were compared at the precision printed in RESULTS. Bibliographic years, item identifiers, revision dates and parameter settings are not empirical estimates; settings were checked in source rather than treated as recomputable data statistics.

**No material mismatch was found in the principal result tables or reported hypothesis p-values.** The small discrepancies/labels below remain:

| RESULTS location | Reported | Recomputed / correction | Consequence |
|---|---|---|---|
| 712–713, PHQ parameter-draw median | .37 points | **.3646531439**, which rounds directly to **.36** at two decimals (`phq_draw_check.py`, after `model_checks.py`) | Double-rounding/last-digit issue; no conclusion changes. |
| 678–679, implied means in every full-scale cell | within .02 points | Saved maximum absolute miss **.021**, rather than ≤.020 (`pairwise_dif_summary.csv`) | Rounding-level overstatement of a bound; write “about .02” or ≤.022. The implemented .05 check passes. |
| 435–437, exhaustive-search test count explanation | “three pairs × four delta levels, plus configural”, up to 12 tests | Scalar-target searches use **three delta levels** (thresholds, metric, scalar) plus configural: **3×(3+1)=12** maximum; fewer testable levels for three-item sets | Maximum 12 is correct; the parenthetical level count is wrong. Strict is not part of these searches. |
| 632, pooled-seed reference count | “10,010 permutations” | **10,000 random shuffles + 10 copies of the observed row** in the script's pooled reference sets | Count describes reference entries, not independent random permutations. No material numerical effect inferred. |
| 1301–1305, every pre-existing effect-table column identical to backup | all identical | `seconds` differs in **46/48 rows** in both practical-significance effect/cell tables; inferential columns agree. Rank table has **114 versus 78 rows**, with the 78 old rows preserved | Provenance wording should exclude runtimes and acknowledge appended rows; no scientific result changes. |

The initial reclassification from rounded DMI numbers suggested a social-anxiety discrepancy; it is **not a finding**. GP–EN thresholds has displayed ΔCFI and 5% cutoff both −.0003. The stored boolean was calculated before rounding; the full cutoff from the null draws is −.00027867. Use the stored full-precision decision rather than treating rounded equality as a pass. All 192 stored DMI cutoff/count records match their saved draws.

### Coverage ledger for matching numbers

| RESULTS lines / content | Sources and recomputation | Result |
|---|---|---|
| 21–137, eight top-level summaries | All sources below; crosschecked counts, ranges and verdicts against detailed sections | Numbers match subject to the qualifications/findings above. |
| 141–257, confirmatory status/deviations and fallback results | Full prereg read; source ladder definitions; `convdiv_enriched_only_phq.csv`; gap tables | Seven convergent/five divergent hypotheses, three core scalar/seven metric triple counts, EN-only n=305, correlations .62/.76, −.33/−.37 and D1 .17/.19, p=.002 match. |
| 261–278, samples/distributions | `finaldata` counts; raw validation `inters23.xlsx`; item-distribution tables | n=496/497/305/398/255; mean ages 31.681/51.119/41.010; gaps 9.515/8.478; median floors/skews/kurtoses, 49/83 skew flags and 27.9/29.0-point floor gaps match. All category-count rows have zero empty categories. |
| 280–366, baseline/wave ladders | Independently read first failures from all `orig_cfa_res.csv` tables | All 42 HiTOP, six other-instrument and 30 wave/crossed-wave table entries match. Five V–GP configural failures; only impulsivity passes all five other-instrument comparisons. Numerical agreement does not address C1. |
| 368–420, cores/strict status | Stepwise pickles, strict reports, core inventory; inspected tie histories | 10 triple (3 scalar/7 metric), 14 GP–EN scalar; strict 2/3 and 12/14; other scalar 5/5; three-item 5/10 and 7/14; p=.004/.009/.297/.441 match. Well-being four-way, GP–VAL scalar-panic four-way and crossed-wave hyperactivity eight-way ties are present. |
| 422–484, exhaustive searches | Every progress pickle read; success evidence aggregated, untestable configural p excluded | 21 distinct successes, 15 with a testable p<.10 (16 including the spurious panic configural p); 837 social subsets, 967 anhedonic entries; 117 seeded entries/850 with evidence; six HiTOP success scales; one PHQ, eight inattention, two SCT success subsets and retained-item identities match. Counts of searched sizes and unsearched sizes match. |
| 486–551, ICCs | Independent two-way absolute-agreement ANOVA formula on original scores and reconstructed core sums | **156** main/core ICCs (22+30 in each of three samples), plus **198** retest-gap entries reproduce to stored precision. Total/subscale ranges, all CI endpoints as reported, nine reduced cores/set, loss table, three pooled exceptions, means 121/176, gap restrictions/counts and changes match. |
| 553–657, validity | All four scoring datasets reconstructed; all convergent point/z/p values and AUCs rerun; all divergent point/p/intervals recomputed from saved replicates; GP–EN entire seeded run rerun | All table numbers and 14/16 outcome agreement match. PNA rowsets 802/779/782 and three-valued sensitivity values match saved tables. D4/D5 intervals and five of eight exd intervals spanning zero match. |
| 659–765, full-scale effects/dimensionality | DIF summary/items, EFA/dimensionality/power tables; PHQ metric model refit | 49 cells (13/13/12/11), 328 items; flags 107/99, overlap 86, BC 104/106; net flags 1/5 versus BC 0/15; max gross 5.12%, dMACS .440, θ range .396–3.664; all stated example cells/anchors match. 40 dimension rows, 32 converged, 22 moderate-ωH; eight failures, 13 enriched-side eigenvalue contrasts; SCT .588/1.702/1.544 and full-sample dimension summaries match. |
| 768–814, core effects | Core DIF/items, matched full/core, scalar-residual table, dimensionality tables; situational-phobia scalar model refit | 50/218, flags 47/49 and BC 50/59; net flags 1/1 and BC 2/5; 39 matched rows, −.5205 mean percentage-point change, 23/4/12; scalar 28 rows, four exclusions, strict-status groups 5/23 and medians .89/.27; dimension 70=36+10+24 match. Scalar situational-phobia gross 1.94194%, net 1.61429% reproduces. |
| 816–856, PHQ follow-up | PHQ rows in EFA and DIF tables; shared `dif_effect_sizes` rerun | CFI .903/.897, eigenvalues .622/.977, 2-factor CFI .935/.975; item 7 .24534/dMACS .26325, item 2 .15444; net .304, all percentile/BC endpoints, intercept part .181, residual bounds .652–2.225, means 5.990/13.357 and anchors −6.33/+6.99% match. |
| 858–910, conventional rules | Raw transition tables and independently aggregated first flags | 21/40, 9/13, 8/14, 4/13, one extra flag; CFI-only 7/40; exact tier 12/21; 11 configural cells split 5/2/4; stated early/late flags and χ²/df examples match. |
| 912–996, calibrated rules | 192 transitions; all saved null draws and quantiles; independent flag aggregation | Entire eight-row rule comparison table matches. Reps 169×500, minimum 466; all per-pair detections, extra-flag cells, appetite-loss .0622 cutoff, exact-level counts match. Simulation generation read, not rerun. |
| 998–1094, effects versus rules | Raw cell/item tables, independent grouping, independent severity aggregation and correlations | 48 cells; all gross/dMACS summaries and 20/29 ≥.20 counts; every flag-count/effect row; **all 114** saved Spearman coefficients reproduce, including all three blocks printed in RESULTS. 37 matched cells, 24 ΔCFI extrema within tested transitions, six zero-floor cells match. |
| 1096–1143, crosswalk | Both crosswalk CSVs and core item inventories | 83 fielded, 33 exact+3 rewrites=36 retained, 369 SR-only; all scale coverage counts and named core overlaps/removals match. External semantic equivalence of rewrites was not validated. |
| 1145–1252, SR subsets | All 21 ladder rows, SR effect/dimension tables; all 21 ICCs independently recomputed | Seven-by-three ladder table, four three-item subsets, p=.42/.87/.031 and configural p range; 653 combined n and listed ICCs; 18 effect cells/66 items, flags 34/27, gross max5.59%, net flags0/1 and BC1/3, anchor/gap/item examples and dimension translations match. |
| 1254–1400, provenance/pending | Current source versus backups; R source inspected; local simulation CSVs; metadata/history/pickle counts | Scientific table-preservation claim holds with the runtime/append qualifications above. Installed lavaan .7.2, semTools .5.8.903 match pins. Simulation rejection ranges 4–12%/3–9% match saved CSVs; no simulation rerun. Pending archival, missing main-notebook outputs and absent historical actual-worker records remain. |

### Numbers not traceable to the cited saved result tables

- The ten-seed p ranges, pooled p=.041/.006, D5 Monte Carlo interval .036–.047 and associated seed-stability summaries (`RESULTS.md:92`, `:624`, `:631–634`) have a script but **no retained ten-seed output table in this checkout**. I reproduced the seed-12345 run exactly, not all ten seeds. These aggregate values remain unverified here; the published script derives them from rounded p-values and counts the observed row ten times. They should be saved as a reviewable result table.
- The historical single-noise-draw SD .010–.016 (deviation 8) is not in a `data/` result table; its local evidence is `review_checks/audit/f4f5_seed_noise.csv`. This review additionally measured GP–EN core D4/D5 noise across 100 seeds: single-draw SD .01340/.01142 versus 20-draw SD .00271/.00286. That checks the mechanism and its reduction, not the entire original historical run.
- The PHQ draw-median statement is not saved in the paper tables; it was recomputed from the refitted parameters, as above.
- Validation age is in the source workbook, not the saved `finaldata/dat_val.csv`; recruitment counts are supported by raw/final sample counts and notebook context, not a standalone recruitment-flow table.
- Instrument wording/administration claims, historical completion dates, and the provenance of the 117 overnight-seeded search entries cannot be proved from numeric result tables. The 117 missing-evidence entries are disclosed; I did not recreate their absent source log. The external SR administration-format assertion was not independently verified.

## Preregistration and prior-review reconciliation

I read RESULTS, the full prereg and the relevant code, recorded candidates in `independent_notes.md`, and completed the main saved-table pass **before** opening either HANDOFF. Both HANDOFF files were then read in full. They are records of earlier states; their old line numbers and old numeric results must not be treated as current findings.

All 14 current numbered deviations correspond to real differences/clarifications in the implementation. The major earlier omissions—identification, added thresholds, MI-based removal versus its preregistered permutation ranking, configural combinatorial ablation, PHQ metric-core pooling, strata, retest gap, exclusion sensitivity—are now disclosed. Two clarifications remain necessary: C2's wrong-null issue also affects D1, and the unregistered interval procedure's nominal coverage is unresolved (C4). The planned checklist correspondence exploration is not reported; it supplies no claimed confirmatory result. Broader pooled ICCs on non-invariant full scales are descriptive comparisons beyond the prereg's conditional pooled-core procedure and should be labelled accordingly; the prereg's opening reliability description is broader than that later condition.

Findings C1 and C3 are new; C2's MI part was already acknowledged but not statistically repaired; C4 was expressly left open; C5 is a new failure mode of the implemented worker fix. The PHQ fallback discrepancy independently noticed here was **already recorded and fixed/disclosed (N1)**: I do not count it again. The historical one-sided tests, missing θ₂, combined-sample dMACS denominator, PNA coding, saturated configural test, overstated exhaustive coverage and pooled-only reliability wording are **already recorded and fixed**, not new defects in their current implementations.

### Explicit checks of the prior documents' unchecked items

| Earlier open item | What this review did / result |
|---|---|
| Addendum §9: corrected core/SR effects | Recomputed all saved summaries/item flag counts; refit the scalar situational-phobia core; all 21 SR ICCs independently recomputed. Did not refit every core/SR DIF model. |
| Addendum §9: exclusions under core scorings | Reconstructed all four scoring datasets and reran every convergent statistic, divergent observed statistic and AUC. Saved exclusions and results reproduce; GP–EN full seeded permutation/subsample run also reproduces. |
| Addendum §9: core seed noise | Measured 100 seeds for core D4/D5 at one and 20 noise draws; values above. Not a new finding: averaging substantially reduces the already recorded noise. |
| Addendum §9: RESULTS numbers/all ICCs | Whole-file ledger above; **375 ICC entries** independently recomputed (156 main/core +198 gap +21 SR), zero mismatches. |
| Addendum §9: historical fallback paths | Not recoverable from existing result rows. Installed retry/normalization source inspected; mocked usage reduction and argument checker tested. C5 exposes an additional gap. |
| Addendum §9: README versions | Installed R versions match README/pinned installer; rpy2 pin is 3.5.1 in pixi. No clean environment install performed. |
| Addendum §9 / handoff §9: delegated table facts | Independently recomputed search coverage/marginality, ICC losses, calibration counts, dimensionality counts and core inventory rather than trusting the earlier unverifiable delegated scripts. |
| Handoff §9 points 1–4 | θ₂/anchor mathematics independently checked; equal-tail formula and rowsets rerun; half-sample arithmetic reconstructed. No automatic ×2 correction was applied to MI. The root-n/coverage assumption for MI remains unproved. |
| Handoff §9 point 5: degenerate fits | PHQ metric and appetite-loss metric converge; both reported nonconvergent SR-insomnia cells fail convergence again. Inspected existing 413-fit audit and current guard; did not repeat that entire scan. |
| Handoff §9 point 7: large calibration simulation | Read script and recomputed saved rejection rates only. No new permutations, 3-/10-item calibration or ≥1000-replicate validation. Remains open. |
| Addendum §10.5: first implementation versus recommendations | Verified θ₂ curves, denominator, anchor formulas, PNA flags/rowsets, seed averaging in observed/null/subsample code, half-sample fraction, two-sided p and circular composite removal. Sources and executed checks support these implementations, with C2/C4/C5 qualifications. |
| Addendum §10.5: BC median instability | Investigated directly; C4 provides new coverage evidence. |
| Addendum §10.5: conventional/calibrated notebooks | Inspected source and independently recomputed all saved classifications, null cutoffs and severity correlations; no notebook rerun. Their local first-failure readers still ignore explicit status on a future NaN saturated row; current saved baseline p-values keep their present verdicts aligned. |

### Spot checks of “checked and held up” claims

The central claims mostly hold, with specific limits:

- Current DIF curve formulas include θ₂ in every draw, read separate equality-constrained parameter indices correctly, and use pooled within-group SD. Balanced GLS and median/single-item anchor formulas are implemented as documented. PHQ and appetite-loss refits reproduce their saved values. The PHQ group means reproduce within .013; its BC/percentile values reproduce exactly. The scalar-model residual-only formula is correct and the situational-phobia result reproduces. This confirms the implemented formulas, not C3/C4's broader inference.
- The Wu–Estabrook ladder has distinct model symbols, correct cumulative constraints and increasing-df guards. Saturated handling exists in all four entry points. Current saved three-item statuses were checked. The arbitrary tie is correctly disclosed but not resolved; the old saved history still uses `rmsea_tiebreaker`.
- Installed semTools uses unscaled chi-square/differences and the documented AFI slot; its p calculation uses `mean(..., na.rm=TRUE)` without +1. Multicore seeding/reset and serial behavior are present in source. No actual parallel permutation was launched. Its **independent-row** shuffle is why C1 is a new concern, and its normalization is why C5 remains.
- Observed/null/subsample MI all use 20 noise columns in the primary run. Hypothesis-dependent stream consumption is real and disclosed; this is Monte Carlo reproducibility, not evidence that one particular seed defines substantive support. Four scoring datasets reproduce their saved observed tests and AUCs. The fresh full GP–EN run reproduces p-values and intervals.
- ICC2 is the stated two-way absolute-agreement single-score formula; there is no case-ID overlap between GP and EN. All reconstructed full/core sums match saved scoring in the inspected final datasets. All 375 tested ICC entries reproduce. The removed indecisiveness overwrite is absent.
- Scientific columns in the pre-N backup agree, aside from added outputs/columns; runtime fields do not all agree. The main notebook remains unexecuted, as disclosed. Result-table archival and historical source-log provenance remain unresolved.

## What was not checked / unresolved suspicions

These are **not additional confirmed findings**:

- No forbidden ladder/search or new invariance p-value was run. No corrected paired-wave invariance analysis, equality-null divergent test, full unrestricted DIF alternative, or large permutation calibration study was performed. Changes to their actual p-values/conclusions cannot be numerically asserted from this review.
- The ten-seed aggregates listed above were not recomputed. Other scorings' permutation p-values were recomputed from saved replicates, not regenerated from their RNG streams; their observed statistics and AUCs were regenerated.
- I did not refit every effect-size/core/EFA model or independently repeat the entire 413-model degeneracy scan. Convergence alone is not a complete admissibility/identification check. The heuristic loading bound is not a general mathematical guarantee.
- BC coverage on these actual WLSMV fits, percentile coverage, and half-sample MI interval coverage remain unknown. Parameter draws also hold the empirical dMACS denominator and GLS weight matrix fixed; the consequence of that approximation was not established. In the appetite-loss spot check, 10/1000 normal draws have a negative group-2 variance before clipping; I did not quantify the interval impact.
- The two preregistered attention-exclusion sensitivity analyses remain unrun and are properly disclosed. I did not inspect the untracked sensitivity notebook as evidence of fulfilling them.
- No clean-kernel/clean-install full preprocessing replication, raw questionnaire-to-export audit, figure image inspection, external SR rewrite-equivalence check, or full bibliography/prior-art verification was performed. No conclusion about source-document semantic equivalence is implied by matching crosswalk counts.
- The original validation scoring document and every raw-to-final transformation were not independently reconstructed. Final scale sums, current category tables, sample IDs, ages and timing fields were checked; that is narrower than a complete data audit.

## Reproduction

From the repository root, use the environment specified in the task:

```sh
export PATH="$PWD/.pixi/envs/default/bin:$PATH"
export R_HOME="$PWD/.pixi/envs/default/lib/R"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl"
python review_checks/codex/table_audit.py
python review_checks/codex/additional_numbers.py
python review_checks/codex/model_checks.py
python review_checks/codex/validation_checks.py
python review_checks/codex/provenance_checks.py
python review_checks/codex/tail_numbers.py
python review_checks/codex/ordinal_interval_probe.py
python review_checks/codex/worker_probe.py
python review_checks/codex/phq_draw_check.py
```

These scripts do not invoke the prohibited permutation ladder. `validation_checks.py` runs the explicitly permitted Python validity permutations and writes only here; `model_checks.py`/`worker_probe.py` fit individual models. `additional_numbers.txt` includes a rounded-DMI comparison diagnostic (explained above). Gap values were also independently recomputed from raw scores in `validation_checks.py` and compared against every saved gap row. Source extracts named `NB_*.py` must not be included in the commands above.
