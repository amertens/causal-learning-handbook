# Reviewer: causal inference expert — front matter, Parts I and II

I read the inventory, `index.qmd` and the 12 assigned chapters in full. The assigned chapters hold about 48,000 prose words; the targets below leave about 25,000.

## A. Chapter verdicts

- `00-short-course.qmd`: MOVE to a standalone workshop outside the reading line; 0. It repeats Parts I–III, and by-hand TMLE (L239) comes before potential outcomes are taught.
- `00-case-study.qmd`: TRIM; 1,500. The estimand, target trial and identification (L184–222, L303–311) use concepts Part I has not yet taught.
- `01-01-regression-vs-causal.qmd`: TRIM; 1,800. The hazard-ratio argument appears three times (L13, L86, L215).
- `01-02-causal-roadmap.qmd`: TRIM; 4,000, including the case-study target trial. DAGs get 231 words (L195), interference 457 (L303).
- `01-03-specifying-the-estimand.qmd`: SPLIT; 2,300. The switching section (L208) is a second, harder chapter.
- `01-04-design-and-time-zero.qmd`: SPLIT; 2,400. The clone-censor-weight code and time-grid section need weighting and longitudinal structure taught later.
- `02-01-gcomputation.qmd`: TRIM; 2,200. Side topics and repeated callouts surround a short core.
- `02-02-iptw.qmd`: TRIM; 2,300. Diagnostics duplicate 03-02; stabilized weights do not matter for a binary point treatment.
- `02-03-doubly-robust-tmle.qmd`: TRIM; 3,300. AIPW versus TMLE is compared four times (L29, L44, L158, L416); double robustness is demonstrated three times (L270, L505, L646).
- `02-04-superlearner.qmd`: SPLIT; 2,200. Its own callout (L29) marks half the chapter skippable.
- `02-05-advanced-tmle.qmd`: MOVE to appendix; 0. Only cross-fitting is first-course material, and it fits in 02-03.
- `03-02-positivity-overlap.qmd`: TRIM; 3,000. Overlaps 02-02 and 03-05; keep it as the last chapter of Part II.

## B. Section-level actions

Parentheses give prose words. Largest savings first.

1. `00-short-course.qmd`, whole (4,536; 309 code lines): MOVE out of the reading line; keep a two-sentence pointer in the preface.
2. `02-05`, whole (4,099): MOVE TO APPENDIX. Carry L68–85 (cross-fitting, 385) into 02-03, replacing L358–366. DELETE A-TMLE L398–459 (635); 03-06 L663 survives.
3. `02-04` L168–373 hand-coded Super Learner (492; 138 code), L439–526 metalearner and loss (450), L530–611 custom learners (376), L654–845 by-hand Super Learner plus TMLE (536; 130 code): MOVE TO APPENDIX. Keep the algorithm box, package call, `CV.SuperLearner`, `tmle()` and the recommended library.
4. `01-03` L208–430 switching (1,302; 177 code): MOVE TO APPENDIX, merged with 03-03b L587 (1,326). Keep: the five strategies diverge as switching becomes common, and a Cox model censored at switching estimates neither the hypothetical nor the while-on-treatment risk.
5. `00-case-study` L184–222, L303–311 (about 900): MERGE with 01-02 L391–416 (471); one copy, in 01-02.
6. `02-03`: L416–501 (790) CONDENSE to about 300; L44–54 (195) DELETE; L646–690 (255) DELETE; L358–366 (398) CONDENSE to about 200.
7. `01-02`: L64–81 mapping table (315) DELETE; L148–193 simulation DELETE (01-04 L90 survives); L303–323 interference (457) CONDENSE to about 100; L383–389 clean room (327) CONDENSE to about 80 (03-08 covers it).
8. `01-04`: L216–278 time grid (638) MOVE to the start of Part III; L123–171 clone-censor-weight implementation MOVE TO APPENDIX, keeping L78–88, the naive result and the figure; L65–75 (302) CONDENSE to about 100.
9. Positivity diagnostics have four homes: 02-02 L299–432 (about 900), 03-02, 03-05 L157–331 (1,669), 03-05b L363 (276). 03-02 survives; 02-02 keeps the overlap plot and one paragraph.
10. `03-02`: L694–731 (171) DELETE (same plot as 02-02 L115); L735–762 (212) MERGE into 03-09 L165; L628–690 effective sample size (326) MERGE into L306; L98–108 (306) CONDENSE to about 100.
11. `02-02` L166–185 stabilized weights (410): CONDENSE to about 120.
12. `02-01`: L136–168 prevented fraction (284) DELETE; L184–193 (144) DELETE, the sixth statement that a coefficient is not the marginal effect (also 01-01 L86, L242; 01-02 L256, L349; 02-01 L78).
13. By-hand TMLE code appears four times (short course L245, 02-03 L180, 02-04 L743, 02-05 L190). 02-03 survives.
14. The immortal-time caveat appears seven times (short course L58, case study L143, 01-01 L70, 01-02 L412, 02-02 L240, 02-05 L112, 04-03 L39). Keep one, or remove its cause (section D).

## C. Must keep

- 01-02 L262–301, L326–352: identification assumptions; causal versus statistical estimand.
- 01-03 L35–79, L82–205: attributes, strategies, the four-estimand simulation. L433–489: the survivor contrast is not causal.
- 01-04 L35–57, L78–88: new users, active comparators, how a grace period creates immortal time.
- 02-01 L205–239: misspecification simulation.
- 02-03 L56–64 influence-function box; L170–266 targeting step; L505–585 bias and coverage simulation; the statement that valid standard errors need both nuisance fits and, with flexible learners, cross-fitting.
- 02-04 L42–46, L86–102: why weights come from out-of-fold predictions.
- 03-02 L112–158, L352–489: structural versus practical violations; no estimator escapes them.

## D. Order and coherence

- Part II should run g-computation, IPTW, Super Learner (short), TMLE with cross-fitting, positivity. Super Learner is used at 02-01 L283 and 02-03 L646 before 02-04 introduces it. The main argument for TMLE, valid intervals with machine-learned nuisance fits, cannot be made until learners exist.
- The case study precedes Part I but uses sequential exchangeability (L87), regime notation (L192) and per-protocol versus intention-to-treat (L220).
- 01-04 uses censoring weights (L86), Super Learner (L213) and "nuisance model" (L278) before Part II. 01-03 L208–430 uses cause-specific hazards, sequentially doubly robust estimators and principal-score weighting.
- 03-02 L735 covers longitudinal positivity before Part III.
- Part II teaches every estimator on `ever_haart`, which the book calls immortal-time biased, with dropouts counted as survivors (02-01 L45). 00-case-study L198 says "Later chapters reuse RD(τ)"; none does. "1825" occurs only in 00-case-study and 01-02, no Part III or V chapter loads `haartdat`, and 04-03 L39 concedes it. Define a valid point exposure for Part II (initiation by a landmark visit) and estimate RD(τ) once in Part III or V.

## E. Inconsistencies and errors

1. 01-02 L66–76 shows Petersen and van der Laan with five steps. As I recall, the paper has seven, including "specify the observed data" and "state the statistical estimation problem". They differ from the handbook's seven, which L66 and short course L97 attribute to it. Verify.
2. 02-01 L315 calls the missing standard error "not a fundamental property of g-computation" and offers the bootstrap, straight after Super Learner g-computation (L283–306). A machine-learned plug-in has no valid bootstrap interval. 02-04 L917 says "Never use Super Learner to estimate the ATE directly."
3. 02-03 L528, L585: the g-computation "plug-in standard error" is sd(Q1 − Q0)/√n, not a valid standard error under any model.
4. Short course L210 "Stabilized (Hajek)" and 03-02 L402 "Hajek / stabilized style" label unstabilized weights; 02-02 L183 treats the two as different. 02-02 L441 "preferred for variance reduction" contradicts L178 "come out the same either way".
5. 01-03 L78 makes while-on-treatment a rate "rather than a risk by a fixed date"; L283 defines it as "the risk of an event by month 12".
6. 01-03 L183 "A regulator reviewing a safety signal wants the treatment-policy number": for harms that estimand dilutes toward the null; on-treatment analysis is the usual safety choice.
7. 01-04 L295 "A design table for the running case study" describes another study (12-month washout, active comparator, 24 months).
8. 02-03 L468 "re-aggregate Q* directly" for subgroups contradicts L165 "a subgroup effect, needs its own targeting step". The fluctuation has one ε at 02-03 L238 and two at 02-05 L240, unremarked.
9. 01-02 L41: the statin account does not match @suissa2008immortal as I recall it. Verify.
10. Propensity bounds: 0.01 (02-04 L752), 0.025 (02-05 L164), none (02-03 L194). 02-04 L484 says use `method.NNloglik` "for all binary nuisance functions"; the other calls I read use the default.
11. 03-02 L184: the simulation treats few patients anywhere (L216 "Treatment is rare everywhere"), so it shows a rare exposure, not an overlap gap. L432 fits `lm` to a binary outcome.
12. 02-03 L270 "in the HAART example" heads a simulation. EIF, EIC and "influence curve" are used interchangeably. `hernan2020whatif` and `hernan2025whatif` are two keys for one book.

## F. Missing or unclear

1. DAG basics in Part I: confounder, mediator, collider, backdoor paths, one worked adjustment-set choice (01-02 L195–229 has 231 words).
2. One plain statement, before TMLE, of why a machine-learned plug-in is biased and what targeting buys (the error becomes a product of two nuisance errors).
3. The roadmap's statistical-model step: what is assumed about the data distribution. It is what motivates Super Learner.
4. Censoring for a point treatment. The example has dropout and Part II ignores it.
5. Covariate balance after weighting in 02-02; it appears only inside a function at 03-02 L320.
6. The ATT: invoked at 01-04 L57, 02-02 L304 and 03-02 L609, never defined.
7. TMLE for a continuous outcome; 02-03 L658 uses one unexplained.
8. An estimate of the case-study estimand.
