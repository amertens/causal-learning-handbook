# Reviewer: experienced pharmacoepidemiologist — front matter, Parts I and II

"w" means prose words.

## A. Chapter verdicts

The assigned chapters total 48,038 prose words; the targets sum to about 24,800.

| File | Verdict | Target | Reason |
|---|---|---|---|
| `00-short-course.qmd` | MOVE to online workshop | 0 | Repeats Parts II–III; a linear reader meets L-TMLE and `lmtp` before the roadmap. |
| `00-case-study.qmd` | TRIM | 1,500 | I need the data and target trial; the longitudinal formalism precedes any definition of exchangeability. |
| `01-01-regression-vs-causal.qmd` | TRIM | 1,400 | I know non-collapsibility; the hazard-ratio point is made five times. |
| `01-02-causal-roadmap.qmd` | TRIM | 3,300 | Core, but padded by a formulation-mapping box, interference detail and a clean-room preview. |
| `01-03-specifying-the-estimand.qmd` | SPLIT | 2,500 | Two simulations carry one message; I need the Cox-pairing table. |
| `01-04-design-and-time-zero.qmd` | KEEP | 3,300 | Closest to my work; clone-censor-weight and the time grid are why I would open the book. |
| `02-01-gcomputation.qmd` | TRIM | 2,000 | Three simple steps; callouts repeat marginal versus conditional. |
| `02-02-iptw.qmd` | TRIM | 2,200 | Familiar ground; stabilization caveats and truncation run long. |
| `02-03-doubly-robust-tmle.qmd` | SPLIT | 2,800 | The chapter I came for; efficiency theory and the AIPW comparison bury the by-hand TMLE. |
| `02-04-superlearner.qmd` | SPLIT | 2,500 | I need library choice and the package call, not a hand-built ensemble. |
| `02-05-advanced-tmle.qmd` | MOVE to technical appendix | 300, inside 02-03 | Donsker conditions are where I give up. |
| `03-02-positivity-overlap.qmd` | TRIM, move earlier | 3,000 | The diagnostics and remedies guide are usable; formal positivity is not. |

## B. Section-level actions (largest savings first)

1. `00-short-course` whole (L5; 4,536 w, 309 code): MOVE. The preface pointer stays (index.qmd L33). Its `tmle()` chunk (L298–318) should replace 02-03 "Software implementation" (L646; 255 w), which demonstrates double robustness a second time.
2. `02-05` whole (4,099 w, 231 code): MOVE TO APPENDIX. Stays, in 02-03: "with flexible learners, cross-fit the nuisance models (CV-TMLE)." DELETE A-TMLE (L398–459; 635 w); 03-06 L663 survives.
3. Answers to "Check your understanding" (4,165 w across ten chapters; 782 at 01-02 L418): MOVE TO APPENDIX. Questions stay.
4. `02-04` "Simulated data" and "Hand-coding Super Learner from scratch" (L106–373; 604 w, 184 code): MOVE TO APPENDIX; L29 already calls it skippable. The algorithm box (L87) stays.
5. `02-04` "Super Learner in the causal inference pipeline" (L654–845; 536 w, 130 code): DELETE. By-hand TMLE is also at 02-03 L170 (survives) and short-course L239. Run the `tmle()` call at L849 in its place.
6. `02-04` metalearner and loss sections (L439–526; 453 w): CONDENSE to about 100 plus the table at L516. Customizing and screening (L530–611; 252 w, 49 code): MOVE TO APPENDIX.
7. `01-03` "Four estimands in one cohort" (L82; 560 w, 90 code) and "Estimands when treatment switching is informative" (L208; 1,302 w, 177 code): keep one. Keep the switching table and Cox paragraph (L356–385); MOVE the first simulation and the drift figure (L387–428) TO APPENDIX (L21 and L525 then need rewording). Death and principal strata (L433–498; 660 w): CONDENSE to about 250.
8. `02-03` "AIPW vs TMLE" and "Numerical side-by-side" (L416–501; 790 w): CONDENSE to about 200. Boundedness is argued at L42, L49, L164, L445, L460, L596 and L627, and again at 02-05 L98 and L184.
9. `02-03` "Uses of the efficient influence function" (L45; 195 w) and "When is EIF-based inference valid?" (L359; 398 w): MOVE TO APPENDIX. Stays: "the interval is reliable when both models fit well; with machine learning, cross-fit."
10. `01-02`: DELETE "Mapping to commonly cited roadmap formulations" (L64; 315 w) and the immortal-time simulation (L148; 38 code; 01-04 L90 survives). CONDENSE no interference (L303–321; 457 w) to 80, the clean-room section (L383; 327 w) to 80 (03-08 survives), and "Applying the roadmap" (L395; 407 w) to a seven-row table.
11. `02-02` "Stabilized weights" (L166; 410 w): CONDENSE to 120; L178 says it changes nothing for a binary treatment. Truncation trade-off (L361; 266 w): MERGE into 03-02 L526, which survives.
12. `03-02` "Positivity with continuous or high-dimensional covariates" (L98; 306 w): CONDENSE to 80. Effective sample size (L628–690; 326 w): MERGE with the report at L306. "Positivity in the longitudinal setting" (L735; 212 w): MOVE to 03-07.
13. `00-case-study` "The causal question" (L184; 491 w): CONDENSE to 200. "Other questions this cohort will answer" (L319; 270 w): DELETE; the preface already maps chapters.
14. `02-01` relative risk and prevented fraction (L136–168; 284 w): MOVE TO APPENDIX.
15. The immortal-time caveat recurs at short-course L58, case-study L143, 01-01 L70, 01-02 L39 and L441, 02-02 L240 and 02-05 L112. 01-04 L78 survives; one line elsewhere.
16. Positivity diagnostics recur in 03-05 at L157 (1,406 w) and L317 (827 w); 03-02 should survive.

## C. Must keep

- `01-04` clone-censor-weight example (L78–213) and time-grid section (L216–278).
- `01-03` strategy-to-Cox pairing (L324–385) and "Censoring as part of the estimator" (L76).
- `02-03` TMLE step by step (L170–266), targeting figure (L270–336) and coverage simulation (L505–585): my answer to "what changes versus a propensity-score analysis".
- `02-04` recommended library and practical tips (L881–917).
- `03-02` data-support report (L306–348), remedies guide (L601–613), what to report (L615–624).
- `02-02` extreme-weight thresholds (L321–333).
- `01-02` target-trial components (L117–130); causal versus statistical estimand (L345–352).

## D. Order and coherence

- The case study uses sequential exchangeability, dynamic regimes and $Y^{\bar a}$ (L87–89, L192, L303–307) before 01-02 defines exchangeability, and L87 cites the optional short course as the source. Place it after 01-02, or defer the formalism to Part III.
- 01-01 runs g-computation (L126–142) and invokes the identification assumptions (L28, L108) before either is introduced.
- Part II spends five chapters on an `ever_haart` analysis that the book itself calls immortal-time biased, with dropouts counted as survivors (02-05 L112), straight after 01-04 teaches the repair. I stop trusting the numbers. Teach the estimators on a clean new-user baseline cohort.
- Positivity follows Advanced TMLE, though C-TMLE (02-05 L308–333) and the IPTW diagnostics depend on it. Better order: g-computation, IPTW, positivity, TMLE, Super Learner.
- 01-01 L86–98 tells me to drop the hazard ratio; Part II then analyzes binary `died` ignoring follow-up, and the censoring-aware replacement sits in Part VI, marked "in development" (03-11; 9,117 w). Nearly all my outcomes are censored, so a short risk-by-time-t section belongs in Part II.

## E. Inconsistencies and errors

1. Three identification assumptions (short-course L137; 01-01 L108; 02-02 L52) versus four (01-02 L303; 02-01 L30, "four conditions").
2. 01-04 L295, "A design table for the running case study", lists a 12-month washout, an active comparator and 24-month follow-up; the case-study protocol (L213–219) has seroconversion, never initiating and five years.
3. 02-03 L270, "The targeting step in the HAART example": the content is a simulation (L272).
4. 02-03 L585, "G-computation's interval contains the truth in none of the 500 replications": the interval uses `sd((Q1 - Q0) - psi_g)` (L528) as a standard error, while 02-01 L315 says plug-in g-computation has none.
5. Short-course L210, "Stabilized (Hajek)", and 03-02 L402 call unstabilized 1/ps weights stabilized; 02-02 L183 separates the two.
6. 02-05 L472 and L489 ("Addresses positivity problems? Yes") recommend C-TMLE for near-positivity; 03-02 L488 says to "address the positivity problem directly rather than to change estimators".
7. 02-05 L467, "Start with CV-TMLE as your default": every worked example uses non-cross-fit `tmle`; `tmle3` is never run and is missing from the install list (index.qmd L204).
8. Propensity-score bounds vary without explanation: none (02-03 L194), 0.01 (short-course L253; 02-04 L752), 0.025 (02-05 L164).
9. 01-02 L41, "In 2006, several observational studies…": unsourced. I believe it conflates two biases: implausible protection against "trauma" is the usual signature of healthy-adherer bias, not immortal time.
10. 01-01 L215, "the gap between the two estimates comes from the choice of estimand alone": a hazard ratio and a risk difference share no scale, and the models also differ in using follow-up time (L124). Heading L119, "Bias from model misspecification", covers this comparison; misspecification, promised at L11, is never shown.
11. 01-02 L66 says "seven steps… following @petersen2014causal", but the table (L70–76) gives that paper five steps. Verify against the source.
12. Notation: $Y^{\bar a}(\tau)$ and $Y^{d}(\tau)$ (case-study L192–195) versus $Y(a)$ everywhere else.

## F. Missing or unclear

1. Covariate balance (standardized differences, a weighted Table 1) is absent from the IPTW diagnostics (02-02 L299–319); it is first computed at 03-02 L320.
2. No bridge from what I run now (propensity matching, high-dimensional propensity scores, weighted Cox models) to TMLE. Matching appears only at 01-04 L55–57.
3. The effect in the treated is named as what matched designs deliver (01-04 L57) and as a positivity remedy (03-02 L609), but never estimated.
4. No executed package workflow for the recommended analysis: the recommended library (02-04 L885) is never run, the `tmle()` call in 02-04 (L853) is `eval: false`, and CV-TMLE exists only as a hand-written loop (02-05 L190–256).
5. Rare outcomes, the norm in drug safety: nothing on events needed, number of folds or library size.
6. Censoring in the point-treatment analyses: dropouts are counted as non-events (02-01 L45), and a censoring model first appears in a table at 02-04 L523.
7. Regulators: 01-02 L61 names FDA, EMA and NICE without citing guidance, and nothing shows protocol or analysis-plan wording for TMLE with Super Learner.
8. Undefined for this reader: "least-favorable parametric submodel", "Donsker class", "asymptotically linear" (02-05 L46–60; 02-03 L363, L426).
