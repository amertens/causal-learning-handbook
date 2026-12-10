# Reviewer: pharma trial biostatistician — front matter, Parts I and II

Line numbers are source lines. The twelve assigned chapters hold 48,038 prose words; the targets below total about 24,400.

## A. Chapter verdicts

- `00-short-course.qmd`: MOVE to the online workshop (`index.qmd` L16–21); 0 words. It runs g-computation, IPTW and by-hand TMLE on the same cohort before Part II teaches them.
- `00-case-study.qmd`: SPLIT; 1,500. The target trial, DAGs and identification (L184–311) use concepts Part I has not yet defined.
- `01-01-regression-vs-causal.qmd`: TRIM; 1,600. Non-collapsibility, which I know, is stated at L93, L215, L234 and L242.
- `01-02-causal-roadmap.qmd`: TRIM; 3,500. Core, but carries a formulation table, interference detail and a second copy of the case study.
- `01-03-specifying-the-estimand.qmd`: SPLIT; 2,600. Closest to my own work; two simulations make one point.
- `01-04-design-and-time-zero.qmd`: SPLIT; 2,000. Registry-specific, and the clone-censor-weight code needs weighting before it is taught.
- `02-01-gcomputation.qmd`: TRIM; 1,800. This is standardization, which I already use; twelve callouts interrupt it.
- `02-02-iptw.qmd`: TRIM; 2,000. Stabilization and truncation detail exceed what a point treatment needs.
- `02-03-doubly-robust-tmle.qmd`: TRIM; 3,200. The chapter I came for; AIPW versus TMLE is argued five times.
- `02-04-superlearner.qmd`: SPLIT; 2,200. Its own note (L29–38) says half can be skipped.
- `02-05-advanced-tmle.qmd`: SPLIT; 1,200, CV-TMLE only. C-TMLE goes to an appendix and A-TMLE to the hybrid chapter.
- `03-02-positivity-overlap.qmd`: TRIM; 2,800, placed after IPTW. Positivity is also taught in at least five other chapters.

## B. Section-level actions, largest saving first

1. `02-04` L168–373 hand-coded Super Learner (492 words, 138 code lines), L439–526 metalearner and loss functions (453), L530–611 custom learners and screening (376): MOVE TO APPENDIX. Keep: weights come from out-of-fold loss; use the log-likelihood metalearner for binary nuisance models.
2. `02-03` AIPW versus TMLE at L29–54, L158–166, L416–469, L592–598 and L624–642 (about 1,600 words): CONDENSE to one 350-word section around the L435 table. `02-05` L149–184 repeats it: DELETE.
3. `01-03` L208–430 treatment switching (1,302 words, 177 code): MOVE TO APPENDIX with its estimation half, `03-03b` L587 (1,326 words, 207 code). Keep the strategy-versus-usual-Cox-analysis table and L385 in about 250 words.
4. `02-05` L304–395 C-TMLE (734): MOVE TO APPENDIX; its example shows no difference (L395). Keep one sentence. L398–459 A-TMLE (635, pseudocode not run): MERGE into `03-06` L663, which survives; L400 says it belongs there.
5. `01-02`: L64–81 formulation table (315) DELETE; L303–323 interference (457) CONDENSE to 80; L418–467 six questions (782) CONDENSE to three; L391–416 running example (471) MERGE with `00-case-study` L184–311 (1,143), one copy, placed inside the roadmap steps; L148–193 immortal-time simulation DELETE, `01-04` L90 survives.
6. `02-04` L654–846 by-hand TMLE with Super Learner (536 words, 130 code): DELETE; it is the third by-hand TMLE (`02-03` L170–393, short course L239–292). Keep the `tmle()` call at L849.
7. `01-04` L90–213 clone-censor-weight simulation (467 words, 99 code): MOVE TO APPENDIX; L86–88 stays. L216–278 time grid (638): MOVE to Part III, where node order is first needed.
8. `02-02` L335–432 truncation and overlap simulation (590): MERGE into `03-02` L526–590, which survives; further copies sit at `03-05` L283 and `03-05b` L363. L166–217 stabilized weights (410): CONDENSE to 100; L178 concedes they change nothing here.
9. `03-02`: L352–489 estimator effects (609) CONDENSE to 250; L628–690 effective sample size (326) MERGE into L306–348; L694–731 DELETE, the fourth HAART overlap plot (short course L222 and L558, `02-02` L115); L735–762 MOVE to Part III. `03-05` L157–331 (about 1,670) repeats this chapter; `03-02` survives.
10. `02-01` L136–168 prevented and attributable fractions (284): DELETE. Marginal versus conditional at L78, L184, L352, L366, `01-01` L86–98 and L242, `01-02` L256–260: keep `01-01` L86–98.
11. Immortal-time caveat at short course L58, `00-case-study` L143, `01-01` L70, `02-02` L240, `02-05` L112: keep `00-case-study` L143, one-line pointers elsewhere.
12. `00-case-study` L319–329 other questions (270): CONDENSE to 80.

## C. Must keep

- `01-03` L35–79 (attributes, strategies, censoring note) and L433–498 (truncation by death, principal strata).
- `01-02` L383–389, prespecification.
- `02-03` L170–266 by-hand targeting, L340–366 conditions for valid inference, L505–585 coverage simulation.
- `02-05` L66–106, cross-fitting and what it does not repair.
- `02-04` L87–100 algorithm, L881–917 library and tips.
- `03-06` L821–828 and L872 (allocation probability known in a trial): too late in the book for me; see F1.

## D. Order and coherence

- `00-case-study` precedes Part I but uses sequential exchangeability (L87, defined by reference to the short course), dynamic regimes (L192), per-protocol analysis (L220), the g-formula (L260) and three longitudinal assumptions (L303–307).
- `01-04` L86 and L213 use censoring weights, positivity and Super Learner before `02-02`, `03-02` and `02-04`.
- `02-01` L277–306 runs Super Learner, and `02-03` L166 and L363 invoke CV-TMLE, cross-fitting and the Donsker condition, before `02-04` and `02-05`.
- `02-05` L304–333 motivates C-TMLE by positivity before `03-02`; `index.qmd` L38 itself calls positivity a precondition.
- Better Part II order: g-computation, IPTW, positivity, TMLE (AIPW as a contrast), Super Learner, inference with machine learning (CV-TMLE).
- Every Part II chapter analyses a dataset the book calls biased by construction (B11). A randomized or clean new-user example would remove the caveats and supply the missing trial case.
- `index.qmd` L70 sends newcomers through Parts I–V; the chapters a trial statistician needs (time-to-event, hybrid designs) are labelled reference and "in development" (L152–155).
- Stale links: `01-04` L338 puts positivity straight after g-computation; `03-02` L855–860 skips the L-TMLE chapters.

## E. Inconsistencies and errors

1. `index.qmd` L13 "pharmacoepidemiology and clinical trial analysis" versus L27 "causal analysis on observational health data"; `02-03` and `02-04` never mention a trial.
2. Short course L210 "Stabilized (Hajek) IPTW estimate" with weights `1/ps`, and `03-02` L402 "Hajek / stabilized style"; `02-02` L183 and L248 treat these as different things.
3. `02-01` L338 "IPTW and especially TMLE, give analytic standard errors" versus `02-02` L250 "use the bootstrap for that".
4. `02-03` L528 takes `(Q1 - Q0) - psi_g` as g-computation's influence function; that ignores estimation of the outcome model, and `02-01` L315 says the plug-in has no standard error.
5. `02-03` L585 "The efficient influence function is what made the interval valid", in a simulation with a misspecified outcome model, versus L361 "the EIF-based standard error can be too large or too small". Caption L558 "TMLE's coverage is closest to nominal": rendered 96.2% versus AIPW's 97.4% over 500 replications (L543) is within Monte Carlo error.
6. `01-03` L78 defines while-on-treatment as "deaths per person-year on the drug"; L283 defines it as "the risk of an event by month 12 that occurs before any switch".
7. `01-03` L181 calls the hypothetical estimand "the least useful number for a formulary decision", yet L44 gives the book's primary estimand the hypothetical strategy. L183 "A regulator reviewing a safety signal wants the treatment-policy number" is contestable: safety analyses are conventionally on-treatment, since treatment-policy follow-up dilutes harm.
8. `01-02` L373 lists outcome-blind simulation as a sensitivity-analysis tool; L364–366 define sensitivity analysis as addressing untestable causal assumptions.
9. `01-04` L295 "A design table for the running case study": its rows (active comparator, six-month grace period, 24-month follow-up) do not match `00-case-study` L211–220.
10. `03-02` L183 (code comment) puts the gap at age over 75 with high severity; L216–219 at 66 to 75. Rendered output: 70 of 2,000 treated, and the over-75 stratum treated more often (1/81) than the 66-to-75 stratum (0/197), so the example shows rare treatment, not a designed gap. L354 promises three estimators against the truth; TMLE is never estimated (L453–482).
11. `02-05` L23 "guaranteeing no harm" and L474 "no-harm guarantee" drop the asymptotic qualifier of L412 and L417; finite-sample type I error is not discussed.
12. Propensity bounds vary unexplained: 0.01 (short course L253, `02-04` L752), 0.025 (`02-05` L164), none (`02-03` L194). One fluctuation parameter (`02-03` L238) versus two (`02-05` L240).
13. Minor: `02-03` L270 "The targeting step in the HAART example" heads a simulation; `hernan2020whatif` (`00-case-study` L260) versus `hernan2025whatif` (`01-01` L102); leftover comment "the original broken example" (short course L531); `sessionInfo()` printed mid-chapter (`02-03` L603).

## F. Missing or unclear

1. What TMLE does in a randomized trial: allocation probability known, consistency whatever the outcome model, precision gain, relation to ANCOVA and to standardization under the FDA 2023 guidance. Present only at `03-06` L872 and in a reference line at `02-05` L539.
2. No simulation shows that TMLE with Super Learner reaches nominal coverage, with or without cross-fitting. The one coverage simulation uses GLMs (`02-03` L518–522); the CV-TMLE demonstration uses glm, glmnet and the mean (`02-05` L130), so it cannot show a difference.
3. What to lock in a SAP: library, folds, metalearner, seed, propensity bounds, variance estimator, cross-fitting. `01-02` L387 says only "nuisance learners". `02-04` L16 promises library choice by sample size; only n > 10,000 is covered (L898).
4. `02-01` L281–338 never says that plug-in g-computation with Super Learner has no valid standard error; "plug-in bias" is first named at `02-05` L46.
5. Continuous outcomes in TMLE: `02-03` L658 uses one without explaining how the logistic fluctuation applies.
6. No bridge from the estimators I use for these strategies (MMRM under missing at random, reference-based imputation) to g-methods; neither term appears in any chapter.
7. Censoring: Part II counts dropouts as survivors (`02-01` L45, `02-05` L112); time-to-event waits until Part VI.
8. `index.qmd` L31–70 offers no reading path for a trial statistician.
