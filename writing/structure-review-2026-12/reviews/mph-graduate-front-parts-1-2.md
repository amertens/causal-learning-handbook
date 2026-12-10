# Reviewer: recent epidemiology MPH graduate — front matter, Parts I and II

The assigned chapters total about 48,000 prose words; the targets below total about 25,000. Files are cited by prefix; L = source line.

## A. Chapter verdicts

| Chapter | Verdict | Target words | Reason; where I would stop |
|---|---|---|---|
| 00-short-course | MOVE to online supplement | 0 | It is the whole book in miniature; read in order, I meet the clever covariate, the influence curve and `lmtp` (L239–292, L473–552) before potential outcomes are explained (01-01 L100). Stop at L243. |
| 00-case-study | SPLIT | 1,600 | I need the data and the clinical question; the formal estimand and assumptions arrive too early. Stop at L192. |
| 01-01 | TRIM | 2,000 | Right level; one repeated section, one mislabeled section. No stop. |
| 01-02 | TRIM | 3,800 | Core chapter, padded by a roadmap-versions table, interference and clean-room material. Skim from L303. |
| 01-03 | SPLIT | 2,300 | The first simulation makes the point; the second is a wall of code. Stop at L212. |
| 01-04 | SPLIT | 2,300 | Design prose matches my training; the weighting code and time-grid section need methods not yet taught. Stop at L123. |
| 02-01 | TRIM | 2,200 | Followable throughout; the second half is six stacked callouts (L199–339). No stop. |
| 02-02 | TRIM | 2,200 | Stabilized-weight caveats and truncation run longer than their payoff. Skim from L178. |
| 02-03 | SPLIT | 3,000 | Theory vocabulary precedes the example; I would stop at L35–53 and never reach the by-hand steps (L170–266). |
| 02-04 | SPLIT | 2,600 | Header says 75 minutes (L8) and the chapter lists its own skippable parts (L29–38). Stop at L168. |
| 02-05 | MOVE to technical appendix | 0 | I cannot follow L46–60 (least-favorable submodel, Donsker class), and on the cohort every variant returns the same answer (L299, L395). |
| 03-02 | TRIM | 3,000 | Practical; overlaps 02-02 and uses effective sample size before explaining it. No stop. |

## B. Section-level actions (largest savings first)

1. **00-short-course**, whole chapter (L5), 4,536 words, 309 code lines: MOVE to supplement. Main text keeps the preface link.
2. **02-05**, whole chapter, 4,099/231: MOVE TO APPENDIX. Keep about 350 words in 02-04: with flexible learners, nuisance models are fit on held-out folds so intervals stay valid, plus one runnable call. A-TMLE (L398, 635 words): DELETE here; 03-06 L663 already covers it.
3. **01-03** "Estimands when treatment switching is informative" (L208), 1,302/177: MOVE TO APPENDIX beside its estimation half (03-03b L587). Keep: the strategies agree when nobody switches and diverge as switching grows.
4. **02-04**, four sections:
   - "Hand-coding Super Learner from scratch" (L168), 492/138: APPENDIX.
   - "Super Learner in the causal inference pipeline" (L654), 452/130: CONDENSE to about 120. It is the third by-hand TMLE (short course L245, 02-03 L180); run the `tmle()` call at L849 instead, which is `eval: false` (L854).
   - "The metalearner and its loss function" (L439–526), about 450: CONDENSE to the L516 table.
   - "Customizing the learner library" (L530), 252/49: APPENDIX. "Practical tips" (L905), 210: MERGE with L584.
5. **00-case-study** "The causal question", "The target trial", "Causal structure" (L184–311), 1,143: MERGE with 01-02 "Running example" (L391, 471), which restates them. One copy survives, in 01-02.
6. **02-03**, three sections:
   - "AIPW vs TMLE: A detailed comparison" and "Numerical side-by-side" (L416–501), 790: APPENDIX. Keep about 80 words: same large-sample behavior; TMLE stays between 0 and 1.
   - "Uses of the efficient influence function" (L45), 195: APPENDIX.
   - "When is EIF-based inference valid?" (L359), 398: CONDENSE to about 80.
7. **01-02**, four sections:
   - "Mapping to commonly cited roadmap formulations" (L64), 315: DELETE.
   - "Assumption 4" with "Direction of bias" (L303–323), 457: CONDENSE to about 80.
   - "Pre-specification and the clean-room workflow" (L383), 327: CONDENSE to about 80; 03-08 owns it.
   - "Simulation of immortal time bias" (L148), 91/38: DELETE; 01-04 L90 is the fuller copy.
8. **01-04** "Mapping continuous records onto a time grid" (L216), 638: MOVE to Part III. Keep: discretizing must not place a covariate measured after a treatment decision before it. Clone-censor-weight code (L123–171): fold or move; keep the prose and figure.
9. **02-02** "Stabilized weights" (L166), 410: CONDENSE to about 120. "The truncation trade-off" (L361, 266) and "Simulation: poor overlap" (L385, 281): MERGE with 03-02 L526.
10. **03-02**, three sections:
    - "Positivity with continuous or high-dimensional covariates" (L98), 306: CONDENSE to about 100.
    - "Positivity in the longitudinal setting" (L735), 212: MOVE to Part III.
    - "A reusable data-support report" (L306) and "Effective sample size" (L628): MERGE.
11. **02-01** "Relative risk and prevented fraction" with its callout (L136–168), 284: CONDENSE to about 60. **01-03** "Principal strata" (L492), 217: CONDENSE to about 60.
12. `sessionInfo()` dumps (02-03 L603, 02-04 L987, 03-02 L865): DELETE.

Duplicates, with the copy to keep:

- **Treatment-confounder feedback:** 00-case-study L37, L46, L83, L136, L301, L316; 01-01 L217; 01-02 L399; short course L363. Keep case study L37 and Part III.
- **Immortal-time caveat:** case study L143; 01-01 L70; short course L58; 02-02 L240; 02-05 L112. Keep the case-study copy.
- **Marginal versus conditional:** 01-01 L86; 02-01 L78, L132, L183, L352, L366. Keep 02-01 L183.
- **Overlap, weight and truncation diagnostics:** 02-02 L299–378; 03-02 L162–590; per the inventory also 03-05 L157 and L317, and 03-05b L363. Keep 03-02.

## C. Must keep

- **02-01:** the three steps with code (L63–134), especially L98.
- **02-03:** the "Influence functions" box (L57–64) with its numeric follow-up (L214); the by-hand steps (L170–266); the six-patient example (L447–460); the bias-and-coverage simulation (L505–585), the only place I see TMLE beat g-computation.
- **01-03:** the two analysts (L21), both tables (L39, L64), "Four estimands in one cohort" (L82–183) and the truncation-by-death simulation (L433–481).
- **01-02:** target trial checklist (L117–130) and bias list (L138–146).
- **01-04:** new-user, comparator and grace-period prose (L35–88) and the figure (L175).
- **02-04:** cross-validation box (L43), algorithm box (L87), recommended library (L881).
- **03-02:** structural versus practical (L112–149) and the remedies table (L601–613).
- **00-case-study:** variable dictionary (L66) and trajectories figure (L92).

## D. Order and coherence

- The case study precedes Part I but uses counterfactual notation, sequential exchangeability, dynamic regimes and per-protocol versus ITT (L87–89, L192, L220). Potential outcomes are introduced at 01-01 L100. Its only backward reference is to the optional short course (L87).
- 01-04 uses inverse probability of censoring weights (L86, L135–162), Super Learner (L213) and nuisance models (L278) before Part II.
- 02-03 shows `tmle()` only after the summary and quiz (L646), on simulated data. Part II never runs it on the cohort; only the short course does (L298). Better order: by-hand TMLE, influence-function box, coverage simulation, AIPW as a short aside, software.
- 01-01 "Failures of regression adjustment" opens with a misspecification callout (L116–122), but the section demonstrates hazard ratio versus risk difference. The misspecification failure promised at L11 is first shown at 02-01 L205.
- 03-02 computes and interprets effective sample size (L319, L340) before explaining it (L628).
- Part II follows a chapter on time zero with five chapters on an exposure the book calls immortal-time biased. Every estimator returns about −0.013 to −0.015 with an interval spanning zero (short course L195, L217, L270, L292; values from the rendered `docs/00-short-course.html`), so the cohort never shows why TMLE is worth the effort.

## E. Inconsistencies and errors

- **Number of identification assumptions:** "three assumptions" (short course L137), "Three identification assumptions" (01-01 L108), three in 02-02 L52 and case study L303; "four conditions", adding no interference, in 01-02 L405 and 02-01 L30.
- **Design table:** 01-04 L295 "A design table for the running case study" lists a 12-month washout, active comparator, 6-month grace period and 24-month follow-up (L287–293). The case study has time zero at seroconversion, a never-initiate comparator and a five-year outcome (00-case-study L211–219).
- **Heading:** 02-03 L270 "The targeting step in the HAART example" is a simulation (L272).
- **Weights:** "Stabilized (Hajek)" is one thing in short course L210 and 03-02 L402; 02-02 L183 treats them as different. 02-02 also says stabilized weights are "often preferred" (L441, L466) and that results "come out the same either way" (L178).
- **Default estimator:** 02-05 L467 "Start with CV-TMLE as your default"; every worked analysis uses `tmle()`, which "does not cross-fit the propensity score" (02-03 L363).
- **Missing derivation:** 02-05 L46 says 02-03 "derives" the least-favorable direction; the term does not appear in 02-03.
- **IPTW standard errors:** 02-01 L338 says IPTW gives "analytic standard errors"; 02-02 L250 says "use the bootstrap" for the risk difference.
- **Notation:** $Y^{\bar a}(\tau)$, $Y^{d}$ (case study L192–195) versus $Y(a)$ elsewhere; "efficient influence curve" (short course L275) versus EIF (02-03 L35).
- **Propensity bounds:** 0.01 (short course L253; 02-04 L752), 0.025 (02-05 L164), none (02-03 L194).
- **Outcome model:** 03-02 L432 fits g-computation with `lm()` on a binary outcome without comment; 02-01 teaches logistic.
- **G-estimation:** short course L25 lists it; 03-07 L428 says it is not covered.
- **Citation key:** `hernan2020whatif` (case study L260, L336) versus `hernan2025whatif` elsewhere.

## F. Missing or unclear

1. "Estimand" is used from 00-case-study L14 and 01-01 L15; its first plain definition outside the short course is 01-03 L37.
2. Why g-computation with Super Learner (02-01 L281–308) is not enough. The only answer is one sentence at 02-03 L233.
3. A runnable cross-fitted TMLE call. 02-05 L301 says `tmle3` "does the cross-fitting for you"; no such call appears in Parts I–II.
4. One page saying which estimator a beginner should use by default. The only decision guides compare AIPW with TMLE (02-03 L462) and the TMLE variants (02-05 L465).
5. A point-treatment example with treatment fixed at baseline, so Part II estimates can be interpreted.
6. Terms I did not follow: "semiparametrically efficient", "regular asymptotically linear", "$\sqrt{n}$-consistent" (02-03 L31, L77–79); "almost surely", "strong positivity" (03-02 L100–102); "Horvitz-Thompson", "Hajek", "marginal structural model" (02-02 L67, L182–183).
7. 01-02 L19 lists overlap plots as a learning objective; the chapter shows none.
