# Reviewer: pharma trial biostatistician — Parts III, IV, V

Files are cited by numeric prefix (`03-05` = `03-05-advanced-diagnostics.qmd`). Word counts come from `inventory.md`.

## A. Chapter verdicts

| File | Verdict | Target words (now) | Reason |
|---|---|---|---|
| 03-07 | TRIM | 2,200 (3,025) | Explains the conditioning dilemma three times (L66, L160, L268), with 200 lines of figure code. |
| 03-09 | TRIM | 1,500 (1,875) | Repeats a bias demonstration (L143) and says nothing on dropout. |
| 03-09b | MOVE to appendix | 0 (1,764) | Already marked optional (L19); I would consult it, not read it in sequence. |
| 03-03b | SPLIT | 1,800 (4,851) | A niche adherence study is the main introduction to modified treatment policies, and it buries the intercurrent-event estimation (L587). |
| 03-05 | SPLIT | 3,500 (14,214) | Longest chapter, 90 minutes (L5), mostly Part II recap and unrun template code; I would stop reading here. |
| 03-05b | SPLIT | 4,000 (9,358) | The prespecification content I need (L651–678) sits among duplicated sections and three overlapping reporting lists. |
| 03-15 | KEEP | 2,300 (2,441) | Brief; covers registry covariates, not trial dropout (see F). |
| 03-08 | TRIM | 4,200 (5,712) | Answers whether the analysis can be prespecified; package internals (L101–126) belong in the vignette. |
| 05-01 | MERGE into Part III with the retained LMTP part of 03-03b | 2,500 (3,024) | It is the LMTP how-to, not a capstone: it uses nothing from Part IV. |

Assigned chapters total 46,264 words now and about 22,000 after.

## B. Section-level actions, largest saving first

1. **03-05 L360–815, Nuisance model diagnostics and covariate-selection callout (3,340 words).** MOVE TO APPENDIX. Restates 02-04 L584–653; six of eleven chunks are not run. Keep two sentences: report cross-validated risk and learner weights; check calibration on held-out predictions and weighted balance.
2. **03-03b L31–584, forgiveness material (3,360 words, 351 code lines).** MOVE TO ONLINE SUPPLEMENT. Keep the capped-shift fit and density-ratio check (L428–491) and one sentence on thin support for sustained extreme regimes (L359–374).
3. **03-05 L1068–1387, Estimator performance diagnostics and normality callout (2,215 words).** MOVE TO APPENDIX, except L1211 and L1371–1387. Monte Carlo evaluation (L1072) recurs at 03-05b L471 and 03-08 L361; the 03-08 copy runs and should survive.
4. **03-05 L157–330, Positivity and overlap (1,670 words).** CONDENSE to about 250 and link 03-02 L526–690, which has the same effective-sample-size, truncation and remedies material. Keep the clever-covariate check (L214–247).
5. **03-05b L815–999, Reporting recommendations, checklist, toolkit (1,680 words).** CONDENSE to the checklist (L946–982) and the template sentence (L942). L819, L844 and L946 list the same items, as does 03-05 L1641.
6. **03-05 L819–1064, EIF-based diagnostics (1,654 words).** CONDENSE to about 400. L823–841 and L1011–1064 duplicate 02-03 L359–470; the 02-03 copies survive.
7. **03-05 L1391–1637, Longitudinal diagnostics (1,413 words, 167 code lines, none run).** MOVE TO APPENDIX. Keep one paragraph on per-visit and cumulative density ratios, linked to 03-02 L735.
8. **03-05b L257–467, Sensitivity analysis frameworks (1,730 words).** MOVE L261–361 TO APPENDIX, with a one-sentence pointer. DELETE truncation (L363; repeats L189–220, 03-05 L283, 03-02 L526), library sensitivity (L411; 03-05 L452 survives) and L459 (repeats L49–56).
9. **03-05b L471–649, Simulation-based design diagnostics (1,300 words, 128 code lines not run).** CONDENSE to about 300 and point to 03-08 L361.
10. **03-05b L247–255 and L785–811 (about 650 words).** DELETE. Missing data belongs to 03-15; the cohort section computes an E-value for a supposed risk ratio (L797).
11. **03-07 L129–378, Why standard regression fails (640 words, 200 code lines).** CONDENSE to about 250 with one figure (L270).
12. **03-08 L101–126, What `cleanTMLE` does (555 words).** CONDENSE to about 150.
13. **03-03b L792–854, Principal stratum (379 words).** MOVE TO APPENDIX; L794 stays. Load the generator re-declared at L595–663 from 01-03.
14. **03-05 L1655–1706 and L1765–1856 (252 words, 130 code lines).** DELETE. The example reports mild weights for an exposure it calls immortal-time biased (L1657); the software block repeats the chapter.
15. **Duplicates.** Sequential double robustness is defined at 03-09 L112 and L217, 03-09b L301, 03-03b L383, 03-05 L1540 and 05-01 L415; keep 03-09 L112. The naive-regression bias demonstration runs at 03-07 L70, 03-09 L143 and 03-09b L216; keep 03-07.

## C. Must keep

- 03-03b L587–790: hypothetical, while-on-treatment and composite strategies estimated with one estimator and checked against truth. Make it its own short chapter.
- 03-05b L651–678 (what the SAP must fix), L686–694 and L752–767 (estimand versus estimator).
- 03-08 L213–269 and L325–436: the passing balance table, the support verdict, outcome-blind estimator selection.
- 03-05 L1211, L1371–1387 and L1641–1651; the rate condition at L835–841 or its 02-03 copy.
- 03-07 L396–428; 03-15 L64–178; 03-09b L199–213 and L301–315, in the appendix and linked from 03-09 L38.

## D. Order and coherence

- 05-01 does not run "the whole sequence" (03-08 L613; index L41): it has no lock, negative control, E-value, censoring or missing data. Meanwhile 03-03b L33 sends the reader four chapters ahead for "the full LMTP workflow". Suggested Part III: 03-07, 03-09, LMTP (05-01 plus retained 03-03b), intercurrent-event estimation.
- The shift function and density ratio are first defined in Part IV (03-05 L312, L1589–1591), after 03-03b L342 and L469 use them.
- Survival outcomes and competing events are used at 03-03b L231, L379 and L733; the time-to-event chapter is in Part VI, which index L70 calls reference.
- `lmtp_sdr` appears at 03-09 L112 before `lmtp` is introduced.
- 03-05 diagnoses Part II estimators yet follows Part III; its retained core belongs beside 03-02.
- The running cohort is used once in Parts III–V (03-05 L1655); the rest run about ten unrelated simulations. 05-01 L56 and 03-08 L132 say `haartdat` (31 deaths) cannot support the analysis.

## E. Inconsistencies and errors

1. The protocol contrast (00-case-study L215–219: CD4-below-350 rule versus never, five-year mortality) is never estimated. 03-07 L113 targets "virologic failure by 9 months"; 05-01 L36 compares the rule with observed practice in a three-visit simulation; 04-03 L96 says "every step used the same cohort".
2. 03-07 L394 says always-versus-never "is not the estimand the later chapters carry forward"; 03-09 L45 uses it.
3. Time index: 03-07 L120–121 and L404 put `L_t` before `A_t`; its graphs and simulation (L52, L77–78) have A1 → L1 → A2.
4. Potential-outcome notation changes: Y(a-bar) at 03-07 L384, E[Y(1,1)] at 03-09 L45, E[Y^(1,1)] at 03-09b L65.
5. 03-03b L564 defines the forgiveness curve conditional on the drug received, "not a comparison across drugs"; the oracle (L278–279) sets the drug for the whole population, and L40 and L522 read the gap as the drug contrast.
6. 03-03b L411–423 sets continuous adherence to exactly 0.70 (code not run). A point on a continuous dose-response curve has no finite density ratio, so influence-function inference does not apply as coded; L566 presents it as routine.
7. 03-05 L1219–1223 recommends a Q-Q plot and Shapiro-Wilk test of influence-curve values. Wald intervals do not require those values to be normal, and with a binary outcome they never are.
8. Bootstrap: 03-05 L1211 says investigate "instead of defaulting to the bootstrap"; 03-05 L1264, L1386 and 03-05b L766 ("Use bootstrap CI") default to it.
9. 03-05b L121–126 grades E-values ("Reasonably robust"); L1020 says "a scale, not a verdict".
10. Unsourced cut-offs given as rules: |ε| > 0.5 (03-05 L969), kurtosis 5 to 6 (L1221), variance over n − p (L1303), |H| > 50, 20%, weights above 1000 (03-05b L760–765).
11. 03-05 template code uses objects not yet created: `W3` (L392; data at L173–176), `tmle_fit` (L263), `Q_model` (L864).
12. 03-03b cites an unnamed "the study" (L37, L125, L379) and `functions/dgp.R` (L132).
13. 05-01 L290 says probabilities near 1 "do no harm", then L329 weights by 1/(1 − g); neither check uses the fitted density ratios, as 03-03b L488 does.
14. 03-08 L93 says machine learning "stays available under full prespecification"; the lock and candidates use only `SL.glm` and `SL.mean` (L300, L369), with verdicts from 20 to 30 replicates (L358, L379).

## F. Missing or unclear

1. No fit in Parts III–V includes a censoring node (03-07 L122 lists `C_t`, then drops it; 03-03b L665; 05-01 L51). Dropout is why I would use these estimators.
2. No comparison with MMRM or multiple imputation for a randomized trial with monotone dropout. 03-15 covers covariate missingness (L41, L78), with no missing-outcome or tipping-point analysis.
3. Nothing says which diagnostics still matter when treatment is randomized; trials appear once in 03-05 (L139).
4. Inference for the longitudinal estimators is asserted in the main text (03-09 L200); its conditions appear only at 03-09b L212. Three thresholds are compared without multiplicity adjustment (05-01 L392).
5. The trimmed-ATE population is defined by estimated propensity scores (03-08 L392; 03-05b L702); nothing says the target is sample-dependent.
6. 03-08 changes the estimand label and the estimator together (L215, L262), so it does not show what TMLE adds over a correctly labelled matched analysis.
7. 03-03b never states the shift-intervention estimand or its positivity condition formally (L342 is prose).
8. No worked prespecified Super Learner library with adaptive learners, folds and seed, though 03-05b L671 requires one in the SAP.
