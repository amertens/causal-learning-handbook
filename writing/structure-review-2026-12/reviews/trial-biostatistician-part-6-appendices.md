# Reviewer: pharma trial biostatistician — Part VI, Synthesis, Appendices

Citations are `file:Lline`, with chapters shortened to their number prefix (03-11 = `03-11-time-to-event-competing-risks.qmd`). Word counts come from the inventory.

## A. Chapter verdicts

| Chapter | Verdict | Target words (now) | Reason |
|---|---|---|---|
| 03-04-effect-modification.qmd | SPLIT | 2,800 (5,240) | I need prespecified-subgroup TMLE and multiplicity; the discovery tools cannot be defended as confirmatory. |
| 03-04b-interactions-rwe.qmd | MERGE into 03-04 as one section, rest to supplement | 900 (6,593) | Comorbidity and co-medication screens are a pharmacoepidemiology niche; factorial trials, my only use, are never mentioned. |
| 03-04c-optimal-treatment-regimes.qmd | MOVE to supplement | 0 (2,911) | No confirmatory use, and its own example cannot beat treat-all (L164). |
| 03-11-time-to-event-competing-risks.qmd | SPLIT | 4,000 (9,117) | My primary endpoint type and the chapter I would open first, but one point is made nine times and the estimator is prototyped in three languages. |
| 03-06-rwd-meets-rct-hybrid-designs.qmd | SPLIT | 4,500, plus a separate 1,200-word transportability chapter (9,556) | What I came for, but it holds three topics and repeats its overlap diagnostic five times. |
| 03-14-identification-beyond-exchangeability.qmd | TRIM | 1,800 (2,734) | Instruments and negative controls matter to me; the proximal section ends in "not yet" (L126). |
| 04-03-case-study-synthesis.qmd | MERGE into 05-01 as its closing section | 600 (1,311) | It reports no estimates and repeats Part III. |
| glossary.qmd | KEEP, absorbing the 03-11 glossary | 2,300 (2,139) | Reference I would use. |
| notation.qmd | TRIM | 1,000 (1,283) | Two tables duplicate the glossary. |
| anotated_bibliography.Rmd, other_resources.Rmd | MERGE into one page | 600 (1,184) | Chapters already carry annotated sources. |

## B. Section-level actions, largest saving first

1. **03-04b, whole chapter (6,593).**
   - Keep inside 03-04: estimand and toy example (L62-80, L106-122), joint identification and positivity (L169-200), worked example (L271-378).
   - MOVE TO SUPPLEMENT: design challenges L153-167 (482), scale L242-267 (685), C-TMLE L403 (124), checklists and pitfalls L414-448 (488), software L452 (283), practical checklist L469 (203; repeats L414, L437, L526).
   - DELETE time-varying interactions L488-520 (499); L494 concedes it is effect modification.
   - Stays: "Two manipulable exposures need four counterfactual means and joint positivity."
2. **03-04c, whole chapter (2,911).** MOVE TO SUPPLEMENT. Stays: the bridge paragraph at 03-04:L515 (78).
3. **03-11 concept sections L28-126, L128-203, L251-308 (2,671).** CONDENSE to 1,300.
   - The one-minus-Kaplan-Meier point recurs at L48, L57, L191, L313, L321, L1166, L1379, L1400, L1508.
   - The hazard-ratio critique (L96-125, 276) duplicates 01-01:L93, 01-02:L258 and 01-03:L53; CONDENSE to 60 words.
   - DELETE the roadmap re-listing (L207-215).
   - CONDENSE L1396-1476 (897) to 350.
   - MERGE the chapter glossary (L1514, 360) into glossary.qmd.
4. **03-11 L767-1006, ART worked example (667 words, 185 code lines).** DELETE.
   - It carries immortal time bias (L769), shows dropout as a competing event against the chapter's own table (L846, L139), and runs two packages for one number.
   - The heart-failure example (L1009) suffices.
   - DELETE with it the diagnostics at L1291-1375 (160 words, 62 code lines); the caption (L1299) says the plot shows only attrition.
5. **03-11 L409-731, influence function, pseudo-code, R, Python and Julia prototypes (617 words, 243 code lines).**
   - DELETE Python and Julia (L581-731).
   - MOVE the derivation and R sketch TO APPENDIX; the sketch calls undefined helpers (L509). The unrendered `03-11b-continuous-time-tmle-concrete.qmd` could host it.
   - Stays: "TMLE updates both cause-specific hazards so the plug-in cumulative incidence solves the influence-function equation."
6. **03-04 L268-353, treatment-effect variable importance (698 words, 40 unrun code lines).** MOVE TO SUPPLEMENT; two sentences stay.
   - DELETE L357-380 (150), L384 (165), L404-429 (174, unrun).
   - CONDENSE causal forests L185-264 (694) to 300; the example fails to recover its simulated effect (L264).
7. **A-TMLE is taught twice:** 02-05:L398-459 and 03-06:L663-789. The 03-06 copy survives; 02-05 keeps a two-sentence pointer.
8. **03-06 L1108-1290, applied example (571 words, 128 code lines).** DELETE. Its pooled analyses are the naive pooling that L477 warns against.
9. **03-06 overlap diagnostics** at L283-400 (99 code lines), L1146, L1191, L1300, L1332: keep one figure.
   - DELETE transport pseudo-code L249-281 (targeting step unimplemented) and L466-473 (164; repeats L140, L793).
   - CONDENSE L1294-1374 (538) to 200.
   - ES-CV-TMLE L569-648 repeats one 30-line call; write it once.
10. **03-06 L960-1059, one simulated trial (480 words, 80 code lines).** MOVE TO APPENDIX. Stays: the repeated-trials table (L1061-1104).
11. **04-03 L41-67 (438).** DELETE; duplicates 03-07:L129 and L416.
12. **03-14 L114-126, proximal inference (420).** CONDENSE to 120. The bounds paragraph (L140) duplicates 03-05b:L311.
13. **notation.qmd L80-103 (260).** DELETE; duplicates glossary.qmd:L60-116.

## C. Must keep

- 03-06:L832-884 and L1061-1104: the three uses of a twin and the repeated-trial results. L872 is the only place I found the statement that TMLE in a randomized trial with known allocation is consistent whatever the outcome model.
- 03-06:L130-140 (fusion assumptions), L487-518 (bias decomposition), L532 (coverage caveat), L793-828, L1378-1392 (regulatory expectations).
- 03-11:L66-78, L217-227 (three SUSTAIN-6 analyses), L230-248 (E9(R1) strategies mapped to censoring), L282-292, L764, L1083-1166, L1425-1440 (wording for regulatory documents).
- 03-04:L106-117, L123-173, L393-400.
- 03-14:L47-100.

## D. Order and coherence

- 03-11 sits in the Part VI that index.qmd:L70 says to "treat as a reference", although mortality is the running outcome. Its opening (L25) refers to "the longitudinal methods from the preceding chapters" but it follows optimal regimes. Move it after Part III.
- Digital twins (03-06:L832) is covariate adjustment within a trial. It belongs beside 02-03 as a "TMLE in randomized trials" section.
- "What comes next" points backward: 03-04:L563 and 03-04b:L538 to diagnostics (Part IV); 03-04c:L292 to @sec-applied-lmtp (Part V).
- The synthesis follows Part VI but covers Parts I to IV only (04-03:L27-96).
- 03-14 addresses the same failure as sensitivity analysis and refers the reader there (L140); negative controls are split between 03-05 and 03-14:L104. Place it in Part IV.
- Marginal structural models are invoked at 03-04:L181 and 03-04b:L518, but the inventory shows no section teaching them.
- 03-04b:L337 depends on `ltmle`, though index.qmd:L50 says Part VI chapters stand alone.

## E. Inconsistencies and errors

1. **Synthesis.**
   - 03-14:L188 promises "every estimate the handbook produced side by side"; 04-03 has none (its table, L80-88, is Yes/No).
   - 04-03:L35 states the contrast as against "never initiating"; 05-01:L222 estimates "relative to observed practice".
   - 04-03:L37 says "each used Super Learner"; 02-02:L93 uses logistic regression.
2. **A-TMLE.**
   - 02-05:L412 "Guarantee no harm" against 03-06:L685 "estimates a projection of the target, not the target itself".
   - 03-06:L497 averages over "the broader covariate distribution"; L473 calls the target the "trial-population ATE".
3. 03-06:L1110 says the methods were described "without running either one"; ES-CV-TMLE runs at L569-648, yet the prose reports only "we expect" (L614, L650). A-TMLE is never run (L691).
4. 03-06:L872 has an unresolved placeholder: "[cite: EMA CHMP 2022 qualification opinion for PROCOVA]".
5. **03-06 targets and notation.**
   - PATE is unconditional at L155, but the inverse odds weights (L213) and L232 target the S=0 population.
   - Potential outcomes are written four ways: Y_a (L132), Y^{a=1} (L151), Y^a (L189), Y(a) (L838).
   - notation.qmd:L12 documents such clashes instead of removing them.
6. The roadmap steps at 03-11:L209-215 differ from 01-02:L66 and glossary.qmd:L24.
7. Effective-sample-size rules: 03-11:L1342-1343 give "ESS < 50" and "10%"; 03-02:L678-679 give 50% and 20%.
8. 03-11:L386 "without sacrificing valid inference" is unconditional; L746 and 03-04:L37 require cross-fitting.
9. 03-11:L1279 "conservative (ignores covariance)" is unsupported; `tmle_fit$var` (L1270) holds the covariance. 03-04b:L359 combines influence curves correctly.
10. The "censoring model" at 03-11:L1355 codes every non-death, including end of study, as censored.
11. **Software.** other_resources.Rmd:L48 says `survtmle` and `concrete` are archived from CRAN; 03-11:L326 calls them "Best advanced choice". index.qmd:L189-217 omits them, and also `grf`, `policytree`, `EScvtmle`, `earth`.
12. 03-04b breaks its own rule (L53 "do not call the estimand a causal interaction") at L56, L153 "comorbidity-by-treatment" and L189 "frailty-by-treatment interaction".
13. 03-04:L168 drops continuous age from W inside the age<75 subgroup; L487 keeps CD4 inside CD4 strata.

## F. Missing or unclear

1. TMLE in a plain randomized trial.
   - 02-03 never mentions randomization.
   - book.bib lacks the FDA 2023 covariate-adjustment guidance.
   - index.qmd:L13 promises "clinical trial analysis"; L27 says "observational health data".
2. Type I error and coverage of ES-CV-TMLE and A-TMLE under borrowing, and what to fix in a SAP (library, folds, seed, negative control). 03-06:L532 is the only caveat.
3. RMST is defined (03-11:L90) and never estimated; there is no randomized survival example.
4. No interval for a difference between subgroup effects: 03-04:L125 names the contrast, but L154-165 and L483-497 estimate strata separately. Scale dependence appears only in the takeaways (L511).
5. 03-14:L73 omits randomization as the instrument for non-adherence and the link to principal strata (01-03:L492).
6. The glossary lacks cumulative incidence, RMST, SATE/PATE, LATE, PROCOVA, ES-CV-TMLE and A-TMLE.
7. `lmtp` survival (other_resources.Rmd:L42), the book's main package, is never shown in 03-11.
