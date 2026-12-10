# Reviewer: recent epidemiology MPH graduate — Part VI, Synthesis, Appendices

Abbreviations: EM = `03-04-effect-modification.qmd`; INT = `03-04b-interactions-rwe.qmd`; OTR = `03-04c-optimal-treatment-regimes.qmd`; TTE = `03-11-time-to-event-competing-risks.qmd`; HYB = `03-06-rwd-meets-rct-hybrid-designs.qmd`; IDB = `03-14-identification-beyond-exchangeability.qmd`; SYN = `04-03-case-study-synthesis.qmd`. Other chapters are cited by filename prefix (01-01, 02-05, 03-05b). Word counts come from `inventory.md`.

## A. Chapter verdicts

| Chapter (words now) | Verdict | Target | Reason | Where I stopped |
|---|---|---|---|---|
| EM (5,240) | SPLIT | 3,000 | I need subgroup TMLE and the per-stratum positivity check; te-VIM and forest theory are beyond me. | L276, skimming from L197 |
| INT (6,593) | TRIM | 3,000 | Estimand, toy example and worked example read well; the rest is checklists and package tables. | L403 |
| OTR (2,911) | KEEP | 2,700 | Right length, one clear lesson. | Did not stop |
| TTE (9,117) | SPLIT, move earlier | 4,000 | Survival outcomes are my daily work, but the estimand choice is re-explained eight times and the TMLE section is a wall of notation. | L409, skimming from L205 |
| HYB (9,556) | SPLIT | 3,000 | Transportability is useful; ES-CV-TMLE, A-TMLE and digital twins are research-level. | L130, finally L487 |
| IDB (2,734) | TRIM | 2,300 | Readable except the proximal section. | Skimmed L118-124 |
| SYN (1,311) | KEEP, move after Part V | 1,300 | It closes Parts I-V, not Part VI. | Did not stop |
| `glossary.qmd` (2,139) | KEEP | 2,300 | Needed; should absorb TTE's glossary. | |
| `notation.qmd` (1,283) | KEEP | 1,283 | Needed. | |
| `anotated_bibliography.Rmd` (360) | MERGE into `other_resources.Rmd` | 0 | Unfinished (L10-13); overlaps `other_resources.Rmd` L12-16. | |
| `other_resources.Rmd` (824) | KEEP | 900 | Fine as an appendix. | |

Part VI falls from 36,151 to about 18,000 words.

## B. Section-level actions (biggest savings first)

1. HYB L832 digital twins, 2,421 words, 165 code lines: MOVE TO APPENDIX. Stays: external data can enter as a prediction used as a covariate in the trial's own analysis; randomization still identifies the effect, so a poor prediction costs precision, not bias.
2. TTE estimand-choice material, about 2,200 words: L205 (162), L218 (157), L251 (374), L282 (222), L311 (364), L1396 (250), L1413-L1466 (647). CONDENSE to about 500. Keep table L70-76 and checklist L1466; DELETE L205-227, L282-302, L317-353, L1396-1410; separable effects (L277) become one sentence. The same decision is presented eight times.
3. HYB L487-L818 (bias formulas, ES-CV-TMLE 698, A-TMLE 603, "When to use which" 315; 138 code lines): MOVE TO APPENDIX. Stays: scenario L479-485, plus one sentence: one estimator decides by cross-validation whether to pool, the other pools and subtracts an estimated bias.
4. TTE L391-L747 (influence functions, pseudo-code, prototype, variance; about 760 words): MOVE TO APPENDIX. Python L581 and Julia L657 (132 code lines): DELETE; all three prototypes call helper functions that are not supplied (L509-516). Stays: L380-389 and the `survtmle` call L476.
5. INT lists L192 (172), L414 (262), L437 (226), L469 (203), L524 (85): CONDENSE to one checklist, about 250 words (table L469).
6. EM L268 te-VIM, 698 words, 40 code lines not run: MOVE TO APPENDIX. Stays: a TMLE-based importance measure can rank candidate modifiers with confidence intervals, for exploration.
7. TTE L767 ART example, 667 words, 185 code lines: DELETE; the heart-failure example (L1009) covers it. It carries immortal time bias (L769) and treats dropout as a competing event it then disowns (L846). The `concrete` run (L953) can go to the unlisted `03-11b-continuous-time-tmle-concrete.qmd`.
8. HYB L1108 applied example, 571 words, 128 code lines: DELETE. No unmeasured confounding is simulated, so the danger is never shown; overlap is plotted four times (L291, L1150, L1196, L1304).
9. INT L488 time-varying interactions, 499 words: DELETE; L494: "Strictly, that is effect modification".
10. Duplicate: A-TMLE at `02-05-advanced-tmle.qmd` L398 (635 words) and HYB L663. Keep the HYB copy (appendix); pointer in 02-05.
11. INT L242 scale section, 685 words: CONDENSE to 250; repeats L56 and table L130-138.
12. HYB L108-140 (474): CONDENSE to 200. L236-281 unimplemented pseudocode: DELETE. L1294-L1392 (about 720): CONDENSE to 250.
13. EM L384 (165), L404 (174), L357 (150): DELETE; "use all three tools" is already at L348, L429, L557. EM L185-197 (418): CONDENSE to 150.
14. TTE L1289 diagnostics, 384 words, 62 code lines: CONDENSE to 120; its weights "do not change over time" (L1299), so it shows nothing about instability.
15. Duplicate: TTE L97-125 is the fourth explanation of non-collapsibility (01-01 L93, 01-02 L258, 02-01 L188). Move the numeric demo L110-125 to 01-01; pointer stays.
16. Duplicate: effect modification versus interaction at EM L17 (179), EM L125, INT L52 (392), INT L159, INT L399. Keep EM L17.
17. IDB L114 proximal (420) to 150; L104 negative controls (292) to 150, third treatment after 03-05 L102 and 03-05b L222; L130 (323) to 150.
18. TTE L1514 glossary (360): MERGE into `glossary.qmd`. INT L452 software (283): CONDENSE to 60.

## C. Must keep

- INT: toy example L105-122; why a product term is not the estimand L124-128; two-layer worked example L271-378.
- EM: CATE callout L64-86; prespecification rule L117; per-stratum positivity check L433-472.
- OTR: rule, value and estimator separated L54; in-sample versus held-out value L184-230.
- TTE: opening examples L30-64; table of five things called censoring L130-146; Aalen-Johansen in words L194; three-estimands example L1083-1166; by-hand recipe L1196-1203; weight arithmetic L367; methods-text template L1425-1440.
- HYB: external-control cautions L74-87; SATE versus PATE L146-160 with example L404-464.
- IDB: instrument section and simulation L49-100; influenza example L108; two-angles analogy L120.
- SYN L43-50; all of `notation.qmd`.

## D. Order and coherence

1. SYN sits after Part VI, but `index.qmd` L70 tells new readers to read Parts I-V and treat Part VI as reference. SYN closes Parts I-V (L27-50). Move it to follow `05-01-applied-lmtp-workflow.qmd`, whose L418-428 starts the same summary.
2. TTE was written to follow Part III: L25 says "The longitudinal methods from the preceding chapters", but the preceding chapters are EM, INT and OTR. Time-to-event outcomes are core for this audience. Move the trimmed chapter to the end of Part III.
3. OTR builds on EM (`index.qmd` L50), but INT sits between them. Order: EM, OTR, INT.
4. "What comes next" points backward: EM L563 and INT L538 to diagnostics (Part IV), OTR L292 to Part V.
5. IDB answers the question the sensitivity chapter raises and would fit after `03-05b-sensitivity-analysis.qmd`.

## E. Inconsistencies and errors

1. IDB L188 says SYN sets "every estimate the handbook produced side by side". SYN has no estimates, only a yes/no table (L80-88), yet L96 says each solution was "shown in an estimate".
2. HYB L1110: "without running either one on data". ES-CV-TMLE is run on data at L569-648.
3. HYB L872: unresolved placeholder "[cite: EMA CHMP 2022 qualification opinion for PROCOVA]".
4. Roadmap: 01-02 L66 "seven steps (question, model, estimand, identification, estimation, sensitivity analysis, interpretation)". TTE L209-215 lists a different seven (adds "Statistical estimand", drops interpretation); TTE L82 says "three steps".
5. Horizon: `00-case-study.qmd` L219 "five-year (day-1825)"; TTE L769 "death by 2,000 days".
6. Effective sample size: 03-02 L675 "There is no universal cutoff", flags at 50% and 20%. TTE L1342-1343: "ESS < 50 ... results are unreliable" and "below 10%".
7. ES-CV-TMLE: 02-05 L422 decides "whether to add external data ... and how much"; HYB L532 "whether the external data enter the analysis at all".
8. HYB target population: L497 "marginalizes over the broader covariate distribution"; L473 "trial-population ATE". PATE at L155 is unconditional, but L232 averages over S = 0 only. I could not reconcile these.
9. `other_resources.Rmd` L48: `survtmle` and `concrete` are "archived from CRAN"; TTE L326 calls them the "Best advanced choice" with no install note. The install list (`index.qmd` L193-209) omits grf, policytree, survtmle, concrete, EScvtmle and earth.

## F. Missing or unclear

1. EM never shows effect modification being found: the subgroup data are null by construction (L138), the forest "does not clearly recover the simulated heterogeneity" (L264), and L408 and L476 are not run.
2. SYN gives no estimate of the protocol's effect; L39 says the point-treatment analyses did not estimate it. I expected one table of every chapter's number.
3. HAL carries A-TMLE (HYB L677-687: "cadlag", "bounded variation"), but the HAL chapter is commented out (`_quarto.yml` L48).
4. Terms I could not follow: "pathwise-differentiable" (EM L197); "Robinson decomposition" (EM L242); "least-favorable submodel" (INT L235, TTE L430; defined only in 02-05 L46); "power priors" (HYB L98); "bridge function", "completeness" (IDB L118, L124); "non-regular" (OTR L87).
5. OTR L87 says to use sample-splitting estimators for inference; neither the example nor Software (L244) shows how.
6. TTE has no Cox hazard ratio next to the risk difference on the same data, which is the comparison a Cox user needs.
7. `glossary.qmd` lacks Part VI terms: RERI, CIF, competing event, RMST, SATE and PATE, instrument, value of a rule.
