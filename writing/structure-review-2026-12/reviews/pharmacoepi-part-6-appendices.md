# Reviewer: experienced pharmacoepidemiologist — Part VI, Synthesis, Appendices

Aliases: EM = `03-04-effect-modification.qmd`; INT = `03-04b-interactions-rwe.qmd`; OTR = `03-04c-optimal-treatment-regimes.qmd`; TTE = `03-11-time-to-event-competing-risks.qmd`; HYB = `03-06-rwd-meets-rct-hybrid-designs.qmd`; IDB = `03-14-identification-beyond-exchangeability.qmd`; SYN = `04-03-case-study-synthesis.qmd`. L = source line.

## A. Chapter verdicts

| Chapter | Verdict | Target words (now) | Reason |
|---|---|---|---|
| EM | TRIM | 2,700 (5,240) | I need subgroup TMLE, within-stratum positivity and reporting; te-VIM and forest theory exceed a safety study. |
| INT | MERGE into EM | 2,800 (6,593) | One topic to an epidemiologist; scope, scale and multiplicity are told in both. |
| OTR | MOVE to supplement | 0 (2,911) | No regulator asks for a learned rule; it uses neither TMLE nor Super Learner. |
| TTE | SPLIT; promote to core | 5,500 (9,117) | Nearly all my studies are time-to-event; I need the estimands, not the influence-function algebra. |
| HYB | SPLIT | 4,000 (9,556) | External controls and transportability matter; digital twins and estimator internals are trial-statistician material. |
| IDB | TRIM; move to Part IV | 2,000 (2,734) | Reviewers raise instruments and negative controls; proximal inference is research-stage. |
| SYN | TRIM; move to end of Part V | 600 (1,311) | Restates Part III and promises a comparison of estimates it lacks. |
| glossary.qmd | KEEP | 2,300 (2,139) | Should absorb TTE's own glossary. |
| notation.qmd | KEEP | 1,000 (1,283) | Shrinks once clashes are fixed at source. |
| anotated_bibliography.Rmd | MERGE into other_resources.Rmd | 0 (360) | Stub (L10-13) covering no Part VI topic. |
| other_resources.Rmd | KEEP | 900 (824) | Package maintenance status (L33-69) helps me defend software. |

Net: about 42,100 → 21,800 words.

## B. Section-level actions

Largest savings first.

1. HYB L832 "Digital twins as prognostic covariates" (2,421 words, 165 code lines): MOVE TO SUPPLEMENT. Leave: "External data can also enter as a prediction used as a covariate; with concurrent randomized controls a miscalibrated prediction costs precision, not bias."
2. OTR, whole chapter (2,911): MOVE. The bridge at EM L515 is the main-text summary.
3. INT L403-553, nine closing sections (1,947): CONDENSE to one 300-word checklist. DELETE L488 "Time-varying interactions" (499; L494 concedes it is effect modification) and L403 C-TMLE (124; L405 "needs custom code").
4. HYB L1294-1456, diagnostics, when-to-use, takeaways, two question sets (1,620): CONDENSE to 600, keeping L1381.
5. HYB L487, L534-660, L679-789, formal bias, algorithms, WASH and `atmle` code (985 words, 138 code lines): MOVE TO SUPPLEMENT. Leave L524, L665, table L797 and one sentence: pooling shifts the estimand by a bias term that one method tests for and the other subtracts.
6. TTE L391-731, target parameter, influence functions, pseudo-code, three prototypes (680 words, 223 code lines): MOVE TO APPENDIX. DELETE Python (L581) and Julia (L657), whose helper functions are undefined (L509-516). Leave L380, L476, L750 and "TMLE updates both cause-specific hazards; derivation in the appendix." An unrendered `03-11b-continuous-time-tmle-concrete.qmd` already exists to receive L760 and L953.
7. EM L268 te-VIM (698): MOVE TO SUPPLEMENT; the code is not run and sources GitHub files (L302-304). Leave two sentences. EM L185-264 causal forests (694): CONDENSE to 250, dropping L197. EM L357, L384, L404 (489): MERGE into 100 words.
8. TTE L1396-1476, five reporting blocks (897): CONDENSE to 450, keeping L1424-1440 and L1465-1476.
9. TTE L767 ART worked example (667 words, 185 code lines): DELETE; the heart-failure example (L1009) suffices. Rebuild Diagnostics (L1289) on that cohort.
10. HYB L1108 applied example (571 words, 128 code lines): DELETE. It is simulated without unmeasured confounding, so shows nothing about borrowing; L1189 concedes its three numbers are three estimands.
11. TTE L251-308 (661): CONDENSE to 300. TTE L205 (162): DELETE. TTE L1514 glossary (360): MERGE into glossary.qmd.
12. SYN L41 (260) and L52 (178): DELETE; L48 itself says 03-07 already establishes this.
13. IDB L114 proximal inference (420): CONDENSE to 150. HYB L236-281 transport pseudocode: DELETE (L247: fluctuation step "not implemented").

Duplicates, surviving copy after the arrow:

- Hazard-ratio critique: 01-01 L86-98, TTE L97-125 → TTE.
- ICH E9(R1) table: 01-03 L56-79, TTE L230-248 → 01-03.
- A-TMLE: 02-05 L398-459, HYB L663-789 → HYB.
- Effect modification versus interaction: EM L17-25, L125; INT L25, L52-53, L159, L399 → EM L17-25.
- Multiplicity: EM L392-400, INT L409-422 → EM.
- Negative controls: 03-05 L102-135, 03-05b L222, IDB L104-110 → 03-05.
- Effective sample size: 03-02 L628-690, TTE L1291-1344 → 03-02.
- Trial-versus-RWD overlap plot: HYB L283, L1146, L1191, L1300 → L283.
- Software tables: INT L452, OTR L244, other_resources.Rmd L33 → other_resources.Rmd.

## C. Must keep

- TTE: L42-64 (Kaplan-Meier under competing events), L66-78, L97-125 (reviewers will ask why no hazard ratio), L130-146, L217-227, L317-330 (the only table mapping Cox and Fine-Gray to TMLE), L1083-1166, L1424-1440 (regulatory wording), L1465-1476.
- INT: L152-161 (time zero and immortal time with two drugs), L163-167 (interaction from separately matched subgroups, a habit in my field), L105-122, L191-200, L257-267.
- EM: L117, L392-400, L433-472 (per-stratum positivity).
- HYB: L74-87, L124-128, L138, L404-464, L479-485, L793-828, L1380-1392.
- IDB: L71-75, L104-110, L130-140.
- other_resources.Rmd L33-69.

## D. Order and coherence

1. TTE belongs in the core path (after 01-03 or closing Part II). Seven earlier passages point forward to it (00-case-study L326; 01-01 L144; 01-03 L74, L486, L535; 02-04 L525; 05-01 L448), yet index.qmd L70 tells new readers to treat Part VI as reference and L152-155 marks it "In development".
2. Signposts survive from an earlier order. EM L563 and INT L538 say the diagnostics chapter "adds" checks, though Part IV precedes them. OTR L292 says 05-01 comes next; it precedes, and TTE follows. TTE L25 refers to "longitudinal methods from the preceding chapters".
3. INT sits between EM's bridge (L515) and OTR.
4. IDB belongs after 03-05b; its negative-control section presumes 03-05 L102.
5. SYN follows Part VI but discusses only Parts I-IV (L27-96); arriving from proximal inference is abrupt.
6. HYB describes fusion assumptions and both estimators (L130-140) before defining the targets (L146) and the pooling bias (L487). The heading "Transportability and generalizability" appears twice (L102, L144).
7. Part VI mixes heterogeneity, outcome type, design and identification. Better: TTE to core; IDB to Part IV; EM+INT and HYB as "Extensions"; the rest to a supplement.

## E. Inconsistencies and errors

1. IDB L188 says SYN sets "every estimate the handbook produced side by side"; SYN's only table (L80-88) holds Yes/No cells. SYN L35's protocol contrast is "compared with never initiating", but 05-01 L36 estimates "compared to the observed treatment pattern" on simulated data. SYN L39 disowns the point-treatment analyses, so the protocol effect is never estimated.
2. HYB L155 defines PATE unconditionally, but the inverse-odds weights (L213), the outcome estimator (L232) and the example (L440) all target the S=0 population.
3. HYB L481: a 400-patient MACE trial with CI "[−2.0%, 0.5%]" implies an event risk near 0.4%.
4. HYB L1110 "without running either one on data" contradicts L569-648. L1283 says "external-source" where L522 says "Experiment-selector". L872 leaves "[cite: EMA CHMP 2022 …]" unresolved.
5. TTE L846 shows dropout as a competing event, against its own rule (L139, L146). TTE L1356's "censoring model" outcome is simply not dying. TTE L1299 uses time-fixed weights, so cannot show the instability described at L365.
6. ESS thresholds: TTE L1342-1343 "ESS < 50" and 10%; 03-02 L675-679 "no universal cutoff", 50% and 20%.
7. TTE L209-215 lists seven roadmap steps without interpretation, unlike 01-02 and glossary.qmd L24.
8. other_resources.Rmd L48 says `survtmle` and `concrete` are "archived from CRAN"; TTE L326 calls them "Best advanced choice" and builds both examples on them (L916, L963).
9. INT L53 forbids calling a baseline characteristic an interaction, yet L56, L189 ("frailty-by-treatment interaction"), L415 and L434 do.
10. EM L159 drops continuous age from W when stratifying on age under 75; L168 justifies dropping only the indicator.
11. Potential outcomes are written four ways in HYB (L132, L151, L189, L838); the modifier is V (EM L18) and M (INT L53).
12. INT L7 "30 minutes" for 6,593 words; OTR L8 "35 minutes" for 2,911.

## F. Missing or unclear

1. No bridge from current practice: hdPS appears once (02-05 L332); TTE L317-330 is the only table mapping Cox-era methods to TMLE.
2. IDB's scope note (L25) names only econometric designs; self-controlled designs (SCCS, case-crossover), my field's standard answer to unmeasured confounding, appear nowhere in the book.
3. Live examples rarely show a method succeeding: EM L138 (outcome independent of treatment), EM L264, OTR L164, HYB L464. HYB L691 prints nothing; HYB L614 and L650 say "we expect" without reading the output.
4. TTE never works a time-varying or on-treatment survival analysis: L362 uses time-varying history, but every model uses baseline covariates (L530, L932, L1258).
5. OTR reports no confidence interval for any policy value (L158-161, L203-204), although L87 says naive intervals fail.
6. IDB L77 says doubly robust instrumental-variable estimators "exist", with no citation or package.
7. Undefined and absent from the glossary: "least-favorable submodel" (INT L235, TTE L430), "pathwise-differentiable" (EM L197), "cadlag" (HYB L687).
8. The install list (index.qmd L193-209) omits `grf`, `policytree`, `survtmle`, `concrete`, `EScvtmle` and `earth`.
