# Reviewer: experienced pharmacoepidemiologist — Parts III, IV, V

Files are cited by prefix (03-07, 03-09, 03-09b, 03-03b, 03-05, 03-05b, 03-15, 03-08, 05-01); L is the source line.

## A. Chapter verdicts (46,264 words now, about 22,700 proposed)

- **03-07: TRIM**, 3,025 to 2,000. I already know time-varying confounding, and the same graph is drawn five times (L45, L137, L257, L270, L356).
- **03-09: TRIM**, 1,875 to 1,300. Backward regression is told twice (L102, L130); I need the `ltmle` call and how to read it.
- **03-09b: MOVE** to appendix, 1,764 to 0. The chapter itself says applied readers can skip it (L20).
- **03-03b: SPLIT**, 4,851 to 2,000. Treatment switching (L587) is my daily problem; the forgiveness simulation is niche and never estimated.
- **03-05: SPLIT**, 14,214 to 3,500. Encyclopedic; 24 of 35 chunks do not run; the priority list I want is at L1641.
- **03-05b: SPLIT**, 9,358 to 4,000. Four topics in one chapter, each also covered elsewhere.
- **03-15: KEEP**, 2,441. Short, and about my data.
- **03-08: TRIM**, 5,712 to 4,500 including text absorbed from 03-05b. The only assigned chapter on a design I recognise.
- **05-01: KEEP** at 3,024, revise content. The one chapter that shows a full run.

## B. Section-level actions (largest first)

1. **03-05 L819–1387**, influence-function and estimator-performance diagnostics, 3,870 words: MOVE TO APPENDIX, keep about 400 (what drives the largest influence values, L935; plug-in versus targeted estimate, L973). L823–841 and L1011 duplicate 02-03 L45–57 and L416; L1266–1307 duplicates 02-05 L66; L1072 duplicates 03-05b L471.
2. **03-05 L360–815**, nuisance-model diagnostics, 3,340 words: MOVE TO APPENDIX, keep about 500 (L374–450, L713–721). Main text keeps: "report cross-validated risk, learner weights, and weighted standardized differences."
3. **03-05 L157–330**, positivity, 1,670 words: CONDENSE to 250 (clever covariate, L214). The rest duplicates 03-02 L221, L526, L628, which survive.
4. **03-05b L471–678**, design simulation, 1,660 words, no chunk runs: MERGE with 03-08 L361, which runs. Keep L651–678 there (about 250 words); L641 to appendix.
5. **03-05b L257–467**, sensitivity frameworks, 1,730 words: CONDENSE to 500.
   - Delete L261 (repeats the E-value on an unrelated estimate, L282), L363 (third truncation curve, after L189 and 03-05 L283), and L459 (repeats L49–56).
   - Move L311 (bounds) to appendix, leaving one sentence.
   - Keep L411 and delete its copy at 03-05 L452.
6. **03-05 L1391–1637**, longitudinal diagnostics, 1,413 words, no chunk runs: MOVE TO APPENDIX; put one working check in 05-01 L261.
7. **03-03b L119–249, L403–426, L493–585**, forgiveness generator and unrun reference code, about 1,400 words and 160 code lines: MOVE TO online supplement. Keep two sentences: forgiveness is counterfactual risk by sustained adherence, and static regimes lose support at the extremes (L359–374).
8. **03-05b L815–982**, reporting, 1,540 words: CONDENSE to 800. Delete L844–906 (repeats L819–842 and the checklist).
9. **03-05b L682–781**, estimand adaptation, 1,331 words: CONDENSE to 700 as the single copy; delete 03-05 L306–314; L742 to appendix.
10. **03-08 L101–126 and L277–283**, package internals, about 950 words: CONDENSE to 350. DELETE `sessionInfo()` (L606–609).
11. **03-03b L792–854**, principal stratum, 379 words: MOVE TO APPENDIX. Keep: "it needs principal-score weighting and two untestable assumptions; restricting to persisters compares different populations." L595–663 re-pastes the generator from 01-03 L223–290; share one file.
12. **03-07 L162–372**, three-panel graph, 182 code lines: keep panel 2 (L270) and L372, DELETE panels 1 and 3. MERGE L41–107 with L129–160 (same argument twice).
13. **03-09 L102–140**: MERGE the two sections, 556 to 300. DELETE L143–162 (repeats 03-07 L70–107).
14. **Smaller deletions**: 03-05 L1655–1706 and L1765–1856; 03-05b L785–811 (see E13); 03-05b L247–255 and 03-05 L143–149 (03-15 survives).
15. **Repeated explanations**: sequential double robustness appears six times (03-09 L112, L219; 03-09b L301; 03-03b L383; 03-05 L1542; 05-01 L415); keep 03-09 L112. Negative controls sit in 03-05 L102, 03-05b L222, 03-08 L438 and 03-14 L104; put concept and worked example together in 03-05.

## C. Must keep

- 03-05 L102–131 (negative controls) and L1641–1651 (priorities; move to the chapter's top).
- 03-05b L31–187 (E-value and bias analysis on a drug cohort), L686–694, L942 (wording template), L947–982 (checklist), L986–997 (reporting frameworks).
- 03-08 L58–68, L213–269, L544–553.
- 03-15 L64–74, L181–260.
- 03-07 L374–378 (why GEE and time-varying adjustment fail).
- 03-03b L587–590, L689–790 (switching estimands in `lmtp`).
- 05-01 L42, L261–339.

## D. Order and coherence

- **Censoring is never coded in Parts III–V.** 03-07 L122 lists it, 03-03b L125 leaves it out, and 05-01 L51 has "complete follow-up". index.qmd L70 tells new readers to treat Part VI as reference, so they never see a censored or time-to-event longitudinal analysis. Move the core of 03-11 (L28–97, L356) before Part III.
- **05-01 uses nothing from Part IV** (no negative control, E-value, or lock). Move it after 03-03b, or make it exercise Part IV.
- **L-TMLE is taught with `ltmle`, then the reader is sent to `lmtp`** (03-09 L38, 03-09b L20). One concept chapter is enough.
- **The running case study does not run.** 05-01 L56 and 03-08 L132 call it unfit; 03-05 L1657 and 03-05b L797 use it with disclaimers; Part III uses three other simulations (03-07 L70, 03-09 L75, 03-03b L133). Yet 04-03 L27 and L96 say one cohort carried every step.
- **03-05 uses material before it is introduced.** L60 promises design diagnostics that sit in 03-05b L471, and L1650 and L1849 use E-values before 03-05b defines them.

## E. Inconsistencies and errors

1. Estimand drift in Part III: 03-07 L391 is always-adhere versus observed, and L394 says the all-or-nothing contrast "is not the estimand the later chapters carry forward"; 03-09 L43 then uses (1,1) versus (0,0).
2. Estimand drift in the case study: 05-01 L36 compares the rule with "the observed treatment pattern"; 04-03 L35 and notation.qmd L58 say never initiating.
3. 03-07 L43 "over two years" versus L113 "by 9 months".
4. The CD4-to-adherence sign flips: 03-07 L78 `plogis(-0.5 * L1)`; 03-09 L90 `+ 0.8 * L1`.
5. Time order: 03-07 L125 "CD4 is measured first, then adherence" and L404 conditions $A_t$ on $\bar L_t$, but 03-07 L52 and 03-09 L54 place L1 after A1; 05-01 L92 has L_t before A_t.
6. 03-03b figure (L96–110) and comment (L130) show L_t → PDC_t; the code (L186–187) uses L_{t−1}.
7. 03-03b L564 defines the curve within drug, "not a comparison across drugs"; L493–522 call a joint intervention on drug "the forgiveness estimand".
8. Notation: $Y(\bar a)$ (03-07 L384), $Y^{(1,1)}$ (03-09b L65), $Y^{\overline{PDC}=a}$ (03-03b L561); visits 1..T (03-07 L384) versus 0..T (03-05 L1393).
9. 03-05b L121–126 grades E-values ("> 3.0 … Strong"); L1020 says "a scale, not a verdict". Reviewers in my field reject fixed cut-offs.
10. 03-05 L222 says "no universal threshold" for |H|, L240 flags above 20, and 03-05b L760 acts above 50.
11. 03-08 L215–262 reads as a strawman. The "traditional" analysis labels a 1:1 matched estimate a population effect and keeps contraindicated patients eligible. In practice a matched estimate is reported as the effect in the matched treated, with unmatched counts, and contraindications are excluded at eligibility.
12. 05-01 L329 weights the untreated by 1/(1−g), though L290 says probabilities near 1 "do no harm" under this rule; the fit's own `density_ratios` (used at 03-03b L488) are not examined.
13. 03-05b L797 computes the HAART E-value from a supposed risk ratio of 0.70 that no chapter estimates.
14. 03-15 L260 and 03-05b L251 each say the other develops misclassification bias analysis; neither does.

## F. Missing or unclear

1. A working `lmtp` analysis with loss to follow-up (05-01 L51 only describes `cens`).
2. Building the wide interval file from dispensing records (05-01 L132 says the data are "already in the wide" format).
3. An estimated forgiveness curve: 03-03b L14 promises one, but the three chunks do not run (L409, L499, L530). "The study" (L37) and `functions/dgp.R` (L132) are uncited.
4. A diagnostic that fails on screen: 03-05 chunks call objects never created (`tmle_fit` L263, `W3` L392, `dat_long` L1405), and the negative-control chunk (L112) uses a placeholder column despite the objective at L30.
5. E-values for hazard ratios, which are my primary results; 03-05b never mentions them.
6. My usual analysis (propensity weighting plus Cox) beside TMLE on the same longitudinal data; only 03-08 L213 does this, for a point treatment.
7. Missing data inside `tmle` or `lmtp`: 03-15 L72 says weighting "fits targeted learning naturally" but shows only `glm` and `mice` (L108–147).
8. Run time at claims scale: 03-08 L363 reports "several minutes each" at 6,000 patients and 30 replicates.
