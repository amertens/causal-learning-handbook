# Reviewer: recent epidemiology MPH graduate — Parts III, IV, V

`03-05 L157` means line 157 of `03-05-advanced-diagnostics.qmd`; other stems follow the same pattern. The cuts below take these nine chapters from 46,264 to about 19,500 main-text words.

## A. Chapter verdicts

| Chapter | Verdict | Target (now) | Reason | Stopped at |
|---|---|---|---|---|
| 03-07 | TRIM | 2,200 (3,025) | The adjust-or-omit dilemma is stated five times, with five near-identical DAGs | Not stopped; lost at L418–424 |
| 03-09 | KEEP | 2,000 (1,875) | Idea fits its length; lacks the truth comparison held in 03-09b | — |
| 03-09b | MOVE to appendix | 0 (1,764) | Already labelled optional; clever covariates and influence curves in code | L137 |
| 03-03b | SPLIT | 2,300 (4,851) | Two chapters in one; three of four forgiveness fits are not run | L127, certainly L587 |
| 03-05 | SPLIT | 3,000 (14,214) | A reference manual: 24 chunks not run, usable checklist at L1641 | L249–257; "90 minutes" (L5) nearly stopped me first |
| 03-05b | SPLIT | 3,000 (9,358) | I need the E-value part; the rest is frameworks, templates and reporting rules | L311–318 |
| 03-15 | KEEP, light trim | 2,200 (2,441) | Length matches payoff | — |
| 03-08 | SPLIT | 1,800 (5,712) | The failing balance table is the lesson; the sixteen-function package tour is not first-read material | L101–121 |
| 05-01 | KEEP, relocate (D) | 3,000 (3,024) | Only place one `lmtp` analysis runs end to end against a known truth | — |

## B. Section-level actions

**03-05 (saves about 11,000)**

1. L1068 Estimator performance, 1,882, plus L1372 callout, 333: MOVE TO APPENDIX. Keep L1361–1369 (about 250): run several estimators and investigate disagreement.
2. L360 Nuisance model diagnostics, 3,170: CONDENSE to about 600 (learner weights and cross-validated risk, L374–450; balance, L713–721). The rest (L496, L527, L539–669, L777–807) goes to the appendix.
3. L819 EIF-based diagnostics, 1,654: MOVE TO APPENDIX. Keep about 150 words from L935: look for a few patients with very large influence values, and check whether weight or residual causes it.
4. L157 Positivity, 1,406, plus L317 callout, 263: DELETE as a repeat of 03-02 (L221, L526, L628). Keep the clever-covariate check, L214–247.
5. L1391 Longitudinal diagnostics, 1,413: CONDENSE to about 400 (per-visit propensity, cumulative weights). L1506, L1540 and L1587 go to the appendix.
6. L332 Consistency, 564: CONDENSE to about 120. L135–155 (about 450): DELETE; repeats 03-15 and 03-07.

**03-05b (saves about 6,300)**

7. L815 Reporting recommendations, 1,410, and L986, 141: MOVE TO APPENDIX. Keep checklist L947 and template L942.
8. L471 Simulation-based design diagnostics, 1,540, and L667, 117: MERGE into 03-08 L361, which runs the same idea. Keep about 100 words.
9. L261 bias function, 295, and L311 partial identification, 287: MOVE TO APPENDIX. Keep "bounds are available when you will not assume exchangeability."
10. L353, 219, and L459, 263: DELETE (L459 repeats L49–56).
11. L682 Estimand adaptation, 1,331: CONDENSE to about 500 (five questions, table L756).
12. L247–255 (about 330): DELETE; 03-15 follows immediately.

**03-03b (saves about 2,500)**

13. L587 Treatment-switching estimands, 1,326 words, 207 code lines: MOVE TO APPENDIX, paired with 01-03 L208. Keep "the same shift functions code each intercurrent-event strategy."
14. L119 Data-generating process, 571 words, 104 code lines: CONDENSE to about 150, with the code folded.
15. L493, L524, L582 (about 400, none run): APPENDIX or DELETE.

**03-08 (saves about 3,900)**

16. L101 (485), L283, L361 Stage 2b (653), L438 (259), L520–540: MOVE to an appendix or the package vignette. Keep L58–68, L213–269, L325–352, L490–518.

**03-07 (saves about 800)**

17. L129–160 restates L43–66. Keep two of the five DAGs (L45, L270).
18. L374, 181: CONDENSE to 60.
19. Equation L418–424: move to the appendix; keep the sentence at L426.

**Duplicates (survivor)**

- Sequential double robustness, explained six times (03-09 L112 and L219, 03-09b L301, 03-03b L383, 03-05 L1540, 05-01 L415): keep one plain version at 03-09 L112.
- Truncation sensitivity (03-02 L526, 03-05 L283, 03-05b L189 and L363): keep 03-05b L189, which runs.
- Library sensitivity (03-05 L452, 03-05b L411, 05-01 L413): keep 03-05b L411.
- Negative controls (03-05 L102 not run, 03-05b L222 runs): one section, with the running code.
- Effective sample size (03-02 L634, 03-05 L190, 05-01 L321): keep 03-02.
- Responses to positivity failure (03-02 L601, 03-05 L306, 03-05b L696): keep one.
- AIPW versus TMLE (03-05 L1011 repeats 02-03 L416): keep 02-03.

## C. Must keep

- 03-07 L43–107: CD4's two roles, and the simulation where the adjusted regression misses the truth. Also L266–268.
- 03-09 L102–140: "include L1 at visit 2, omit it at visit 1", with the flowchart. This is what made L-TMLE make sense.
- 03-09b L216–298: four estimators against the truth. Move the figure into 03-09.
- 03-03b L251–374: causal versus crude curve, static versus feasible shift, and the support counts.
- 03-05 L1641–1651 (priority list) and L102–131.
- 03-05b L31–187 (E-value and simple bias analysis) and L686–694.
- 03-15 L76–178 and L233–258.
- 03-08 L213–269.
- 05-01 L224–258 and L265–286.

## D. Order and coherence

- `index.qmd` L70 tells new readers to read Parts I–V in order. Part IV is then 31,725 words, more than Part II's 24,711, and it sits between learning LMTP and applying it.
- 05-01 uses nothing from Part IV; its positivity and effective-sample-size checks come from 03-02. Move it to close Part III, or add the Part IV steps to it.
- The first `lmtp` exposure is 03-03b, a two-drug application. 05-01 is the easier introduction but defers to 03-03b for the call pattern (05-01 L205). Reverse them.
- 03-03b uses survival outcomes, a competing event and cumulative incidence (L379, L733) before 03-11 introduces them. It also uses principal-score weighting (L792).
- 03-05: the priority list at L1641 should open the chapter.
- 03-03b: the forgiveness curve is defined formally at L556, after it has been estimated.
- 03-08 is a design and governance topic; it reads as a special topic, not as a diagnostic.

## E. Inconsistencies and errors

1. Running example. `index.qmd` L88: "One example runs through the whole handbook" (HAART and mortality). 03-07 L109, "Our running example", is adherence and virologic failure. 03-08 L132 and 05-01 L56 both set the running cohort aside. These chapters use about ten different simulated datasets.
2. Estimand drift. 03-07 L43 "over two years"; L113 "by 9 months … compared to observed adherence patterns"; L394 says always-versus-never "is not the estimand the later chapters carry forward". 03-09 L45 then uses exactly that contrast.
3. Direction of effect. 03-07 L78 "low CD4 prompts more support"; 03-09 L97 "a worse biomarker … reduces the probability of high adherence".
4. Time index. 03-07 L125 "CD4 is measured first, then adherence", and L404 conditions on $\bar L_t$. The DAGs (03-07 L52, 03-09 L45) put L1 after A1.
5. Notation. `E[Y(1,1)]` (03-09 L45), `E[Y^{(1,1)}]` (03-09b L65), `Y^{\overline{PDC}=a}` (03-03b L561).
6. Roadmap. 03-08 L76–82 lists seven steps that differ from 01-02 L113–377 (for example "Describe the observed data" against "Specify the causal model").
7. 03-05b L806 code comment "(e.g., adherence)"; L811 "Adherence to HAART cannot play this role".
8. 03-08 L613 "Part V runs the whole sequence once". 05-01 has no lock, negative control or E-value.
9. 03-03b L121 promises to "compare the estimates with the values the simulation was built to produce". No forgiveness estimate is compared, and "the forgiveness estimand" (L495) is never estimated.
10. 03-05 code calls `W3`, `tmle_fit` and `Q_model` (L392, L263, L864), none defined; `dat` (L173–176) has only W1 and W2.
11. 03-05b L369 says all later chunks are unrun templates; L421 and L799 run.
12. 03-09 L178 "assembling by hand" against L38 "not the code for it".
13. Circular references. 03-15 L260 and 03-05b L251 each send the reader to the other for misclassification bias analysis. 03-05 L149 cites 03-15 for regression calibration, which is absent.
14. Reading times. 30 minutes for 3,025 words (03-07 L8); 55 for 3,024 (05-01 L8); 45 for 9,358 (03-05b L8).
15. 05-01 L207 says a linear model "cannot follow" CD4 thresholds; the overlap check at L299–306 uses one.

## F. Missing or unclear

1. 03-09 computes the truth (L152) but never sets the `ltmle` result (L197) beside it.
2. 03-03b: "the study" (L37; `functions/dgp.R` at L132) is never cited. No plain definition of a modified treatment policy with a toy example comes before the application.
3. "Density ratio" (03-03b L469, 05-01 L127) and "sequential double robustness" are not in the glossary.
4. 03-15 gives no instruction for missing covariates or outcomes inside `tmle` or `lmtp`. "Longitudinal factorization" (L72) and "controlled direct effect" (L74) are undefined.
5. I could not follow 03-05 L835–841, L1215 or L1272.
6. The 31 unrun chunks in 03-05 and 03-05b show no output, so I never see what a failing diagnostic looks like.
7. 03-05b L797 computes the running example's E-value from "Suppose … 0.70", not from an estimate the book produced.
8. 05-01 diagnostics hand-compute visit-1 weights (L329) instead of using the fit's own `density_ratios`, as 03-03b L488 does.
