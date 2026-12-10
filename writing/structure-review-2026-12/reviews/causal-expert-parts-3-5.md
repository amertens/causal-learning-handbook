# Reviewer: causal inference expert — Parts III, IV, V

Line numbers are source lines. Nothing was run; code findings come from reading.

## A. Chapter verdicts

| File | Verdict | Target words | Reason |
|---|---|---|---|
| `03-07` | TRIM | 2,400 | Explains the adjust-or-omit dilemma three times, with three drawings of one DAG. |
| `03-09` | TRIM | 1,600 | Sound core chapter; repeats 03-07's naive-regression demonstration and positivity warning. |
| `03-09b` | MOVE to appendix | 0 | Correct, but a first course does not need hand-coded targeting; link from 03-09 L242. |
| `03-03b` | SPLIT | 2,500 | Keep the shift idea and the one live fit; switching estimands and unrun reference code move. |
| `03-05` | SPLIT | 4,000 | 14,214 words, mostly `eval: false` fragments, re-teaching 03-02, 02-03, 02-04 and 02-05. |
| `03-05b` | SPLIT | 4,000 | E-value, bias analysis and estimand-versus-estimator stay; bounds, design simulation and reporting detail move. |
| `03-15` | KEEP | 2,300 | Compact and correct; each simulation carries one lesson. |
| `03-08` | SPLIT | 3,000 | Reads as a `cleanTMLE` vignette; keep the traditional-versus-staged comparison. |
| `05-01` | KEEP, relocate | 3,000 | The only complete `lmtp` analysis checked against truth; belongs in Part III (see D). |

Main text for these parts falls from about 46,300 to about 23,000 words.

## B. Section-level actions, largest saving first

1. `03-05` L1068–1387, "Estimator performance diagnostics" and callout (2,215 words, 204 code lines): MOVE TO APPENDIX; DELETE L1266 "Small-sample corrections" (duplicates 02-05). Keep: run a second estimator and treat disagreement as a positivity signal.
2. `03-05` L370–669, Super Learner and outcome-regression diagnostics (2,154): MOVE TO APPENDIX. Keep: report cross-validated risk and weights; all weight on `SL.mean` is a warning.
3. `03-05` L819–1064, "Doubly robust and EIF-based diagnostics" (1,654): MOVE TO APPENDIX; DELETE L1011 (duplicates 02-03 L416). Keep: look at the largest influence-curve values and whether weight or residual drives them.
4. `03-05` L157–330, "Positivity and overlap" and callout (1,669): CONDENSE to 200 with a link; duplicates 03-02 L162–685. CONDENSE L332–356 and L671–815 (1,539) to 450.
5. `03-05b` L471–678, "Simulation-based design diagnostics" (1,657, code not run): MERGE with 03-08 L354–436, where the idea runs; keep 150 words.
6. `03-05` L1391–1637, longitudinal diagnostics (1,413, code not run): MERGE 400 words into 05-01 L261; DELETE L1506, since longitudinal IPTW is never implemented.
7. `03-05b` L815–945, "Reporting recommendations" (1,410): MOVE TO APPENDIX; keep checklist L947 and template L942. The same list appears at L819, L947 and 03-05 L1641.
8. `03-03b` L587–854, "Estimating the treatment-switching estimands" (1,326, 207 code lines): MOVE TO APPENDIX beside 01-03 L208. Keep two sentences: each strategy is a shift function or a redefined outcome.
9. `03-08` L101–126, L277–323, L361–436, L456–527 (about 2,200): MOVE TO ONLINE SUPPLEMENT; package mechanics.
10. `03-05b` L682–781, "Estimand adaptation" (1,331): CONDENSE to 500 around L686–694; the questions and table duplicate 03-02 L601–613.
11. `03-05b` L189–255 (about 600): DELETE repeats of truncation, negative controls and missing data. L261–361 (801): MOVE TO APPENDIX.
12. `03-03b` L119–249 (571, 104 code lines): fold code, CONDENSE to 150. L524 and L582 (243): DELETE.
13. `03-07` L129–160, L253–264, L352–370, L440–452 (about 500): DELETE; keep the Step 2 DAG. `03-09` L143–173 (302): CONDENSE to 80.

Duplicates and the copy to keep:

- **Adjust-or-omit dilemma:** 01-01 L217, 00-case-study L262, 03-07 L66, L160, L268, 03-03b L116, L255, 03-05 L151, 04-03 L43. Keep 03-07 L66.
- **L-TMLE robustness versus sequential double robustness:** 03-09 L112, L219, 03-09b L301, 03-03b L383, 03-05 L1542, 05-01 L415. Keep one sentence in 03-09 and the appendix table.
- **Truncation sensitivity:** 02-02 L335, 03-02 L526, 03-05 L283, 03-05b L189, L363. Keep 03-02.
- **Negative controls:** 03-05 L102, 03-05b L222, 03-08 L438, 03-14 L104. Keep 03-05 for the concept, 03-08 for the example.
- **Library sensitivity:** 03-05 L452, 03-05b L411. Keep 03-05b, which runs.

## C. Must keep

- `03-07` L68–107 (simulation) and L396–426 (assumptions, g-formula).
- `03-09` L102–140: include `L1` at visit 2, drop it at visit 1.
- `03-03b` L469: why a shift must stop short of the boundary.
- `03-05` L102–131, L141, L281, L1211, L1397, L1641–1651.
- `03-05b` L43–45, L131–140, L686–694, L704 ("each value of δ defines a different estimand"), L942.
- `03-15` L39–47, L56, L76–178, L233–260.
- `03-08` L64, L260–268: a clean balance table can sit beside a non-estimable target.
- `05-01` L42, L224–258, L265–286.

## D. Order and coherence

- **Part III order:** 03-07, 03-09, a short modified-treatment-policy concept section followed by 05-01, then 03-03b as the continuous-exposure application. 03-03b L33 and 03-09 L204 already point forward to 05-01, and 32,000 words of Part IV sit between.
- **Part V** is one chapter. After the move, make 03-08 its workflow chapter or dissolve the part. 03-08 needs only Part II.
- **Used before defined:** modified treatment policies at 03-02 L592 and 03-05 L312; sequential double robustness at 03-09 L112, before targeting is explained. Cross-fitting (03-03b L383, 05-01 L205) is defined only in 02-05; keep a definition in the main text if that chapter moves.
- **Cohorts:** the longitudinal chapters use four unrelated simulated cohorts (03-07 L73, 03-09 L76, 03-03b L133, 05-01 L66). One teaching cohort would remove three data-generating-process explanations.

## E. Inconsistencies and errors

Technical:

1. `03-05` L1591 writes the density ratio as `g_t(d_t(A_t,H_t)|H_t)/g_t(A_t|H_t)`. The numerator is the density of the shifted treatment at the observed value, which uses the inverse of `d_t`. L1597 advises checking kernel bandwidths; `lmtp` estimates the ratio by classification (03-03b L691).
2. `03-05` L1219–1223, L1376 check normality of individual influence-curve values (Q-Q plot, Shapiro-Wilk, "|skewness| > 1 … warrant concern"). The central limit theorem concerns their mean; with a binary outcome the values are never normal. 03-05b L838 and L898 require reporting them.
3. `03-03b` L407–424, L566 call `lmtp_tmle` with continuous adherence set to 0.70. A point value of a continuous exposure has zero probability, so no density ratio exists. Use the banded nodes or delete.
4. `03-03b` L561 defines the curve given `A_0 = d`; the oracle (L278–279) draws marginal `W0` with the drug set, a different quantity under confounding by indication. L333's reading of the gap is then unsafe.
5. `03-03b` L522: "both arms are held to the same adherence regime". Under an additive shift, starting adherence differs by drug (L139), so the contrast is not pure forgiveness.
6. `03-03b` L469 says a shift "capped at 1.0" breaks the estimator; 00-short-course L508 uses `pmin(x + 0.10, 1.0)`. The DAG (L96–113) has `L_t → PDC_t`; the code (L187) uses `L[, t - 1]`.
7. `05-01` L329 weights untreated patients by `1/(1 - g1)`; L290 says probabilities near 1 "do no harm" under this rule. Use `fit_rule$density_ratios`, as at 03-03b L488.
8. `03-05` L1286–1299 presents `drtmle` as CV-TMLE (from package knowledge, not run). L402–413 reports the minimum learner risk as the ensemble's, so "improvement" is always 0%. Fragments use `W3`, `tmle_fit`, `Q_model` before they exist (L392, L263, L864).
9. `03-08` L454, "localizes the residual confounding": the full-cohort control estimate is distorted by the same support failure, so the flip does not isolate confounding.

Inconsistencies:

10. **Time order.** 03-07 L117–125 puts CD4 before adherence within a visit and L404 conditions `A_t` on `L̄_t`; the DAGs (03-07 L54, L146; 03-09 L54) put `L1` after `A1`. 05-01 L75 follows the table.
11. `03-07` L394: always-versus-never "is not the estimand the later chapters carry forward". 03-09 L43 uses it.
12. **Running example.** Index L88, 00-case-study L198 ("Later chapters reuse RD(τ)") and 04-03 L96 ("every step used the same cohort"). No chapter estimates RD(τ); 03-08 L132 and 05-01 L56 say the cohort cannot support the methods.
13. **Bootstrap.** `03-05` L1211 says not for primary inference with adaptive learners; L1264, L1386 and 03-05b L766 recommend it.
14. `03-05b` L121–126 and L756–767 give unsourced cut-offs (E-value bands, 20%, 1000, 1.5). L806 names adherence as the unmeasured confounder; L811 says it cannot be one.
15. `03-05b` L251 and `03-15` L260 each cite the other for misclassification bias analysis; neither contains it.
16. `03-08` L74–82 lists seven roadmap steps that differ from the seven in 01-02 (index L101).
17. **Notation.** `Y(1,1)` (03-09 L45) and `Y^{(1,1)}` (03-09b L65); time from 0 (03-05 L1393) or 1 (03-07 L384). 05-01 L38 calls its rule dynamic, L42 a modified treatment policy.

## F. Missing or unclear

1. A definition of a modified treatment policy before its first use: shift function, natural value, identification conditions, density ratio, how to read `lmtp` output.
2. Censoring: defined at 03-07 L122, then left out of every longitudinal fit (03-03b L125, L665; 05-01 L51).
3. Collider bias from conditioning on `L_t`. 03-07 L107 says the adjusted regression "recovers only the *direct* effect", true only without an unmeasured cause of `L_t` and `Y`; 04-03 L46 relies on the mechanism.
4. An estimate of the case study's own estimand (E12).
5. `03-05b`: the frailty-adjusted estimate, so readers can compare the E-value and bias analysis with the bias built in (L60–98).
6. `03-05`: one evaluated TMLE fit that all diagnostics read from.
7. `05-01`: the target-trial table, sensitivity analysis and pre-specification it says are "part of the analysis" (L428).
8. `03-03b`: the live fit (L459–476) compared with truth, as L121 promises.
