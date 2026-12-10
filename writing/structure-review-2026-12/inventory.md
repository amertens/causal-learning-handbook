# Section inventory of the rendered handbook

Prose words exclude code chunks, inline code and math. `code` is lines inside fenced chunks. `fig`/`tbl` count labelled figures and tables (`#| label: fig-` / `tbl-` or `{#fig-`/`{#tbl-`). Line numbers refer to the source file.


## Chapter totals

| Part | File | Chapter title | Prose words | Code lines | Figures | Tables |
|---|---|---|---|---|---|---|
| Front matter | `index.qmd` | Welcome! | 1,863 | 50 | 0 | 0 |
| Front matter | `00-short-course.qmd` | Short Course: Causal Inference with Targeted Learning | 4,536 | 309 | 4 | 0 |
| Front matter | `00-case-study.qmd` | Running Case Study: Antiretroviral Therapy, HIV Progression, and Longitudinal Confounding | 3,096 | 135 | 3 | 2 |
| Part I: Foundations | `01-01-regression-vs-causal.qmd` | Regression and Causal Effects | 2,447 | 101 | 1 | 1 |
| Part I: Foundations | `01-02-causal-roadmap.qmd` | The Causal Roadmap | 5,596 | 89 | 1 | 0 |
| Part I: Foundations | `01-03-specifying-the-estimand.qmd` | Specifying the Estimand | 4,156 | 307 | 2 | 3 |
| Part I: Foundations | `01-04-design-and-time-zero.qmd` | Design and Time Zero in Registry Data | 3,496 | 140 | 2 | 2 |
| Part II: Core Estimators | `02-01-gcomputation.qmd` | Outcome Modeling and Standardization (G-Computation) | 2,974 | 125 | 1 | 2 |
| Part II: Core Estimators | `02-02-iptw.qmd` | Inverse Probability of Treatment Weighting (IPTW) | 3,305 | 146 | 2 | 0 |
| Part II: Core Estimators | `02-03-doubly-robust-tmle.qmd` | Doubly Robust Estimators and Targeted Learning (AIPW + TMLE) | 5,016 | 284 | 3 | 0 |
| Part II: Core Estimators | `02-04-superlearner.qmd` | Super Learner: Ensemble Machine Learning | 4,939 | 461 | 1 | 1 |
| Part II: Core Estimators | `02-05-advanced-tmle.qmd` | Advanced TMLE: Cross-Validated, Collaborative, and Adaptive | 4,099 | 231 | 1 | 1 |
| Part II: Core Estimators | `03-02-positivity-overlap.qmd` | Positivity, Overlap, and Data Support | 4,378 | 293 | 3 | 0 |
| Part III: Longitudinal Causal Inference | `03-07-longitudinal-td-confounding.qmd` | Longitudinal Causal Inference and Time-Dependent Confounding | 3,025 | 265 | 5 | 0 |
| Part III: Longitudinal Causal Inference | `03-09-illustrated-ltmle.qmd` | Longitudinal TMLE: Concepts and Intuition | 1,875 | 92 | 1 | 0 |
| Part III: Longitudinal Causal Inference | `03-09b-ltmle-by-hand.qmd` | L-TMLE by hand: an optional technical companion | 1,764 | 155 | 1 | 1 |
| Part III: Longitudinal Causal Inference | `03-03b-adherence-shift-methods.qmd` | Adherence, Forgiveness, and Distribution-Shift Interventions | 4,851 | 567 | 2 | 2 |
| Part IV: Diagnostics and Sensitivity Analysis | `03-05-advanced-diagnostics.qmd` | Diagnostics in Targeted Learning | 14,214 | 1,015 | 2 | 0 |
| Part IV: Diagnostics and Sensitivity Analysis | `03-05b-sensitivity-analysis.qmd` | Sensitivity analysis and estimand adaptation | 9,358 | 459 | 3 | 0 |
| Part IV: Diagnostics and Sensitivity Analysis | `03-15-missing-data-measurement-error.qmd` | Missing Data and Measurement Error | 2,441 | 134 | 2 | 1 |
| Part IV: Diagnostics and Sensitivity Analysis | `03-08-staged-clean-room.qmd` | Staged and Clean-Room Designs for Real-World Evidence | 5,712 | 270 | 3 | 3 |
| Part V: Putting It All Together | `05-01-applied-lmtp-workflow.qmd` | An Applied Longitudinal Analysis with LMTP | 3,024 | 244 | 1 | 0 |
| Part VI: Special Topics | `03-04-effect-modification.qmd` | Effect Modification and Heterogeneous Treatment Effects | 5,240 | 210 | 1 | 1 |
| Part VI: Special Topics | `03-04b-interactions-rwe.qmd` | Estimating Interactions in Real-World Evidence Research | 6,593 | 122 | 0 | 5 |
| Part VI: Special Topics | `03-04c-optimal-treatment-regimes.qmd` | Optimal Treatment Regimes and Policy Learning | 2,911 | 104 | 2 | 0 |
| Part VI: Special Topics | `03-11-time-to-event-competing-risks.qmd` | Time-to-Event, Censoring, and Competing Risks with Targeted Learning | 9,117 | 737 | 5 | 6 |
| Part VI: Special Topics | `03-06-rwd-meets-rct-hybrid-designs.qmd` | Hybrid Designs, Transportability, and Data Fusion | 9,556 | 622 | 2 | 1 |
| Part VI: Special Topics | `03-14-identification-beyond-exchangeability.qmd` | Identification Beyond Conditional Exchangeability | 2,734 | 39 | 1 | 0 |
| Synthesis | `04-03-case-study-synthesis.qmd` | Lessons from the Antiretroviral Therapy Case Study | 1,311 | 24 | 0 | 1 |
| Appendices | `glossary.qmd` | Glossary of abbreviations and terms | 2,139 | 0 | 0 | 0 |
| Appendices | `notation.qmd` | Notation cheat sheet | 1,283 | 0 | 0 | 0 |
| Appendices | `anotated_bibliography.Rmd` | Annotated Bibliography | 360 | 0 | 0 | 0 |
| Appendices | `other_resources.Rmd` | Other Resources | 824 | 0 | 0 | 0 |
| **Total** | | | **138,233** | **7,730** | | |

## Part totals

| Part | Prose words | Code lines | Share of prose |
|---|---|---|---|
| Front matter | 9,495 | 494 | 7% |
| Part I: Foundations | 15,695 | 637 | 11% |
| Part II: Core Estimators | 24,711 | 1,540 | 18% |
| Part III: Longitudinal Causal Inference | 11,515 | 1,079 | 8% |
| Part IV: Diagnostics and Sensitivity Analysis | 31,725 | 1,878 | 23% |
| Part V: Putting It All Together | 3,024 | 244 | 2% |
| Part VI: Special Topics | 36,151 | 1,834 | 26% |
| Synthesis | 1,311 | 24 | 1% |
| Appendices | 4,606 | 0 | 3% |

## Front matter


### `index.qmd` — Welcome!

Total: 1,863 prose words, 50 code lines, 0 figures, 0 tables.

- L5 Welcome! — 1 words
- L8 **This is a draft** — 156 words
- L16 **Interactive version** — 177 words
- L25 **Who is this book for?** — 121 words
- L31 **How to use this book** — 402 words, 19 code
- L72 **License, citation, and version** — 107 words
- L86 **Running case study** — 54 words
- L96 **Part I: Foundations** — 130 words
- L107 **Part II: Core Estimators** — 149 words
- L120 **Part III: Longitudinal Causal Inference** — 109 words
- L131 **Part IV: Diagnostics and Sensitivity Analysis** — 157 words
- L142 **Part V: Putting It All Together** — 21 words
- L150 **Part VI: Special Topics** — 1 words
- L153 **In development** — 182 words
- L168 **Synthesis** — 37 words
- L176 **Appendices** — 59 words
- L187 **Package installations** — 0 words, 31 code

### `00-short-course.qmd` — Short Course: Causal Inference with Targeted Learning

Total: 4,536 prose words, 309 code lines, 4 figures, 0 tables.

- L5 Short Course: Causal Inference with Targeted Learning — 14 words, 8 code
- L20 **Workshop at a glance** — 270 words
- L30 **Prerequisites and setup** — 129 words, 19 code
- L59 **Simplifications in the teaching data** — 89 words
- L64 **Notation and glossary** — 110 words
- L82 **Agenda** — 133 words
- L95 **Module 1 (~50 min): The Causal Roadmap and identification** — 627 words in section (290 before subsections, 21 code, 1 fig; 21 code lines in section)
  - L137 Identification: three assumptions — 337 words
- L154 **Exercise 1.1: map the variables and stress-test an assumption** — 179 words, 2 code
- L175 **Module 2 (~60 min): Point-treatment estimation on the HAART cohort** — 1,051 words in section (78 before subsections; 91 code lines in section)
  - L179 G-computation in three steps — 164 words, 12 code
  - L200 IPTW: the treatment-model counterpart — 211 words, 25 code, 1 fig
  - L239 TMLE by hand — 370 words, 35 code
  - L294 Software TMLE and a by-hand check — 71 words, 19 code
  - L322 Super Learner: flexible outcome and treatment models — 157 words
- L327 **Exercise 2.1: give TMLE a richer learner library** — 102 words, 16 code
- L359 **Module 3 (~60 min): Longitudinal causal inference and treatment-confounder feedback** — 534 words in section (0 before subsections; 71 code lines in section)
  - L361 Limits of standard regression — 187 words, 25 code, 1 fig
  - L395 Longitudinal g-computation by hand — 347 words, 46 code
- L460 **Exercise 3.1: one regression for a time-varying confounder** — 213 words
- L473 **Module 4 (~50 min): Realistic interventions with `lmtp`, plus diagnostics** — 718 words in section (0 before subsections; 81 code lines in section)
  - L475 Motivation for modified treatment policies — 400 words, 68 code
  - L554 Positivity diagnostics — 318 words, 13 code, 1 fig
- L579 **Exercise 4.1: change the shift magnitude** — 176 words
- L592 **Wrap-up** — 145 words in section (34 before subsections; 0 code lines in section)
  - L596 Where to go next — 111 words
- L607 **What comes next** — 46 words

### `00-case-study.qmd` — Running Case Study: Antiretroviral Therapy, HIV Progression, and Longitudinal Confounding

Total: 3,096 prose words, 135 code lines, 3 figures, 2 tables.

- L5 Running Case Study: Antiretroviral Therapy, HIV Progression, and Longitudinal Confounding — 6 words
- L10 **Learning objectives** — 113 words, 8 code
- L31 **Clinical and epidemiologic motivation** — 255 words
- L40 **Why this example is useful** — 220 words
- L53 **The observed data** — 667 words in section (107 before subsections, 4 code; 41 code lines in section)
  - L66 Variable dictionary — 417 words, 1 tbl
  - L92 Example patient trajectories — 88 words, 37 code, 1 fig
  - L139 Cohort summary of baseline characteristics — 55 words
- L144 **Immortal time bias in the point-treatment version** — 198 words, 28 code, 1 tbl
- L184 **The causal question** — 491 words
- L207 **The target trial** — 292 words
- L225 **Causal structure** — 360 words in section (0 before subsections; 58 code lines in section)
  - L227 A simplified DAG for point-treatment chapters — 98 words, 26 code, 1 fig
  - L262 The longitudinal DAG: treatment-confounder feedback — 194 words, 32 code, 1 fig
  - L309 Mapping the DAG to the observed data — 68 words
- L314 **Limitations of standard approaches** — 101 words
- L319 **Other questions this cohort will answer** — 270 words
- L334 **Sources** — 75 words
- L340 **What comes next** — 48 words

## Part I: Foundations


### `01-01-regression-vs-causal.qmd` — Regression and Causal Effects

Total: 2,447 prose words, 101 code lines, 1 figures, 1 tables.

- L5 Regression and Causal Effects — 326 words
- L20 **Learning objectives** — 78 words, 8 code
- L41 **Regression coefficients and causal effects** — 441 words in section (295 before subsections; 8 code lines in section)
  - L51 Motivating example: HAART and HIV mortality — 146 words, 8 code
- L71 **Immortal time in the simplified cohort** — 116 words, 7 code
- L86 **The hazard ratio as an effect measure** — 218 words
- L100 **The counterfactual framework** — 210 words
- L116 **Failures of regression adjustment** — 1 words
- L119 **Bias from model misspecification** — 683 words in section (451 before subsections, 78 code, 1 fig, 1 tbl; 78 code lines in section)
  - L217 Treatment-confounder feedback — 232 words
- L225 **Summary** — 1 words
- L228 **Key takeaways** — 148 words
- L237 **Check your understanding** — 170 words
- L246 **What comes next** — 55 words

### `01-02-causal-roadmap.qmd` — The Causal Roadmap

Total: 5,596 prose words, 89 code lines, 1 figures, 0 tables.

- L5 The Causal Roadmap — 23 words
- L12 **Learning objectives** — 95 words, 12 code
- L39 **Immortal time bias in statin studies** — 158 words
- L51 **Summary** — 40 words
- L55 **Why use a Causal Roadmap?** — 222 words
- L64 **Mapping to commonly cited roadmap formulations** — 315 words, 25 code
- L113 **Step 1: Define the causal question using a target trial protocol** — 681 words in section (92 before subsections; 38 code lines in section)
  - L117 Start with the target trial protocol — 321 words
  - L138 Common biases prevented by target trial thinking — 177 words
  - L148 Simulation of immortal time bias — 91 words, 38 code
- L195 **Step 2: Specify the causal model** — 231 words, 14 code, 1 fig
- L234 **Step 3: Define the target causal estimand** — 443 words
- L262 **Step 4: Link the causal estimand to the observed data (identification)** — 830 words in section (72 before subsections; 0 code lines in section)
  - L268 Assumption 1: Consistency — 90 words
  - L278 Assumption 2: Exchangeability — 148 words
  - L291 Assumption 3: Positivity — 193 words
  - L303 Assumption 4: No interference between patients — 327 words
- L319 **Direction of bias** — 130 words
- L327 **Replacing counterfactuals with observables** — 71 words
- L345 **Causal estimand vs. statistical estimand** — 135 words
- L354 **Step 5: Statistical estimation** — 171 words
- L362 **Step 6: Sensitivity analysis** — 307 words
- L377 **Step 7: Interpretation** — 101 words
- L383 **Pre-specification and the clean-room workflow** — 327 words
- L391 **Running example: antiretroviral therapy cohort** — 471 words in section (64 before subsections; 0 code lines in section)
  - L395 Applying the roadmap to the HAART question — 407 words
- L418 **Check your understanding** — 782 words
- L469 **What comes next** — 63 words

### `01-03-specifying-the-estimand.qmd` — Specifying the Estimand

Total: 4,156 prose words, 307 code lines, 2 figures, 3 tables.

- L6 Specifying the Estimand — 167 words, 8 code
- L26 **Learning objectives** — 67 words
- L35 **The five attributes** — 281 words, 1 tbl
- L56 **Intercurrent events** — 311 words, 1 tbl
- L77 **Censoring as part of the estimator** — 109 words
- L82 **Four estimands in one cohort** — 560 words, 90 code, 1 fig
- L208 **Estimands when treatment switching is informative** — 1,302 words, 177 code, 1 fig, 1 tbl
- L433 **When the intercurrent event is death** — 443 words, 32 code
- L492 **Principal strata** — 217 words
- L501 **From causal estimand to statistical estimand** — 145 words
- L508 **Check your understanding** — 403 words
- L532 **Sources and further reading** — 105 words
- L545 **What comes next** — 46 words

### `01-04-design-and-time-zero.qmd` — Design and Time Zero in Registry Data

Total: 3,496 prose words, 140 code lines, 2 figures, 2 tables.

- L6 Design and Time Zero in Registry Data — 136 words, 8 code
- L26 **Learning objectives** — 76 words
- L35 **New-user and prevalent-user designs** — 259 words
- L44 **Choosing the washout length** — 75 words
- L49 **Choosing the comparator** — 298 words
- L60 **Time zero for combination therapy** — 38 words
- L65 **Repeated eligibility** — 302 words
- L78 **Grace periods and immortal time** — 855 words in section (388 before subsections; 99 code lines in section)
  - L90 Simulation of immortal time and its correction — 467 words, 99 code, 1 fig
- L216 **Mapping continuous records onto a time grid** — 638 words, 33 code, 1 fig, 1 tbl
- L281 **The design table** — 164 words, 1 tbl
- L298 **Check your understanding** — 439 words
- L322 **Sources and further reading** — 147 words
- L336 **What comes next** — 69 words

## Part II: Core Estimators


### `02-01-gcomputation.qmd` — Outcome Modeling and Standardization (G-Computation)

Total: 2,974 prose words, 125 code lines, 1 figures, 2 tables.

- L5 Outcome Modeling and Standardization (G-Computation) — 6 words
- L9 **Learning objectives** — 272 words
- L28 **Identification assumptions** — 95 words
- L40 **Implementation example: HIV antiretroviral therapy cohort** — 151 words, 6 code
- L63 **Step-by-step g-computation** — 48 words in section (0 before subsections; 5 code lines in section)
  - L65 Step 1: Fit an outcome model — 48 words, 5 code
- L78 **Pitfall** — 533 words in section (51 before subsections; 47 code lines in section)
  - L83 Step 2: Predict counterfactual outcomes — 128 words, 8 code
  - L100 Step 3: Standardize (averaging over the population) — 170 words, 22 code, 1 fig, 1 tbl
  - L136 Beyond the risk difference: Relative risk and prevented fraction — 184 words, 17 code, 1 tbl
- L165 **Prevented fraction or attributable fraction: match the formula to the direction of the effect** — 100 words
- L171 **Why g-computation works** — 64 words
- L184 **Marginal risk difference vs. conditional log-odds ratio** — 144 words
- L197 **Diagnostics for g-computation** — 1 words
- L200 **Model misspecification** — 410 words in section (136 before subsections; 25 code lines in section)
  - L205 Simulation: a misspecified outcome model — 274 words, 25 code
- L244 **Poor positivity** — 188 words, 4 code
- L263 **Pitfall** — 59 words
- L271 **Practical note** — 56 words
- L277 **Super Learner** — 179 words, 22 code
- L313 **Inference for g-computation** — 193 words, 16 code
- L342 **Summary** — 53 words
- L349 **Check your understanding** — 355 words
- L374 **What comes next** — 67 words

### `02-02-iptw.qmd` — Inverse Probability of Treatment Weighting (IPTW)

Total: 3,305 prose words, 146 code lines, 2 figures, 0 tables.

- L5 Inverse Probability of Treatment Weighting (IPTW) — 6 words
- L10 **Learning objectives** — 148 words
- L22 **Intuition: Reweighting to mimic a trial** — 67 words
- L27 **Definition: The propensity score** — 109 words
- L47 **Identification using IPTW** — 1 words
- L50 **The IPTW identification result** — 152 words
- L71 **Data example** — 56 words, 7 code
- L89 **Estimating the propensity score** — 83 words, 26 code, 1 fig
- L131 **Reading the propensity score overlap plot** — 147 words
- L146 **Constructing IPTW weights** — 546 words in section (136 before subsections, 9 code; 31 code lines in section)
  - L166 Stabilized weights — 410 words, 22 code, 1 fig
- L221 **Estimating the average treatment effect (ATE) via IPTW** — 443 words in section (18 before subsections; 19 code lines in section)
  - L225 Direct weighted mean of outcomes — 342 words, 8 code
  - L252 Weighted regression model — 83 words, 11 code
- L274 **Comparing IPTW and g-computation** — 212 words, 8 code
- L299 **Diagnostics and practical tips** — 125 words in section (0 before subsections; 8 code lines in section)
  - L302 Check propensity score overlap — 114 words
  - L306 Check weights — 11 words, 8 code
- L322 **Extreme weights** — 203 words in section (160 before subsections; 16 code lines in section)
  - L335 Consider truncation — 43 words, 16 code
- L361 **The truncation trade-off: Bias vs. variance** — 266 words
- L385 **Simulation: poor overlap and the variance of IPTW** — 281 words, 31 code
- L436 **Summary** — 1 words
- L439 **Chapter takeaways** — 69 words
- L449 **Check your understanding** — 343 words
- L474 **What comes next** — 47 words

### `02-03-doubly-robust-tmle.qmd` — Doubly Robust Estimators and Targeted Learning (AIPW + TMLE)

Total: 5,016 prose words, 284 code lines, 3 figures, 0 tables.

- L5 Doubly Robust Estimators and Targeted Learning (AIPW + TMLE) — 13 words
- L11 **Learning objectives** — 111 words
- L23 **Why doubly robust estimators?** — 96 words
- L29 **AIPW and TMLE** — 347 words
- L45 **Uses of the efficient influence function** — 195 words
- L57 **Influence functions** — 299 words
- L68 **AIPW: The one-step doubly robust estimator** — 1 words
- L71 **What makes AIPW "doubly robust"?** — 299 words in section (201 before subsections; 0 code lines in section)
  - L84 Formula — 98 words
- L102 **HIV antiretroviral therapy cohort** — 56 words, 7 code
- L118 **Fit outcome and propensity score models** — 63 words, 12 code
- L139 **Compute AIPW estimator** — 88 words, 8 code
- L158 **TMLE: The substitution doubly robust estimator** — 142 words
- L170 **TMLE step by step** — 111 words, 9 code
- L198 **Definition: The clever covariate** — 840 words in section (776 before subsections, 23 code; 81 code lines in section)
  - L270 The targeting step in the HAART example — 64 words, 58 code, 1 fig
- L340 **TMLE inference: Standard errors and confidence intervals** — 129 words
- L359 **When is EIF-based inference valid?** — 398 words, 35 code, 1 fig
- L416 **AIPW vs TMLE: A detailed comparison** — 671 words in section (15 before subsections; 8 code lines in section)
  - L420 What is the same — 158 words
  - L431 What is different, and why — 351 words, 8 code
  - L462 When to prefer which — 147 words
- L473 **Numerical side-by-side on the HAART cohort** — 119 words, 21 code
- L505 **Bias and coverage in repeated samples** — 198 words, 68 code, 1 fig
- L589 **Summary** — 1 words
- L592 **Key takeaways** — 839 words in section (115 before subsections, 2 code; 35 code lines in section)
  - L608 Check your understanding — 414 words
  - L646 Software implementation (R) — 255 words, 33 code
  - L695 What comes next — 55 words

### `02-04-superlearner.qmd` — Super Learner: Ensemble Machine Learning

Total: 4,939 prose words, 461 code lines, 1 figures, 1 tables.

- L5 Super Learner: Ensemble Machine Learning — 11 words
- L11 **Learning objectives** — 359 words
- L29 **How to read this chapter (core vs optional on a first pass)** — 124 words
- L43 **Role of cross-validation** — 173 words
- L48 **Ensembles and single selected models** — 134 words
- L71 **The oracle selector** — 294 words
- L82 **How Super Learner works** — 18 words
- L87 **The Super Learner algorithm** — 279 words
- L106 **Simulated data** — 112 words, 46 code
- L168 **Hand-coding Super Learner from scratch** — 492 words in section (17 before subsections; 138 code lines in section)
  - L172 Define candidate learners — 26 words, 43 code
  - L222 Create cross-validation folds — 24 words, 5 code
  - L234 Generate cross-validated predictions — 73 words, 33 code
  - L281 Evaluate each learner's cross-validated risk — 136 words, 16 code
  - L309 Fit the metalearner (non-negative least squares) — 92 words, 11 code
  - L329 Refit on full data and form the ensemble — 19 words, 14 code
  - L350 Compare the ensemble to individual learners — 105 words, 16 code
- L377 **Using the `SuperLearner` package** — 213 words, 30 code, 1 tbl
- L428 **Package outputs** — 30 words
- L439 **The metalearner and its loss function** — 271 words in section (116 before subsections; 21 code lines in section)
  - L457 Mean squared error (Brier score) — 22 words
  - L463 Negative log-likelihood (binomial deviance) — 86 words, 11 code
  - L486 AUC (rank loss) — 46 words, 10 code
  - L507 Practical guidance for causal inference — 1 words
- L510 **Metalearner choice for causal inference** — 94 words
- L516 **Which loss function for which nuisance model?** — 88 words
- L530 **Customizing the learner library** — 210 words in section (0 before subsections; 35 code lines in section)
  - L532 What learners are available? — 12 words, 3 code
  - L542 Creating custom learners with different tuning parameters — 198 words, 32 code
- L584 **Library design principles** — 166 words in section (124 before subsections; 14 code lines in section)
  - L592 Using screening wrappers — 42 words, 14 code
- L615 **Evaluating Super Learner: `CV.SuperLearner`** — 158 words, 23 code, 1 fig
- L654 **Super Learner in the causal inference pipeline** — 452 words in section (37 before subsections; 130 code lines in section)
  - L658 Simulated treatment and outcome data — 22 words, 37 code
  - L702 Estimate nuisance functions with Super Learner — 48 words, 28 code
  - L739 Generate predictions for TMLE — 131 words, 28 code
  - L777 TMLE targeting step — 145 words, 21 code
  - L810 Inference via the efficient influence curve — 69 words, 16 code
- L836 **Super Learner + TMLE pipeline** — 84 words
- L849 **Using the `tmle` package with Super Learner** — 189 words, 14 code
- L878 **Practical recommendations** — 1 words
- L881 **A recommended Super Learner library for pharmacoepidemiology** — 274 words in section (64 before subsections, 8 code; 8 code lines in section)
  - L905 Practical tips — 210 words
- L921 **Summary** — 1 words
- L924 **Key takeaways** — 712 words in section (124 before subsections; 2 code lines in section)
  - L935 Check your understanding — 467 words
  - L974 Sources and further reading — 59 words
  - L981 What comes next — 62 words, 2 code

### `02-05-advanced-tmle.qmd` — Advanced TMLE: Cross-Validated, Collaborative, and Adaptive

Total: 4,099 prose words, 231 code lines, 1 figures, 1 tables.

- L1 Advanced TMLE: Cross-Validated, Collaborative, and Adaptive — 6 words
- L6 **Learning objectives** — 233 words, 10 code
- L41 **Motivation for the three variants** — 178 words
- L52 **When standard TMLE can fail** — 168 words
- L66 **CV-TMLE: Cross-validated TMLE** — 1,308 words in section (0 before subsections; 154 code lines in section)
  - L68 The intuition — 385 words
  - L87 CV-TMLE vs. double machine learning — 187 words
  - L100 When to use CV-TMLE — 105 words
  - L108 Implementation in R — 631 words, 154 code, 1 fig, 1 tbl
- L304 **C-TMLE: Collaborative TMLE** — 184 words in section (0 before subsections; 0 code lines in section)
  - L306 The intuition — 184 words
- L315 **The collaboration principle** — 550 words in section (101 before subsections; 45 code lines in section)
  - L327 When to use C-TMLE — 100 words
  - L335 Scalable C-TMLE — 138 words
  - L342 Implementation in R — 211 words, 45 code
- L398 **A-TMLE: Adaptive TMLE** — 289 words in section (58 before subsections; 0 code lines in section)
  - L402 The intuition — 231 words
- L415 **Efficiency of A-TMLE relative to TMLE** — 346 words in section (193 before subsections; 22 code lines in section)
  - L424 When to use A-TMLE — 92 words
  - L432 Software — 61 words, 22 code
- L462 **Choosing among TMLE variants** — 1 words
- L465 **Decision guide** — 127 words
- L481 **Comparison table: Standard TMLE, CV-TMLE, C-TMLE, A-TMLE** — 88 words
- L497 **Check your understanding** — 421 words
- L529 **Sources and further reading** — 158 words
- L543 **What comes next** — 42 words

### `03-02-positivity-overlap.qmd` — Positivity, Overlap, and Data Support

Total: 4,378 prose words, 293 code lines, 3 figures, 0 tables.

- L5 (before first heading) — 5 words, 5 code
- L16 Positivity, Overlap, and Data Support — 0 words
- L18 **An example from pharmacoepidemiology** — 232 words
- L43 **Learning objectives** — 65 words
- L56 **What positivity means** — 549 words in section (0 before subsections; 0 code lines in section)
  - L58 Intuition first — 108 words
  - L69 Formal definition — 35 words
  - L82 Connection to identification — 100 words
  - L98 Positivity with continuous or high-dimensional covariates — 306 words
- L112 **Structural vs. practical positivity violations** — 243 words in section (47 before subsections; 0 code lines in section)
  - L119 Structural violations — 88 words
  - L135 Practical violations — 108 words
- L152 **Adjustment sets and positivity** — 50 words
- L162 **How to diagnose positivity problems** — 677 words in section (57 before subsections; 109 code lines in section)
  - L169 Simulate data with a positivity gap — 58 words, 42 code
  - L221 Propensity score density plots — 137 words, 21 code, 1 fig
  - L259 Numerical overlap summaries — 104 words, 12 code
  - L281 Identifying problematic covariate strata — 72 words, 12 code
  - L306 A reusable data-support report — 249 words, 22 code
- L352 **How positivity problems affect different estimators** — 228 words in section (137 before subsections, 10 code; 36 code lines in section)
  - L377 IPTW: extreme weights — 91 words, 26 code
- L416 **Effect of extreme weights on the estimate** — 381 words in section (49 before subsections; 25 code lines in section)
  - L424 G-computation: extrapolation — 156 words, 10 code
  - L453 TMLE: clever covariate instability — 176 words, 15 code
- L493 **Practical responses to positivity violations** — 659 words in section (35 before subsections; 57 code lines in section)
  - L499 Redefine the target population — 96 words, 13 code
  - L526 Weight truncation with sensitivity analysis — 212 words, 44 code, 1 fig
  - L592 Modified treatment policies (shift interventions) — 58 words
  - L601 A remedies decision guide — 206 words
  - L615 What to report — 52 words
- L628 **Effective sample size** — 292 words in section (32 before subsections; 16 code lines in section)
  - L634 Formula — 15 words
  - L646 Code — 133 words, 16 code
  - L673 Threshold guidance — 112 words
- L685 **Limits of the effective sample size** — 34 words
- L694 **Running example: antiretroviral therapy cohort** — 171 words, 28 code, 1 fig
- L735 **Positivity in the longitudinal setting** — 212 words, 16 code
- L766 **Summary** — 1 words
- L769 **Chapter summary** — 139 words
- L795 **Check your understanding** — 371 words
- L853 **What comes next** — 69 words, 1 code

## Part III: Longitudinal Causal Inference


### `03-07-longitudinal-td-confounding.qmd` — Longitudinal Causal Inference and Time-Dependent Confounding

Total: 3,025 prose words, 265 code lines, 5 figures, 0 tables.

- L6 Longitudinal Causal Inference and Time-Dependent Confounding — 6 words
- L11 **Learning objectives** — 92 words, 13 code
- L35 **Why longitudinal treatments are different** — 161 words
- L41 **Treatment-confounder feedback in the HIV cohort** — 350 words, 52 code, 1 fig
- L109 **The HIV cohort: Our running example** — 253 words
- L129 **Why standard regression fails** — 640 words in section (43 before subsections; 200 code lines in section)
  - L133 The treatment-confounder feedback loop — 59 words, 18 code, 1 fig
  - L158 Adjusting for a time-varying confounder — 69 words
  - L162 Conditioning on $L_1$, step by step — 288 words, 182 code, 3 fig
  - L374 What about GEE, mixed models, or covariate-adjusted regression? — 181 words
- L380 **Counterfactual notation for longitudinal interventions** — 318 words
- L396 **Identification assumptions** — 314 words
- L416 **Why g-methods are needed** — 392 words
- L440 **Preview of L-TMLE and LMTP** — 192 words in section (20 before subsections; 0 code lines in section)
  - L444 L-TMLE for standard longitudinal interventions — 61 words
  - L448 LMTP for realistic adherence interventions — 111 words
- L454 **Check your understanding** — 191 words
- L472 **Sources and further reading** — 69 words
- L480 **What comes next** — 47 words

### `03-09-illustrated-ltmle.qmd` — Longitudinal TMLE: Concepts and Intuition

Total: 1,875 prose words, 92 code lines, 1 figures, 0 tables.

- L6 Longitudinal TMLE: Concepts and Intuition — 6 words
- L11 **Learning objectives** — 59 words, 14 code
- L36 **Where this chapter fits** — 78 words
- L41 **The causal question** — 181 words, 20 code, 1 fig
- L71 **Simulated data** — 146 words, 19 code
- L102 **Sequential regression** — 304 words, 10 code
- L130 **Sequential regression in words** — 252 words
- L143 **Why the naive regression is biased** — 77 words, 12 code
- L165 **Positivity limits of static regimes** — 225 words
- L176 **Package implementation** — 235 words, 17 code
- L207 **Check your understanding** — 204 words
- L232 **Sources and further reading** — 55 words
- L240 **What comes next** — 53 words

### `03-09b-ltmle-by-hand.qmd` — L-TMLE by hand: an optional technical companion

Total: 1,764 prose words, 155 code lines, 1 figures, 1 tables.

- L6 L-TMLE by hand: an optional technical companion — 6 words
- L11 **Learning objectives** — 53 words
- L19 **Optional / advanced chapter** — 81 words, 10 code
- L37 **Setup: simulated data** — 101 words, 29 code
- L79 **Phase A: estimate the treatment mechanisms** — 199 words, 15 code
- L107 **Phase B: sequential outcome regression (backwards)** — 159 words in section (0 before subsections; 7 code lines in section)
  - L109 Step 2a: model the final outcome — 47 words, 3 code
  - L121 Step 2b: earlier time points — 112 words, 4 code
- L135 **Phase C: targeting for double robustness** — 400 words in section (82 before subsections; 21 code lines in section)
  - L139 Target at time 2 — 175 words, 10 code
  - L165 Target at time 1 — 143 words, 11 code
- L186 **The final L-TMLE estimate** — 54 words, 3 code
- L200 **The efficient influence curve** — 111 words
- L216 **Comparing estimators** — 219 words, 70 code, 1 fig
- L301 **Sequential double robustness** — 178 words, 1 tbl
- L318 **Scaling to T time points** — 94 words
- L331 **Sources** — 57 words
- L339 **What comes next** — 52 words

### `03-03b-adherence-shift-methods.qmd` — Adherence, Forgiveness, and Distribution-Shift Interventions

Total: 4,851 prose words, 567 code lines, 2 figures, 2 tables.

- L6 Adherence, Forgiveness, and Distribution-Shift Interventions — 6 words
- L11 **Learning objectives** — 47 words, 9 code
- L31 **Overview** — 327 words, 23 code, 1 fig
- L69 **The clinical question** — 173 words
- L87 **Why this needs a causal method** — 137 words, 22 code
- L119 **The data-generating process** — 571 words, 104 code
- L251 **Why naive adherence analysis is biased** — 381 words, 69 code, 1 fig
- L336 **Estimands and estimators** — 441 words, 18 code
- L377 **LMTP estimation** — 883 words in section (72 before subsections; 115 code lines in section)
  - L381 Shared setup — 95 words, 15 code
  - L403 Static regime: a point on the forgiveness curve — 71 words, 16 code
  - L428 Feasible capped additive shift — 363 words, 40 code
  - L493 Cross-regimen risk difference: the forgiveness estimand — 160 words, 22 code
  - L524 Quantile shift intervention — 122 words, 22 code
- L556 **The forgiveness curve** — 147 words
- L571 **Interpretation** — 182 words
- L582 **Connection to mediation** — 121 words
- L587 **Estimating the treatment-switching estimands** — 1,326 words in section (124 before subsections; 207 code lines in section)
  - L591 The simulation and the data layout — 256 words, 86 code
  - L689 Interventions and learners — 199 words, 33 code
  - L731 Sequentially doubly robust fits — 368 words, 40 code, 1 tbl
  - L792 Principal stratum — 379 words, 48 code, 1 tbl
- L857 **Sources and further reading** — 39 words
- L865 **What comes next** — 70 words

## Part IV: Diagnostics and Sensitivity Analysis


### `03-05-advanced-diagnostics.qmd` — Diagnostics in Targeted Learning

Total: 14,214 prose words, 1,015 code lines, 2 figures, 0 tables.

- L4 (before first heading) — 5 words
- L7 Diagnostics in Targeted Learning — 8 words
- L11 **Summary** — 293 words
- L24 **Learning objectives** — 128 words, 8 code
- L50 **A diagnostic framework for targeted learning** — 226 words
- L66 **Diagnosing identifiability assumptions** — 339 words in section (69 before subsections; 0 code lines in section)
  - L72 Exchangeability (no unmeasured confounding) — 270 words
- L89 **Practical DAG review protocol** — 2,469 words in section (1,063 before subsections, 16 code; 82 code lines in section)
  - L157 Positivity and overlap — 1,406 words, 66 code, 1 fig
- L317 **Positivity diagnostics across estimators** — 827 words in section (263 before subsections; 0 code lines in section)
  - L332 Consistency and intervention definition — 564 words
- L360 **Nuisance model diagnostics** — 3,170 words in section (211 before subsections; 272 code lines in section)
  - L370 Super Learner diagnostics — 1,115 words, 103 code
  - L535 Outcome regression diagnostics — 1,039 words, 82 code, 1 fig
  - L671 Treatment mechanism diagnostics — 805 words, 87 code
- L810 **Covariate selection for the propensity model** — 170 words
- L819 **Doubly robust and EIF-based diagnostics** — 1,654 words in section (36 before subsections; 152 code lines in section)
  - L823 Efficient influence function structure — 244 words
  - L843 Empirical mean of the EIF as a diagnostic — 250 words, 28 code
  - L884 Variance decomposition and outlier influence — 240 words, 65 code
  - L965 Targeting step convergence in TMLE — 435 words, 27 code
  - L1011 Failure modes of AIPW versus TMLE — 449 words, 32 code
- L1068 **Estimator performance diagnostics** — 1,882 words in section (72 before subsections; 204 code lines in section)
  - L1072 Finite-sample bias and Monte Carlo diagnostics — 438 words, 50 code
  - L1149 Bootstrap diagnostics — 359 words, 47 code
  - L1213 Influence curve stability and normality — 331 words, 36 code
  - L1266 Small-sample corrections — 390 words, 26 code
  - L1309 Comparative diagnostics across estimators — 292 words, 45 code
- L1372 **When asymptotic normality is unreliable** — 333 words
- L1391 **Longitudinal and dynamic regime diagnostics** — 1,413 words in section (100 before subsections; 167 code lines in section)
  - L1395 Time-specific positivity diagnostics — 257 words, 42 code
  - L1448 Cumulative weight diagnostics — 184 words, 43 code
  - L1506 Stabilized weight diagnostics — 242 words, 15 code
  - L1540 Sequential double robustness in L-TMLE — 306 words, 30 code
  - L1587 Diagnostics for modified treatment policies and stochastic interventions — 324 words, 37 code
- L1641 **Diagnostic priorities** — 191 words
- L1655 **Running example: antiretroviral therapy cohort** — 218 words, 44 code
- L1710 **Check your understanding** — 647 words
- L1749 **Sources and further reading** — 132 words
- L1765 **Software implementation (R)** — 34 words, 86 code
- L1858 **What comes next** — 75 words

### `03-05b-sensitivity-analysis.qmd` — Sensitivity analysis and estimand adaptation

Total: 9,358 prose words, 459 code lines, 3 figures, 0 tables.

- L6 Sensitivity analysis and estimand adaptation — 6 words
- L11 **Summary** — 206 words
- L20 **Learning objectives** — 96 words
- L31 **Sensitivity analysis for unmeasured confounding** — 708 words, 48 code
- L119 **E-value interpretation guide** — 50 words
- L132 **Limitations of the E-value** — 888 words, 79 code, 2 fig
- L257 **Sensitivity analysis frameworks** — 1,730 words in section (86 before subsections; 126 code lines in section)
  - L261 Bias function sensitivity analysis — 295 words, 33 code, 1 fig
  - L311 Partial identification and bounding approaches — 287 words, 23 code
  - L353 Selection bias modeling — 219 words
  - L363 Sensitivity to weight truncation — 276 words, 37 code
  - L411 Sensitivity to learner library choice — 304 words, 33 code
  - L459 Separating statistical and causal uncertainty — 263 words
- L471 **Simulation-based design diagnostics** — 1,540 words in section (173 before subsections; 128 code lines in section)
  - L477 Outcome-blind simulation — 347 words, 78 code
  - L572 Bias under plausible data-generating processes — 229 words
  - L580 Support stress testing — 244 words, 50 code
  - L641 Sample size diagnostics under TMLE — 308 words
  - L651 Regulatory relevance of design diagnostics — 239 words
- L667 **Pre-registration of design diagnostics** — 117 words
- L682 **Estimand adaptation when diagnostics fail** — 1,331 words in section (112 before subsections; 23 code lines in section)
  - L686 Changing the estimand versus changing the estimator — 292 words
  - L696 Decision framework for estimand adaptation — 623 words, 23 code
  - L752 Mapping diagnostics to adaptations — 109 words
  - L769 Documenting estimand changes — 195 words
- L785 **Sensitivity analysis applied: antiretroviral therapy cohort** — 304 words, 12 code
- L815 **Reporting recommendations** — 1,410 words in section (48 before subsections; 43 code lines in section)
  - L819 Minimum required diagnostics — 213 words
  - L844 Essential plots and tables — 310 words, 43 code
  - L908 Documenting estimator tuning — 253 words
  - L922 Presenting sensitivity analyses — 325 words
  - L936 Communicating limitations and causal conclusions — 261 words
- L947 **Diagnostic reporting checklist** — 129 words
- L986 **Reporting and governance toolkit** — 141 words
- L1001 **Check your understanding** — 532 words
- L1031 **Sources and further reading** — 93 words
- L1041 **What comes next** — 77 words

### `03-15-missing-data-measurement-error.qmd` — Missing Data and Measurement Error

Total: 2,441 prose words, 134 code lines, 2 figures, 1 tables.

- L6 Missing Data and Measurement Error — 123 words, 8 code
- L26 **Learning objectives** — 64 words
- L35 **Missing data, informative visits, and measurement error** — 147 words, 1 tbl
- L50 **Missingness indicators in the causal graph** — 192 words
- L59 **The visit process carries information** — 86 words
- L64 **Methods for missing data** — 720 words in section (390 before subsections; 76 code lines in section)
  - L76 Simulation of the three methods — 330 words, 76 code, 1 fig
- L181 **Measurement error and misclassification** — 473 words in section (67 before subsections; 50 code lines in section)
  - L185 A mismeasured confounder leaves residual confounding — 191 words, 36 code, 1 fig
  - L233 A misclassified outcome attenuates by a known factor — 215 words, 14 code
- L263 **Check your understanding** — 445 words
- L287 **Sources and further reading** — 125 words
- L299 **What comes next** — 66 words

### `03-08-staged-clean-room.qmd` — Staged and Clean-Room Designs for Real-World Evidence

Total: 5,712 prose words, 270 code lines, 3 figures, 3 tables.

- L5 Staged and Clean-Room Designs for Real-World Evidence — 15 words
- L11 **Summary** — 137 words
- L16 **Learning objectives** — 183 words, 24 code
- L58 **The clean room** — 492 words
- L72 **The Causal Roadmap inside the clean room** — 517 words
- L101 **What `cleanTMLE` does** — 485 words, 1 tbl
- L124 **Limitations of `cleanTMLE`** — 70 words
- L130 **A simulated cohort with a known truth** — 457 words, 61 code
- L213 **The traditional blinded analysis** — 376 words, 37 code
- L267 **Summary of the traditional analysis** — 101 words
- L273 **The staged targeted-learning analysis** — 1,980 words in section (31 before subsections; 146 code lines in section)
  - L277 Stage 1: the analysis lock — 394 words, 32 code
  - L325 Stage 2: data support — 214 words, 12 code, 1 fig
  - L361 Stage 2b: estimator selection and stress testing — 653 words, 47 code, 1 fig
  - L438 Stage 3: residual confounding — 259 words, 7 code
  - L456 Review and documentation — 97 words, 4 code
  - L469 Stage 4: estimation — 269 words, 38 code, 1 fig, 2 tbl
  - L529 Sensitivity analysis after unmasking — 63 words, 6 code
- L544 **Comparison of the two designs** — 346 words
- L557 **Connections to other chapters** — 76 words
- L571 **Check your understanding** — 342 words
- L596 **Further reading** — 93 words, 2 code
- L611 **What comes next** — 42 words

## Part V: Putting It All Together


### `05-01-applied-lmtp-workflow.qmd` — An Applied Longitudinal Analysis with LMTP

Total: 3,024 prose words, 244 code lines, 1 figures, 0 tables.

- L6 An Applied Longitudinal Analysis with LMTP — 6 words
- L11 **Learning objectives** — 204 words, 8 code
- L34 **The causal question** — 291 words
- L45 **Why a simpler analysis would be inadequate** — 238 words
- L54 **Data setup** — 397 words in section (162 before subsections, 46 code; 59 code lines in section)
  - L110 Defining the dynamic rule — 160 words, 8 code
  - L130 Specifying the LMTP node structure — 75 words, 5 code
- L145 **Estimation with LMTP** — 417 words, 84 code
- L261 **Diagnostics and empirical support** — 511 words in section (55 before subsections; 49 code lines in section)
  - L265 Is the dynamic rule well-supported by the data? — 168 words, 14 code
  - L288 Propensity score overlap — 147 words, 22 code
  - L319 Effective sample size — 141 words, 13 code
- L342 **Interpretation** — 238 words
- L353 **Sensitivity and robustness checks** — 335 words in section (0 before subsections; 44 code lines in section)
  - L355 Alternative rule thresholds — 195 words, 44 code, 1 fig
  - L413 Nuisance model sensitivity — 140 words
- L418 **Lessons from this analysis** — 202 words
- L431 **Sources and further reading** — 146 words
- L446 **What comes next** — 39 words

## Part VI: Special Topics


### `03-04-effect-modification.qmd` — Effect Modification and Heterogeneous Treatment Effects

Total: 5,240 prose words, 210 code lines, 1 figures, 1 tables.

- L4 (before first heading) — 5 words
- L7 Effect Modification and Heterogeneous Treatment Effects — 273 words
- L17 **Scope: effect modification vs. interaction** — 179 words
- L28 **Learning objectives** — 106 words, 8 code
- L52 **Why study effect modification?** — 190 words
- L60 **Causal estimands for effect modification** — 42 words
- L65 **The conditional average treatment effect** — 195 words
- L96 **Identification assumptions** — 132 words
- L106 **A workflow for effect modification** — 189 words
- L123 **TMLE for subgroup-specific effects** — 390 words, 34 code
- L177 **TMLE for continuous effect modifiers** — 124 words
- L185 **Discovering heterogeneity: causal forests (exploratory)** — 220 words
- L192 **Caveats about causal forests** — 198 words
- L201 **Implementing causal forests in R** — 276 words in section (155 before subsections, 34 code; 46 code lines in section)
  - L245 Visualizing CATE vs. risk score — 121 words, 12 code, 1 fig
- L268 **Treatment-effect variable importance with TMLE** — 698 words in section (121 before subsections; 40 code lines in section)
  - L272 Overview — 87 words
  - L280 TMLE for variable importance — 157 words
  - L286 Implementation sketch — 80 words, 40 code
  - L335 Comparison with causal forests — 253 words, 1 tbl
- L351 **Caveats** — 37 words
- L357 **Subgrouping using CATE estimates** — 150 words, 16 code
- L384 **Choosing among the discovery tools** — 165 words
- L390 **Interpretation and reporting** — 1 words
- L393 **Multiple comparisons** — 191 words in section (90 before subsections; 0 code lines in section)
  - L398 Do not rank subgroup effects mechanically — 101 words
- L404 **Example: combining TMLE and causal forests** — 174 words, 16 code
- L433 **Running example: antiretroviral therapy cohort** — 460 words, 49 code
- L504 **Summary** — 1 words
- L507 **Key takeaways** — 191 words in section (113 before subsections; 0 code lines in section)
  - L515 Bridge to optimal treatment rules — 78 words
- L521 **Sources and further reading** — 182 words
- L538 **Check your understanding** — 400 words
- L561 **What comes next** — 71 words, 1 code

### `03-04b-interactions-rwe.qmd` — Estimating Interactions in Real-World Evidence Research

Total: 6,593 prose words, 122 code lines, 0 figures, 5 tables.

- L5 Estimating Interactions in Real-World Evidence Research — 6 words
- L10 **Learning objectives** — 53 words
- L18 **Summary** — 76 words
- L23 **Key takeaways** — 122 words, 8 code
- L45 **Why interaction matters in real-world evidence** — 209 words
- L52 **Scope of this chapter, and where effect modification lives** — 392 words
- L62 **From scientific question to causal estimand** — 484 words in section (56 before subsections; 0 code lines in section)
  - L66 Joint interventions and four counterfactual means — 98 words
  - L70 Additive interaction on the risk scale — 67 words
  - L82 RERI on the relative-risk scale — 107 words
  - L90 Multiplicative interaction as a secondary scale — 156 words, 1 tbl
- L106 **A toy example: computing interaction by hand** — 393 words, 1 tbl
- L144 **Design and identification** — 144 words in section (43 before subsections; 0 code lines in section)
  - L148 The target trial protocol for two exposures — 101 words
- L153 **Design challenges in two-drug and comorbidity-by-treatment analyses** — 834 words in section (263 before subsections; 0 code lines in section)
  - L163 Interaction must be estimated on a common target population — 219 words
  - L169 Identification assumptions for joint-intervention interaction — 87 words
  - L178 Positivity in interaction analyses — 265 words
- L192 **Joint positivity checklist** — 172 words
- L206 **Targeted learning for interaction** — 464 words in section (35 before subsections; 9 code lines in section)
  - L210 What TMLE is targeting here — 216 words, 9 code
  - L228 From estimand to estimator — 213 words
- L242 **Choosing and reporting the scale** — 685 words in section (220 before subsections; 0 code lines in section)
  - L253 Comparing interaction estimates across exposure pairs — 114 words
  - L257 Protective exposures require recoding — 141 words
  - L263 Time-to-event outcomes — 210 words
- L271 **Worked example: two binary exposures with TMLE and Super Learner** — 553 words in section (101 before subsections, 27 code; 89 code lines in section)
  - L307 Layer 1: plug-in g-computation with Super Learner — 95 words, 19 code
  - L335 Layer 2: the TMLE update and influence-curve inference — 217 words, 33 code, 1 tbl
  - L380 Diagnose overlap within joint exposure cells — 140 words, 10 code
- L403 **C-TMLE as a sensitivity analysis** — 124 words
- L409 **Multiplicity, reporting, and interpretation** — 93 words
- L414 **Checklist for a multi-interaction screen** — 262 words in section (108 before subsections; 0 code lines in section)
  - L424 Reporting essentials — 154 words
- L437 **Common pitfalls in interaction analyses** — 226 words in section (125 before subsections; 0 code lines in section)
  - L446 Sensitivity analyses — 101 words
- L452 **Software** — 283 words, 1 tbl
- L469 **Practical checklist** — 203 words, 1 tbl
- L488 **Time-varying interactions** — 499 words in section (70 before subsections; 15 code lines in section)
  - L492 Longitudinal TMLE for sustained-treatment interactions — 207 words, 15 code
  - L516 Marginal structural models and modified treatment policies — 222 words
- L524 **Conclusion** — 85 words
- L536 **What comes next** — 59 words
- L542 **Recommended reading** — 172 words, 1 code

### `03-04c-optimal-treatment-regimes.qmd` — Optimal Treatment Regimes and Policy Learning

Total: 2,911 prose words, 104 code lines, 2 figures, 0 tables.

- L6 Optimal Treatment Regimes and Policy Learning — 125 words, 8 code
- L26 **Learning objectives** — 124 words
- L37 **Treatment rules** — 153 words
- L44 **The value of a rule** — 344 words
- L59 **Identification** — 185 words
- L68 **Approaches to learning a rule** — 233 words
- L77 **Estimating the value** — 305 words
- L90 **Worked example: an individualized HAART-initiation rule** — 538 words in section (298 before subsections, 50 code, 1 fig; 96 code lines in section)
  - L166 An interpretable rule — 240 words, 46 code, 1 fig
- L235 **Limitations** — 203 words
- L244 **Software** — 79 words
- L249 **Connections to other chapters** — 118 words
- L254 **Check your understanding** — 351 words
- L278 **Sources and further reading** — 114 words
- L290 **What comes next** — 39 words

### `03-11-time-to-event-competing-risks.qmd` — Time-to-Event, Censoring, and Competing Risks with Targeted Learning

Total: 9,117 prose words, 737 code lines, 5 figures, 6 tables.

- L5 Time-to-Event, Censoring, and Competing Risks with Targeted Learning — 6 words
- L10 **Learning objectives** — 336 words
- L28 **Estimands for time-to-event outcomes** — 313 words in section (0 before subsections; 0 code lines in section)
  - L30 Example: heart failure hospitalization — 171 words
  - L42 Censoring at the competing event — 142 words
- L55 **One minus Kaplan-Meier as a risk under competing events** — 583 words in section (74 before subsections; 0 code lines in section)
  - L66 Three families of scientific questions — 257 words, 1 tbl
  - L80 Risk at time *t* (cumulative incidence), RMST, and the hazard ratio problem — 252 words
- L97 **Hazard ratios are not straightforward causal parameters** — 276 words, 10 code
- L128 **Core concepts** — 581 words in section (0 before subsections; 0 code lines in section)
  - L130 Vocabulary — 318 words, 1 tbl
  - L148 Notation — 34 words
  - L152 Cause-specific hazard — 39 words
  - L162 Subdistribution hazard — 60 words
  - L172 Cumulative incidence function (CIF) — 130 words
- L189 **Aalen-Johansen and one minus Kaplan-Meier compared** — 257 words in section (132 before subsections; 0 code lines in section)
  - L196 Interpretation — 125 words
- L205 **The Causal Roadmap for survival data** — 162 words
- L218 **Assumptions for each estimand** — 157 words
- L230 **ICH E9(R1) intercurrent events and censoring strategies** — 249 words, 1 tbl
- L245 **Censoring in the estimand and the estimator** — 74 words
- L251 **Estimands and causal interpretation** — 374 words in section (0 before subsections; 0 code lines in section)
  - L253 Total effect on cumulative incidence — 57 words
  - L263 Cause-specific hazard estimands — 63 words
  - L267 Hypothetical (controlled-direct-effect) estimands — 108 words
  - L277 Separable effects — 146 words
- L282 **Identifiability summary** — 222 words in section (79 before subsections; 0 code lines in section)
  - L294 Connecting competing risks to the Causal Roadmap — 143 words
- L305 **Reporting the competing event** — 65 words
- L311 **Choosing the method** — 364 words in section (88 before subsections; 16 code lines in section)
  - L317 Method comparison table — 239 words, 1 tbl
  - L332 Decision flowchart — 37 words, 16 code
- L356 **Informative censoring and IPCW** — 60 words
- L365 **Cumulative weight instability** — 107 words
- L378 **TMLE for competing risks** — 1,030 words in section (0 before subsections; 243 code lines in section)
  - L380 Why TMLE here — 173 words
  - L391 Target parameter and identification — 115 words
  - L409 Influence functions and targeted updates — 353 words
  - L440 Pseudo-code — 0 words, 31 code
  - L476 R implementation: `survtmle` — 52 words, 20 code
  - L505 A manual hazard-based prototype in R — 165 words, 60 code
  - L581 Python prototype — 28 words, 66 code
  - L657 Julia prototype — 19 words, 66 code
  - L733 Variance estimation and inference — 125 words
- L750 **Checking TMLE output** — 205 words in section (82 before subsections; 0 code lines in section)
  - L760 Continuous-time TMLE with `concrete` — 123 words
- L767 **Worked example: Survival TMLE with the ART cohort** — 667 words in section (99 before subsections; 185 code lines in section)
  - L771 Setup and data preparation — 110 words, 44 code
  - L824 Naive Kaplan-Meier — 75 words, 11 code, 1 fig
  - L844 Cumulative incidence with competing risks (Aalen-Johansen) — 68 words, 12 code, 1 fig
  - L863 Adjusted survival with IPTW — 76 words, 34 code, 1 fig
  - L906 TMLE for risk difference at time *t* — 122 words, 38 code
  - L953 Continuous-time TMLE with `concrete` — 117 words, 46 code
- L1009 **Applied example: Heart failure hospitalization with death as a competing event** — 556 words in section (44 before subsections; 221 code lines in section)
  - L1013 Simulate the cohort — 50 words, 63 code
  - L1083 Three estimands in the heart failure example — 153 words, 73 code, 1 fig
  - L1168 Stacked cumulative incidence by treatment — 45 words, 19 code
  - L1194 Manual cumulative incidence function — 137 words, 31 code
  - L1241 Adjusted absolute risk with TMLE — 127 words, 35 code
- L1289 **Diagnostics** — 384 words in section (0 before subsections; 62 code lines in section)
  - L1291 Weight trajectories and effective sample size — 61 words, 40 code, 1 fig
  - L1346 Censoring model calibration — 99 words, 22 code, 1 tbl
  - L1377 Broader diagnostic guidance — 224 words
- L1396 **Worked study scenarios** — 250 words, 1 tbl
- L1413 **Reporting guidance** — 120 words
- L1425 **Describing intercurrent events in regulatory documents** — 240 words in section (107 before subsections; 0 code lines in section)
  - L1434 Reusable interpretation template — 133 words
- L1443 **Reporting checklist** — 74 words
- L1455 **Default analysis strategy and decision checklist** — 106 words
- L1466 **Decision checklist: should I censor at the competing event?** — 107 words
- L1479 **Check your understanding** — 1 words
- L1482 **Questions** — 216 words
- L1498 **Answers** — 430 words
- L1514 **Glossary** — 360 words
- L1547 **Sources and further reading** — 156 words
- L1564 **What comes next** — 29 words

### `03-06-rwd-meets-rct-hybrid-designs.qmd` — Hybrid Designs, Transportability, and Data Fusion

Total: 9,556 prose words, 622 code lines, 2 figures, 1 tables.

- L5 Hybrid Designs, Transportability, and Data Fusion — 16 words
- L11 **In development** — 17 words
- L16 **Learning objectives** — 173 words
- L34 **Why combine RCT and RWD?** — 219 words in section (65 before subsections; 0 code lines in section)
  - L38 Precision — 61 words
  - L48 Generalizability — 65 words
  - L58 Feasibility and ethics — 28 words
- L68 **Three design strategies** — 74 words in section (0 before subsections; 0 code lines in section)
  - L70 External control arms — 74 words
- L75 **Challenges of external controls** — 414 words in section (152 before subsections; 0 code lines in section)
  - L89 Augmented control arms — 189 words
  - L102 Transportability and generalizability — 73 words
- L108 **Identification assumptions in hybrid settings** — 27 words
- L113 **Assumption: No unmeasured confounding (for external / observational arms)** — 33 words
- L119 **Assumption: Common support (overlap)** — 53 words
- L125 **Assumption: Consistency across sources** — 361 words
- L144 **Transportability and generalizability** — 324 words in section (0 before subsections; 0 code lines in section)
  - L146 Clarifying the targets: SATE vs PATE vs site-specific effects — 193 words
  - L162 Why naive generalization fails — 131 words
- L179 **The transportability assumption** — 305 words in section (65 before subsections; 0 code lines in section)
  - L183 Assumptions for transportability — 135 words
  - L207 Methods for transportability — 105 words
- L224 **IOSW limitations** — 725 words in section (264 before subsections, 31 code; 183 code lines in section)
  - L283 Diagnostics for covariate shift — 160 words, 99 code, 2 fig
  - L404 Worked example: SATE vs PATE divergence — 137 words, 53 code
  - L466 Connection to ES-CV-TMLE and A-TMLE — 164 words
- L477 **Naive pooling** — 358 words in section (0 before subsections; 0 code lines in section)
  - L479 A motivating scenario — 160 words
  - L487 Formalizing the bias — 102 words
  - L511 Bias-variance tradeoff — 96 words
- L522 **ES-CV-TMLE: Experiment-selector cross-validated TMLE** — 698 words in section (0 before subsections; 70 code lines in section)
  - L524 Idea — 195 words
  - L534 Algorithm step by step — 162 words
  - L545 Application: WASH Benefits example — 259 words, 70 code
  - L652 Interpreting ES-CV-TMLE output — 82 words
- L663 **A-TMLE: Adaptive TMLE** — 603 words in section (0 before subsections; 68 code lines in section)
  - L665 Idea — 223 words
  - L679 Algorithm step by step — 173 words
  - L689 Application: Simulated RCT + RWD — 115 words, 55 code
  - L761 Comparing results — 18 words, 13 code
  - L781 Interpreting A-TMLE output — 74 words
- L793 **When to use which method** — 315 words
- L821 **The RCT-only estimate** — 112 words
- L832 **Digital twins as prognostic covariates** — 2,421 words in section (118 before subsections; 165 code lines in section)
  - L836 A twin as a control-arm outcome regression — 214 words
  - L854 Uses of a twin in a trial analysis — 696 words, 1 tbl
  - L886 Simulating historical controls and a trial — 378 words, 53 code
  - L960 Estimates from one simulated trial — 480 words, 80 code
  - L1061 Bias and precision over repeated trials — 535 words, 32 code
- L1108 **Applied example: A simplified hybrid analysis in R** — 571 words in section (52 before subsections; 128 code lines in section)
  - L1112 Simulate an RCT and an RWD cohort — 76 words, 25 code
  - L1146 Compare source distributions — 61 words, 8 code
  - L1163 Three analyses: RCT only, RWD only, pooled — 127 words, 19 code
  - L1191 Covariate overlap diagnostic — 101 words, 11 code
  - L1211 Pooled TMLE — 154 words, 65 code
- L1294 **Practical diagnostics and considerations** — 242 words in section (0 before subsections; 8 code lines in section)
  - L1296 Harmonization — 41 words
  - L1300 Assess similarity between RCT and RWD — 30 words, 8 code
  - L1317 Pre-processing: Matching for overlap — 105 words
  - L1328 Diagnostics checklist — 66 words
- L1337 **Sensitivity analyses** — 117 words
- L1353 **When to use hybrid designs** — 39 words
- L1364 **When hybrid designs are inappropriate** — 140 words
- L1378 **Regulatory expectations** — 1 words
- L1381 **Reviewer expectations for hybrid RCT-RWD studies** — 183 words
- L1396 **Summary** — 1 words
- L1399 **Chapter takeaways** — 239 words
- L1415 **Check your understanding** — 274 words
- L1439 **Additional questions** — 140 words
- L1449 **Answers to additional questions** — 244 words
- L1460 **Sources and further reading** — 87 words
- L1470 **What comes next** — 30 words

### `03-14-identification-beyond-exchangeability.qmd` — Identification Beyond Conditional Exchangeability

Total: 2,734 prose words, 39 code lines, 1 figures, 0 tables.

- L6 Identification Beyond Conditional Exchangeability — 200 words
- L16 **Learning objectives** — 49 words
- L24 **Scope** — 51 words, 6 code
- L39 **Limits of conditional exchangeability** — 203 words
- L47 **Instrumental variables** — 640 words, 33 code, 1 fig
- L104 **Negative controls** — 292 words
- L114 **Proximal causal inference** — 420 words
- L130 **Choosing among strategies** — 323 words
- L144 **Connections to other chapters** — 63 words
- L148 **Sources and further reading** — 170 words
- L163 **Check your understanding** — 261 words
- L186 **What comes next** — 62 words

## Synthesis


### `04-03-case-study-synthesis.qmd` — Lessons from the Antiretroviral Therapy Case Study

Total: 1,311 prose words, 24 code lines, 0 figures, 1 tables.

- L5 Lessons from the Antiretroviral Therapy Case Study — 6 words
- L10 **Learning objectives** — 132 words, 8 code
- L29 **A naive analysis** — 101 words
- L33 **How the Causal Roadmap clarified the question** — 269 words
- L41 **Why time-dependent confounding required longitudinal methods** — 260 words
- L52 **What the example illustrates about real-world evidence analyses** — 178 words
- L69 **Summary** — 216 words, 16 code, 1 tbl
- L98 **Sources** — 101 words
- L109 **What comes next** — 48 words

## Appendices


### `glossary.qmd` — Glossary of abbreviations and terms

Total: 2,139 prose words, 0 code lines, 0 figures, 0 tables.

- L8 Glossary of abbreviations and terms — 98 words
- L14 **Causal framework and study design** — 751 words
- L60 **Identification assumptions** — 205 words
- L74 **Estimation** — 716 words
- L118 **Diagnostics and sensitivity analysis** — 173 words
- L130 **Clinical / pharmacoepidemiology** — 196 words

### `notation.qmd` — Notation cheat sheet

Total: 1,283 prose words, 0 code lines, 0 figures, 0 tables.

- L8 Notation cheat sheet — 115 words
- L14 **Observed data** — 113 words
- L26 **Longitudinal and special-setting symbols** — 244 words
- L47 **Potential outcomes and causal estimands** — 223 words
- L61 **Nuisance functions and the targeted-learning machinery** — 328 words
- L80 **Identification assumptions** — 132 words
- L92 **Estimators and tools** — 128 words

### `anotated_bibliography.Rmd` — Annotated Bibliography

Total: 360 prose words, 0 code lines, 0 figures, 0 tables.

- L8 Annotated Bibliography — 1 words
- L11 **In development** — 50 words
- L19 **Causal Roadmap and target trial emulation** — 74 words
- L35 **Estimand framework** — 16 words
- L42 **Core estimation methods** — 88 words
- L61 **Longitudinal methods** — 57 words
- L74 **Diagnostics and sensitivity analysis** — 31 words
- L84 **Regulatory guidance** — 23 words
- L94 **Suggested reading order** — 20 words

### `other_resources.Rmd` — Other Resources

Total: 824 prose words, 0 code lines, 0 figures, 0 tables.

- L8 Other Resources — 21 words
- L12 **Foundational textbooks (free online)** — 115 words
- L18 **Online courses and interactive tutorials** — 145 words
- L28 **Applied complements** — 35 words
- L33 **Software** — 441 words
- L71 **Research groups** — 35 words
- L76 **Workshops and community** — 32 words
