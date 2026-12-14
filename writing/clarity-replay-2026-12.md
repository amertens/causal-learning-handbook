# Carrying the December clarity edits over to the restructured book

14 December 2026. The clarity pass and the 260 settled decisions (see `clarity-decisions-2026-12.md` and `clarity-pass-2026-12.md`) were made on the chapter structure of 8 December. The book on GitHub had since been restructured (commit 342df56 of 10 December). This note records how the edits were carried over to the restructured sources. Line numbers in the two older records refer to the old structure.

## How it was done

1. A script compared each chapter before and after the edits and looked for the old text, word for word, anywhere in the restructured book. It placed 775 edits this way and could not place 668.
2. Reviewers read each of the 668 unplaced edits against the current text. They applied the edit where the sentence survived in reworded form and the fix still fit, and left it where the restructure had already dealt with the point or had removed the passage.
3. Each settled decision was checked against the current text, wherever its passage now lives.
4. The whole book was then checked for doubled sentences, cross-references without a label, new dashes, and citation keys missing from the bibliography, and both sites were rendered.

## The edits the script could not place

| Source chapters | Applied by a reviewer | Not needed or no longer fits | Passage no longer in the book |
|---|---|---|---|
| Front matter, short course, regression versus causal, estimand, design | 22 | 9 | 13 |
| Case study, roadmap, g-computation, IPTW | 16 | 16 | 61 |
| TMLE, Super Learner, advanced TMLE, positivity | 25 | 25 | 60 |
| Longitudinal chapters, adherence, missing data, applied workflow | 31 | 20 | 41 |
| Diagnostics and sensitivity analysis | 9 | 7 | 64 |
| Effect modification, interactions, optimal regimes | 24 | 5 | 61 |
| Survival, beyond exchangeability, synthesis, reference pages | 15 | 15 | 51 |
| Clean room and hybrid designs (out of the rendered book) | 9 | 15 | 54 |
| Total | 151 | 112 | 405 |

## The settled decisions

Of the 260 settled decisions, 147 are in place in the restructured book, 35 more were applied in this pass, 25 were superseded by a change the restructure made on the same point, and 53 concern a passage that is no longer in the book.

| Decision | Old chapter | Subject | Status |
|---|---|---|---|
| 1 | `index.qmd` | Book-map caption: "Most Part VI chapters stand alone" | applied in this pass: adapted to the new Part V |
| 2 | `index.qmd` | Figure box says "shift interventions" | applied in this pass: adapted to the new Part V |
| 3 | `index.qmd` | Advice for readers who already use g-methods | in place |
| 4 | `index.qmd` | What the Gilead gift supported | in place |
| 5 | `index.qmd` | "Clinical trial analysis" in the opening against the stated reader | in place |
| 6 | `index.qmd` | "Book" in two headings, "handbook" in the text | in place: the two index headings; "book" changed to "handbook" in the index and case study text the restructure wrote |
| 7 | `index.qmd` | "Super Learner" with and without "the" | in place |
| 8 | `00-short-course.qmd` | Code comment about "the original broken example" | in place |
| 9 | `00-short-course.qmd` | Printed label "Naive (biased):" for the pooled regression | in place |
| 10 | `00-short-course.qmd` | Module 4 is said to have a known truth that it never shows | in place: code comment in place; the sentence at line 28 was superseded |
| 11 | `00-short-course.qmd` | `A0` is a baseline covariate, but $A$ is the treatment | applied in this pass |
| 12 | `00-short-course.qmd` | "The safer default" has no comparator | in place |
| 13 | `00-short-course.qmd` | "The setup chunk below loads them" | applied in this pass |
| 14 | `00-case-study.qmd` | $Y_t$ and $C_t$ become $Y$ and $C$ in the next sentence | passage no longer in the book |
| 15 | `00-case-study.qmd` | Hernan, Brumback and Robins (2000) is typed, not cited | applied in this pass |
| 16 | `00-case-study.qmd` | "That guaranteed survival is the immortal time bias" | passage no longer in the book |
| 17 | `00-case-study.qmd` | "Treat everyone" against "treat no one" is not this chapter's contrast | passage no longer in the book |
| 18 | `00-case-study.qmd` | Confirm the reason given for comparing a dynamic with a static strategy | passage no longer in the book |
| 19 | `01-01-regression-vs-causal.qmd` | "Change only the quantity being estimated" and "the choice of estimand alone" | applied in this pass: one of its two sentences; the other was superseded |
| 20 | `01-01-regression-vs-causal.qmd` | Confirm "Read at face value" for "As stated" | superseded by the restructure |
| 21 | `01-01-regression-vs-causal.qmd` | Pointer to "Treatment-confounder feedback below" for confounding by indication | passage no longer in the book |
| 22 | `01-02-causal-roadmap.qmd` | Seven steps "following" a source the table gives five steps | passage no longer in the book: the roadmap chapter no longer has the comparison table |
| 23 | `01-02-causal-roadmap.qmd` | Does no interference hold for the running example? | applied in this pass: the running-example sentence; the infectious-disease bullet is gone |
| 24 | `01-02-causal-roadmap.qmd` | "Four tools do most of this work" | superseded by the restructure |
| 25 | `01-03-specifying-the-estimand.qmd` | Why the first cohort leaves out the while-on-treatment strategy | in place |
| 26 | `01-03-specifying-the-estimand.qmd` | Typed numbers: "16 and 34 deaths averted per thousand" and "nearly twice as often" | in place |
| 27 | `01-03-specifying-the-estimand.qmd` | Two captions use wording the text has dropped | in place |
| 28 | `01-04-design-and-time-zero.qmd` | What a design table says | in place |
| 29 | `01-04-design-and-time-zero.qmd` | Caption calls the design table "for the running case study" | superseded by the restructure |
| 30 | `01-04-design-and-time-zero.qmd` | "Monthly windows lose almost nothing" | in place |
| 31 | `01-04-design-and-time-zero.qmd` | "Ignorable" is not defined | in place |
| 32 | `01-04-design-and-time-zero.qmd` | Confirm the new opening of the paragraph on untreated comparators | in place |
| 33 | `01-04-design-and-time-zero.qmd` | "The treatment weights of @sec-iptw" as if already read | in place |
| 34 | `01-04-design-and-time-zero.qmd` | Repeated "X gives a benefit, and it costs..." sentences | in place |
| 35 | `01-04-design-and-time-zero.qmd` | "The treated arm therefore cannot contain an early death" | in place |
| 36 | `02-01-gcomputation.qmd` | "Nothing in the output indicates bias" next to "Always check residuals" | applied in this pass |
| 37 | `02-01-gcomputation.qmd` | The Super Learner section never states the comparison it sets up | superseded by the restructure |
| 38 | `02-02-iptw.qmd` | What exchangeability adds to the balancing property | in place |
| 39 | `02-02-iptw.qmd` | The gap is described on the covariate scale, the plot is on the propensity score scale | passage no longer in the book |
| 40 | `02-02-iptw.qmd` | "The weighted model" can be read as the regression named just before it | in place |
| 41 | `02-02-iptw.qmd` | Three names for the propensity score model (whole chapter) | applied in this pass |
| 42 | `02-03-doubly-robust-tmle.qmd` | Heading says "HAART example" over a simulation | superseded by the restructure |
| 43 | `02-03-doubly-robust-tmle.qmd` | Unannounced notation: $Q_n^0$ and $Q_1^*(W_i)$ | applied in this pass: the code annotation; the equation already uses the approved notation |
| 44 | `02-03-doubly-robust-tmle.qmd` | Caption opens with a headline fragment | in place |
| 45 | `02-03-doubly-robust-tmle.qmd` | EIF-based inference called an advantage of TMLE, then said to be shared with AIPW | in place |
| 46 | `02-03-doubly-robust-tmle.qmd` | Code annotations sit after the figure chunk, not after the chunk they annotate | in place |
| 47 | `02-03-doubly-robust-tmle.qmd` | Why TMLE's interval covers, and AIPW left out | in place: its pointer now goes to the cross-fitting section |
| 48 | `02-03-doubly-robust-tmle.qmd` | Subgroup effects: "re-aggregate $Q^*$ directly" against "needs its own targeting step" | passage no longer in the book |
| 49 | `02-03-doubly-robust-tmle.qmd` | Q4, cause 2 does not follow | passage no longer in the book |
| 50 | `02-03-doubly-robust-tmle.qmd` | "Almost any estimator ... can be rewritten ... as a simple average of one number per patient" | in place |
| 51 | `02-03-doubly-robust-tmle.qmd` | "none of the 500 replications" is typed | superseded by the restructure |
| 52 | `02-04-superlearner.qmd` | "Algorithm" names both the Super Learner procedure and a member of the library (whole chapter) | in place |
| 53 | `02-04-superlearner.qmd` | "Oracle property", "oracle selector", "oracle inequality", "oracle guarantee" | in place |
| 54 | `02-04-superlearner.qmd` | Callout title says "loss function", its table lists metalearners | in place |
| 55 | `02-04-superlearner.qmd` | `SL_lib` called a "Named character vector" | in place |
| 56 | `02-04-superlearner.qmd` | Annotation types the printed result of `sl_expanded` | in place |
| 57 | `02-04-superlearner.qmd` | Heading says "efficient influence curve", text says "efficient influence function" | passage no longer in the book |
| 58 | `02-04-superlearner.qmd` | Weight on the intercept-only learner: "no single interpretation" against "the signal may be weak" | superseded by the restructure |
| 59 | `02-04-superlearner.qmd` | Q3 answer: the dropped "out-of-the-box", and "ranking accuracy" next to "classification accuracy" | in place |
| 60 | `02-04-superlearner.qmd` | Positivity as "the one assumption" flexible fitting does not help | passage no longer in the book |
| 61 | `02-04-superlearner.qmd` | Text says `listWrappers()`, the chunk calls `listWrappers("SL")` | in place |
| 62 | `02-05-advanced-tmle.qmd` | "Holds ... the data ... fixed" over a table in which A-TMLE adds data | superseded by the restructure |
| 63 | `02-05-advanced-tmle.qmd` | Several names for the non-trial data source, and "RCT" against "trial" | passage no longer in the book |
| 64 | `02-05-advanced-tmle.qmd` | The chunk prints a "---" dash and a comparison the prose then makes | in place |
| 65 | `02-05-advanced-tmle.qmd` | Code comment says A-TMLE "requires the tlverse ecosystem or custom code" | passage no longer in the book |
| 66 | `02-05-advanced-tmle.qmd` | "Falls back to" against "falls back toward" the trial-only estimate | passage no longer in the book |
| 67 | `02-05-advanced-tmle.qmd` | Plot title "Three doubly robust estimators, same data" | applied in this pass |
| 68 | `02-05-advanced-tmle.qmd` | Typed descriptions of computed output: "agree to the third decimal place" and "differ very little" | in place: second sentence; the first is superseded by the restructure's inline R |
| 69 | `02-05-advanced-tmle.qmd` | "Aggressive", "highly adaptive", and "flexible" for the same learners, with "adaptive" also naming A-TMLE (whole chapter) | in place |
| 70 | `03-02-positivity-overlap.qmd` | Names for the interventions that ease positivity | applied in this pass: the table cell; the prose is superseded |
| 71 | `03-02-positivity-overlap.qmd` | Structural branch in the answer to Question 2 | in place |
| 72 | `03-02-positivity-overlap.qmd` | Pooled effective sample size in Question 3 | in place |
| 73 | `03-02-positivity-overlap.qmd` | Second analogy for positivity | in place |
| 74 | `03-02-positivity-overlap.qmd` | Number of checklist flags the cohort trips | in place |
| 75 | `03-02-positivity-overlap.qmd` | What the empty stratum shows about the simulation's design | superseded by the restructure |
| 76 | `03-02-positivity-overlap.qmd` | How to read the propensity score quantile table | passage no longer in the book |
| 77 | `03-02-positivity-overlap.qmd` | "A single ESS pooled over both arms would not show this" | passage no longer in the book |
| 78 | `03-07-longitudinal-td-confounding.qmd` | Whether the two-period example treats ART or adherence | superseded by the restructure: the restructure rewrote the two-period example as adherence, with a changed simulation; see Open points |
| 79 | `03-07-longitudinal-td-confounding.qmd` | "A longer follow-up" between a two-year example and a 9-month question | in place |
| 80 | `03-07-longitudinal-td-confounding.qmd` | "Time-Dependent" in the title, "time-varying" in the text | in place |
| 81 | `03-07-longitudinal-td-confounding.qmd` | Visit index of the CD4 node in @fig-hiv-feedback | passage no longer in the book |
| 82 | `03-07-longitudinal-td-confounding.qmd` | "Covariate-adjusted regression" in a heading whose text no longer mentions it | in place |
| 83 | `03-07-longitudinal-td-confounding.qmd` | "A choice", "the dilemma", "the treatment-confounder feedback problem" | passage no longer in the book |
| 84 | `03-07-longitudinal-td-confounding.qmd` | "All three assumptions are harder to satisfy" | passage no longer in the book |
| 85 | `03-07-longitudinal-td-confounding.qmd` | Which part of the g-computation formula does what | in place |
| 86 | `03-07-longitudinal-td-confounding.qmd` | Two names for the two terms of the estimand | in place |
| 87 | `03-07-longitudinal-td-confounding.qmd` | "In both cases it helps to ask what each method would converge to" | passage no longer in the book |
| 88 | `03-07-longitudinal-td-confounding.qmd` | "Would otherwise have taken" for the natural value of treatment | passage no longer in the book |
| 89 | `03-09b-ltmle-by-hand.qmd` | "Step 2a" and "Step 2b" with no Step 1 | in place |
| 90 | `03-09b-ltmle-by-hand.qmd` | Which model has the $A_1 \times A_2$ interaction | applied in this pass |
| 91 | `03-09b-ltmle-by-hand.qmd` | Names for the backwards procedure | in place |
| 92 | `03-09b-ltmle-by-hand.qmd` | Names for the regime | in place |
| 93 | `03-09b-ltmle-by-hand.qmd` | Four consecutive paragraphs built on "so" | in place |
| 94 | `03-03b-adherence-shift-methods.qmd` | Diagram and code comment against the data-generating code | in place: diagram and caption; the code comment was applied in this pass in _data/simulate-adherence-cohort.R |
| 95 | `03-03b-adherence-shift-methods.qmd` | Caption: which drug lowers adherence, and the sentence on forgiveness | in place |
| 96 | `03-03b-adherence-shift-methods.qmd` | Name and citation for the source methods study | applied in this pass |
| 97 | `03-03b-adherence-shift-methods.qmd` | Names for the feasible shift | applied in this pass |
| 98 | `03-03b-adherence-shift-methods.qmd` | When the cap applies | in place |
| 99 | `03-03b-adherence-shift-methods.qmd` | What "the forgiveness estimand" is | applied in this pass |
| 100 | `03-03b-adherence-shift-methods.qmd` | Deleted sentence: "name the estimand before choosing the adjustment" | in place |
| 101 | `03-03b-adherence-shift-methods.qmd` | Fourth statement that the curve is well estimated only away from the extremes | applied in this pass |
| 102 | `03-03b-adherence-shift-methods.qmd` | "This section estimates those risks" | superseded by the restructure: the restructure reports its own numbers or wording |
| 103 | `03-03b-adherence-shift-methods.qmd` | Bolded term "regimen forgiveness" against the definition "A drug is forgiving" | in place |
| 104 | `03-03b-adherence-shift-methods.qmd` | "Virologic control" has no node in the figure | in place |
| 105 | `03-03b-adherence-shift-methods.qmd` | "Arm" in the paragraph after the cross-regimen code | applied in this pass |
| 106 | `03-03b-adherence-shift-methods.qmd` | "Differ only in the outcome columns, the treatment columns and the shift" | in place |
| 107 | `03-05-advanced-diagnostics.qmd` | Effective sample size: text says per arm, chunk computes it pooled | passage no longer in the book |
| 108 | `03-05-advanced-diagnostics.qmd` | Code comment names the wrong ratio | passage no longer in the book |
| 109 | `03-05-advanced-diagnostics.qmd` | "Influence curve" and "efficient influence function (EIF)" for one object | passage no longer in the book |
| 110 | `03-05-advanced-diagnostics.qmd` | "Therefore ... all the major estimators" after "IPTW does not use it" | passage no longer in the book |
| 111 | `03-05-advanced-diagnostics.qmd` | Residual means are zero by construction, and the text reads them as a diagnostic | in place |
| 112 | `03-05-advanced-diagnostics.qmd` | "Discrete Super Learner" used before it is glossed | in place |
| 113 | `03-05-advanced-diagnostics.qmd` | Heading names a property L-TMLE lacks, and "therefore" has no premise (heading at line 1538; line 1542) | in place |
| 114 | `03-05-advanced-diagnostics.qmd` | Mean of the stabilized weights: which model has to be right | in place |
| 115 | `03-05-advanced-diagnostics.qmd` | Direction of /epsilon_t/ across time points | in place |
| 116 | `03-05-advanced-diagnostics.qmd` | Two references typed by hand in Sources | in place |
| 117 | `03-05-advanced-diagnostics.qmd` | "Near-positivity violation" and "practical positivity violation" | applied in this pass |
| 118 | `03-05-advanced-diagnostics.qmd` | Idioms in five sentences | in place |
| 119 | `03-05-advanced-diagnostics.qmd` | "Both estimators" for a quantity defined for AIPW only | passage no longer in the book |
| 120 | `03-05-advanced-diagnostics.qmd` | "Targeting steps" for adding covariates in C-TMLE | in place |
| 121 | `03-05-advanced-diagnostics.qmd` | History written as both $\bar{H}_t$ and $H_t$ | applied in this pass |
| 122 | `03-05-advanced-diagnostics.qmd` | Product from t = 0 to T against the code's T | superseded by the restructure: the code it changed was rewritten |
| 123 | `03-05-advanced-diagnostics.qmd` | "These methods" for one method | in place |
| 124 | `03-05-advanced-diagnostics.qmd` | "Buys little and is rarely worth it" | in place |
| 125 | `03-05b-sensitivity-analysis.qmd` | E-value for the confidence limit is the smaller one, not the larger | in place |
| 126 | `03-05b-sensitivity-analysis.qmd` | Three untestable assumptions where there are two | in place |
| 127 | `03-05b-sensitivity-analysis.qmd` | Names for the bias parameters and the adjusted estimate | in place |
| 128 | `03-05b-sensitivity-analysis.qmd` | Library tiers in the text against the code | in place |
| 129 | `03-05b-sensitivity-analysis.qmd` | Statistical and causal uncertainty defined twice | passage no longer in the book |
| 130 | `03-05b-sensitivity-analysis.qmd` | "Root mean squared error" that the chunk does not record | passage no longer in the book |
| 131 | `03-05b-sensitivity-analysis.qmd` | "Outcome model" for both the simulated truth and the estimator's fit | passage no longer in the book |
| 132 | `03-05b-sensitivity-analysis.qmd` | "You" and "the analyst" | applied in this pass |
| 133 | `03-05b-sensitivity-analysis.qmd` | The symbol delta has three meanings | in place |
| 134 | `03-05b-sensitivity-analysis.qmd` | Cross-fitting and CV-TMLE, and the folds asked for twice | in place |
| 135 | `03-05b-sensitivity-analysis.qmd` | "Unlikely to be due to chance, given that the identification assumptions hold" | in place |
| 136 | `03-05b-sensitivity-analysis.qmd` | "This is the E-value's bounding factor put to a different use" | in place |
| 137 | `03-05b-sensitivity-analysis.qmd` | "A narrower condition than it sounds" | passage no longer in the book |
| 138 | `03-05b-sensitivity-analysis.qmd` | "The better move" with no comparison | in place |
| 139 | `03-15-missing-data-measurement-error.qmd` | Callout: what is repaired, what is predicted, and which bias | in place |
| 140 | `03-15-missing-data-measurement-error.qmd` | Typed results beside inline R | in place |
| 141 | `03-15-missing-data-measurement-error.qmd` | "Withholds" against "excluded" | in place |
| 142 | `03-15-missing-data-measurement-error.qmd` | Heading: what is attenuated | in place |
| 143 | `03-15-missing-data-measurement-error.qmd` | Caption: "a level many registry proxies would be pleased with" | in place |
| 144 | `03-15-missing-data-measurement-error.qmd` | "How far an estimate would have to move" | in place |
| 145 | `03-15-missing-data-measurement-error.qmd` | Names for the process that decides whether a value is recorded | in place |
| 146 | `03-08-staged-clean-room.qmd` | "Stage N" labels | in place |
| 147 | `03-08-staged-clean-room.qmd` | "Exports sixteen functions" | in place |
| 151 | `03-08-staged-clean-room.qmd` | Which diagnostic implicated the severe-renal stratum | in place |
| 152 | `03-08-staged-clean-room.qmd` | "The released record supports the claim" and "every decision" | in place |
| 159 | `05-01-applied-lmtp-workflow.qmd` | State the result after the support counts | superseded by the restructure: the restructure reports its own numbers or wording |
| 160 | `05-01-applied-lmtp-workflow.qmd` | State the result after the overlap table | superseded by the restructure: the restructure reports its own numbers or wording |
| 161 | `05-01-applied-lmtp-workflow.qmd` | State the result after the effective sample size | superseded by the restructure: the restructure reports its own numbers or wording |
| 162 | `05-01-applied-lmtp-workflow.qmd` | State the result of the threshold comparison | applied in this pass |
| 163 | `05-01-applied-lmtp-workflow.qmd` | Bold leads in the four lessons | applied in this pass: two of the four leads; the other two were in place |
| 164 | `05-01-applied-lmtp-workflow.qmd` | Code comment on probabilities near 1 | superseded by the restructure: the restructure reports its own numbers or wording |
| 165 | `05-01-applied-lmtp-workflow.qmd` | Two cohorts called "simulated" | passage no longer in the book |
| 166 | `05-01-applied-lmtp-workflow.qmd` | "Dynamic rule" and "modified treatment policy" | superseded by the restructure: the restructure reports its own numbers or wording |
| 167 | `05-01-applied-lmtp-workflow.qmd` | "The diagnostics below are how you examine them" | in place |
| 168 | `05-01-applied-lmtp-workflow.qmd` | Deaths per 100 patients against a risk difference as a proportion | superseded by the restructure: the restructure reports its own numbers or wording |
| 169 | `05-01-applied-lmtp-workflow.qmd` | "Therefore" with no premise | in place |
| 170 | `05-01-applied-lmtp-workflow.qmd` | The diagnostics listed in lesson 3 | in place |
| 171 | `03-04-effect-modification.qmd` | "Than the effect itself" | in place |
| 172 | `03-04-effect-modification.qmd` | Three statements of the combined workflow | passage no longer in the book |
| 173 | `03-04-effect-modification.qmd` | $ATE_{\text{age<75}}$ inside the CATE callout | in place |
| 174 | `03-04-effect-modification.qmd` | "TMLE" for the subgroup estimator and for the estimator inside te-VIM | applied in this pass |
| 175 | `03-04-effect-modification.qmd` | "One-step", "one-step estimating-equation", "EE" | in place |
| 176 | `03-04-effect-modification.qmd` | "Optimal treatment rules" against the next chapter's "regimes" | passage no longer in the book |
| 177 | `03-04-effect-modification.qmd` | "You" and "the analyst" | in place |
| 178 | `03-04-effect-modification.qmd` | Deleted paragraph on which estimator carries out step 4 | in place |
| 179 | `03-04b-interactions-rwe.qmd` | The scale example uses a baseline risk group | passage no longer in the book |
| 180 | `03-04b-interactions-rwe.qmd` | "The same relative-risk reduction" | passage no longer in the book |
| 181 | `03-04b-interactions-rwe.qmd` | "Adds the TMLE update" against "is not an update of `Q_fit`" | passage no longer in the book |
| 182 | `03-04b-interactions-rwe.qmd` | Heading "Longitudinal TMLE for sustained-treatment interactions" | passage no longer in the book |
| 183 | `03-04b-interactions-rwe.qmd` | Names for the joint-exposure groups | applied in this pass |
| 184 | `03-04b-interactions-rwe.qmd` | "Modest" and "curated" for the Super Learner library | passage no longer in the book |
| 185 | `03-04b-interactions-rwe.qmd` | Names for the treatment model | in place |
| 186 | `03-04b-interactions-rwe.qmd` | "Influence curve" and "influence function" | in place |
| 187 | `03-04b-interactions-rwe.qmd` | "What comes next" points backward | superseded by the restructure |
| 188 | `03-04b-interactions-rwe.qmd` | $W_1$ named before it is introduced | in place |
| 189 | `03-04b-interactions-rwe.qmd` | "Wald tests on derived contrasts assuming independence" | in place |
| 190 | `03-04c-optimal-treatment-regimes.qmd` | "Undefined" then "not unique"; "naive" then "plug-in" intervals | in place |
| 191 | `03-04c-optimal-treatment-regimes.qmd` | "Reintroduces the bias of @sec-estimand" | in place |
| 192 | `03-04c-optimal-treatment-regimes.qmd` | Result of the held-out comparison | in place |
| 193 | `03-04c-optimal-treatment-regimes.qmd` | Code labels `CATE rule` and "Learned rule" | in place |
| 194 | `03-04c-optimal-treatment-regimes.qmd` | Label `median estimated benefit` | in place |
| 195 | `03-04c-optimal-treatment-regimes.qmd` | "Maximize estimated value" | passage no longer in the book |
| 196 | `03-04c-optimal-treatment-regimes.qmd` | "Policy", "rule", "regime" | applied in this pass |
| 197 | `03-04c-optimal-treatment-regimes.qmd` | "Benefit" for the value of a rule | in place |
| 198 | `03-04c-optimal-treatment-regimes.qmd` | "What comes next" points backward | superseded by the restructure |
| 199 | `03-04c-optimal-treatment-regimes.qmd` | The printed tree has a second no-treatment leaf | superseded by the restructure: the new cohort's tree differs; the reading aid for the action codes was applied |
| 200 | `03-11-time-to-event-competing-risks.qmd` | Five questions, three families | in place |
| 201 | `03-11-time-to-event-competing-risks.qmd` | "Relapse" and "recurrence" | applied in this pass |
| 202 | `03-11-time-to-event-competing-risks.qmd` | Heading "Risk at time *t* (cumulative incidence), RMST, and the hazard ratio problem" | superseded by the restructure |
| 203 | `03-11-time-to-event-competing-risks.qmd` | "True competing event" | in place |
| 204 | `03-11-time-to-event-competing-risks.qmd` | SUSTAIN-6 analysis labels against the ICH E9(R1) strategy names | applied in this pass |
| 205 | `03-11-time-to-event-competing-risks.qmd` | Undefined symbols in the IPCW formula | in place |
| 206 | `03-11-time-to-event-competing-risks.qmd` | "Conditional on the measured history" | in place |
| 207 | `03-11-time-to-event-competing-risks.qmd` | Names for $\psi_a(\tau)$ | applied in this pass |
| 208 | `03-11-time-to-event-competing-risks.qmd` | The three ESS rules of thumb | passage no longer in the book |
| 209 | `03-11-time-to-event-competing-risks.qmd` | "Rarely decision-relevant" against "no decision depends on" | passage no longer in the book |
| 210 | `03-11-time-to-event-competing-risks.qmd` | How competing events are handled, in the reporting list | passage no longer in the book |
| 211 | `03-11-time-to-event-competing-risks.qmd` | Heading "Worked example: Survival TMLE with the ART cohort" | passage no longer in the book |
| 212 | `03-11-time-to-event-competing-risks.qmd` | Heading "Weight trajectories and effective sample size" | passage no longer in the book |
| 213 | `03-11-time-to-event-competing-risks.qmd` | Plot title "Three estimands, three different numbers" | in place |
| 214 | `03-11-time-to-event-competing-risks.qmd` | "Observed-world" and "actual probability" | passage no longer in the book |
| 215 | `03-11-time-to-event-competing-risks.qmd` | Typed references in the sources list | in place |
| 216 | `03-11-time-to-event-competing-risks.qmd` | Deleted sentence on `concrete` (after the `survtmle` chunk, line 499; old line 503) | in place |
| 217 | `03-11-time-to-event-competing-risks.qmd` | Deleted closing line of the regulatory-documents callout | in place |
| 219 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | Four steps in the list, six in the pseudocode | passage no longer in the book |
| 221 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | "The targeting step" when no listed step is a targeting step | in place |
| 222 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | What `nonparametric()` fits, and "same ... Super Learner libraries" | in place |
| 224 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | Which covariate distribution the RCT-ATE averages over | in place |
| 225 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | Does A-TMLE's gain depend on the size of the bias | passage no longer in the book |
| 226 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | "Instead of testing a global null" | passage no longer in the book |
| 227 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | "In the last three estimators" | in place |
| 228 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | Concurrent controls "to fit, check, and correct the twin" | in place |
| 232 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | "Audit trail requirements in pre-specified analyses" | in place |
| 236 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | Symbol $R$ for the number of simulated trials | superseded by the restructure |
| 237 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | Three bulleted openings turned into sentences | applied in this pass |
| 239 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | "Built for the case where it fails" and "Neither method relaxes assumption 4" | applied in this pass |
| 240 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | "Three mechanisms" or two | superseded by the restructure |
| 241 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | IOSW callout: "both problems concern how much information" | in place |
| 242 | `03-06-rwd-meets-rct-hybrid-designs.qmd` | Double robustness made conditional on the identification conditions | passage no longer in the book |
| 243 | `03-14-identification-beyond-exchangeability.qmd` | "The instrument's own conditions cannot be checked against the data" | in place |
| 244 | `03-14-identification-beyond-exchangeability.qmd` | Completeness conditions: "hard to verify" or "untestable" | passage no longer in the book |
| 245 | `03-14-identification-beyond-exchangeability.qmd` | "Conditional exchangeability" and "falsification test" as the chapter's terms | in place |
| 246 | `03-14-identification-beyond-exchangeability.qmd` | "When the effect varies across patients, they are not" | in place |
| 247 | `04-03-case-study-synthesis.qmd` | Heading says "time-dependent", body says "time-varying" | passage no longer in the book |
| 248 | `04-03-case-study-synthesis.qmd` | Four names for the cohort | in place: the first use; the other sentences were rewritten or removed by the restructure |
| 249 | `04-03-case-study-synthesis.qmd` | Objective refers to "the final estimate" | in place |
| 250 | `04-03-case-study-synthesis.qmd` | "Estimators of that estimand" against "without estimating the protocol's effect" | passage no longer in the book |
| 251 | `glossary.qmd` | "Near-positivity violations" in the C-TMLE entry | in place |
| 252 | `glossary.qmd` | "Without sample-splitting" in the HAL entry | in place |
| 253 | `glossary.qmd` | Why the handbook says HAART | in place |
| 254 | `glossary.qmd` | Causal gap "is nonzero whenever an identification assumption fails" | in place |
| 255 | `glossary.qmd` | Semicolon joining two clauses in the Positivity entry | in place |
| 256 | `notation.qmd` | Coding of the censoring indicator $C$ | in place |
| 257 | `notation.qmd` | TMLE entry: "its estimate stays in the valid range of the parameter" | in place |
| 258 | `notation.qmd` | $\Psi$ row: "target parameter", "estimand mapping", "statistical estimand" | in place |
| 259 | `notation.qmd` | Semicolons joining clauses in the $D(O)$ and estimate-marking rows | in place |
| 260 | `anotated_bibliography.Rmd` | Target trial entry | in place |
| 261 | `anotated_bibliography.Rmd` | E-value entry | in place |
| 262 | `anotated_bibliography.Rmd` | Three openers for one job | in place |
| 263 | `other_resources.Rmd` | Typed reference "(Mertens and colleagues)" | in place |
| 264 | `other_resources.Rmd` | Reading of "channel" | in place |
| 265 | `other_resources.Rmd` | `origami`, `hal9001` and the tlverse | in place |
| 266 | `other_resources.Rmd` | Heading says "free online" | in place |
| 267 | `other_resources.Rmd` | Semicolons joining clauses in the software list | applied in this pass |
| 268 | `other_resources.Rmd` | Topics of the Coursera course | in place |
| 269 | `other_resources.Rmd` | What `ltmle` reports | in place |
| 270 | `Captions with a closing phrase attached by a comma` | 00-short-course.qmd, `fig-sc-positivity` | in place |
| 271 | `Captions with a closing phrase attached by a comma` | 00-case-study.qmd, baseline table | superseded by the restructure |
| 272 | `Captions with a closing phrase attached by a comma` | 01-01-regression-vs-causal.qmd, `tbl-cox-vs-gcomp` | applied in this pass |
| 273 | `Captions with a closing phrase attached by a comma` | 02-05-advanced-tmle.qmd, estimates table | applied in this pass |
| 274 | `Captions with a closing phrase attached by a comma` | 03-07-longitudinal-td-confounding.qmd, `fig-dag-step1` | passage no longer in the book |
| 275 | `Captions with a closing phrase attached by a comma` | 03-03b-adherence-shift-methods.qmd, switching strategies table | in place |
| 276 | `Captions with a closing phrase attached by a comma` | 03-03b-adherence-shift-methods.qmd, principal stratum table | in place |
| 277 | `Captions with a closing phrase attached by a comma` | 03-04c-optimal-treatment-regimes.qmd, `fig-otr-cate` | applied in this pass |
| 278 | `Found while checking, not in the findings list` | 03-05-advanced-diagnostics.qmd: "Ensemble improvement" always prints 0% | in place |
| 279 | `Found while checking, not in the findings list` | Part numbers typed in running text (03-08 line 27, 03-15 line 301, and about ten other lines outside `index.qmd`) | in place |

The 19 decisions that were still open are unchanged. They are all in the clean-room chapter and the hybrid-designs chapter, which are out of the rendered book.

## Out of the rendered book

`_quarto.yml` comments out the clean-room chapter (`03-08`) and the hybrid-designs chapter (`03-06`), together with the two files the restructure split from the hybrid-designs chapter: the data-fusion appendix (`03-06b`) and the chapter on digital twins as prognostic covariates (`03-06c`). The last of these takes its notation and several cross-references from the hybrid-designs chapter and is marked as under active development. Sentences, table rows and glossary entries in the remaining chapters that pointed to these four files were removed or reworded.

## Open points

1. Decision 78 said the treatment in the two-period example of the longitudinal chapter is receiving ART, not adherence. The restructure rewrote that example, its simulation and its figure labels as adherence to ART. The restructure's version was kept. The chapter still says "sustained ART" in a few places beside "adherence".
2. The TMLE chapter has an unresolved citation placeholder for the FDA guidance on covariate adjustment (`[cite: FDA CDER and CBER, May 2023, ...]`), written by the restructure.
3. The diagnostics chapter uses "efficient influence curve" before it introduces "efficient influence function (EIF)"; the sentence that tied the two names together (decision 109) is no longer in the chapter.
4. Five files were stored with Windows line endings and stray carriage returns (`index.qmd`, `glossary.qmd`, `01-02-causal-roadmap.qmd`, `02-03-doubly-robust-tmle.qmd`, `03-02-positivity-overlap.qmd`). They are now stored like the other chapters, so the commit shows every line of them as changed.
