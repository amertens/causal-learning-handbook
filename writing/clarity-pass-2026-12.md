# Clarity pass, December 2026: every change, chapter by chapter

Each chapter of the live book went through sci-clarity once, in book order: a line editor that had not seen the draft marked the sentences that were hard to follow, the rewrites were applied, and a second pass read only the changed passages. This file lists every changed sentence (the line number is the line in the current source file), and then the findings that were not applied.

Only prose changed. Code chunks, chunk options, captions set in code, headings, math, citation keys, and cross-reference labels were not edited.

Follow-up on 14 December, after Andrew read this record. The heading "Welcome!" and the contact sentence in `index.qmd` were restored, so they no longer appear below. A rule against closing phrases attached by a comma (", with nothing to install") was added to the writing skills and applied here: 47 more sentences in 23 files were rewritten, and they are included in the lists below.

Second follow-up on 14 December. Andrew approved 70 of the numbered decisions in `writing/clarity-decisions-2026-12.md`, and they were applied; that file marks each one. Unlike the pass itself, these changes include code comments, six code chunks, one diagram, three captions, and two headings, each as the decision describes. The clean-room chapter (`03-08-staged-clean-room.qmd`) was taken out of the rendered book until the cleanTMLE paper is finished: it is commented out in `_quarto.yml`, its source is kept, and the sentences in other chapters that pointed to it were removed or now point to the clean-room section of the roadmap chapter.

Third follow-up on 14 December. Andrew approved the recommended option for most of the remaining decisions, and they were applied; the decisions file marks each one. Seven of them turned on a source, and each was checked before it was applied: the roadmap paper, the A-TMLE paper, the FDA guidance on externally controlled trials, the `ltmle` help page, the Coursera syllabus, the two Springer book pages, and the copy of the `atmle` package kept with the book. Three typed references were added to the Zotero collection from their DOIs and are now cited by key.

Fourth follow-up on 14 December. At Andrew's direction the hybrid-designs chapter (`03-06-rwd-meets-rct-hybrid-designs.qmd`) was also taken out of the rendered book until it is reviewed. It is commented out in `_quarto.yml`, its source is kept, and the sentences in other chapters that pointed to it were removed or reworded. Its A-TMLE example calls functions that the current `atmle` package no longer has.

Fifth follow-up on 14 December. Andrew approved the recommended option for the 105 decisions still open in the chapters that remain in the book, and they were applied. The only decisions now open are the 19 in the two chapters that are out of the rendered book.

| File | Chapter | Changed sentences or passages |
|---|---|---|
| `index.qmd` | Causal Learning Handbook | 25 |
| `00-short-course.qmd` | Short Course: Causal Inference with Targeted Learning | 58 |
| `00-case-study.qmd` | Running Case Study: Antiretroviral Therapy, HIV Progression, and Longitudinal Confounding | 37 |
| `01-01-regression-vs-causal.qmd` | Regression and Causal Effects | 17 |
| `01-02-causal-roadmap.qmd` | The Causal Roadmap | 47 |
| `01-03-specifying-the-estimand.qmd` | Specifying the Estimand | 43 |
| `01-04-design-and-time-zero.qmd` | Design and Time Zero in Registry Data | 31 |
| `02-01-gcomputation.qmd` | Outcome Modeling and Standardization (G-Computation) | 28 |
| `02-02-iptw.qmd` | Inverse Probability of Treatment Weighting (IPTW) | 36 |
| `02-03-doubly-robust-tmle.qmd` | Doubly Robust Estimators and Targeted Learning (AIPW + TMLE) | 50 |
| `02-04-superlearner.qmd` | Super Learner: Ensemble Machine Learning | 47 |
| `02-05-advanced-tmle.qmd` | Advanced TMLE: Cross-Validated, Collaborative, and Adaptive | 41 |
| `03-02-positivity-overlap.qmd` | Positivity, Overlap, and Data Support | 60 |
| `03-07-longitudinal-td-confounding.qmd` | Longitudinal Causal Inference and Time-Varying Confounding | 43 |
| `03-09-illustrated-ltmle.qmd` | Longitudinal TMLE: Concepts and Intuition | 17 |
| `03-09b-ltmle-by-hand.qmd` | L-TMLE by hand: an optional technical companion | 19 |
| `03-03b-adherence-shift-methods.qmd` | Adherence, Forgiveness, and Distribution-Shift Interventions | 68 |
| `03-05-advanced-diagnostics.qmd` | Diagnostics in Targeted Learning | 108 |
| `03-05b-sensitivity-analysis.qmd` | Sensitivity analysis and estimand adaptation | 71 |
| `03-15-missing-data-measurement-error.qmd` | Missing Data and Measurement Error | 33 |
| `03-08-staged-clean-room.qmd` | Staged and Clean-Room Designs for Real-World Evidence | 44 |
| `05-01-applied-lmtp-workflow.qmd` | An Applied Longitudinal Analysis with LMTP | 32 |
| `03-04-effect-modification.qmd` | Effect Modification and Heterogeneous Treatment Effects | 54 |
| `03-04b-interactions-rwe.qmd` | Estimating Interactions in Real-World Evidence Research | 48 |
| `03-04c-optimal-treatment-regimes.qmd` | Optimal Treatment Regimes and Policy Learning | 42 |
| `03-11-time-to-event-competing-risks.qmd` | Time-to-Event, Censoring, and Competing Risks with Targeted Learning | 102 |
| `03-06-rwd-meets-rct-hybrid-designs.qmd` | Hybrid Designs, Transportability, and Data Fusion | 102 |
| `03-14-identification-beyond-exchangeability.qmd` | Identification Beyond Conditional Exchangeability | 28 |
| `04-03-case-study-synthesis.qmd` | Lessons from the Antiretroviral Therapy Case Study | 18 |
| `glossary.qmd` | Glossary of abbreviations and terms | 16 |
| `notation.qmd` | Notation cheat sheet | 14 |
| `anotated_bibliography.Rmd` | Annotated Bibliography | 14 |
| `other_resources.Rmd` | Other Resources | 16 |

Total: 1409 changed sentences or passages in 33 files.

## Causal Learning Handbook (`index.qmd`)

1. Line 10
    - Before: This handbook is a draft and still under development. Chapters may be incomplete, and content can change substantially between versions.
    - After: Chapters of this handbook may be incomplete, and content can change substantially between versions.
2. Line 13
    - Before: This handbook introduces the **Causal Roadmap**, **Targeted Maximum Likelihood Estimation (TMLE)**, and the **Super Learner** for causal inference in epidemiology, with an emphasis on pharmacoepidemiology and clinical trial analysis.
    - After: This handbook introduces the **Causal Roadmap**, **Targeted Maximum Likelihood Estimation (TMLE)**, and **Super Learner** for causal inference in epidemiology, with an emphasis on pharmacoepidemiology and real-world evidence.
3. Line 13
    - Before: TMLE then estimates the quantity the roadmap has defined, and the Super Learner fits the models TMLE needs so that the answer does not depend on one parametric model being right.
    - After: TMLE then estimates the quantity the roadmap has defined, and Super Learner fits the models TMLE needs so that the answer does not depend on one parametric model being right.
4. Line 18
    - Before: An interactive version of this book runs R in your browser using [WebR](https://docs.r-wasm.org/webr/), with nothing to install.
    - After: An interactive version of this handbook runs R in your browser using [WebR](https://docs.r-wasm.org/webr/), so you do not need to install anything.
5. Line 18
    - Before: The Part II estimator chapters (g-computation, inverse probability weighting, doubly robust estimation, and Super Learner) have the most of these cells, because those are the chapters where you learn an estimator by changing it and running it again.
    - After: Most of these cells are in the Part II estimator chapters (g-computation, inverse probability weighting, doubly robust estimation, and Super Learner), because you learn an estimator by changing its code and running it again.
6. Line 18
    - Before: The first time you open it, allow a minute for R and its packages to download.
    - After: The first time you open the interactive version, allow a minute for R and its packages to download.
7. Line 23
    - Before: This handbook was written by [Andrew Mertens](mailto:amertens@berkeley.edu) as part of work for the [UC Berkeley Center for Targeted Machine Learning and Causal Inference](https://ctml.berkeley.edu/), supported by a gift from Gilead Sciences.
    - After: [Andrew Mertens](mailto:amertens@berkeley.edu) wrote this handbook as part of work for the [UC Berkeley Center for Targeted Machine Learning and Causal Inference](https://ctml.berkeley.edu/). A gift from Gilead Sciences supported that work.
8. Line 25
    - Before: ## Who is this book for?
    - After: ## Who is this handbook for? {#who-is-this-book-for}
9. Line 29
    - Before: The book does not replace a standard causal inference text, and the [Other Resources](other_resources.Rmd) page lists several such texts. What it aims to do instead is carry you through a longitudinal real-world-data analysis from start to finish.
    - After: The [Other Resources](other_resources.Rmd) page lists several standard causal inference texts, and this handbook does not replace them. It aims instead to carry you through a longitudinal real-world-data analysis from start to finish.
10. Line 31
    - Before: ## How to use this book
    - After: ## How to use this handbook {#how-to-use-this-book}
11. Line 33
    - Before: About four hours, including the exercises, should leave you with a working grasp of the core framework.
    - After: If you work through the chapter and its exercises, which takes about four hours, you should have a working grasp of the core framework.
12. Line 39
    - Before: Part III, Longitudinal Causal Inference, moves from treatment given once to treatment that changes over time: time-varying confounding, longitudinal TMLE (L-TMLE), and longitudinal modified treatment policies (LMTP).
    - After: Part III, Longitudinal Causal Inference, moves from treatment given once to treatment that changes over time. It covers time-varying confounding, longitudinal TMLE (L-TMLE), and longitudinal modified treatment policies (LMTP), which shift each person's observed treatment instead of setting it to a fixed value.
13. Line 40
    - Before: Part IV, Diagnostics and Sensitivity Analysis, asks what would have to hold for a finished estimate to be believed, and adds missing data and measurement error to the assumptions you have to defend.
    - After: Part IV, Diagnostics and Sensitivity Analysis, asks what would have to hold for a finished estimate to be believed. It also covers missing data and measurement error, which bring assumptions of their own that you have to defend.
14. Line 50
    - Before: Most Part VI chapters stand alone (optimal treatment regimes builds on effect modification), so read the ones your question needs. The two boxes at the top are entry points rather than steps."
    - After: The Part VI chapters do not depend on one another, except that optimal treatment regimes builds on effect modification, so read the ones your question needs. The two boxes at the top are entry points, not steps."
15. Line 57
    - Before: Longitudinal</b><br/>Treatment that changes over time<br/>time-varying confounding, L-TMLE,<br/>shift interventions"]
    - After: Longitudinal</b><br/>Treatment that changes over time<br/>time-varying confounding, L-TMLE,<br/>modified treatment policies"]
16. Line 58
    - Before: Diagnostics</b><br/>Can this analysis be believed?<br/>diagnostics, sensitivity analysis,<br/>missing data, clean-room designs"]
    - After: Diagnostics</b><br/>Can this analysis be believed?<br/>diagnostics, sensitivity analysis,<br/>missing data"]
17. Line 60
    - Before: Special topics</b><br/>heterogeneity, treatment rules,<br/>interactions, survival,<br/>hybrid designs,<br/>identification beyond exchangeability"]
    - After: Special topics</b><br/>heterogeneity, treatment rules,<br/>interactions, survival,<br/>identification beyond exchangeability"]
18. Line 70
    - Before: For readers who already work with g-methods, Part I and Part IV are where this handbook departs furthest from a standard causal inference text.
    - After: If you already work with g-methods, start with Part I and Part IV, where this handbook departs furthest from a standard causal inference text.
19. Line 82
    - Before: This is version 0.1, last updated in 2026. The handbook is maintained, and chapters may be revised. The repository's commit history records what has changed between versions.
    - After: Andrew Mertens maintains the handbook, and the commit history of the repository records what has changed between versions.
20. Line 88
    - Before: One example runs through the whole handbook: a simulated longitudinal cohort of people with HIV, followed through antiretroviral therapy.
    - After: One example runs through the whole handbook: a simulated longitudinal cohort of people living with HIV, some of whom start highly active antiretroviral therapy (HAART) during follow-up.
21. Line 115
    - Before: | [Advanced TMLE](02-05-advanced-tmle.qmd) | Cross-validated (CV-TMLE), collaborative (C-TMLE), and adaptive (A-TMLE) variants: when standard TMLE needs help and which variant to reach for. |
    - After: | [Advanced TMLE](02-05-advanced-tmle.qmd) | When to use the cross-validated (CV-TMLE), collaborative (C-TMLE), or adaptive (A-TMLE) variant in place of standard TMLE. |
22. Line 124
    - Before: | [Time-Dependent Confounding](03-07-longitudinal-td-confounding.qmd) | Why standard regression fails to address treatment-confounder feedback, and why that motivates g-methods and the doubly robust L-TMLE. |
    - After: | [Time-Varying Confounding](03-07-longitudinal-td-confounding.qmd) | Why standard regression fails to address time-dependent (time-varying) confounding when earlier treatment affects the confounder (treatment-confounder feedback), and why that motivates g-methods and the doubly robust L-TMLE. |
23. Line 138
    - Before: | [Staged and Clean-Room Designs](03-08-staged-clean-room.qmd) | Locking the analysis plan before anyone sees the outcome: which checks to run while the outcome is masked, how to choose an estimator by simulation, and how the `cleanTMLE` package records each decision, with a traditional and a staged analysis graded against a simulated truth. |
    - After: (deleted)
24. Line 162
    - Before: | [RWD Meets RCT: Hybrid Designs, Transportability, and Data Fusion](03-06-rwd-meets-rct-hybrid-designs.qmd) | Combining a randomized trial with real-world data: external control arms, carrying a trial's result to a different population, and estimators that decide how much to borrow from observational data. |
    - After: (deleted)
25. Line 170
    - Before: | [Lessons from the Case Study](04-03-case-study-synthesis.qmd) | What naive analysis misses, how the Causal Roadmap clarifies the question, and why longitudinal methods are needed for a consistent estimate of the HAART-on-mortality effect under treatment-confounder feedback. |
    - After: | [Lessons from the Case Study](04-03-case-study-synthesis.qmd) | What a naive regression misses, how the Causal Roadmap clarifies the question, and why you need longitudinal methods to estimate the effect of HAART on mortality consistently when treatment and confounders affect each other over time. |

## Short Course: Causal Inference with Targeted Learning (`00-short-course.qmd`)

1. Line 6
    - Before: *A hands-on, four-hour workshop on the running highly active antiretroviral therapy (HAART) cohort*
    - After: *A hands-on, four-hour workshop built on the handbook's running example, the highly active antiretroviral therapy (HAART) cohort*
2. Line 25
    - Before: You will estimate a point-treatment effect (the effect of a treatment given at a single time point) four ways, using g-computation, inverse probability of treatment weighting (IPTW), and targeted maximum likelihood estimation (TMLE) by hand and with software, on the HAART cohort, and then read the result in clinical terms.
    - After: On the HAART cohort you will estimate a point-treatment effect (the effect of a treatment given at a single time point) four ways: with g-computation, with inverse probability of treatment weighting (IPTW), with targeted maximum likelihood estimation (TMLE) coded by hand, and with TMLE from software. You will then read the result in clinical terms.
3. Line 25
    - Before: You will also set up a realistic intervention that shifts the adherence distribution with `lmtp`, and run the basic positivity diagnostic that every analysis needs.
    - After: You will also use `lmtp` to set up a realistic intervention that shifts the adherence distribution, and run the basic positivity diagnostic that every analysis needs.
4. Line 28
    - Before: This chapter is a self-contained workshop, a condensed tour of the full handbook run on one case study: the HIV antiretroviral therapy (`haartdat`) cohort. Module 2 estimates the same effect on the same patients with four different estimators. Modules 3 and 4 add small teaching simulations built with the structure of the cohort, because a simulation has a known truth that the estimates can be compared against.
    - After: This chapter is a self-contained workshop. It is a condensed tour of the full handbook, run on one case study, the HAART cohort (the `haartdat` data in the `ipw` package). Module 2 estimates one effect in that cohort four ways. Modules 3 and 4 add small teaching datasets, generated in the chapter, that have the structure of the cohort. In Module 3 we set the true effect ourselves, so the estimates can be compared against it.
5. Line 32
    - Before: The code uses `tidyverse` for data handling and plotting, `ipw` for the cohort, `SuperLearner` and `tmle` for targeted learning, `lmtp` for modified treatment policies, `ggdag` and `dagitty` for drawing directed acyclic graphs (DAGs), and `broom` for tidy model output. The setup chunk below loads them, installing any that are missing, and then loads the shared cohort.
    - After: The code uses `tidyverse` for data handling and plotting, `ipw` for the `haartdat` cohort data, `SuperLearner` and `tmle` for targeted learning, `lmtp` for modified treatment policies, and `ggdag` and `dagitty` for drawing directed acyclic graphs (DAGs). The setup chunk below installs any that are missing, attaches `tidyverse`, `ggdag`, and `dagitty`, and loads the shared cohort. The modules attach `tmle` and `lmtp` where they first use them.
6. Line 39
    - Before: "ggdag", "dagitty", "broom")
    - After: "ggdag", "dagitty")
7. Line 60
    - Before: An unbiased analysis needs a design that aligns time zero with treatment assignment (@sec-design-time-zero) and the longitudinal methods of Module 3 and Part III, the g-methods and longitudinal TMLE.
    - After: An unbiased analysis needs a design that aligns time zero with treatment assignment (@sec-design-time-zero) and a longitudinal method (a g-method or longitudinal TMLE), which Module 3 and Part III cover.
8. Line 77
    - Before: | Influence function | The per-patient contribution to an estimate; its spread sets the standard error |
    - After: | Efficient influence curve (influence function) | The per-patient contribution to an estimate; its spread sets the standard error |
9. Line 97
    - Before: The Causal Roadmap puts the question first and the estimator last, so the choice of model follows from the question. Every causal analysis in this handbook follows the same **seven steps** [@petersen2014causal]:
    - After: The Causal Roadmap fixes the question before any model is chosen, so the choice of model follows from the question. Every causal analysis in this handbook follows the same **seven steps**, adapted from @petersen2014causal:
10. Line 104
    - Before: **Sensitivity analysis** for violations of the causal assumptions
    - After: **Assess sensitivity** to violations of the causal assumptions
11. Line 107
    - Before: Notice that the causal question and estimand are defined *before* any model is fit. The estimand determines which statistical quantity to target, and the estimation method is chosen to match that target. @sec-roadmap develops this in full.
    - After: The estimand (Step 3) determines which statistical quantity to target, and the estimation method (Step 5) is chosen to match that target. @sec-roadmap develops each step in full.
12. Line 139
    - Before: Consistency and exchangeability cannot be tested from the data alone, so they have to be argued from subject-matter knowledge. Positivity is different, because it can be checked in the data, as Module 4 shows.
    - After: (deleted)
13. Line 144
    - Before: (nothing; text added)
    - After: Of the three, only positivity can be checked in the data, as Module 4 shows. Consistency and exchangeability cannot be tested from the data alone, so they have to be argued from subject-matter knowledge.
14. Line 170
    - Before: Any driver of both initiation and death that is not captured by those three, such as viral load, comorbidity, frailty, or the changing CD4 trajectory after baseline, leaves residual confounding. Positivity is a secondary worry (it would fail if very low-CD4 patients were nearly always treated, which Module 4 checks), but unmeasured confounding is the central threat. The changing CD4 trajectory is the part of that threat the longitudinal methods of Module 3 can address. Drivers that were never measured, such as frailty, call for the sensitivity analyses of @sec-sensitivity-analysis.
    - After: Those three leave residual confounding if anything else drives both initiation and death, such as viral load, comorbidity, frailty, or the changing CD4 trajectory after baseline. Positivity is a secondary worry (it would fail if very low-CD4 patients were nearly always treated, which Module 4 checks), but confounding by variables outside the snapshot is the central threat. Part of it is the CD4 trajectory after baseline, which the cohort records and the longitudinal methods of Module 3 can use. The rest comes from drivers that were never measured, such as frailty, and calls for the sensitivity analyses of @sec-sensitivity-analysis.
15. Line 183
    - Before: G-computation is the most direct implementation of the identification formula: model the outcome, predict the outcome for every patient under both treatment values, then average those predictions. Each of its steps corresponds to one part of the formula above, which is why it comes first.
    - After: G-computation comes first because it implements the g-computation formula from Module 1 most directly. Step 1 below is that formula's modeling step. Steps 2 and 3 together are its averaging step: predict the outcome for every patient under both treatment values, then average those predictions.
16. Line 204
    - Before: The code below fits the propensity model and forms the weighted estimate.
    - After: The code below fits the treatment model, takes each patient's propensity score from it, and forms the weighted estimate.
17. Line 239
    - Before: In @fig-sc-overlap the two densities cover the same range, even though their peaks differ, which is the pattern expected when positivity holds.
    - After: In @fig-sc-overlap the two densities peak at different scores but cover the same range, which is the pattern expected when positivity holds.
18. Line 239
    - Before: In this workshop its role is to supply the treatment model that the doubly robust estimators use next.
    - After: In this workshop, IPTW supplies the treatment model that TMLE uses next.
19. Line 243
    - Before: G-computation relies on the outcome model and IPTW relies on the treatment model. TMLE uses both, which makes it **doubly robust** [@vanderLaan2006tmle]: it stays consistent (in the statistical sense, meaning it converges to the true value as the sample grows) if either one of the two models is correct.
    - After: TMLE uses both the outcome model and the treatment model, which makes it **doubly robust** [@vanderLaan2006tmle]: if either one of the two models is correct, it stays consistent, which here has its statistical meaning of converging to the true value as the sample grows.
20. Line 245
    - Before: That targeting step works as follows. TMLE builds a **clever covariate** from the propensity score and uses it to adjust the initial outcome predictions. The adjustment is largest for the patients whose treatment was least expected given their covariates: a treated patient with a small $g(W)$, or an untreated patient with a small $1 - g(W)$.
    - After: TMLE builds a **clever covariate** from the propensity score, and in the targeting step it uses that covariate to update the initial outcome predictions. The update is largest for the patients whose treatment was least expected given their covariates: a treated patient with a small $g(W)$, or an untreated patient with a small $1 - g(W)$.
21. Line 245
    - Before: The propensity score enters the estimate *only* through this adjustment. The four steps below carry it out, starting from the outcome model already fitted.
    - After: The propensity score enters the estimate *only* through this update. The code below starts from the outcome model already fitted. Steps 1 to 3 prepare the inputs (initial predictions, bounded propensity scores, and the clever covariate), and step 4 is the targeting step.
22. Line 275
    - Before: The fluctuation parameter $\hat{\epsilon}$ (here `r round(epsilon, 3)`) measures how much the treatment model had to correct the outcome model.
    - After: The targeting step fits one coefficient on the clever covariate. This coefficient is the fluctuation parameter $\hat{\epsilon}$ (here `r round(epsilon, 3)`), and it measures how much the treatment model had to correct the outcome model.
23. Line 279
    - Before: A few patients with extreme contributions, typically those with extreme propensity scores, are what widen the interval.
    - After: (deleted)
24. Line 294
    - Before: When an interval is wider than you expected, look first at the patients with extreme propensity scores, because they contribute the largest per-patient values.
    - After: When an interval is wider than you expected, look first at the patients with extreme propensity scores, because they have the largest per-patient contributions.
25. Line 298
    - Before: The `tmle` package automates all four steps.
    - After: The `tmle` package automates the whole by-hand procedure.
26. Line 322
    - Before: The small differences come from the Super Learner library the package uses for its outcome and treatment models, rather than the single logistic regression we fit by hand.
    - After: The small differences arise because the package fits its outcome and treatment models with a Super Learner library (introduced in the next section), where we fit a single logistic regression for each.
27. Line 326
    - Before: **Super Learner** [@vanderLaan2007superlearner] replaces a single chosen model with a library of candidate algorithms, for example a logistic regression, a spline model, and a random forest. It uses cross-validation to weight the candidates by how well each one predicts data it did not see. In large samples the ensemble is about as accurate as the best candidate in the library, and you do not have to know in advance which candidate that is.
    - After: **Super Learner** [@vanderLaan2007superlearner] replaces a single chosen model with a library of candidate algorithms, called learners, for example a logistic regression, a spline model, and a random forest. It uses cross-validation to weight the learners by how well each one predicts data it did not see. In large samples the weighted combination, called the ensemble, is about as accurate as the best learner in the library, and you do not have to know in advance which learner that is.
28. Line 354
    - Before: A richer library helps when the relationships are nonlinear and the library contains a learner that can fit them, because the ensemble then protects the estimate from the misspecification a single logistic regression would leave undetected. Either way, the cross-validated ensemble is the safer default.
    - After: Adding learners helps when the relationships are nonlinear and one of the added learners can fit them, because the ensemble then protects the estimate from the misspecification a single logistic regression would leave undetected. Whether or not the relationships are linear, the cross-validated ensemble is a safer default than a single logistic regression.
29. Line 395
    - Before: To estimate the effect of treatment at the **second** visit, we *must* condition on CD4 measured before it: CD4 there is a confounder of the second treatment decision, and conditioning on it deconfounds that decision. But CD4 at that visit is itself a **consequence** of treatment at the **first** visit.
    - After: To estimate the effect of treatment at the **second** visit, we *must* condition on the CD4 value measured just before that treatment, because it confounds the second treatment decision. But that same CD4 value is itself a **consequence** of treatment at the **first** visit.
30. Line 395
    - Before: Adjust for time-varying CD4 and you block the benefit that runs through CD4. Leave it out and the second treatment decision stays confounded. One regression cannot do both at once, which is the reason the g-methods exist.
    - After: If the regression conditions on time-varying CD4, it blocks the part of the first treatment's benefit that runs through CD4, and if it leaves CD4 out, the second treatment decision stays confounded. No single regression can condition on CD4 for one treatment and leave it out for the other, which is the reason the g-methods exist.
31. Line 399
    - Before: The way out is a **backwards sequential regression**, which uses a different conditioning set at each time point. At the later time it conditions on CD4, which deconfounds the second treatment decision. At the earlier time it does *not* condition on the CD4 measured after the first treatment, so that variable's role as a mediator is preserved.
    - After: Longitudinal g-computation resolves this by fitting a sequence of regressions from the last visit to the first, with a different conditioning set at each visit, which is why it is also called **backwards sequential regression** or backwards g-computation. At the second visit it conditions on CD4, which deconfounds the second treatment decision. At the first visit it does *not* condition on the CD4 measured after the first treatment, so the part of that treatment's effect that runs through CD4 (CD4 as a mediator) stays in the estimate.
32. Line 401
    - Before: Whether that procedure recovers the right answer can only be checked against a known truth, so the example below uses a small simulation rather than the cohort.
    - After: We can check whether that procedure recovers the right answer only where we know the truth, so the example below uses a small simulation instead of the cohort.
33. Line 427
    - Before: With the simulated data in hand, the next chunk computes the three quantities the comparison needs: the true risk of death under "always treat", the backwards g-computation estimate of it, and the estimate from a single pooled regression that conditions on `L1` at every time point.
    - After: With the simulated data in hand, the next chunk computes the three quantities the comparison needs: the true risk of death under "always treat", the backwards g-computation estimate of it, and the estimate from a single pooled regression that conditions on `L1` for both treatments.
34. Line 453
    - Before: cat("Naive (biased):
    - After: cat("Pooled regression:
35. Line 457
    - Before: The pooled regression conditions on `L1` at both time points, which blocks the part of the treatment's benefit that runs through CD4, and that is the bias the two separate conditioning sets avoid. The same roles apply in the cohort, where `L1` stands for CD4 over time and `A1` and `A2` for HAART at successive visits, so the feedback that CD4-driven initiation creates in `haartdat` is the feedback this simulation reproduces.
    - After: The pooled regression conditions on `L1` when it estimates the effect of both treatments, which blocks the part of the first treatment's benefit that runs through CD4, and that is the bias the two separate conditioning sets avoid.
36. Line 468
    - Before: Condition on it and you deconfound the later decision but block the earlier treatment's benefit that flows through CD4, biasing the estimate of the total effect. Leave it out and you preserve the mediated effect but reintroduce confounding of the later decision.
    - After: A regression that conditions on CD4 deconfounds the later decision but blocks the earlier treatment's benefit that runs through CD4, which biases the estimate of the total effect. A regression that leaves CD4 out keeps that benefit but leaves the later decision confounded.
37. Line 468
    - Before: The g-methods avoid the conflict by giving each time point the conditioning set that time point needs: condition on CD4 to deconfound the decision that follows it, but not when carrying the earlier treatment's mediated effect forward.
    - After: The g-methods avoid the conflict by using a different conditioning set at each visit: the regression for the later treatment conditions on CD4, and the regression for the earlier treatment does not, so the effect that runs through CD4 stays in the estimate.
38. Line 481
    - Before: The question the example below answers is what would happen to survival if every patient's adherence were raised by 10 percentage points at each visit, compared with the adherence those same patients would have had anyway.
    - After: The example below asks what would happen to survival if every patient's adherence were raised by 10 percentage points at each visit, compared with the natural course, in which each patient keeps the adherence they would have had anyway.
39. Line 481
    - Before: A contrast needs two fits, so the code defines both regime functions, the shift and the natural course, fits each regime separately, and only then contrasts them.
    - After: A contrast needs two fits, so the code defines a function for each regime (`shift_up` for the shifted regime and `shift_none` for the natural course), fits each regime separately, and then contrasts the two fits.
40. Line 489
    - Before: set.seed(2026)   # teaching simulation with a known truth
    - After: set.seed(2026)   # teaching simulation; the seed makes it reproducible
41. Line 491
    - Before: # Baseline
    - After: # Baseline covariates (two binary variables)
42. Line 493
    - Before: A0 <- rbinom(n_lmtp, 1, 0.4)
    - After: W1 <- rbinom(n_lmtp, 1, 0.4)
43. Line 497
    - Before: L_1   <- rbinom(n_lmtp, 1, plogis(-0.3 + 0.5 * W0 + 0.3 * A0))
    - After: L_1   <- rbinom(n_lmtp, 1, plogis(-0.3 + 0.5 * W0 + 0.3 * W1))
44. Line 507
    - Before: my_data <- data.frame(W0, A0, L_1, PDC_1, Y_1, L_2, PDC_2, Y_2)
    - After: my_data <- data.frame(W0, W1, L_1, PDC_1, Y_1, L_2, PDC_2, Y_2)
45. Line 523
    - Before: baseline = c("W0", "A0"),
    - After: baseline = c("W0", "W1"),
46. Line 533
    - Before: # Fit the NATURAL-COURSE (reference) regime -- this is the fit the original / # broken example never created
    - After: # Fit the NATURAL-COURSE (reference) regime, which the contrast needs as `ref`
47. Line 538
    - Before: baseline = c("W0", "A0"),
    - After: baseline = c("W0", "W1"),
48. Line 553
    - Before: In the printed contrast, `shift` and `ref` are the estimated probabilities of surviving through the second visit under the shifted regime and under the natural course, and `estimate` is their difference, with a confidence interval.
    - After: In the printed contrast, `shift` and `ref` are the estimated probabilities of surviving through the second visit under the shifted regime and under the natural course, and `estimate` is their difference. The contrast also prints a confidence interval for the difference.
49. Line 553
    - Before: What the output does establish is that the shift function, the two fits, and the contrast are set up correctly.
    - After: The output does establish that the shift function, the two fits, and the contrast are set up correctly.
50. Line 561
    - Before: "Histogram of the estimated propensity scores for all patients in the HAART cohort, from the Module 2 logistic model.
    - After: "Histogram of the propensity scores that the Module 2 logistic model estimates for all patients in the HAART cohort.
51. Line 575
    - Before: The scores sit away from the 0 and 1 boundaries, with no cluster against either edge.
    - After: The scores sit away from the 0 and 1 boundaries and do not cluster against either edge.
52. Line 575
    - Before: Had the scores clustered against one of the dashed lines, three responses would be available, each with a cost of its own. Truncating the weights can add bias. Restricting the analysis to the overlap region changes the population the estimate describes. Defining a shift policy that stays within the observed support changes the question being asked.
    - After: Had the scores clustered against one of the dashed lines, you could truncate the weights (which can add bias), restrict the analysis to the overlap region (which changes the population the estimate describes), or define a modified treatment policy that stays within the observed support (which changes the question being asked).
53. Line 577
    - Before: A full analysis checks more than positivity. Model fit is one of those checks: which learners Super Learner gives weight to, how well the outcome and treatment models are calibrated, and whether the TMLE $\hat{\epsilon}$ is unusually large. Unmeasured confounding is the threat that no check of model fit can address, and two tools speak to it. An E-value [@vanderweele2017evalue] states how strongly a hidden confounder would have to be related to both treatment and outcome to explain away the result.
    - After: A full analysis also checks model fit: which learners Super Learner gives weight to, how well the outcome and treatment models are calibrated, and whether the TMLE $\hat{\epsilon}$ is unusually large. No check of model fit can address unmeasured confounding, so a full analysis adds two tools for it. An E-value [@vanderweele2017evalue] states how strongly an unmeasured confounder would have to be related to both treatment and outcome to explain away the result.
54. Line 577
    - Before: It is also worth varying the analytic choices, such as the Super Learner library, the truncation threshold, or the number of time points, and reporting a range when the estimate moves.
    - After: You can also vary the analytic choices, such as the Super Learner library, the truncation threshold, or the number of time points, and report a range when the estimate moves.
55. Line 581
    - Before: Without running it, describe how you would expect the contrast (the survival difference versus natural course) and its uncertainty to change, and why.
    - After: Without running the code, describe how you would expect the contrast (the survival difference versus the natural course) and its uncertainty to change, and why.
56. Line 586
    - Before: A **smaller** shift (5 points) has the opposite properties. Its expected effect is smaller, but it keeps every patient well inside the observed support, so the contrast is estimated more precisely and is easier to defend.
    - After: A **smaller** shift (5 points) has a smaller expected effect, but it keeps every patient well inside the observed support, so the contrast is estimated more precisely and is easier to defend.
57. Line 595
    - Before: You have now estimated one effect on one cohort with g-computation, IPTW, and TMLE, seen why time-varying confounding needs g-methods or longitudinal TMLE, set up a realistic modified-treatment-policy intervention, and run the positivity diagnostic.
    - After: You have now estimated one effect on one cohort with g-computation, IPTW, and TMLE, seen why time-varying confounding needs g-methods or longitudinal TMLE, set up a realistic modified treatment policy, and run the positivity diagnostic.
58. Line 610
    - Before: @sec-running-case-study adds what this condensed tour passed over about the data itself: how the cohort was generated, what each variable records, and where its built-in biases come from. Every later chapter returns to that cohort, so each new method is applied to data you already know.
    - After: @sec-running-case-study describes what this workshop passed over about the cohort: how it was generated, what each variable records, and where its built-in biases come from.

## Running Case Study: Antiretroviral Therapy, HIV Progression, and Longitudinal Confounding (`00-case-study.qmd`)

1. Line 11
    - Before: - Describe the simulated HIV cohort that runs through the book, what it measures, and the clinical question the rest of the book returns to
    - After: - Describe the simulated HIV cohort that runs through the handbook, what it measures, and the clinical question the rest of the handbook returns to
2. Line 13
    - Before: - State the target trial this book emulates and the estimand it implies
    - After: - State the target trial this handbook emulates and the estimand it implies
3. Line 35
    - Before: Because the sickest patients receive the strongest drugs first, a naive comparison of treated with untreated patients can make an effective drug appear harmful.
    - After: Because the sickest patients start HAART first, a naive comparison of treated with untreated patients can make an effective treatment appear harmful.
4. Line 37
    - Before: It is also why later chapters develop the longitudinal g-methods, g-computation and inverse probability weighting (IPTW), which are built for exactly this structure.
    - After: It is also why later chapters develop longitudinal versions of two g-methods, g-computation and inverse probability weighting (IPTW), which are built for exactly this structure.
5. Line 46
    - Before: Treatment-confounder feedback through CD4 rules out any single regression. No one regression can adjust for CD4 as a confounder of later treatment and at the same time leave intact its role as a mediator of earlier treatment, and that is what forces the longitudinal g-methods.
    - After: CD4 is both a confounder of later treatment and a mediator of earlier treatment (treatment-confounder feedback). No single regression can adjust for CD4 in the first role and leave the second intact, so we need the longitudinal g-methods.
6. Line 50
    - Before: The functional forms are unknown as well. How age, sex, and the changing CD4 jointly drive treatment and mortality is plausibly non-linear and interactive.
    - After: We also do not know how age, sex, and the changing CD4 enter the models for treatment and mortality. They plausibly act non-linearly and through interactions with one another.
7. Line 55
    - Before: It contains 1,200 people living with HIV observed from HIV seroconversion in person-period (long) format, with one row per patient per fixed 100-day interval.
    - After: It follows 1,200 people living with HIV from seroconversion and stores the follow-up in person-period (long) format, with one row per patient per fixed 100-day interval.
8. Line 83
    - Before: Three of them carry the causal structure.
    - After: Three variables carry the causal structure.
9. Line 83
    - Before: That last role is the reason the cohort needs longitudinal methods rather than a single regression.
    - After: (deleted)
10. Line 87
    - Before: The order in which the variables are recorded within an interval is what makes a causal analysis possible at all. The main time-varying confounder, `cd4.sqrt`, is measured at the end of each interval but *before* the treatment and censoring decisions that occur at that same interval's end.
    - After: `cd4.sqrt`, the time-varying confounder, is measured at the end of each interval but *before* treatment and dropout are determined at that same interval's end.
11. Line 89
    - Before: Sequential exchangeability says that at each time point, conditional on the measured past (the baseline covariates, the history of the time-varying confounder, and past treatment, among patients still in follow-up), the treatment decision is independent of future potential outcomes. Informally, once we account for everything measured up to the moment of each treatment decision, the patients who do and do not initiate at that visit are comparable, and no unmeasured confounder drives both the decision and the outcome.
    - After: Sequential exchangeability says that, at each interval, the treatment decision among patients still in follow-up is independent of future potential outcomes once we condition on the measured past (the baseline covariates, the history of the time-varying confounder, and past treatment). Informally, once we account for everything measured up to the moment of each treatment decision, the patients who do and do not initiate in that interval are comparable, and no unmeasured confounder drives both the decision and the outcome.
12. Line 136
    - Before: Across the cohort as a whole, treatment timing depends on the CD4 trajectory and treatment itself changes that trajectory, and this two-way dependence is what makes causal inference here hard.
    - After: Across the cohort as a whole, treatment timing depends on the CD4 trajectory, and treatment itself changes that trajectory, which is the treatment-confounder feedback described above.
13. Line 145
    - Before: Defining treatment as "ever initiated HAART during follow-up" (`ever_haart = max(haartind)`) and then analyzing it as a baseline exposure is not an unbiased analysis of the HAART question.
    - After: If we define treatment as "ever initiated HAART during follow-up" (`ever_haart = max(haartind)`) and then analyze it as a baseline exposure, we do not get an unbiased analysis of the HAART question.
14. Line 145
    - Before: That guaranteed survival is the **immortal time bias** [@suissa2008immortal] described in @sec-roadmap and repaired in @sec-design-time-zero.
    - After: That guaranteed survival is immortal time, and counting it as treated time produces the **immortal time bias** [@suissa2008immortal] described in @sec-roadmap and repaired in @sec-design-time-zero.
15. Line 145
    - Before: The unbiased treatment of this question requires the longitudinal methods developed in Part III, the g-methods and the doubly robust L-TMLE (@sec-longitudinal-confounding, @sec-illustrated-ltmle), which respect treatment timing.
    - After: To answer this question without that bias, we need the longitudinal methods developed in Part III, the g-methods and the doubly robust L-TMLE (@sec-longitudinal-confounding, @sec-illustrated-ltmle), which respect when treatment starts.
16. Line 148
    - Before: With that caveat recorded, @tbl-baseline-summary summarizes the baseline snapshot: how many patients it holds, how many died, and the distribution of the covariates the point-treatment chapters adjust for. Those are the confounders every estimator in Part II is given.
    - After: @tbl-baseline-summary describes the patients at baseline (sex, age, and CD4) and gives the percentages who initiated HAART, died, or dropped out during follow-up.
17. Line 152
    - Before: "Number of patients, percent female, median age (years), and median CD4 count (cells/µL) at baseline, and the percentages who initiated HAART, died, or dropped out during follow-up, in the simulated HAART cohort."
    - After: "The simulated HAART cohort: number of patients, percent female, median age (years), and median CD4 count (cells/µL) at baseline, and the percentages who initiated HAART, died, or dropped out during follow-up."
18. Line 192
    - Before: To fix a target parameter, let $Y^{\bar{a}}(\tau)$ denote the counterfactual indicator of death by horizon $\tau$ had a patient followed treatment strategy $\bar{a}$ from time zero.
    - After: To define the estimand, let $Y^{\bar{a}}(\tau)$ denote the counterfactual indicator of death by horizon $\tau$ had a patient followed treatment strategy $\bar{a}$ from time zero.
19. Line 192
    - Before: Write $d$ for the dynamic rule "initiate HAART at the first interval with CD4 below 350 cells/µL and continue thereafter," and $\bar{0}$ for the static "never initiate" strategy.
    - After: (deleted)
20. Line 192
    - Before: The primary estimand is the marginal **risk difference** in five-year (day-1825) all-cause mortality:
    - After: Write $d$ for the dynamic strategy "initiate HAART at the first interval with CD4 below 350 cells/µL and continue thereafter," and $\bar{0}$ for the static strategy "never initiate." The primary estimand is the marginal **risk difference** in five-year (day-1825) all-cause mortality:
21. Line 198
    - Before: Later chapters reuse $\text{RD}(\tau)$ as the target parameter, so the same symbol carries across estimators.
    - After: Later chapters reuse $\text{RD}(\tau)$ as the estimand, so the same symbol carries across estimators.
22. Line 200
    - Before: The threshold defines the **intervention regime we want to evaluate**, the counterfactual strategy whose mortality risk we are estimating. It does *not* describe the policy under which the observed data were generated.
    - After: The threshold rule is the **strategy we want to evaluate**, the one whose counterfactual mortality risk we are estimating. It does *not* describe how HAART initiation was decided in the observed data.
23. Line 200
    - Before: The causal analysis estimates what would have happened under the threshold strategy, even though the initiation process that generated the observed data is probabilistic and depends on several covariates.
    - After: (deleted)
24. Line 202
    - Before: The comparator strategy, "never initiate HAART," is the static contrast used in the marginal structural model literature. It is also the longitudinal analogue of the *ever versus never* contrast that @sec-gcomputation through @sec-doubly-robust-tmle estimate on the baseline snapshot. We set a dynamic strategy against a static one on purpose. A single regression cannot estimate the risk under the dynamic strategy without inducing bias, and once CD4 responds to earlier HAART it cannot estimate the risk under the static strategy either. That is the failure the g-methods of Part III are built to avoid.
    - After: The comparator, "never initiate HAART," is the static strategy used in the marginal structural model literature, and comparing against it is the longitudinal analogue of the *ever versus never* contrast that @sec-gcomputation through @sec-doubly-robust-tmle estimate on the baseline snapshot. We chose one dynamic strategy and one static strategy to show that a single regression fails for both kinds. It cannot estimate the risk under the dynamic strategy without inducing bias, and once CD4 responds to earlier HAART it cannot estimate the risk under the static strategy either. The g-methods of @sec-longitudinal-confounding are built to avoid that failure.
25. Line 202
    - Before: @sec-applied-lmtp takes that comparison up, with rules at several thresholds, each compared against the observed treatment pattern.
    - After: @sec-applied-lmtp estimates the risk under rules at several thresholds and compares each with the risk under the observed treatment pattern.
26. Line 204
    - Before: Asked causally, it is what would happen if we could assign treatment strategies to everyone, removing the influence of confounding on the treatment decision.
    - After: Asked causally, the question is what would happen if we could assign a treatment strategy to everyone, so that the confounders no longer influenced the treatment decision.
27. Line 222
    - Before: Writing the protocol down settles the causal question before any statistical method is chosen, and it makes the identifying assumptions transparent, because the question is now about what would have happened under two specific, well-defined treatment strategies. The protocol also shows where the observational data fall short of that ideal: treatment was not randomly assigned, but determined by changing clinical status.
    - After: Writing the protocol down settles the causal question before any statistical method is chosen, because the question is now about what would have happened under two specific, well-defined treatment strategies. The protocol also makes the identifying assumptions transparent and shows where the observational data fall short of the trial we would ideally run: treatment was not randomly assigned, but determined by changing clinical status.
28. Line 303
    - Before: Identifying the dynamic-rule effect from these data rests on three longitudinal assumptions [@robins1986gformula]:
    - After: Identifying $\text{RD}(\tau)$ from these data rests on three longitudinal assumptions [@robins1986gformula]:
29. Line 311
    - Before: The person-period structure of `haartdat` maps directly onto this longitudinal DAG, with each row standing for one time slice. Within an interval we adopt a fixed ordering, all of it resolved at the interval's end: CD4 ($L_t$) is measured first, then the treatment and censoring decisions are taken ($A_t$, $C_t$), and death ($Y_t$) is recorded last, after both.
    - After: The person-period structure of `haartdat` maps directly onto this longitudinal DAG. Each row stands for one interval. Every variable is recorded at the end of its interval, and within an interval we adopt a fixed ordering: CD4 ($L_t$) is measured first, then treatment and dropout are determined ($A_t$, $C_t$), and death ($Y_t$) is recorded last.
30. Line 311
    - Before: `cd4.sqrt` is $L_t$, `haartind` is $A_t$, `event` is $Y$, `dropout` is $C$, and `age` and `sex` are the baseline covariates $W$.
    - After: `cd4.sqrt` is $L_t$, `haartind` is $A_t$, `event` is $Y_t$, `dropout` is $C_t$, and `age` and `sex` are the baseline covariates $W$.
31. Line 316
    - Before: Because CD4 both responds to HAART and drives the next initiation decision, a regression fit to this cohort can mislead whether or not it adjusts for the changing CD4.
    - After: Because CD4 both responds to HAART and drives the next initiation decision, a regression fit to this cohort can mislead whether or not it adjusts for time-varying CD4.
32. Line 316
    - Before: Adjusting for baseline covariates alone leaves out the fact that CD4 changes over follow-up.
    - After: Adjusting for baseline covariates alone does not adjust for the changes in CD4 during follow-up that drive later initiation.
33. Line 316
    - Before: @sec-regression-vs-causal works through all three failures in detail and motivates the g-methods, g-computation and IPTW, together with the doubly robust TMLE that the rest of the handbook develops.
    - After: @sec-regression-vs-causal works through all three failures in detail and motivates the methods that the rest of the handbook develops, the g-methods (g-computation and IPTW) and the doubly robust TMLE.
34. Line 321
    - Before: The mortality estimand above is the question the book returns to most often, but the special-topics chapters ask others, some of this cohort and some of their own simulated data:
    - After: The mortality estimand above is the question the handbook returns to most often, but the special-topics chapters ask others, some of this cohort and some of their own simulated data:
35. Line 323
    - Before: - **Realistic interventions.** Instead of comparing "treat everyone" with "treat no one," we can shift the *adherence distribution* and ask how much regimen forgiveness (how little treatment failure rises when doses are missed) matters (@sec-adherence-shift), and run the full modified-treatment-policy and dynamic-rule workflow from question to estimate (@sec-applied-lmtp).
    - After: - **Realistic interventions.** Instead of comparing a CD4-triggered initiation strategy with never initiating, we can shift the *adherence distribution* and ask how much it matters that a regimen is forgiving, meaning that treatment failure rises little when doses are missed (@sec-adherence-shift). We can also work through an analysis of modified treatment policies and dynamic rules, from the question to the estimate (@sec-applied-lmtp).
36. Line 327
    - Before: - **Transportability.** Whether an effect estimated in a trial would carry to a different patient population (@sec-transportability).
    - After: (deleted)
37. Line 335
    - Before: The `ipw` package and the `haartdat` data [@vanderwal2011ipw], the marginal structural model framework [@robins2000msm], the target-trial emulation framework [@hernan2016target], and the identification results in *Causal Inference: What If* [@hernan2020whatif] are cited inline where they are used. One applied reference has no entry in the bibliography and is listed here directly: / - Hernan MA, Brumback B, Robins JM (2000). Marginal structural models to estimate the causal effect of zidovudine on the survival of HIV-positive men. *Epidemiology* 11(5):561-570.
    - After: The `ipw` package and the `haartdat` data [@vanderwal2011ipw], the marginal structural model framework [@robins2000msm], the target-trial emulation framework [@hernan2016target], and the identification results in *Causal Inference: What If* [@hernan2020whatif] are cited inline where they are used. For an applied marginal structural model analysis in HIV, see @hernan2000.

## Regression and Causal Effects (`01-01-regression-vs-causal.qmd`)

1. Line 17
    - Before: A concrete clinical example shows how far apart a regression coefficient and a causal effect can be, and the counterfactual framework gives us the language for stating the question that the coefficient was not answering.
    - After: In this chapter we use a clinical example to show how far apart a regression coefficient and a causal effect can be, and then use the counterfactual framework to state the question that the coefficient was not answering.
2. Line 17
    - Before: Inverse probability of treatment weighting (IPTW), targeted maximum likelihood estimation (TMLE) [@vanderLaan2006tmle], and the full Causal Roadmap come in later chapters.
    - After: Later chapters cover inverse probability of treatment weighting (IPTW), targeted maximum likelihood estimation (TMLE) [@vanderLaan2006tmle], and the full Causal Roadmap.
3. Line 47
    - Before: The **table-2 fallacy** [@westreich2013table2] is the error of reading several coefficients from one regression as if each estimated a separate causal effect. Each variable in a multivariable model has its own set of confounders, mediators (variables on the causal path from that variable to the outcome, so adjusting for them removes part of the effect), and colliders.
    - After: A common and consequential error in applied work is to read several coefficients from one regression as if each estimated a separate causal effect. This is the **table-2 fallacy** [@westreich2013table2]. Each variable in a multivariable model has its own set of confounders, colliders, and mediators (variables on the causal path from that variable to the outcome, so that adjusting for them removes part of its effect).
4. Line 47
    - Before: Treating every coefficient in one model as causal is a common and consequential error in applied work.
    - After: (deleted)
5. Line 55
    - Before: The standard approach is to fit a **Cox proportional hazards model**, adjust for confounders such as age, sex, and baseline CD4 count, and report the adjusted hazard ratio.
    - After: The standard approach is to fit a **Cox proportional hazards model**, adjust for confounders such as age, sex, and baseline (square-root) CD4 count, and report the adjusted hazard ratio.
6. Line 68
    - Before: We fit that model next, adjusting for age, sex, and baseline (square-root) CD4 count. One feature of how the exposure was defined needs stating before we read the output.
    - After: Before we read the output, one feature of how the treatment was defined needs stating.
7. Line 95
    - Before: - Shares confounding by indication with the g-computation estimate below: sicker patients (lower CD4 at the time) were more likely to start HAART, so adjusting for baseline CD4 alone does not separate any effect of the drug from severity. We return to confounding by indication in the longitudinal section below.
    - After: - Is confounded by indication, as is the g-computation estimate later in this chapter. Patients whose CD4 count was low at the time of the treatment decision were more likely to start HAART, so adjusting for CD4 at baseline alone does not separate any effect of the drug from disease severity. We return to this problem under Treatment-confounder feedback below.
8. Line 102
    - Before: For each person we imagine two hypothetical worlds: **Y(1)**, the outcome if they had initiated HAART, and **Y(0)**, the outcome if they had not [@hernan2025whatif]. These are the potential outcome $Y(a)$ written out for the two treatment levels $a = 1$ and $a = 0$.
    - After: For each person we imagine two hypothetical worlds, one in which they initiated HAART and one in which they did not, and we write **Y(1)** and **Y(0)** for their outcomes in each [@hernan2025whatif]. Y(1) and Y(0) are called potential outcomes, and they are the cases $a = 1$ and $a = 0$ of the general notation $Y(a)$.
9. Line 121
    - Before: A regression with the wrong functional form still produces coefficients and p-values, with no warning that anything has gone wrong.
    - After: A regression with the wrong functional form still produces coefficients and p-values, and it gives no warning that anything has gone wrong.
10. Line 124
    - Before: To see how much the choice of estimand matters on its own, we hold the data and the adjustment set fixed and change only the quantity being estimated. G-computation targets the marginal risk difference for mortality over follow-up, and the Cox model targets a conditional hazard ratio. Both models are fit on the *same* data and adjust for the *same* confounders. They differ in the outcome they model and in what we ask them to report: the Cox model uses each person's time to death or censoring, while the logistic model uses only whether a death was recorded.
    - After: To see how much the choice of estimand matters, we hold the data and the adjustment set fixed and change the quantity being estimated, which also changes the model used to estimate it. G-computation, built here on a logistic model of death, targets the marginal risk difference for mortality over follow-up, and the Cox model targets a conditional hazard ratio. The logistic model and the Cox model differ in the outcome they model and in what we ask them to report: the Cox model uses each person's time to death or censoring, while the logistic model uses only whether a death was recorded.
11. Line 144
    - Before: Because this logistic model treats death as a simple binary outcome, it ignores differences in time at risk and censoring. Read it as the marginal risk of death over the observed follow-up, not as a cumulative-incidence curve. The censoring-aware version is the survival analysis of @sec-tte-competing.
    - After: Because this logistic model treats death as a binary outcome and ignores differences in time at risk and censoring, its estimate is the marginal risk of death over the observed follow-up, not a cumulative-incidence curve. The survival analysis in @sec-tte-competing accounts for censoring.
12. Line 148
    - Before: "Adjusted Cox hazard ratio for ever versus never initiating HAART, and g-computation estimates of the marginal risk of death over the observed follow-up if everyone versus no one initiated HAART, in the simulated HAART cohort.
    - After: "Two analyses of the simulated HAART cohort: the adjusted Cox hazard ratio for ever versus never initiating HAART, and g-computation estimates of the marginal risk of death over the observed follow-up if everyone versus no one initiated HAART.
13. Line 215
    - Before: The Cox model and the logistic g-computation use the same data and the same covariates, and they still answer different questions. Because the data and the adjustment set were held fixed, the gap between the two estimates comes from the choice of estimand alone. That choice, rather than the dataset or the covariate list, decides which question an analysis can answer. The hazard ratio is a conditional, instantaneous rate ratio. It does not tell us how many deaths HAART would avert, and it is non-collapsible, so the conditional HR can differ from the marginal HR even without confounding. The g-computation risk difference $E[Y(1)] - E[Y(0)]$ is **negative** in this simulated snapshot, but that sign is not evidence that HAART is protective: immortal time bias alone could produce it. @fig-cox-vs-gcomp and @tbl-cox-vs-gcomp print a value of `r sprintf("%+.1f", 100*risk_diff)` per 100. As stated, the estimate says that initiating HAART in everyone, compared with no one, *lowers* the risk of death over follow-up by about `r sprintf("%.1f", abs(100*risk_diff))` per 100. The same contrast read the other way around: about `r sprintf("%.1f", abs(100*risk_diff))` more people per 100 would have died had no one been initiated on HAART compared with everyone. That is the kind of number patients and clinicians need to make decisions.
    - After: The Cox model and the logistic g-computation use the same data and the same adjustment set, so the two results differ because they estimate different quantities, and not because the data or the confounders differ. The hazard ratio does not tell us how many deaths HAART would avert. The g-computation risk difference $E[Y(1)] - E[Y(0)]$ is `r sprintf("%+.1f", 100*risk_diff)` per 100 in this simulated snapshot (@fig-cox-vs-gcomp, @tbl-cox-vs-gcomp). Read as a causal effect, it says that initiating HAART in everyone, compared with no one, *lowers* the risk of death over follow-up by about `r sprintf("%.1f", abs(100*risk_diff))` per 100, or equivalently that about `r sprintf("%.1f", abs(100*risk_diff))` more people per 100 would have died had no one initiated HAART. That negative sign is not evidence that HAART is protective, because immortal time bias alone could produce it.
14. Line 219
    - Before: In the longitudinal HAART data, CD4 count is measured at each visit and used to guide treatment decisions.
    - After: In the longitudinal HAART data, CD4 count is measured at each visit and used to guide treatment decisions, so the confounding by indication described above recurs at every visit.
15. Line 221
    - Before: A single regression model has only two options here, and neither one works.
    - After: With a single regression model you either adjust for time-varying CD4 or you do not.
16. Line 221
    - Before: The limitation is structural: one regression model fit to longitudinal data with feedback cannot remove the confounding and keep the causal pathway at the same time.
    - After: (deleted)
17. Line 223
    - Before: The g-methods developed in this handbook, g-computation and IPTW of marginal structural models, were designed for this structure. Longitudinal TMLE, a doubly robust estimator of the same quantity, was built for it as well.
    - After: The g-methods developed in this handbook, g-computation and IPTW of marginal structural models, were designed for treatment-confounder feedback, and so was longitudinal TMLE, a doubly robust estimator of the quantity those methods estimate.

## The Causal Roadmap (`01-02-causal-roadmap.qmd`)

1. Line 52
    - Before: A target trial protocol forces you to define time zero explicitly, which is what prevents this error. Because the definition is written down before any data are analyzed, the misalignment that produced the statin results cannot reach the design unnoticed.
    - After: Step 1 of the roadmap is a target trial protocol, which forces you to define time zero explicitly. Because you write that definition down before you analyze any data, you would notice if you misaligned time zero and treatment assignment, as the statin studies did.
2. Line 66
    - Before: This handbook presents the Causal Roadmap in **seven steps** (question, model, estimand, identification, estimation, sensitivity analysis, interpretation), following @petersen2014causal.
    - After: This handbook presents the Causal Roadmap in **seven steps** (question, model, estimand, identification, estimation, sensitivity analysis, interpretation), adapted from @petersen2014causal.
3. Line 70
    - Before: Define the causal question using a target trial protocol | (folded into the causal model) | Step 1:
    - After: Define the causal question using a target trial protocol | (no separate step) | Step 1:
4. Line 71
    - Before: Causal model | Step 2:
    - After: Causal model; Step 2: Observed data and their link to the causal model | Step 2:
5. Line 72
    - Before: Define the target causal estimand | Step 2:
    - After: Define the target causal estimand | Step 3:
6. Line 73
    - Before: Link the causal estimand to the observed data (identification) | Step 3: Identification | Step 4:
    - After: Link the causal estimand to the observed data (identification) | Step 4: Identifiability | Step 4:
7. Line 74
    - Before: Statistical estimation | Step 4:
    - After: Statistical estimation | Step 5: Statistical model and estimand; Step 6:
8. Line 75
    - Before: Sensitivity analysis | Step 5: Interpretation | Step 6:
    - After: Sensitivity analysis | (no separate step) | Step 6:
9. Line 76
    - Before: Interpretation | (within Step 5) | (within Step 6) |
    - After: Interpretation | Step 7: Interpretation | (within Step 6) |
10. Line 80
    - Before: What the three formulations hold in common is the logic: separate the *scientific question* from the *statistical procedure*, and make the assumptions explicit before touching data. What differs is where the question goes and what else the sequence covers. The handbook makes the *causal question* an explicit first step, whereas Petersen and van der Laan fold that work into their causal-model step, which is why their numbering starts one row lower. Dang et al. [@dang2023causal] keep an explicit causal-question step and add requirements for data quality assessment and reporting.
    - After: All three formulations separate the scientific question from the statistical procedure and make the assumptions explicit before touching data. They differ in where that question is defined and in what else the sequence covers. The handbook makes the *causal question* an explicit first step and gives sensitivity analysis a step of its own. Petersen and van der Laan list neither as a separate step. They give separate steps to the observed data and to the statistical model instead, so both sequences have seven steps. @dang2023causal keep an explicit causal-question step and add requirements for data quality assessment and reporting.
11. Line 83
    - Before: What defines the roadmap is the order. The first four steps (the *design* phase) are completed **before the outcome data are accessed**, so that the scientific question, not the data, drives every analytic choice.
    - After: The order of the steps matters: the first four (the *design* phase) are completed **before the outcome data are accessed**, so that the scientific question, not the data, drives every analytic choice.
12. Line 119
    - Before: As advocated by @dang2023causal and @hernan2016target, a useful way to make the causal question precise is to sketch the **target trial protocol**, the randomized trial you would ideally like to run even though you only have observational data. This is a design device, not a claim that every observational study recreates a trial. In practice it means specifying:
    - After: A useful way to make the causal question precise is to write the protocol of the randomized trial you would ideally like to run, even though you only have observational data. That protocol is the **target trial protocol** [@hernan2016target; @dang2023causal], a design device and not a claim that every observational study recreates a trial. Writing it means specifying:
13. Line 124
    - Before: Would treatment be randomized, or are we approximating that contrast with observed data?
    - After: Would treatment be randomized, or are we using observed data to approximate random assignment?
14. Line 132
    - Before: Sketching the trial and following the Causal Roadmap do different jobs. The protocol makes the causal question precise. The roadmap then turns that question into a defensible analysis with the data you actually have, by making the causal model, the identification assumptions, the statistical estimand, the choice of estimator, the diagnostics, and the interpretation explicit in turn.
    - After: The target trial protocol is Step 1 of the roadmap, and it makes the causal question precise. Steps 2 to 7 then turn that question into a defensible analysis with the data you actually have, by making explicit, in turn, the causal model, the causal estimand, the identification assumptions that link it to a statistical estimand, the estimator, the sensitivity analysis, and the interpretation.
15. Line 140
    - Before: Many well-known biases in observational research can be traced to violations of specific target trial protocol components:
    - After: Many well-known biases in observational research arise when a study violates a particular component of the target trial protocol:
16. Line 146
    - Before: The pattern extends further than these three: selection bias from conditioning on the future and time-window bias are also protocol violations. What matters for practice is that specifying the protocol correctly prevents these biases by design, which no amount of statistical adjustment afterward can do.
    - After: Time-window bias and selection bias from conditioning on the future also come from violating the protocol. Specifying the protocol correctly prevents all of these biases by design, which no amount of statistical adjustment afterward can do.
17. Line 193
    - Before: The entire "benefit" comes from one fact: treated patients had to survive long enough to receive treatment. No amount of covariate adjustment can fix a misaligned time zero.
    - After: The entire "benefit" arises because treated patients had to survive long enough to receive treatment, and covariate adjustment cannot fix it, because the error is a misaligned time zero.
18. Line 197
    - Before: The answer covers the treatment (A), the outcome (Y), and the covariates (W), together with the potential outcomes $Y(1)$ and $Y(0)$ for each individual, and it is drawn as a directed acyclic graph (DAG).
    - After: We describe how the covariates (W), the treatment (A), and the outcome (Y) cause one another, draw those relations as a directed acyclic graph (DAG), and define the potential outcomes $Y(1)$ and $Y(0)$ for each individual.
19. Line 199
    - Before: A structural causal model (SCM) is a formal way of writing down your story about how the world works [@hernan2025whatif]. Think of it as a set of equations that say: "This variable is caused by these other variables, plus some factors we cannot measure." If you are used to drawing causal DAGs on a whiteboard, the SCM is the mathematical version, with one equation for each variable in the DAG and an arrow into that variable from each measured variable in its equation.
    - After: We write the causal model as a structural causal model (SCM), a set of equations in which each variable is caused by other variables plus some factors we cannot measure [@hernan2025whatif]. If you are used to drawing causal DAGs on a whiteboard, the SCM is the mathematical version. Each variable in the DAG has its own equation, and the arrows into that variable come from the measured variables on the right-hand side of the equation.
20. Line 229
    - Before: This DAG encodes three claims: W (the confounders) may affect both A and Y, A (the treatment) may affect Y, and there is no unmeasured confounding.
    - After: This DAG encodes three claims: that the covariates W may affect both the treatment A and the outcome Y (which makes them confounders), that A may affect Y, and that there is no unmeasured confounding.
21. Line 231
    - Before: With the causal model in hand, we can define the quantity we want to estimate.
    - After: (deleted)
22. Line 250
    - Before: This handbook covers CATEs (@sec-effect-modification), stochastic and modified treatment policies (@sec-adherence-shift, @sec-applied-lmtp), dynamic regimes (@sec-illustrated-ltmle, @sec-applied-lmtp), and optimal individualized regimes (@sec-optimal-regimes).
    - After: This handbook covers CATEs (@sec-effect-modification), stochastic intervention regimes and modified treatment policies (@sec-adherence-shift, @sec-applied-lmtp), dynamic treatment regimes (@sec-illustrated-ltmle, @sec-applied-lmtp), and optimal individualized treatment regimes (@sec-optimal-regimes).
23. Line 264
    - Before: **Identification** is the logical argument that, under stated assumptions, an unobservable causal quantity equals something we *can* compute from observed data, called the statistical estimand. Consistency, exchangeability, and no interference cannot be tested from the data and must be justified by subject-matter knowledge.
    - After: **Identification** is the logical argument that, under stated assumptions, the causal estimand, which we cannot observe, equals a quantity we *can* compute from observed data. That quantity is the statistical estimand. The argument rests on the four assumptions below. Three of them (consistency, exchangeability, and no interference) cannot be tested from the data and must be justified by subject-matter knowledge.
24. Line 268
    - Before: The observed outcome equals the counterfactual outcome under the treatment actually received [@hernan2025whatif]:
    - After: Each patient's observed outcome equals their potential outcome under the treatment they actually received [@hernan2025whatif]:
25. Line 305
    - Before: No interference plus a well-defined treatment together make up what Rubin called the **stable unit treatment value assumption**, or SUTVA. Consistency supplies the well-defined-treatment half. No interference supplies the other half.
    - After: No interference, together with consistency (which requires a well-defined treatment), makes up what Rubin called the **stable unit treatment value assumption**, or SUTVA.
26. Line 309
    - Before: - **Infectious disease.** Interference is a genuine concern for the running example.
    - After: - **Infectious disease.** Interference is a real concern for HIV treatment, which is the setting of the running example.
27. Line 314
    - Before: When interference is plausible, change the estimand. Three routes are standard. Assume **partial interference**, where spillover happens within clusters (households, clinics) but not between them, which makes cluster-level estimands well-defined [@hudgens2008interference]. Define an **exposure mapping** that summarizes the relevant treatment of others, for example the proportion treated in a patient's cluster, and target effects as a function of that summary [@tchetgen2012interference]. Or change the unit of analysis to the cluster, estimating the effect of a cluster-level policy on a cluster-level outcome, which sidesteps interference within the cluster entirely.
    - After: When interference is plausible, change the estimand in one of three standard ways. One is to assume **partial interference**, where spillover happens within clusters (households, clinics) but not between them, which makes cluster-level estimands well-defined [@hudgens2008interference]. A second is to define an **exposure mapping** that summarizes the relevant treatment of others, for example the proportion treated in a patient's cluster, and target effects as a function of that summary [@tchetgen2012interference]. The third is to change the unit of analysis to the cluster, estimating the effect of a cluster-level policy on a cluster-level outcome, which sidesteps interference within the cluster entirely.
28. Line 318
    - Before: With protective spillover, untreated patients in a heavily treated cluster do better than they would otherwise, which shrinks the observed contrast and understates the individual effect while understating the total population benefit by more.
    - After: With protective spillover, untreated patients in a heavily treated cluster do better than they would otherwise, so the observed contrast shrinks. The contrast then understates the individual effect, and it understates the total population benefit by more.
29. Line 321
    - Before: This handbook assumes no interference throughout, which is appropriate for the drug-safety and comparative-effectiveness questions it works through.
    - After: This handbook assumes no interference throughout. That is appropriate for the drug-safety and comparative-effectiveness questions it works through. For the running example it means the outcome is each patient's own mortality, and the effect of treatment on transmission to partners is set aside.
30. Line 339
    - Before: In plain terms, we can estimate the causal effect by (1) modeling the outcome within levels of covariates and treatment, then (2) averaging those predictions over the covariate distribution in the study population. This is the **g-computation identification formula** [@robins1986gformula], the foundation for g-computation, IPTW, augmented inverse probability weighting (AIPW), and targeted maximum likelihood estimation (TMLE).
    - After: The right-hand side is the **g-computation identification formula** [@robins1986gformula], the foundation for g-computation, IPTW, augmented inverse probability weighting (AIPW), and targeted maximum likelihood estimation (TMLE). In plain terms, it takes the difference in mean outcome between treated and untreated patients within each level of the covariates, then averages those differences over the covariate distribution in the study population.
31. Line 347
    - Before: One pitfall is worth naming. Ratio-scale regression coefficients (e.g., log-odds ratios, hazard ratios) are **not** the statistical estimand for the ATE. They are conditional measures on the wrong scale.
    - After: Ratio-scale regression coefficients (e.g., log-odds ratios, hazard ratios) are **not** the statistical estimand for the ATE, because they are conditional measures on the wrong scale.
32. Line 349
    - Before: When the identification assumptions hold, the causal estimand equals the statistical estimand. When they do not, a **causal gap** opens between the two, and Step 6 takes up how large that gap could be.
    - After: When the identification assumptions do not hold, a **causal gap** opens between the causal and statistical estimands, and Step 6 takes up how large that gap could be.
33. Line 354
    - Before: This step turns the identified statistical estimand into an algorithm applied to data. The estimator has to match the statistical estimand from Step 4. A logistic regression coefficient, for example, targets a conditional log-odds ratio, not the marginal risk difference identified by the g-computation formula. Using the wrong estimator for the right estimand is a common mistake.
    - After: In this step we choose an estimator, the algorithm that computes an estimate of the Step 4 statistical estimand from the data. The estimator has to match that estimand. A common mistake is to report a logistic regression coefficient, which targets a conditional log-odds ratio, when the estimand is the marginal risk difference identified by the g-computation formula.
34. Line 358
    - Before: Outcome-blind simulations [@morris2019simulation], in which the analysis pipeline runs on data simulated to match the study's covariate structure but with a known or null treatment effect, let you evaluate estimator performance before the outcome data are accessed.
    - After: Before the outcome data are accessed, you can evaluate estimator performance with outcome-blind simulations [@morris2019simulation], in which the analysis pipeline runs on data simulated to match the study's covariate structure but with a known or null treatment effect.
35. Line 364
    - Before: The resulting causal gap means that even a perfectly estimated statistical quantity may not answer the causal question.
    - After: Because of this causal gap, even a perfectly estimated statistical estimand may not answer the causal question.
36. Line 366
    - Before: Four tools do most of this work:
    - After: Four tools do most of the work in this step. The first three size the causal gap, and the fourth checks the estimator before the outcome is seen:
37. Line 371
    - Before: - **Outcome-blind simulation.** Evaluate the operating characteristics of the estimator (Type I error, coverage, bias) using simulations calibrated to the study data but without access to the real outcome. This is how to check, before the outcome data are available, whether the chosen estimator suits the data structure at hand. The clean-room workflow later in this chapter builds a whole analysis plan this way, and the simulation-design literature [@morris2019simulation; @sofrygin2017simcausal] lays out the mechanics.
    - After: - **Outcome-blind simulation.** Before the outcome data are available, evaluate the operating characteristics of the chosen estimator (Type I error, coverage, bias) using simulations calibrated to the study's covariate structure. The clean-room workflow later in this chapter runs these simulations as part of its outcome-blind stage, and the simulation-design literature [@morris2019simulation; @sofrygin2017simcausal] lays out the mechanics.
38. Line 377
    - Before: Once you have an estimate and have assessed its sensitivity, interpretation connects the statistical result back to the original causal question. Are the identification assumptions plausible in this study? What does the estimate mean for clinical or policy decisions? Does it generalize to other populations?
    - After: Once you have an estimate and have assessed its sensitivity, you connect the statistical result back to the original causal question by asking whether the identification assumptions are plausible in this study, what the estimate means for clinical or policy decisions, and whether it generalizes to other populations.
39. Line 379
    - Before: Align all four and the result is a credible causal estimate. Misalign any one and the result may look precise while answering the wrong question.
    - After: When all four agree, the result is a credible causal estimate, and when any one is out of line with the others, the result may look precise while answering the wrong question.
40. Line 385
    - Before: The analyst locks the analysis plan (target trial, estimand, identification argument, estimator, nuisance learners, diagnostics, decision rules for switching to a fallback estimand if outcome-blind diagnostics fail, and reporting templates) in a document that is filed, and ideally reviewed, before the outcome data are released. Outcome-blind work, including descriptive covariate summaries, propensity-score overlap checks, and simulation calibration to the covariate structure of the study, happens in this "clean" stage.
    - After: The analyst locks the analysis plan in a document that is filed, and ideally reviewed, before the outcome data are released. The plan covers the target trial, estimand, identification argument, estimator, nuisance learners, diagnostics, decision rules for switching to a fallback estimand if outcome-blind diagnostics fail, and reporting templates. The period before the outcomes are released is the "clean" stage, in which the analyst does the outcome-blind work: summarizing the covariates, checking propensity-score overlap, and calibrating simulations to the study's covariate structure.
41. Line 387
    - Before: @sec-clean-room develops the clean-room workflow in full, and @sec-sensitivity-analysis and @sec-hybrid-designs revisit it for estimand adaptation and for designs that combine randomized trials with real-world data.
    - After: @sec-sensitivity-analysis revisits the clean-room workflow for estimand adaptation.
42. Line 406
    - Before: - No confounders of treatment or dropout beyond CD4, age, and sex go unmeasured (sequential exchangeability).
    - After: - Treatment and censoring have no unmeasured confounders given CD4, age, and sex (sequential exchangeability).
43. Line 410
    - Before: Point-treatment versions of this question, which collapse treatment to ever versus never initiating and so carry immortal time bias, are used to teach g-computation (@sec-gcomputation), IPTW (@sec-iptw), and TMLE (@sec-doubly-robust-tmle).
    - After: We teach g-computation (@sec-gcomputation), IPTW (@sec-iptw), and TMLE (@sec-doubly-robust-tmle) on point-treatment versions of this question, which collapse treatment to ever versus never initiating and so carry immortal time bias.
44. Line 412
    - Before: E-values for unmeasured confounding (@sec-sensitivity-analysis), negative control outcomes, and assessment of informative censoring are all needed before drawing causal conclusions.
    - After: Before drawing causal conclusions, we need to compute E-values for unmeasured confounding (@sec-sensitivity-analysis), analyze negative control outcomes, and assess whether censoring is informative.
45. Line 435
    - Before: Covariate balance checks (e.g., standardized mean differences after weighting) can only tell you whether **measured** covariates are balanced between treatment groups.
    - After: Covariate balance checks (e.g., standardized mean differences after weighting) are a useful diagnostic, but they can only tell you whether **measured** covariates are balanced between treatment groups.
46. Line 435
    - Before: Balance checks are a useful diagnostic, but they are never evidence that the exchangeability assumption holds.
    - After: (deleted)
47. Line 463
    - Before: The other protocol elements pin down the rest. Precise definitions of the treatment strategies, applied consistently, underpin **consistency**, so that each person's observed outcome equals their potential outcome under the strategy they actually followed. The eligibility criteria and time zero fix the population and the moment at which **positivity** must hold, so that every eligible person has a nonzero probability of each strategy. Each piece of the protocol maps onto one of the assumptions identification requires.
    - After: Other protocol elements make consistency and positivity concrete. When the treatment strategies are defined precisely and applied the same way to every patient, each person's observed outcome equals their potential outcome under the strategy they actually followed, which is **consistency**. The eligibility criteria and time zero fix the population and the moment at which **positivity** must hold, that is, at which every eligible person must have a nonzero probability of each strategy.

## Specifying the Estimand (`01-03-specifying-the-estimand.qmd`)

1. Line 23
    - Before: Specifying the estimand is its third step, and in pharmacoepidemiology that step is where most disagreements start, because the choices it calls for are rarely written down anywhere in a protocol.
    - After: Specifying the estimand is the third step of the Roadmap, and in pharmacoepidemiology that step is where most disagreements start, because the choices it calls for are rarely written down anywhere in a protocol.
2. Line 74
    - Before: Choosing a strategy comes before choosing an estimator, and the choice matters as much for a plain binary endpoint at twelve months as for a time-to-event analysis.
    - After: You choose a strategy before you choose an estimator, and the strategy matters as much for a plain binary endpoint at twelve months as for a time-to-event analysis.
3. Line 84
    - Before: In the cohort below the four strategies disagree by more than any choice of estimator would.
    - After: In the cohort below, four of the five strategies (treatment policy, hypothetical, composite, and principal stratum) define risk differences that disagree by more than any choice of estimator would. The fifth strategy, while on treatment, needs to know whether a death came before or after discontinuation, and this cohort records only whether each happened. It returns in @sec-estimand-switching, where every event has a month.
4. Line 86
    - Before: Drug A works better than drug B while a patient takes it, and it is tolerated worse, so more patients stop taking it.
    - After: Drug A works better than drug B while a patient takes it, but drug A is tolerated worse, so more patients stop taking it.
5. Line 179
    - Before: Because all four bars are true values computed from the same simulated cohort, the comparison establishes that the spread comes from the question each strategy asks rather than from sampling error or from the choice of estimator.
    - After: All four bars are true values computed from the same simulated cohort, so they differ because each strategy asks a different question, and not because of sampling error or the choice of estimator.
6. Line 181
    - Before: These are the two analysts from the opening paragraph: the first computed the treatment-policy estimand, the second the hypothetical one. The composite estimand changes sign, because it counts stopping the drug as a bad outcome and drug A is stopped nearly twice as often.
    - After: The two analysts in the opening paragraph computed these two estimands: the first the treatment-policy estimand (`r abs(estimands[["Per 1000"]][1])` deaths averted per thousand) and the second the hypothetical one (`r abs(estimands[["Per 1000"]][2])`). The composite estimand changes sign, because it counts stopping the drug as a bad outcome and drug A is stopped `r sprintf("%.1f", disc_rates["A"] / disc_rates["B"])` times as often.
7. Line 183
    - Before: A regulator reviewing a safety signal wants the treatment-policy number. A clinician deciding what to prescribe to a patient who has already tolerated both drugs wants something closer to the principal-stratum number.
    - After: A regulator reviewing a safety signal wants the treatment-policy estimand. A clinician deciding what to prescribe to a patient who has already tolerated both drugs wants something closer to the principal-stratum estimand.
8. Line 183
    - Before: What none of them can do is read a single number off a paper that did not say which one it computed.
    - After: A regulator, a clinician, or a trialist cannot interpret a risk difference from a paper that does not say which of the four estimands it computed.
9. Line 185
    - Before: Estimation is a separate problem, and the strategies differ sharply in how hard they are to estimate.
    - After: Estimation is a separate problem, and the four estimands differ sharply in how hard they are to estimate.
10. Line 203
    - Before: That agreement is what identification gives us here: treatment depends only on the three baseline covariates, so adjusting for those three covariates is enough.
    - After: They agree because the treatment-policy estimand is identified here: treatment depends only on the three baseline covariates, so adjusting for those three covariates is enough.
11. Line 205
    - Before: The tolerability marker in this simulation affects death only through discontinuation, so an outcome regression on the baseline covariates, fitted among the patients who stayed on their drug and averaged over everyone, would still give the right answer.
    - After: The tolerability marker in this simulation affects death only through discontinuation, so you would still get the right answer by fitting an outcome regression on the baseline covariates among the patients who stayed on their drug and averaging its predictions over everyone.
12. Line 205
    - Before: Treatment then changes the marker, and the marker changes both later treatment and the outcome, which is the treatment-confounder feedback of @sec-longitudinal-confounding.
    - After: In that case treatment changes the marker, and the marker changes both later treatment and the outcome, which is the treatment-confounder feedback of @sec-longitudinal-confounding.
13. Line 212
    - Before: (nothing; text added)
    - After: Prescribers give drug A less often to patients whose marker is high at the start.
14. Line 212
    - Before: The monthly probability of the adverse event rises with the marker, age and comorbidity, and drug A raises it further while the patient takes it. Prescribers give drug A less often to patients whose marker is high at the start.
    - After: The monthly probability of the adverse event rises with the marker, age and comorbidity, and it is higher still while a patient is taking drug A.
15. Line 214
    - Before: As in the first example, the code makes every random draw a patient needs once and reuses it, so the same patient can be followed on either drug and under any switching rule.
    - After: As in the first example, the code generates each patient's random numbers once and reuses them, so the same patient can be followed on either drug and under any switching rule.
16. Line 214
    - Before: A value of 1 gives the switching of the cohort, and 0 gives a world in which no one switches.
    - After: With `switch_factor` set to 1, patients switch with the probabilities described above, and with it set to 0 no one switches.
17. Line 283
    - Before: - While on treatment: the risk of an event by month 12 that occurs before any switch.
    - After: - While on treatment: the risk that the event occurs by month 12 and before any switch.
18. Line 287
    - Before: The chunk below computes the truths at five switching intensities, which the figure further down uses. The table uses the cohort's own intensity, and the sustained-use risk is the treatment-policy risk when no one switches.
    - After: The chunk below computes the true values at five settings of `switch_factor`, and the figure further down plots all five. @tbl-switching-truth reports the true values with `switch_factor` set to 1. The exception is the sustained-use risk, which is the treatment-policy risk from the run with `switch_factor` set to 0, where no one switches.
19. Line 324
    - Before: The Cox analyses run on a separate analysis draw of 5,000 patients, and each model adjusts for age, comorbidity and the baseline marker.
    - After: We fit the Cox models to a separate simulated sample of 5,000 patients, and each model adjusts for age, comorbidity and the baseline marker.
20. Line 356
    - Before: @tbl-switching-truth puts the true risks of each strategy next to the hazard ratio from the Cox analysis paired with it. Its purpose is to show how far apart the five questions are in one cohort, and how the summary measure a Cox analysis reports differs from the risk contrast each strategy targets.
    - After: @tbl-switching-truth puts the true risks of each strategy next to the hazard ratio from the Cox analysis paired with it, so that you can see how far apart the five questions are in one cohort and how the hazard ratio differs from the risk contrast each strategy targets.
21. Line 360
    - Before: Hazard ratios (drug A versus drug B, adjusted for age, comorbidity and the baseline marker) and their 95% confidence intervals come from one analysis draw of 5,000 patients.
    - After: Hazard ratios (drug A versus drug B, adjusted for age, comorbidity and the baseline marker) and their 95% confidence intervals come from one simulated sample of 5,000 patients.
22. Line 383
    - Before: Sustained use gives a risk difference of `r sw_pp(sw_true["sustained_use", "RD"])` percentage points, the largest of the strategies that count only the adverse event, because a switch removes the added risk of drug A and lets the marker fall, and switching is more common on drug A. The treatment-policy difference, `r sw_pp(sw_true["treatment_policy", "RD"])` points, keeps those switches as part of what starting drug A means.
    - After: Sustained use gives a risk difference of `r sw_pp(sw_true["sustained_use", "RD"])` percentage points, the largest among the strategies that count only the adverse event. Under the other strategies patients switch, more often on drug A, and a switch removes the added risk of drug A and lets the marker fall. The treatment-policy strategy counts those switches as part of what starting drug A means, and its difference is smaller, `r sw_pp(sw_true["treatment_policy", "RD"])` points.
23. Line 385
    - Before: The hazard ratios summarize something else.
    - After: The hazard ratios in the last column do not summarize the same quantity as the risk contrasts.
24. Line 385
    - Before: The pairings in the table make the difference concrete.
    - After: (deleted)
25. Line 385
    - Before: The marker prompts the switch and predicts the event, so the patients who remain under observation have a lower risk than those who switched, and an estimate of the sustained-use risk has to model the marker history.
    - After: The marker prompts the switch and predicts the event, so the patients who remain under observation have a lower risk than those who switched, and to estimate the sustained-use risk, the analysis has to model the marker history.
26. Line 385
    - Before: These hazard ratios come from a single draw of 5,000 patients and illustrate what each analysis reports. Judging how far each one falls from its strategy's risk ratio on average would take many repeated draws.
    - After: These hazard ratios come from a single simulated sample of 5,000 patients and illustrate what each analysis reports. It would take many simulated samples to judge how far each hazard ratio falls, on average, from its strategy's risk ratio.
27. Line 387
    - Before: Its purpose is to show whether the strategies agree when switching is rare and how they separate as switching becomes common.
    - After: It shows whether the strategies agree when switching is rare and how they separate as switching becomes common.
28. Line 391
    - Before: The horizontal axis is the resulting share of patients who would switch off drug A within 12 months, and the dotted line marks the switching of the cohort in the table above.
    - After: The horizontal axis is the resulting share of patients who would switch off drug A within 12 months, and the dotted line marks that share with `switch_factor` set to 1, the setting of @tbl-switching-truth.
29. Line 428
    - Before: With no switching, all five strategies have the same risk difference, `r sw_pp(sw_true["sustained_use", "RD"])` percentage points, because they ask the same question when no one switches. As switching rises, to `r sw_pct(max(sw_truths$switched_A), 0)` of drug A patients at three times the cohort's rate, the treatment-policy and while-on-treatment differences fall, the composite difference grows, and the principal stratum shrinks to `r sw_pct(min(sw_truths$stratum), 0)` of the cohort.
    - After: When no one switches, the five strategies ask the same question and have the same risk difference, `r sw_pp(sw_true["sustained_use", "RD"])` percentage points. As switching rises, to `r sw_pct(max(sw_truths$switched_A), 0)` of drug A patients with `switch_factor` set to 3, the treatment-policy and while-on-treatment differences fall, the composite difference grows, and the principal stratum shrinks to `r sw_pct(min(sw_truths$stratum), 0)` of the cohort.
30. Line 428
    - Before: When few patients switch, the strategies give similar answers. When many switch, a result cannot be interpreted until the protocol names the strategy.
    - After: The strategies give similar answers when few patients switch, but when many switch a result cannot be interpreted until the protocol names the strategy.
31. Line 430
    - Before: @sec-switching-lmtp fits sequentially doubly robust estimators from the `lmtp` package to this simulation for sustained use, while on treatment and the composite, together with a stochastic intervention that halves the switching probability, and estimates the principal-stratum effect with principal-score weighting.
    - After: @sec-switching-lmtp applies sequentially doubly robust estimators from the `lmtp` package to this simulation for the sustained-use, while-on-treatment and composite strategies and for a stochastic intervention that halves the switching probability, and it estimates the principal-stratum effect with principal-score weighting.
32. Line 435
    - Before: Their CD4 at twelve months is not missing. It does not exist.
    - After: Their CD4 count at twelve months does not exist, which is a different problem from a count that exists and was not recorded.
33. Line 439
    - Before: How far wrong can that comparison go when nothing else is wrong with the study? The simulation below answers that.
    - After: The simulation below shows how far wrong the survivor contrast can go when nothing else is wrong with the study.
34. Line 483
    - Before: Three practical options remain, in the order most analyses should consider them:
    - After: Reporting the survivor contrast as a treatment effect cannot be defended, which leaves three practical options, in the order most analyses should consider them:
35. Line 489
    - Before: Reporting the survivor contrast and calling it a treatment effect is the one option with no defense.
    - After: (deleted)
36. Line 492
    - Before: The never-discontinuers of the earlier simulation are another instance.
    - After: The patients who would stay on either drug, the principal stratum of the first simulated cohort, are another instance.
37. Line 494
    - Before: Principal strata are useful because they are the only subgroups defined by a post-treatment variable whose membership stays fixed across the two arms, which is what makes a contrast within them causal.
    - After: Principal strata are useful because, among subgroups defined by a post-treatment variable, they are the only ones that contain the same patients in either arm, which is what makes a contrast within them causal.
38. Line 501
    - Before: Identification turns it into a function of the observed data distribution, which is step four of @sec-roadmap, and estimation then targets that function. Keeping the three levels apart, the causal estimand, the statistical estimand, and the estimator, is what lets a reviewer see where an analysis went wrong.
    - After: Identification, step four of the Causal Roadmap (@sec-roadmap), turns it into the statistical estimand, which is a function of the observed data distribution, and estimation then targets that function. When the causal estimand, the statistical estimand, and the estimator are kept apart, a reviewer can see where an analysis went wrong.
39. Line 503
    - Before: In practice that means writing the estimand table before looking at the outcome data. @sec-clean-room builds an entire workflow around that idea, with the outcome masked until the design is locked.
    - After: In practice, we keep the causal estimand, the statistical estimand, and the estimator apart by filling in the five attributes of @tbl-estimand-attributes for the study before looking at the outcome data. The clean-room workflow described in @sec-roadmap is built around that idea, with the outcome masked until the analysis plan is locked.
40. Line 518
    - Before: That is the survivor contrast, and it is not a causal effect, because the people who took drug A are not the people who took drug B.
    - After: That contrast has the same defect as the survivor contrast and is not a causal effect, because the subgroup who took their drug is a different set of people in each arm.
41. Line 518
    - Before: If they mean the effect if everyone had stayed on treatment, that is the hypothetical strategy, estimable with longitudinal g-methods that model the discontinuation process.
    - After: If they mean the effect had everyone stayed on treatment, that is the hypothetical strategy, estimable with longitudinal estimators (the g-methods or L-TMLE) that model the discontinuation process.
42. Line 523
    - Before: Why does the composite strategy in the worked example reverse the sign of the effect, and is that a flaw in the strategy?</strong></summary>
    - After: Why does the composite strategy in the first simulated cohort reverse the sign of the effect, and is that a flaw in the strategy?</strong></summary>
43. Line 525
    - Before: Drug A is discontinued nearly twice as often as drug B, so those extra discontinuations outweigh the mortality advantage and the combined risk comes out higher under drug A.
    - After: Drug A is discontinued `r sprintf("%.1f", disc_rates["A"] / disc_rates["B"])` times as often as drug B, so those extra discontinuations outweigh the mortality advantage and the combined risk comes out higher under drug A.

## Design and Time Zero in Registry Data (`01-04-design-and-time-zero.qmd`)

1. Line 23
    - Before: Whether the data can answer that question depends on three design choices: who enters the study and when, how long a patient has to start treatment before they count as a non-starter, and how continuous records are mapped onto the discrete time grid that longitudinal estimators need.
    - After: Whether the data can answer that question depends on three design choices: who enters the study and when, how long after time zero a patient may still start treatment and count as an initiator, and how continuous records are mapped onto the discrete time grid that longitudinal estimators need.
2. Line 30
    - Before: - Build a grace period into the protocol and estimate it with clone-censor-weight, which copies each patient into every arm their records still allow
    - After: - Build a grace period into the protocol, then estimate the risk in each arm with clone-censor-weight, which copies each patient into every arm and follows each copy only while the patient's records fit that arm's protocol
3. Line 41
    - Before: Twelve months is a common default in claims data, and it is a convention rather than a finding about any particular drug.
    - After: Twelve months is a common default in claims data, but it is a convention and not a finding about any particular drug.
4. Line 51
    - Before: Confounding by indication is the standard name for the problem. No adjustment set removes it fully when the indication is a clinical judgment that was never recorded.
    - After: The standard name for this problem is confounding by indication, and no adjustment set removes it fully when the indication is a clinical judgment that was never recorded.
5. Line 55
    - Before: Registry data have a structural problem here that trial data do not.
    - After: When the comparison has to be with untreated patients, registry data have a structural problem that trial data do not.
6. Line 57
    - Before: Matching on calendar day gives the untreated group a time zero, and it also changes the estimand. Because each control is chosen to match an initiator, the matched cohort is built around the initiators, and the resulting contrast is closer to the average treatment effect on the treated than to the average treatment effect in the whole eligible population.
    - After: Matching on calendar day gives the untreated group a time zero, but it also changes the estimand. Each untreated patient is chosen to match an initiator, so the matched cohort is built around the initiators, and the resulting contrast is closer to the average treatment effect on the treated than to the average treatment effect in the whole eligible population.
7. Line 69
    - Before: Taking every eligible moment maximizes the sample size, and it departs from the target trial, the hypothetical randomized trial whose protocol the analysis is written to follow (@sec-roadmap), because no real trial enrolls the same person three times. Rows from the same patient are correlated, and a patient's later entries are conditioned on having survived their earlier ones.
    - After: Taking every eligible moment maximizes the sample size, but no real trial enrolls the same person three times, so the analysis departs from the target trial, the hypothetical randomized trial whose protocol it is written to follow (@sec-roadmap). Entries from the same patient are correlated, and a patient contributes a later entry only if they survived the earlier ones.
8. Line 71
    - Before: Taking the first eligible moment gives one time zero per patient, and it distorts the covariate distribution in a way that is easy to miss.
    - After: Taking the first eligible moment gives one time zero per patient, but it distorts the covariate distribution in a way that is easy to miss.
9. Line 75
    - Before: This takes more work than the other three conventions, and it discards less data.
    - After: This takes more work than the other three conventions, but it discards less data.
10. Line 80
    - Before: Protocols allow a window, such as "initiate within 30 days of diagnosis", because treatment in practice begins some time after the decision to treat.
    - After: Treatment in practice begins some time after the decision to treat, so protocols allow a grace period, a window after time zero in which the patient may still initiate (for example, "initiate within 30 days of diagnosis").
11. Line 82
    - Before: A window, however, creates a problem for the analysis.
    - After: A grace period, however, creates a problem for the analysis.
12. Line 82
    - Before: The patient also had to survive those 21 days to be classified as treated at all, while anyone who died on day 10 is classified as untreated. The treated arm therefore cannot contain an early death, and the survival advantage that follows is immortal time bias [@suissa2008immortal].
    - After: The patient also had to survive those 21 days to be classified as treated at all, while a patient who died on day 10 without initiating is classified as untreated. The treated arm therefore cannot contain a death that came before initiation, and the survival advantage that follows is immortal time bias [@suissa2008immortal].
13. Line 86
    - Before: The procedure therefore assigns every patient to every arm, and then censors each copy at the moment the patient's records stop being consistent with that arm's protocol. The copy in the "initiate within the grace period" arm is censored at the end of the grace period if the patient has not initiated by then. The copy in the "do not initiate" arm is censored at the start of the month in which the patient initiates.
    - After: The procedure therefore places a copy of every patient (a clone) in every arm, and then censors each clone at the moment the patient's records stop being consistent with that arm's protocol. The clone in the "initiate within the grace period" arm is censored at the end of the grace period if the patient has not initiated by then. The clone in the "do not initiate" arm is censored at the start of the month in which the patient initiates.
14. Line 86
    - Before: The remaining follow-up is therefore weighted by the inverse probability of not yet having been censored, a device called inverse probability of censoring weighting, built on the same reasoning as the treatment weights of @sec-iptw.
    - After: The remaining follow-up is therefore weighted by the inverse probability of not yet having been censored. This is inverse probability of censoring weighting, and it uses the reasoning that @sec-iptw later develops for treatment weights.
15. Line 88
    - Before: A patient who dies on day 10 without initiating dies in both arms, and that is what removes the bias. Their death counts against the treated arm as well as the untreated one, because on day 10 they were still following both protocols.
    - After: A patient who dies on day 10 without initiating was still following both protocols on that day, so the death counts in the "initiate within the grace period" arm as well as in the "do not initiate" arm, and that is what removes the bias.
16. Line 121
    - Before: The repair follows the three steps of clone-censor-weight. The code builds a person-month panel, fits a model for the monthly hazard of initiation, and uses it to construct the two arms and the weights that correct for the artificial censoring.
    - After: The repair applies clone-censor-weight to the simulated cohort. The code first builds a person-month panel and fits a model for the monthly hazard of initiation. It then builds the two arms, censors each clone where its protocol requires, and uses the fitted model to compute the weights that correct for that artificial censoring.
17. Line 211
    - Before: They differ only in how follow-up is assigned to arms: by what the patient turned out to do later, or by what each arm's protocol allowed at the time. The gap therefore came from the first of those two rules and not from the drug.
    - After: They differ only in how follow-up is assigned to arms. The naive split assigns follow-up by what the patient turned out to do later, and the gap appears only there. Clone-censor-weight assigns follow-up by what each arm's protocol allowed at the time.
18. Line 213
    - Before: The artificial censoring, in turn, is ignorable only given the variables in the initiation model.
    - After: The weights, in turn, correct for the artificial censoring only if the variables in the initiation model include every common cause of initiation and death.
19. Line 222
    - Before: The discretized record then holds one treatment value for window two and one HbA1c value for window two, and an analysis that adjusts the window-two treatment for the window-two covariate treats that covariate as the state of the patient before the decision, although it was recorded two months after it.
    - After: (deleted)
20. Line 222
    - Before: (nothing; text added)
    - After: The fall and the stop both land in window two, and the discretized record holds one treatment value and one HbA1c value for that window. An analysis that adjusts for the window-two HbA1c when it models window-two treatment takes that value as the patient's state before the clinician stopped the drug, although the value was recorded two months after the stop.
21. Line 260
    - Before: The lag is unnecessary when the timestamps show that the covariate was measured before the treatment decision inside the window.
    - After: When the timestamps show that, within a window, the covariate was measured before the treatment decision, the lag is unnecessary.
22. Line 272
    - Before: Variables of the same kind, inside the same interval, have no ordering in the discretized data even though they had one in real time. If two concurrent variables are adjusted for each other and the true order runs the other way, the analysis conditions on a consequence of the exposure whose effect it is estimating.
    - After: Two variables of the same kind in the same window have no order in the discretized data, even though they had one in continuous time. If the analysis adjusts for a covariate from the same window as the treatment, and the treatment in fact came first, it conditions on a consequence of the treatment whose effect it is estimating.
23. Line 276
    - Before: If treatment status and the outcome rarely change within a month, monthly windows lose almost nothing.
    - After: If treatment status and the outcome rarely change within a month, monthly windows lose almost nothing compared with the dated records.
24. Line 278
    - Before: A single wide dataset forces one ordering on every nuisance model, meaning every model an estimator fits along the way, such as the initiation model, the censoring model and the outcome regression. Keeping the records in long, timestamped form, and extracting a causally ordered wide dataset separately for each nuisance regression, lets each model use exactly the history available before the variable it is predicting. This takes more code, and it prevents the class of error described above.
    - After: A nuisance model is any model an estimator fits on the way to its estimate, such as the initiation model, the censoring model, and the outcome regression. A single wide dataset forces one ordering on all of them. If you keep the records in long, timestamped form and extract a causally ordered wide dataset separately for each nuisance model, each model can use exactly the history available before the variable it predicts. This takes more code, but it prevents the class of error described above.
25. Line 283
    - Before: A design table says what had to be true of the data for an estimate to mean what the estimand table claims. Fill both in before the outcome is unmasked, as @sec-clean-room recommends.
    - After: A design table records each design decision and what that decision does to the meaning of the estimate. Fill both in before the outcome is unmasked, as the clean-room workflow of @sec-roadmap recommends.
26. Line 295
    - Before: A design table for the running case study {#tbl-design-table}
    - After: A design table for an active-comparator new-user study with a 6-month grace period {#tbl-design-table}
27. Line 303
    - Before: They are right that the variance needs care and wrong about the bias. The point estimate is not double counted in any meaningful sense: each clone contributes follow-up only while it remains compatible with its arm's protocol, and the weights correct for the selection that censoring induces.
    - After: They are right that the standard errors need care, and wrong about the point estimate. Cloning does not double count the data there in any meaningful sense, because each clone contributes follow-up only while it remains compatible with its arm's protocol, and the weights correct for the selection that censoring induces.
28. Line 310
    - Before: How many patients survive the criterion, and who they are.
    - After: Check how many patients remain after the criterion is applied, and how they differ from the patients it excludes.
29. Line 310
    - Before: If the retained cohort is older and sicker, the estimand has shifted to a different population, and the longer washout has bought a cleaner definition of "new user" at the cost of the population the study claims to describe.
    - After: If the retained cohort is older and sicker, the estimand has shifted to a different population. The longer washout then defines "new user" more cleanly, and the cohort no longer matches the population the study claims to describe.
30. Line 317
    - Before: Treating a consequence of treatment as though it were a confounder means adjusting for part of the causal pathway.
    - After: When the analysis mistakes a consequence of the drug for a confounder, it adjusts for part of the causal pathway.
31. Line 338
    - Before: Design decides which comparisons the data can support, and it says nothing about how to compute a contrast from a comparison that is supported. @sec-gcomputation adds the first estimator that does: it fits a model for the outcome, sets treatment to each value in turn, and averages the predictions. @sec-positivity-overlap then adds the diagnostics for deciding whether the data support that contrast at the covariate values it averages over.
    - After: The design choices in this chapter determine which contrasts the data can support, and they do not tell you how to estimate one. @sec-gcomputation introduces the first estimator: it fits a model for the outcome, sets treatment to each value in turn, and averages the predictions. @sec-positivity-overlap then adds the diagnostics for checking whether both arms are observed at the covariate values the estimator averages over.

## Outcome Modeling and Standardization (G-Computation) (`02-01-gcomputation.qmd`)

1. Line 23
    - Before: The method reconstructs what would have happened if *everyone* received treatment ($A=1$) and, separately, if *everyone* received control ($A=0$). The contrast between those two reconstructed worlds, $E[Y(1)] - E[Y(0)]$, is the average treatment effect (ATE) on the risk scale.
    - After: The average treatment effect (ATE) on the risk scale is $E[Y(1)] - E[Y(0)]$, the contrast between the world in which everyone is treated ($A=1$) and the world in which no one is ($A=0$).
2. Line 34
    - Before: - **Positivity**: every covariate stratum has a positive probability of receiving each treatment level, so the model is never asked to extrapolate into regions with no support.
    - After: - **Positivity**: people in every covariate stratum have a positive probability of receiving each treatment level, so the outcome model never has to predict for a treatment level that no one with those covariates received.
3. Line 48
    - Before: The chunk below loads that snapshot, with one summary row for each patient in the cohort.
    - After: The chunk below loads that snapshot.
4. Line 80
    - Before: It tells you the association between HAART initiation and mortality *holding confounders fixed*, which is not the population-level risk difference we want. The next two steps, prediction and averaging, are what turn this model into a marginal risk difference.
    - After: It describes how HAART initiation is associated with mortality *holding confounders fixed*, which is not the marginal (population-level) risk difference we want. The next two steps, prediction and averaging, turn this model into that marginal risk difference.
5. Line 85
    - Before: The second step asks two "what if" questions for *every single person* in the dataset, regardless of what treatment they actually received: what if this person had been treated ($A=1$)? What if untreated ($A=0$)?
    - After: For *every person* in the dataset, regardless of what treatment they actually received, the second step asks what the risk of death would be had that person initiated HAART ($A=1$) and what it would be had they not ($A=0$).
6. Line 98
    - Before: Here `p1[i]` and `p0[i]` are the predicted outcomes for person *i* under treatment and control, respectively.
    - After: Here `p1[i]` is the predicted risk of death for person *i* had they initiated HAART, and `p0[i]` is the predicted risk had they not.
7. Line 102
    - Before: Averaging the counterfactual predictions over the *entire population* turns model-based predictions into a population-level estimate: a standardized (marginal) risk difference, the same quantity a well-randomized trial would estimate.
    - After: Averaging the predicted risks under $A=1$ over the *entire population*, and doing the same for the predicted risks under $A=0$, gives two standardized risks, and their difference is the standardized (marginal) risk difference, the same quantity a well-randomized trial would estimate.
8. Line 160
    - Before: @tbl-gcomp-contrasts collects three contrasts computed from the same counterfactual predictions.
    - After: @tbl-gcomp-contrasts reports the risk difference alongside the relative risk and the prevented fraction.
9. Line 162
    - Before: None of the three is available from a single logistic regression coefficient. You would have to exponentiate and back-transform under strong scale assumptions, whereas g-computation reads each contrast straight off the predicted counterfactual risks.
    - After: To get any of the three contrasts in @tbl-gcomp-contrasts from a single logistic regression coefficient, you would have to exponentiate the coefficient and back-transform it under strong scale assumptions, whereas g-computation computes each of them from the two standardized risks and, for the prevented fraction, the observed risk.
10. Line 167
    - Before: The prevented fraction is $(P(Y(0)=1) - P(Y=1)) / P(Y(0)=1)$, the share of the deaths that would occur under no treatment that the current treatment distribution prevents.
    - After: The prevented fraction is $(P(Y(0)=1) - P(Y=1)) / P(Y(0)=1)$. Treatment as people actually received it prevents some of the deaths that would occur if no one were treated, and the prevented fraction is that share.
11. Line 179
    - Before: In plain terms, this averages the predicted outcomes under treatment (or control) across the full study population, weighting each prediction by the population's covariate distribution. The estimand has not changed: it is still $E[Y(1)] - E[Y(0)]$, the population-level risk difference. What the three steps add is an estimator of that quantity, built entirely out of a model for the outcome.
    - After: In plain terms, the formula takes the predicted outcome under treatment level $a$ for each person and averages those predictions across the full study population, which weights each prediction by the population's covariate distribution. The three steps estimate the same estimand as before, $E[Y(1)] - E[Y(0)]$, using only a model for the outcome.
12. Line 192
    - Before: G-computation connects the two. It uses the conditional model internally but standardizes over the population to produce the marginal effect.
    - After: G-computation fits the conditional model and then standardizes its predictions over the population to produce the marginal risk difference.
13. Line 202
    - Before: If that model is wrong, because it omits interactions or assumes linearity where the relationship is nonlinear, bias propagates directly into the causal estimate.
    - After: If that model is wrong, because it omits interactions or assumes linearity where the relationship is nonlinear, the causal estimate is biased.
14. Line 202
    - Before: With inverse probability of treatment weighting (IPTW), a positivity problem is visible in the weights, which become extreme. A wrong functional form in g-computation produces no comparable signal: the model returns a number, and nothing in the output indicates that the number is biased. Always check residuals and consider flexible alternatives (see @sec-doubly-robust-tmle).
    - After: When the functional form is wrong, the model still returns a number, and the fitted model prints no warning that the number is biased. You have to look for the misspecification yourself: check residuals, compare alternative specifications, and consider flexible alternatives (see @sec-doubly-robust-tmle).
15. Line 207
    - Before: How large a bias can a misspecified outcome model produce? A simulation with a known answer makes it concrete. We simulate a world in which treatment is concentrated among older patients but its benefit is concentrated among younger ones [@sofrygin2017simcausal].
    - After: To see how large a bias a misspecified outcome model can produce, we simulate a world in which treatment is concentrated among older patients but its benefit is concentrated among younger ones [@sofrygin2017simcausal].
16. Line 237
    - Before: The main-terms estimate falls short of the true risk difference by about `r round(100 * (true_ate - ate_wrong) / true_ate)`%, while the correctly specified model recovers the truth to within sampling error. The reason lies in how the simulated world was built. Most treated patients are older than 60, and in that group treatment has no effect, so a model with a single treatment coefficient learns a small effect and then extrapolates it to the younger patients who would have benefited most.
    - After: The main-terms estimate (`main_terms`) falls short of the true risk difference by about `r round(100 * (true_ate - ate_wrong) / true_ate)`%, while the model with the age-specific effect (printed as `flexible`) recovers the truth to within sampling error. The main-terms model falls short because most treated patients are older than 60, and in that group treatment has no effect, so a model with a single treatment coefficient learns a small effect and then extrapolates it to the younger patients who would have benefited most.
17. Line 239
    - Before: Super Learner (@sec-superlearner) removes that guesswork: instead of specifying the functional form yourself, you supply a library of algorithms and let cross-validation choose among them [@vanderLaan2007superlearner]. Later chapters therefore build g-computation and targeted maximum likelihood estimation (TMLE) on machine learning instead of a single hand-specified regression.
    - After: Super Learner (@sec-superlearner) removes that guesswork: instead of specifying the functional form yourself, you supply a library of candidate models and let cross-validation combine them into one prediction [@vanderLaan2007superlearner]. Later chapters therefore build g-computation and targeted maximum likelihood estimation (TMLE) on flexible learners instead of a single hand-specified regression.
18. Line 257
    - Before: G-computation handles near-positivity violations differently from IPTW, and the difference lies in what the output shows you.
    - After: When positivity nearly fails, g-computation and inverse probability of treatment weighting (IPTW) differ in what the output shows you.
19. Line 257
    - Before: @sec-positivity-overlap covers positivity and overlap on their own, with diagnostics and remedies.
    - After: @sec-positivity-overlap covers positivity and overlap on their own and gives diagnostics and remedies.
20. Line 273
    - Before: One alternative is to replace the parametric model with a data-adaptive learner (random forests, gradient boosting, generalized additive models, or a Super Learner ensemble) [@vanderLaan2007superlearner], which loosens the parametric assumptions. Later chapters combine Super Learner with **TMLE** [@vanderLaan2006tmle].
    - After: You can loosen that requirement with a flexible learner (random forests, gradient boosting, generalized additive models, or a Super Learner ensemble) [@vanderLaan2007superlearner], and later chapters combine Super Learner with **TMLE** [@vanderLaan2006tmle].
21. Line 278
    - Before: Super Learner is an ensemble that uses cross-validation to combine many candidate models into a single prediction, introduced in full in @sec-superlearner. Until then you can read the `SuperLearner(...)` call below as a flexible stand-in for the single logistic regression (a generalized linear model): same role (predict the outcome given treatment and covariates), but it lets the data choose the functional form instead of you guessing it.
    - After: Super Learner is an ensemble that uses cross-validation to combine many candidate models into a single prediction. @sec-superlearner introduces it in full. Until then, read the `SuperLearner(...)` call below as a replacement for the logistic regression. It does the same job, predicting the outcome from treatment and covariates, but the data choose the functional form and you do not have to guess it.
22. Line 308
    - Before: The printed value is the same standardized risk difference as in @tbl-gcomp-riskdiff, with a Super Learner ensemble in place of the single logistic regression.
    - After: The printed value estimates the same quantity as `ate` in @tbl-gcomp-riskdiff, the standardized risk difference, with the outcome model fit by a Super Learner ensemble instead of a single logistic regression.
23. Line 308
    - Before: If they are close, the main-terms regression was flexible enough for these data.
    - After: Here the Super Learner estimate is `r round(100 * mean(p1_sl - p0_sl), 2)` percentage points and the logistic regression estimate is `r round(100 * ate, 2)` percentage points. If they are close, the logistic regression from Step 1 was flexible enough for these data.
24. Line 315
    - Before: This is a practical limitation of the plug-in approach, not a fundamental property of g-computation: influence-function-based variance estimators exist under regularity conditions and are used by TMLE (covered in @sec-doubly-robust-tmle).
    - After: The standard error is missing because these three steps do not compute one, not because g-computation cannot have one: variance estimators based on the influence function exist under regularity conditions, and TMLE uses them (@sec-doubly-robust-tmle).
25. Line 338
    - Before: This works, but it is computationally expensive, because every resample repeats the whole procedure.
    - After: The bootstrap works, but it is computationally expensive, because every resample repeats the whole procedure.
26. Line 338
    - Before: TMLE in particular pairs the outcome-modeling strengths of g-computation with formal inference, one reason it is the recommended approach in later chapters.
    - After: TMLE starts from the same outcome model as g-computation and adds formal inference, which is one reason we recommend it in later chapters.
27. Line 344
    - Before: That three-step standardization is what converts a conditional model into a marginal estimate. Its main vulnerability is outcome-model misspecification. Flexible learners (@sec-superlearner) and doubly robust methods such as TMLE (@sec-doubly-robust-tmle) address that in later chapters.
    - After: The second and third steps, prediction and standardization, are what convert a conditional model into a marginal estimate. G-computation is most vulnerable to a misspecified outcome model, which flexible learners (@sec-superlearner) and doubly robust methods such as TMLE (@sec-doubly-robust-tmle) address in later chapters.
28. Line 368
    - Before: The conditional model is an intermediate tool. The final quantity is a population-level causal contrast.
    - After: (deleted)

## Inverse Probability of Treatment Weighting (IPTW) (`02-02-iptw.qmd`)

1. Line 18
    - Before: Both target the same estimand under the same identifying assumptions, and differ only in which model has to be right.
    - After: IPTW and g-computation target the same estimand under the same identifying assumptions and differ only in which model has to be right.
2. Line 24
    - Before: IPTW reweights observational data so that, in the weighted sample, treatment appears as if it were randomized given measured covariates.
    - After: IPTW reweights observational data to create a **pseudo-population** in which treatment appears as if it were randomized given the measured confounders.
3. Line 24
    - Before: The result is a **pseudo-population** where the measured confounders are balanced across treatment groups, as in a randomized trial, provided the propensity model is correct.
    - After: Provided the model for treatment assignment is correct, the measured confounders are balanced across treatment groups in that pseudo-population, as in a randomized trial.
4. Line 42
    - Before: That property lets a single number stand in for adjustment on many covariates, although it removes confounding by those covariates only under the separately assumed exchangeability given $W$.
    - After: That property lets a single number stand in for adjustment on many covariates, although adjusting for the score removes all confounding only if exchangeability given $W$, a separate assumption, also holds.
5. Line 52
    - Before: Under the same identification assumptions from @sec-roadmap (consistency, exchangeability, and positivity), the average potential outcome under treatment can be expressed as
    - After: Under the identifying assumptions from @sec-roadmap (consistency, exchangeability, and positivity), the average potential outcome under treatment can be expressed as
6. Line 64
    - Before: In plain terms, we recover the average outcome under treatment by upweighting treated individuals who were unlikely to be treated (given their covariates) and downweighting those who were very likely to be treated.
    - After: In plain terms, we recover the average outcome under treatment by upweighting treated patients who were unlikely to be treated (given their covariates) and downweighting those who were very likely to be treated.
7. Line 113
    - Before: Whether both treatment groups cover the same range of scores, which is what positivity needs, takes a plot.
    - After: Positivity requires both treatment groups to cover the same range of scores, and a plot of the scores by treatment group shows whether they do.
8. Line 133
    - Before: In this example (@fig-ps-overlap), the propensity score distributions for treated and untreated overlap substantially. This is what **good overlap** looks like. The two density curves cover mostly the same range of propensity scores, even though their peaks differ.
    - After: In this example (@fig-ps-overlap), the density curves for treated and untreated patients cover mostly the same range of propensity scores, even though their peaks differ. Curves that share a range in this way are what **good overlap** looks like.
9. Line 148
    - Before: Unstabilized weights are the basic form of IPTW weights. For each individual, the weight is the inverse of the probability of receiving the treatment they actually received.
    - After: The IPTW weights defined above are called unstabilized weights. For each patient, the weight is the inverse of the probability of receiving the treatment they actually received.
10. Line 150
    - Before: For example, an untreated patient with a propensity score of 0.95 (very likely to be treated, yet was not) receives a weight of $1 / (1 - 0.95) = 20$, meaning this single person counts as 20 in the pseudo-population.
    - After: For example, an untreated patient with a propensity score of 0.95 (very likely to be treated, yet was not) receives a weight of $1 / (1 - 0.95) = 20$, so this one patient counts as 20 patients in the pseudo-population.
11. Line 168
    - Before: Stabilized weights multiply the standard IPTW weights by the **marginal probability of treatment** [@hernan2025whatif; @cole2008ipw] (the overall proportion of patients in each patient's own treatment group, ignoring covariates).
    - After: A stabilized weight is the unstabilized weight multiplied by the **marginal probability of the treatment the patient received** [@hernan2025whatif; @cole2008ipw] (the proportion of all patients who are in that patient's treatment group, ignoring covariates).
12. Line 168
    - Before: It does not affect consistency for the marginal causal effect. Consistency of an estimator means that it approaches the true value as the sample grows, a different idea from the consistency assumption.
    - After: The weighted estimator stays consistent for the marginal causal effect, meaning that it approaches the true value as the sample grows, which is a different idea from the consistency assumption.
13. Line 170
    - Before: For a binary treatment, the stabilized weight for individual $i$ is:
    - After: For a binary treatment, the stabilized weight for patient $i$ is:
14. Line 178
    - Before: With a binary treatment, stabilizing multiplies every weight within an arm by the same constant. The weighted risk in each arm, a weighted regression on treatment alone, and that regression's robust standard errors therefore come out the same either way. Stabilizing helps when the weighted model does not give each treatment level its own parameter, as in a dose-response model for a continuous treatment.
    - After: With a binary treatment, stabilizing multiplies every weight within a treatment group by the same constant. Stabilizing therefore changes neither the weighted risk in each treatment group, nor a weighted regression on treatment alone, nor that regression's robust standard errors. Stabilizing helps when you fit a weighted model that does not give each treatment level its own parameter, such as a dose-response model for a continuous treatment.
15. Line 182
    - Before: - When fitting a **marginal structural model (MSM)** [@robins2000msm; @petersen2007msm] (a model for the mean potential outcome under each treatment level, fit as a weighted regression) that also includes baseline covariates, the numerator of the stabilized weight can be the probability of treatment given those covariates, not only the marginal treatment probability. Any covariate in the numerator must also be in the model.
    - After: - A **marginal structural model (MSM)** [@robins2000msm; @petersen2007msm] is a model for the mean potential outcome under each treatment level, fit as a weighted regression. When the MSM also includes baseline covariates, the numerator of the stabilized weight can be the probability of treatment given those covariates, not only the marginal treatment probability. The MSM must include every covariate that the numerator conditions on.
16. Line 183
    - Before: - When the **Hajek estimator** (ratio of weighted sums) is used, stabilization leaves the point estimate **unchanged**: multiplying every weight by the constant marginal treatment probability cancels exactly in the self-normalizing ratio. Stabilization still matters when fitting marginal structural models that do not give each treatment level its own parameter.
    - After: - When the **Hajek estimator** (ratio of weighted sums) is used, stabilization leaves the point estimate **unchanged**: the marginal treatment probability multiplies every weight in a treatment group, so it appears in both the numerator and the denominator of that group's ratio and cancels exactly.
17. Line 240
    - Before: A large gap between the two is a signal to check the propensity model and the weights, not to split the difference.
    - After: A large gap between the two is a signal to check the propensity score model and the weights, not to split the difference.
18. Line 250
    - Before: A **nonparametric bootstrap** resamples the data with replacement, re-estimates the propensity score and the weighted ATE on each bootstrap sample, and takes the 2.5th and 97.5th percentiles as the 95% CI.
    - After: A **nonparametric bootstrap** resamples the data with replacement, re-estimates the propensity score and the weighted ATE on each bootstrap sample, and takes the 2.5th and 97.5th percentiles of the bootstrap estimates as the 95% CI.
19. Line 250
    - Before: They are also faster than the bootstrap, which is simple but computationally intensive, so they are the usual choice. The weighted regression in the next section shows that option for a log odds ratio. It gives no standard error for the risk difference above, so use the bootstrap for that.
    - After: They are also faster than the bootstrap, which is computationally intensive, so they are the usual choice. The next section fits that weighted regression. Its robust standard error applies to a log odds ratio, so for the risk difference above, use the bootstrap.
20. Line 270
    - Before: The coefficient of `ever_haart` (on the log odds scale) estimates a marginal log-odds ratio in the pseudo-population. Note that this is on the odds ratio scale, not the risk difference scale.
    - After: The coefficient of `ever_haart` estimates a marginal log odds ratio in the pseudo-population, not a risk difference.
21. Line 295
    - Before: G-computation depends on correctly specifying the outcome model $E[Y \mid A, W]$, and IPTW depends on correctly specifying the treatment model $P(A \mid W)$.
    - After: G-computation depends on correctly specifying the outcome model $E[Y \mid A, W]$, and IPTW depends on correctly specifying the treatment model $P(A \mid W)$, which is the propensity score model.
22. Line 304
    - Before: For example, if elderly patients with prior cardiovascular disease are almost never prescribed the newer drug, you will see a gap in the treated distribution at high-risk covariate values. If the treated and untreated distributions do not overlap, the ATE may not be identifiable in that region.
    - After: For example, if elderly patients with prior cardiovascular disease are almost never prescribed a newer drug, you will see a gap in the treated distribution at the low propensity scores where those patients sit. Where the treated and untreated distributions do not overlap, the ATE may not be identifiable.
23. Line 304
    - Before: Another is to report the average treatment effect on the treated (ATT), which fits when the gap is in the treated distribution, as in this example. The ATT needs only that treated patients could have gone untreated.
    - After: Another is to report the average treatment effect on the treated (ATT), which needs only that treated patients could have gone untreated and so fits the drug example above, where the gap is in the treated distribution.
24. Line 327
    - Before: Deviations suggest a misspecified propensity model or a near-violation of positivity.
    - After: Deviations suggest a misspecified propensity score model or a near-violation of positivity.
25. Line 337
    - Before: You can truncate weights at a chosen percentile, for example the 1st and 99th percentiles, which replaces every weight beyond that point with the value at it.
    - After: You can truncate weights at chosen percentiles, for example the 1st and 99th, so that every weight below the lower percentile or above the upper one is replaced with the weight at that percentile.
26. Line 358
    - Before: The distance from the untruncated estimate above shows how much the capped weights were adding.
    - After: Comparing this estimate with the untruncated estimate above shows how far the patients with truncated weights had moved the untruncated estimate.
27. Line 363
    - Before: Capping extreme weights amounts to saying: "I am willing to accept a small amount of bias in exchange for a much more stable estimate."
    - After: (deleted)
28. Line 367
    - Before: - **Without truncation**: consistent under correct propensity model specification, positivity, and regularity conditions, but finite-sample variance may be large enough to render confidence intervals uninformatively wide
    - After: - **Without truncation**: the estimator is consistent if the propensity score model is correctly specified, positivity holds, and regularity conditions are met, but in a finite sample its variance may be large enough that the confidence interval is too wide to be informative
29. Line 387
    - Before: The warnings about extreme weights are easier to trust as numbers. The simulation below asks what poor overlap costs when the propensity score is correct. It holds the true effect fixed and changes only how strongly treatment depends on the covariate, then compares the IPTW estimate, the largest weight, and a bootstrap standard error. The true risk difference is known by construction, so we can see how far each estimate strays.
    - After: The simulation below shows what poor overlap does to an IPTW estimate when the propensity score is correct. It holds the true risk difference fixed, at a value known by construction, and changes only how strongly treatment depends on the covariate. It then compares the IPTW estimate with that value, along with the largest weight and a bootstrap standard error, in a scenario with good overlap and one with a near-violation of positivity.
30. Line 423
    - Before: Bias is a separate failure. Poor overlap can cause some bias in finite samples [@petersen2012positivity], but the bias shown next comes from the propensity model. If the propensity score is misspecified badly enough to ignore the confounder, weighting cannot remove confounding it never modeled, and the estimate collapses back toward the crude, confounded answer.
    - After: Poor overlap can cause some bias in finite samples [@petersen2012positivity], but the bias shown next has a different source, the propensity score model. If the propensity score model is misspecified badly enough to ignore the confounder, the weights carry no information about that confounder, and the weighted estimate returns toward the crude, confounded estimate.
31. Line 426
    - Before: ps_wrong <- rep(mean(A_B), n)             # a propensity model that ignores W entirely
    - After: ps_wrong <- rep(mean(A_B), n)             # a propensity score model that ignores W entirely
32. Line 432
    - Before: A misspecified propensity model is an estimation problem, addressed by a more flexible model such as Super Learner (@sec-superlearner) [@vanderLaan2007superlearner].
    - After: A misspecified propensity score model is an estimation problem, addressed by a more flexible model such as Super Learner (@sec-superlearner) [@vanderLaan2007superlearner].
33. Line 441
    - Before: - IPTW reweights observational data to mimic a randomized trial using propensity scores.
    - After: - IPTW uses propensity scores to reweight observational data so that the pseudo-population mimics a randomized trial.
34. Line 454
    - Before: If the propensity score model is misspecified, the weights will not correctly balance confounders across treatment groups, and the pseudo-population will still be confounded.
    - After: If the treatment model (the propensity score model) is misspecified, the weights will not correctly balance confounders across treatment groups, and the pseudo-population will still be confounded.
35. Line 461
    - Before: Near-violations of positivity (propensity scores close to 0 or 1) produce extreme weights, which means a few individuals can dominate the entire estimate. The ATE may then be driven by a handful of observations rather than the full sample.
    - After: Near-violations of positivity (propensity scores close to 0 or 1) produce extreme weights, so a few patients, rather than the full sample, can dominate the estimate.
36. Line 461
    - Before: If the mean of stabilized weights deviates substantially from 1, that may signal a misspecified propensity model or a positivity problem. Reporting IPTW results without overlap plots and weight summaries makes it impossible for reviewers to assess the credibility of the analysis.
    - After: If the mean of stabilized weights deviates substantially from 1, that may signal a misspecified propensity score model or a positivity problem. Reviewers cannot assess the credibility of an IPTW analysis that is reported without overlap plots and weight summaries.

## Doubly Robust Estimators and Targeted Learning (AIPW + TMLE) (`02-03-doubly-robust-tmle.qmd`)

1. Line 19
    - Before: G-computation depends on correctly modeling the *outcome*, and inverse probability of treatment weighting (IPTW) depends on correctly modeling the *treatment mechanism*. Each of those methods stakes everything on one model. AIPW and TMLE draw on both.
    - After: G-computation depends on correctly modeling the *outcome*, and inverse probability of treatment weighting (IPTW) depends on correctly modeling the *treatment mechanism*, so each method relies on a single model. AIPW and TMLE use both models.
2. Line 25
    - Before: It is unrelated to the consistency assumption of @sec-roadmap.) Because it draws on both sources of information, it gives you two chances to get the answer right, and it often does better than g-computation or IPTW used alone [@schuler2017tmle; @smith2023systematic].
    - After: It is unrelated to the consistency assumption of @sec-roadmap.) Because a doubly robust estimator uses both models, you have two chances to get the answer right, and the estimator often does better than g-computation or IPTW used alone [@schuler2017tmle; @smith2023systematic].
3. Line 31
    - Before: Each is doubly robust. Each is also semiparametrically efficient, meaning it reaches the smallest variance any estimator can achieve without assuming a parametric model.
    - After: Both estimators are doubly robust and semiparametrically efficient, meaning they reach the smallest variance any estimator can achieve without assuming a parametric model.
4. Line 35
    - Before: The two names mean the same thing. EIF is the more common one in the literature, and the code in this book uses `EIC` as the variable name.
    - After: The literature more often uses EIF, and the code in this book uses `EIC` as its variable name.
5. Line 42
    - Before: Both routes land on an estimator with the same large-sample behavior. Their structural difference, a sum versus a substitution, is what produces the practical differences we return to at the end of the chapter. TMLE estimates respect the bounds of the outcome scale (probabilities stay in $[0, 1]$, for instance), they read as means of valid counterfactual predictions, and they slot naturally into cross-validated machine learning.
    - After: The structural difference between the two, a sum versus a substitution, is what produces the practical differences we return to at the end of the chapter. TMLE estimates respect the bounds of the outcome scale (probabilities stay in $[0, 1]$, for instance), they are means of valid counterfactual predictions, and they pair naturally with cross-fitting, defined below.
6. Line 49
    - Before: Least code to write, but the correction is unbounded, so under extreme propensity scores the estimate can fall outside the parameter space.
    - After: It takes the least code, but the correction is unbounded, so under extreme propensity scores the estimate can fall outside the bounds of the outcome scale.
7. Line 53
    - Before: On large samples with good overlap the three agree. The differences surface in finite samples and under poor overlap, so TMLE is the usual default for bounded outcomes.
    - After: The three differ in finite samples and when propensity scores are extreme, which is when a one-step or estimating-equation estimate can leave the bounds of the outcome scale, so TMLE is the usual default for bounded outcomes.
8. Line 59
    - Before: Almost any estimator in this book can be rewritten, to a close approximation, as a simple average of one number per patient.
    - After: For almost any estimator in this book, the difference between the estimate and the true value can be written, to a close approximation, as a simple average of one number per patient.
9. Line 59
    - Before: (nothing; text added)
    - After: We call that number the patient's influence value.
10. Line 59
    - Before: First, the spread of those per-patient pulls is what sets the standard error: take their standard deviation and divide by the square root of the sample size.
    - After: First, the spread of the influence values is what sets the standard error: take their standard deviation and divide by the square root of the sample size.
11. Line 61
    - Before: TMLE nudges the fitted models until the pulls average to zero, which is what makes it consistent and doubly robust. The pulls it zeroes out are the *efficient* influence function specifically, so the estimator also reaches the efficiency bound when both models are consistently estimated.
    - After: TMLE updates the fitted outcome model until the patients' estimated influence values average to zero, which is what makes it consistent and doubly robust. Because those values come from the *efficient* influence function, the estimator also reaches the efficiency bound when both models are consistently estimated.
12. Line 63
    - Before: An influential patient, say a treated patient with a propensity score of only $0.03$ (treatment was very unlikely for someone with their covariates) who then died, might have an influence value of $+18$.
    - After: Now take a treated patient with a propensity score of only $0.03$ (treatment was very unlikely for someone with their covariates) who then died. This patient is influential and might have an influence value of $+18$.
13. Line 63
    - Before: The inference code later in this chapter computes these per-patient numbers.
    - After: The inference code later in this chapter computes these influence values.
14. Line 98
    - Before: The second term is an IPW-weighted residual that corrects any bias in the outcome model.
    - After: The second term is the residual $Y_i - Q(a, W_i)$, weighted by the inverse probability of the treatment received, and it corrects any bias in the outcome model.
15. Line 98
    - Before: If $Q$ is wrong but $g$ is correct, the IPW correction fixes the bias, so we recover IPTW-style behavior.
    - After: If $Q$ is wrong but $g$ is correct, the weighted residual fixes the bias, so the estimator behaves like IPTW.
16. Line 104
    - Before: We use the same point-treatment highly active antiretroviral therapy (HAART) cohort from @sec-gcomputation and @sec-iptw so that all three estimators (g-computation, IPTW, AIPW/TMLE) can be compared on identical data.
    - After: We use the highly active antiretroviral therapy (HAART) cohort from @sec-gcomputation and @sec-iptw, again treating HAART as one binary treatment and not as a treatment that changes over time, so that we can compare g-computation, IPTW, AIPW, and TMLE on identical data.
17. Line 120
    - Before: Both estimators need the same two nuisance fits, so we estimate them once here and reuse them throughout the chapter.
    - After: AIPW and TMLE need the same two nuisance fits, so we estimate them once here and reuse them throughout the chapter, which makes the later comparison a comparison of estimators and not of nuisance fits.
18. Line 120
    - Before: Fitting them before either estimator is built is what makes the later comparison a comparison of estimators rather than of nuisance fits.
    - After: (deleted)
19. Line 154
    - Before: Each AIPW component starts with the outcome-model prediction and adds a weighted residual correction.
    - After: Each arm's mean starts with the outcome-model prediction and adds a weighted residual correction.
20. Line 154
    - Before: This structure is what makes AIPW doubly robust: even if $Q$ is wrong, the IPW correction fixes the bias as long as the propensity model is correct, and if $g$ is wrong instead, the outcome model carries the estimate.
    - After: The code follows the two cases of the formula: when the outcome model is correct the residuals average to zero, and when it is wrong the weighted residual fixes the bias as long as the treatment model is correct.
21. Line 160
    - Before: TMLE solves the same EIF estimating equation as AIPW, but it gets there by **modifying $Q$** instead of tacking on an external correction. After a small targeted update guided by the propensity score (the "clever covariate"), the substitution estimator $\frac{1}{n}\sum_i [Q^*(1, W_i) - Q^*(0, W_i)]$ already solves the EIF equation by construction.
    - After: TMLE solves the same EIF estimating equation as AIPW, but it gets there by **modifying $Q$** instead of adding a separate correction. A small targeted update, guided by a function of the propensity score called the clever covariate, turns $Q$ into $Q^*$, and the substitution estimator $\frac{1}{n}\sum_i [Q^*(1, W_i) - Q^*(0, W_i)]$ then solves the EIF equation by construction.
22. Line 178
    - Before: These predictions are "initial" because they have not yet been targeted toward the causal parameter of interest.
    - After: We write the fitted model as $Q_n^0$: the subscript $n$ marks an estimate from the sample, and the superscript 0 marks the initial fit, before it has been targeted toward the causal parameter of interest.
23. Line 211
    - Before: Think of it as a nudge that pushes most where the outcome model is most vulnerable: the patients who got a treatment almost no one like them received. More precisely, the clever covariate is large when the received treatment was unlikely given the covariates, meaning a small $g(W)$ for a treated patient or a small $1 - g(W)$ for an untreated one. Those are the patients where the outcome model is most likely to be wrong, since few similar patients received the same treatment, so the update leans most on them. That is how the clever covariate directs the fluctuation to reduce bias for the specific estimand we care about, the ATE.
    - After: The clever covariate is large when the treatment a patient received was unlikely given their covariates, meaning a small $g(W)$ for a treated patient or a small $1 - g(W)$ for an untreated one. Those are the patients where the outcome model is most likely to be wrong, since few similar patients received the same treatment, and the fluctuation changes their predictions the most. By sending the largest changes to those patients, the clever covariate directs the fluctuation at bias in the ATE, the estimand we care about.
24. Line 223
    - Before: Step 4 fits the fluctuation model and updates the predictions. This is the "targeting" step, and it is where TMLE structurally parts ways with AIPW. Instead of *adding* the EIF correction to the g-computation estimate (the AIPW recipe), we use the propensity score (through the clever covariate) to *update Q* until the correction term vanishes inside the substitution estimator.
    - After: Step 4 fits the fluctuation model, which estimates how far the initial predictions must move. This is the "targeting" step, and it is where TMLE differs structurally from AIPW. AIPW *adds* the EIF correction to the g-computation estimate. We instead use the propensity score, through the clever covariate, to *update Q* until that correction averages to zero, so the substitution estimator needs nothing added.
25. Line 233
    - Before: The fluctuation step corrects this discrepancy by pulling in information from the propensity score.
    - After: The targeting step corrects that bias with information from the propensity score.
26. Line 244
    - Before: Make two copies of the data. In the first, set everyone's treatment to "treated" and predict each patient's outcome. In the second, set everyone to "control" and predict again. These are the counterfactual predictions: each patient's estimated outcome in a world where they were treated and in a world where they were not. The targeting step then nudges both, using the arm-specific clever covariates, and the TMLE estimate is the difference of the two averages.
    - After: The counterfactual predictions are the two from Step 1: each patient's predicted risk if treated and if untreated. We update both with $\hat\epsilon$ and the arm-specific clever covariates $H_1$ and $H_0$, and the TMLE estimate is the difference between the two averages.
27. Line 268
    - Before: They can be estimated with Super Learner [@vanderLaan2007superlearner], an ensemble machine learning approach covered in the next chapter that reduces sensitivity to model misspecification. Super Learner uses cross-validation to combine many candidate models into a single prediction. It is formally introduced in @sec-superlearner, and for now the `Q.SL.library` and `g.SL.library` arguments in the software example at the end of the chapter can be read as a flexible stand-in for the single logistic-regression nuisance fits.
    - After: They can be estimated with Super Learner [@vanderLaan2007superlearner], an ensemble method that uses cross-validation to combine many candidate models into a single prediction, which reduces sensitivity to model misspecification (@sec-superlearner). Until then, read the `Q.SL.library` and `g.SL.library` arguments in the software example at the end of the chapter as flexible stand-ins for the two logistic regressions.
28. Line 270
    - Before: ### The targeting step in the HAART example
    - After: ### The targeting step in a simulated example
29. Line 272
    - Before: The simulation below builds a dataset where the outcome depends on $W$ through a squared term, then fits an outcome model that leaves that term out.
    - After: The simulation below does not use the HAART cohort. It builds a dataset in which the outcome depends on $W$ through a squared term, then fits an outcome model that omits that term.
30. Line 315
    - Before: "One dataset, one targeting step.
    - After: "Risk difference estimates from one simulated dataset, before and after one targeting step.
31. Line 342
    - Before: One major advantage of TMLE is that inference follows directly from the **efficient influence function**.
    - After: One major advantage of TMLE, which AIPW shares, is that inference follows directly from the **efficient influence function**.
32. Line 351
    - Before: D_i = \frac{A_i}{g(W_i)}\big(Y_i - Q_1^*(W_i)\big) - \frac{1-A_i}{1-g(W_i)}\big(Y_i - Q_0^*(W_i)\big) + Q_1^*(W_i) - Q_0^*(W_i) - \hat{\psi}
    - After: D_i = \frac{A_i}{g(W_i)}\big(Y_i - Q^*(1, W_i)\big) - \frac{1-A_i}{1-g(W_i)}\big(Y_i - Q^*(0, W_i)\big) + Q^*(1, W_i) - Q^*(0, W_i) - \hat{\psi}
33. Line 363
    - Before: The classic `tmle` package [@gruber2012tmlepackage] uses cross-validated initial outcome predictions by default (`cvQinit = TRUE`) but does not cross-fit the propensity score, and it remains valid when the Super Learner library is not too aggressive, that is, when its learners meet the condition above.
    - After: The classic `tmle` package [@gruber2012tmlepackage] uses cross-validated initial outcome predictions by default (`cvQinit = TRUE`) but does not cross-fit the propensity score. The package's EIF-based inference remains valid when the Super Learner library is not too aggressive, that is, when the learners in that library meet the condition above.
34. Line 395
    - Before: (nothing; text added)
    - After: 1. Select the targeted Q prediction and clever covariate at each observation's *observed* treatment value; needed to form the IPW-weighted residual term that corrects for outcome model error / 2. The EIF has two parts: (a) $H(A,W)(Y - Q^*)$; an IPW-weighted residual that corrects any outcome model bias, and (b) $(Q^*(1,W) - Q^*(0,W) - \hat\psi)$; the centered substitution component. When the fluctuation step correctly solved the EIF equation, the sample mean of the EIF is exactly zero. / 3. When both nuisance models are consistent, the EIF variance divided by $n$ gives the semiparametric efficient variance; this is valid even when machine learning is used for nuisance models (with appropriate cross-fitting)
35. Line 412
    - Before: 1. Select the targeted Q prediction and clever covariate at each observation's *observed* treatment value; needed to form the IPW-weighted residual term that corrects for outcome model error / 2. The EIF has two parts: (a) $H(A,W)(Y - Q^*)$; an IPW-weighted residual that corrects any outcome model bias, and (b) $(Q_1^* - Q_0^* - \hat\psi)$; the centered substitution component. When the fluctuation step correctly solved the EIF equation, the sample mean of the EIF is exactly zero. / 3. When both nuisance models are consistent, the EIF variance divided by $n$ gives the semiparametric efficient variance; this is valid even when machine learning is used for nuisance models (with appropriate cross-fitting)
    - After: (deleted)
36. Line 413
    - Before: The EIF-based standard error is the other main output of TMLE. @fig-tmle-eic plots each patient's EIF contribution, and the standard error is the spread of that histogram divided by $\sqrt{n}$, with the tails doing most of the work. Because the fluctuation step solves the EIF estimating equation, the resulting confidence interval achieves approximately correct coverage under the conditions in the box above, even when machine learning is used for the nuisance models (provided cross-fitting or another sample-splitting technique is employed).
    - After: Alongside the point estimate, TMLE returns an EIF-based standard error. @fig-tmle-eic plots each patient's influence value $D_i$. The standard error is the standard deviation of those values divided by $\sqrt{n}$, and the values in the tails account for most of it. Because the fluctuation step solves the EIF estimating equation, the interval built from this standard error achieves approximately correct coverage under the conditions in the box above, even when machine learning estimates the nuisance models (provided you use cross-fitting or another sample-splitting technique).
37. Line 426
    - Before: - **Semiparametric efficiency.** Both achieve the semiparametric efficiency bound when both nuisances converge fast enough (typically rates faster than $n^{-1/4}$ each, so the product of their errors shrinks faster than $n^{-1/2}$).
    - After: - **Semiparametric efficiency.** The two estimators achieve the semiparametric efficiency bound when the estimates of both nuisance functions converge fast enough (typically rates faster than $n^{-1/4}$ each, so the product of their errors shrinks faster than $n^{-1/2}$).
38. Line 446
    - Before: TMLE absorbs the same correction *into* $Q$ on the logit scale, so the substitution estimator is always a mean of valid probabilities. This is a structural guarantee, not a finite-sample lucky break.
    - After: TMLE absorbs the same correction *into* $Q$ on the logit scale, so the substitution estimator is a mean of valid probabilities in every sample, by construction.
39. Line 448
    - Before: Two treated patients had a propensity score of only $0.02$ (they looked very unlikely to be treated) and did have the outcome, so their inverse-probability weights are enormous.
    - After: Two treated patients had a propensity score of only $0.02$ (they looked very unlikely to be treated), so their inverse-probability weights are enormous, and both had the outcome.
40. Line 469
    - Before: - **Do you need to stratify or post-process the estimate?** If yes (e.g., subgroup risk differences, transformations to relative scales), prefer TMLE, whose substitution form lets you re-aggregate $Q^*$ directly.
    - After: - **Do you need to stratify or post-process the estimate?** If yes (e.g., subgroup risk differences, transformations to relative scales), prefer TMLE. Each new parameter needs its own targeting step, and each result is again a mean of valid counterfactual predictions.
41. Line 476
    - Before: Because both estimators target the same EIF on the same data with the same nuisance fits, their point estimates and standard errors should be very close.
    - After: Both estimators solve the same EIF estimating equation, here on the same data and with the same nuisance fits, so their point estimates and standard errors should agree to within roughly the third decimal.
42. Line 502
    - Before: The two estimates and their standard errors should agree to within roughly the third decimal. They are not identical because AIPW uses the initial $Q$ inside the substitution component while TMLE uses the targeted $Q^*$, and the fluctuation step nudges $Q^*$ away from $Q$ by an amount governed by $\hat\epsilon$.
    - After: The estimates are not identical because AIPW computes its plug-in term and its residuals from the initial $Q$ while TMLE computes both from the targeted $Q^*$, and the fluctuation step moves $Q^*$ away from $Q$ by an amount governed by $\hat\epsilon$.
43. Line 502
    - Before: When some propensity scores are extreme, $\hat\epsilon$ can grow and the two estimators diverge.
    - After: When some propensity scores are extreme, $\hat\epsilon$ can grow and the two estimates diverge.
44. Line 508
    - Before: The question a methods reader asks is whether the estimator is unbiased across repeated samples, and whether its 95% interval actually contains the truth 95% of the time. The simulation below answers both for the four estimators in this chapter, on the same data-generating process as above: the outcome model is wrong, the treatment model is right.
    - After: To judge an estimator, you need to know whether it is unbiased across repeated samples and whether its 95% interval actually contains the truth 95% of the time. The simulation below draws repeated samples from the data-generating process of the targeting-step simulation (@fig-targeting-step) and estimates bias and 95% interval coverage for g-computation, IPTW, AIPW, and TMLE. As in that simulation, the fitted outcome model omits the squared term and the treatment model is correctly specified.
45. Line 586
    - Before: G-computation's interval contains the truth in none of the 500 replications: the point estimate is wrong and the plug-in standard error has no way to know it. IPTW over-covers, because the Horvitz-Thompson influence function ignores that the propensity score was estimated, which makes the interval conservative. TMLE covers at close to the nominal rate. Double robustness is what protected the point estimate. The efficient influence function is what made the interval valid.
    - After: G-computation's interval contains the truth in `r round(100 * performance$Coverage[1])`% of the 500 replications: the point estimate is wrong and the plug-in standard error has no way to know it. IPTW over-covers because its standard error treats the estimated propensity score as known, which makes the interval too wide. AIPW and TMLE cover in `r round(100 * performance$Coverage[3])`% and `r round(100 * performance$Coverage[4])`% of replications. Both point estimates are doubly robust, so neither interval is centered on a biased estimate. With the outcome model wrong, theory does not guarantee the width of an EIF-based interval (see the box on EIF-based inference above), so read these two coverage rates as results for this simulation only.
46. Line 628
    - Before: Yes, and this is the *structural* reason TMLE is usually preferred for bounded outcomes.
    - After: Yes.
47. Line 628
    - Before: Both estimators target the same EIF. They differ in *how* they keep the result inside the parameter space.
    - After: Both estimators solve the same EIF estimating equation, and this difference in how they solve it is the structural reason TMLE is usually preferred for bounded outcomes.
48. Line 638
    - Before: One nuisance function is much more wrong than the other, so the boundedness behavior matters.
    - After: The initial outcome model is badly wrong, so the residuals are large, the fluctuation parameter $\hat\epsilon$ is large, and $Q^*$ moves far from $Q$.
49. Line 691
    - Before: The first two runs each get exactly one nuisance model right, and both recover an estimate near the true 0.5. That is double robustness doing its work: one correct model was enough each time. The third run, with both models reasonably specified, adds the confidence interval, which should contain 0.5. Consistency needed only one model to be right. Efficiency needs both.
    - After: The first two scenarios each get exactly one nuisance model right, and both recover an estimate near the true 0.5, so one correct model was enough for consistency. The third scenario, the only one with both models reasonably specified, is also the only one in which TMLE can be efficient, and its confidence interval should contain 0.5.
50. Line 698
    - Before: Both estimators lean on an outcome model and a propensity model, and the quality of those fits feeds straight through to the estimate. @sec-superlearner replaces the single logistic regression used here with an ensemble that chooses among many candidate models by cross-validation, which is what makes nuisance estimation flexible without committing to one parametric form.
    - After: Both estimators take a fitted outcome model and a fitted propensity score model as inputs, and the estimate depends on how well each is fit. @sec-superlearner replaces the two logistic regressions used here with Super Learner, an ensemble that combines many candidate models by cross-validation, so the nuisance estimates do not depend on one parametric form.

## Super Learner: Ensemble Machine Learning (`02-04-superlearner.qmd`)

1. Line 13
    - Before: - State the oracle property in plain language, including what it does not promise
    - After: - State the oracle inequality in plain language, including what it does not promise
2. Line 26
    - Before: Poorly estimated nuisance functions damage a causal estimate in specific ways. A poorly estimated propensity score produces unstable IPTW weights. A misspecified outcome regression biases g-computation.
    - After: A poorly estimated propensity score produces unstable IPTW weights, and a misspecified outcome regression biases g-computation.
3. Line 32
    - Before: - the intuition for ensembling (*Why not just pick the best single model?*)
    - After: - the intuition for ensembling (*Ensembles and single selected models*)
4. Line 45
    - Before: Fitting a model on one part of the data and using it on another returns later for a different purpose.
    - After: The same idea, fitting a model on one part of the data and using it on another, returns in @sec-advanced-tmle as cross-fitting, where it serves a different purpose.
5. Line 45
    - Before: Cross-fitting, in @sec-advanced-tmle, gives the causal estimator nuisance predictions from fits that did not see those observations, which keeps TMLE's confidence intervals valid when the nuisance fits are very flexible.
    - After: Cross-fitting gives the causal estimator, for each observation, nuisance predictions from a fit that did not see that observation, which keeps TMLE's confidence intervals valid when the nuisance fits are very flexible.
6. Line 68
    - Before: In practice, **no single algorithm dominates across all datasets**. The best algorithm depends on the true data-generating process, which is unknown.
    - After: In practice, **no single learner dominates across all datasets**. The best learner depends on the true data-generating process, which is unknown.
7. Line 73
    - Before: Imagine an oracle who knows the true data-generating process and can tell you which algorithm will perform best.
    - After: Imagine an oracle who knows the true data-generating process and can tell you which learner will perform best.
8. Line 73
    - Before: The **discrete Super Learner** mimics this: it selects whichever candidate algorithm has the lowest cross-validated risk.
    - After: The **discrete Super Learner** mimics this: it selects whichever candidate learner has the lowest cross-validated risk.
9. Line 76
    - Before: The oracle inequality says, in plain terms, that you do not have to guess which candidate is best. As the sample grows, the Super Learner performs about as well as it would have if an oracle had told you in advance which weighted combination of your candidates was best. You never have to commit to one model and hope it is right.
    - After: The guarantee behind Super Learner is called the oracle inequality, and in plain terms it says that you do not have to guess which candidate is best. As the sample grows, the Super Learner performs about as well as the best weighted combination of your candidates, which is the combination an oracle would have named in advance if it could mix candidates instead of picking one.
10. Line 89
    - Before: The algorithm takes four inputs: the data $(Y_i, X_i)$ for $i = 1, \ldots, n$, where $X$ stands for the predictors ($W$ when fitting the propensity score, $(A, W)$ when fitting the outcome regression), a library of $K$ candidate learners, a loss function $L$, and a number of folds $V$.
    - After: The algorithm takes four inputs: the data $(Y_i, X_i)$ for $i = 1, \ldots, n$, a library of $K$ candidate learners, a loss function $L$, and a number of folds $V$. Here $Y$ is the variable being predicted and $X$ the predictors: $A$ and $W$ for the propensity score, and the outcome and $(A, W)$ for the outcome regression.
11. Line 102
    - Before: Step 3 is what makes the comparison fair, because the predictions it stacks are all out of fold. No learner can get credit for overfitting: one that memorizes the training data will make poor validation predictions and receive low weight in Step 4.
    - After: Step 3 is what makes the comparison among learners fair, because each prediction it stacks came from a fit that had not seen the observation being predicted. No learner can get credit for overfitting: one that memorizes its training set will predict the validation set poorly and receive low weight in Step 4.
12. Line 174
    - Before: Each learner is a function that takes training data and returns a fitted model, plus a predict method. We wrap four algorithms in a consistent interface.
    - After: Each learner is a pair of functions: one takes training data and returns a fitted model, and the other takes that model and new data and returns predicted probabilities. We wrap four learners in a consistent interface.
13. Line 283
    - Before: Its cross-validated risk is the average loss of its out-of-fold predictions, the standard criterion for comparing candidates [@dudoit2005asymptotics; @zheng2010cvtmle].
    - After: We compare candidates by the standard criterion, cross-validated risk [@dudoit2005asymptotics; @zheng2010cvtmle], which for each learner is the average loss of its out-of-fold predictions.
14. Line 307
    - Before: Lower risk means better predictions, under either loss.
    - After: Under either loss, lower risk means better predictions.
15. Line 307
    - Before: Log-loss (the average negative log-likelihood) penalizes confident wrong predictions more heavily, which makes it the preferred metric when well-calibrated probabilities (predicted probabilities that match the observed event rates) matter.
    - After: Log-loss (the average negative log-likelihood) penalizes confident wrong predictions more heavily, which makes it the preferred loss when the predicted probabilities need to be well calibrated, meaning that they match the observed event rates.
16. Line 311
    - Before: In plain terms, this finds the combination of learners that best predicts the outcome, with the constraint that no learner can receive a negative weight. The constraint is there for stability. Without it, candidates whose predictions are highly correlated with each other can receive large positive and negative weights that cancel out, which makes the ensemble unstable.
    - After: In plain terms, this finds the combination of candidates that best predicts the outcome while allowing no candidate a negative weight. Without the constraint, candidates whose predictions are highly correlated with each other can receive large positive and negative weights that cancel out, which makes the ensemble unstable.
17. Line 331
    - Before: The ensemble we apply to new observations combines the weights with each candidate refit on all of the data.
    - After: To predict for new observations, we refit each candidate on all of the data and combine the refit candidates' predictions using the weights we just estimated.
18. Line 373
    - Before: The combination can draw on each algorithm where that algorithm predicts well, and poorly performing learners receive near-zero weight.
    - After: The combination can draw on each learner where that learner predicts well, and poorly performing learners receive near-zero weight.
19. Line 408
    - Before: Named character vector of candidate learner wrappers; learners listed here are all fit in each cross-validation fold
    - After: Character vector of candidate learner wrapper names; learners listed here are all fit in each cross-validation fold
20. Line 441
    - Before: The metalearner combines the candidates, and the loss function it minimizes is what defines "best prediction." The two are really one choice: picking a loss function tells the metalearner how to weight the candidates. Different problems call for different losses.
    - After: The metalearner combines the candidates, and the loss function it minimizes defines what counts as the best prediction, so choosing a loss function is also choosing how the metalearner weights the candidates.
21. Line 455
    - Before: This criterion rewards calibration, and calibration is what we want when the predictions feed into propensity scores or outcome regressions for causal inference.
    - After: The log-likelihood loss rewards calibration, and calibration is what we want when a causal estimator uses the predictions as its propensity scores or its predicted outcome probabilities.
22. Line 516
    - Before: ## Which loss function for which nuisance model?
    - After: ## Which metalearner for which nuisance function?
23. Line 518
    - Before: | Nuisance function | Outcome type | Recommended method |
    - After: For binary nuisance functions the log-likelihood metalearner is almost always the right choice. / | Nuisance function | Outcome type | Recommended metalearner (`method`) |
24. Line 527
    - Before: The log-likelihood metalearner is almost always the right choice for binary nuisance functions in causal inference, because well-calibrated probabilities are essential for valid IPTW weights and TMLE fluctuation steps.
    - After: (deleted)
25. Line 536
    - Before: `listWrappers()` prints them, and any name beginning with `SL.` can go into a library.
    - After: To see the learners that ship with the package, call `listWrappers("SL")`. Any name it prints can go into a library.
26. Line 546
    - Before: A useful feature of Super Learner is that one algorithm can enter the library several times, as **multiple candidate learners differing only in their tuning parameters**.
    - After: One algorithm can enter the library several times, as **candidate learners that differ only in their tuning parameters**.
27. Line 582
    - Before: Wrapper pattern: create named functions that call the base wrapper with a fixed hyperparameter; including multiple versions in the library lets the metalearner select the best `mtry` (the number of randomly chosen covariates each split may use) without manual tuning. An infinite cross-validated risk for one of the `ranger` variants is expected here: with the log-likelihood loss, a learner that predicts exactly 0 or 1 for an observation with the opposite outcome scores an infinite loss. That infinity shows up only in the reported risk: the metalearner fits its weights on predictions trimmed slightly away from 0 and 1, and here it gave this variant zero weight
    - After: Each wrapper is a named function that calls the base wrapper with one tuning parameter fixed. With several versions in the library, you do not tune `mtry` (the number of randomly chosen covariates each split may use) by hand, because the metalearner weights the versions. In the printed output, look for an infinite cross-validated risk (`Inf`) on a `ranger` version. Under the log-likelihood loss, a learner that predicts exactly 0 or 1 for an observation with the opposite outcome scores an infinite loss. That infinity shows up only in the reported risk: the metalearner fits its weights on predictions trimmed slightly away from 0 and 1, so read that version's weight in the `Coef` column
28. Line 583
    - Before: This `alpha` is the `glmnet` mixing parameter, not the Super Learner weights $\alpha_k$; `alpha = 0` gives ridge regression (all variables kept, coefficients shrunk); `alpha = 0.5` gives elastic net (compromise between LASSO sparsity and ridge stability); including both lets the metalearner decide the right regularization type for this dataset
    - After: This `alpha` is the `glmnet` mixing parameter, not the Super Learner weights $\alpha_k$; `alpha = 0` gives ridge regression (all variables kept, coefficients shrunk); `alpha = 0.5` gives elastic net (compromise between LASSO sparsity and ridge stability); including both lets the metalearner weight the two regularization types for this dataset
29. Line 590
    - Before: **Vary tuning parameters.** Include 2 to 3 versions of flexible learners with different hyperparameters. This is computationally cheaper than a formal grid search and lets the metalearner handle selection.
    - After: **Vary tuning parameters.** For each flexible learner, include 2 to 3 versions that differ in their tuning-parameter values. This is computationally cheaper than a formal grid search and lets the metalearner weight the versions.
30. Line 596
    - Before: A screener is paired with its learner inside the library, so one algorithm can enter twice, with and without screening.
    - After: A screener is paired with its learner inside the library, so one algorithm can enter twice, once with screening and once without.
31. Line 637
    - Before: The summary prints an outer-fold risk estimate for each candidate, for the discrete Super Learner, and for the ensemble.
    - After: The summary prints an outer-fold risk estimate for each candidate, for the discrete Super Learner (which selects the single best candidate), and for the ensemble (the optimal weighted combination).
32. Line 652
    - Before: @fig-cvsl shows cross-validated risk estimates with 95% confidence intervals for each individual candidate learner, the **discrete Super Learner** (which selects the single best learner), and the **Super Learner** (the optimal weighted combination). Read it by comparing intervals. If the Super Learner's interval overlaps substantially with the best individual learner's, these data do not separate the two. If it sits clearly lower, the combination is predicting better here than any single candidate. Either way, Super Learner is a safe default: asymptotically, and often in practice, it performs at least as well as the best candidate.
    - After: Read @fig-cvsl by comparing intervals. If the ensemble's interval overlaps substantially with the best candidate's, these data do not separate the two, and the ensemble is still a safe default because asymptotically, and often in practice, it performs at least as well as the best candidate. If the ensemble's interval sits clearly lower, the ensemble is predicting better here than any single candidate.
33. Line 743
    - Before: The targeting step needs each patient's propensity score and the outcome regression at the observed treatment and at treatment set to 1 and to 0. We bound both away from 0 and 1, so the logit transform and the clever covariate stay finite.
    - After: The targeting step needs each patient's propensity score and three outcome predictions for each patient: at the observed treatment, at treatment set to 1, and at treatment set to 0. We bound the propensity scores and the outcome predictions away from 0 and 1, so that the clever covariate and the logit transform stay finite.
34. Line 775
    - Before: Truncate propensity scores to $[0.01, 0.99]$ before using them in TMLE or IPTW: scores near 0 or 1 blow up the clever covariate $H = A/g(W) - (1-A)/(1-g(W))$, destabilizing the fluctuation step. The threshold 0.01 is a common default; tighter bounds (e.g., 0.05) reduce variance at the cost of introducing truncation bias; vary this in a sensitivity analysis.
    - After: Bound the propensity scores to $[0.01, 0.99]$ before using them in TMLE or IPTW, because scores near 0 or 1 make the clever covariate $H = A/g(W) - (1-A)/(1-g(W))$ very large and the targeting step unstable. A bound of 0.01 is a common default. A bound further from 0 and 1 (for example, 0.05) reduces variance and introduces truncation bias, so vary the bound in a sensitivity analysis.
35. Line 777
    - Before: Averaging the difference between the two counterfactual predictions gives a g-computation estimate of the ATE, the starting point for targeting rather than the answer, because nothing in fitting $Q$ was aimed at this parameter.
    - After: Averaging the difference between the two counterfactual predictions gives a g-computation estimate of the ATE. We use it as the starting point for targeting and not as the final estimate, because we fit $Q$ with Super Learner to predict the outcome, not to estimate the ATE.
36. Line 781
    - Before: This is the same fluctuation step from @sec-doubly-robust-tmle, now using Super Learner for the initial estimates.
    - After: This is the same targeting step as in @sec-doubly-robust-tmle, and Super Learner supplies the initial estimates.
37. Line 810
    - Before: The targeted estimate prints next to the true value, which checks the pipeline end to end. One dataset cannot show which estimator is less biased.
    - After: Printing the targeted estimate next to the true value checks the whole pipeline, although from one dataset we cannot tell whether the targeted estimate or the g-computation estimate above is less biased.
38. Line 812
    - Before: ### Inference via the efficient influence curve
    - After: ### Inference from the efficient influence function
39. Line 814
    - Before: The efficient influence curve (EIC) is the same object as the efficient influence function (EIF) of @sec-doubly-robust-tmle. The two names are interchangeable; EIF is the more common one in the literature, and `EIC` stays the variable name in code.
    - After: The standard error comes from the efficient influence function (EIF) of @sec-doubly-robust-tmle, which the code stores as `EIC` (efficient influence curve, a less common name for the same object).
40. Line 835
    - Before: The table collects both point estimates, the influence-curve standard error and interval for TMLE, and the true value. No standard error is shown for g-computation, because we derived none here.
    - After: The table shows a standard error and interval for TMLE only, because we derived no standard error for g-computation here.
41. Line 915
    - Before: If the mean-only model gets substantial weight, the signal may be weak.
    - After: If the intercept-only learner gets substantial weight, work through the possible causes in tip 1.
42. Line 928
    - Before: - **Super Learner** combines multiple algorithms using cross-validation and a metalearner to produce an ensemble with an asymptotic oracle guarantee: its excess risk relative to the best combination of the learners in its own library converges to zero as $n$ grows
    - After: - **Super Learner** combines multiple learners using cross-validation and a metalearner to produce an ensemble that satisfies an oracle inequality: asymptotically, its excess risk relative to the best combination of the learners in its own library converges to zero as $n$ grows
43. Line 929
    - Before: - The mechanism that makes it work is **out-of-fold cross-validated predictions**: each learner's quality is assessed on held-out data, preventing overfitting from inflating any learner's contribution
    - After: - Super Learner scores each learner on **out-of-fold predictions**, so overfitting the training data earns a learner no extra weight
44. Line 952
    - Before: Important confounders are missing from your model, which is dangerous because you may have unmeasured confounding.
    - After: Your covariates omit important confounders, and the effect estimate may then be confounded.
45. Line 963
    - Before: xgboost is a powerful algorithm, but no single learner dominates in all settings. "Winning Kaggle" means reaching the best prediction accuracy for a specific dataset with specific tuning, which is what Super Learner automates. If xgboost really is the best algorithm for your data, Super Learner tends to discover that and give it the largest weight.
    - After: xgboost is a powerful learner, but no single learner dominates in all settings. "Winning Kaggle" means that one tuned model predicted best on one dataset, and finding which learner predicts best on your dataset is the step Super Learner automates. If xgboost really is the best learner for your data, Super Learner tends to discover that and give it the largest weight.
46. Line 963
    - Before: And for causal inference we care about *calibrated probabilities*, not just ranking accuracy. An out-of-the-box xgboost model tuned for classification accuracy may produce poorly calibrated propensity scores that create extreme IPTW weights.
    - After: And for causal inference we care about *calibrated probabilities*, not only about ranking patients correctly. An xgboost model tuned to rank patients well may produce poorly calibrated propensity scores that create extreme IPTW weights.
47. Line 985
    - Before: @sec-advanced-tmle adds three variants of TMLE to the pipeline built here: cross-validated TMLE for inference when the nuisance fits are flexible enough to break the standard regularity conditions, collaborative TMLE for when fitting the propensity score too closely inflates the variance, and adaptive TMLE for borrowing from external data. @sec-positivity-overlap then returns to positivity, the one assumption that flexible modeling cannot rescue.
    - After: @sec-advanced-tmle adds three variants of TMLE to the pipeline built here: cross-validated TMLE, the cross-fitted version, for inference when the nuisance fits are too flexible for the standard errors used here, collaborative TMLE for when fitting the propensity score too closely inflates the variance, and adaptive TMLE for borrowing from external data. @sec-positivity-overlap then returns to positivity, an assumption that fitting the nuisance functions more flexibly cannot repair.

## Advanced TMLE: Cross-Validated, Collaborative, and Adaptive (`02-05-advanced-tmle.qmd`)

1. Line 54
    - Before: Standard TMLE's theoretical guarantees assume the nuisance estimators fall in a **Donsker class**, a set of functions with controlled complexity. This is satisfied by parametric models and many regularized estimators, but can be violated by:
    - After: Parametric models and many regularized estimators satisfy the Donsker condition. The following can violate it:
2. Line 56
    - Before: - Highly adaptive machine learning (deep ensembles, unregularized random forests, neural networks)
    - After: - Flexible machine learning with little regularization (deep ensembles, unregularized random forests, neural networks)
3. Line 60
    - Before: When the Donsker condition fails, the influence-curve-based variance estimator can come out too small, so the confidence intervals are narrower than their stated 95 percent and cover the truth less often than they claim. The estimator may also fail to be asymptotically linear, which means it has no influence-curve representation for a standard error to be built on.
    - After: When the Donsker condition fails, the influence-curve-based variance estimator can come out too small, so the 95% confidence intervals are too narrow and cover the truth less than 95% of the time. TMLE itself may also fail to be asymptotically linear, which means it has no influence curve from which to build a standard error.
4. Line 63
    - Before: The three variants part company here.
    - After: (deleted)
5. Line 80
    - Before: Run the TMLE targeting step on the full (stacked) dataset using the cross-validated predictions.
    - After: Run the TMLE targeting step on the full (stacked) dataset using the cross-fitted predictions.
6. Line 83
    - Before: Because every observation's nuisance predictions come from a fit that excluded it, CV-TMLE removes the Donsker requirement entirely [@zivich2021crossfit]. You can then use much more flexible machine learning (deep Super Learners, boosted trees, neural networks) without the flexibility of the fit invalidating your inference.
    - After: Because every observation's nuisance predictions come from a fit that excluded it, you can use much more flexible machine learning (deep Super Learners, boosted trees, neural networks) without the flexibility of the fit invalidating your inference [@zivich2021crossfit].
7. Line 85
    - Before: What CV-TMLE buys is valid inference when flexible learners estimate the nuisance functions, because the confidence interval no longer needs the Donsker condition to reach its nominal coverage. It does not make a misspecified nuisance model correct, and it does not correct bias in the point estimate. Two requirements also survive cross-fitting. The nuisance estimators still have to be consistent. Their convergence rates still matter as well: the rates at which the outcome-model and treatment-model prediction errors shrink must multiply to something faster than $n^{-1/2}$, which means roughly $n^{-1/4}$ for each, so arbitrarily flexible does not mean arbitrarily slow to converge.
    - After: CV-TMLE gives valid inference when flexible learners estimate the nuisance functions, because the confidence interval no longer needs the Donsker condition to reach its nominal coverage. It does not repair a misspecified nuisance model or remove bias from the point estimate. Cross-fitting also leaves two requirements in place. The nuisance estimators still have to be consistent, and they still have to converge fast enough. The prediction errors of the outcome model and the propensity score must shrink fast enough that their product shrinks faster than $n^{-1/2}$, which means roughly $n^{-1/4}$ for each, so a flexible learner still has to converge at that rate.
8. Line 104
    - Before: What it buys is a trustworthy standard error and interval, not a smaller bias.
    - After: (deleted)
9. Line 105
    - Before: If your library includes dozens of candidates or highly adaptive algorithms (boosted trees, deep learners), CV-TMLE is the safer choice.
    - After: If your library includes dozens of candidates or very flexible learners (boosted trees, deep learners), CV-TMLE is the safer choice.
10. Line 110
    - Before: The older `tmle` package uses cross-validated initial outcome predictions by default (`cvQinit = TRUE`), but it does not cross-fit the propensity score. A full CV-TMLE therefore means cross-validating both initial fits yourself, which is what we do below.
    - After: The older `tmle` package cross-fits the initial outcome predictions by default (`cvQinit = TRUE`) but not the propensity score. Without `tmle3`, a full CV-TMLE therefore means cross-fitting both nuisance models yourself, which is what we do below.
11. Line 114
    - Before: The first fit is standard TMLE, with neither nuisance model cross-fit.
    - After: The first fit is standard TMLE, in which neither nuisance model is cross-fit.
12. Line 151
    - Before: Before changing how the nuisance models are fit, it is worth asking whether a different doubly robust estimator built from the same fits gives the same answer. TMLE and AIPW are asymptotically equivalent, so when they are built from the same nuisance models they should give nearly identical point estimates. We refit the nuisance models with the same library and compute the AIPW estimator from them by hand, so that the equivalence is visible in the code rather than taken on trust.
    - After: Before changing how the nuisance models are fit, we check whether AIPW, a different doubly robust estimator, gives the same answer as TMLE. The two are asymptotically equivalent, so with nuisance models fit from the same library they should give nearly identical point estimates. We refit the nuisance models with that library and compute the AIPW estimator from them by hand, so that the equivalence is visible in the code rather than taken on trust.
13. Line 184
    - Before: The two estimates agree to the third decimal place, as expected for two doubly robust estimators fit with the same nuisance library.
    - After: The two estimates differ by `r sprintf("%.4f", abs(ate_std - ate_aipw))` on the risk-difference scale, as expected for two doubly robust estimators fit with the same nuisance library.
14. Line 184
    - Before: The AIPW estimating-equation form carries no such guarantee and can stray out of range when the outcome is rare or weights are extreme.
    - After: AIPW adds a correction term instead, so, as with DML above, its estimate can leave that range when the outcome is rare or weights are extreme.
15. Line 264
    - Before: "Three doubly robust estimates of the average treatment effect (ATE) of ever initiating HAART, as a risk difference for death during follow-up (ever minus never initiating), in the HAART cohort, from the same data and nuisance library."
    - After: "Three doubly robust estimates of the average treatment effect (ATE) of ever initiating HAART in the HAART cohort, as a risk difference for death during follow-up (ever minus never initiating). All three use the same data and nuisance library."
16. Line 281
    - Before: "Estimates of the risk difference for death during follow-up, ever minus never initiating HAART, in the HAART cohort, from three doubly robust estimators with the same data and nuisance library.
    - After: "Estimates of the risk difference for death during follow-up, ever minus never initiating HAART, in the HAART cohort, from three doubly robust estimators. All three use the same data and nuisance library.
17. Line 294
    - Before:   labs(x = "Risk difference for death during follow-up (ever minus never initiating HAART)", y = NULL, /        title = "Three doubly robust estimators, same data") +
    - After:   labs(x = "Risk difference for death during follow-up (ever minus never initiating HAART)", y = NULL) +
18. Line 298
    - Before: The three point estimates and their intervals differ very little, and that is what the comparison establishes: on a cohort with moderate propensity scores and a small nuisance library, the choice among these three doubly robust estimators is not what determines the answer. The case for CV-TMLE is therefore not a different estimate here. It is that the interval CV-TMLE reports remains valid when the library is large and adaptive enough to put the Donsker condition in doubt.
    - After: The three point estimates lie within `r sprintf("%.4f", diff(range(c(ate_std, ate_aipw, ate_cv))))` of one another (@tbl-adv-tmle-compare), so on a cohort with moderate propensity scores and a small nuisance library, the choice among these three doubly robust estimators does not determine the answer. The case for CV-TMLE therefore does not rest on a different estimate in this cohort. It rests on the interval, which remains valid when the library is large and flexible enough to put the Donsker condition in doubt.
19. Line 311
    - Before: So the complexity of the propensity score involves a trade. A richer model can remove more confounding bias, and it can also inflate the variance of the estimate through near-zero denominators in the clever covariate. C-TMLE [@vanderlaan2010ctmle] makes that trade deliberately. Instead of fitting $g$ to predict treatment well, it builds a sequence of increasingly complex propensity score models and selects the one that produces the best *outcome model fit* for the target parameter.
    - After: A richer propensity score model can remove more confounding bias, and it can also inflate the variance of the estimate through near-zero denominators in the clever covariate. C-TMLE [@vanderlaan2010ctmle] weighs the two deliberately. Instead of fitting $g$ to predict treatment well, it builds a sequence of increasingly complex propensity score models and selects the one whose targeted outcome model has the smallest cross-validated loss.
20. Line 323
    - Before: The selected propensity score is the one that, when plugged into the targeting step, produces the best estimate of the *outcome under intervention*, and that need not be the one that predicts treatment best. Variables that improve treatment prediction but destabilize the causal estimate are excluded.
    - After: The selected propensity score need not be the one that predicts treatment best, because variables that improve treatment prediction but destabilize the causal estimate are excluded.
21. Line 332
    - Before: - **Practical positivity problems**: Even without structural violations, small samples or rare treatment patterns can cause practical instability that C-TMLE mitigates.
    - After: - **Small samples or rare treatment patterns**: Even when every patient could receive either treatment, a small sample or a rare treatment pattern can produce near-positivity violations, and C-TMLE mitigates the instability they cause.
22. Line 336
    - Before: The original greedy C-TMLE algorithm considers adding one variable at a time and runs the targeting step at each step.
    - After: The original greedy C-TMLE algorithm considers adding one covariate at a time and reruns the targeting step for each addition it considers.
23. Line 336
    - Before: Scalable C-TMLE [@ju2017scalable] fixes the order in which covariates are considered before the search begins, using one of two **pre-ordering strategies**, which brings the complexity down to $O(p)$:
    - After: Scalable C-TMLE [@ju2017scalable] brings the complexity down to $O(p)$ by setting, before the search begins, the order in which covariates will be considered. It uses one of two **pre-ordering strategies**:
24. Line 389
    - Before: cat("Compare to standard TMLE above---C-TMLE may differ when\n") / cat("it selects a simpler propensity score to stabilize estimation.\n")
    - After: (deleted)
25. Line 392
    - Before: The result also settles what C-TMLE is for. It does not give you a better model of treatment assignment. It gives you a propensity score whose complexity was chosen by weighing the confounding it adjusts for against the variance that extreme weights would add.
    - After: C-TMLE does not aim at a better model of treatment assignment, and what it gives you instead is a propensity score whose complexity was chosen by weighing the confounding it adjusts for against the variance that extreme weights would add.
26. Line 397
    - Before: CV-TMLE and C-TMLE improve the *same* single-sample analysis, giving better inference under aggressive machine learning and better behavior under near-positivity. A-TMLE answers a different *design* question: how to combine data sources. It belongs with the hybrid designs of @sec-hybrid-designs, which combine randomized controlled trials (RCTs) with real-world data, and appears here only to keep the TMLE variants together.
    - After: CV-TMLE and C-TMLE improve the *same* single-sample analysis: CV-TMLE gives better inference under aggressive machine learning, and C-TMLE gives better behavior when positivity is nearly violated. A-TMLE answers a question of design instead, which is how to combine a trial with a second data source. It belongs with hybrid designs, which combine randomized controlled trials (RCTs) with real-world data, and appears here only to keep the TMLE variants together.
27. Line 401
    - Before: Suppose you have a small randomized trial and a large observational database. Can you use the observational data to improve precision without introducing bias?
    - After: Suppose you have a small randomized trial and a large observational database, which we call the external data. Can you use the external data to improve precision without introducing bias?
28. Line 403
    - Before: The difficulty is that the observational data may differ from the trial population in unmeasured ways.
    - After: The difficulty is that patients in the external data may differ from the trial's patients in unmeasured ways.
29. Line 409
    - Before: When the external data are badly biased, the selected bias model absorbs that difference, so the external data add little to the final estimate.
    - After: When the external data are badly biased, the selected bias model absorbs the bias, so the external data add little to the final estimate.
30. Line 414
    - Before: A-TMLE's defining property is asymptotic: borrowing external data can raise precision, and in large samples it cannot lower it. The asymptotic variance of the A-TMLE estimator is at most equal to the variance of the TMLE using RCT data alone.
    - After: The asymptotic variance of the A-TMLE estimator is at most equal to the variance of the TMLE using RCT data alone, so in large samples borrowing external data can raise precision and cannot lower it.
31. Line 414
    - Before: The smaller the selected bias model, the more the estimator borrows from the external data.
    - After: The simpler the selected working model, the more the estimator borrows from the external data.
32. Line 419
    - Before: Like A-TMLE, it aims to gain precision from real-world data only when doing so does not compromise the validity of the effect estimate.
    - After: Like A-TMLE, it aims to gain precision from external data only when doing so does not compromise the validity of the effect estimate.
33. Line 427
    - Before: More generally, whenever you want to combine experimental and observational data with formal efficiency guarantees.
    - After: More generally, whenever you want to combine trial data and external data with formal efficiency guarantees.
34. Line 431
    - Before: It is implemented in the `atmle` R package on GitHub, which builds on the `tlverse` package `sl3`, and @sec-atmle shows example code. As of 2026 it is not on the Comprehensive R Archive Network, and the original paper describes the methodology in detail with reproducible code.
    - After: It is implemented in the `atmle` R package on GitHub, which builds on the `tlverse` package `sl3`. As of 2026 the `atmle` package is not on the Comprehensive R Archive Network. The original paper describes the methodology in detail with reproducible code.
35. Line 439
    - Before: # (Full implementation requires the tlverse ecosystem or custom code)
    - After: # (A full implementation is in the atmle package; see the text above)
36. Line 452
    - Before: # If bias is complex, falls back to RCT-only estimate
    - After: # If bias is complex, precision falls back toward the RCT-only analysis
37. Line 480
    - Before: The table below holds the estimand, the data, and the nuisance library fixed, and compares what the four estimators require and provide.
    - After: The table below compares what the four estimators require and provide for the same estimand and the same nuisance library. Standard TMLE, CV-TMLE, and C-TMLE use one dataset, and A-TMLE adds an external data source.
38. Line 500
    - Before: With 20 candidates including neural networks and boosted trees, the Super Learner ensemble is highly data-adaptive and likely violates the Donsker condition. Standard TMLE's influence-curve-based variance estimator may be anti-conservative, leading to confidence intervals that are too narrow. CV-TMLE removes that concern by fitting nuisance models on training folds and targeting on validation folds.
    - After: With 20 candidates including neural networks and boosted trees, the Super Learner ensemble is very flexible and likely violates the Donsker condition. The influence-curve-based variance estimate of standard TMLE may then be too small, so its confidence intervals are too narrow. CV-TMLE removes that concern by fitting the nuisance models on training folds and targeting once on the stacked held-out predictions.
39. Line 519
    - Before: Under what conditions would it fall back to the trial-only estimate?</strong></summary>
    - After: Under what conditions would it fall back toward the trial-only estimate?</strong></summary>
40. Line 521
    - Before: A-TMLE gives large efficiency gains when the observational data come from a population similar to the trial, with the same treatment-outcome relationship conditional on measured covariates (i.e., the bias term is small or zero).
    - After: A-TMLE gives large efficiency gains when the external data come from a population similar to the trial, with the same treatment-outcome relationship conditional on measured covariates (i.e., the bias term is small or zero).
41. Line 521
    - Before: It falls back toward the trial-only estimate when the observational data have large, complex unmeasured confounding that only a rich bias working model can capture.
    - After: It falls back toward the trial-only estimate when the external data have large, complex unmeasured confounding that only a rich bias working model can capture.

## Positivity, Overlap, and Data Support (`03-02-positivity-overlap.qmd`)

1. Line 33
    - Before: A small number of them dominated
    - After: Those few patients dominated
2. Line 40
    - Before: Positivity is often the reason a causal analysis fails, and its diagnostics are easier to learn in one place than in pieces.
    - After: This chapter returns to positivity because its violations are often the reason a causal analysis fails, and the diagnostics for them are easier to learn in one place than in pieces.
3. Line 96
    - Before: Positivity is like having a review for every item on a menu. If nobody has ever ordered the fish, you cannot credibly claim it is better or worse than the chicken. You can speculate, but the data contain nothing about that comparison.
    - After: (deleted)
4. Line 102
    - Before: The effective sample size, meaning how many equally weighted patients the weighted sample is worth, shrinks, and variance estimates based on the influence function grow.
    - After: The weighted sample is worth fewer equally weighted patients (its effective sample size shrinks), and variance estimates based on the influence function grow.
5. Line 102
    - Before: If elderly patients with renal impairment are almost never prescribed the new drug, the propensity score for that group approaches zero, and any estimate for that subgroup rests entirely on model extrapolation.
    - After: If elderly patients with renal impairment are almost never prescribed a new drug, the propensity score for that group approaches zero, and any estimate for that subgroup rests entirely on model extrapolation.
6. Line 106
    - Before: This often arises in claims-based studies, where certain comorbidity profiles are strongly associated with one treatment and leave little or no overlap for the alternative.
    - After: Claims-based studies often need this restriction, because certain comorbidity profiles are strongly associated with one treatment and leave little or no overlap for the alternative.
7. Line 112
    - Before: Not every positivity violation calls for the same response, so the first question to ask / about one is whether it comes from the world or from the sample. The distinction between / structural and practical violations [@westreichcole2010positivity] sorts those two cases, / and the appropriate response differs between them.
    - After: The right response to a positivity violation depends on its kind, so first ask / whether the treatment is impossible for some patients (a structural violation) / or possible but rarely observed in the sample (a practical violation) [@westreichcole2010positivity].
8. Line 144
    - Before: Nothing prohibits the
    - After: In the affected strata nothing prohibits the
9. Line 145
    - Before: treatment in those strata. It almost never happens there, and no part of the
    - After: treatment, but patients almost never receive it, and nothing the software prints
10. Line 146
    - Before: output announces that the estimator is being forced to extrapolate.
    - After: says that the estimator is being forced to extrapolate there.
11. Line 215
    - Before: all. That empty cell is the positivity problem the simulation was built to contain, and / the rest of this section asks how much of it each diagnostic recovers.
    - After: all. The simulation makes treatment rarer with age and with severe disease, and rarer still for patients over 75 with severe disease. / Which sparse stratum ends up with no treated patient depends on the draw, and in this sample it is the 66 to 75 high-severity stratum. The rest of this section / asks how much of that sparse region each diagnostic recovers.
12. Line 277
    - Before: Read the table down the minimum and 5th-percentile columns. A treated group whose lowest scores sit near 0, or an untreated group whose highest scores sit near 1, marks a region where that arm is nearly absent, so the other arm's patients there have almost no counterparts.
    - After: Compare the two rows column by column. At the low end (the minimum and 5th-percentile columns), untreated scores that reach well below the lowest treated scores mark patients with almost no treated counterparts. At the high end (the 95th-percentile and maximum columns), treated scores that reach well above the highest untreated scores mark patients with almost no untreated counterparts.
13. Line 300
    - Before: The high-severity cells are nearly empty at every age, and one of them holds no treated
    - After: Treated patients are scarce in the high-severity strata at every age, and in one of those strata
14. Line 301
    - Before: patient at all.
    - After: no patient was treated.
15. Line 307
    - Before: The function below bundles them into one routine. Pass it the
    - After: The function below takes the
16. Line 308
    - Before: treatment, the estimated propensity score, and a covariate frame. It returns the
    - After: treatment, the estimated propensity score, and a covariate frame, and returns four further
17. Line 309
    - Before: propensity mass in the tails, the largest stabilized weight, the effective sample size in
    - After: summaries: the propensity mass in the tails, the largest stabilized weight, the effective
18. Line 310
    - Before: each arm, and the covariate balance before and after weighting.
    - After: sample size in each arm, and the covariate balance before and after weighting.
19. Line 311
    - Before: to these checks instead of re-deriving them.
    - After: to this report instead of re-deriving its summaries.
20. Line 338
    - Before: Any appreciable mass with a propensity below 0.05 or above 0.95 flags patients with little counterfactual support. A maximum stabilized weight in the tens or hundreds, or an effective sample size far below the nominal count in either arm, means a few patients dominate that arm. The standardized mean differences should shrink toward zero after weighting. A covariate whose imbalance persists is one the weights failed to balance, which sends you back to the propensity model.
    - After: When an appreciable share of patients have an estimated propensity score below 0.05 or above 0.95, those patients have little counterfactual support. When the maximum stabilized weight is in the tens or hundreds, or an arm's effective sample size is far below its nominal count, a few patients dominate their arm. The standardized mean differences should shrink toward zero after weighting, and a covariate whose imbalance persists sends you back to the propensity model.
21. Line 340
    - Before: This cohort trips three of those flags at once.
    - After: This cohort trips four of those flags at once.
22. Line 341
    - Before: estimated propensity below 0.05, the treated arm's effective sample size is a small
    - After: estimated propensity below 0.05, the largest stabilized weight is `r data_support_report(dat$A, dat$ps_hat, dat[, c("age", "severity")])$max_stab_weight`, the treated arm's effective sample size is a small
23. Line 357
    - Before: We average each patient's true risk difference over a very large population drawn from the
    - After: To compute the truth, we draw a very large population from the same covariate distribution
24. Line 358
    - Before: same covariate distribution.
    - After: and average each patient's true risk difference over it.
25. Line 411
    - Before: The IPTW estimate, `r round(ate_iptw, 3)`, falls on the wrong side of zero. The true ATE is `r round(true_ate, 3)`.
    - After: The IPTW estimate is `r round(ate_iptw, 3)` and the true ATE is `r round(true_ate, 3)`, so the estimate has the wrong sign.
26. Line 443
    - Before: It rests entirely on the parametric model being correct in the extrapolation
    - After: The estimate rests entirely on the parametric model being correct where it extrapolates,
27. Line 444
    - Before: region, and there are no data to check it there.
    - After: and that region holds no data to check the model against.
28. Line 457
    - Before: The quantity to check is the spread of the clever covariate across
    - After: Check how the clever covariate is spread across patients.
29. Line 458
    - Before: patients: one or two observations with values ten times larger than the rest mean that
    - After: If one or two patients have values ten times larger than everyone else's,
30. Line 494
    - Before: Which one changes the estimand, and how, matters more than
    - After: When you choose among them, give more weight to whether and how each one changes the estimand
31. Line 495
    - Before: which one is easiest to run.
    - After: than to how much work it takes.
32. Line 499
    - Before: The most direct response is to restrict the analysis to the population where
    - After: The most direct response is to trim the population, that is, to restrict the analysis
33. Line 500
    - Before: overlap exists [@crump2009trimming].
    - After: to the patients for whom overlap exists [@crump2009trimming].
34. Line 522
    - Before: The change of question is large here. The patients who remain after trimming all have low severity and are younger on average (mean age `r round(mean(dat_trimmed$age))` against `r round(mean(dat$age))`), and in them treatment has almost no effect: the true ATE in the trimmed population is `r round(true_ate_trimmed, 3)`, against `r round(true_ate, 3)` in the full population.
    - After: Here trimming changes the question a great deal, because the patients who remain all have low severity and are younger on average (mean age `r round(mean(dat_trimmed$age))` against `r round(mean(dat$age))`), and in them treatment has almost no effect: the true ATE in the trimmed population is `r round(true_ate_trimmed, 3)`, against `r round(true_ate, 3)` in the full population.
35. Line 527
    - Before: What matters for a
    - After: The cost
36. Line 528
    - Before: diagnostic is that the cost is not fixed: it depends on how many patients the cap reaches,
    - After: depends on how many patients the cap reaches, so to learn what truncation costs in your data,
37. Line 529
    - Before: so the way to find out is to try several thresholds and watch how the estimate moves
    - After: try several thresholds and watch how the estimate moves
38. Line 588
    - Before: In @fig-truncation-sensitivity the estimate moves between `r round(min(results$ate_estimate), 3)` and `r round(max(results$ate_estimate), 3)` with no steady trend, so this is the second case.
    - After: In @fig-truncation-sensitivity the estimate moves between `r round(min(results$ate_estimate), 3)` and `r round(max(results$ate_estimate), 3)` with no steady trend, so here the estimate swings and the conclusion depends on a few patients with near-zero propensity scores.
39. Line 594
    - Before: counterfactual scenarios that violate positivity. @sec-adherence-shift works through these / in detail. The idea to carry forward is that if the static intervention / $\text{do}(A=1)$ (treat everyone) creates positivity problems, a *stochastic* or *shift* intervention
    - After: counterfactual scenarios that violate positivity. Interventions that change the probability of treatment are called stochastic interventions. A modified treatment policy, also called a shift intervention, instead sets each patient's treatment as a function of the treatment that patient would otherwise have received. @sec-adherence-shift works through examples in detail. The idea to carry forward is that if the static intervention / $\text{do}(A=1)$ (treat everyone) creates positivity problems, an intervention of either kind
40. Line 607
    - Before: | A static "treat everyone" regime has no support | Switch to a stochastic or modified treatment policy (@sec-adherence-shift, @sec-applied-lmtp) | The target becomes a feasible, support-respecting intervention |
    - After: | A static "treat everyone" regime has no support | Switch to a stochastic intervention or a modified treatment policy (@sec-adherence-shift, @sec-applied-lmtp) | The target becomes a feasible, support-respecting intervention |
41. Line 608
    - Before: | A longitudinal regime loses support across visits | Use a feasible shift rule rather than a fixed path | As above, defined visit by visit |
    - After: | A longitudinal regime loses support across visits | Replace the fixed path with a modified treatment policy that shifts treatment by a feasible amount at each visit | As above, defined visit by visit |
42. Line 614
    - Before: When positivity problems remain after reasonable adjustments, the most important
    - After: When positivity problems remain after you have tried the responses above,
43. Line 615
    - Before: response is transparency. Report each of the following:
    - After: report them, and include each of the following in the report:
44. Line 668
    - Before: Compute the ESS within each arm, as this table and the data-support report both do. A single ESS pooled over both arms depends on how the weights are scaled. With unstabilized weights, the few huge treated weights drag the pooled number down. With stabilized weights, the many untreated weights near 1 prop it up. The two pooled numbers can be far apart, and neither shows what matters here: the `r sum(dat$A == 1)` treated patients count as only `r round(ess_treated, 1)` equally weighted ones.
    - After: The `r sum(dat$A == 1)` treated patients count as only `r round(ess_treated, 1)` equally weighted patients. A single ESS pooled over both arms is not a dependable way to see this, because the pooled ESS depends on how the weights are scaled. It is low with unstabilized weights, where the few very large treated weights dominate, and higher with stabilized weights, where the many untreated weights near 1 dominate, so the two pooled values can be far apart.
45. Line 675
    - Before: - **ESS < 50% of actual sample size.** Treat this as a warning flag and inspect the weights.
    - After: - **ESS below 50% of the number of patients in the arm.** Treat this as a warning flag and inspect the weights.
46. Line 676
    - Before: - **ESS < 20% of actual sample size.** Treat this as a serious concern, and consider weight truncation or restricting the population to the overlap region.
    - After: - **ESS below 20% of the number of patients in the arm.** Treat this as a serious concern, and consider weight truncation or restricting the population to the overlap region.
47. Line 677
    - Before: - **ESS far below n for one group but not the other.** This is asymmetric positivity, which often means one treatment direction has poor support.
    - After: - **ESS far below the number of patients in one arm but not the other.** This is an asymmetric positivity problem, which often means that one arm has poor support and the other does not.
48. Line 679
    - Before: That is the asymmetric pattern of the third guide: support is poor in one treatment direction and adequate in the other.
    - After: That is the asymmetric pattern of the third guide: the treated arm has poor support and the untreated arm has adequate support.
49. Line 686
    - Before: and covariate-specific tables shown in @sec-diagnose.
    - After: and covariate-by-treatment tables shown in @sec-diagnose.
50. Line 693
    - Before: See the [Running Case Study](00-case-study.qmd) for the full data description. The HAART cohort lets us run the same check on the running example.
    - After: We now draw the propensity score overlap plot of @sec-diagnose for the HAART cohort, the book's running example, which the [Running Case Study](00-case-study.qmd) describes in full.
51. Line 726
    - Before: In this cohort it does not.
    - After: The plot does not show the pattern we expected: in this cohort, low baseline CD4 does not make treatment nearly certain.
52. Line 734
    - Before: The probability of following the regime through every visit is the product of the per-visit probabilities, so the problem compounds across visits. A probability that is low but tolerable at a single visit becomes untenable once it is multiplied across many of them. A regime can end up with almost no support even when each single step looked acceptable.
    - After: The probability of following the regime through every visit is the product of the per-visit probabilities. Probabilities that are low but tolerable at each visit multiply to a cumulative probability that is untenable, so a regime can have almost no support even when every visit looks acceptable.
53. Line 736
    - Before: Does a regime keep its support once the visits are combined? The diagnostic is the point-treatment one applied visit by visit, with the cumulative product as the quantity to watch.
    - After: To see whether a regime keeps its support once the visits are combined, we apply the point-treatment diagnostic of @sec-diagnose visit by visit and then examine the cumulative product of the per-visit probabilities.
54. Line 759
    - Before: TMLE-based longitudinal estimators (@sec-illustrated-ltmle) use the same cumulative product in their clever covariates, so they inherit the same support limitation: the contrast still rests on person-histories that barely occur. The visit-by-visit treatment-probability and effective-sample-size diagnostic in @sec-applied-lmtp is the applied version of this check.
    - After: TMLE-based longitudinal estimators (@sec-illustrated-ltmle) use the same cumulative product in their clever covariates, so they have the same problem: their estimates still rest on treatment histories that few patients follow. @sec-applied-lmtp runs this check in an applied analysis, reporting the treatment probabilities and the effective sample size at each visit.
55. Line 779
    - Before: **All estimators suffer.** IPTW shows the problem as extreme weights, g-computation
    - After: **Positivity violations affect every estimator.** IPTW shows the problem as extreme weights, g-computation
56. Line 783
    - Before: 5. **Practical responses.** Restrict to the overlap population, truncate weights with /    sensitivity analysis, consider shift interventions, and report the limitations openly.
    - After: 5. **Practical responses.** Restrict to the overlap population, truncate the weights and /    report how the estimate changes across truncation thresholds, consider modified treatment /    policies, and report the limitations openly.
57. Line 819
    - Before: near-zero propensity scores, and ask whether those patients belong in the target / population at all, which would be a structural violation, or whether treatment is merely / rare there, which would be a practical one. Then consider three responses.
    - After: near-zero propensity scores. These patients were treated, so treatment is possible for / patients like them, and the violation is practical, not structural. Then consider three responses.
58. Line 833
    - Before: **Question 3.** Your effective sample size is 900 out of 1,000 actual patients.
    - After: **Question 3.** In each arm, the effective sample size is about 90% of the number of patients.
59. Line 839
    - Before: ESS is a global summary of the weights that exist.
    - After: ESS summarizes the weights of the patients who are in the data, so a stratum with no treated patients adds no large weight to it.
60. Line 844
    - Before: overlap plots and covariate-specific tables to find localized problems.
    - After: overlap plots and covariate-by-treatment tables to find localized problems.

## Longitudinal Causal Inference and Time-Varying Confounding (`03-07-longitudinal-td-confounding.qmd`)

1. Line 6
    - Before: # Longitudinal Causal Inference and Time-Dependent Confounding {#sec-longitudinal-confounding}
    - After: # Longitudinal Causal Inference and Time-Varying Confounding {#sec-longitudinal-confounding}
2. Line 15
    - Before: - Describe why the g-methods, meaning g-computation and inverse probability of treatment weighting (IPTW), and the doubly robust longitudinal targeted maximum likelihood estimator (L-TMLE) are needed, and how they differ from regression
    - After: - Describe why we need g-computation and inverse probability of treatment weighting (IPTW), which are two of the g-methods, and the doubly robust longitudinal targeted maximum likelihood estimator (L-TMLE), and how they differ from regression
3. Line 39
    - Before: That structure raises the questions this chapter takes in order. What exactly goes wrong when a single regression adjusts for such a covariate? What has to hold instead for the effect of a whole treatment sequence to be identified? And what kind of estimator can use those assumptions? The two estimators that answer the last question, longitudinal TMLE (L-TMLE) and longitudinal modified treatment policies (LMTP), are developed in the rest of Part III.
    - After: This chapter first shows what goes wrong when a single regression adjusts for such a covariate, then states the assumptions under which the effect of a whole treatment sequence is identified, and then describes the kind of estimator that can use those assumptions. The rest of Part III develops two approaches of that kind, longitudinal TMLE (L-TMLE) and longitudinal modified treatment policies (LMTP).
4. Line 43
    - Before: At each visit, the clinician measures CD4 cell count and weighs it against adherence support and side-effect tolerance before deciding whether to continue or modify therapy.
    - After: At each visit, the clinician measures CD4 cell count and weighs it against side-effect tolerance before deciding whether to continue or modify therapy.
5. Line 43
    - Before: It is a **confounder** for future treatment, because low CD4 prompts more aggressive intervention and low CD4 also predicts virologic failure.
    - After: It is a **confounder** for future treatment, because low CD4 prompts treatment and low CD4 also predicts virologic failure.
6. Line 66
    - Before: Leaving CD4 out of the regression keeps that pathway open, and it leaves $A_2$ confounded by $L_1$. A time-varying covariate that is both a confounder for future treatment and a mediator of past treatment therefore cannot be handled by standard regression, whichever of those two choices the analyst makes.
    - After: Leaving CD4 out of the regression keeps that pathway open, but it leaves $A_2$ confounded by $L_1$. Whichever of those two choices the analyst makes, standard regression therefore cannot handle a time-varying covariate that is both a confounder for future treatment and a mediator of past treatment.
7. Line 68
    - Before: How much does the first choice cost? The simulation below builds a stylized two-period HIV cohort in which the data-generating mechanism is known, so the true total effect of sustained ART can be computed and compared with what a CD4-adjusted regression returns.
    - After: The simulation below builds a stylized two-period HIV cohort in which we know the data-generating mechanism, so we can compute the true total effect of sustained ART and see how far the estimate from a CD4-adjusted regression falls from it.
8. Line 76
    - Before: A1 <- rbinom(n, 1, plogis(0.3 * W))    # ART adherence year 1
    - After: A1 <- rbinom(n, 1, plogis(0.3 * W))    # ART in year 1
9. Line 78
    - Before: A2 <- rbinom(n, 1, plogis(-0.5 * L1))  # ART adherence year 2: low CD4 prompts more support
    - After: A2 <- rbinom(n, 1, plogis(-0.5 * L1))  # ART in year 2: low CD4 prompts treatment
10. Line 82
    - Before: # The quantity we want is the TOTAL effect of sustained adherence on the risk
    - After: # The quantity we want is the TOTAL effect of sustained ART on the risk
11. Line 83
    - Before: # scale: failure risk if everyone always adhered (A1 = A2 = 1) minus if no one
    - After: # scale: failure risk if everyone received ART in both years (A1 = A2 = 1) minus
12. Line 84
    - Before: # did (A1 = A2 = 0).
    - After: # if no one did (A1 = A2 = 0).
13. Line 107
    - Before: The printed output shows that the regression conditioning on CD4 recovers only the *direct* effect of ART.
    - After: The printed output shows that the CD4-adjusted regression recovers only the *direct* effect of ART.
14. Line 107
    - Before: Conditioning on $L_1$ holds the mediator fixed, so the part of the effect that runs through CD4 recovery is discarded. This overadjustment bias is structural, not sampling noise. It persists at any sample size, because what produces it is which pathway the model blocks.
    - After: Adjusting for $L_1$ holds the mediator fixed, so the part of the effect that runs through CD4 recovery is discarded. This bias is called overadjustment bias. It comes from the pathway the model blocks and not from sampling noise, so it persists at any sample size.
15. Line 111
    - Before: CD4 count is the canonical time-dependent confounder in the HIV literature [@petersen2007msm; @vanderwal2011ipw], and we will return to it throughout the next several chapters. The two-period structure in @fig-hiv-feedback-intro repeats at every visit of a longer follow-up, and the clinical question we are working toward is about such a follow-up:
    - After: CD4 count is the canonical time-varying confounder in the HIV literature [@petersen2007msm; @vanderwal2011ipw], and we will return to it throughout the next several chapters. The two-period structure in @fig-hiv-feedback-intro repeats at every visit when follow-up has more visits, and the clinical question we are working toward is about such a follow-up:
16. Line 127
    - Before: ART adherence at visit $t-1$ improves CD4 at visit $t$.
    - After: As ART does in the two-period example, adherence to ART at visit $t-1$ improves CD4 at visit $t$.
17. Line 127
    - Before: This is the same feedback structure as the two-period example above, scaled up to many time points.
    - After: (deleted)
18. Line 135
    - Before: When a time-varying covariate $L_t$ is (1) affected by prior treatment $A_{t-1}$ and (2) confounds the relationship between $A_t$ and $Y$, we say there is **treatment-confounder feedback**.
    - After: When a time-varying covariate $L_t$ (1) is affected by prior treatment $A_{t-1}$ and (2) confounds the relationship between $A_t$ and $Y$, we say there is **treatment-confounder feedback**.
19. Line 135
    - Before: @fig-hiv-feedback draws the structure for two visits of the cohort, with every arrow we are assuming.
    - After: @fig-hiv-feedback draws the structure for two visits of the cohort and shows every arrow we are assuming. In it, $L_1$ is the CD4 count measured after the first adherence decision and before the second, so $A_1$, $L_1$, and $A_2$ correspond to $A_{t-1}$, $L_t$, and $A_t$.
20. Line 147
    - Before: L1 = "CD4 count\nvisit 1", A2 = "ART adherence\nvisit 2",
    - After: L1 = "CD4 count\nafter visit 1", A2 = "ART adherence\nvisit 2",
21. Line 160
    - Before: A standard regression model, whether logistic, Cox, or GEE, has to make a choice in which neither option gives the right answer.
    - After: Whether you fit a logistic, Cox, or GEE model, you face a dilemma: you have to either adjust for $L_t$ or leave it out, and neither choice gives the right answer.
22. Line 164
    - Before: The three panels below do that with a simplified two-period version of the HIV DAG: the whole graph, then what conditioning on $L_1$ does to it, then the loop that gives $L_1$ its two roles.
    - After: The three panels below do that with the two-visit graph of @fig-hiv-feedback, drawn without the arrow from $A_1$ to $A_2$: the whole graph, then what conditioning on $L_1$ does to it, then the loop that gives $L_1$ its two roles.
23. Line 255
    - Before: All three panels show the same graph.
    - After: (deleted)
24. Line 259
    - Before: Full causal structure, with every edge shown and no highlighting.
    - After: The full causal structure. Every edge is shown and none is highlighted.
25. Line 268
    - Before: The edge $L_1 \to Y$ sits on *both* paths at once: it is part of the confounding problem and part of the causal effect we are trying to estimate. That double duty is why no single regression can solve both problems.
    - After: Because the edge $L_1 \to Y$ sits on *both* paths at once, as part of the confounding problem and part of the causal effect we are trying to estimate, no single unweighted regression can block the first path and keep the second open.
26. Line 354
    - Before: The reason $L_1$ is both a confounder and a mediator is the **feedback loop** shown in orange in @fig-dag-step3: $A_1 \to L_1 \to A_2$.
    - After: $L_1$ is both a confounder and a mediator because of the **feedback loop** $A_1 \to L_1 \to A_2$, shown in orange in @fig-dag-step3.
27. Line 372
    - Before: IPTW takes the other route. It reweights the data so that $L_1$ no longer predicts later treatment, which removes the confounding without adjusting for $L_1$ in an outcome model at all.
    - After: IPTW instead reweights the data so that $L_1$ no longer predicts later treatment, which removes the confounding without adjusting for $L_1$ in an outcome model at all.
28. Line 376
    - Before: GEE, mixed models, and covariate-adjusted regression all condition on time-varying covariates the same way standard regression does, so none of them escapes the treatment-confounder feedback problem.
    - After: GEE, mixed models, and other covariate-adjusted regressions all condition on time-varying covariates in the same way, so none of them escapes the treatment-confounder feedback problem.
29. Line 378
    - Before: A regression that omits them no longer blocks the mediated path, and it leaves later treatment confounded, so it converges to a different quantity from the causal effect: it never integrates over the interventional distribution of $L_t$. The quantity it converges to matches the causal effect only when $L_t$ barely affects later treatment or the outcome. The adjusted regression is the better choice in the opposite case, when earlier treatment barely moves $L_t$, because conditioning on $L_t$ then blocks little of the effect. Either way, asking what each method would converge to with unlimited data is a useful habit. If the answers differ, the methods are estimating different things.
    - After: A regression that omits them no longer blocks the mediated path, but it leaves later treatment confounded and never integrates over the interventional distribution of $L_t$, so the quantity it converges to matches the causal effect only when $L_t$ barely affects later treatment or the outcome. When it is instead earlier treatment that barely moves $L_t$, the adjusted regression is the better choice, because conditioning on $L_t$ then blocks little of the effect. Whichever regression you are considering, ask what it would converge to with unlimited data, because methods that converge to different answers are estimating different things.
30. Line 388
    - Before: The canonical estimand in the HIV example is the average counterfactual outcome under sustained high adherence versus the observed adherence pattern:
    - After: In the HIV example, the estimand that the later chapters carry forward contrasts the mean potential outcome under sustained high adherence with the mean outcome under the observed adherence pattern:
31. Line 394
    - Before: where $E[Y(\bar{1})]$ is the virologic failure probability if everyone had maintained high adherence at every visit, and $E[Y]$ is the mean outcome under the adherence patterns actually observed.
    - After: where $E[Y(\bar{1})]$ is the probability of virologic failure if everyone had maintained high adherence at every visit, and $E[Y]$ is the probability of virologic failure under the adherence patterns actually observed.
32. Line 394
    - Before: The two-period simulation earlier in this chapter used a different contrast, always adhere against never adhere rather than against the observed pattern.
    - After: The two-period simulation earlier in this chapter used a different contrast, ART in both years against ART in neither, and not the contrast with the observed pattern.
33. Line 406
    - Before: Meeting it in practice means measuring every confounder that influences both the treatment decision and the outcome, at every visit. Unmeasured confounders (substance use severity, housing instability, clinic-specific prescribing culture) that affect both adherence and virologic failure would violate the assumption.
    - After: Meeting it in practice means measuring, at every visit, every confounder that influences both the treatment decision and the outcome. The assumption would be violated by any unmeasured factor that affects both adherence and virologic failure, such as substance use severity, housing instability, or clinic-specific prescribing culture.
34. Line 414
    - Before: All three assumptions are harder to satisfy in the longitudinal setting than in the point-treatment setting. [Sequential exchangeability](glossary.qmd) must hold at every visit, and positivity must hold for every covariate history, not only for one baseline covariate pattern. Some stochastic regimes and modified treatment policies weaken the positivity requirement, and that weaker requirement is a large part of their appeal over deterministic "always treat" regimes.
    - After: [Sequential exchangeability](glossary.qmd) and sequential positivity are harder to satisfy than their point-treatment versions. Exchangeability must hold at every visit, and positivity must hold at every visit for every covariate history, where the point-treatment version has to hold once for every baseline covariate pattern. The positivity requirement is weaker for some stochastic regimes and for the modified treatment policies of @sec-adherence-shift, which set each patient's treatment as a function of the treatment that patient would otherwise have taken. That weaker requirement is a large part of their appeal over deterministic "always treat" regimes.
35. Line 424
    - Before: The outer expectation then gives the outcome under those trajectories, averaged over the baseline covariates $W$.
    - After: The inner expectation gives the mean outcome under each of those trajectories. The sum averages it over the trajectories, and the outer expectation averages the result over the baseline covariates $W$.
36. Line 426
    - Before: The formula also makes the contrast with standard regression easy to state. Standard regression conditions on time-varying covariates, and the g-computation formula instead integrates over their interventional distribution, which is the difference that matters here.
    - After: Standard regression conditions on the time-varying covariates, whereas the g-computation formula integrates over their interventional distribution.
37. Line 438
    - Before: Longitudinal TMLE is a substitution estimator, so its estimated risks stay between 0 and 1 and are often steadier than IPTW's.
    - After: L-TMLE is a substitution estimator, so its estimated risks stay between 0 and 1 and are often steadier than IPTW's.
38. Line 438
    - Before: LMTP eases the problem from a different direction, by changing the question to shifts that stay close to the treatment patients actually received.
    - After: Modified treatment policies ease the positivity problem by asking a different question, about an intervention that keeps each patient's treatment close to the treatment that patient would otherwise have taken.
39. Line 450
    - Before: A small upward shift in adherence from whatever each patient would have taken is one such policy.
    - After: One such policy raises each patient's adherence by a small amount from whatever that patient would have taken.
40. Line 452
    - Before: Both approaches rest on the identification assumptions in this chapter, and they differ in the regimes they target. L-TMLE handles standard static or dynamic regimes, while LMTP accommodates more flexible modified treatment policies, which demand less of positivity.
    - After: L-TMLE and the estimators in the `lmtp` package rest on the identification assumptions in this chapter. L-TMLE targets static and dynamic regimes, and the `lmtp` estimators target modified treatment policies.
41. Line 459
    - Before: Because a time-varying confounder that is affected by prior treatment sits on the causal pathway between earlier treatment and the outcome.
    - After: A time-varying confounder that is affected by earlier treatment sits on the causal pathway between that treatment and the outcome.
42. Line 459
    - Before: The g-methods avoid it because they integrate over the interventional distribution of the time-varying confounder instead of conditioning on it.
    - After: G-computation and L-TMLE avoid it because they integrate over the interventional distribution of the time-varying confounder instead of conditioning on it, and IPTW avoids it by reweighting the data so that the confounder no longer predicts later treatment.
43. Line 475
    - Before: - [@petersen2014ltmle]: longitudinal TMLE for dynamic and static marginal structural working models, with an HIV application.
    - After: - [@petersen2014ltmle]: longitudinal TMLE for dynamic and static marginal structural working models, illustrated with an HIV application.

## Longitudinal TMLE: Concepts and Intuition (`03-09-illustrated-ltmle.qmd`)

1. Line 45
    - Before: That question compares two static regimes, $\bar{a} = (1,1)$ versus $\bar{a} = (0,0)$, with treatment-confounder feedback running through CD4 count between them.
    - After: That question compares two static regimes, $\bar{a} = (1,1)$ versus $\bar{a} = (0,0)$, and the visit-1 CD4 count, which sits between the two treatment decisions, carries the treatment-confounder feedback.
2. Line 45
    - Before: Baseline covariates, including viral load, come first, then visit-1 adherence, then the visit-1 CD4 count that sits between the two treatment decisions, then visit-2 adherence, and finally the outcome.
    - After: Baseline covariates, including viral load, come first, then visit-1 adherence, then the visit-1 CD4 count, then visit-2 adherence, and finally the outcome.
3. Line 96
    - Before: A1 causes L1 (coefficient 1.2): prior adherence improves the intermediate biomarker.
    - After: A1 causes L1 (coefficient 1.2): high adherence at visit 1 raises the visit-1 CD4 count.
4. Line 97
    - Before: L1 strongly predicts A2 (coefficient 0.8 on L1): a worse biomarker at visit 1 reduces the probability of high adherence at visit 2.
    - After: L1 strongly predicts A2 (coefficient 0.8 on L1): a lower CD4 count at visit 1 reduces the probability of high adherence at visit 2.
5. Line 104
    - Before: Each regression is therefore fit knowing what the step after it needs as an input. Three pieces make this work.
    - After: The procedure has three parts, which are the sequential regressions, a treatment model for each visit, and the targeting steps. Because the regressions run backwards, the predictions from each one become the outcome for the regression one visit earlier.
6. Line 110
    - Before: The treatment mechanism then feeds the targeting steps. From the estimated treatment probabilities we build clever covariates, covariates that reweight each regression toward the causal target. The targeting step uses them to correct each sequential regression for remaining bias.
    - After: The targeting steps are where these treatment models are used. From the estimated treatment probabilities we build clever covariates, which reweight each regression toward the causal estimand, and each targeting step uses these covariates to correct its sequential regression for remaining bias.
7. Line 112
    - Before: It is consistent if all the outcome regressions are correct, if all the treatment models are correct, or if the treatment models are correct up to some visit and the outcome regressions are correct for every visit after it.
    - After: The L-TMLE estimator is consistent if all the outcome regressions are correct, if all the treatment models are correct, or if the treatment models are correct up to some visit and the outcome regressions are correct for every visit after that visit.
8. Line 112
    - Before: An estimator that stays consistent when, at each visit separately, either the outcome regression or the treatment model is correct has a stronger property, sequential double robustness, and that property belongs to sequentially doubly robust estimators such as `lmtp_sdr` [@diaz2021lmtp].
    - After: Estimators such as `lmtp_sdr` [@diaz2021lmtp] have a stronger property called sequential double robustness, which means they stay consistent when, at each visit separately, either the outcome regression or the treatment model is correct.
9. Line 134
    - Before: Patients with a lower CD4 count at visit 1 are less likely to adhere at visit 2, and patients who already missed doses are less likely to catch up. The targeting steps use these fitted probabilities, which is why they come before any outcome model.
    - After: Patients with a lower CD4 count at visit 1 are less likely to have high adherence at visit 2, and so are patients who did not have high adherence at visit 1. We fit the treatment models before any outcome model because the targeting steps need their fitted probabilities.
10. Line 136
    - Before: It leaves a risk for each patient with visit-2 adherence set to the regime's value and the visit-1 CD4 count adjusted for.
    - After: After targeting, each patient has a predicted risk in which visit-2 adherence is set to the regime's value, conditional on that patient's visit-1 CD4 count.
11. Line 138
    - Before: Those adjusted visit-2 predictions become the "outcome" for visit 1, where we ask the same question one step earlier.
    - After: Those targeted visit-2 predictions become the "outcome" for visit 1, where we ask the same question one visit earlier.
12. Line 145
    - Before: Does the ordering do any real work? Because the data-generating process is known, the true $E[Y(1,1)]$ can be computed by Monte Carlo and held against a single regression on all time points.
    - After: Because we know the data-generating process, we can compute the true $E[Y(1,1)]$ by Monte Carlo and compare it with the naive estimate from a single regression on all time points. The comparison shows how much the backwards order matters.
13. Line 169
    - Before: Estimated propensity scores approach zero, the clever covariates built from them take very large values, and the estimate becomes unstable.
    - After: The estimated treatment probabilities approach zero, the clever covariates built from them take very large values, and the estimate becomes unstable.
14. Line 178
    - Before: The `ltmle` R package automates the full L-TMLE procedure, from the sequential regressions through the treatment models to the targeting steps.
    - After: The `ltmle` R package automates all three parts of the L-TMLE procedure, which are the sequential regressions, the treatment models, and the targeting steps.
15. Line 178
    - Before: For a static regime, the call needs only the role of each column, the two regimes to compare, and the learner library, and it estimates the same contrast we have been assembling by hand:
    - After: For static regimes, the call needs only the role of each column, the two regimes to compare, and the Super Learner library, and it estimates the contrast from the causal question, $E[Y(1,1)] - E[Y(0,0)]$:
16. Line 202
    - Before: The summary prints the estimated failure risk under each regime, then the contrast between them on the difference, relative risk, and odds ratio scales, each with a standard error and a 95% confidence interval. The additive effect is the risk difference the causal question asks for.
    - After: The summary prints the estimated failure risk under each regime, then the contrast between them on the risk difference, relative risk, and odds ratio scales, each with a standard error and a 95% confidence interval. The risk difference, which the summary labels the additive treatment effect, answers the causal question.
17. Line 235
    - Before: - [@petersen2014ltmle]: longitudinal TMLE for dynamic and static marginal structural working models, with an HIV application.
    - After: - [@petersen2014ltmle]: longitudinal TMLE for dynamic and static marginal structural working models, illustrated with an HIV application.

## L-TMLE by hand: an optional technical companion (`03-09b-ltmle-by-hand.qmd`)

1. Line 65
    - Before: Because we wrote the data-generating process, the chunk below computes it from a large sample drawn under the regime itself.
    - After: We call this regime "always adhere". Because we wrote the data-generating process, we can compute that risk from a large sample simulated under the regime.
2. Line 81
    - Before: Targeting reweights patients by how likely they were to follow the target regime, so that probability is the first thing to estimate. At each time point, estimate the probability of receiving treatment conditional on the observed history.
    - After: We start with each patient's probability of following the regime, because the targeting steps in Phase C reweight patients by it. That probability is a product over visits, so at each visit we estimate the probability of adhering given the observed history.
3. Line 101
    - Before: This is the probability of adhering at visit 2 *under the target regime* ($A_1$ forced to 1), not under the observed $A_1$. Feeding the counterfactual history through the model is what gives the correct regime probability.
    - After: This is the probability of adhering at visit 2 *under the regime* ($A_1$ forced to 1), not under the observed $A_1$. The cumulative probability of following the regime is correct only when the visit-2 probability is predicted with $A_1$ set to 1.
4. Line 102
    - Before: Under "always adhere," the joint regime probability factors as $P(A_1=1 \mid W) \times P(A_2=1 \mid A_1=1, L_1, W)$ by the chain rule for sequential treatments. Small values here flag near-positivity violations: patients who would very rarely follow the full target regime.
    - After: By the chain rule for sequential treatments, the cumulative probability of following "always adhere" is $P(A_1=1 \mid W) \times P(A_2=1 \mid A_1=1, L_1, W)$. A small value means that patients with that history would very rarely follow the regime, which is a near violation of positivity.
5. Line 104
    - Before: Read the printed range as the first positivity check of this analysis: its lower end is the estimated probability of following "always adhere" for the patient least likely to follow it, and its reciprocal is the largest weight any patient receives.
    - After: Read the printed range as the first positivity check of this analysis. The lower end is the estimated probability of following "always adhere" for the patient least likely to follow it, and one over that probability is the largest weight any patient can receive.
6. Line 109
    - Before: ### Step 2a: model the final outcome
    - After: ### Model the final outcome
7. Line 121
    - Before: ### Step 2b: earlier time points
    - After: ### Earlier time points
8. Line 132
    - Before: That tells us the backwards pass is coded correctly, not that the estimator is robust: it still depends on every model above being correctly specified. The targeting steps below add that protection.
    - After: That tells us the backwards sequential regression is coded correctly. It does not tell us that g-computation is robust, because g-computation still depends on both outcome regressions being correctly specified.
9. Line 141
    - Before: The clever covariate at time 2 is the inverse cumulative probability of following the full regime:
    - After: The clever covariate at time 2 is the inverse cumulative probability of following the regime at both visits:
10. Line 161
    - Before: The TMLE update applies $\hat{\epsilon}_2$ on the logit scale, evaluated under $A_1 = 1$ and $A_2 = 1$ using the cumulative propensity score in the denominator.
    - After: The update adds $\hat{\epsilon}_2$ times the clever covariate to the logit of the initial prediction. Both are evaluated at $A_1 = 1$ and $A_2 = 1$, where the clever covariate is one over the cumulative probability of following the regime.
11. Line 167
    - Before: The time-2 update changed the predicted risks under the regime, so the time-1 regression is refit on those updated predictions and then fluctuated along the time-1 clever covariate, the inverse probability of adhering at visit 1.
    - After: The time-2 update changed the predicted risks under the regime. We therefore refit the time-1 regression on those updated predictions and then fluctuate it along the time-1 clever covariate, the inverse probability of adhering at visit 1.
12. Line 188
    - Before: Both time points have now been targeted, so averaging the updated time-1 predictions over the sample gives the estimate of the risk had every patient adhered at both visits.
    - After: With both time points targeted, the average of the updated time-1 predictions over the sample is the estimate of the risk had every patient adhered at both visits.
13. Line 218
    - Before: How much does the backwards construction matter?
    - After: How much does the backwards sequential regression matter?
14. Line 218
    - Before: Each estimator fits the outcome and treatment models it needs as logistic regressions, with main terms only except for an $A_1 \times A_2$ interaction in the final outcome model, which here is correctly specified for $Y$. The data, the estimand, and the covariates are held fixed, so what differs is how each one uses $L_1$.
    - After: Each estimator fits the models it needs as logistic regressions with main terms only, with one exception: the time-2 outcome regression of g-computation and L-TMLE (`Q2_mod`) adds an $A_1 \times A_2$ interaction. The naive regression has no interaction. Both are correctly specified for $Y$, because the data-generating process has main effects only. We hold the data, the estimand, and the covariates fixed, so the estimators differ in how each uses $L_1$.
15. Line 280
    - Before: The naive plug-in misses the truth, and not because of finite-sample noise: it standardizes over the *observed* $L_1$ distribution rather than the $L_1$ distribution induced by forcing $A_1 = 1$. In this data-generating process $L_1$ shifts upward with $A_1$ (adhering at visit 1 adds $1.2$ to the mean of $L_1$), and higher $L_1$ lowers the risk of failure, so fixing $L_1$ at its observed, lower values biases the naive estimate upward. G-computation and L-TMLE avoid this by propagating the intervention through the backwards regression that integrates $L_1$ out under $A_1 = 1$.
    - After: The naive regression's confidence interval excludes the true value. The naive regression standardizes over the *observed* $L_1$ distribution rather than the one induced by forcing $A_1 = 1$. In this data-generating process $L_1$ shifts upward with $A_1$ (adhering at visit 1 adds $1.2$ to the mean of $L_1$), and higher $L_1$ lowers the risk of failure, so standardizing over its observed, lower values biases the naive estimate upward. G-computation and L-TMLE avoid this bias because their time-1 regression averages over the $L_1$ values that arise when $A_1 = 1$.
16. Line 282
    - Before: The small gap that remains for those two estimators is well within one standard error (@fig-estimator-comparison), so it is consistent with sampling noise. The naive point estimate is biased instead, so its confidence interval misses the true value here, and because that bias does not shrink as the sample grows, intervals built this way would usually miss the truth in repeated samples.
    - After: For g-computation and L-TMLE, the remaining distance from the true value is well within one standard error (@fig-estimator-comparison), so it is consistent with sampling noise. Because the naive regression's bias does not shrink as the sample grows, its interval would usually exclude the true value in repeated samples as well.
17. Line 315
    - Before: The one combination this does not cover is the time-2 treatment model paired with the time-1 outcome regression. Consistency whenever at each time point either the outcome regression or the treatment model is correct is a stronger guarantee, called sequential double robustness. It belongs to sequentially doubly robust estimators such as `lmtp_sdr` [@diaz2021lmtp], not to standard L-TMLE.
    - After: Standard L-TMLE's guarantee does not cover the time-2 treatment model paired with the time-1 outcome regression. Sequentially doubly robust estimators such as `lmtp_sdr` [@diaz2021lmtp] would cover that combination. They are consistent whenever, at each time point, either the outcome regression or the treatment model is correct, a property called sequential double robustness.
18. Line 334
    - Before: - [@petersen2014ltmle]: longitudinal TMLE for dynamic and static marginal structural working models, with an HIV application.
    - After: - [@petersen2014ltmle]: longitudinal TMLE for dynamic and static marginal structural working models, illustrated with an HIV application.
19. Line 341
    - Before: @sec-adherence-shift adds the intervention that replaces it: a shift in the whole adherence distribution. That keeps the positivity assumption plausible and gives an estimand a clinician can act on, estimated with the same backwards logic.
    - After: @sec-adherence-shift replaces that regime with a shift in the whole adherence distribution. Under that shift the positivity assumption stays plausible, and the estimand is one that a clinician can act on and that the same backwards sequential regression estimates.

## Adherence, Forgiveness, and Distribution-Shift Interventions (`03-03b-adherence-shift-methods.qmd`)

1. Line 33
    - Before: What we develop here are the shift methods specific to adherence and forgiveness.
    - After: This chapter develops the shift methods specific to adherence and forgiveness.
2. Line 35
    - Before: The central concept is **regimen forgiveness**. A drug is forgiving if patients can miss some doses without a large increase in treatment failure. A flat adherence-response curve therefore means a forgiving drug, and a steep one means an unforgiving drug. Forgiveness is a causal quantity, not an observable property of the data, because the adherence-response relationship is confounded by time-varying health status.
    - After: The central concept is **forgiveness**. A drug is forgiving if its patients can miss some doses without a large increase in the risk of virologic failure. Plotted against adherence, the counterfactual failure risk of a forgiving drug is therefore nearly flat, and that of an unforgiving drug is steep. Forgiveness is a causal quantity, not an observable property of the data, because the observed adherence-response relationship is confounded by time-varying health status.
3. Line 37
    - Before: The simulation reproduces the data-generating process of a methods study of adherence and forgiveness, called "the study" below, and it measures adherence as a continuous proportion of days covered (PDC).
    - After: The simulation reproduces the data-generating process of a methods study of adherence and forgiveness that is not yet published, called "the source study" below. Adherence is measured as a continuous proportion of days covered (PDC).
4. Line 76
    - Before: **how much of the observed outcome difference between drugs is due to adherence patterns versus pharmacological forgiveness?**
    - After: **how much of the observed outcome difference between drugs is due to adherence distributions versus pharmacological forgiveness?**
5. Line 80
    - Before: Do Drug A and Drug B patients adhere at different rates?
    - After: Does the distribution of adherence differ between patients on Drug A and patients on Drug B?
6. Line 89
    - Before: Lower adherence worsens virologic control. Worse control feeds back into health, which shapes the next period's adherence. So the variable that confounds the adherence-to-failure relationship, current health status $L_t$, is at the same time a *consequence* of past adherence (@fig-adherence-dag).
    - After: Lower adherence worsens virologic control and with it health, and health shapes adherence in the next block. So current health status $L_t$ both confounds the adherence-to-failure relationship and is a *consequence* of past adherence (@fig-adherence-dag).
7. Line 93
    - Before: Health status L at each block confounds the adherence-to-failure relationship and is itself moved by prior adherence (the feedback arrows PDC1 to L2 and PDC2 to L3); this is treatment-confounder feedback. The drug A0 also lowers adherence at every block (the arrows A0 to PDC1, PDC2, and PDC3). The drug's forgiveness, its modification of how adherence maps to failure, is not a drawable edge but a feature of the structural failure model.
    - After: Health status L in each block affects failure in that block and adherence in the next (the arrows L1 to PDC2 and L2 to PDC3), and is itself moved by prior adherence (the feedback arrows PDC1 to L2 and PDC2 to L3). This is treatment-confounder feedback. Baseline severity also affects adherence and failure directly, and those arrows are left out to keep the diagram readable. Drug A (A0 = 1) lowers adherence at every block (the arrows A0 to PDC1, PDC2, and PDC3). Forgiveness is the drug's modification of the effect of adherence on failure. A diagram of this kind has no arrow for effect modification, so forgiveness appears only in the failure model, as the drug-by-adherence interaction.
8. Line 99
    - Before:   L1 --> P1
    - After: (deleted)
9. Line 103
    - Before:   L2 --> P2["PDC2<br/>adherence"]
    - After:   L1 --> L2 /   L1 --> P2["PDC2<br/>adherence"]
10. Line 110
    - Before:   L3 --> P3["PDC3<br/>adherence"]
    - After:   L2 --> L3 /   L2 --> P3["PDC3<br/>adherence"]
11. Line 117
    - Before: Ordinary regression faces a dilemma it cannot resolve. Adjust for interim health and you remove the health-status confounding, but you also block the part of the adherence effect that runs through health. Leave health out of the model and the confounding stays in place. No single regression can do both.
    - After: A single regression cannot both remove the confounding by health and keep the part of the adherence effect that runs through health. If you adjust for interim health, you remove the confounding but block that part of the effect, and if you leave health out, the confounding stays in place.
12. Line 124
    - Before: That confounding by indication is the study's primary scenario, and setting `kappaW = 0` recovers a randomized trial. Drug A is more forgiving at low adherence levels, encoded through a drug-by-adherence interaction in the failure hazard.
    - After: That confounding by indication is the source study's primary scenario. A drug-by-adherence interaction in the failure hazard makes Drug A more forgiving at low adherence levels.
13. Line 126
    - Before: The code below reproduces the study's data-generating process at its default parameters, simplified for teaching. The latent adherence residual is independent across blocks, which is the study's default `rho = 0`. We leave out the study's optional censoring, first-order autoregressive persistence, differential tolerability, and extra confounding.
    - After: The code below reproduces the source study's data-generating process at its default parameters, simplified for teaching. The latent adherence residual is independent across blocks, which is the source study's default `rho = 0`. We leave out the source study's optional censoring, first-order autoregressive persistence, differential tolerability, and extra confounding.
14. Line 131
    - Before: # Causal structure each block t: W0, A0 -> L_t -> PDC_t -> Y_t,
    - After: # Causal structure: W0 -> A0;  W0, L_{t-1}, PDC_{t-1} -> L_t;  A0, W0, L_{t-1} -> PDC_t;  A0, W0, L_t, PDC_t -> Y_t,
15. Line 132
    - Before: # with feedback  PDC_{t-1} -> L_t -> PDC_t  (time-dependent confounding).
    - After: # with feedback  PDC_{t-1} -> L_t -> PDC_{t+1}  (time-varying confounding).
16. Line 133
    - Before: # Parameters and equations follow functions/dgp.R at its defaults.
    - After: # Parameters and equations follow the source study's data-generating code at its defaults.
17. Line 137
    - Before: # --- Parameters (study defaults) -------------------------------------------
    - After: # --- Parameters (source study defaults) ------------------------------------
18. Line 144
    - Before: sigma_e <- 0.65   # within-person per-block noise SD (i.i.d.; study default rho = 0)
    - After: sigma_e <- 0.65   # within-person per-block noise SD (i.i.d.; source study default rho = 0)
19. Line 224
    - Before: The features of this data-generating process that drive the rest of the chapter are the confounding by indication, the feedback between adherence and health, and the drug-by-adherence interaction that encodes forgiveness.
    - After: Three features of this data-generating process drive the rest of the chapter: confounding by indication, feedback between adherence and health, and the drug-by-adherence interaction that encodes forgiveness.
20. Line 228
    - Before: Adherence and health then act on each other, which is treatment-confounder feedback.
    - After: Adherence and health then act on each other, which is the treatment-confounder feedback of @sec-longitudinal-confounding.
21. Line 228
    - Before: Worse health in turn reduces adherence in the block after $t$ (through `alphaL`) and independently increases failure risk (through `gammaL`). This is the feedback structure discussed in @sec-longitudinal-confounding.
    - After: Worse health in block $t$ then raises failure risk in that block (through `gammaL`) and reduces adherence in block $t+1$ (through `alphaL`).
22. Line 230
    - Before: This interaction is what makes the forgiveness curve differ between drugs.
    - After: (deleted)
23. Line 232
    - Before: `lmtp`'s survival mode requires the failure indicator to stay at 1 once a patient fails, the absorbing state, and `simulate_adherence_data()` already carries it forward.
    - After: Once a patient fails, `simulate_adherence_data()` keeps the failure indicator at 1 in every later block, which is the absorbing-state coding that the survival mode of `lmtp` requires.
24. Line 232
    - Before: The post-failure adherence and health values left in `dat` therefore never enter the fit, and the study's extra step of setting them to `NA` is not needed here.
    - After: The post-failure adherence and health values left in `dat` therefore never enter the fit, and the source study's extra step of setting them to `NA` is not needed here.
25. Line 250
    - Before: That ranking is misleading. It inverts the underlying pharmacology, since Drug A is the more forgiving drug by construction (the `gammaAP = -1.20` interaction). The reason is confounding by indication.
    - After: That ranking inverts the underlying pharmacology, since Drug A is the more forgiving drug by construction (the `gammaAP = -1.20` interaction), and it arises because drug assignment is confounded by indication.
26. Line 250
    - Before: Those patients also adhere less well, partly because they are sicker and partly because Drug A itself modestly lowers adherence (`alphaA`).
    - After: Patients on Drug A also adhere less well, partly because they are sicker and partly because Drug A itself modestly lowers adherence (`alphaA`).
27. Line 250
    - Before: Recovering forgiveness takes the methods developed in the rest of the chapter.
    - After: (deleted)
28. Line 254
    - Before: Forgiveness is an **intervention-based estimand**, not a within-stratum association.
    - After: The forgiveness curve is an **intervention-based estimand**, not a within-stratum association.
29. Line 256
    - Before: That distinction is what ordinary regression cannot deliver, for the reason given above: adjusting for interim health $L_t$ blocks the mediated part of the adherence effect, and omitting it leaves the confounding in place.
    - After: A single regression cannot estimate the risk under an intervention on adherence, for the reason given above: adjusting for interim health $L_t$ blocks the part of the adherence effect that runs through health, and omitting it leaves the confounding in place.
30. Line 258
    - Before: Here we realize it as a modified treatment policy (MTP), an intervention that shifts the adherence distribution instead of fixing it to a constant [@diaz2021lmtp]. An MTP intervenes on the whole adherence sequence and propagates the consequences forward through the health process, so the mediated effect survives while the confounding stays controlled. The practical lesson is to name the estimand before choosing the adjustment.
    - After: Here we apply it to a modified treatment policy (MTP), an intervention that shifts adherence instead of setting it to a constant [@diaz2021lmtp]. The g-formula applies an MTP to the whole adherence sequence and lets health respond at each block, so it keeps the part of the adherence effect that runs through health and still removes the confounding by health. The practical lesson is to choose the estimand, here the risk under an intervention on adherence, before choosing what to adjust for.
31. Line 334
    - Before: The solid lines are the causal forgiveness curves: the failure risk that would obtain if adherence were set to each level, with health allowed to respond.
    - After: The solid lines are the causal forgiveness curves: the failure risk that would obtain if adherence were set to each level and health were allowed to respond.
32. Line 334
    - Before: Low-adherence patients are sicker for reasons the crude comparison attributes to adherence, so the crude comparison overstates both the cost of poor adherence and the benefit of good adherence. That is the bias the feedback loop predicts, and it establishes that an adherence-response relationship read off the observed data cannot stand in for a forgiveness curve, even within a single drug. This within-drug gap is treatment-confounder feedback, a separate issue from the confounding by indication that distorts the cross-drug comparison. Reading each drug's curve against its own crude points keeps the two from being conflated.
    - After: Patients with low adherence are also sicker, and the crude comparison attributes the failures that come from their worse health to adherence, so it overstates both the cost of poor adherence and the benefit of good adherence. The feedback loop predicts this bias, and the figure establishes that an adherence-response relationship read off the observed data cannot stand in for a forgiveness curve, even within a single drug. Treatment-confounder feedback produces this within-drug gap, and it is a separate issue from the confounding by indication that distorts the cross-drug comparison. Comparing each drug's crude points with that drug's own curve shows the first bias without the second.
33. Line 345
    - Before: The two are complementary summaries of the same counterfactual risk surface. The static curve shows the whole shape but needs support at every level, and that support is fragile at the extremes. The feasible shift gives a stable, policy-relevant slice near the observed distribution. Read them together: the static curve for the shape of the relationship, the feasible shift for a quantity a program could target.
    - After: The two summarize the same counterfactual risk surface and are meant to be read together, the static curve for the whole shape and the feasible shift for the part near the observed adherence distribution.
34. Line 375
    - Before: The feasible shift, which stays near the observed distribution, eases that problem, and it motivates the LMTP approach below.
    - After: The feasible shift stays near the observed distribution and so eases that problem, which is why we estimate it with LMTP below.
35. Line 380
    - Before: The study's own fits of the static regime, the cross-regimen risk difference, and the quantile shift are heavy to run, so they appear as reference code that is shown but not run.
    - After: The source study's own fits of the static regime, the cross-regimen risk difference, and the quantile shift are heavy to run, so they appear as reference code that is shown but not run.
36. Line 384
    - Before: The study fits with either of two cross-fitted estimators.
    - After: The source study fits with either of two cross-fitted estimators.
37. Line 397
    - Before: # Learner-agnostic library used by the study (earth = MARS, finds the drug x adherence
    - After: # Learner-agnostic library used by the source study (earth = MARS, finds the drug x adherence
38. Line 398
    - Before: The study fits with lmtp_tmle or the
    - After: The source study fits with lmtp_tmle or the
39. Line 431
    - Before: The study's canonical bounded MTP raises each patient's PDC by a small `delta` from their own observed value, but only when the result stays under a `cap`, so no probability mass piles up at PDC = 1.
    - After: The feasible shift, as the source study defines it, raises each patient's PDC by a small `delta` from their own observed value, but only when the result stays at or below a `cap`, so no probability mass piles up at PDC = 1.
40. Line 433
    - Before: The study uses the richer library with `SL.earth` and `folds = 5`, as shown in the reference chunks above and below.
    - After: The source study uses the richer library with `SL.earth` and `folds = 5`, as shown in the reference chunks above and below.
41. Line 470
    - Before: The capped rule shifts only patients who stay strictly below the cap and leaves the rest at their observed value, so no mass piles up at the boundary and the density ratio stays finite.
    - After: The capped rule shifts only patients whose shifted value stays at or below the cap and leaves the rest at their observed value, so no mass piles up at the boundary and the density ratio stays finite.
42. Line 472
    - Before: With both fits in hand, the contrast compares the capped 5 percentage point regime against the natural course.
    - After: With both fits in hand, the contrast compares the feasible shift against the natural course.
43. Line 479
    - Before: The contrast is on the survival scale, so it reports the difference in survival probability between the capped 5 percentage point regime and the natural course.
    - After: The contrast is on the survival scale, so it reports the difference in survival probability between the feasible shift and the natural course.
44. Line 479
    - Before: Patients already above the cap keep their observed PDC, and everything else follows its natural course.
    - After: Patients whose shifted PDC would exceed the cap keep their observed PDC, and everything else follows its natural course.
45. Line 494
    - Before: ### Cross-regimen risk difference: the forgiveness estimand
    - After: ### Cross-regimen risk difference
46. Line 496
    - Before: The study's main quantity is a cross-regimen risk difference.
    - After: The source study's main quantity is a cross-regimen risk difference.
47. Line 523
    - Before: This cross-regimen risk difference is the forgiveness estimand. It asks how much the failure risk differs between drugs when both arms are held to the same adherence regime, so the adherence rule is fixed and only the drug changes. The shift-versus-natural contrast within a single arm, `lmtp_contrast(fit_shift, ref = fit_natural, type = "additive")`, does the opposite: it leaves the drug as observed and changes the adherence rule, which answers the policy question "what would a universal 5 percentage point adherence program achieve?". For a static-regime risk difference, swap the arm's adherence rule for `make_static_pdc_shift(value)` on the PDC nodes, keeping `mtp = TRUE`.
    - After: This cross-regimen risk difference is the source study's measure of how the two drugs differ in forgiveness. It asks how much the failure risk differs between the drugs when both are held to the same adherence regime, so that only the drug changes. In the whole cohort, the contrast of the shift against natural adherence does the opposite. It leaves the drug as observed and changes the adherence rule, which answers the policy question "what would a universal 5 percentage point adherence program achieve?". The call is `lmtp_contrast(fit_shift, ref = fit_natural, type = "additive")`. For a static-regime risk difference, replace the adherence rule inside `fit_joint_arm()` with `make_static_pdc_shift(value)` on the PDC nodes and keep `mtp = TRUE`. Both drug arms then use the static rule.
48. Line 527
    - Before: Like the capped additive shift, this rule is defined relative to the patient's own natural value of adherence, here through that patient's rank within their own drug's distribution.
    - After: Like the feasible shift, this rule is defined relative to the patient's own natural value of adherence, here through that patient's rank within their own drug's distribution.
49. Line 567
    - Before: Static-regime L-TMLE traces this curve by estimating the failure risk at a grid of fixed PDC levels. The LMTP shift estimates something other than a point on the curve: the marginal benefit of a small adherence improvement, integrated over the observed adherence distribution. / The curve is therefore well estimated only where positivity is adequate, which, as the support counts showed, excludes the extremes.
    - After: Static-regime L-TMLE traces this curve by estimating the failure risk at a grid of fixed PDC levels. The feasible shift estimates something other than a point on the curve: the marginal benefit of a small adherence improvement, integrated over the observed adherence distribution.
50. Line 572
    - Before: The capped 5 percentage point shift answers a question a program could act on, because it asks what would happen if adherence rose by an amount an adherence-support program might really achieve.
    - After: The feasible shift of 5 percentage points answers a question a program could act on, because it asks what would happen if adherence rose by an amount an adherence-support program might really achieve.
51. Line 578
    - Before: Read the shift estimate alongside the static curve. Under practical positivity violations, the variance of the LMTP shift estimator can be underestimated and its interval can under-cover. So report the feasible-shift number next to the static-regime estimates and the support diagnostics above, instead of letting it stand alone.
    - After: Under practical positivity violations, the variance of the feasible-shift estimator can be underestimated and its interval can under-cover, so report the estimate next to the static-regime estimates and the support counts above.
52. Line 588
    - Before: This section estimates them.
    - After: This section estimates four of them (sustained use, while on treatment, composite, and principal stratum) and one more, the risk when the switching probability is halved. The treatment-policy risk is not estimated here, and its true value appears below for reference.
53. Line 592
    - Before: The true values come from the same 200,000 simulated patients, followed under each drug with switching as it happens, removed, or halved.
    - After: The true values come from the same 200,000 simulated patients, each followed under both drugs three times, with switching left as it happens, with switching prevented, and with the switching probability halved.
54. Line 592
    - Before: As there, one analysis draw illustrates how each strategy is coded and estimated. Whether the estimators are unbiased and their intervals cover at the nominal rate is a question for many repeated draws, which this section does not run.
    - After: As in that section, one analysis draw illustrates how each strategy is coded and estimated. It would take many repeated draws, which this section does not run, to show whether the estimators are unbiased and their intervals cover at the nominal rate.
55. Line 664
    - Before: We write $A_t = 1$ while the patient is still on the initial drug in month $t$ and $A_t = 0$ from the month of the switch onward.
    - After: With a month subscript, $A$ no longer names a drug: $A_t$ is 1 while the patient is still on the initial drug in month $t$ and 0 from the month of the switch onward.
56. Line 664
    - Before: The code below builds the columns that all four fits draw on.
    - After: The code below builds the columns that the four `lmtp` fits draw on.
57. Line 732
    - Before: The four fits below differ only in the outcome columns, the treatment columns and the shift.
    - After: The four fits below differ in the outcome columns, the treatment columns and the shift. Two take one further argument: the halved-switching fit sets `mtp = TRUE`, and the while-on-treatment fit passes the switch columns to `compete`.
58. Line 732
    - Before: While on treatment and composite intervene on $A$ alone.
    - After: The while-on-treatment and composite fits intervene on $A$ alone.
59. Line 732
    - Before: The classifiers for months in which a patient's treatment is already fixed (a switched patient stays switched) print warnings about fitted probabilities of 0 or 1.
    - After: In months in which a patient's treatment is already fixed (a switched patient stays switched), the classifiers print warnings about fitted probabilities of 0 or 1.
60. Line 759
    - Before: Its purpose is to check each coding against its own strategy's truth. The four truths differ enough that a coding which targeted the wrong strategy would stand out.
    - After: Use it to check that each fit targets the strategy it was coded for. The four true risk differences are far enough apart that a fit of the wrong strategy would stand out.
61. Line 763
    - Before: "Sequentially doubly robust estimates of the 12-month risk of the adverse event under four strategies for treatment switching, in one analysis draw of 2,500 simulated patients. Risk differences are drug A minus drug B, in percentage points, with 95% confidence intervals from the influence function.
    - After: "Sequentially doubly robust estimates of the 12-month risk of the adverse event under four strategies for treatment switching. The estimates come from one analysis draw of 2,500 simulated patients. Risk differences are drug A minus drug B in percentage points, and their 95% confidence intervals come from the influence function.
62. Line 780
    - Before: The two interventions on switching weight the patients differently, and the density ratios that `lmtp` stores show how.
    - After: Sustained use and halved switching weight the patients differently, and the weights are the density ratios that `lmtp` stores.
63. Line 795
    - Before: Weighting each drug B stayer by $\pi_1(W)/\pi_0(W)$, where $\pi_a(W)$ is the probability of staying for 12 months on drug $a$ given $W$, makes the drug B stayers represent the stratum.
    - After: We weight each drug B persister by the ratio of principal scores $\pi_1(W)/\pi_0(W)$, where the principal score $\pi_a(W)$ is the probability of staying for 12 months on drug $a$ given $W$, so that the weighted drug B persisters represent the stratum.
64. Line 795
    - Before: The analysis restricted to observed persisters uses the same propensity weights without the ratio of principal scores, so the two estimators differ in that one factor only.
    - After: The analysis restricted to observed persisters uses the same propensity weights and leaves out $\pi_1(W)/\pi_0(W)$, so the two estimators differ in that one factor only.
65. Line 837
    - Before: The last two columns separate what each estimator targets from the sampling error of one analysis draw: each estimator computed once on the observed data of all 200,000 patients, where sampling error is negligible, and the true principal-stratum risk difference.
    - After: In the second-to-last column each estimator is applied once to the observed data of all 200,000 patients, where sampling error is negligible, so the column shows what each estimator targets. The last column gives the true principal-stratum risk difference.
66. Line 841
    - Before: Risk differences are drug A minus drug B, in percentage points. The first columns are from one analysis draw of 2,500 simulated patients, with 95% percentile bootstrap intervals.
    - After: Risk differences are drug A minus drug B in percentage points. The first columns are from one analysis draw of 2,500 simulated patients, and their 95% intervals are percentile bootstrap intervals.
67. Line 853
    - Before: The two need not coincide, because principal ignorability holds only approximately in this simulation.
    - After: The estimate and the true value need not coincide, because principal ignorability holds only approximately in this simulation.
68. Line 866
    - Before: Part III has built estimators for longitudinal data. Part IV asks whether a fitted analysis can be believed. @sec-advanced-diagnostics collects the diagnostics that say whether the fits behind an estimate hold up. @sec-sensitivity-analysis asks how wrong the untestable assumptions would have to be to change the answer. @sec-missing-data adds the gaps and measurement problems this chapter assumed away. @sec-clean-room fixes the whole analysis in advance, before the outcome is unmasked.
    - After: Part III built estimators for longitudinal data, and Part IV asks whether a fitted analysis can be believed. It begins with the diagnostics that say whether the fits behind an estimate hold up (@sec-advanced-diagnostics), and then asks how wrong the untestable assumptions would have to be to change the answer (@sec-sensitivity-analysis). @sec-missing-data takes up the missing data and measurement error this chapter assumed away.

## Diagnostics in Targeted Learning (`03-05-advanced-diagnostics.qmd`)

1. Line 12
    - Before: (nothing; text added)
    - After: A tight confidence interval means little if the propensity scores pile up near 0 or 1.
2. Line 12
    - Before: A tight confidence interval means little if the propensity scores pile up near 0 or 1. What to do when the answer to one of these is no is the subject of @sec-sensitivity-analysis.
    - After: When the answer to one of these questions is no, @sec-sensitivity-analysis covers what to do next.
3. Line 17
    - Before: Or the influence curve might carry a few extreme outliers that drive the entire point estimate.
    - After: Or the influence curve, another name for the estimated efficient influence function of @sec-doubly-robust-tmle, might carry a few extreme outliers that drive the entire point estimate.
4. Line 21
    - Before: Sensitivity analysis, which quantifies how badly an unverifiable assumption would have to fail before the conclusion changes, and estimand adaptation, which is what to do when the answer is "not badly at all", are taken up in @sec-sensitivity-analysis.
    - After: @sec-sensitivity-analysis takes up that question. Sensitivity analysis quantifies how badly an unverifiable assumption would have to fail before the conclusion changes, and estimand adaptation is what to do when a small failure would be enough to change it.
5. Line 133
    - Before: These methods need an extra assumption, that the negative control variables satisfy certain conditional independence relations with respect to the unmeasured confounder, but when it holds they correct the bias instead of only flagging it.
    - After: The correction holds only under an extra assumption: the negative control variables must satisfy certain conditional independence relations with respect to the unmeasured confounder.
6. Line 137
    - Before: One conceptual distinction bears directly on the choice of diagnostic strategy: structural versus random confounding.
    - After: (deleted)
7. Line 147
    - Before: Measurement error in a confounder $W_j$ weakens how much conditioning on $W_j$ removes confounding.
    - After: When a confounder $W_j$ is measured with error, conditioning on it removes only part of the confounding.
8. Line 147
    - Before: Non-differential misclassification of a binary confounder, for instance, makes the adjustment incomplete: the adjusted estimate moves back toward the crude, unadjusted one, leaving residual confounding in the treatment effect estimate.
    - After: For instance, when a binary confounder is misclassified non-differentially, the adjusted estimate moves back toward the crude, unadjusted one.
9. Line 200
    - Before: Compute it within each treatment arm, as @sec-positivity-overlap does: pooled across arms, unstabilized weights also shrink it whenever treatment is rare, even with perfect overlap.
    - After: Compute it within each treatment arm, as @sec-positivity-overlap does, because unstabilized weights also shrink the pooled effective sample size whenever treatment is rare, even with perfect overlap.
10. Line 207
    - Before: ess <- sum(dat$w)^2 / sum(dat$w^2) / cat("Nominal sample size:", nrow(dat), "\n") / cat("Effective sample size:", round(ess, 0), "\n")
    - After: ess_by_arm <- tapply(dat$w, dat$A, function(w) sum(w)^2 / sum(w^2)) / data.frame(arm = c("Untreated", "Treated"), n = as.vector(table(dat$A)), effective_n = round(as.vector(ess_by_arm), 0))
11. Line 211
    - Before: The two printed numbers are what to compare: the gap between them is the precision the weight variability has cost, expressed in observations.
    - After: Compare the two columns within each arm. The gap between them is the precision the weight variability has cost in that arm, expressed in observations.
12. Line 221
    - Before: A more informative approach than a single cutoff is to look at observations across several thresholds ($|H| > 10$, $> 20$, $> 50$) and ask whether they drive the targeting step or inflate the variance estimate.
    - After: Instead of applying a single cutoff, count the observations above several thresholds ($|H| > 10$, $> 20$, $> 50$) and ask whether those observations drive the targeting step or inflate the variance estimate.
13. Line 250
    - Before: The efficient influence function (EIF) provides an estimator-independent diagnostic for positivity.
    - After: The efficient influence function (EIF), which the `tmle` package reports as the influence curve, provides an estimator-independent diagnostic for positivity.
14. Line 272
    - Before: ## Ratio of max IC to mean IC  - a large ratio signals instability
    - After: ## Ratio of max |IC| to the SD of the IC - a large ratio signals instability
15. Line 280
    - Before: The reason to raise it again among the diagnostics is that no diagnostic can tell the two apart. A propensity score near zero looks the same either way, and the fix is not the same: structural violations call for changing the estimand, while practical violations may yield to truncation or more flexible modeling. Deciding which one you are looking at takes subject knowledge about whether the patients in that stratum could have been treated at all.
    - After: A propensity score near zero looks the same under both kinds of violation, but the two call for different fixes: structural violations call for changing the estimand, while practical violations may yield to truncation or more flexible modeling. To decide which one you are looking at, you need subject-matter knowledge about whether patients with those covariate values could have been treated at all.
16. Line 286
    - Before: Truncation buys lower variance at the price of bias, and @sec-truncation-tradeoff works through why. What a diagnostic adds is a way to see how large that price is in the analysis at hand, since it depends on the share of observations the cap reaches and on how strongly the outcome depends on the covariates in the truncated region.
    - After: Truncation lowers variance and adds bias, and @sec-truncation-tradeoff works through why. How large the bias is in the analysis at hand depends on the share of observations the cap reaches and on how strongly the outcome depends on the covariates in the truncated region. A truncation sensitivity analysis shows it.
17. Line 328
    - Before: In every case the diagnostic approach is the same: examine the distribution of the relevant weights or clever covariates, compute effective sample sizes, and probe the sensitivity of the estimate to truncation. The thresholds for concern differ across estimators, but the logic does not.
    - After: The thresholds for concern differ across estimators, but the diagnostic approach is the same in every case: examine the distribution of the relevant weights or clever covariates, compute effective sample sizes, and check how much the estimate changes under truncation.
18. Line 339
    - Before: Diagnostics for treatment versioning start with a careful look at the treatment definition.
    - After: To check for multiple versions of treatment, start by looking closely at the treatment definition.
19. Line 339
    - Before: If it is heterogeneous, consider whether splitting the treatment variable (separating a drug class into individual drugs) captures the heterogeneity, or whether it should be treated as residual variability.
    - After: If the treatment received varies, consider whether splitting the treatment variable (separating a drug class into individual drugs) captures that variation, or whether to regard the variation as residual variability.
20. Line 353
    - Before: A final consistency diagnostic concerns the alignment between the formal estimand and the actual data structure.
    - After: (deleted)
21. Line 363
    - Before: The doubly robust estimators (TMLE, AIPW) are consistent as long as at least one of the two is consistently estimated, and they reach the efficiency bound when both are estimated at sufficiently fast rates.
    - After: The doubly robust estimators (TMLE, AIPW) are consistent as long as at least one of $\bar{Q}$ and $g$ is consistently estimated, and they reach the efficiency bound when both are estimated at sufficiently fast rates.
22. Line 371
    - Before: Why does an ensemble fit with an optimality guarantee still need diagnostics? Because the guarantee @sec-superlearner describes is asymptotic: as the sample grows, the Super Learner performs as well as the best convex combination of the candidate learners [@vanderLaan2007superlearner]. In the sample at hand it says nothing, and what the ensemble actually achieves depends on the composition of the candidate library, the cross-validation scheme, and the properties of the data.
    - After: An ensemble with an optimality guarantee still needs diagnostics, because the guarantee described in @sec-superlearner is asymptotic: as the sample grows, the Super Learner performs as well as the best convex combination of the candidate learners [@vanderLaan2007superlearner]. The guarantee says nothing about the sample at hand, where what the Super Learner achieves depends on the composition of the candidate library, the cross-validation scheme, and the properties of the data.
23. Line 377
    - Before: The code below fits the Super Learner for the outcome regression and prints that comparison, ordered by cross-validated risk, with each learner's weight in the ensemble beside it.
    - After: The code below fits the Super Learner for the outcome regression and prints each learner's cross-validated risk, ordered by risk, with its weight in the ensemble beside it. The fitted object does not hold the ensemble's own cross-validated risk, which `CV.SuperLearner()` estimates.
24. Line 400
    - Before: Learner = c(SL.library, "SuperLearner"),
    - After: Learner = SL.library,
25. Line 401
    - Before: CV_Risk = c(sl_Q$cvRisk, min(sl_Q$cvRisk)),
    - After: CV_Risk = sl_Q$cvRisk,
26. Line 402
    - Before: Coefficient = c(sl_Q$coef, NA)
    - After: Coefficient = sl_Q$coef
27. Line 407
    - Before: ## Ratio of ensemble risk to best single learner risk
    - After: ## Risk of the best single learner (the discrete Super Learner)
28. Line 410
    - Before: cat("Ensemble improvement:", /     round((1 - sl_Q$cvRisk[which.min(sl_Q$cvRisk)] / discrete_SL_risk) * 100, 1), /     "%\n")
    - After: (deleted)
29. Line 415
    - Before: - **A single learner dominates** (receiving nearly all the weight): the ensemble reduces to approximately the discrete Super Learner.
    - After: - **A single learner dominates** (receiving nearly all the weight): the ensemble reduces to approximately the discrete Super Learner (the single best learner chosen by cross-validation).
30. Line 418
    - Before: Compare the continuous Super Learner (the convex combination with optimized weights) to the discrete Super Learner (the single best learner chosen by cross-validation). When the continuous version improves meaningfully on the discrete one, the ensemble is earning real gains from combining predictions. When the two are essentially equivalent, reporting the simpler discrete Super Learner can buy transparency at no real cost.
    - After: Compare the ensemble (the convex combination with optimized weights) to the discrete Super Learner. When the ensemble's cross-validated risk is meaningfully lower than the discrete Super Learner's, combining the learners' predictions is improving the fit. When the two are essentially equivalent, you can report the simpler discrete Super Learner and gain transparency at no real cost.
31. Line 527
    - Before: For small samples ($n < 200$), use more folds than $V = 10$, not fewer: each learner then trains on more of the data, and the cross-validated risk still averages over every observation, so small validation folds do no harm.
    - After: For small samples ($n < 200$), use more folds than $V = 10$, not fewer. With $V = 5$, or even $V = 3$, each learner would train on too little data. With more folds each learner trains on more of the data, and the cross-validated risk still averages over every observation, so small validation folds do no harm.
32. Line 527
    - Before: With $V = 5$, or even $V = 3$, each learner would be left too little training data. For very large samples, pushing $V$ beyond 10 buys little and is rarely worth it.
    - After: For very large samples, raising $V$ above 10 is rarely worth the added computation.
33. Line 529
    - Before: Variable screening within the Super Learner, a data-adaptive step that selects a subset of covariates before fitting each candidate learner, can help when the covariate space is high-dimensional. It also adds a source of variability that the cross-validation must absorb.
    - After: When the covariate space is high-dimensional, it can help to screen covariates within the Super Learner, selecting a subset data-adaptively before each candidate learner is fit. Screening also adds a source of variability that the cross-validation must absorb.
34. Line 533
    - Before: Outcome regression diagnostics therefore matter for all the major estimators, in different ways.
    - After: Outcome regression diagnostics therefore matter for TMLE, AIPW, and g-computation, and not for IPTW.
35. Line 622
    - Before: The printed means answer the first question: a mean residual that differs between the arms biases the estimated contrast directly. The two panels answer the second: a smoothed curve that bends in one panel but not the other shows the outcome model missing the effect of `W1` in only one arm, which is the pattern that feeds into the treatment effect.
    - After: The printed means are both zero here, and they have to be. The model was fitted to these data with treatment as a term, which forces the mean residual to zero in each arm. With cross-validated predictions, or an outcome model fitted another way, a difference between the arm means would bias the estimated contrast directly. The two panels show whether the residuals relate to `W1` differently in each arm: a smoothed curve that bends in one panel but not the other means the outcome model misses the effect of `W1` in only one arm, which is the pattern that feeds into the treatment effect.
36. Line 634
    - Before: Poor outcome model performance in high-weight subgroups affects the causal estimate most.
    - After: The causal estimate suffers most when the outcome model fits poorly in subgroups that carry large weights.
37. Line 663
    - Before: When the predictions swing across folds, so that $\hat{\bar{Q}}_{-k}(A_i, W_i)$ for a fixed observation $i$ changes appreciably with $k$, the outcome model is sensitive to the specific training sample, a form of instability that can degrade the causal estimator.
    - After: When the prediction for a fixed observation $i$ changes appreciably with the folds the model was trained on, the outcome model is sensitive to the specific training sample, a form of instability that can degrade the causal estimator.
38. Line 669
    - Before: The treatment mechanism $g(A \mid W) = P(A \mid W)$ enters IPTW through the inverse probability weights, TMLE through the clever covariate, and AIPW through the augmentation term.
    - After: The treatment mechanism $g(A \mid W) = P(A \mid W)$ enters IPTW through the inverse probability weights, TMLE through the clever covariate, and AIPW through the weights on the outcome residuals.
39. Line 775
    - Before: Several are available.
    - After: (deleted)
40. Line 777
    - Before: The maximum absolute SMD across all covariates gives a worst-case measure: if it falls below the threshold, so does every individual SMD. The average absolute SMD gives a central-tendency measure. The post-weighting C-statistic (the area under the receiver operating characteristic curve for predicting treatment from covariates in the weighted sample) gives a global measure of residual imbalance.
    - After: The maximum absolute SMD across all covariates is a worst-case measure (if it falls below the threshold, so does every individual SMD), and the average absolute SMD is a measure of central tendency. The post-weighting C-statistic summarizes residual imbalance across all covariates at once. It is the area under the receiver operating characteristic curve for predicting treatment from the covariates in the weighted sample.
41. Line 801
    - Before: A simpler propensity score model that gives up some predictive accuracy may produce more stable weights, though if the true treatment mechanism has interactions or nonlinearities the simpler model does not capture, it leaves those terms imbalanced. The simpler model pulls the propensity scores toward the center of the distribution, trading some confounding control for lower weight variability.
    - After: A simpler treatment model may give up some predictive accuracy and produce more stable weights, because it pulls the propensity scores toward the center of their distribution. However, if the true treatment mechanism has interactions or nonlinearities that the simpler model does not capture, those terms stay imbalanced, so the model trades some confounding control for lower weight variability.
42. Line 829
    - Before: Only one of those readings matters for diagnostics: the weighted residual grows without bound as $g_0$ approaches zero, so when a diagnostic finds a few observations dominating the influence curve, the propensity score is where to look first.
    - After: Of the three, only the weighted residual matters for diagnostics. It grows without bound as $g_0$ approaches zero, so when a few observations dominate the estimated EIF, look first at their propensity scores.
43. Line 837
    - Before: The estimator's bias is thus a product of the errors in both nuisance functions, a second-order term that vanishes faster than either individual error, provided both are estimated at rates faster than $n^{-1/4}$. This rate condition is the usual sufficient condition for the doubly robust estimator to achieve $\sqrt{n}$-consistency when machine learning estimates both nuisance functions.
    - After: The estimator's bias is therefore a product of the errors in the two nuisance functions, a second-order term that vanishes faster than either error alone. When machine learning estimates both nuisance functions, the usual sufficient condition for the doubly robust estimator to be $\sqrt{n}$-consistent is that each is estimated at a rate faster than $n^{-1/4}$.
44. Line 845
    - Before: The informative number is the mean at the plug-in, which equals the size of the one-step correction. Compare its magnitude with the standard error: if $|P_n \hat{D}| / \text{SE}(\hat{\psi})$ is large (above 0.5, say), the initial outcome regression was noticeably biased along the EIF direction, and the correction is carrying much of the final estimate.
    - After: The informative number is the mean at the plug-in, which is the one-step correction itself. If that correction divided by $\text{SE}(\hat{\psi})$ is large in absolute value (above 0.5, say), the initial outcome regression was noticeably biased along the EIF direction, and the correction is carrying much of the final estimate.
45. Line 878
    - Before: The two numbers make a useful cross-check. The TMLE mean should be zero. If it is not, suspect the targeting step. The mean at the plug-in shows how much bias correction both estimators are doing.
    - After: The TMLE mean should be zero, and if it is not, suspect the targeting step. The AIPW mean at the plug-in is the size of the one-step correction.
46. Line 963
    - Before: Three things about that single regression can be examined, and each one answers a different question.
    - After: We check the size of $\epsilon$, whether the regression converged, and how far the targeting step moved the estimate.
47. Line 969
    - Before: The gap between the initial plug-in estimate $\hat{\psi}^0 = n^{-1}\sum_i (\hat{\bar{Q}}^0(1, W_i) - \hat{\bar{Q}}^0(0, W_i))$ and the targeted estimate $\hat{\psi}^* = n^{-1}\sum_i (\hat{\bar{Q}}^*(1, W_i) - \hat{\bar{Q}}^*(0, W_i))$ measures what the targeting step accomplished. A large gap means the initial estimate was substantially biased and the targeting step is making an important correction.
    - After: The targeting step moves the estimate from the initial plug-in value, $\hat{\psi}^0 = n^{-1}\sum_i (\hat{\bar{Q}}^0(1, W_i) - \hat{\bar{Q}}^0(0, W_i))$, to the targeted value, $\hat{\psi}^* = n^{-1}\sum_i (\hat{\bar{Q}}^*(1, W_i) - \hat{\bar{Q}}^*(0, W_i))$, and the difference between the two is the targeting correction. A large correction means the initial estimate was substantially biased.
48. Line 1005
    - Before: Its diagnostics include the sequence of selected targeting steps, the cross-validated risk at each step, and the comparison with standard TMLE. When C-TMLE and standard TMLE produce substantially different estimates, standard TMLE may be pulled by observations in low-support regions, and the adaptive approach may serve better.
    - After: Its diagnostics include the order in which covariates entered the propensity score model, the cross-validated risk after each addition, and the comparison with standard TMLE. When C-TMLE and standard TMLE produce substantially different estimates, standard TMLE may be pulled by observations in low-support regions, and C-TMLE may serve better.
49. Line 1009
    - Before: AIPW and TMLE are both doubly robust estimators that target the same statistical estimand, but they differ in important ways that affect their diagnostic profiles and failure modes.
    - After: AIPW and TMLE are both doubly robust and target the same statistical estimand, but AIPW adds its correction to the plug-in estimate while TMLE builds the correction into the outcome regression, and that difference shapes how each one fails.
50. Line 1019
    - Before: This substitution property is a built-in safeguard against extreme estimates.
    - After: (deleted)
51. Line 1021
    - Before: These differences carry practical consequences for diagnostics. An AIPW estimate outside the parameter space is a definite signal of instability. Either prefer TMLE, which respects the bounds, or find the source of the instability.
    - After: An AIPW estimate outside the parameter space is a definite signal of instability, and the response is either to prefer TMLE, which respects the bounds, or to find the source of the instability.
52. Line 1021
    - Before: If they disagree, the difference traces to the targeting procedure (TMLE solves the EIF equation by fluctuating the outcome regression, AIPW applies a single linear correction) and to the bounding behavior (TMLE constrains the outcome regression to the parameter space).
    - After: If they disagree, the cause is one of the two differences above: TMLE solves the EIF equation by fluctuating the outcome regression where AIPW adds a single linear correction, and TMLE keeps the outcome regression inside the parameter space where AIPW does not.
53. Line 1066
    - Before: Estimator performance diagnostics ask whether the finite-sample behavior matches the asymptotic theory, whether the variance estimates and confidence intervals can be trusted, and whether alternative estimation strategies would tell a different story.
    - After: Estimator performance diagnostics ask whether the finite-sample behavior matches the asymptotic theory, whether the variance estimates and confidence intervals can be trusted, and whether alternative estimation strategies would give a different answer.
54. Line 1078
    - Before: Nominal 95\% coverage should land near 0.95.
    - After: For nominal 95\% intervals, the empirical coverage should be close to 0.95.
55. Line 1080
    - Before: The average confidence interval width, the mean width across simulations, becomes a diagnostic for variance estimation once it is held up against the empirical standard deviation of the estimates. If the average width is substantially narrower than $2 \times 1.96 \times \text{SD}(\hat{\psi})$, the variance is underestimated.
    - After: The fourth statistic, the mean width of the confidence intervals, checks the variance estimate when it is compared with the empirical standard deviation of the estimates. If the mean width is substantially narrower than $2 \times 1.96 \times \text{SD}(\hat{\psi})$, the variance is underestimated.
56. Line 1137
    - Before: A near-positivity test sets the treatment mechanism to produce propensity scores near the boundaries (e.g., $P(A=1 \mid W) \in [0.02, 0.98]$), then asks how much the bias, RMSE, and coverage degrade relative to a well-separated DGP.
    - After: A positivity stress test sets the treatment mechanism to produce propensity scores near the boundaries (e.g., $P(A=1 \mid W) \in [0.02, 0.98]$), then asks how much the bias, RMSE, and coverage degrade relative to a DGP with good overlap.
57. Line 1141
    - Before: For binary outcomes with low event rates, the effective information about the treatment effect is limited, and the normal approximation may be poor. Simulations with event rates of 1\% to 5\% can reveal whether the confidence intervals have adequate coverage.
    - After: A rare-outcome test sets the event rate of a binary outcome at 1\% to 5\%, where the effective information about the treatment effect is limited and the normal approximation may be poor, then asks whether the confidence intervals have adequate coverage.
58. Line 1143
    - Before: (nothing; text added)
    - After: A small-sample test runs the simulation at $n = 50, 100, 200$ to locate the minimum sample size at which the estimator is reliable.
59. Line 1143
    - Before: Simulations at $n = 50, 100, 200$ can locate the minimum sample size at which the estimator is reliable.
    - After: (deleted)
60. Line 1147
    - Before: The nonparametric bootstrap gives an independent read on the estimator's variability, one you can hold up against the influence-function-based variance estimate.
    - After: The nonparametric bootstrap gives a second estimate of the estimator's variability, which you can compare with the influence-function-based variance estimate.
61. Line 1151
    - Before: Comparing the bootstrap standard error with the influence-function-based standard error $\hat{\sigma}/\sqrt{n}$ checks the variance estimate.
    - After: To check the variance estimate, compare the bootstrap standard error with the influence-function-based standard error $\hat{\sigma}/\sqrt{n}$.
62. Line 1151
    - Before: That can happen when the influence curve distribution is heavy-tailed, when the sample size is small, or when the nuisance functions are estimated with high variability.
    - After: That can happen when the estimated influence function has a heavy-tailed distribution, when the sample size is small, or when the nuisance functions are estimated with high variability.
63. Line 1153
    - Before: The shape of the bootstrap distribution $\{\hat{\psi}^{(b)}\}_{b=1}^{B}$ then says whether the normal approximation is credible: it should be approximately normal if the asymptotic theory is a good guide to finite-sample behavior.
    - After: The shape of the bootstrap distribution $\{\hat{\psi}^{(b)}\}_{b=1}^{B}$ shows whether the normal approximation is credible: if the asymptotic theory is a good guide to finite-sample behavior, the bootstrap estimates should be approximately normally distributed.
64. Line 1155
    - Before: The bootstrap intervals themselves can be set beside the Wald-type interval.
    - After: The bootstrap intervals themselves can be compared with the Wald-type interval.
65. Line 1207
    - Before: So the bootstrap works best as a diagnostic tool, checking the plausibility of influence-function-based inference, rather than as the primary inference method. When the two approaches agree, the influence-function-based inference is likely reliable. When they disagree, investigate the source instead of defaulting to the bootstrap.
    - After: So the bootstrap works best as a diagnostic that checks the plausibility of influence-function-based inference, not as the primary inference method. When the bootstrap and the influence-function-based results disagree, investigate the source instead of defaulting to the bootstrap.
66. Line 1217
    - Before: The skewness and excess kurtosis of the influence curve distribution put numbers on the same features.
    - After: The skewness and kurtosis of the influence curve distribution quantify what the Q-Q plot shows.
67. Line 1217
    - Before: The code below reports raw kurtosis from `moments::kurtosis`, which centers the normal at 3.
    - After: The code below reports raw kurtosis from `moments::kurtosis`, so compare its output with 3.
68. Line 1260
    - Before: And when a small number of extreme observations tied to near-positivity violations drive the non-normality, truncation or estimand redefinition (@sec-adaptation) can address the root cause.
    - After: And when a small number of extreme observations tied to practical positivity violations drive the non-normality, truncation or estimand redefinition (@sec-adaptation) can address the root cause.
69. Line 1266
    - Before: The `tmle` package cross-validates only the initial outcome model by default (`cvQinit = TRUE`) and fits the propensity score on the full data.
    - After: (deleted)
70. Line 1266
    - Before: CV-TMLE fixes this with cross-fitting: split the data into $V$ folds, estimate nuisance functions on each training fold, and target using the validation fold predictions.
    - After: CV-TMLE fixes the overfitting with cross-fitting: split the data into $V$ folds, estimate nuisance functions on each training fold, and target using the validation fold predictions.
71. Line 1266
    - Before: (nothing; text added)
    - After: By default, the `tmle` package cross-validates only the initial outcome regression (`cvQinit = TRUE`) and fits the propensity score on the full data.
72. Line 1299
    - Before: The standard influence-function-based variance estimator $\hat{\sigma}^2/n$ can run anticonservative in small samples, because it ignores the variability in the nuisance function estimates.
    - After: The standard influence-function-based variance estimator $\hat{\sigma}^2/n$ can be too small in small samples, because it ignores the variability in the nuisance function estimates.
73. Line 1307
    - Before: The logic is plain: if TMLE, AIPW, IPTW, and g-computation all land in the same place, the result is less likely to be an artifact of a particular estimation strategy.
    - After: If TMLE, AIPW, IPTW, and g-computation all give similar estimates, the result is less likely to be an artifact of a particular estimation strategy.
74. Line 1357
    - Before: The pattern of agreement and disagreement among estimators is diagnostically informative in specific ways.
    - After: (deleted)
75. Line 1361
    - Before: Agreement among all of them is the strongest evidence available from a single dataset that the result is robust to the choice of estimation strategy.
    - After: When all four estimators agree, that is the strongest evidence available from a single dataset that the result is robust to the choice of estimation strategy.
76. Line 1363
    - Before: Disagreement among all of them is the most worrying pattern. The data carry too little information to pin down the causal parameter, and small changes in the estimation approach produce large changes in the estimate.
    - After: When all four estimators disagree, which is the most worrying pattern, the data carry too little information to pin down the causal parameter, and small changes in the estimation strategy produce large changes in the estimate.
77. Line 1368
    - Before: Multiple testing, taken up last, is a separate problem that reaches the same intervals.
    - After: Multiple testing, taken up last, is a separate problem that affects the same intervals.
78. Line 1372
    - Before: Near-positivity violations give the influence curve a heavy right tail, from the observations with large $1/g$ terms, so the sum $n^{-1/2}\sum_i D(O_i)$ may not be well approximated by a normal distribution even for moderate $n$.
    - After: Practical positivity violations give the influence curve a heavy right tail, from the observations with large $1/g$ terms, so the sum $n^{-1/2}\sum_i D(O_i)$ may not be well approximated by a normal distribution even for moderate $n$.
79. Line 1387
    - Before: Longitudinal causal inference, the effect of a time-varying treatment strategy on an outcome measured at the end of follow-up, brings diagnostic challenges that go qualitatively beyond the point-treatment case.
    - After: When the question is the effect of a time-varying treatment strategy on an outcome measured at the end of follow-up, the diagnostic challenges go qualitatively beyond those of the point-treatment case.
80. Line 1387
    - Before: So diagnostics apply at each time point individually and then aggregate across the whole time horizon.
    - After: So you run each diagnostic at every time point and then summarize it across all time points.
81. Line 1440
    - Before: That threatens only regimes that ask people to switch.
    - After: This persistence threatens positivity only for regimes that ask people to switch treatment.
82. Line 1440
    - Before: Identify the time point at which the violations become problematic, and weigh whether to restrict the analysis to a shorter horizon or to switch to an alternative estimand such as a modified treatment policy.
    - After: Identify the time point at which the violations become problematic, and weigh whether to restrict the analysis to a shorter horizon or to change the estimand, for example to a modified treatment policy.
83. Line 1450
    - Before: The multiplicative structure of cumulative weights has a direct consequence: even moderate variability in the time-specific weights can blow up into extreme cumulative weights. If the per-period weights have a coefficient of variation of $c$, the cumulative weight over $T$ periods has a coefficient of variation that grows roughly exponentially in $T$. A longitudinal study with 10 time points and modest per-period variability can therefore produce cumulative weights that range over several orders of magnitude, with a few individuals carrying weights thousands of times larger than the average.
    - After: Because the cumulative weight is a product, even moderate variability in the time-specific weights can produce extreme cumulative weights. For a fixed coefficient of variation in the time-specific weights, the coefficient of variation of the cumulative weight grows roughly exponentially in the number of time points. A longitudinal study with 10 time points and modest time-specific variability can therefore produce cumulative weights that range over several orders of magnitude, with a few individuals carrying weights thousands of times larger than the average.
84. Line 1498
    - Before: When cumulative weights are extreme, find out where the extremity comes from.
    - After: When cumulative weights are extreme, find out which time points make them so. To do so, plot each time point's contribution to the cumulative weight, for example the log-weight at each time point for the individuals with the most extreme cumulative weights.
85. Line 1498
    - Before: Plotting the time-specific contribution to the cumulative weight, say the log-weight at each time point for the individuals with the most extreme cumulative weights, shows the source.
    - After: (deleted)
86. Line 1510
    - Before: The mean of the stabilized weights across individuals should be approximately 1 when both the numerator and the denominator models are correctly specified. Departure from 1 points to the denominator model or to near-positivity violations, not to the numerator: when the denominator model is correct and positivity holds, the expected mean is 1 whatever numerator model is used.
    - After: The mean of the stabilized weights across individuals should be approximately 1 when the denominator model is correctly specified and positivity holds. Departure from 1 points to the denominator model or to practical positivity violations, not to the numerator, because the expected mean is 1 whatever numerator model is used.
87. Line 1536
    - Before: A stronger property, sequential double robustness, holds when the estimator stays consistent as long as, at each time point, either the outcome regression or the treatment mechanism is consistently estimated. That property belongs to sequentially doubly robust estimators such as `lmtp_sdr()` [@diaz2021lmtp], not to standard L-TMLE.
    - After: Sequential double robustness is a stronger property: the estimator stays consistent whenever, at each time point, either the outcome regression or the treatment mechanism is consistently estimated. Standard L-TMLE does not have it, and estimators such as `lmtp_sdr()` [@diaz2021lmtp] do.
88. Line 1538
    - Before: Diagnostics for L-TMLE must therefore be applied at each time point in the sequential procedure.
    - After: Because the targeting runs backward through the time points, apply the L-TMLE diagnostics at each one.
89. Line 1540
    - Before: A pattern of increasing $|\epsilon_t|$ at later time points suggests that the initial outcome regression is becoming less accurate as the prediction horizon grows, which is expected but should be monitored.
    - After: A large $|\epsilon_t|$ at one time point means the initial outcome regression there needed a large correction. Compare the values across time points to see where the initial fit is weakest.
90. Line 1554
    - Before: (nothing; text added)
    - After:   a_nodes <- grep("^A_", names(dat_wide), value = TRUE)
91. Line 1560
    - Before: abar = list(treatment = rep(1, T), control = rep(0, T)),
    - After: abar = list(treatment = rep(1, length(a_nodes)), control = rep(0, length(a_nodes))),
92. Line 1580
    - Before: One practical wrinkle in L-TMLE diagnostics is that the sequential procedure lets errors propagate: a poor outcome regression at time $t$ produces biased pseudo-outcomes at time $t-1$, which then distort the targeting step at $t-1$. This propagation is not unique to L-TMLE (it afflicts every longitudinal estimator), but it makes time-point-by-time-point diagnostics essential.
    - After: In every longitudinal estimator, errors at one time point carry into the others. In L-TMLE they travel backward: a poor outcome regression at time $t$ produces biased pseudo-outcomes at time $t-1$, which then distort the targeting step at $t-1$. This is why the diagnostics are essential at every time point.
93. Line 1584
    - Before: Modified treatment policies and stochastic interventions ease many of the positivity problems that arise in longitudinal settings, by defining interventions that respect the natural support of the treatment mechanism.
    - After: Modified treatment policies and stochastic interventions ease many of the positivity problems that arise in longitudinal settings, because they assign only treatment values within the support of the natural treatment distribution.
94. Line 1584
    - Before: For instance, $d_t(A_t, H_t) = A_t - \delta$ cuts a continuous exposure by a fixed amount $\delta$ at each time point. Because the intervention is defined relative to the observed treatment, it can be chosen to stay within the support of the treatment distribution, which sidesteps the structural positivity violations that static interventions can cause.
    - After: For instance, $d_t(A_t, \bar{H}_t) = A_t - \delta$ cuts a continuous exposure by a fixed amount $\delta$ at each time point. Because the intervention is a function of the natural treatment value, you can choose it so that the shifted value stays within the support of the natural treatment distribution, which avoids the structural positivity violations that static interventions can cause.
95. Line 1586
    - Before: The `lmtp` package implements estimation for MTPs and stochastic interventions in longitudinal settings. For MTPs with continuous treatments, the central nuisance quantity is the density ratio $r_t = g_t(d_t(A_t, H_t) \mid H_t) / g_t(A_t \mid H_t)$, which stands in for the inverse probability weight used with binary treatments. Diagnostics for MTP estimation therefore center on the quality of the density ratio estimates rather than on propensity scores and inverse probability weights.
    - After: The `lmtp` package estimates the effects of MTPs and stochastic interventions in longitudinal settings. For MTPs with continuous treatments, the central nuisance quantity is the density ratio $r_t = g_t(d_t(A_t, \bar{H}_t) \mid \bar{H}_t) / g_t(A_t \mid \bar{H}_t)$, which stands in for the inverse probability weight used with binary treatments. For an MTP you therefore check the estimated density ratios, not propensity scores and inverse probability weights.
96. Line 1588
    - Before: Verify first that the shifted treatment value $d_t(A_t, H_t)$ lies within the support of the observed treatment distribution at each time point.
    - After: Verify first that the shifted treatment value $d_t(A_t, \bar{H}_t)$ lies within the support of the observed treatment distribution at each time point.
97. Line 1592
    - Before: For continuous exposures, the propensity score is replaced by the conditional density $g_t(a_t \mid H_t)$, which is harder to estimate than a probability from a binary regression, particularly in the tails of the distribution.
    - After: For continuous treatments, the conditional density $g_t(a_t \mid \bar{H}_t)$ is harder to estimate than a probability from a binary regression, particularly in the tails of the distribution.
98. Line 1638
    - Before: When reviewing a TMLE analysis, your own or someone else's, here is a practical priority order:
    - After: When you review a TMLE analysis, your own or someone else's, run these checks in this order:
99. Line 1641
    - Before: If it is less than half the arm's size, a few large weights dominate, often because of near-positivity violations.
    - After: If it is less than half the arm's size, a few large weights dominate, often because of practical positivity violations.
100. Line 1652
    - Before: See the [Running Case Study](00-case-study.qmd) for the full data description [@vanderwal2011ipw]. Here we apply the weight diagnostics from this chapter to the cohort of patients starting highly active antiretroviral therapy (HAART), picking up the positivity concerns identified in @sec-positivity-overlap. The propensity score model uses baseline confounders (`age`, `sex`, `cd4_sqrt_baseline`) to predict HAART initiation (`ever_haart`), and we construct stabilized weights to see how much the near-positivity violations in the low-CD4 region affect the IPTW analysis.
    - After: Here we apply the weight diagnostics from this chapter to the running example, a cohort in which some patients start highly active antiretroviral therapy (HAART) during follow-up and others never do (the [Running Case Study](00-case-study.qmd) describes the data in full [@vanderwal2011ipw]), and we return to the positivity concerns identified in @sec-positivity-overlap. The propensity score model uses baseline confounders (`age`, `sex`, `cd4_sqrt_baseline`) to predict HAART initiation (`ever_haart`), and we construct stabilized weights to see how much the practical positivity violations in the low-CD4 region affect the IPTW analysis.
101. Line 1701
    - Before: When the ESS drops well below the actual sample size in one group, a few high-weight observations are driving the estimate, and a truncation sensitivity analysis (varying the weight cap and checking estimate stability) is warranted. The full longitudinal analysis using `haartdat` makes these diagnostics more involved: propensity scores for `haartind` must be estimated at each 100-day interval, and the cumulative product of inverse-probability weights across time points can amplify the instability further.
    - After: When the effective sample size in a group drops well below the number of patients in it, a few observations with large weights are driving the estimate, and a truncation sensitivity analysis is warranted (vary the truncation level and check whether the estimate stays stable). In the full longitudinal analysis of `haartdat`, these diagnostics take more work, because you must estimate a propensity score for `haartind` at each 100-day interval, and the cumulative product of the inverse-probability weights across time points can amplify any instability in the weights at a single time point.
102. Line 1722
    - Before: When the same analytic pipeline, with the same adjustment set and the same estimation method, detects a non-null effect on the negative control outcome, the most likely explanation is residual confounding that also biases the primary treatment-outcome estimate.
    - After: When the pipeline used for the primary analysis, with its adjustment set and estimation method unchanged, detects a non-null effect on the negative control outcome, the most likely explanation is unmeasured confounding that also biases the estimate for the primary outcome.
103. Line 1740
    - Before: An interval that excludes zero on a negative control outcome is evidence of residual bias. Since the treatment should not affect this outcome, the non-null estimate suggests that unmeasured confounding (or some other bias) is present in your analysis.
    - After: Because the treatment should not affect this outcome, an interval that excludes zero is evidence that unmeasured confounding (or some other bias) is present in your analysis.
104. Line 1740
    - Before: This finding should temper your confidence in the primary result and be prominently reported.
    - After: Report this finding prominently, and let it temper your confidence in the primary result.
105. Line 1749
    - Before: - Gruber S, van der Laan MJ (2010). An application of collaborative targeted maximum likelihood estimation in causal inference and genomics. *International Journal of Biostatistics* 6(1):Article 18.
    - After: - @gruber2010 on an application of collaborative TMLE in causal inference and genomics.
106. Line 1751
    - Before: - Tchetgen Tchetgen E (2014). The control outcome calibration approach for causal inference with unobserved confounding. *American Journal of Epidemiology* 179(5):633-640.
    - After: - @tchetgentchetgen2013 on the control outcome calibration approach for causal inference with unobserved confounding.
107. Line 1762
    - Before: This example walks through the main diagnostic checks for a TMLE analysis: positivity assessment through propensity score overlap and clever covariate summaries, effective sample size computation, truncation sensitivity, influence curve inspection, and E-value computation.
    - After: The code below simulates data with a practical positivity violation and runs the main diagnostic checks for a TMLE analysis. It summarizes the propensity scores, computes the effective sample size, summarizes the clever covariate, inspects the influence curve, refits the TMLE across truncation bounds, and computes an E-value.
108. Line 1855
    - Before: A diagnostic that fails leaves a question: how much does it matter? @sec-sensitivity-analysis answers it, with E-values, quantitative bias analysis, and the decision of when to change the estimand instead of defending the estimate. @sec-missing-data adds the diagnostics for the missing and mismeasured data that the checks here keep turning up. @sec-clean-room then moves the whole sequence to before the analysis rather than after it, by locking the plan while the outcome is still masked.
    - After: When a diagnostic fails, you need to know how much the failure matters for the estimate. E-values and quantitative bias analysis address this in @sec-sensitivity-analysis, which also covers when to change the estimand instead of defending the estimate. The checks in this chapter repeatedly reveal missing and mismeasured data, and @sec-missing-data adds diagnostics for both.

## Sensitivity analysis and estimand adaptation (`03-05b-sensitivity-analysis.qmd`)

1. Line 12
    - Before: Sensitivity analysis quantifies how much it would have to be wrong to change your conclusion, and that is the number a reviewer actually wants.
    - After: Sensitivity analysis quantifies how far an assumption would have to fail before your conclusion changes, and a reviewer wants that number.
2. Line 12
    - Before: Changing the estimand is the better move when the data cannot support the question (thin overlap, say), not when a confounder is missing.
    - After: Change the estimand when the data cannot support the question (thin overlap, say), not when a confounder is missing.
3. Line 17
    - Before: Exchangeability is not testable. Neither is the absence of informative missingness, nor the claim that the measured covariates capture every common cause. What can be done instead is to ask how far from true an assumption would have to be before the conclusion flips, and to say what the analysis will do when the answer is "not very far".
    - After: Exchangeability, the claim that the measured covariates capture every common cause of treatment and outcome, is not testable. Neither is the absence of informative missingness. Because these assumptions cannot be tested, we ask how far from true each would have to be before the conclusion flips, and we say what the analysis will do when the answer is "not very far".
4. Line 33
    - Before: The question it asks is short: how strong would unmeasured confounding need to be to explain away the observed effect, or to change the conclusion in a meaningful way?
    - After: It asks how strong unmeasured confounding would need to be to explain away the observed effect, or to change the conclusion in a meaningful way.
5. Line 35
    - Before: The E-value, introduced by VanderWeele and Ding [@vanderweele2017evalue], summarizes how strong an unmeasured confounder would have to be to explain away an observed effect. It is the minimum strength of association, on the risk ratio scale, that a confounder $U$ would need with both the treatment $A$ and the outcome $Y$, conditional on the measured covariates $W$, to fully explain away the observed treatment-outcome association.
    - After: The E-value, introduced by VanderWeele and Ding [@vanderweele2017evalue], is the minimum strength of association, on the risk ratio scale, that a confounder $U$ would need with both the treatment $A$ and the outcome $Y$, conditional on the measured covariates $W$, to fully explain away the observed treatment-outcome association.
6. Line 41
    - Before: That second E-value says how strong a confounder would have to be to move the whole interval across the null, which is a larger demand than moving the point estimate alone.
    - After: That second E-value says how strong a confounder would have to be to move the interval far enough to include the null. Because that limit is nearer the null than the point estimate, its E-value is the smaller of the two.
7. Line 43
    - Before: E-values come with limitations the analyst should state plainly.
    - After: E-values come with limitations you should state plainly.
8. Line 47
    - Before: The analyst fixes a set of bias parameters, typically the prevalence of the unmeasured confounder $U$ in the exposed and unexposed groups together with the association between $U$ and the outcome, then computes the bias-adjusted estimate under each combination of values.
    - After: You fix a set of bias parameters, typically the prevalence of the unmeasured confounder $U$ among treated and untreated patients together with the association between $U$ and the outcome. For each combination of values, you then compute the bias-corrected estimate.
9. Line 56
    - Before: A confidence interval that excludes zero tells you the estimate is unlikely to be due to chance, *given that the identification assumptions hold*. Sensitivity analysis asks the other question: how badly would those assumptions need to be violated to change the conclusion?
    - After: A confidence interval that excludes zero tells you the association is unlikely to be due to chance. It supports a causal conclusion only if the identification assumptions hold, and the interval says nothing about whether they do. That causal uncertainty is what sensitivity analysis examines.
10. Line 142
    - Before: Quantitative bias analysis asks a different question of the same cohort: if frailty has a particular strength, what does the estimate become once the implied bias is removed? To work through it, suppose frailty is the unmeasured confounder, treated here as binary (frail or not) although the simulation draws it as a continuous score. For illustration, we hypothesize that frailty is 15 percentage points more common among treated than untreated patients ($p_1 - p_0 = 0.15$) and that frailty raises the risk of the outcome by 8 percentage points ($\gamma = 0.08$).
    - After: Quantitative bias analysis asks a different question of the same cohort: if the unmeasured confounder has a particular strength, what does the estimate become once the implied bias is removed? To work through that question, suppose the unmeasured confounder is frailty, treated here as binary (frail or not) although the simulation draws it as a continuous score. For illustration, we hypothesize that frailty is 15 percentage points more common among treated than untreated patients (a prevalence difference of 0.15, `delta_p_sa` in the code) and that frailty raises the risk of the outcome by 8 percentage points ($\gamma = 0.08$).
11. Line 158
    - Before: The exact confounder parameters are unknown, so vary them over a plausible range to trace out a full sensitivity surface:
    - After: The bias parameters are unknown, so vary them over a plausible range to trace out a full sensitivity surface:
12. Line 187
    - Before: The red contour line in @fig-bias-contour shows combinations of confounder strength that would reduce the corrected ATE to zero. If most plausible combinations fall below and to the left of this line, the finding is reasonably robust.
    - After: The red contour line in @fig-bias-contour marks the pairs of bias parameters at which the bias-corrected ATE is zero. If most of the pairs you consider plausible fall below and to the left of this line, the finding is reasonably robust.
13. Line 189
    - Before: Unmeasured confounding is not the only assumption worth stressing. Positivity is the one identifying assumption the data can check, but the usual response to a positivity problem, truncating extreme propensity scores, is a choice the analyst makes, and the estimate can depend on where the threshold is set.
    - After: Exchangeability is not the only assumption a sensitivity analysis can vary. Positivity is the one identifying assumption the data can check, but the usual response to a positivity problem, truncating extreme propensity scores, is a choice you make, and the estimate can depend on where the threshold is set.
14. Line 220
    - Before: The table and the figure answer that question for this cohort.
    - After: The table and @fig-truncation-sens show how the IPTW estimate changes as the truncation threshold moves.
15. Line 222
    - Before: Negative controls address a third question: does the analysis recover a null where a null is known in advance? A negative control outcome is one that treatment cannot causally affect, so an estimate meaningfully different from zero on that outcome is evidence of residual bias rather than of a real effect.
    - After: Negative controls ask whether the analysis recovers a null where a null is known in advance. A negative control outcome is one that treatment cannot causally affect, so an estimate meaningfully different from zero on that outcome is evidence of residual bias, such as unmeasured confounding, rather than of a real effect.
16. Line 245
    - Before: A substantially non-null result on the negative control outcome is empirical evidence of residual bias, such as unmeasured confounding. The reverse does not hold: here the estimate is close to zero even though frailty confounds this cohort by design, so a near-null negative control is weak evidence that confounding is controlled.
    - After: An estimate near zero on the negative control outcome does not show that confounding is absent. Here the estimate is close to zero even though frailty confounds this cohort by design, so a near-null negative control is weak evidence that confounding is controlled.
17. Line 247
    - Before: Missing data and measurement error are two further threats that sit alongside unmeasured confounding, and an analysis that ignores them can be precise and still wrong.
    - After: Measurement error and missing data are two further threats that sit alongside unmeasured confounding, and an analysis that ignores them can be precise and still wrong.
18. Line 253
    - Before: Missing data is the second threat. A complete-case analysis that drops patients with a missing covariate or outcome is unbiased when the probability of being complete does not depend on the outcome given the variables in the analysis model, a narrower condition than it sounds.
    - After: For missing data, a complete-case analysis that drops patients with a missing covariate or outcome is unbiased when the probability of being complete does not depend on the outcome given the variables in the analysis model. That condition is narrower than most papers that use complete-case analysis acknowledge.
19. Line 271
    - Before: This is the E-value's bounding factor put to a different use.
    - After: This formula is the bounding factor behind the E-value (@sec-unmeasured-sensitivity).
20. Line 271
    - Before: For each pair of sensitivity parameters $(\gamma_A, \gamma_Y)$ describing the strength of $U$'s association with treatment and outcome, compute the bias-adjusted bound $\hat{\psi}_{\text{adj}}(\gamma_A, \gamma_Y) = \hat{\psi} - \text{Bias}_{\max}(\gamma_A, \gamma_Y)$, the smallest causal log risk ratio that confounding of that strength allows.
    - After: For each pair $(\gamma_A, \gamma_Y)$, subtract the maximum bias from the observed log risk ratio $\hat{\psi}$ to get the bias-adjusted bound $\hat{\psi}_{\text{adj}}(\gamma_A, \gamma_Y) = \hat{\psi} - \text{Bias}_{\max}(\gamma_A, \gamma_Y)$, the smallest causal log risk ratio that confounding of that strength allows.
21. Line 313
    - Before: When the identification assumptions are known to fail, or when the analyst is unwilling to assume they hold, partial identification gives an alternative: bounds on the causal effect under minimal assumptions.
    - After: When the identification assumptions are known to fail, or when you are unwilling to assume they hold, partial identification gives an alternative: bounds on the causal effect under minimal assumptions.
22. Line 323
    - Before: The tradeoff between bound width and assumption strength runs through partial identification. Present bounds under several sets of assumptions, from the weakest (widest bounds) to the strongest (narrowest), so the reader can judge which assumptions they find credible and what conclusions follow.
    - After: Present bounds under several sets of assumptions, from the weakest (widest bounds) to the strongest (narrowest), so your readers can judge which assumptions they find credible and what conclusions follow.
23. Line 357
    - Before: Diagnostics for selection bias start by asking how the study population was assembled.
    - After: To check for selection bias, start by asking how the study population was assembled.
24. Line 361
    - Before: Sensitivity analysis for outcome-dependent selection means modeling the relationship between the outcome and the selection probability, much as with sensitivity analysis for unmeasured confounding.
    - After: To assess sensitivity to outcome-dependent selection, model how the selection probability depends on the outcome, as the analyses above modeled how an unmeasured confounder relates to treatment and outcome.
25. Line 365
    - Before: This section promotes truncation sensitivity to a formal part of the sensitivity analysis framework, on par with sensitivity to unmeasured confounding.
    - After: This section promotes truncation sensitivity to a formal part of the sensitivity analysis framework and treats it on par with sensitivity to unmeasured confounding.
26. Line 367
    - Before: The reason for treating it as a formal sensitivity analysis is that the bias truncation introduces, described in @sec-truncation-tradeoff, is not a quantity the analyst can bound in advance.
    - After: We treat truncation sensitivity as a formal sensitivity analysis because you cannot bound in advance the bias that truncation introduces (@sec-truncation-tradeoff). Unmeasured confounding gets a sensitivity analysis rather than a caveat for the same reason, since its bias cannot be bounded in advance either.
27. Line 367
    - Before: That is the same reason unmeasured confounding gets a sensitivity analysis rather than a caveat.
    - After: (deleted)
28. Line 369
    - Before: A principled approach reports the full curve of estimates as a function of $\delta$ rather than a single estimate at a chosen threshold.
    - After: Report the full curve of estimates as a function of the truncation threshold $\delta$, not a single estimate at one chosen value of $\delta$.
29. Line 369
    - Before: The chunks from here to the end of the chapter are templates to adapt rather than code that runs on this chapter's cohort: they are written against a dataset called `dat`, whose covariates are named `W1`, `W2` and `W3` where covariates appear, and they are marked `eval: false` for that reason.
    - After: (deleted)
30. Line 369
    - Before: (nothing; text added)
    - After: This chunk and the later chunks marked `eval: false` are templates to adapt, not code that runs on this chapter's cohort. They are written against a dataset called `dat` with covariates named `W1`, `W2`, and `W3`.
31. Line 413
    - Before: The same analysis answers a sensitivity question as well: how much does the causal conclusion depend on the analyst's choice of machine learning algorithms for nuisance estimation?
    - After: The same analysis answers a sensitivity question as well: how much does the causal conclusion depend on your choice of machine learning algorithms for nuisance estimation?
32. Line 417
    - Before: If the estimate is insensitive to both, that is strong evidence the result is robust to the nuisance estimation choices. If it is sensitive to one or both, report the range of estimates and acknowledge the model dependence.
    - After: An estimate that is insensitive to both is strong evidence the result is robust to the nuisance estimation choices. When it is sensitive to one or both, report the range of estimates and acknowledge the model dependence.
33. Line 419
    - Before: The chunk below runs three TMLE fits on the simulated pharmacoepidemiology cohort built earlier in this chapter, one per library specification, and lays the estimates side by side:
    - After: The chunk below fits TMLE under three library specifications to the simulated pharmacoepidemiology cohort built earlier in this chapter, and prints one row of estimates per library. The three libraries in the chunk are smaller than the hierarchy above: `SL.glm` with `SL.mean`, then those plus `SL.glmnet`, `SL.earth`, and `SL.ranger`, then those plus `SL.glm.interaction`.
34. Line 431
    - Before: Aggressive (many flexible learners)
    - After: Standard plus SL.glm.interaction
35. Line 457
    - Before: Read down the three rows and compare the spread of the estimates with the width of any one interval. What matters is not the estimate under the library you would have chosen, but how far the estimate moves as the library changes.
    - After: Read down the three rows to see how far the estimate moves as the library changes, and compare that spread with the width of any one interval.
36. Line 461
    - Before: (nothing; text added)
    - After: @sec-unmeasured-sensitivity named two kinds of uncertainty, statistical and causal. This section says what each one covers and how to report them separately.
37. Line 465
    - Before: Causal uncertainty, by contrast, reflects the analyst's inability to verify the identification assumptions from observed data.
    - After: Causal uncertainty, by contrast, reflects your inability to verify the identification assumptions from observed data.
38. Line 467
    - Before: The distinction between the two matters for transparent reporting.
    - After: (deleted)
39. Line 467
    - Before: A sensitivity analysis showing that an unmeasured confounder with associations of magnitude 2.5 would explain the estimate away answers a different, complementary question.
    - After: A sensitivity analysis answers that second question, for example by showing that an unmeasured confounder with associations of magnitude 2.5 would explain the estimate away.
40. Line 481
    - Before: This separation protects the pre-specified analysis plan.
    - After: Keeping the outcomes out of the DGPs protects the pre-specified analysis plan.
41. Line 485
    - Before: The analyst fits a model for $P(A \mid W)$ using the observed treatment and covariate data.
    - After: Fit a model for $P(A \mid W)$ to the observed treatment and covariate data.
42. Line 487
    - Before: The second step is the one the observed outcomes have to stay out of. The analyst defines a family of outcome models $E[Y \mid A, W]$ that span the range of plausible relationships between the covariates, treatment, and outcome, informed by subject-matter knowledge and prior studies instead of by the observed outcomes.
    - After: The second step defines a family of outcome mechanisms $E[Y \mid A, W]$ without using the observed outcomes. Draw on subject-matter knowledge and prior studies so that the family spans the plausible relationships between the covariates, treatment, and outcome.
43. Line 489
    - Before: With a treatment model and a family of outcome models in hand, the third step runs the simulation and measures how the estimator performs. For each outcome model in the family, the analyst generates simulated outcomes using the observed covariates and treatments (or covariates and treatments drawn from the fitted treatment model), applies the planned estimator, and records the results.
    - After: With a treatment model and a family of outcome mechanisms in hand, the third step runs the simulation and measures how the estimator performs. For each outcome mechanism in the family, you generate simulated outcomes using the observed covariates and treatments (or covariates and treatments drawn from the fitted treatment model), apply the planned estimator, and record the results.
44. Line 572
    - Before: The row to read first is the one where coverage falls well below its nominal level. It says that for data of that shape the planned analysis would produce intervals too narrow to trust, which is worth knowing before any outcome is unmasked.
    - After: If coverage falls well below its nominal level in any scenario, the planned analysis would produce intervals too narrow to trust when the outcome follows that scenario's mechanism, and you learn this before any outcome is unmasked.
45. Line 576
    - Before: That means including DGPs where the outcome model is misspecified, where treatment effect heterogeneity is present, and where the covariate-outcome relationship is more complex than the Super Learner library can capture.
    - After: That means including DGPs in which the estimator's outcome regression is misspecified, DGPs with treatment effect heterogeneity, and DGPs where the covariate-outcome relationship is more complex than the Super Learner library can capture.
46. Line 578
    - Before: A useful way to build the family is to parameterize the outcome model in terms of features known to affect estimator performance: the degree of treatment effect heterogeneity, the complexity of the outcome surface, the signal-to-noise ratio, and the strength of confounding.
    - After: A useful way to build the family is to parameterize the outcome mechanism in terms of features known to affect estimator performance: the degree of treatment effect heterogeneity, the complexity of the outcome surface, the signal-to-noise ratio, and the strength of confounding.
47. Line 580
    - Before: If subject-matter experts have views on the likely outcome model complexity, translate those into specific DGP specifications.
    - After: If subject-matter experts have views on the likely complexity of the outcome mechanism, translate those into specific DGP specifications.
48. Line 584
    - Before: It modifies the treatment mechanism to produce progressively more extreme propensity scores while holding the outcome model fixed, so the only thing that changes across the runs is how much support the data give the causal contrast.
    - After: It modifies the treatment mechanism to produce progressively more extreme propensity scores while holding the outcome mechanism fixed, so the only thing that changes across the runs is how much support the data give the causal contrast.
49. Line 586
    - Before: The resulting performance curve shows how bias, root mean squared error, and coverage degrade as the violations intensify, and it marks the level at which the estimator becomes unreliable.
    - After: The resulting performance curve shows how bias and coverage degrade as the violations intensify, and it marks the level at which the estimator becomes unreliable.
50. Line 645
    - Before: They compute the sample size needed for a desired power at a specified significance level, usually from the formula $n = (z_{\alpha/2} + z_{\beta})^2 \sigma^2 / \delta^2$, where $\sigma^2$ is the variance of the estimator's influence curve (four times the outcome variance for a difference in means between two equal arms) and $\delta$ is the minimum detectable effect size.
    - After: They compute the sample size needed for a desired power at a specified significance level, usually from the formula $n = (z_{\alpha/2} + z_{\beta})^2 \sigma^2 / \Delta^2$, where $\sigma^2$ is the variance of the estimator's influence curve (four times the outcome variance for a difference in means between two equal arms) and $\Delta$ is the minimum detectable effect size.
51. Line 686
    - Before: Sometimes the diagnostics in the preceding sections show that the intended causal estimand is not credibly supported by the available data. Severe positivity violations, unstable nuisance function estimates, extreme influence curve values, or poor simulation performance all point to the same conclusion: the gap between the causal question and the statistical answer is too wide for the data to bridge reliably. When this happens, the analyst faces a choice: proceed with the original analysis and acknowledge its limitations, or modify the analysis to target an estimand the data can support. Taking the second path means being precise about what is being modified, because modifying the analysis can mean two very different things.
    - After: Sometimes the diagnostics in the preceding sections show that the available data do not credibly support the intended causal estimand. The signs are severe positivity violations, unstable nuisance function estimates, extreme influence curve values, or poor simulation performance. When this happens, you face a choice: proceed with the original analysis and acknowledge its limitations, or modify the analysis to target an estimand the data can support.
52. Line 734
    - Before: Reading down that output shows what is being exchanged: a narrower interval for a smaller population, and a different estimand on every line.
    - After: When you run the loop, each printed line reports the ATE for a different population, and as $\delta$ increases the interval narrows and fewer patients remain.
53. Line 742
    - Before: A modified treatment policy defines the intervention as a shift from the natural treatment value, such as $d(A, W) = A + \delta$ for a continuous exposure.
    - After: A modified treatment policy defines the intervention as a shift from the natural treatment value, such as $d(A, W) = A + \delta$ for a continuous exposure, where $\delta$ here is the size of the shift and not the truncation threshold.
54. Line 744
    - Before: For binary treatments, the stochastic analog changes the probability of treatment instead of fixing it: instead of "set $A = 1$," the intervention multiplies each person's odds of treatment by a factor $\delta$, an incremental propensity score intervention [@kennedy2019ipsi].
    - After: For binary treatments, the stochastic analog is the incremental propensity score intervention [@kennedy2019ipsi], which multiplies each person's odds of treatment by a fixed factor instead of setting $A = 1$ for everyone.
55. Line 773
    - Before: The analyst should report:
    - After: Report:
56. Line 781
    - Before: And it forces the analyst to articulate the link between the diagnostic findings and the adaptation, which is itself a form of quality control.
    - After: And it forces you to articulate the link between the diagnostic findings and the adaptation, which is itself a form of quality control.
57. Line 783
    - Before: When the adaptation is not pre-specified, the documentation must go further, and the analyst should acknowledge that the modification was data-driven and may affect how the results should be read.
    - After: When the adaptation was not pre-specified, report the five items above and state that the adaptation was data-driven and may affect how the results should be read.
58. Line 856
    - Before: A Super Learner coefficient table reports the cross-validated risk and the ensemble coefficient for each candidate learner in the library, separately for the outcome regression and the treatment mechanism.
    - After: A table of Super Learner weights reports, for each candidate learner in the library, its cross-validated risk and its weight, separately for the outcome regression and the treatment mechanism.
59. Line 862
    - Before: The function below assembles four of these displays, the propensity score overlap, the influence curve histogram, the weight distribution, and a normal quantile plot of the influence curve, into a single panel.
    - After: The function below draws four displays in a single panel: the propensity score overlap and the influence curve histogram described above, the distribution of the inverse probability weights, and a normal quantile plot of the influence curve.
60. Line 918
    - Before: Say how cross-fitting was handled: whether it was used and with how many folds, or whether the standard TMLE was applied.
    - After: Say whether cross-fitting or CV-TMLE was used, and with how many folds, or whether standard TMLE was applied.
61. Line 918
    - Before: If CV-TMLE was used, report the number of outer folds.
    - After: (deleted)
62. Line 926
    - Before: A recommended reporting structure follows.
    - After: (deleted)
63. Line 930
    - Before: For a quantitative bias analysis, report the distribution of bias-adjusted estimates under the assumed prior distributions on the bias parameters. A forest plot showing the original estimate, the median bias-adjusted estimate, and the 95\% interval of bias-adjusted estimates provides a visual summary.
    - After: For a quantitative bias analysis, report the distribution of bias-corrected estimates under the assumed prior distributions on the bias parameters. A forest plot showing the original estimate, the median bias-corrected estimate, and the 95\% interval of bias-corrected estimates provides a visual summary.
64. Line 932
    - Before: Report the negative control results with the same adjustment set and estimation procedure used for the primary analysis, whether the negative control is an outcome that treatment cannot affect or an exposure that cannot affect the primary outcome.
    - After: For a negative control outcome (one that treatment cannot affect) or a negative control exposure (one that cannot affect the primary outcome), estimate the effect with the same adjustment set and estimation procedure as the primary analysis, and report the result.
65. Line 936
    - Before: A forest plot or summary table that displays the point estimate and confidence interval under the primary analysis and each sensitivity analysis variant provides a compact and informative summary.
    - After: A forest plot or summary table does this compactly when it displays the point estimate and confidence interval under the primary analysis and under each sensitivity analysis.
66. Line 946
    - Before: This framing does several things at once. It reports the estimate with its interval, which keeps the statistical precision separate from the causal interpretation. It makes the identification assumptions explicit, so the reader knows what is being assumed. It cites specific diagnostic evidence instead of asserting the assumptions without support. It quantifies the finding's robustness through sensitivity analyses. And it names the single threat the analyst considers most concerning, instead of a generic disclaimer.
    - After: The template states the identification assumptions before the estimate, so the reader knows what is being assumed, and it reports the estimate with its interval, which keeps the statistical precision separate from the causal interpretation. It then cites specific diagnostic evidence instead of asserting the assumptions without support, quantifies the finding's robustness through sensitivity analyses, and names the single threat you consider most concerning, instead of a generic disclaimer.
67. Line 1022
    - Before: First, when several confounders are missing, the E-value describes their joint association, and several individually unremarkable confounders can add up to that strength.
    - After: First, the E-value describes the joint association of all the unmeasured confounders, and several individually unremarkable confounders can add up to that strength.
68. Line 1022
    - Before: Third, and most important, 3.4 is only reassuring relative to what is plausible in this setting.
    - After: Third, and most important, 3.4 is only reassuring relative to the strength of confounding that subject-matter knowledge makes plausible in this setting.
69. Line 1022
    - Before: An E-value is a scale, not a verdict, and it needs a subject-matter comparison to mean anything.
    - After: (deleted)
70. Line 1029
    - Before: Reporting it with a caveat transfers a solved problem to the reader.
    - After: Reporting the estimate with a caveat leaves that bias in place and leaves the reader to allow for it.
71. Line 1045
    - Before: @sec-missing-data comes next and adds the full treatment of the two threats this chapter only sketched: how missing data are handled by imputation or by missingness weighting, and how measurement error is probed with bias analysis. After it, @sec-clean-room turns the discipline of this chapter forward in time: lock the analysis plan, run every diagnostic and every estimand-feasibility check with the outcome masked, and record the decisions before anyone can see which way they push the result.
    - After: @sec-missing-data treats in full the two threats this chapter only sketched, missing data and measurement error. It shows how to handle missing data by imputation or by missingness weighting, and how to probe measurement error with bias analysis.

## Missing Data and Measurement Error (`03-15-missing-data-measurement-error.qmd`)

1. Line 21
    - Before: The measurement process is itself a response to the patient's state.
    - After: The measurement process (when visits happen and which tests are ordered at them, also called the visit process) is itself a response to the patient's state.
2. Line 23
    - Before: Three different problems produce gaps in a dataset, and the repair that fits one of them is wrong for the others (@tbl-three-gaps). This chapter takes up the third, missing data, together with its close relative: a value that was recorded, but recorded wrongly.
    - After: Three different problems produce gaps in a dataset: censoring, intercurrent events, and missing data (@tbl-three-gaps). The repair that fits one of them is wrong for the others. This chapter takes up missing data, together with its close relative, a value that was recorded but recorded wrongly.
3. Line 37
    - Before: What separates the three is what is true of the record, not how the dataset looks.
    - After: The three problems can leave the same gap in a dataset, and what separates them is what is true of the record (@tbl-three-gaps).
4. Line 47
    - Before: Treating the second as though it were the first, by censoring patients at their last laboratory value, throws away information and usually introduces bias.
    - After: Censoring patients at their last laboratory value treats a value that was never recorded as though follow-up had ended, which throws away information and usually introduces bias.
5. Line 52
    - Before: The three standard assumptions, missing completely at random, missing at random, and missing not at random, are useful for classifying an answer and poor at producing one.
    - After: Missing completely at random, missing at random, and missing not at random are the three standard assumptions. They are useful for classifying a missingness mechanism and poor at telling you what the mechanism is.
6. Line 60
    - Before: A missingness indicator works poorly as a repair and well as a predictor.
    - After: Adding a missingness indicator to a model does not repair the missing value, but the indicator is a useful predictor.
7. Line 60
    - Before: Including them does not by itself remove the bias.
    - After: Adding them to those models does not by itself remove the bias that informative missingness causes.
8. Line 66
    - Before: Once the graph says what the recording process depends on, the question is what to do with the rows that have gaps. Three answers are standard, and they differ in what each one models.
    - After: Once the graph shows which variables the missingness mechanism depends on, the question is how to analyze the rows with missing values. Three methods are standard, and they differ in what each one models.
9. Line 68
    - Before: Its real cost in registry data is that completeness across ten covariates is rare, so the analysis quietly restricts to the most heavily investigated patients.
    - After: In registry data the real cost of complete-case analysis is that few patients have all ten covariates recorded, so the analysis quietly restricts to the most heavily investigated patients.
10. Line 70
    - Before: The pooled variance from Rubin's rules, which combine the variance within each completed dataset with the variance of the estimates across datasets, can then be wrong in either direction.
    - After: Rubin's rules pool the variance by combining the variance within each completed dataset with the variance of the estimates across datasets. When the imputation model and the analysis model are not compatible, that pooled variance can be wrong in either direction.
11. Line 74
    - Before: If the estimand is "what would the effect have been had every patient been measured on schedule", then the measurement indicator is something to intervene on and not something to adjust for. That target is a controlled direct effect with respect to the measurement process, the effect of treatment when everyone is measured on the same schedule.
    - After: If the estimand is "what would the effect have been had every patient been measured on schedule", then the missingness indicator is a node to intervene on and not a variable to adjust for. That estimand is a controlled direct effect with respect to the measurement process, the effect of treatment when everyone is measured on the same schedule.
12. Line 78
    - Before: How much does the choice among these repairs matter? The simulation puts a confounder behind a missingness process that depends on the outcome, which is the registry situation: patients who do badly get worked up more thoroughly.
    - After: To see how much the choice among the three methods matters, we simulate a confounder (severity) that is recorded with a probability that depends on the outcome, as in a registry where patients who do badly are investigated more thoroughly.
13. Line 104
    - Before: A g-computation helper keeps the comparisons on the same footing, so the only thing changing across methods is how the missing severity is handled. Two of the estimates come straight out of it, one from the complete cases alone and one that weights those cases by the inverse probability of being recorded.
    - After: We estimate every risk difference with the same g-computation function, so the methods differ only in how they handle the missing severity. For the first two estimates we apply the function to the complete cases, once unweighted and once with each case weighted by the inverse probability that its severity was recorded.
14. Line 159
    - Before: Complete-case analysis and an imputation model that excludes the outcome both miss, in opposite directions.
    - After: Complete-case analysis and an imputation model that excludes the outcome both miss, and they miss in opposite directions.
15. Line 174
    - Before: The imputation that withholds the outcome understates the benefit by about a quarter, because imputing severity without reference to the outcome flattens the severity-outcome association that the analysis then adjusts for.
    - After: The imputation that excludes the outcome understates the benefit by about `r round(100 * (truth - results$Estimate[results$Method == "Multiple imputation, outcome excluded"]) / truth)`%, because imputing severity without reference to the outcome flattens the severity-outcome association that the analysis then adjusts for.
16. Line 187
    - Before: Adjusting for a noisy version of a confounder removes only part of the confounding. How much survives depends on the reliability of the proxy, which is the share of its variance that comes from the true confounder.
    - After: A proxy of a confounder is a version of it measured with error, and adjusting for the proxy removes only part of the confounding. How much survives depends on the proxy's reliability, which is the share of its variance that comes from the true confounder.
17. Line 198
    - Before: (nothing; text added)
    - After: crude_bias <- mean(Yt[At == 1]) - mean(Yt[At == 0]) - true_ate
18. Line 218
    - Before: Reliability 1.0 is the true confounder and recovers the truth (dashed line). At reliability 0.6, a level many registry proxies would be pleased with, roughly half the confounding survives adjustment."
    - After: Reliability 1.0 is the true confounder and recovers the truth (dashed line)."
19. Line 232
    - Before: Each row of the table, and each point on the curve, is the same analysis run on a proxy of a different quality, so the gap from the dashed line is the confounding that adjustment failed to remove. The practical reading is that "we adjusted for renal function" means something different when renal function is an eGFR measured last week and when it is a diagnosis code for chronic kidney disease.
    - After: Each row of the table, and each point on the curve, is the same analysis run on a proxy with a different reliability, so the gap from the dashed line is the confounding that adjustment failed to remove. At reliability 0.6, `r round(100 * curve_df$bias[which.min(abs(rel - 0.6))] / crude_bias)`% of the unadjusted bias remains. In practice, "we adjusted for renal function" means one thing when renal function is an eGFR measured last week and another when it is a diagnosis code for chronic kidney disease.
20. Line 232
    - Before: An analysis that uses it should say so and carry the consequence through a sensitivity analysis instead of claiming that the confounding has been removed.
    - After: An analysis that adjusts for the diagnosis code should say that it is a proxy and use a sensitivity analysis to show how much confounding could remain, instead of claiming that the confounding has been removed.
21. Line 234
    - Before: ### A misclassified outcome attenuates by a known factor
    - After: ### A misclassified outcome attenuates the risk difference by a known factor
22. Line 236
    - Before: When a binary outcome is misclassified, and the misclassification is non-differential, meaning that it does not depend on treatment or covariates, the attenuation has a closed form.
    - After: When misclassification of a binary outcome is non-differential, meaning that it does not depend on treatment or covariates, it attenuates the risk difference by a factor that has a closed form.
23. Line 259
    - Before: Two conditions limit the formula. It applies to the risk difference and not to the odds ratio. It also requires non-differentiality.
    - After: The formula applies to the risk difference and not to the odds ratio, and it requires non-differential misclassification.
24. Line 269
    - Before: Tell them that omitting the outcome does not make the imputation neutral. It makes it wrong. Imputing a covariate without the outcome implicitly assumes that the covariate and the outcome are unrelated given the other predictors.
    - After: Tell them that omitting the outcome does not make the imputation neutral, because imputing a covariate without the outcome implicitly assumes that the covariate and the outcome are unrelated given the other predictors.
25. Line 269
    - Before: In the worked example, the imputation that excluded the outcome understated the benefit by about a quarter. The concern behind the objection is real but belongs elsewhere. Imputing the outcome itself, when the outcome's missingness is the thing under study, can build assumptions into the answer. Using the outcome to impute a covariate does not.
    - After: In the worked example, the imputation that excluded the outcome understated the benefit by about `r round(100 * (truth - results$Estimate[results$Method == "Multiple imputation, outcome excluded"]) / truth)`%. The colleague's concern does apply to imputing the outcome itself when the outcome's missingness is the thing under study, which can build assumptions into the answer, and it does not apply to using the outcome to impute a covariate.
26. Line 274
    - Before: Give two different estimands this could support, and say which one needs a measurement model.</strong></summary>
    - After: Give two different estimands this could support, and say which one needs a model for whether HbA1c is recorded.</strong></summary>
27. Line 276
    - Before: One is the effect of the treatment in a world where HbA1c is measured exactly as it is measured now, with the visit process left as it is. Here HbA1c is a covariate observed intermittently, missingness is a nuisance, and the analysis needs a model for the recording process to adjust for it. The other is the effect of a joint intervention that sets both treatment and a measurement schedule, for example "start the drug and check HbA1c every six months." Here the measurement indicator is an intervention node instead of a nuisance, and the estimand is a controlled direct effect with respect to monitoring.
    - After: One is the effect of the treatment in a world where HbA1c is measured exactly as it is measured now and the visit process is left as it is. Here HbA1c is a covariate observed intermittently, its missingness is a nuisance, and the analysis adjusts for that missingness with a model for whether HbA1c is recorded. The other is the effect of a joint intervention that sets both treatment and a measurement schedule, for example "start the drug and check HbA1c every six months." Here the missingness indicator is a node to intervene on instead of a nuisance, and the estimand is the controlled direct effect with respect to the measurement process.
28. Line 283
    - Before: Yes, and by a predictable amount.
    - After: The reviewer is right that the reported number understates the effect, and if the misclassification is non-differential we can say by how much.
29. Line 283
    - Before: The reviewer is right that the reported number understates the effect, and the correction is straightforward as long as non-differentiality holds. The larger worry is whether it does.
    - After: The larger worry is whether non-differentiality holds.
30. Line 283
    - Before: The bias then has no guaranteed direction and needs a two-parameter bias analysis.
    - After: The bias then has no guaranteed direction, and correcting it takes a quantitative bias analysis that lets sensitivity and specificity differ by arm.
31. Line 294
    - Before: - @hernan2004selection explains why conditioning on a common effect of treatment and outcome, or of their causes, induces selection bias, and a completeness indicator can be such a variable.
    - After: - @hernan2004selection explains why conditioning on a common effect of treatment and outcome, or of their causes, induces selection bias. The missingness indicator can be such a common effect.
32. Line 297
    - Before: - @vanderweele2017evalue and the quantitative bias analysis tools in @sec-sensitivity-analysis quantify how far an estimate would have to move.
    - After: - @vanderweele2017evalue and the quantitative bias analysis tools in @sec-sensitivity-analysis quantify how strong an unmeasured confounder or a misclassification would have to be to change the conclusion.
33. Line 302
    - Before: Missing values and mismeasured variables both weaken what the data can support. @sec-clean-room, which closes Part IV, turns the checks of this part into a plan that is fixed and run before the outcome is unmasked. When the question is not how to adjust for the measurement process but how to act on it, the intervention-node framing here becomes a treatment rule, the subject of @sec-optimal-regimes.
    - After: @sec-applied-lmtp comes next and runs one analysis end to end, so the earlier parts appear together in a single workflow. When the question is how to act on the measurement process and not how to adjust for it, treating the missingness indicator as an intervention node leads to a treatment rule, the subject of @sec-optimal-regimes.

## Staged and Clean-Room Designs for Real-World Evidence (`03-08-staged-clean-room.qmd`)

1. Line 12
    - Before: The traditional blinded analysis reports a narrow interval for a question the data cannot support. The staged `cleanTMLE` analysis finds the problem before outcome access, switches to an estimand the design does support, and leaves a decision record showing when each step happened.
    - After: The traditional blinded analysis reports a narrow interval for an estimand the data cannot support. Before outcome access, the staged `cleanTMLE` analysis finds that the data cannot support that estimand and switches to one they do support, and its decision log shows when each step happened.
2. Line 60
    - Before: @sec-roadmap introduced the same pre-specification discipline. Sequence and separation are only half of a design, though. What the blinded stages contain decides whether the review team can judge the study at all.
    - After: The staged design is a form of the pre-specification that @sec-roadmap introduced.
3. Line 62
    - Before: That protection is real, and nothing below argues against it. The open question is what the blinded stages should contain.
    - After: The protection that sequence and separation give is real, and nothing below argues against it. What the blinded stages contain, though, decides whether the review team can judge the study at all.
4. Line 66
    - Before: It does not say where it acts, whether a prespecified restriction removes it, or what either answer implies for the estimand.
    - After: The estimate does not say where the confounding acts, whether a prespecified restriction removes it, or what either answer implies for the estimand.
5. Line 88
    - Before: Between them the clean room and the roadmap divide the labor. The clean room supplies the sequence and the blinding, and the roadmap supplies what the blinded stages should contain [@gruber2022sap].
    - After: The clean room supplies the sequence and the separation, and the roadmap supplies what the blinded stages should contain [@gruber2022sap].
6. Line 92
    - Before: - The estimand is stated first and the estimator is defined as the targeted update of an initial outcome model toward that estimand, so the analysis target is separable from the nuisance fits and can be locked before outcome access.
    - After: - TMLE is defined for a stated estimand, as an initial outcome model that is then updated to target that estimand, so the estimand is separable from the nuisance fits and can be locked before outcome access.
7. Line 103
    - Before: It exports sixteen functions that run in stage order against a single object, the analysis lock, and everything before the final two functions is computable without reading the primary outcome.
    - After: Its sixteen workflow functions run in stage order against a single object, the analysis lock, and everything before the final two functions is computable without reading the primary outcome. Helper functions such as `mask_outcome()` and `unmask_outcome()` are outside that count.
8. Line 113
    - Before: The sixteen workflow functions of `cleanTMLE`, by stage. {#tbl-cleantmle-verbs}
    - After: The sixteen workflow functions of `cleanTMLE` by stage. {#tbl-cleantmle-verbs}
9. Line 117
    - Before: One qualification belongs here, and it concerns the simulated outcomes the stress test uses. In the default hybrid generator mode, the baseline outcome surface is fitted on the real outcome from covariates alone, never from treatment, and the package warns when treatment is predicted well enough for that fit to approximate the crude association. The external-pilot mode takes the baseline surface from a separate pilot cohort instead, which is fully outcome-blind, and it is the mode this chapter uses. A SHA-256 fingerprint covers the analytic specification and a content digest of every column except the outcome, so tampering with the design data is detectable, while masking and unmasking leave the hash unchanged.
    - After: One qualification concerns the stress test, which simulates its outcomes from a baseline outcome surface, the outcome risk given covariates. In the default hybrid mode the package fits that surface on the real outcome, using covariates and never treatment, and it warns when the covariates predict treatment well enough for the fit to approximate the crude association. The external-pilot mode instead takes the baseline outcome surface from a separate pilot cohort. That mode is fully outcome-blind, and it is the one this chapter uses. A SHA-256 fingerprint covers the analytic specification and a content digest of every column except the outcome, so tampering with the design data is detectable, while masking and unmasking leave the fingerprint unchanged.
10. Line 119
    - Before: No judgment is exercised at reading time, which means there is nothing for the realized direction of the effect to steer.
    - After: No one exercises judgment in assigning a verdict, so the realized direction of the effect cannot influence one.
11. Line 121
    - Before: Authorization comes from a named person, on the record.
    - After: Authorization comes from a named person and is recorded.
12. Line 132
    - Before: The rest of the chapter runs on a simulated pharmacoepidemiology cohort, built to fail in the way the staged design is meant to catch.
    - After: The rest of the chapter runs on a simulated pharmacoepidemiology cohort, built so that the traditional analysis fails in the way the staged `cleanTMLE` analysis is meant to catch.
13. Line 132
    - Before: With 31 deaths and three baseline covariates it has neither the channeling by contraindication nor the event count that the staged design's questions turn on.
    - After: With 31 deaths and three baseline covariates it has neither the event count nor the near-deterministic prescribing, described below, that the three questions above turn on.
14. Line 137
    - Before: - **Heterogeneity where the channeling is.** The anticoagulant is protective below severe renal impairment and mildly harmful under it, where accumulation erodes the benefit, which is why prescribers channel. Extrapolating into the unsupported stratum therefore imports a benefit into patients who are in truth mildly harmed.
    - After: - **Heterogeneity where the channeling is.** The newer anticoagulant is protective in patients without severe renal impairment and mildly harmful in patients with it, where accumulation erodes the benefit. That harm is why prescribers channel these patients to warfarin. An analysis that extrapolates into the severe-renal stratum therefore assigns a benefit to patients who are in truth mildly harmed.
15. Line 138
    - Before: - **An unmeasured clinical judgment.** A latent fall-risk assessment `U`, never recorded in the data, nudges prescribers toward warfarin (almost entirely within the contraindicated stratum), raises stroke risk, and lowers health-seeking behavior. A negative-control outcome, influenza vaccination, named in the health-seeking-behavior domain of @muntner2024staging, inherits `U` and is causally untouched by anticoagulant choice.
    - After: - **An unmeasured clinical judgment.** A latent fall-risk assessment `U`, never recorded in the data, nudges prescribers toward warfarin (almost entirely within the severe-renal stratum), raises stroke risk, and lowers health-seeking behavior. The negative-control outcome is influenza vaccination, which @muntner2024staging name in their health-seeking-behavior domain. It inherits `U` and is causally untouched by anticoagulant choice.
16. Line 209
    - Before: Three truths follow from the generator, all on the risk-difference scale. The full-cohort ATE is `r fmt_pp(truth_ate_full)` percentage points. The ATE restricted to the stratum with real treatment variation, renal impairment below severe, is `r fmt_pp(truth_ate_supported)` percentage points. The average treatment effect in the treated (ATT) is `r fmt_pp(truth_att)` percentage points.
    - After: Three truths follow from the generator, all on the risk-difference scale: the full-cohort ATE is `r fmt_pp(truth_ate_full)` percentage points, the ATE in patients without severe renal impairment is `r fmt_pp(truth_ate_supported)` percentage points, and the average treatment effect in the treated (ATT) is `r fmt_pp(truth_att)` percentage points.
17. Line 260
    - Before: The matched balance table is what a traditional review examines, and it looks the way a passing table looks. The largest standardized mean difference is `r sprintf("%.3f", max(balance))` (for `r names(balance)[which.max(balance)]`), essentially at the conventional 0.1 rule of thumb, and the renal indicators are balanced almost exactly.
    - After: The matched balance table is what a traditional review examines, and it passes: the largest standardized mean difference is `r sprintf("%.3f", max(balance))` (for `r names(balance)[which.max(balance)]`), essentially at the conventional 0.1 rule of thumb, and the renal indicators are balanced almost exactly.
18. Line 260
    - Before: The caliper discarded `r n_dropped` of the `r length(tr)` treated patients it could not match, and nothing in the reviewed evidence records who they were.
    - After: The caliper left `r n_dropped` of the `r length(tr)` treated patients without a match and discarded them, and nothing in the reviewed evidence records who they were.
19. Line 264
    - Before: Nothing in the traditional blinded evidence flags any of this, because the balance table is excellent. The design passed every diagnostic it computed. The diagnostics it did not compute are the ones that would have located the problem.
    - After: Nothing in the traditional blinded evidence flags any of this: the balance table passes, and the review computed none of the diagnostics that would have located the problem.
20. Line 268
    - Before: The patients who make the comparison unsupportable are the very ones the matching discards, so they never reach the diagnostic at all.
    - After: Matching leaves out the patients who make the comparison unsupportable, so they never reach the diagnostic.
21. Line 268
    - Before: That assessment is a statistical computation, and it was available to this design team all along.
    - After: That assessment is a statistical computation, so this design team could have run it.
22. Line 275
    - Before: There is more prose here than code, because what each stage establishes is the part worth reading.
    - After: (deleted)
23. Line 283
    - Before: The fit never sees treatment, but on a cohort like this one, where prescribing is this predictable, a covariate-only outcome model approximates the outcome rate by propensity stratum, which is the crude association.
    - After: The fit never sees treatment. In a cohort where prescribing is as predictable as it is here, however, a covariate-only outcome model approximates the outcome rate by propensity stratum, and the outcome rate by propensity stratum is the crude treatment-outcome association.
24. Line 283
    - Before: This chapter therefore sets `dgp_mode = "external_pilot"` and takes the baseline surface from a pilot cohort, here an earlier window of the same registry simulated with a different seed and fitted from covariates alone.
    - After: This chapter therefore sets `dgp_mode = "external_pilot"` and fits the baseline surface, from covariates alone, on a pilot cohort, here an earlier window of the same registry simulated with a different seed.
25. Line 336
    - Before: That last rule is what surfaces the severe-renal channeling the balance table had absorbed: the near-deterministic stratum it names is the severe-renal group, with `r sup$near_deterministic$n_treated_in_stratum[1]` treated patients among `r sup$near_deterministic$n_in_stratum[1]`.
    - After: That last rule is what surfaces the severe-renal channeling the balance table had absorbed: the near-deterministic stratum it names is the severe-renal group, which has `r sup$near_deterministic$n_treated_in_stratum[1]` treated patients among `r sup$near_deterministic$n_in_stratum[1]`.
26. Line 344
    - Before: The feasibility table then asks the estimand question directly, for each candidate estimand, including every rung of the ladder:
    - After: The feasibility table then reports, for each estimand including every rung of the ladder, whether this design can support it:
27. Line 386
    - Before: That verdict is about the full-cohort ATE, because that is the estimand its plasmode truth is defined on, and the support verdict has already ruled that estimand out. The threats themselves are not what breaks it. Under them the worst absolute bias across candidates is `r sprintf("%.3f", max(abs(st$metrics$bias[st$metrics$scenario != "none"])))`, against the locked bound of `r st$thresholds$max_abs_bias`, while the breach that drives the verdict is coverage, which was there at baseline.
    - After: The stress test's plasmode truth is defined on the full-cohort ATE, so its verdict is about an estimand the support verdict has already ruled out. The stated threats are not what drives the stress-test verdict. Under them the worst absolute bias across candidates is `r sprintf("%.3f", max(abs(st$metrics$bias[st$metrics$scenario != "none"])))`, against the locked bound of `r st$thresholds$max_abs_bias`. The breach that drives the verdict is in coverage, and that breach was already present at baseline.
28. Line 417
    - Before: Read that verdict for what it is. A worst coverage sitting on the floor is a verdict without margin.
    - After: The worst coverage sits on the floor, so the verdict has no margin.
29. Line 417
    - Before: A real study would run several hundred replicates before locking on it.
    - After: Before relying on this verdict, a real study would run several hundred replicates.
30. Line 440
    - Before: A negative control that misbehaves is evidence that confounding is present somewhere, and the ladder is how you ask where it acts. It fits the named control on the full cohort and then on a prespecified restriction, exclusion of the severe-renal stratum, which is the same stratum the feasibility table implicated.
    - After: A negative control that misbehaves is evidence that confounding is present somewhere, and the negative-control ladder asks where that confounding acts. It fits the named control on the full cohort and then on a prespecified restriction, exclusion of the severe-renal stratum, which is the same stratum the support verdict flagged.
31. Line 440
    - Before: @sec-advanced-diagnostics introduced negative controls as a falsification test, and the ladder turns one such test into a pattern across rungs.
    - After: @sec-advanced-diagnostics introduced negative controls as a falsification test, and the negative-control ladder turns one such test into a pattern across rungs.
32. Line 452
    - Before: The significance test flags the full cohort, where the control's confidence interval excludes zero, and does not flag the restricted cohort.
    - After: The control's confidence interval excludes zero on the full cohort and includes it on the restricted cohort, so the significance test rejects the null only on the full cohort.
33. Line 467
    - Before: The stress reading it carries is the common-support one, which is the estimand the ladder resolved to. The SEVERE support verdict is the reason the ladder moved, and the full-cohort stress-test verdict above agrees with it.
    - After: The stress-test verdict in the report is the one computed on the common-support cohort, because the ladder switches to the trimmed ATE. The SEVERE support verdict triggers that switch, and the full-cohort stress-test verdict above agrees with it.
34. Line 518
    - Before: The column to read is the last one.
    - After: The last column gives each analysis's error against the truth for the population it claims to describe.
35. Line 518
    - Before: The staged analysis moved its target instead, by a rule fixed in advance and with the move logged, to a question the design supports, and its error against that target is `r fmt_pp(abs(row_tr$estimate - truth_ate_trimmed))` percentage points. The improvement is not the smaller number for its own sake. It is that the claim and the estimate now describe the same patients, and that the patients left out are named: `r fmt_pp(1 - mean(in_band))` percent of the cohort, nearly all of it the severe-renal stratum, sits outside the target and received no demonstrated benefit.
    - After: The staged analysis instead moved its target to an estimand the design supports, by a rule fixed in advance and with the move logged, and its error against that target is `r fmt_pp(abs(row_tr$estimate - truth_ate_trimmed))` percentage points. The improvement is that the claim and the estimate now describe the same patients, and the smaller error is not the improvement in itself. The patients left out are also named: `r fmt_pp(1 - mean(in_band))` percent of the cohort, nearly all of it the severe-renal stratum, sits outside the target, and no benefit has been demonstrated for those patients.
36. Line 546
    - Before: The staged analysis answered each of the three questions a traditional clean room leaves unasked, and it left behind a fourth thing, a record someone else can check the answers against.
    - After: The staged analysis answered each of the three questions a traditional clean room leaves unasked, and it released a record against which a reviewer can check those answers.
37. Line 548
    - Before: **The estimability question was asked, and answered, before outcome access.** The support verdict and the feasibility table turned a silent extrapolation into a design finding with a response fixed in advance.
    - After: **The estimability question was asked, and answered, before outcome access.** The support verdict and the feasibility table showed that the full-cohort ATE could be estimated only by extrapolating into the severe-renal stratum, and the lock had already fixed the response.
38. Line 549
    - Before: **The estimator was chosen by a locked rule under stated threats, for the estimand actually reported.** The candidate grid, the minimax selection, the locked verdict, and the tipping points were all computed on simulated outcomes from a pilot surface, against fingerprinted thresholds. Nothing about the realized effect direction could steer them, and the review team received operating characteristics instead of assurances. The full-cohort verdict carried information of its own: it showed, without the outcome, that the full-cohort intervals would be too narrow, and the second stress test answered the same question for the trimmed ATE.
    - After: **The estimator for the estimand actually reported was chosen by a locked rule under stated threats.** The candidate grid, the minimax selection, the locked verdict, and the tipping points were all computed on simulated outcomes from a pilot surface, against fingerprinted thresholds. Nothing about the realized effect direction could steer them, and the review team received each candidate's bias, RMSE, and coverage under the stated threats. The first stress test showed, without the outcome, that intervals for the full-cohort ATE would be too narrow, and the second checked the trimmed-ATE intervals in the same way.
39. Line 550
    - Before: **The negative control gave a location as well as an alarm.** The ladder localized residual confounding to the same stratum the support analysis flagged, and the pre-registered estimand switch excised it, so two alarms became one design decision.
    - After: **The negative control gave a location as well as an alarm.** The negative-control ladder localized residual confounding to the severe-renal stratum, the same stratum the support analysis flagged, and the pre-registered switch to the trimmed ATE removed those patients from the target, so one design decision responded to both diagnostics.
40. Line 551
    - Before: **The released record supports the claim.** The lock fingerprint, the design log with the named approval, and the decision-log export in the format of @muntner2024staging let an external reviewer reconstruct every decision and verify that the rules applied were the rules written down.
    - After: **The released record lets a reviewer check those answers.** An external reviewer can reconstruct the design decisions from the design log, which carries the named approval and is exported in the decision-log format of @muntner2024staging, and can read the ladder switch in the logged decisions of the Stage 4 printout. The lock fingerprint shows that the rules applied were the rules written down.
41. Line 583
    - Before: The correct response is the estimand switch the ladder pre-registered, followed by a second stress test on the common-support cohort, which is the estimand that will actually be reported.
    - After: The correct response is the switch that the estimand ladder pre-registered, followed by a second stress test for the trimmed ATE, the estimand that will be reported, run on the common-support cohort.
42. Line 590
    - Before: Fitting the same control across prespecified restrictions shows where it lives: a verdict that flips from STOP on the full cohort to GO once the severe-renal stratum is excluded localizes the confounding to that stratum. When the localization agrees with the support analysis, the pre-registered estimand switch removes the affected patients from the target, and two alarms become one design decision.
    - After: Fitting the same control across prespecified restrictions shows where the confounding acts. Here the verdict is STOP on the full cohort and GO once the severe-renal stratum is excluded, which localizes the confounding to that stratum. When the localization agrees with the support analysis, the pre-registered estimand switch removes the affected patients from the target, so one switch responds to both the negative-control verdict and the support verdict.
43. Line 598
    - Before: The staging and clean-room constructs, with the decision-log format this chapter exports.
    - After: The staging and clean-room constructs and the decision-log format this chapter exports.
44. Line 613
    - Before: Part V runs the whole sequence once, on a single question. @sec-applied-lmtp adds no new estimator. What it adds is one question carried the whole way, from a clinical conversation to a defended estimate, with every decision along the route in view.
    - After: @sec-applied-lmtp introduces no new estimator. It carries one question through a full analysis, from a clinical conversation to a defended estimate, and shows each decision along the way.

## An Applied Longitudinal Analysis with LMTP (`05-01-applied-lmtp-workflow.qmd`)

1. Line 29
    - Before: The backwards sequential-regression logic of longitudinal targeted maximum likelihood estimation (L-TMLE) came in @sec-illustrated-ltmle, and the shift function and `lmtp_tmle` workflow for modified treatment policies in @sec-adherence-shift. @sec-positivity-overlap added the positivity diagnostics that decide whether an estimate from either one can be trusted. What those chapters leave out, and what this one supplies, is the analysis as a whole: a single clinical question carried to a defended estimate, with every decision in view.
    - After: We met the backwards sequential-regression logic of longitudinal targeted maximum likelihood estimation (L-TMLE) in @sec-illustrated-ltmle, and in @sec-adherence-shift we met the shift function and the `lmtp_tmle` workflow for modified treatment policies. @sec-positivity-overlap added the positivity diagnostics that decide whether an L-TMLE or `lmtp_tmle` estimate can be trusted. This chapter puts those pieces together in one analysis that carries a single clinical question to a defended estimate and states each decision along the way.
2. Line 40
    - Before: In the language of modified treatment policies [@haneuse2013mtp; @diaz2021lmtp], we are shifting the treatment process so that HAART is initiated at any visit where CD4 falls below the threshold, for patients who were not already on treatment.
    - After: In the language of modified treatment policies [@haneuse2013mtp; @diaz2021lmtp], we are shifting the treatment process so that patients who were not already on treatment initiate HAART at any visit where CD4 falls below the threshold.
3. Line 42
    - Before: The rule coded below is of the second kind: it starts HAART once CD4 has fallen below 350 and otherwise keeps the treatment the patient actually received, so a clinician's earlier start stays in place. That is also what keeps the rule close to the support of the data.
    - After: The rule coded below, which we call a dynamic rule because it responds to CD4, is formally a modified treatment policy: it starts HAART once CD4 has fallen below 350 and otherwise keeps the treatment the patient actually received, so a clinician's earlier start stays in place. Because the rule changes treatment only for untreated patients whose CD4 has fallen below 350, it stays close to the support of the data.
4. Line 42
    - Before: The LMTP framework of @diaz2021lmtp estimates both kinds, so the same `lmtp_tmle` workflow applies.
    - After: The LMTP framework of @diaz2021lmtp estimates dynamic regimes and modified treatment policies alike, so the same `lmtp_tmle` workflow applies to either.
5. Line 51
    - Before: Informative censoring, when sicker patients drop out, is handled by the same machinery, provided the measured history explains who drops out. `lmtp_tmle` models the censoring process alongside treatment and covariates whenever a censoring node is supplied. The simulated cohort used below has complete follow-up, so no censoring node is passed here.
    - After: `lmtp_tmle` also adjusts for informative censoring, such as dropout that is more common among sicker patients, provided the measured history explains who drops out. It does so by modeling the censoring process alongside treatment and covariates whenever a censoring node is supplied. The cohort analyzed below is a new three-visit simulation, described in the next section, with complete follow-up, so we pass no censoring node here.
6. Line 56
    - Before: The simulated `haartdat` cohort [@vanderwal2011ipw] (introduced in the [Running Case Study](00-case-study.qmd)) follows 1,200 patients over fixed 100-day intervals, but it contains only 31 deaths spread across up to 38 intervals.
    - After: The `haartdat` cohort [@vanderwal2011ipw] (introduced in the [Running Case Study](00-case-study.qmd)) follows 1,200 patients over fixed 100-day intervals, but it contains only 31 deaths spread across up to 38 intervals.
7. Line 107
    - Before: Those counts are what the estimator has to work with. The deaths and the untreated low-CD4 person-time are both plentiful enough here that the contrast below is estimated from observed person-time instead of extrapolated from the model.
    - After: This cohort has enough deaths (counted above) and enough untreated person-visits with CD4 below 350 (counted in the diagnostics below) that the contrast is estimated from observed person-visits instead of extrapolated from the model.
8. Line 112
    - Before: **initiate HAART at the first visit where CD4 count falls below 350 cells/µL, for patients not already on treatment.** Once initiated, HAART continues for all subsequent visits (the absorbing property).
    - After: **for patients not already on treatment, initiate HAART at the first visit where CD4 count falls below 350 cells/µL.** Once initiated, HAART continues for all subsequent visits (the absorbing property).
9. Line 114
    - Before: Otherwise the patient keeps the treatment actually received, which includes anyone already on HAART, so the rule is absorbing whenever observed HAART is, as it is in this simulation.
    - After: Otherwise the patient keeps the treatment actually received. A patient already on HAART therefore stays on it, so the rule is absorbing whenever observed HAART is absorbing, as it is in this simulation.
10. Line 205
    - Before: The call pattern is the one from @sec-adherence-shift, and only the rule that the shift function encodes is new. `lmtp_tmle()` fits a doubly robust targeted maximum likelihood estimator (TMLE) with cross-fitting [@diaz2021lmtp], and it calls the shift function at each visit to set the counterfactual treatment, with `mtp = TRUE` because the shifted value depends on the natural one.
    - After: `lmtp_tmle()` fits a doubly robust targeted maximum likelihood estimator (TMLE) with cross-fitting [@diaz2021lmtp], and it calls the shift function at each visit to set the counterfactual treatment.
11. Line 209
    - Before: What that library costs is the reason for the settings at the top of the chunk. `lmtp_tmle()` refits the whole library in every cross-fitting fold, at every visit, for both the outcome and the treatment model, so each fit is kept cheap: 200 trees, ranger's default leaf size for probability forests, several threads per forest, and 5 folds instead of 10 for Super Learner's internal cross-validation.
    - After: The settings at the top of the chunk are there because this library is expensive to fit. `lmtp_tmle()` refits the whole library in every cross-fitting fold, at every visit, for both the outcome and the treatment model, so we keep each fit cheap: 200 trees, ranger's default leaf size for probability forests, several threads per forest, and 5 folds instead of 10 for Super Learner's internal cross-validation.
12. Line 211
    - Before: Each printed fit reports the estimated risk of death under one regime: the rule in the first fit, observed practice in the second. Neither of them is the quantity the clinical question asks for.
    - After: The first printed fit reports the estimated risk of death under the rule and the second reports it under the natural course, and the clinical question asks for the difference between them.
13. Line 222
    - Before: The `estimate` column is the marginal risk difference: how much the CD4 < 350 initiation rule would change mortality relative to observed practice, with a negative value indicating fewer deaths under the rule.
    - After: The `estimate` column is the marginal risk difference: how much the CD4 < 350 initiation rule would change mortality relative to the natural course, with a negative value indicating fewer deaths under the rule.
14. Line 222
    - Before: (nothing; text added)
    - After: That is a change of `r round(100 * ct$estimates$estimate, 1)` deaths per 100 patients.
15. Line 258
    - Before: That comparison checks the estimator, not the rule. It says the machinery recovers a known answer in a cohort where sequential exchangeability and positivity hold by construction. In real data those are the assumptions in doubt, and the diagnostics below are how you examine them.
    - After: That comparison shows only that the estimator recovers a known answer in a cohort where sequential exchangeability and positivity hold by construction. In real data those are the assumptions in doubt. The diagnostics below examine positivity. Sequential exchangeability cannot be checked against the data, and the Interpretation section returns to it.
16. Line 286
    - Before: The two printed counts say which situation this cohort is in. Few shiftable observations, because most patients with low CD4 are already treated, would mean the rule barely differs from practice and the analysis has limited power. Many shiftable observations, combined with treatment being rare among similar low-CD4 patients (a propensity score near 0), would mean positivity is thin and the estimate is fragile.
    - After: In this cohort `r sum(support)` person-visits, in `r sum(support > 0)` of the `r nrow(dat_wide)` patients, had CD4 below 350 and no HAART, so the rule changes treatment for `r round(100 * mean(support > 0))`% of patients. If few person-visits were shiftable, because most patients with low CD4 are already treated, the rule would barely differ from practice and the analysis would have limited power. If many were shiftable and treatment were rare among similar low-CD4 patients (a propensity score near 0), positivity would be thin and the estimate fragile.
17. Line 290
    - Before: The treatment mechanism at each visit should show adequate overlap. For this rule, estimated probabilities of starting HAART near 0 among patients whose CD4 has fallen below 350 signal positivity concerns that compound across time points.
    - After: For this rule, the positivity concern is a patient whose CD4 has fallen below 350 and whose estimated probability of starting HAART is near 0, and that problem compounds across visits.
18. Line 296
    - Before: Values near 0 or 1 flag positivity strain; because the
    - After: Values near 0 flag positivity strain for this rule; because the
19. Line 317
    - Before: The minimum fitted probability at each visit is the column to read first.
    - After: Read the minimum fitted probability at each visit first. Across the three visits the smallest is `r round(min(g1, g2, g3), 3)`.
20. Line 321
    - Before: In longitudinal settings, the effective sample size can shrink rapidly, because the cumulative product of inverse-probability weights grows with the number of visits.
    - After: The effective sample size is the squared sum of the weights over the sum of the squared weights. In longitudinal settings it can shrink rapidly, because the cumulative product of inverse-probability weights grows with the number of visits.
21. Line 321
    - Before: Near-positivity violations at individual time points can therefore inflate the influence of a few observations. The visit-1 weights below illustrate the idea at a single visit. The effective sample size is the squared sum of weights over the sum of squared weights, and it falls further once weights are multiplied across visits.
    - After: A near-violation of positivity at a single visit can therefore inflate the influence of a few observations. The code below computes the effective sample size from the visit-1 weights alone, and it falls further once weights are multiplied across visits.
22. Line 339
    - Before: A large gap between `nominal_n` and `ess_visit1`, or a large `max_weight_v1`, at any visit is the longitudinal analogue of the point-treatment positivity problem: the contrast is being carried by a small number of person-histories, and the confidence interval understates the true fragility.
    - After: Here the visit-1 effective sample size is `r round(ess1)` of `r nrow(dat_wide)` patients, and the largest weight is `r round(max(w1), 1)`. If `ess_visit1` is far below `nominal_n`, or `max_weight_v1` is large, a small number of person-histories carry the contrast and the confidence interval understates how fragile the estimate is. The same reading applies to the weights at any later visit. A few dominant person-histories are the longitudinal form of the point-treatment positivity problem.
23. Line 346
    - Before: This estimand is policy-relevant in a way a static "always treat" intervention is not, since that intervention may be clinically impossible while this rule corresponds to something a clinician could actually follow.
    - After: The rule is policy-relevant in a way a static "always treat" intervention is not, because treating everyone may be clinically impossible while a clinician could follow this rule.
24. Line 348
    - Before: Whether that answer is causal depends on the identification assumptions. Sequential exchangeability (no unmeasured baseline or time-varying confounders of each visit's treatment), positivity at each visit, and consistency of the dynamic rule must all hold.
    - After: Whether that answer is causal depends on the identifying assumptions. Three must all hold: sequential exchangeability (no unmeasured baseline or time-varying confounders of each visit's treatment), positivity at each visit, and consistency of the dynamic rule.
25. Line 357
    - Before: The main analysis fixed the threshold at 350, so on its own it cannot say whether the result is a feature of the cohort or of that one cutoff.
    - After: The main analysis fixed the threshold at 350, so on its own it cannot say whether the result is a feature of the cohort or of that one threshold.
26. Line 411
    - Before: @fig-threshold-doseresponse plots the risk difference at each threshold against the natural course.
    - After: @fig-threshold-doseresponse shows, for each threshold, the difference in risk between the rule and the natural course. The estimated risk difference is `r threshold_results$risk_diff[threshold_results$threshold == 250]` at a threshold of 250, `r threshold_results$risk_diff[threshold_results$threshold == 350]` at 350, and `r threshold_results$risk_diff[threshold_results$threshold == 500]` at 500.
27. Line 415
    - Before: The choice of learner library therefore matters at any sample size.
    - After: (deleted)
28. Line 415
    - Before: Rerunning the analysis with different Super Learner libraries, say a main-terms logistic regression on its own against a richer library that includes random forests and penalized regression, shows how much the estimate depends on the nuisance fits.
    - After: Under either property, consistency depends on learners that can fit those models, and more data does not repair a library that cannot. The choice of learner library therefore matters at any sample size. To see how much the estimate depends on the nuisance fits, rerun the analysis with different Super Learner libraries, say a main-terms logistic regression on its own against a richer library that includes random forests and penalized regression.
29. Line 422
    - Before: **The causal question comes first.** The dynamic rule was defined before any model was fit. The estimand, a marginal risk difference under a threshold-based initiation policy, was chosen because it answers a question that clinicians and guideline developers care about.
    - After: **We defined the rule and the estimand before fitting any model.** The estimand, a marginal risk difference under a threshold-based initiation policy, was chosen because it answers a question that clinicians and guideline developers care about.
30. Line 424
    - Before: **Longitudinal methods are necessary.** The treatment-confounder feedback between HAART and CD4 means no single regression can correctly estimate the effect of a dynamic rule (@sec-longitudinal-confounding).
    - After: **We used a longitudinal estimator because CD4 and HAART affect each other over time.** The treatment-confounder feedback between HAART and CD4 means no single regression can correctly estimate the effect of a dynamic rule (@sec-longitudinal-confounding).
31. Line 426
    - Before: **Diagnostics matter as much as estimation.** Whether the dynamic rule is well-supported by the data, whether positivity holds at each time point, and whether the influence of individual observations is bounded all determine whether the estimate is credible. A precisely estimated quantity from a poorly supported intervention is not useful.
    - After: **We checked whether the data support the rule.** Whether the estimate is credible depends on whether the rule differs from observed practice, whether positivity holds at each visit for the patients the rule would treat, and whether a few person-histories dominate the weights. A precise estimate is not useful when the data poorly support the rule.
32. Line 428
    - Before: **Interpretation requires restraint.** The estimate is a causal claim only if the identification assumptions hold.
    - After: **We read the estimate as causal only under the identifying assumptions.** The estimate is a causal claim only if the identifying assumptions hold.

## Effect Modification and Heterogeneous Treatment Effects (`03-04-effect-modification.qmd`)

1. Line 22
    - Before: If the second variable is not itself conceptualized as an intervention, the estimand is usually effect modification and not causal interaction.
    - After: If one of the two variables is something you would not think of intervening on, the question is usually one of effect modification and not causal interaction.
2. Line 54
    - Before: Clinically relevant questions, such as *does this drug work better in high-risk patients*, *are cardiovascular risks higher with CKD*, or *does benefit differ by frailty*, all turn on who benefits most and who benefits least. Effect modification is how we translate population-level evidence into individualized clinical and policy recommendations.
    - After: Many clinically relevant questions turn on who benefits most and who benefits least, such as *does this drug work better in high-risk patients*, *are cardiovascular risks higher with CKD*, or *does benefit differ by frailty*. We study effect modification to translate population-level evidence into individualized clinical and policy recommendations.
3. Line 56
    - Before: The goal is usually practical. Does an intervention have a larger absolute benefit, a smaller benefit, or greater harm in a subgroup a clinician could actually recognize at the bedside? Comparative-safety studies in pharmacoepidemiology raise this routinely, especially when a drug's safety profile may differ between patients with and without a baseline comorbidity. When the second variable is itself a manipulable exposure rather than a fixed patient characteristic, the question shifts to causal interaction, covered in @sec-interactions-rwe.
    - After: The goal is usually practical, to learn whether an intervention has a larger absolute benefit, a smaller benefit, or greater harm in a subgroup a clinician could actually recognize at the bedside. Comparative-safety studies in pharmacoepidemiology raise that question routinely, especially when a drug's safety profile may differ between patients with and without a baseline comorbidity. When the characteristic that defines the groups is itself a manipulable exposure and not a fixed patient characteristic, the question shifts to causal interaction, covered in @sec-interactions-rwe.
4. Line 83
    - Before: (nothing; text added)
    - After: This chapter calls the CATE in one subgroup the subgroup-specific ATE.
5. Line 85
    - Before: The average treatment effect (ATE) gives you one number for *everyone*. The CATE gives you a *different number for each subgroup*, so you can see where the treatment works best and where it works worst.
    - After: The average treatment effect (ATE) is a single number for the whole population, whereas the CATE takes a different value in each subgroup, and comparing those values shows where the treatment works best and where it works worst.
6. Line 88
    - Before: The estimand should match the scientific question:
    - After: The form of the CATE depends on the scientific question:
7. Line 90
    - Before: - **Prespecified subgroups** defined by clinical or policy criteria, such as sex, race, or CKD stage.
    - After: - For **prespecified subgroups** defined by clinical or policy criteria, such as sex, race, or CKD stage, the CATE is the average effect in each subgroup.
8. Line 91
    - Before: - **Continuous moderators** treated as smooth functions, such as the CATE as a function of age or estimated glomerular filtration rate (eGFR).
    - After: - For a **continuous modifier**, such as age or estimated glomerular filtration rate (eGFR), the CATE is a smooth function of that modifier.
9. Line 92
    - Before: - **Data-adaptively learned subgroups** discovered by trees, forests, or variable-importance methods.
    - After: - When the subgroups are **learned data-adaptively**, trees, forests, or variable-importance methods discover them from the data.
10. Line 100
    - Before: The moderator $V$ must be measured before treatment, and the analyst must avoid conditioning on post-treatment variables. Conditioning on a downstream variable can induce collider bias that makes the CATE non-identifiable.
    - After: The modifier $V$ must be measured before treatment. Conditioning on a post-treatment variable can induce collider bias that makes the CATE non-identifiable.
11. Line 102
    - Before: Slicing the data into smaller groups makes it ever more likely that some confounder-by-treatment combinations have zero or near-zero representation.
    - After: The smaller the subgroup, the more likely it is that some combinations of confounder values contain no or almost no treated patients, or no or almost no untreated ones.
12. Line 102
    - Before: The worked example at the end of this chapter runs that check inside each stratum before it estimates anything there.
    - After: The worked example at the end of this chapter applies those diagnostics inside each subgroup before it estimates anything there.
13. Line 111
    - Before: **Choose moderators**: prespecified for confirmatory work, exploratory for hypothesis generation.
    - After: **Choose modifiers**: name them in advance for confirmatory work, or let a discovery method search for them when the aim is to generate hypotheses.
14. Line 113
    - Before: **Estimate heterogeneous effects** using TMLE for prespecified subgroups, causal forests or treatment-effect variable importance for exploratory discovery.
    - After: **Estimate heterogeneous effects**: with TMLE when the subgroups or the modifier are prespecified (@sec-em-tmle-subgroups, @sec-em-tmle-continuous), and with causal forests (@sec-em-causal-forests, @sec-em-forests-r) or treatment-effect variable importance (@sec-em-tevim) when the analysis is exploratory.
15. Line 117
    - Before: The single most important rule is to decide on subgroups and moderators before looking at outcomes. Prespecification is what separates a confirmatory subgroup claim from a finding that was chosen because it happened to be the largest. When an analysis looks for subgroups post hoc, label the findings clearly as hypothesis-generating. / Which estimator carries out step 4 depends on which estimand step 1 settled on. Prespecified subgroups, and projections of the CATE onto a continuous modifier, are estimated with TMLE (@sec-em-tmle-subgroups and @sec-em-tmle-continuous). Subgroups and modifiers that the analysis has to learn from the data instead come from causal forests (@sec-em-causal-forests and @sec-em-forests-r) or from treatment-effect variable importance (@sec-em-tevim).
    - After: The single most important rule is to decide on subgroups and modifiers before looking at outcomes. Prespecification is what separates a confirmatory subgroup claim from a finding that was chosen because it happened to be the largest. When you look for subgroups post hoc, label the findings clearly as hypothesis-generating.
16. Line 123
    - Before: The estimand here is a subgroup-specific ATE or CATE, $E[Y(1) - Y(0) \mid V = 1]$, and not an additive interaction estimand.
    - After: The estimand here is the CATE in one prespecified subgroup, $E[Y(1) - Y(0) \mid V = 1]$, which we call the subgroup-specific ATE.
17. Line 123
    - Before: Use that chapter when both variables are interventions. Stay here when one is a treatment and the other is a baseline characteristic.
    - After: That chapter applies when both variables are interventions. This chapter applies when one variable is a treatment and the other is a baseline characteristic.
18. Line 165
    - Before: Subset Y and A to the target subgroup before passing to `tmle()`; this estimates the **subgroup-specific ATE** $E[Y(1) - Y(0) \mid \text{age} < 75]$ rather than the marginal ATE; the estimand is conditional on being in the subgroup
    - After: Subset Y and A to the target subgroup before passing them to `tmle()`, so that the call estimates the **subgroup-specific ATE** $E[Y(1) - Y(0) \mid \text{age} < 75]$ and not the marginal ATE
19. Line 169
    - Before: The printed `ATE` element is the subgroup-specific risk difference $E[Y(1) - Y(0) \mid \text{age} < 75]$ with an influence-curve-based 95% CI. Because the demonstration data are random noise (Y was generated independently of A), the estimate here sits close to zero, which is the value the data-generating code built in. On real data you would report the subgroup point estimate and CI in its place.
    - After: The printed `ATE` element is the subgroup-specific risk difference $E[Y(1) - Y(0) \mid \text{age} < 75]$, with a 95% CI computed from the influence function. Because Y was generated independently of A in these illustrative data, the true subgroup effect is zero, and the estimate sits close to it. On real data you would report the subgroup point estimate and its CI.
20. Line 171
    - Before: Its limits are that it does not produce a continuous CATE curve, and that it asks the analyst to prespecify subgroups large enough to support an estimate in each.
    - After: Its limits are that it does not produce a continuous CATE curve, and that it asks you to prespecify subgroups large enough to support an estimate in each.
21. Line 177
    - Before: When the modifier $V$ is continuous, the analyst often wants the entire CATE curve, $CATE(v) = E[Y(1) - Y(0) \mid V = v]$, rather than the effect within a single bin.
    - After: When the modifier $V$ is continuous, you often want the entire CATE curve, $CATE(v) = E[Y(1) - Y(0) \mid V = v]$, rather than the effect within a single bin.
22. Line 185
    - Before: Prespecified subgroup analysis answers the question *given these subgroups, where is the effect larger?* Exploratory work asks something that comes before that: *which covariates drive heterogeneity in the first place?* Two modern tools take that on, and both are tools for discovering heterogeneity rather than confirmatory estimators of effect modification.
    - After: Prespecified subgroup analysis answers the question *given these subgroups, where is the effect larger?* Exploratory work asks an earlier question: *where does the effect vary, and which covariates drive the variation?* Causal forests and treatment-effect variable importance answer that question, and both discover heterogeneity. Neither is a confirmatory estimator of effect modification.
23. Line 187
    - Before: Each tree searches across the covariates for the splits that maximize treatment-effect heterogeneity, so the subgroups are found by the data rather than named by the analyst.
    - After: Each tree searches across the covariates for the splits that maximize treatment-effect heterogeneity, so the data find the subgroups and you do not name them.
24. Line 195
    - Before: These tools come with weaker inferential guarantees than the average effect does, and the reason is deeper than sample size. The full CATE function, the treatment effect at every covariate value, is not a *pathwise-differentiable* parameter. Unlike the average treatment effect, it cannot be written so that a single influence function describes how it responds to small changes in the data distribution, and that property is what delivers ordinary root-$n$ confidence intervals. No general plug-in estimator of the entire CATE surface comes with valid confidence intervals. The principled tools in this chapter therefore target pathwise-differentiable *summaries* of the CATE instead of attaching confidence intervals directly to an estimated CATE surface: a subgroup-specific average effect, a projection of the CATE onto a few basis functions, or the variance-contribution parameter of te-VIM.
    - After: An estimator of the full CATE function, such as a causal forest, comes with weaker inferential guarantees than an estimator of the average treatment effect, and the reason is deeper than sample size. The average treatment effect is a *pathwise-differentiable* parameter, which means it has an influence function, a single function that describes how the parameter responds to small changes in the data distribution, and that function is what delivers ordinary root-$n$ confidence intervals. The full CATE function, the treatment effect at every covariate value, is not pathwise-differentiable and has no influence function, and no general plug-in estimator of it comes with valid confidence intervals. The principled tools in this chapter therefore do not attach confidence intervals directly to an estimated CATE function. They target pathwise-differentiable *summaries* of it: a subgroup-specific average effect, a projection of the CATE onto a few basis functions, or the variance-contribution parameter of te-VIM.
25. Line 262
    - Before: The estimated CATEs scatter far more widely than the effect itself (@fig-cate-riskscore).
    - After: The estimated CATEs scatter far more widely than the true effects, which differ between patients above and below a risk score of zero by only 0.1 on the log-odds scale (@fig-cate-riskscore).
26. Line 268
    - Before: Li and colleagues [@li2026tevim] developed a TMLE for that parameter ([arXiv:2309.13324](https://arxiv.org/abs/2309.13324)) that, like the one-step estimator, comes with confidence intervals.
    - After: Li and colleagues [@li2026tevim] developed a TMLE of that contribution ([arXiv:2309.13324](https://arxiv.org/abs/2309.13324)). It comes with confidence intervals, as does a one-step estimator of the same quantity.
27. Line 280
    - Before: Naive plug-in estimation of $\Theta_s$ can be badly biased, because $\tau$ and $\tau_s$ are themselves estimated from the data. Working from the efficient influence function for $\Theta_s$, Li and colleagues compare three estimators: a simple substitution (SS) estimator, a one-step estimating-equation (EE) estimator, and a TMLE [@li2026tevim]. The TMLE and EE estimators are doubly robust and admit influence-function-based standard errors, so the analyst gets a confidence interval for the importance of each candidate modifier rather than a ranking alone.
    - After: A substitution estimator, which plugs the estimated $\tau$ and $\tau_s$ into the formula for $\Theta_s$, can be badly biased, because both are themselves estimated from the data. Working from the efficient influence function for $\Theta_s$, Li and colleagues compare three estimators: a simple substitution (SS) estimator, a one-step estimator (labeled EE, for estimating equation, in the `te_vim` code), and a TMLE [@li2026tevim]. The TMLE and one-step estimators are doubly robust and admit influence-function-based standard errors, so you get a confidence interval for the importance of each candidate modifier and not only a ranking.
28. Line 282
    - Before: The te-VIM estimator complements causal forests on three counts. It targets a clearly defined causal parameter instead of a heuristic split-frequency count. It gives confidence intervals under flexible nuisance estimation. And because $\Theta_s$ is on the squared-CATE scale, analysts can compare the relative importance of candidate modifiers directly.
    - After: Unlike the forest's split-frequency ranking, te-VIM targets a clearly defined causal parameter and gives confidence intervals under flexible nuisance estimation, and because $\Theta_s$ is on the squared-CATE scale, analysts can compare the relative importance of candidate modifiers directly.
29. Line 331
    - Before: The output is a forest-plot-ready table with one $\Theta_s$ estimate, and a 95% CI, per candidate modifier, separately for the substitution, one-step, and TMLE estimators. Analysts usually read the TMLE or EE columns and keep the SS column as a check on the other two.
    - After: The output is a table with one $\Theta_s$ estimate and a 95% CI for each candidate modifier from each of the three estimators (SS, EE, and TMLE), ready to plot as estimates with intervals. Analysts usually read the TMLE or one-step estimates and keep the SS estimate as a check on the other two.
30. Line 346
    - Before: Confirmatory inference then comes from TMLE within subgroups defined by the most important modifier, estimated in independent data or prespecified for a follow-up study, because subgroups chosen by looking at the same data are not confirmatory.
    - After: For confirmatory inference, define subgroups by the most important modifier, then either run TMLE within them in independent data or prespecify them for a follow-up study, because an effect estimated in the data that suggested the subgroup is not confirmatory.
31. Line 378
    - Before: They are a summary of the estimated CATEs, not an estimate of a causal contrast between two prespecified subgroups: splitting at the median of the same estimates that defined the groups separates them to some degree even when the true effect is constant. So the groups are exploratory.
    - After: They summarize the estimated CATEs and do not estimate a causal contrast between two prespecified subgroups. Because the same estimates define the groups and supply their means, the two means differ to some degree even when the true effect is constant, and the groups are therefore exploratory.
32. Line 384
    - Before: Causal forests suit the case where you want the data to show you where heterogeneity sits, especially when an individual-level CATE surface is worth visualizing. te-VIM answers *which covariates drive heterogeneity* with a ranking that carries confidence intervals, for a binary or modest-cardinality treatment.
    - After: Causal forests suit the case where you want the data to show you where heterogeneity sits, especially when an individual-level CATE surface is worth visualizing. For a binary or modest-cardinality treatment, te-VIM answers *which covariates drive heterogeneity* with a ranking that carries confidence intervals.
33. Line 384
    - Before: The strongest analyses combine these: a discovery tool to rank candidate modifiers, a causal forest or visualization step to inspect the leading modifiers, and TMLE within subgroups prespecified before the discovery step, or confirmed in new data, for confirmatory inference.
    - After: The strongest analyses combine these: a discovery tool to rank candidate modifiers, a causal forest or visualization step to inspect the leading modifiers, and, for confirmatory inference, TMLE within subgroups that were prespecified before the discovery step or, for subgroups the discovery step suggested, TMLE in independent data.
34. Line 398
    - Before: Subgroup effects should not be ranked mechanically unless they are estimated on the same scale, for the same target population, over the same follow-up period, and with comparable support [@westreich2013table2].
    - After: Do not rank subgroup effects mechanically unless you estimated them on the same scale, for the same target population, over the same follow-up period, and with comparable support [@westreich2013table2].
35. Line 398
    - Before: Before reporting one subgroup as the place where the drug works best, confirm that the comparison is anchored to a single estimand and a single target population.
    - After: (deleted)
36. Line 404
    - Before: Heterogeneity only means something against an average, so the population effect and the CATE surface belong in the same report.
    - After: A reader can judge how much the CATEs vary only by comparing them with the ATE, so report the ATE and the estimated CATEs together.
37. Line 427
    - Before: TMLE gives a doubly robust estimate of the population-level effect, with an efficient confidence interval when both the outcome and propensity models are estimated well. The causal forest gives individual-level estimated CATEs for exploring how effects vary. te-VIM (@sec-em-tevim) then supplies an inferentially principled ranking of which covariates contribute most to that variation.
    - After: TMLE estimates the ATE. The estimator is doubly robust, and its confidence interval is efficient when both the outcome and propensity models are estimated well. The forest's individual-level CATE estimates show how the effect varies around the ATE. te-VIM (@sec-em-tevim), which this example does not run, would add a ranking, with confidence intervals, of the covariates that contribute most to that variation.
38. Line 433
    - Before: Effect modification matters clinically in the highly active antiretroviral therapy (HAART) cohort because the benefit of treatment may vary across patient characteristics. Patients with very low baseline CD4 counts face the highest mortality risk and may see the largest absolute risk reduction from HAART, while patients with higher CD4 at baseline have less room to benefit.
    - After: In the highly active antiretroviral therapy (HAART) cohort, patients with very low baseline CD4 counts face the highest mortality risk and may see the largest absolute risk reduction from HAART, while patients with higher CD4 at baseline have less room to benefit.
39. Line 435
    - Before: Two groups, rather than many fine bins, keep each stratum large enough to support a within-stratum effect estimate. That is the first defense against the positivity problem described in @sec-em-identification.
    - After: We use two subgroups rather than many narrow ones so that each is large enough to support an effect estimate, which is the first defense against the positivity problem described in @sec-em-identification.
40. Line 437
    - Before: Positivity comes first, before anything is estimated, and it has to be checked inside each stratum separately.
    - After: Before you estimate anything, check positivity, and check it inside each subgroup separately.
41. Line 437
    - Before: The diagnostic below refits the propensity model within each CD4 group and reports the size of each treatment arm, the number of deaths, and the range of within-stratum propensity scores.
    - After: The diagnostic below fits the propensity model separately within each CD4 subgroup and reports, for that subgroup, the size of each treatment arm, the number of deaths, and the range of the estimated propensity scores.
42. Line 470
    - Before: In this cohort neither stratum strains positivity. HAART is more common in the low-CD4 stratum, but `r positivity_by_group$low_cd4$n_untreated` of its `r positivity_by_group$low_cd4$n` patients are untreated, and its estimated propensity scores run from `r positivity_by_group$low_cd4$ps_min` to `r positivity_by_group$low_cd4$ps_max`, none of them near 1.
    - After: In this cohort neither subgroup strains positivity. HAART is more common in the low-CD4 subgroup, but `r positivity_by_group$low_cd4$n_untreated` of its `r positivity_by_group$low_cd4$n` patients are untreated, and its estimated propensity scores run from `r positivity_by_group$low_cd4$ps_min` to `r positivity_by_group$low_cd4$ps_max`, none of them near 1.
43. Line 470
    - Before: A subgroup whose CATE rests on a few untreated patients is fragile no matter which estimator you use.
    - After: When a subgroup has only a few untreated patients, its CATE estimate is fragile no matter which estimator you use.
44. Line 498
    - Before: With only `r sum(haart_baseline$died)` deaths spread across `r format(nrow(haart_baseline), big.mark = ",")` patients, the per-stratum event counts are small, so the confidence intervals from this code would be wide and a rich Super Learner library can overfit. Three practical rules follow.
    - After: With only `r sum(haart_baseline$died)` deaths spread across `r format(nrow(haart_baseline), big.mark = ",")` patients, the event counts in each subgroup are small, so the confidence intervals from this code would be wide and a rich Super Learner library can overfit.
45. Line 498
    - Before: Run the positivity diagnostic in every stratum, and drop (or explicitly flag as extrapolation) any subgroup with a near-empty treatment arm. And report the overall ATE alongside the subgroup estimates, so a reader can see how far each CATE departs from the average and judge whether that departure is signal or sparse-data noise.
    - After: Run the positivity diagnostic in every subgroup, and drop (or explicitly flag as extrapolation) any subgroup with a near-empty treatment arm. Report the overall ATE alongside the subgroup estimates, so a reader can see how far each CATE departs from the average and judge whether that departure is signal or sparse-data noise.
46. Line 507
    - Before: Use TMLE for confirmatory subgroup effects, causal forests for exploratory CATE surfaces, and te-VIM for inferential ranking of candidate modifiers.
    - After: Use TMLE in prespecified subgroups for confirmatory subgroup effects, causal forests for exploratory CATE surfaces, and te-VIM for inferential ranking of candidate modifiers.
47. Line 510
    - Before: - Effect modification (this chapter) and causal interaction (@sec-interactions-rwe) answer related but distinct scientific questions, and the two chapters are complementary.
    - After: - Effect modification (this chapter) and causal interaction (@sec-interactions-rwe) answer related but distinct scientific questions.
48. Line 515
    - Before: That is the setting of individualized treatment rules and policy learning, and the CATE machinery in this chapter (TMLE for prespecified subgroups, causal forests, treatment-effect variable importance) is its input.
    - After: Optimal treatment rules and policy learning answer that question, and they take as input the CATE methods in this chapter (TMLE for prespecified subgroups, causal forests, treatment-effect variable importance).
49. Line 541
    - Before: To treat it as confirmatory, you would need to prespecify this subgroup in a new study or validation dataset, with appropriate multiplicity correction.
    - After: To treat it as confirmatory, you would need to prespecify this subgroup in a new study or validation dataset and apply an appropriate multiplicity correction.
50. Line 548
    - Before: When you slice the data into subgroups, the sample size in each stratum shrinks, so it becomes increasingly likely that some confounder-by-treatment combinations have zero or near-zero representation.
    - After: When you slice the data into subgroups, each subgroup holds fewer patients, so it becomes increasingly likely that some confounder-by-treatment combinations have zero or near-zero representation within it.
51. Line 553
    - Before: What is the main difference between TMLE, causal forests, and te-VIM for studying effect modification?</strong></summary>
    - After: What is the main difference between TMLE in prespecified subgroups, causal forests, and te-VIM for studying effect modification?</strong></summary>
52. Line 555
    - Before: TMLE is designed for confirmatory inference on prespecified subgroups or estimands.
    - After: TMLE in prespecified subgroups is designed for confirmatory inference about a prespecified estimand.
53. Line 555
    - Before: It targets a specific causal parameter (the contribution of each candidate modifier to the variance of the CATE) and estimates it with TMLE or a one-step estimator that supplies confidence intervals, valid when the modifier does contribute. The strongest analyses use all three: te-VIM to rank candidate modifiers, causal forests to visualize heterogeneity along the leading modifiers, and TMLE, in new data or on prespecified subgroups, for confirmatory subgroup-specific effects.
    - After: It targets a specific causal parameter (the contribution of each candidate modifier to the variance of the CATE) and estimates it with TMLE or a one-step estimator. Both supply confidence intervals, which are valid when the modifier does contribute. The strongest analyses use all three: te-VIM to rank candidate modifiers, causal forests to visualize heterogeneity along the leading modifiers, and TMLE to estimate confirmatory subgroup-specific effects, in prespecified subgroups or, for subgroups that discovery suggested, in new data.
54. Line 561
    - Before: @sec-advanced-diagnostics adds the checks that show whether the identifiability and modeling assumptions behind either kind of analysis are credible enough to support it.
    - After: The checks of @sec-advanced-diagnostics apply to either kind of analysis: they show whether its identifiability and modeling assumptions are credible enough to support it.

## Estimating Interactions in Real-World Evidence Research (`03-04b-interactions-rwe.qmd`)

1. Line 49
    - Before: The interaction parameter is then the contrast between that joint intervention and the sum of the two single-exposure interventions.
    - After: The interaction parameter then compares the effect of that joint intervention with the sum of the effects of the two single-exposure interventions.
2. Line 56
    - Before: The same data can show interaction on one scale and none on the other, and neither scale is the real one: each answers a different question, so the scale has to travel with the claim. An example makes the difference concrete. A cohort study may find that an antihypertensive halves stroke risk in low-risk patients (relative risk 0.5) and also halves it in high-risk patients (relative risk 0.5).
    - After: The same data can show interaction on one scale and none on the other. Neither scale is the correct one, because each answers a different question, so every claim of interaction has to name its scale. Suppose a cohort study finds that an antihypertensive halves stroke risk in patients who also take a statin (relative risk 0.5) and halves it in patients who do not (relative risk 0.5).
3. Line 56
    - Before: On the additive scale the absolute risk reduction is much larger in the high-risk group, and that is what determines who should be treated first.
    - After: If the statin lowers stroke risk on its own, patients who do not take it start from a higher risk, so the same halving prevents more strokes among them. On the additive scale the two drugs therefore interact, and that absolute difference is what a treatment decision turns on.
4. Line 58
    - Before: Interaction estimates are what turn "treatment works on average" into "treat these patients first." They also carry the etiologic information in joint-exposure questions such as environmental tobacco smoke combined with occupational asbestos, or a drug's safety profile in patients with and without a baseline comorbidity.
    - After: Interaction estimates are what turn "treatment works on average" into "treat these patients first." They also carry the etiologic information in joint-exposure questions such as environmental tobacco smoke combined with occupational asbestos, or a drug's safety profile with and without a second medication.
5. Line 88
    - Before: If either exposure is preventive, recode so the lowest-risk stratum is the reference before computing them (see @sec-rwe-scales).
    - After: If either exposure is preventive, recode so the lowest-risk cell is the reference before computing them (see @sec-rwe-scales).
6. Line 100
    - Before: | Do two joint interventions combine super-additively on the risk scale? | Additive interaction contrast | $\psi_{\text{add}} = p_{11} - p_{10} - p_{01} + p_{00}$ | "Joint exposure produces $\psi_{\text{add}}$ additional events per person beyond what the two effects would predict separately" |
    - After: | Do the two exposures combine super-additively on the risk scale? | Additive interaction contrast | $\psi_{\text{add}} = p_{11} - p_{10} - p_{01} + p_{00}$ | "Joint exposure produces $\psi_{\text{add}}$ additional events per person beyond what the two effects would predict separately" |
7. Line 128
    - Before: **The coefficient confounds estimation with model specification.** Move one covariate in or out and the interaction coefficient can shift. A causal estimand defined from potential outcomes does not depend on whether you used a polynomial or a spline for $W_1$.
    - After: **The coefficient changes with the model specification.** Move one covariate in or out and the interaction coefficient can shift. A causal estimand defined from potential outcomes does not depend on whether you used a polynomial or a spline for a continuous confounder.
8. Line 136
    - Before: | Coding sensitivity | High when one exposure is preventive; the lowest-risk stratum should be the reference | Lower, but still requires an explicit reference |
    - After: | Coding sensitivity | High when one exposure is preventive; the lowest-risk cell should be the reference | Lower, but still requires an explicit reference |
9. Line 140
    - Before: Write the estimand down before you write the model. If you cannot describe what you are estimating in one sentence using potential outcomes, you are not yet ready to estimate it.
    - After: Before you fit a model, check that you can state the estimand in one sentence using potential outcomes.
10. Line 150
    - Before: For interaction work that discipline matters even more, because subgroup analyses are especially vulnerable to design errors that mimic real heterogeneity.
    - After: For interaction work that discipline matters even more, because comparisons across joint-exposure cells are especially vulnerable to design errors that mimic a real interaction.
11. Line 157
    - Before: - **Common time zero.** Both $A$ and $E$ must be treatment-naive at a shared eligibility date.
    - After: - **Common time zero.** Patients must be treatment-naive to both $A$ and $E$ at a shared eligibility date.
12. Line 165
    - Before: A recurring mistake in applied work is to compute an interaction contrast from *separately matched or stratified subgroup analyses*: within each level of $E$, match treated to untreated patients, estimate the treatment effect in each matched set, and report the difference of the two as an "interaction." The result is not generally an interpretable causal interaction, for three reasons.
    - After: A recurring mistake in applied work is to compute an interaction contrast from *separately matched or stratified subgroup analyses*: within each level of $E$, match treated to untreated patients, estimate the treatment effect in each matched set, and report the difference of the two as an "interaction." There are three reasons why the result is not generally an interpretable causal interaction.
13. Line 165
    - Before: Confounding control is also uneven across exposure cells, so the interaction estimate inherits the worst stratum's failure.
    - After: Confounding control is also uneven across exposure cells, so the interaction estimate inherits the worst cell's failure.
14. Line 171
    - Before: Identification restates the assumptions of @sec-roadmap in joint-treatment form [@hernan2025whatif; @petersen2014causal]:
    - After: To identify the four counterfactual means, we need the assumptions of @sec-roadmap to hold for the joint exposure $(A, E)$ [@hernan2025whatif; @petersen2014causal]:
15. Line 174
    - Before: - **Exchangeability for the joint treatment.** Given the measured confounders $W$, the joint exposure $(A, E)$ is independent of all four potential outcomes $Y^{a, e}$.
    - After: - **Exchangeability for the joint exposure.** Given the measured confounders $W$, the joint exposure $(A, E)$ is independent of all four potential outcomes $Y^{a, e}$.
16. Line 175
    - Before: - **Positivity for the joint treatment.** Every covariate pattern in the target population has positive probability of every joint exposure level:
    - After: - **Positivity for the joint exposure.** Patients with every covariate pattern in the target population have a positive probability of each of the four joint exposures:
17. Line 180
    - Before: Asking for support for a joint exposure conditions on more, which is why the requirement gets harder. For a binary $A$ and a binary $E$, the analysis must learn about four joint exposure states, and the number of cells grows as the product of the number of levels of each exposure while the data available per cell shrink. If very few patients occupy one cell, or if co-exposed patients look clinically unlike everyone else, the estimate for that state rests on extrapolation from the outcome regression.
    - After: For a joint exposure you ask whether $A$ has support given both $W$ and $E$. Because you now condition on $E$ as well as $W$, the requirement is harder to meet than it is for $A$ alone. A binary $A$ and a binary $E$ give four joint-exposure cells. When an exposure has more than two levels, the number of cells is the number of levels of $A$ times the number of levels of $E$, and each cell holds fewer patients. If very few patients occupy one cell, or if co-exposed patients look clinically unlike everyone else, the estimate for that cell rests on extrapolation from the outcome regression.
18. Line 189
    - Before: The few of those patients who did start HAART then carry very large inverse-probability weights and dominate the estimate.
    - After: The few heavy drinkers with a near-zero propensity who started HAART anyway then carry very large inverse-probability weights and dominate the estimate for the doubly exposed cell.
19. Line 189
    - Before: The same failure appears as a frailty-by-treatment interaction in which almost no frail patients receive aggressive therapy: within the frail stratum, no estimator can recover $E[Y^1 \mid \text{frail}]$ from the data.
    - After: The same failure occurs in effect modification analyses. When almost no frail patients receive aggressive therapy, no estimator can recover $E[Y^1 \mid \text{frail}]$ from the data.
20. Line 202
    - Before: When the cells are sparse, no estimator, however sophisticated, can manufacture identifiability that the data do not support. That is also why collaborative TMLE (C-TMLE; @sec-rwe-ctmle) is worth running as a sensitivity analysis when the propensity model is fragile.
    - After: When the data do not support a cell, no estimator can identify that cell's mean. Because estimates from sparse cells are sensitive to the propensity model, collaborative TMLE (C-TMLE; @sec-rwe-ctmle) is worth running as a sensitivity analysis when that model is fragile.
21. Line 212
    - Before: It begins with the four mean counterfactual outcomes $p_{00}, p_{10}, p_{01}, p_{11}$ under the joint exposure conditions, and $\psi_{\text{add}}$ is a contrast of those four means.
    - After: It begins with the four mean counterfactual outcomes $p_{00}, p_{10}, p_{01}, p_{11}$ under the four joint regimes, and $\psi_{\text{add}}$ is a contrast of those four means.
22. Line 226
    - Before: Interaction amplifies two problems that targeted learning is built to handle, model misspecification and sparse data, though no estimator can repair a positivity violation. Misspecification matters more here because an interaction is a difference of differences of fitted values, so small functional-form errors that are invisible in a main effect can dominate it.
    - After: Targeted learning is built to handle two problems that interaction amplifies, model misspecification and sparse data. It cannot repair a positivity violation, and neither can any other estimator. Misspecification matters more here because an interaction is a difference of differences of fitted values, and a small functional-form error that would be invisible in a main effect can dominate that difference of differences.
23. Line 235
    - Before: **Apply the TMLE update.** Estimate the treatment mechanisms $g_E(E \mid W)$ and $g_A(A \mid E, W)$ with Super Learner, build the clever covariate for each joint regime, and update $Q$ along the least-favorable submodel so that the targeted means $\widehat p_{ae}^*$ solve the efficient influence-function equation.
    - After: **Apply the TMLE update.** Estimate the propensity score for each exposure, $g_E(E \mid W)$ and $g_A(A \mid E, W)$, with Super Learner, build the clever covariate for each joint regime, and update $Q$ along the least-favorable submodel so that the targeted means $\widehat p_{ae}^*$ solve the efficient influence-function equation.
24. Line 236
    - Before: **Inference from the influence curve.** $\psi_{\text{add}}$ is a linear contrast of four means, so its influence curve is the same linear combination of the four regime-specific influence curves, and a Wald interval follows from its empirical variance.
    - After: **Inference from the influence curve.** $\psi_{\text{add}}$ is a linear contrast of four means, so its influence curve is the same linear combination of the four regime-specific influence curves (the estimated influence functions, which `ltmle` returns as `IC`), and a Wald interval follows from the empirical variance of that combination.
25. Line 238
    - Before: For most applied interaction analyses, that sequence is all you need: estimate the nuisance functions with Super Learner using a modest library, target the four joint-regime means with TMLE, and take inference from the influence function.
    - After: For most applied interaction analyses, those five steps with a modest Super Learner library are all you need.
26. Line 244
    - Before: Scale dependence is a substantive claim about the exposures, not a methodological detail: it says how two exposures combine to produce risk.
    - After: When an interaction appears on one scale and not the other, that pattern describes how the two exposures combine to produce risk, so the scale is not a methodological detail.
27. Line 246
    - Before: A 2-percentage-point absolute risk reduction in a high-incidence subgroup is a much larger public-health benefit than the same relative-risk reduction in a low-incidence one [@basten2025additive; @vanderweele2014tutorial].
    - After: The same relative-risk reduction prevents more cases in a high-incidence subgroup than in a low-incidence one [@basten2025additive; @vanderweele2014tutorial].
28. Line 255
    - Before: Each estimate is a function of the target population over which its four counterfactual means are averaged, and different pairs define different observed support, rest on different parts of the data, and face different positivity limitations. Before ranking, confirm that the same target population, the same scale, the same follow-up and intervention definitions, and adequate support in all four cells apply to every pair.
    - After: Each estimate is a function of the target population over which its four counterfactual means are averaged, and different pairs are supported by different parts of the data and face different positivity limitations. Before ranking, confirm that every pair is estimated in the same target population, on the same scale, with the same follow-up and intervention definitions, and with adequate support in all four cells.
29. Line 259
    - Before: When one exposure is protective (HAART initiation, vaccination, guideline-adherent therapy), applying the unmodified RERI formula can produce values that look like antagonism but are a coding artifact. The remedy is mechanical, and the `interactionR` package applies it when you set `recode = TRUE`: **recode each exposure so that the lowest-risk joint stratum is the reference category before computing additive summaries** [@knol2011preventive; @vanderweele2014tutorial; @alli2021interactionr]. This is one of the most common mistakes in published RERI estimates.
    - After: When one exposure is preventive (HAART initiation, vaccination, guideline-adherent therapy), applying the unmodified RERI formula can produce values that look like antagonism but are a coding artifact. The remedy is mechanical: **recode each exposure so that the lowest-risk cell is the reference category before computing additive summaries** [@knol2011preventive; @vanderweele2014tutorial; @alli2021interactionr]. The `interactionR` package does this recoding when you set `recode = TRUE`. Skipping the recoding is one of the most common mistakes in published RERI estimates.
30. Line 265
    - Before: For interaction work that is the wrong default, for three reasons.
    - After: For three reasons, that is the wrong default for interaction work.
31. Line 273
    - Before: The second adds the TMLE update and influence-curve inference.
    - After: The second estimates the same four means with TMLE in `ltmle`, which fits its own outcome regression and adds the targeting step, and it takes a confidence interval from the influence curve.
32. Line 309
    - Before: This layer carries out steps 1 to 3 of the mapping in @sec-estimand-to-estimator.
    - After: This layer carries out the first three of the five steps in @sec-estimand-to-estimator.
33. Line 337
    - Before: Each of the four joint regimes can therefore be targeted in its own call, and the four targeted means and their influence curves combined afterward.
    - After: We therefore target each of the four joint regimes in its own call, and then combine the four targeted means and their influence curves.
34. Line 337
    - Before: Each `ltmle()` call fits its own outcome regression and treatment models with the library in `run_regime()`, which leaves out `SL.earth`, so the TMLE below is not an update of `Q_fit`.
    - After: Each `ltmle()` call fits its own outcome regression and propensity score models with the library in `run_regime()`, which leaves out `SL.earth`, so the TMLE below is not an update of `Q_fit`.
35. Line 405
    - Before: Collaborative TMLE (@sec-c-tmle) is not the first-line method for an interaction analysis. Standard TMLE with a curated Super Learner library is.
    - After: The first-line method for an interaction analysis is standard TMLE with a modest Super Learner library, not collaborative TMLE (@sec-c-tmle).
36. Line 405
    - Before: C-TMLE selects the propensity-score adjustment guided by whether it improves the bias-variance trade-off for the target parameter.
    - After: C-TMLE chooses among candidate propensity-score adjustments by whether each one improves the bias-variance trade-off for the target parameter.
37. Line 405
    - Before: Agreement between the two is reassuring. Material disagreement flags that the main estimate was being pulled by a fragile propensity model.
    - After: If the two estimates agree, that is reassuring, and if they differ materially, the difference flags that a fragile propensity model was pulling the main estimate.
38. Line 411
    - Before: The confirmatory-versus-exploratory discipline is the same as for effect modification (@sec-effect-modification and the Predictive Approaches to Treatment effect Heterogeneity (PATH) statement [@kent2020path]): before unblinding to the outcome, write down a small confirmatory set of exposure pairs chosen for clinical or biological reasons, give those formal inference with multiplicity control, and label everything else exploratory. Simultaneous-inference methods for several targeted subgroup or interaction parameters make confirmatory work with more than a handful of contrasts tractable [@wei2023simultaneous].
    - After: Separate confirmatory from exploratory work before you look at the outcome, as in the analysis of effect modification (@sec-effect-modification) and in the Predictive Approaches to Treatment effect Heterogeneity (PATH) statement [@kent2020path]. Write down a small confirmatory set of exposure pairs chosen for clinical or biological reasons, give those formal inference with multiplicity control, and label everything else exploratory. When the confirmatory set holds more than a handful of contrasts, use simultaneous-inference methods for several targeted subgroup or interaction parameters to keep it tractable [@wei2023simultaneous].
39. Line 443
    - Before: - **Promoting an exploratory screen to a confirmatory claim.** A pair that "popped out" of a screen must be replicated before it informs a decision.
    - After: - **Promoting an exploratory screen to a confirmatory claim.** An interaction that an exploratory screen flags has to be replicated before it informs a decision.
40. Line 465
    - Before: Findings from them should be replicated or prespecified before being treated as confirmatory, in the same way that treatment-effect variable importance (@sec-em-tevim) feeds into confirmatory work on effect modification.
    - After: Treat what they find as hypotheses. Before you report a finding from these tools as confirmatory, replicate it or prespecify it for a later analysis. A variable flagged by treatment-effect variable importance (@sec-em-tevim) moves into confirmatory work on effect modification in the same way.
41. Line 480
    - Before: | Inference | Influence-function standard errors for the contrast; cross-fitting for aggressive learners | Wald tests on derived contrasts assuming independence |
    - After: | Inference | Compute the standard error of the contrast from its influence curve, and cross-fit when the learners are aggressive | Wald tests that treat the four regime estimates as independent |
42. Line 492
    - Before: ### Longitudinal TMLE for sustained-treatment interactions
    - After: ### Longitudinal TMLE for a sustained treatment across baseline strata
43. Line 494
    - Before: In longitudinal work the question often becomes *does the effect of a sustained treatment strategy differ across baseline strata?* Strictly, that is effect modification in the sense of @sec-effect-modification, because a joint-intervention interaction would set both exposures as sustained strategies.
    - After: In longitudinal work the question often becomes *does the effect of a sustained treatment strategy differ across baseline strata?* Strictly, that is effect modification in the sense of @sec-effect-modification, because only the treatment is intervened on. To estimate a causal interaction, you would intervene on both exposures, each as a sustained strategy.
44. Line 514
    - Before: The same four `ltmle` calls then return the four counterfactual cumulative incidences $F^{a,e}(t^*)$, and $\psi_{\text{add}}(t^*)$, RERI, and the influence-curve interval follow from them as above. For continuous or time-varying exposures, `lmtp_tmle()` from `lmtp` with `outcome_type = "survival"` and a shift function for each exposure plays the same role [@diaz2021lmtp; @williams2025lmtp].
    - After: The same four `ltmle` calls then return the four counterfactual cumulative incidences $F^{a,e}(t^*)$. From those, compute $\psi_{\text{add}}(t^*)$, RERI, and the influence-curve interval as above. For continuous or time-varying exposures, use `lmtp_tmle()` from `lmtp` in place of `ltmle`, called with `outcome_type = "survival"` and a shift function for each exposure [@diaz2021lmtp; @williams2025lmtp].
45. Line 518
    - Before: An alternative is a marginal structural model (MSM) with the modifier entering as an interaction term.
    - After: Instead of fitting longitudinal TMLE separately within each level of the modifier, you can fit one marginal structural model (MSM) that includes the modifier and its product with treatment.
46. Line 518
    - Before: Its interaction coefficient is therefore a parameter of the marginal counterfactual distribution rather than of any conditional outcome model, and TMLE for MSMs targets that coefficient directly (the MSM facilities in `ltmle` support this). Be explicit about which regimes the MSM indexes, whether the modifier is baseline or time-varying, and whether it is parameterized on the additive or multiplicative scale.
    - After: The coefficient on the product term is therefore a parameter of the marginal counterfactual distribution rather than of any conditional outcome model, and TMLE for MSMs targets that coefficient directly (the MSM facilities in `ltmle` support this). Be explicit about which regimes the MSM indexes, whether the MSM is parameterized on the additive or the multiplicative scale, and whether the modifier is baseline or time-varying.
47. Line 526
    - Before: Interaction analyses in real-world evidence research are easy to get wrong and demanding to get right. What they need is a change of workflow, not a single new estimator.
    - After: For an interaction analysis in real-world evidence research, you change the workflow instead of adding one new estimator:
48. Line 538
    - Before: *How do we know the analysis is trustworthy?* is taken up by @sec-advanced-diagnostics, which adds identifiability checks, nuisance-model assessment, and positivity diagnostics, and by @sec-sensitivity-analysis, which adds quantitative bias analysis. *What should we do with the heterogeneity?* leads to @sec-optimal-regimes, which adds treatment rules that assign therapy as a function of covariates.
    - After: The first is whether the analysis is trustworthy, and the tools for answering it are ones you have already met: the identifiability checks, nuisance-model assessment, and positivity diagnostics of @sec-advanced-diagnostics and the quantitative bias analysis of @sec-sensitivity-analysis. The second is what to do when the effect differs across patients, and @sec-optimal-regimes takes that up next with treatment rules that assign therapy as a function of covariates.

## Optimal Treatment Regimes and Policy Learning (`03-04c-optimal-treatment-regimes.qmd`)

1. Line 23
    - Before: The question here is the decision that follows: given what we can measure about a patient before treatment starts, what should we do, and how much better off would the population be if everyone followed that rule?
    - After: The question here is the decision that follows: given what we can measure about a patient before treatment starts, what rule should decide treatment, and how much better off would the population be if everyone were treated under it?
2. Line 39
    - Before: (nothing; text added)
    - After: The literature also calls a treatment rule a treatment regime or a policy, and those words appear here in the names of methods and packages.
3. Line 41
    - Before: A good rule is not obvious even when the CATE is known, because three separate requirements act on it at once.
    - After: Knowing the CATE does not settle the rule, because a good rule has to meet three requirements at once.
4. Line 41
    - Before: And the benefit of following it has to be estimated on data other than the data that produced it.
    - After: And what following the rule achieves has to be estimated on data other than the data used to learn the rule.
5. Line 52
    - Before: The **optimal rule** $d^{*}$ is the rule with the best value among those we are willing to consider, so being optimal is relative to two choices made before any estimation: the outcome whose value is compared, and the class of rules allowed.
    - After: The **optimal rule** $d^{*}$ is the rule with the best value among those we are willing to consider, so which rule is optimal depends on two choices made before any estimation: the outcome on which the rules are compared, and the class of rules allowed.
6. Line 56
    - Before: If any rule based on the baseline covariates is allowed, the rule that maximizes value is the **treat-if-benefit** rule: treat the patients whose $\tau(W)$ points in the helpful direction, and withhold treatment from the rest.
    - After: If any rule based on the baseline covariates is allowed, the best value belongs to the **treat-if-benefit** rule, which treats the patients whose $\tau(W)$ points in the helpful direction and withholds treatment from the rest.
7. Line 56
    - Before: In the HIV example, if starting HAART lowers a patient's predicted mortality the rule starts it, and if the predicted effect is nil or unfavorable, it does not.
    - After: In the HIV example, the rule starts HAART for a patient whose estimated $\tau(W)$ is negative (lower mortality with HAART) and defers it for a patient whose estimated $\tau(W)$ is zero or positive.
8. Line 63
    - Before: Conditioning on a consequence of treatment also reintroduces the bias of @sec-estimand.
    - After: Conditioning on a consequence of treatment also brings back the collider bias that @sec-estimand describes for comparisons among survivors.
9. Line 65
    - Before: The check therefore has to be run group by group, on the groups the rule itself creates.
    - After: The check therefore has to be run separately in each of the groups the rule itself creates.
10. Line 70
    - Before: Thresholding an estimated CATE is the shorter path, because the estimate is already in hand from @sec-effect-modification. Fit the conditional treatment effect with Super Learner or a causal forest, then treat wherever the estimated benefit is favorable. This reuses tools the earlier chapters already cover, and the resulting rule is easy to explain.
    - After: Of the two approaches to learning a rule, thresholding an estimated CATE is the shorter, because it reuses the estimators of @sec-effect-modification. Estimate the CATE with Super Learner or a causal forest, then treat the patients whose estimated CATE is favorable. The resulting rule is easy to explain.
11. Line 74
    - Before: The two routes answer different parts of the problem.
    - After: The two approaches answer different parts of the problem.
12. Line 74
    - Before: Policy learning turns that into a rule a clinic could deploy, and it protects against reading too much into a noisy prediction for one patient.
    - After: Policy learning searches for a rule a clinic could deploy, and because the search does not pass through each patient's estimated CATE, it protects against reading too much into a noisy prediction for one patient.
13. Line 79
    - Before: A rule on its own says nothing about how much good following it would do. That is what its value reports. The value $V(d)$ is itself a causal estimand, estimated with the same doubly robust estimators used for the average treatment effect. For a binary treatment and a rule assigning $d(W) \in \{0,1\}$, the augmented estimator starts from the outcome model's prediction under the treatment the rule assigns.
    - After: Because the value $V(d)$ is a causal estimand, the doubly robust estimators used for the average treatment effect also estimate it. For a binary treatment and a rule assigning $d(W) \in \{0,1\}$, the augmented inverse probability weighting (AIPW) estimator of @sec-doubly-robust-tmle starts from the outcome model's prediction under the treatment the rule assigns.
14. Line 85
    - Before: In practice, estimate the value of three policies on one scale: treat everyone, treat no one, and the learned rule. All three are valued in the same population with the same nuisance models, so the differences between them come from the policies alone. The difference between the learned rule and treat-all answers the question a guideline committee actually has, which is whether individualizing the decision improves on a blanket policy at all.
    - After: In practice, estimate the value of three rules (treat-all, treat-none, and the learned rule) in the same population and with the same nuisance models, so that the differences between the three values come from the rules alone. The difference between the learned rule and treat-all answers the question a guideline committee actually has, which is whether individualizing the decision improves on a blanket rule at all.
15. Line 87
    - Before: Where the true benefit is exactly zero the optimal decision is undefined, because treating and not treating give the same outcome, so noise alone decides which way the estimated rule points. When patients with zero benefit make up a nonzero share of the population, the value of the optimal rule becomes a non-smooth, or non-regular, target, and naive confidence intervals for it are too narrow.
    - After: Where the true benefit is exactly zero the optimal decision is not unique, because treating and not treating give the same outcome, so noise alone decides which way the estimated rule points. When patients with zero benefit make up a nonzero share of the population, the value of the optimal rule becomes a non-smooth, or non-regular, target, and the usual Wald confidence intervals for it are too narrow.
16. Line 87
    - Before: For an applied analysis this has two consequences: use those methods in place of a plug-in interval, and report which patients sit near the decision boundary, because those are the patients for whom the rule is least certain.
    - After: For an applied analysis this has two consequences: use those methods in place of the usual Wald interval, and report which patients sit near the decision boundary, because those are the patients for whom the rule is least certain.
17. Line 92
    - Before: The plan has three steps: estimate each patient's benefit, turn it into a rule, and value the rule against the blanket policies.
    - After: The plan has three steps: estimate each patient's benefit, turn it into a rule, and value the rule against the blanket rules.
18. Line 113
    - Before: The first step asks who is predicted to benefit. A causal forest estimates each patient's effect of HAART on death, and thresholding those estimates at zero gives the treat-if-benefit rule.
    - After: The first two steps use a causal forest to estimate the effect of HAART on death for each patient, and then threshold those estimates at zero, which gives the treat-if-benefit rule.
19. Line 124
    - Before: `median estimated benefit` = round(median(tau_hat), 4))
    - After: `median estimated effect on mortality` = round(median(tau_hat), 4))
20. Line 129
    - Before: "Estimated conditional average treatment effects of HAART on death during follow-up, one per patient, from the causal forest's out-of-bag predictions.
    - After: "The causal forest's out-of-bag estimate of each patient's conditional average treatment effect of HAART on death during follow-up.
21. Line 142
    - Before: The second step asks what the rule would achieve. Value it with the augmented estimator above, using a propensity model and an outcome model for the two nuisance functions. The helper values any 0/1 rule on any subset of patients, which the held-out evaluation below needs.
    - After: The third step values that rule with the augmented estimator above, using a propensity model and an outcome model for the two nuisance functions. The function `value_of()` in the next chunk takes any 0/1 rule and any subset of patients, because the held-out evaluation below values a rule on part of the cohort.
22. Line 164
    - Before: Read these as mortality risks under each policy, so lower is better.
    - After: Read these as mortality risks under each rule, so lower is better.
23. Line 164
    - Before: The CATE rule lands at essentially the same risk as treating everyone. With `r sum(Y)` deaths in `r format(nrow(hb), big.mark = ",")` patients that is all the data can support: there is not enough information in this cohort to improve on the blanket policy.
    - After: The treat-if-benefit rule (`CATE rule` in the output) gives essentially the same risk as treating everyone. With `r sum(Y)` deaths in `r format(nrow(hb), big.mark = ",")` patients, this cohort does not hold enough information to learn a rule that improves on treating everyone.
24. Line 184
    - Before: The tree was chosen to maximize value on the same patients it is now being valued on, so the comparison rewards it for fitting this cohort's noise.
    - After: The tree was chosen because it had the best estimated value in these patients, and it is now being valued on the same patients, so the comparison rewards it for fitting this cohort's noise.
25. Line 207
    - Before: The same procedure produced both numbers, on the same cohort, with the same depth of tree. Only the patients used for the valuation differ between the two.
    - After: Both numbers come from the same procedure, on the same cohort, with the same depth of tree, and differ only in which patients the tree is valued on. Valued on the patients that selected it, the tree has an estimated risk of death of `r sprintf("%.4f", mean(in_sample))`. Valued on patients it never saw, the estimate is `r sprintf("%.4f", mean(held_out))`, against `r sprintf("%.4f", blanket[["Treat all"]])` for treating everyone.
26. Line 218
    - Before: kind = c("Blanket policy", "Blanket policy", "Learned rule",
    - After: kind = c("Blanket policy", "Blanket policy", "Treat-if-benefit rule",
27. Line 219
    - Before: "Optimistic", "Honest"))
    - After: "Policy tree, in-sample", "Policy tree, held out"))
28. Line 224
    - Before: scale_fill_manual(values = c("Blanket policy" = "grey60", "Learned rule" = "#2c7fb8",
    - After: scale_fill_manual(values = c("Blanket policy" = "grey60", "Treat-if-benefit rule" = "#2c7fb8",
29. Line 225
    - Before: "Optimistic" = "#fdae61", "Honest" = "#d95f02")) +
    - After: "Policy tree, in-sample" = "#fdae61", "Policy tree, held out" = "#d95f02")) +
30. Line 232
    - Before: The policy tree printed above assigns *no treatment* to the younger patients below its CD4 cutpoint. If essentially everyone in that group was treated, the value estimate for that group rests on almost no untreated patients, so it is an extrapolation from the treated.
    - After: In the printed tree, action 1 is no treatment and action 2 is HAART, and the CD4 split is on the square-root scale used in `W`. The tree assigns *no treatment* to two groups: the younger patients below its CD4 cutpoint and the older patients above it. If essentially everyone in one of those groups was treated, the value estimate for that group rests on almost no untreated patients, so it is an extrapolation from the treated.
31. Line 232
    - Before: A rule that depends on a near-empty treatment arm is a hypothesis, not a recommendation.
    - After: When a rule assigns a group to a treatment that almost none of its patients received, report the rule as a hypothesis and not as a recommendation.
32. Line 237
    - Before: Positivity fails most easily inside the subgroups the rule itself creates. A rule defines new subpopulations by the treatment it assigns and then needs the counterfactual outcome of each one under that assignment, so it is unusually easy to ask the data for a comparison they cannot support.
    - After: Positivity fails most easily inside the groups the rule itself creates. A rule sorts patients into groups by the treatment it assigns and then needs each group's counterfactual outcome under that treatment, so it is unusually easy to ask the data for a comparison they cannot support.
33. Line 239
    - Before: Where a patient's true benefit is near zero the decision is driven by noise, and if the true benefit is exactly zero for a group of patients, the value of the optimal rule is a non-regular target and naive confidence intervals understate the uncertainty.
    - After: Where a patient's true benefit is near zero the decision is driven by noise, and if the true benefit is exactly zero for a group of patients, the value of the optimal rule is a non-regular target and the usual Wald confidence intervals understate the uncertainty.
34. Line 246
    - Before: `policytree`, used above, learns shallow interpretable trees that maximize estimated value and pairs naturally with `grf` causal forests. `DynTxRegime` implements both routes described above: regression-based estimators, which model the outcome and threshold it, and value-search estimators, which search over rules directly.
    - After: `policytree`, used above, pairs naturally with `grf` causal forests and learns shallow interpretable trees with the best estimated value. `DynTxRegime` implements both approaches: thresholding an estimated effect from an outcome model (its regression-based estimators), and policy learning, which searches over rules directly (its value-search estimators).
35. Line 251
    - Before: The value estimator is the augmented estimator of @sec-doubly-robust-tmle applied to a rule-assigned treatment, and the inference cautions are the cross-fitting ideas of @sec-advanced-tmle.
    - After: The value estimator applies the augmented estimator of @sec-doubly-robust-tmle to a rule-assigned treatment, and inference for the value relies on the cross-fitting of @sec-advanced-tmle.
36. Line 251
    - Before: Learning an optimal rule over several decision points uses backward induction, from the last decision to the first [@murphy2003optimal; @chakraborty2013dtr]. The rule is only as good as the estimand behind it, which @sec-estimand sets out.
    - After: Learning an optimal rule over several decision points uses backward induction, which works from the last decision to the first [@murphy2003optimal; @chakraborty2013dtr]. A rule is optimal only for the estimand it was learned for, and @sec-estimand covers how to specify that estimand.
37. Line 259
    - Before: The rule defines new subpopulations by the treatment it assigns, and it then needs each subpopulation's outcome under that assignment.
    - After: The rule sorts patients into groups by the treatment it assigns, and it then needs each group's outcome under that assignment.
38. Line 259
    - Before: In principle the average treatment effect needs at least as much support, but a search over rules tends to settle on these sparse cells, where noise can make a rule look best, so a cohort-wide check is not enough.
    - After: In principle the average treatment effect needs at least as much support, but a search over rules tends to settle on these sparse groups, where noise can make a rule look best, so a cohort-wide check is not enough.
39. Line 264
    - Before: A colleague reports a confidence interval for the value of the optimal rule using the same forest that selected the rule, on the same data.
    - After: A colleague reports a confidence interval for the value of the optimal rule using the same forest that selected the rule and the same data.
40. Line 266
    - Before: A rule chosen to look good on a dataset overstates its value on that dataset, so the point estimate is biased and needs cross-fitting or held-out evaluation.
    - After: When a rule is chosen because it has the best estimated value in a dataset, that estimate overstates the rule's value, so the point estimate is biased and needs cross-fitting or held-out evaluation.
41. Line 266
    - Before: Separately, the value of the optimal rule is non-regular when the true benefit is exactly zero for a group of patients, and its estimate is unstable when the benefit is near zero, so a plug-in interval is too narrow even after the optimism is removed. Both push the reported interval toward false confidence.
    - After: Separately, the value of the optimal rule is non-regular when the true benefit is exactly zero for a group of patients, and its estimate is unstable when the benefit is near zero, so the usual Wald interval is too narrow even after the optimism is removed.
42. Line 292
    - Before: A rule is a decision made once, at baseline. @sec-applied-lmtp adds time to the same logic: the decision is remade at every visit, so the regime is a policy over a sequence of decisions and not a single assignment.
    - After: The rules in this chapter are applied once at baseline. @sec-applied-lmtp showed a rule applied again at every visit, so that it assigns a sequence of treatments. @sec-tte-competing turns to outcomes that are times to an event, where follow-up can be censored and a competing event can make the event of interest impossible.

## Time-to-Event, Censoring, and Competing Risks with Targeted Learning (`03-11-time-to-event-competing-risks.qmd`)

1. Line 32
    - Before: Before writing any model, the analyst has to choose which question is being asked:
    - After: Before writing any model, the analyst has to choose which question the study asks:
2. Line 34
    - Before: - The risk of HF hospitalization before death, in the world where some patients die first.
    - After: - The risk of HF hospitalization before death in the world where some patients die first.
3. Line 38
    - Before: - The effect while still on treatment, censoring at discontinuation.
    - After: - The risk of HF hospitalization while the patient is still on the assigned drug.
4. Line 48
    - Before: That single sentence has almost certainly swapped the estimand without anyone noticing. Kaplan-Meier treats non-cancer deaths as if they were administrative dropouts who *might still recur* had they been followed longer. They cannot.
    - After: By censoring at non-cancer death and then applying Kaplan-Meier, the authors have almost certainly swapped the estimand without noticing. Kaplan-Meier treats every censored patient as someone who could still have had a recurrence if followed longer. That holds for a patient censored at the administrative end of follow-up, and it does not hold for a patient who died of another cause.
5. Line 52
    - Before: If treatment also affects non-cancer mortality, and most cancer therapies do, this hypothetical question is not even close to the patient-facing one ("What is my chance of relapse by 5 years?"). The two can disagree in direction.
    - After: If treatment also affects non-cancer mortality, and most cancer therapies do, this hypothetical question is not even close to the patient-facing one ("What is my chance of recurrence by 5 years?"). Treatment can lower the risk of recurrence in the hypothetical world and raise it in the observed one, or the reverse.
6. Line 68
    - Before: Competing events change what a risk estimate means, so the question has to be settled before the estimator. At least three families of scientific question are legitimate here, and each one points to a different class of estimand.
    - After: When competing events are present, at least three families of scientific question are legitimate, and each one points to a different class of estimand. The composite, principal-stratum, and while-on-treatment questions from the list above have no row in the table, and @sec-ich-e9r1 returns to them.
7. Line 72
    - Before: | **Observed-world risk** | "By 5 years, what proportion of patients will have relapsed under treatment $a$, in the world where some die of other causes first?" | Treatment-specific cumulative incidence $F_1^a(t) = P(T^a \le t, J^a = 1)$ | Aalen-Johansen, adjusted CIF, Fine-Gray, TMLE for the CIF |
    - After: | **Observed-world risk** | "By 5 years, what proportion of patients will have had a recurrence under treatment $a$, in the world where some die of other causes first?" | Treatment-specific cumulative incidence $F_1^a(t) = P(T^a \le t, J^a = 1)$ | Aalen-Johansen, adjusted CIF, Fine-Gray, TMLE for the CIF |
8. Line 73
    - Before: | **Etiologic / mechanistic** | "Among patients still alive and event-free, how does treatment change the *rate* at which relapse occurs?" | Cause-specific hazard ratio | Cause-specific Cox |
    - After: | **Etiologic / mechanistic** | "Among patients still alive and event-free, how does treatment change the *rate* at which recurrence occurs?" | Cause-specific hazard ratio | Cause-specific Cox |
9. Line 74
    - Before: | **Pathway / hypothetical** | "What would the relapse risk be if we could prevent non-cancer death?" or "What part of the treatment effect on relapse is *not* mediated through mortality?" | Controlled direct effect on CIF; separable effects | IPCW, g-formula, AIPW (augmented inverse probability weighting), TMLE with hypothetical censoring |
    - After: | **Pathway / hypothetical** | "What would the recurrence risk be if we could prevent non-cancer death?" or "What part of the treatment effect on recurrence is *not* mediated through mortality?" | Controlled direct effect on CIF; separable effects | IPCW, g-formula, AIPW (augmented inverse probability weighting), TMLE with hypothetical censoring |
10. Line 78
    - Before: A pathway or hypothetical estimand is rarely the right *primary* target, though it is sometimes scientifically necessary. When it is, defend that choice explicitly instead of reaching for it as a default.
    - After: A pathway or hypothetical estimand is rarely the right *primary* target. When the science does require one, state why, and do not use it as a default.
11. Line 80
    - Before: ### Risk at time *t* (cumulative incidence), RMST, and the hazard ratio problem
    - After: ### Risk at time *t*, RMST, and the hazard ratio problem
12. Line 84
    - Before: The counterfactual risk (cumulative incidence) at a pre-specified time point *t* is:
    - After: For a pre-specified time point *t*, the estimand is the difference between treatment and control in the counterfactual risk of the event by *t*:
13. Line 103
    - Before: Covariate adjustment in a Cox model affects precision and bias, and it also changes the estimand being targeted.
    - After: When you adjust for a covariate in a Cox model, you change precision and bias, and you also change the estimand you are targeting.
14. Line 105
    - Before: Under non-proportional hazards, the estimand targeted by Cox regression is defined implicitly through an estimating equation that depends on the censoring distribution.
    - After: When hazards are not proportional, Cox regression estimates a quantity that is defined only implicitly by its estimating equation. That equation involves the censoring distribution, so the quantity depends on the censoring distribution as well.
15. Line 110
    - Before: The example below has no confounding at all: treatment is split evenly within each of two risk strata.
    - After: The example below uses the odds ratio, which is non-collapsible in the same way as the hazard ratio and needs no survival model. The example has no confounding at all, because treatment is split evenly within each of two risk strata.
16. Line 132
    - Before: > A competing risk is an event that prevents the event of interest from occurring. Censoring is different. Censoring means we stop observing someone before we know what would have happened. A competing event means something clinically meaningful happened that changes what can happen next.
    - After: > A competing event is an event that prevents the event of interest from occurring, so something clinically meaningful has happened that changes what can happen next. Censoring is different, because we stop observing someone before we know what would have happened.
17. Line 140
    - Before: The strategy depends on the estimand: treatment-policy keeps following the patient, while-on-treatment counts only events before discontinuation (for a risk, discontinuation becomes a competing event). |
    - After: The handling depends on the estimand. Under the treatment-policy strategy we keep following the patient, and under the while-on-treatment strategy we count only events before discontinuation (for a risk, discontinuation becomes a competing event). |
18. Line 142
    - Before: | **True competing event (e.g., transplant before waitlist death)** | An event that, by definition, makes the event of interest impossible thereafter. | Same as death above: part of the outcome process. |
    - After: | **Other competing events (e.g., transplant before waitlist death)** | An event that, by definition, makes the event of interest impossible thereafter. | Same as death above: part of the outcome process. |
19. Line 144
    - Before: Administrative censoring, loss to follow-up, discontinuation, death, and true competing events are five different things {#tbl-cr-vocab}
    - After: Administrative censoring, loss to follow-up, discontinuation, death, and other competing events are five different things {#tbl-cr-vocab}
20. Line 146
    - Before: The most common conceptual error in applied competing-risks work is to handle the last two rows of the table, death and a true competing event, the way the first two are handled.
    - After: The most common conceptual error in applied competing-risks work is to handle the last two rows of the table, death and other competing events, the way the first two are handled.
21. Line 170
    - Before: The denominator deliberately keeps subjects who already had the *competing* event in an extended risk set, which is what links $\tilde\lambda_1$ algebraically to the cumulative incidence function. This is mathematically convenient (Fine-Gray regression coefficients map directly to effects on $F_1$), but $\tilde\lambda_1$ is not a physical event rate among people who are still event-free.
    - After: The denominator deliberately extends the risk set to include people who already had the *competing* event, and this extended risk set is what links $\tilde\lambda_1$ algebraically to the cumulative incidence function. The extended risk set is mathematically convenient, because Fine-Gray regression coefficients map directly to effects on the cumulative incidence function, but $\tilde\lambda_1$ is not a physical event rate among people who are still event-free.
22. Line 174
    - Before: The cumulative incidence function is the share of patients who have actually had the event of interest, say relapse, by a given time such as 5 years, counted in the real world where some patients die of other causes first.
    - After: The cumulative incidence function is the share of patients who have actually had the event of interest, say recurrence, by a given time such as 5 years, counted in the real world where some patients die of other causes first.
23. Line 180
    - Before: This is the quantity that answers the patient-level question directly.
    - After: This is the quantity that directly answers the patient-facing question, a patient's chance of having the event by time $t$.
24. Line 186
    - Before: where $\hat S$ is the all-cause survival from the Kaplan-Meier-style product of $1 - dN/Y$ over all event types, $dN_j(t_k)$ counts cause-$j$ events at $t_k$, and $Y(t_k)$ is the at-risk size. The feature that matters is the carrier: $\hat F_j(t)$ multiplies each cause-$j$ increment by *all-cause* survival, so subjects who die of competing causes drop out of future eligibility for cause $j$ instead of lingering as if still eligible.
    - After: where $dN_j(t_k)$ counts cause-$j$ events at $t_k$, $Y(t_k)$ is the number of patients at risk at $t_k$, and $\hat S$ is the all-cause survival, a Kaplan-Meier-style product over event times of $1 - dN/Y$ in which $dN$ counts events of every type.
25. Line 191
    - Before: KM-based "risk" multiplies $1 - dN_j / Y$ over time, treating competing events as if those individuals could still experience cause $j$ later. AJ multiplies the *all-cause* survival by the *cause-specific* increment, so it never re-credits people who have already left the population.
    - After: The Kaplan-Meier-based "risk" multiplies $1 - dN_j / Y$ over time, which treats people who had a competing event as if they could still experience cause $j$ later. Aalen-Johansen multiplies the cause-$j$ increment by all-cause survival, so people who had a competing event contribute no later cause-$j$ events.
26. Line 194
    - Before: The pool of people still alive and event-free shrinks with competing events as well as with the event of interest, so a patient who died of a non-cancer cause drops out of the pool that could later contribute relapses.
    - After: The pool of people still alive and event-free shrinks with competing events as well as with the event of interest, so a patient who died of a non-cancer cause drops out of the pool that could later contribute recurrences.
27. Line 202
    - Before: A treatment can leave the cause-specific hazard of relapse unchanged but *raise* non-cancer mortality, so that the *observed risk* of relapse falls because more people die first. A therapy can also *lower* the relapse hazard yet extend life so much that more people live long enough to relapse, *raising* the CIF. Both can be "true." Which one matters depends on the question.
    - After: A treatment can leave the cause-specific hazard of recurrence unchanged but *raise* non-cancer mortality, so that the *cumulative incidence* of recurrence falls because more people die first. A treatment can also *lower* the cause-specific hazard of recurrence yet extend life so much that more people live long enough to have a recurrence, which *raises* the cumulative incidence. In each case the hazard and the cumulative incidence both describe the data correctly, and which one to report depends on the question.
28. Line 220
    - Before: A single dataset can support several causal analyses, each targeting a different estimand and leaning on different identification assumptions.
    - After: A single dataset can support several causal analyses, and the Causal Roadmap asks for the question, the estimand, and the identification assumptions of each.
29. Line 226
    - Before: These three analyses use the same data but answer different clinical questions, target different estimands, and require different assumptions. The Causal Roadmap forces you to spell out each one.
    - After: In the terms of @tbl-ich-e9r1, the first analysis follows the treatment-policy strategy, the second the hypothetical strategy, and the third the while-on-treatment strategy.
30. Line 232
    - Before: The ICH E9(R1) addendum defines five strategies for intercurrent events, and @sec-estimand is where they are stated in general and shown to move the answer. The question here is narrower: for each strategy, what does it ask you to do with censoring, or with the definition of the outcome, in a survival TMLE?
    - After: The ICH E9(R1) addendum defines five strategies for intercurrent events. @sec-estimand states them in general and shows that the estimate changes with the strategy. The question here is narrower: for each strategy, what does it ask you to do in a survival TMLE with censoring or with the definition of the outcome?
31. Line 247
    - Before: The decision to censor at an intercurrent event is an *estimation strategy*, not a definition of the quantity of interest.
    - After: We censor at an intercurrent event as a step in estimation, and the censoring does not define the estimand.
32. Line 261
    - Before: It is the cumulative incidence patients actually face under each treatment strategy.
    - After: It compares the cumulative incidence that patients actually face under treatment with the one they face under control.
33. Line 275
    - Before: Identification now takes on an extra assumption that is often hard to defend: that those artificially censored at the competing event are exchangeable, given measured history, with those who remain uncensored. We also need positivity for the *induced* censoring mechanism.
    - After: To identify this risk we need an extra assumption that is often hard to defend: given measured history, patients censored at the competing event are exchangeable with those who remain uncensored. We also need positivity for this *induced* censoring.
34. Line 279
    - Before: If the underlying scientific question is really *pathway-based* ("What part of the treatment effect on relapse operates through mortality, and what part does not?"), the modern answer is separable effects [@stensrud2022separable] rather than ad hoc censoring.
    - After: If the underlying scientific question is really *pathway-based* ("What part of the treatment effect on recurrence operates through mortality, and what part does not?"), the modern answer is separable effects [@stensrud2022separable] rather than ad hoc censoring.
35. Line 288
    - Before: | Hypothetical CIF (CDE) | All of the above plus exchangeability for the censoring induced by removing the competing event, plus positivity in the induced pseudo-population |
    - After: | Hypothetical CIF (CDE) | Total-effect assumptions plus exchangeability and positivity for censoring at the competing event |
36. Line 296
    - Before: The choice between approaches is an *estimand* choice, not a statistical one:
    - After: Censoring at the competing event and counting it as a competing event define different *estimands*, and each question below determines which one you need:
37. Line 298
    - Before: Estimate it with cause-specific inverse probability of censoring weighting, treating non-CV death as informative censoring. It rests on the untestable assumption that the competing-event mechanism is conditionally independent of the outcome.
    - After: Estimate it with cause-specific inverse probability of censoring weighting, which treats non-CV death as informative censoring and rests on the untestable assumption stated above: given measured history, patients censored at non-CV death are exchangeable with those who remain uncensored.
38. Line 300
    - Before: - **"What is the actual probability of MACE by time *t*, given that patients can also die from other causes?"** This is the *cumulative incidence* (CIF) estimand.
    - After: - **"What is the actual probability of MACE by time *t*, given that patients can also die from other causes?"** This is the observed-world risk, the *cumulative incidence* (CIF) estimand.
39. Line 307
    - Before: The competing-risk analysis showed that the increased discontinuation risk was larger in magnitude than the decreased MACE risk. This trade-off is an estimand-choice issue: the competing-risk analysis answers a different clinical question than the right-censoring analysis, and the gap in results reflects that, not a modeling artifact [@chen2023concrete].
    - After: The competing-risk analysis, which counts discontinuation due to adverse events as a competing event, found that semaglutide raised the risk of discontinuation by more than it lowered the risk of MACE. An analysis that right-censors patients at discontinuation answers a different clinical question, so where its results differ from those of the competing-risk analysis, the difference reflects the choice of estimand and not a modeling artifact [@chen2023concrete].
40. Line 313
    - Before: A cause-specific Cox model *does* censor the competing event in the cause-1 indicator, and that is fine *if* the estimand is a cause-specific hazard. The real mistake is to take that censored analysis and read $1-\hat S_{\text{KM}}$, or a single cause-specific hazard ratio, as if it were the observed-world cumulative risk.
    - After: A cause-specific Cox model for the event of interest *does* censor patients when they have the competing event, and that is fine *if* the estimand is a cause-specific hazard. The real mistake is to take that censored analysis and read $1-\hat S_{\text{KM}}$ as the observed-world cumulative risk, or a single cause-specific hazard ratio as the effect on that risk.
41. Line 364
    - Before: (nothing; text added)
    - After: Here $\bar{A}_{j-1}$ and $\bar{L}_{j-1}$ are the treatment and covariate histories up to $t_{j-1}$. With a baseline treatment and baseline covariates only, as in this chapter's examples, they reduce to $A$ and $W$. The subscript marks $W_C$ as the censoring weight, which is not the covariate vector $W$.
42. Line 369
    - Before: Because IPCW weights are a *product* over time points, instability compounds exponentially. With a per-period probability of remaining uncensored of 0.95, the weight after 20 time points is $1/0.95^{20} \approx 2.79$. At 0.80 per period, the same calculation gives $1/0.80^{20} \approx 87$. Positivity violations accumulate as that product grows, the effective sample size shrinks, and a few individuals can come to dominate the estimate.
    - After: The IPCW weight is a *product* over time points, so its instability compounds exponentially with follow-up. If the probability of remaining uncensored is 0.95 at each time point, the weight after 20 time points is $1/0.95^{20} \approx 2.79$. With a probability of 0.80 at each time point, the same calculation gives $1/0.80^{20} \approx 87$. As that product grows, positivity violations accumulate, the effective sample size shrinks, and a few individuals can come to dominate the estimate.
43. Line 376
    - Before: - Use TMLE, whose targeting step provides additional stabilization relative to pure IPCW
    - After: - Use TMLE, whose targeting step makes its estimates more stable than those of pure IPCW
44. Line 389
    - Before: It yields influence-function-based standard errors, which extend naturally to risk differences, risk ratios, and simultaneous confidence bands, which cover the risks at all horizons at once with the stated probability.
    - After: It yields influence-function-based standard errors, which extend naturally to risk differences, risk ratios, and simultaneous confidence bands (bands that cover the risks at all horizons at once with the stated probability).
45. Line 407
    - Before: The product is the probability of being event-free through interval $k-1$ under treatment $a$.
    - After: The product over $u$ is the probability of being event-free through interval $k-1$ under treatment $a$.
46. Line 407
    - Before: Their product, summed over $k$, is the probability of *first* experiencing the event of interest by $\tau$.
    - After: Multiplying that probability by the hazard and summing over $k$ gives the probability of *first* experiencing the event of interest by $\tau$.
47. Line 409
    - Before: Identification of $\psi_a(\tau)$ as a causal target requires the usual point-treatment assumptions: consistency, conditional exchangeability of $A$ given $W$, positivity, and independent censoring conditional on the measured history.
    - After: Identification of $\psi_a(\tau)$ as a causal target requires the usual point-treatment assumptions: consistency, conditional exchangeability of $A$ given $W$, positivity, and independent censoring given $(A, W)$.
48. Line 413
    - Before: The efficient influence function (EIF) for the CIF target is
    - After: The efficient influence function (EIF) for $\psi_a(\tau)$ is
49. Line 425
    - Before: The last two terms recenter the observation around the marginal target.
    - After: The last two terms, $F_1(\tau \mid a, W) - \psi_a(\tau)$, are the patient's conditional cumulative incidence minus its population mean.
50. Line 432
    - Before: The targeting step updates the initial nuisance estimates along a least-favorable submodel through a logistic fluctuation of both cause-specific hazards:
    - After: Instead of taking the initial hazard fits as final, the targeting step updates both cause-specific hazards with a logistic fluctuation along a least-favorable submodel:
51. Line 438
    - Before: The clever covariates depend on the hazards, so they are recomputed from the updated hazards and the update is repeated until that mean is negligible. TMLE thus starts from an initial estimate of the hazards or conditional means, then targets it to the exact parameter of interest instead of accepting the initial nuisance fit as final.
    - After: The clever covariates depend on the hazards, so we recompute them from the updated hazards and repeat the update until the empirical mean of the estimated influence function is negligible.
52. Line 440
    - Before: In competing-risks settings, IPCW enters TMLE through the clever covariate, so TMLE can be read as a doubly robust refinement of pure IPCW: it uses censoring weights *and* borrows strength from direct modeling of the event process.
    - After: In competing-risks settings, the clever covariate carries the censoring weights, so TMLE can be read as a doubly robust refinement of pure IPCW: it weights by the inverse probability of remaining uncensored *and* models the event hazards directly.
53. Line 505
    - Before: For continuous-time problems, `concrete` implements one-step TMLE and supports simultaneous bands over the full CIF curve.
    - After: (deleted)
54. Line 507
    - Before: This template makes the moving parts visible. It is teaching code, not production code. / The R, Python, and Julia prototypes below are sketches that assume helper functions with these roles, which you would write for your own data:
    - After: The R, Python, and Julia prototypes below show each step of the estimator in code. They are written for teaching, not for production use, and they call the following helper functions, which you would write for your own data:
55. Line 739
    - Before: Risk differences and risk ratios follow either from algebra on the influence functions or from the delta method.
    - After: For a risk difference or a risk ratio, derive the standard error either from algebra on the influence functions or from the delta method.
56. Line 750
    - Before: A tidy `survtmle` table with a tight confidence interval can hide a positivity catastrophe.
    - After: A `survtmle` table can show a narrow confidence interval even when positivity is badly violated.
57. Line 765
    - Before: ## Worked example: Survival TMLE with the ART cohort {#sec-tte-example}
    - After: ## Worked example: survival TMLE with the HAART cohort {#sec-tte-example}
58. Line 767
    - Before: Here we frame a survival analysis: does initiating HAART reduce the risk of death by 2,000 days (about 5.5 years), accounting for confounding by indication and for dropout, which we treat as censoring in line with @tbl-cr-vocab? Because treatment here means ever initiating HAART during follow-up, this one-row-per-patient dataset builds in immortal time bias that favors HAART (@sec-design-time-zero), so treat the estimates below as demonstrations of the methods, not as estimates of the effect of HAART.
    - After: Here we ask a survival question: does initiating HAART reduce the 2,000-day (about 5.5-year) risk of death? The analysis accounts for confounding by indication and for dropout, which we treat as censoring in line with @tbl-cr-vocab. Because we define treatment as ever initiating HAART during follow-up, the comparison has immortal time bias that favors HAART (@sec-design-time-zero), so read the estimates below as demonstrations of the methods, not as estimates of the effect of HAART.
59. Line 784
    - Before: # Load the ART cohort
    - After: # Load the HAART cohort
60. Line 844
    - Before: For illustration, we display cumulative incidence with the Aalen-Johansen estimator by provisionally treating dropout as if it were a competing event. This shows the estimator's mechanics, but loss to follow-up is more properly handled as censoring (as in @tbl-cr-vocab and in the adjusted IPTW and TMLE analyses that follow), so this view is descriptive only and does not adjust for confounding.
    - After: To show how the Aalen-Johansen estimator works, we estimate cumulative incidence while provisionally treating dropout as a competing event. Dropout is more properly handled as censoring (as in @tbl-cr-vocab and in the adjusted IPTW and TMLE analyses that follow). The figure is descriptive only and does not adjust for confounding.
61. Line 906
    - Before: For a doubly robust estimate, we use `survtmle` to target the risk difference at a specific time point. This discretizes time: the cohort records follow-up in 100-day steps, so we count time in 100-day intervals. The estimate stays consistent if either the hazard models for the outcome or the treatment and censoring models are correctly specified.
    - After: For a doubly robust estimate of the risk difference at day 2,000, we use `survtmle`. It works in discrete time, and the cohort records follow-up in 100-day intervals, so we count time in those intervals. The estimate stays consistent if the outcome hazard models are correctly specified, or if the treatment and censoring models both are.
62. Line 949
    - Before: The two printed risks are the TMLE estimates of the probability of death by day 2,000 under each treatment level, standardized over the covariate distribution, with their difference and ratio below them. They adjust for age, sex, and baseline CD4 and for dropout as censoring, which the naive Kaplan-Meier comparison did not, and they still carry the immortal time bias built into the one-row-per-patient treatment definition.
    - After: The two printed risks are the TMLE estimates of the probability of death by day 2,000 under each treatment level, standardized over the covariate distribution, and their difference and ratio are printed below them. They adjust for age, sex, and baseline CD4, which the naive Kaplan-Meier comparison did not, and they treat dropout as censoring. They still carry the immortal time bias built into the one-row-per-patient treatment definition.
63. Line 1009
    - Before: This worked example shows how the choice of estimand changes the numeric answer on one dataset.
    - After: This applied example shows how the choice of estimand changes the numeric answer on one dataset.
64. Line 1083
    - Before: We now compute the 24-month risk of HF hospitalization three ways: (a) censoring death (wrong for the observed-world question), (b) treating death as a competing event (right for the observed-world question), and (c) using a composite of HF hospitalization or death.
    - After: We now compute three 24-month risks: (a) HF hospitalization with death censored (wrong for the observed-world question), (b) HF hospitalization with death as a competing event (right for the observed-world question), and (c) a composite of HF hospitalization or death.
65. Line 1158
    - Before:   labs(x = NULL, y = "24-month risk", fill = NULL, /        title = "Three estimands, three different numbers") +
    - After:   labs(x = NULL, y = "24-month risk", fill = NULL) +
66. Line 1163
    - Before: The inflation is larger under Drug A, as a fraction of the Aalen-Johansen risk, because more patients die under Drug A and so more patients are treated that way. The Aalen-Johansen number (estimand b) is the patient-facing observed-world risk.
    - After: Because more patients die under Drug A, Kaplan-Meier censors more patients in that arm, and the inflation, as a fraction of the Aalen-Johansen risk, is larger there. Estimand (b), which the Aalen-Johansen number estimates, is the patient-facing observed-world risk.
67. Line 1189
    - Before: The adjusted TMLE estimates below check whether that pattern survives adjustment for the measured confounders. Reporting only the HF hospitalization side of the comparison would hide half of what the drug does.
    - After: If you reported the HF hospitalization risks alone, you would leave out the higher mortality under Drug A. Below, we use TMLE to check whether that pattern survives adjustment for the measured confounders.
68. Line 1240
    - Before: If the analytic goal is a confounder-adjusted 24-month risk difference, the survival TMLE machinery applies directly.
    - After: To estimate a confounder-adjusted 24-month risk difference, we use the same survival TMLE as in @sec-tte-example.
69. Line 1283
    - Before: The adjusted TMLE estimate confirms the descriptive Aalen-Johansen picture:
    - After: The adjusted TMLE estimates confirm the pattern in the unadjusted Aalen-Johansen curves:
70. Line 1283
    - Before: The choice of software follows the estimand, never the other way around. Two analyses can both call `survtmle` and target completely different quantities depending on whether death is coded as a competing event (cause 2) or recoded as censoring. The software will hand back a confidence interval either way. Only the analyst can decide which question is being asked.
    - After: Two analyses can both call `survtmle` and target completely different quantities depending on whether death is coded as a competing event (cause 2) or recoded as censoring, and the software returns a confidence interval in both cases, so you have to decide which question you are asking before you code the events.
71. Line 1288
    - Before: ### Weight trajectories and effective sample size
    - After: ### Maximum weight and effective sample size over follow-up
72. Line 1339
    - Before: - **ESS < 50** at your target time point: results are unreliable
    - After: - If the ESS is below 50 at your target time point, treat the results as unreliable.
73. Line 1340
    - Before: - **ESS drops below 10%** of nominal sample size: consider shortening follow-up
    - After: - If the ESS falls below 10% of the number of patients still at risk, consider shortening follow-up.
74. Line 1341
    - Before: - **Sudden ESS drop**: investigate what changed at that time point (e.g., a protocol amendment causing differential censoring)
    - After: - If the ESS drops suddenly, find out what changed at that time point (for example, a protocol amendment that caused differential censoring).
75. Line 1372
    - Before: Predicted and observed columns that track each other across the four groups mean the censoring model is calibrated well enough to use in a weight. A group where the two columns diverge is a group whose weights are the wrong size, which is a reason to respecify the censoring model rather than to truncate the weights harder.
    - After: If the predicted and observed columns track each other across the four groups, the censoring model is calibrated well enough to use in a weight. If the two columns diverge in a group, the weights in that group are too large or too small, and you have a reason to respecify the censoring model instead of truncating the weights further.
76. Line 1376
    - Before: A large gap means the competing event matters and that naive censoring would be consequential.
    - After: A large gap means the competing event matters and that censoring patients at the competing event would change the estimated risk materially.
77. Line 1378
    - Before: A cause-specific Cox model needs the usual proportional-hazards checks, so use Schoenfeld-type tests and allow time-varying effects where they fail. Then compare the model-implied cumulative incidence, combining all cause-specific hazards, against the nonparametric Aalen-Johansen estimate. A well-fitting cause-specific model should reproduce the observed CIF reasonably well.
    - After: A cause-specific Cox model needs the usual proportional-hazards checks, so use Schoenfeld-type tests, and for any covariate whose test rejects proportionality, allow its effect to vary over time. Then combine all the cause-specific hazards into a model-implied cumulative incidence and compare it with the nonparametric Aalen-Johansen estimate. A well-fitting cause-specific model should reproduce that estimate reasonably well.
78. Line 1380
    - Before: Fine-Gray models call instead for cumulative-residual diagnostics, which test proportionality, linearity, and the link assumption. Evaluate calibration and discrimination on the *cumulative-incidence scale*, not only the p-values of the coefficients.
    - After: For a Fine-Gray model, use cumulative-residual diagnostics instead, which test proportionality, linearity, and the link assumption. Evaluate how well the predicted cumulative incidence is calibrated and how well it discriminates, and do not rely on the p-values of the coefficients alone.
79. Line 1388
    - Before: - **Different truncation rules** for IPCW or propensity weights.
    - After: - **Alternative truncation rules.** Vary the rule for the treatment and censoring weights.
80. Line 1390
    - Before: - **Competing-event misclassification.** Probabilistic re-classification of cause-of-death codes and re-estimation.
    - After: - **Competing-event misclassification.** Reclassify cause-of-death codes probabilistically and re-estimate.
81. Line 1397
    - Before: | Adjuvant oncology | Cancer recurrence | Non-cancer death | Total effect on CIF of recurrence | Patient-facing question is "chance of relapse by 5 years"; censoring deaths and reporting $1-\hat S_{\text{KM}}$ would overestimate risk and break arm comparability |
    - After: | Adjuvant oncology | Cancer recurrence | Non-cancer death | Total effect on CIF of recurrence | Patient-facing question is "chance of recurrence by 5 years"; censoring deaths and reporting $1-\hat S_{\text{KM}}$ would overestimate risk and break arm comparability |
82. Line 1405
    - Before: The transplant-waitlist row deserves special note. The hypothetical estimand "death risk in a world without transplant" is not wrong in principle, but it is a narrow auxiliary question. For policy and counseling, the observed-world CIF is the right primary target.
    - After: In the transplant-waitlist row, the hypothetical estimand (death risk if no transplant occurred) is not wrong in principle, but it answers a narrow auxiliary question. For policy and counseling, the total effect on the CIF of waitlist death is the right primary target.
83. Line 1407
    - Before: The vaccine-trial row shows an estimand that is usually scientifically weak: a world without withdrawals has no clean intervention behind it, so censoring at withdrawal answers a question that no decision depends on.
    - After: In the vaccine-trial row, the estimand to reconsider is the hypothetical one, the disease risk in a world without withdrawals. That estimand is usually scientifically weak, because a world without withdrawals has no clean intervention behind it, so censoring at withdrawal answers a question that few decisions depend on.
84. Line 1415
    - Before: **How are competing events handled in the estimand?** (part of the endpoint, censored as part of a hypothetical, or pathway-decomposed)
    - After: **How are competing events handled in the estimand?** (counted as a competing event in the total effect on cumulative incidence, included in a composite endpoint, censored under a hypothetical estimand, or split into separable effects)
85. Line 1419
    - Before: A treatment that lowers cancer recurrence while raising non-cancer death is not the same drug as one that does both well.
    - After: The two curves together distinguish a treatment that lowers cancer recurrence while raising non-cancer death from one that lowers both.
86. Line 1424
    - Before: Avoid phrases like "adjusted for competing risks" or "competing risks were accounted for." They do not specify an estimand. A regulator (or a careful reviewer) reading those phrases cannot tell whether you targeted the observed-world CIF, a hypothetical world without the competing event, a composite endpoint, or a while-on-treatment quantity. Instead, write something like:
    - After: Avoid phrases like "adjusted for competing risks" or "competing risks were accounted for," because a regulator (or a careful reviewer) reading them cannot tell whether you targeted the observed-world CIF, a hypothetical world without the competing event, a composite endpoint, or a while-on-treatment quantity. Instead, write one short paragraph that names every intercurrent event and its handling strategy, for example:
87. Line 1427
    - Before: One short paragraph naming every intercurrent event and its handling strategy is worth more than any amount of post-hoc methods detail.
    - After: (deleted)
88. Line 1435
    - Before: Filling in the bracketed terms forces a commitment to a specific question, a specific competing event, and a specific time horizon, which is the discipline ICH E9(R1) asks for.
    - After: To fill in the bracketed terms, you have to commit to a single question and a single competing event, and the time horizon (24 months in the template) has to be fixed as well, which is what ICH E9(R1) asks for.
89. Line 1467
    - Before: The exchangeability assumption for the censoring induced by removing the competing event is defensible given measured covariates.
    - After: You can defend the assumption that, given the measured covariates, patients censored at the competing event are exchangeable with those who remain under follow-up.
90. Line 1470
    - Before: If any answer is "no," do not censor the competing event.
    - After: If any of the four is false, do not censor at the competing event.
91. Line 1487
    - Before: A clinical trial reports $1 - \hat S_{\text{KM}}(t)$ as the "risk of relapse at 5 years," with non-cancer death occurring in 18% of patients.
    - After: A clinical trial reports $1 - \hat S_{\text{KM}}(t)$ as the "risk of recurrence at 5 years," with non-cancer death occurring in 18% of patients.
92. Line 1489
    - Before: An oncologist wants to isolate "the effect of the drug on relapse, holding its effect on non-cancer mortality fixed." Which estimand family does this request belong to, and what additional assumption is required beyond those for the total effect on CIF?
    - After: An oncologist wants to isolate "the effect of the drug on recurrence, holding its effect on non-cancer mortality fixed." Which estimand family does this request belong to, and what additional assumption is required beyond those for the total effect on CIF?
93. Line 1497
    - Before: (a) Cause-specific IPCW targets: "What would transplant rates be if patients could not die?" This requires that death is conditionally independent of transplant given measured covariates (a hypothetical estimand). (b) CIF targets: "What is the actual probability of transplant by time *t*, given that death can occur?" This requires only that censoring by end of study or loss to follow-up is independent of the event process given measured covariates. Strategy (a) requires the much stronger assumption that the competing event mechanism is independent of the outcome conditional on covariates.
    - After: (a) Treating death as censoring with IPCW targets a hypothetical estimand: "What would the probability of transplant by time *t* be if patients could not die?" (b) A cumulative incidence approach targets: "What is the actual probability of transplant by time *t*, given that death can occur?" Both require that censoring by end of study or loss to follow-up is independent of the event process given measured covariates. Approach (a) requires in addition that death is independent of transplant given measured covariates, which is a much stronger assumption.
94. Line 1501
    - Before: (a) Discretization changes the causal question from continuous to discrete time, and wide bins can bias point estimates by pooling heterogeneous event times, in a direction that depends on the data.
    - After: (a) Discretization changes the causal question from continuous to discrete time, and wide bins can bias point estimates by pooling heterogeneous event times, and the direction of the bias depends on the data.
95. Line 1503
    - Before: (a) $1 - \hat S_{\text{KM}}(t)$ estimates the relapse risk in a hypothetical world where non-cancer death had been prevented, not the actual population relapse risk. (b) It will typically *overestimate* the Aalen-Johansen CIF, because KM treats non-cancer deaths as censored, as if those individuals could still relapse later at the rate of patients still followed, whereas AJ counts them as no longer able to relapse.
    - After: (a) $1 - \hat S_{\text{KM}}(t)$ estimates the recurrence risk in a hypothetical world where non-cancer death had been prevented, not the actual population recurrence risk. (b) It will typically *overestimate* the Aalen-Johansen CIF, because KM treats non-cancer deaths as censored, as if those individuals could still have a recurrence later at the rate of patients still followed, whereas AJ counts them as no longer able to have a recurrence.
96. Line 1505
    - Before: Beyond the identification assumptions for the total effect on CIF, separable effects require a treatment-decomposition assumption: that treatment $A$ can be conceptually split into a component $A_Y$ (acting on relapse) and a component $A_D$ (acting on non-cancer death), and that one can intervene on these components separately. They also require dismissible component conditions: given measured covariates, $A_D$ does not change the hazard of relapse and $A_Y$ does not change the hazard of non-cancer death.
    - After: Beyond the identification assumptions for the total effect on CIF, separable effects require a treatment-decomposition assumption: that treatment $A$ can be conceptually split into a component $A_Y$ (acting on recurrence) and a component $A_D$ (acting on non-cancer death), and that one can intervene on these components separately. They also require dismissible component conditions: given measured covariates, $A_D$ does not change the hazard of recurrence and $A_Y$ does not change the hazard of non-cancer death.
97. Line 1511
    - Before: Uses all-cause survival as the carrier, so subjects experiencing competing events drop out of future eligibility for the event of interest.
    - After: It weights each increment in the event of interest by all-cause survival, so subjects who have had a competing event are counted as no longer at risk of the event of interest.
98. Line 1515
    - Before: **Clever covariate.** In TMLE, the data-driven covariate used in the targeting step that ensures the estimator solves the efficient-influence-function estimating equation for the chosen target parameter.
    - After: **Clever covariate.** In TMLE, the data-driven covariate added in the targeting step. Updating the initial fit along this covariate makes the estimator solve the efficient-influence-function estimating equation for the chosen target parameter.
99. Line 1517
    - Before: **Competing event.** An event whose occurrence makes the event of interest impossible thereafter (e.g., non-cancer death before relapse).
    - After: **Competing event.** An event whose occurrence makes the event of interest impossible thereafter (e.g., non-cancer death before recurrence).
100. Line 1552
    - Before: - van der Laan and Rose (2011, 2018): Targeted Learning, the theory behind TMLE
    - After: - @vanderLaan2011targeted: *Targeted Learning*, the theory behind TMLE
101. Line 1557
    - Before: - ICH E9(R1) addendum (2019): Estimands and sensitivity analysis in clinical trials
    - After: - @ich2019estimands: the ICH E9(R1) addendum on estimands and sensitivity analysis in clinical trials
102. Line 1561
    - Before: @sec-hybrid-designs asks what to do when a randomized trial and a real-world cohort both speak to the same question, and how to borrow from one without importing its bias.
    - After: Everything so far has assumed that conditioning on measured covariates is enough to identify the effect. @sec-beyond-exchangeability asks what you can still identify when that assumption fails, and it covers instruments, negative controls, and proximal inference.

## Hybrid Designs, Transportability, and Data Fusion (`03-06-rwd-meets-rct-hybrid-designs.qmd`)

1. Line 36
    - Before: No single data source is perfect.
    - After: (deleted)
2. Line 36
    - Before: Three reasons drive the effort to combine them: precision, generalizability, and feasibility.
    - After: Analysts combine the two for three reasons: precision, generalizability, and feasibility.
3. Line 40
    - Before: Trials may be underpowered for: / - Rare safety endpoints / - Important subgroups / - Long-term secondary endpoints / External RWD can add information about the outcome regression and improve precision without enrolling more randomized patients. The external data can also contribute without adding any external patients to the analysis, through a prediction model fitted on them whose predictions enter the trial analysis as a covariate (@sec-digital-twins).
    - After: Trials may be underpowered for rare safety endpoints, for important subgroups, and for long-term secondary endpoints. External RWD can add information about the outcome regression and improve precision without enrolling more randomized patients. The external data can also contribute without any external patient entering the analysis, when a prediction model fitted on them supplies its predictions to the trial analysis as a covariate (@sec-digital-twins).
4. Line 44
    - Before: RCT participants tend to: / - Be younger and healthier / - Have fewer comorbidities / - Be more adherent and monitored / Trial results may therefore not apply cleanly to routine-care populations. Consider the typical phase III oncology trial. Its enrolled patients are often younger and have better performance status than the patients you would meet in a community oncology clinic. @sec-transportability takes up what can be done about that difference.
    - After: RCT participants tend to be younger and healthier, to have fewer comorbidities, and to be more adherent and more closely monitored. Trial results may therefore not apply cleanly to routine-care populations. Consider the typical phase III oncology trial. Its enrolled patients are often younger and have better performance status than the patients you would meet in a community oncology clinic. @sec-transportability takes up what can be done about that difference.
5. Line 48
    - Before: Hybrid designs are useful when: / - Placebo or standard randomized controls are unethical / - Only a single-arm trial is feasible / - Rapid evidence is needed (e.g., post-marketing surveillance, rare diseases)
    - After: Hybrid designs are useful when placebo or standard randomized controls are unethical, when only a single-arm trial is feasible, or when evidence is needed rapidly (e.g., post-marketing surveillance, rare diseases).
6. Line 56
    - Before: An **external control arm** replaces the trial's own control group with patients from outside it, typically from a registry, an electronic health record (EHR) database, or historical trial data. A **single-arm trial**, in which all patients get the experimental treatment, is then compared against an external control arm drawn from RWD.
    - After: An **external control arm** is a control group drawn from outside the trial, typically from a registry, an electronic health record (EHR) database, or historical trial data. It supplies the controls for a **single-arm trial**, in which all patients get the experimental treatment and there is no randomized control group.
7. Line 68
    - Before: A sponsor might augment a small single-arm trial with registry data from patients on standard of care.
    - After: A sponsor might compare the patients in a small single-arm trial with registry patients on standard of care.
8. Line 82
    - Before: The degree of borrowing depends on how similar the RWD control outcomes are to the trial control outcomes (for instance, Bayesian power priors and commensurate priors, which discount the external controls more heavily the more their outcomes differ from those of the trial controls).
    - After: The external controls are discounted more heavily the more their outcomes differ from those of the trial controls, as in Bayesian power priors and commensurate priors.
9. Line 84
    - Before: This is generally safer than a pure external control design, because the concurrent randomized control arm is a built-in validity check.
    - After: An augmented control arm is generally safer than a fully external control arm, because the concurrent randomized control arm is a built-in validity check.
10. Line 99
    - Before: The exchangeability assumption (@sec-roadmap) applies specifically to the RWD component. Randomization protects the RCT component. Nothing protects the RWD component, so residual confounding in the external data may bias the hybrid estimate.
    - After: Exchangeability (@sec-roadmap) holds by randomization in the RCT component and has to be assumed in the RWD component, so residual confounding in the RWD may bias the hybrid estimate.
11. Line 114
    - Before: For data fusion specifically, in the sense of combining causal knowledge across heterogeneous data sources [@bareinboim2016fusion], the formal requirements are as follows, where $S = 1$ marks trial participants and $S = 0$ the external data, $W$ the baseline covariates, $A$ the treatment, and $Y_a$ the potential outcome under treatment $a$:
    - After: Data fusion, the combining of causal knowledge across heterogeneous data sources [@bareinboim2016fusion], has the following formal requirements. Let $S = 1$ mark trial participants and $S = 0$ the external data, and let $W$ be the baseline covariates, $A$ the treatment, and $Y_a$ the potential outcome under treatment $a$.
12. Line 124
    - Before: A-TMLE works with the bias that pooling induces, the difference between the pooled effect and the trial-population effect: it specifies a working model for that bias, learns the model from the data, and subtracts the estimate from the pooled result. Neither relaxes assumption 4. Each limits how much a violation of it distorts the estimate of the trial-population effect.
    - After: A-TMLE works with the bias that pooling induces, which is the difference between the pooled effect and the trial-population effect. It specifies a working model for that bias, learns the model from the data, and subtracts the estimated bias from the estimate of the pooled effect. Each limits how much a violation of assumption 4 distorts the estimate of the trial-population effect.
13. Line 148
    - Before: Three mechanisms drive SATE and PATE apart:
    - After: Two mechanisms drive SATE and PATE apart:
14. Line 158
    - Before: #### Covariate shift / Even when the *conditional* treatment effect (given covariates) is the same across populations, differences in the *marginal distribution* of the covariates that modify the effect produce different marginal effects. This is a reweighting problem, and it is the one transportability methods solve under the assumptions in @sec-transport-assumptions.
    - After: Covariate shift is the case just described in which the conditional effects are identical and only the distribution of $W$ differs between the trial and the target population. This is a reweighting problem, and it is the one transportability methods solve under the assumptions in @sec-transport-assumptions.
15. Line 175
    - Before: This is the *transportability* assumption.
    - After: The callout above stated this assumption for the treatment effect, the difference between the two potential outcomes. S-exchangeability asks the same of each potential outcome separately.
16. Line 193
    - Before: If the two populations differ only in the distribution of the measured covariates, a trial participant whose profile is common in the target should count for more.
    - After: (deleted)
17. Line 193
    - Before: (nothing; text added)
    - After: If the two populations differ only in the distribution of the measured covariates, a trial participant whose covariate profile is more common in the target population than in the trial should count for more than one whose profile is overrepresented in the trial.
18. Line 197
    - Before: where $P(S = 1 \mid W)$ is the propensity for study membership, estimated from a combined dataset of trial participants and target population members.
    - After: where $P(S = 1 \mid W)$ is the probability of study membership given the covariates, estimated from the trial participants and target population members combined.
19. Line 207
    - Before: Neither problem is about confounding, which randomization handles inside the trial. Both are about how much information a reweighted trial carries about the target population.
    - After: Randomization handles confounding inside the trial, so neither of these is a confounding problem.
20. Line 229
    - Before: The chunk below gives those steps as pseudocode, with the fluctuation step marked but not implemented.
    - After: The chunk below gives those steps as pseudocode. The fluctuation step is marked but not implemented.
21. Line 237
    - Before: # Step 1: Combine trial and target population data
    - After: # Combine trial and target population data
22. Line 241
    - Before: # Step 2: Estimate P(S=1 | W) - study membership propensity
    - After: # Step 1: Estimate P(S=1 | W), the study membership model
23. Line 247
    - Before: # Step 3: Estimate E(Y | A, W) in trial only
    - After: # Step 2: Estimate E(Y | A, W) in the trial only
24. Line 252
    - Before: # Step 4: Predict counterfactuals for target population
    - After: # Predict both potential outcomes for the target population
25. Line 258
    - Before: # Step 5: PATE estimate (before targeting step)
    - After: # Initial PATE estimate (before the targeting step)
26. Line 261
    - Before: # Step 6: Apply TMLE targeting/fluctuation for efficiency and double robustness
    - After: # Step 3: Apply the TMLE targeting (fluctuation) step
27. Line 263
    - Before: (nothing; text added)
    - After: # Step 4: Average the targeted predictions over the target population
28. Line 337
    - Before: The effective sample size printed below converts the weights in the right panel into the number of equally weighted trial participants that would carry the same information.
    - After: The effective sample size that the chunk prints is the number of equally weighted trial participants that would carry the same information as the trial with the weights shown in the right panel.
29. Line 389
    - Before: This example shows how effect modification separates the trial-specific effect from the population effect. The treatment effect increases with age, and the target population is older than the trial.
    - After: In this example the treatment effect increases with age and the target population is older than the trial, so the SATE and the PATE differ.
30. Line 447
    - Before: The printed PATE exceeds the printed SATE because the target population is older, which is a difference between two estimands and not an error in either estimate.
    - After: The true PATE exceeds the true SATE because the target population is older and the effect increases with age. These are two estimands, each correct for its own population, so the difference between them is not an error.
31. Line 447
    - Before: The IOSW-transported estimate moves toward the PATE by upweighting the older trial participants, but in this simulated dataset it closes much of the gap between the naive estimate and the true PATE without closing all of it (`r round(pate_iosw, 3)` against `r round(true_pate, 3)`).
    - After: By upweighting the older trial participants, the IOSW-transported estimate closes much of the gap between the estimated SATE and the true PATE in this simulated dataset, but not all of it (`r round(pate_iosw, 3)` against `r round(true_pate, 3)`).
32. Line 454
    - Before: - **A-TMLE** [@vanderlaan2024atmle] always uses the external data and estimates the bias that doing so introduces, with a working model for the bias that it learns from the data.
    - After: - **A-TMLE** [@vanderlaan2024atmle] always uses the external data. It learns a working model for the bias that the external data introduce and uses that model to estimate the bias.
33. Line 456
    - Before: Both are best read as *adaptive data-fusion* (borrowing) estimators for the trial-population ATE, not transportability estimators: they do not target the PATE in a new population. Transportability, the reweighting of a trial result to a different target population, remains a separate goal, addressed by the IOSW and doubly robust methods above.
    - After: Both are best read as *adaptive data-fusion* (borrowing) estimators for the trial-population ATE, not as transportability estimators: neither targets the PATE in a new population, which is the goal of the IOSW and doubly robust methods above.
34. Line 464
    - Before: Suppose you have a small RCT of 400 patients comparing a new diabetes drug to standard of care, with MACE as the primary endpoint.
    - After: Suppose you have a small RCT of 400 patients that compares a new diabetes drug to standard of care and has MACE as its primary endpoint.
35. Line 468
    - Before: The naive pooled estimate might come out at $-2.5\%$ with a tight CI of $[-3.5\%, -1.5\%]$, an interval that excludes zero and is centered on the wrong value. The narrow CI lends false confidence to a biased estimate.
    - After: The naive pooled estimate might come out at $-2.5\%$ with a tight CI of $[-3.5\%, -1.5\%]$, an interval that excludes zero, is centered on the wrong value, and so lends false confidence to a biased estimate.
36. Line 478
    - Before: When the conditional mean outcome differs between studies ($E(Y_a \mid S = 1, W) \neq E(Y_a \mid W)$), the pooled-ATE is a different quantity from the trial's treatment effect, so an estimator consistent for it is biased for that effect.
    - After: (deleted)
37. Line 480
    - Before: The **RCT-ATE** estimand uses only the trial's outcome model but marginalizes over the broader covariate distribution:
    - After: The **RCT-ATE** estimand takes the outcome regression from the trial alone ($S = 1$) and averages it over the covariate distribution of the combined data:
38. Line 486
    - Before: The **bias** is the difference:
    - After: This is the trial's conditional effect averaged over everyone in the combined data. It equals the SATE of @sec-transport-targets when the trial and the external patients have the same covariate distribution, or when the effect does not vary with $W$. / When the conditional mean outcome differs between studies ($E(Y_a \mid S = 1, W) \neq E(Y_a \mid W)$), the pooled-ATE and the RCT-ATE are different quantities, so an estimator that is consistent for the pooled-ATE is biased for the RCT-ATE. The **bias** is the difference:
39. Line 494
    - Before: ES-CV-TMLE detects when $\Psi^{\#}$ is large enough to reject the external data.
    - After: ES-CV-TMLE estimates $\Psi^{\#}$ and rejects the external data when it is large enough.
40. Line 503
    - Before: The right strategy depends on whether the bias is small enough relative to the variance reduction.
    - After: (deleted)
41. Line 511
    - Before: Confounding in the RWD can instead distort outcome relationships and treatment assignment mechanisms.
    - After: Confounding in the external data can instead bias both functions.
42. Line 511
    - Before: The method protects against the distortion by:
    - After: The method protects against this bias by:
43. Line 517
    - Before: What the selector decides is whether the external data enter the analysis at all. It does not correct the bias they carry, so the protection comes entirely from being willing to discard them.
    - After: The selector decides only whether the external data enter the analysis. It does not correct the bias they carry, so it protects the estimate only by discarding them.
44. Line 522
    - Before: **In each training fold**, fit outcome regressions, treatment mechanisms, and study enrollment models.
    - After: **In each training fold**, fit the outcome regression, the treatment mechanism, and a model for the study indicator $S$.
45. Line 596
    - Before: Negative control outcome (household members $\leq 18$), which should not be affected by sanitation intervention.
    - After: Negative control outcome (household members $\leq 18$), which the sanitation intervention should not affect.
46. Line 599
    - Before: With unbiased external data, we expect most folds to select pooling, giving a narrower CI than RCT-only. The line reporting the percentage of folds that included the RWD is where to check.
    - After: With unbiased external data, we expect most folds to select pooling, giving a narrower CI than the RCT alone gives. To check, find the line of the printout that reports the percentage of folds that included the RWD.
47. Line 635
    - Before: The `adjustnco = TRUE` flag also adds the negative control outcome as a covariate in the outcome regression, as a proxy for the unmeasured confounder.
    - After: The second call sets `adjustnco = TRUE` (the first set it to `FALSE`). With `TRUE`, the negative control outcome enters the outcome regression as a covariate, as a proxy for the unmeasured confounder.
48. Line 635
    - Before: Read the two printouts together: with the trial sample unchanged, the selector should admit the external data in the first analysis and refuse them in the second.
    - After: Read the two printouts together: with the trial sample unchanged, ES-CV-TMLE should admit the external data in the first analysis and refuse them in the second.
49. Line 641
    - Before: Point estimates under the bias$^2$+variance selector (`b2v`, printed as "Without NCO") and the NCO-adjusted selector (`ncobias`, printed as "With NCO").
    - After: Point estimates under the bias$^2$+variance selector (`b2v`, printed as "Without NCO") and the NCO-based selector (`ncobias`, printed as "With NCO").
50. Line 652
    - Before: A-TMLE always pools the data and then learns, data-adaptively, how much that pooling biases the trial-population effect, so that it can subtract the bias back out.
    - After: **Adaptive TMLE (A-TMLE)** [@vanderlaan2024atmle] always pools the data and then learns, data-adaptively, how much that pooling biases the trial-population effect, so that it can subtract the bias back out.
51. Line 654
    - Before: **Adaptive TMLE (A-TMLE)** [@vanderlaan2024atmle] rests on one further observation: its efficiency gains depend on the **complexity** of the bias, not only on its magnitude.
    - After: How much precision A-TMLE gains depends on the **complexity** of the bias, not on its magnitude.
52. Line 662
    - Before: The bias term $\Psi^{\#}$ is learned rather than assumed. A-TMLE fits it with a flexible working model, the highly adaptive lasso (HAL), so the correction adapts to how complex the discrepancy between the trial and external outcome models really is.
    - After: A-TMLE fits the bias term $\Psi^{\#}$ with a flexible working model, the highly adaptive lasso (HAL), so the correction adapts to how complex the discrepancy between the trial and external outcome models really is.
53. Line 662
    - Before: When the bias has a low-complexity form, such as a constant shift between sources, a small working model captures it however large it is, and most of that precision is kept.
    - After: When the bias has a low-complexity form, such as a constant shift between sources, a small working model captures even a large bias, and most of that precision is kept.
54. Line 666
    - Before: **Estimate the pooled-ATE** $\tilde{\Psi}$ on the combined RCT + RWD data, using A-TMLE with its own HAL working model (`pooled_working_model` in the code below).
    - After: **Estimate the pooled-ATE** $\tilde{\Psi}$ on the combined RCT + RWD data, using a HAL working model that is fitted only for this step (`pooled_working_model` in the code below).
55. Line 667
    - Before: A-TMLE uses HAL to learn the bias structure data-adaptively, without pre-specifying its functional form.
    - After: A-TMLE uses HAL to learn the bias structure data-adaptively, so its functional form does not have to be pre-specified.
56. Line 670
    - Before: The targeting step makes the final estimator solve the efficient influence function equation.
    - After: Steps 1 and 2 each end with a targeting step, which makes the final estimator solve the efficient influence function equation.
57. Line 672
    - Before: The working model is a highly adaptive lasso because of what that class of functions can represent. HAL can approximate any cadlag function (right-continuous with left limits) of bounded variation, a broad class that includes step functions and smooth curves, so it captures complex bias patterns such as interactions and nonlinearities without the analyst specifying them in advance.
    - After: A-TMLE uses HAL for the working model because HAL can approximate any cadlag function (right-continuous with left limits) of bounded variation. This broad class includes step functions and smooth curves, so HAL captures complex bias patterns such as interactions and nonlinearities without the analyst specifying them in advance.
58. Line 676
    - Before: The two calls use the same dataset, covariates, and Super Learner libraries, and differ in whether the pooling-induced bias is corrected:
    - After: The code below fits a standard TMLE of the RCT-ATE with `nonparametric()` and then A-TMLE with `atmle()`. Both calls target the RCT-ATE and use the same dataset, covariates, and Super Learner library for the outcome regressions. `nonparametric()` fits the trial's treatment mechanism by logistic regression, the only `g_method` it accepts, and it uses no working model for the bias:
59. Line 748
    - Before: The comparison to print is the pooled estimate, the corrected estimate, and the estimated bias that separates them.
    - After: The code below prints the standard TMLE estimate of the RCT-ATE, then A-TMLE's pooled-ATE estimate, its estimated bias, and the corrected estimate, which is the pooled-ATE estimate minus the estimated bias.
60. Line 753
    - Before: cat("Standard TMLE (pooled, no bias correction):\n")
    - After: cat("Standard TMLE of the RCT-ATE (no working model for the bias):\n")
61. Line 772
    - Before: If it is large, A-TMLE corrected for substantial external data bias.
    - After: If it is large, A-TMLE subtracted a substantial pooling-induced bias from the pooled-ATE.
62. Line 780
    - Before: Both methods are valid approaches to data fusion. The choice depends on the setting:
    - After: The table compares what ES-CV-TMLE and A-TMLE do with external data under each kind of bias:
63. Line 799
    - Before: A-TMLE's efficiency gain depends on how complex the bias is, not on how large it is, because it learns the bias function instead of testing a global null [@vanderlaan2024atmle].
    - After: Because A-TMLE learns the bias function, its efficiency gain depends on how complex the bias is, not on how large the bias is [@vanderlaan2024atmle].
64. Line 803
    - Before: Agreement raises confidence in the conclusions. Substantial disagreement points to a bias structure one of the methods is handling poorly, so examine the estimated bias and the fold selections.
    - After: If the two estimates agree, you can be more confident in the conclusion. If they disagree substantially, that suggests one of the methods is handling the bias structure poorly, so examine A-TMLE's estimated bias and the folds in which ES-CV-TMLE included the external data.
65. Line 808
    - Before: This is internally valid, but it need not generalize to a broader target population when the trial enrolled a selected subset of patients.
    - After: The estimate is internally valid, but the effect among enrolled patients need not hold in a broader target population when the trial enrolled a selected subset of patients.
66. Line 885
    - Before: The squared term in $W_1$ keeps a main-terms logistic regression, the linear floor of the trial's learner library, from fitting the control-arm risk well, which leaves room for a flexible twin to add prognostic information.
    - After: The risk is curved in $W_1$, so a main-terms logistic regression cannot fit the control-arm risk well, which leaves room for a flexible twin to add prognostic information.
67. Line 887
    - Before: The twin is trained on `r n_hist` historical controls with the same covariate distribution as the trial, whose log-odds of the event are `r historical_shift` higher at every $W$ than those of the trial's controls.
    - After: The twin is trained on `r n_hist` historical controls. They have the same covariate distribution as the trial patients, and at every $W$ their log-odds of the event are `r historical_shift` higher than those of the trial's controls.
68. Line 967
    - Before: Its standard error shows how precisely `r sum(trial$A == 0)` concurrent controls can estimate a shift in the twin's mean prediction. A miscalibration that varies with $W$ would be harder to detect, because it would need a residual estimate within each covariate stratum.
    - After: Its standard error shows how precisely `r sum(trial$A == 0)` concurrent controls can estimate the twin's mean miscalibration. A miscalibration that varies with $W$ would be harder to detect, because detecting it would take a residual estimate within each covariate stratum.
69. Line 969
    - Before: The three estimators that need no learners are short functions.
    - After: The difference in means and the first two uses of the twin need no learner, so we code them as short functions.
70. Line 969
    - Before: The difference in means and the twin corrected by the concurrent controls are special cases of it, and `twin_as_control()` codes $\hat\psi_{\text{twin}}$ with the predictions treated as known.
    - After: The difference in means and the twin corrected by the concurrent controls are special cases of AIPW, and `twin_as_control()` codes $\hat\psi_{\text{twin}}$ with the predictions treated as known.
71. Line 999
    - Before: A main-terms logistic regression (`SL.glm`) is the linear floor.
    - After: A main-terms logistic regression (`SL.glm`) covers the linear family.
72. Line 999
    - Before: A third TMLE fit, without the twin, shows how much precision adjustment for $W$ gives without any external data.
    - After: A third TMLE fit, without the twin, uses no external data and shows how much precision comes from adjusting for $W$ alone.
73. Line 1048
    - Before: It applies four estimators: the difference in means, the twin as the control outcome, the twin corrected by the concurrent controls, and a logistic regression of $Y$ on $A$ and the twin's log-odds, standardized over the trial patients. Each TMLE fit with Super Learner takes most of a second, so the loop leaves TMLE out to keep the chapter fast to render. The logistic regression is the logistic analogue of PROCOVA, and it is also a TMLE. Because the allocation probability is known and the regression contains an intercept and $A$, TMLE started from this fit makes no update.
    - After: It applies four estimators: the difference in means, the twin as the control outcome, the twin corrected by the concurrent controls, and a fourth that fits a logistic regression of $Y$ on $A$ and the twin's prediction on the logit scale and averages its predicted risks under each arm over all trial patients. This fourth estimator is the logistic analogue of PROCOVA, and it is also a TMLE: because the allocation probability is known and the regression contains an intercept and $A$, TMLE started from this fit makes no update. Each Super Learner fit takes most of a second, so the loop leaves out the TMLE fits that use Super Learner to keep the chapter fast to render.
74. Line 1050
    - Before: Each comes with a Monte Carlo SE. For the bias, this is the empirical SE divided by the square root of the number of trials. For the empirical SE, it is the empirical SE divided by the square root of twice the number of trials less one. For a coverage $p$ it is $\sqrt{p(1-p)}$ divided by the square root of the number of trials.
    - After: The bias, the empirical SE, and the coverage each come with a Monte Carlo SE. With $R$ simulated trials (`n_rep` in the code), it is the empirical SE divided by $\sqrt{R}$ for the bias, the empirical SE divided by $\sqrt{2(R - 1)}$ for the empirical SE, and $\sqrt{p(1-p)/R}$ for a coverage of $p$.
75. Line 1087
    - Before: Using the twin as the control outcome had a bias of `r round(perf["Twin as control outcome", "bias"], 3)` (Monte Carlo SE `r round(perf["Twin as control outcome", "bias_mcse"], 3)`), against $-\bar\delta$ = `r round(-mean_miscal, 3)`.
    - After: The estimator that uses the twin as the control outcome had a bias of `r round(perf["Twin as control outcome", "bias"], 3)` (Monte Carlo SE `r round(perf["Twin as control outcome", "bias_mcse"], 3)`), against $-\bar\delta$ = `r round(-mean_miscal, 3)`.
76. Line 1087
    - Before: The miscalibration in this simulation is a constant shift in log-odds, which the logistic regression's intercept can absorb, while the mean correction removes only the average error on the risk scale and leaves the rest in its residuals. That difference may explain why the logistic regression had the smaller empirical SE of the two.
    - After: The miscalibration in this simulation is a constant shift in log-odds. The intercept of the logistic regression can absorb a shift of that form, while the correction by the concurrent controls removes only the mean miscalibration on the risk scale and leaves the variation of $\delta(W)$ in the residuals. That difference may explain why the logistic regression on the twin had a smaller empirical SE than the twin corrected by the concurrent controls.
77. Line 1089
    - Before: In the last three estimators, the twin enters as a fixed function of $W$ and randomization identifies the effect, so a miscalibrated twin costs precision and does not bias the estimate.
    - After: In the last two estimators, the twin enters as a fixed function of $W$ and randomization identifies the effect, so a miscalibrated twin costs precision and does not bias the estimate.
78. Line 1089
    - Before: Its gain in precision is limited by how much it improves the prediction of the outcome under control, the variance cannot fall below the efficiency bound for a trial of the same size, and the trial still needs enough concurrent controls to fit, check, and correct the twin.
    - After: Its gain in precision is limited by how much it improves the prediction of the outcome under control, the variance cannot fall below the efficiency bound for a trial of the same size, and the trial still needs enough concurrent controls to check and correct the twin, or to fit the outcome regression that uses it.
79. Line 1095
    - Before: We simulate an RCT and an RWD cohort, compare their covariate distributions, and estimate the ATE three ways:
    - After: We simulate an RCT and an RWD cohort, compare their covariate distributions, and estimate an ATE in three analyses, each for its own population:
80. Line 1174
    - Before: The table prints three numbers for three different estimands, so a difference between them is not evidence that any one is wrong.
    - After: Each row of the table estimates the ATE in a different population, so a difference between rows is not evidence that any one is wrong.
81. Line 1178
    - Before: A source membership model quantifies how distinguishable the RCT and RWD populations are.
    - After: To quantify how distinguishable the RCT and RWD populations are, we model the trial enrollment score, the probability of being in the RCT given the covariates.
82. Line 1194
    - Before: As long as each source has patients across the range of predicted probabilities the other occupies, the model does not by itself rule pooling out.
    - After: If each source has patients across the range of predicted probabilities that the other source occupies, this diagnostic alone gives no reason to rule out pooling.
83. Line 1198
    - Before: If the RWD carry no unmeasured confounding and the sources share one treatment effect, this gives doubly robust estimation and valid influence-curve inference.
    - After: The estimator is doubly robust, and its confidence interval is based on the influence function. The estimate has a causal reading for the pooled population only if the RWD has no unmeasured confounding and the sources share one treatment effect.
84. Line 1218
    - Before: The printed estimate and interval refer to the pooled population, under the two conditions named above. Set them beside the RCT-only row of the table.
    - After: Under the two conditions named above, the printed estimate and interval refer to the pooled population. Compare them with the RCT-only estimate in the table, which uses no RWD and refers to the trial population.
85. Line 1287
    - Before: Check covariate distributions before you borrow. One density plot per covariate, split by source, answers the question quickly:
    - After: Before you borrow from the RWD, plot the density of each covariate by source to see whether the two distributions overlap, as in @sec-hybrid-applied:
86. Line 1300
    - Before: Large discrepancies may call for transportability modeling. Non-overlapping regions signal positivity problems.
    - After: If the distributions differ widely, you may need transportability adjustments, and a region with patients from only one source signals a positivity problem.
87. Line 1311
    - Before: This two-stage matching holds the trial enrollment score and the RWD propensity score roughly constant across the analysis sample, which may improve the finite-sample robustness of both ES-CV-TMLE and A-TMLE.
    - After: Steps 3 and 4 match first on the trial enrollment score and then on the RWD propensity score, so both scores are roughly constant across the analysis sample, which may make both ES-CV-TMLE and A-TMLE more robust in finite samples.
88. Line 1317
    - Before: - **Propensity score overlap**: Plot $\hat{P}(S = 1 \mid W)$. If the RCT and RWD populations barely overlap, the external data cannot help and may introduce instability.
    - After: - **Overlap in the trial enrollment score**: Plot the trial enrollment score, $\hat{P}(S = 1 \mid W)$. If the scores of the RCT and RWD patients barely overlap, the RWD cannot help and may make the estimate unstable.
89. Line 1319
    - Before: Extreme values suggest near-positivity violations or highly influential observations.
    - After: Extreme values suggest near-violations of positivity or highly influential observations.
90. Line 1324
    - Before: Every hybrid analysis should include sensitivity checks that quantify how much the result depends on the external data:
    - After: Every hybrid analysis should include sensitivity analyses that quantify how much the result depends on the RWD:
91. Line 1329
    - Before: - Apply negative control analyses in the RWD part
    - After: - Apply negative control analyses in the RWD component
92. Line 1355
    - Before: If the trial population and RWD population occupy different regions of the covariate space, extrapolation replaces estimation.
    - After: If the trial population and the RWD population occupy different regions of the covariate space, the hybrid estimate rests on model extrapolation and not on data from comparable patients.
93. Line 1358
    - Before: In those cases, a pure RCT analysis with careful interpretation may be preferable. Adding RWD helps only when the assumptions hold and the data quality warrants it.
    - After: In those cases, the RCT-only analysis, interpreted carefully, may be preferable.
94. Line 1376
    - Before: Audit trail requirements in pre-specified analyses appear in the FDA guidance on externally controlled trials [@fda2023external].
    - After: The FDA guidance on externally controlled trials covers pre-specification of the analysis and audit trails [@fda2023external].
95. Line 1386
    - Before: Hybrid RCT-RWD designs extend the causal roadmap [@petersen2014causal; @dang2023causal] to a richer evidence ecosystem:
    - After: Hybrid designs combine a trial with RWD, and the Causal Roadmap [@petersen2014causal; @dang2023causal] extends to them:
96. Line 1390
    - Before: - The three transportability assumptions (S-exchangeability, S-positivity, and consistency) must be argued for, and checked where the data allow, before transporting any result. The propensity-for-study-membership model and the standardized mean difference plot are the main tools.
    - After: - Before you transport a result, argue for the three transportability assumptions (S-exchangeability, S-positivity, and consistency) and check them where the data allow. For the part the data can check, fit the model for study membership, $P(S = 1 \mid W)$, and plot the standardized mean differences.
97. Line 1391
    - Before: - **Naive pooling** is dangerous: a large, biased RWD can overwhelm a small, unbiased RCT and produce confidently wrong answers. The formal bias decomposition ($\Psi^{\#} = \tilde{\Psi} - \Psi$) makes this precise.
    - After: - **Naive pooling** is dangerous: a large RWD sample that is biased can dominate a small, unbiased RCT, and the pooled estimate then has a narrow confidence interval around a biased value. The bias decomposition ($\Psi^{\#} = \tilde{\Psi} - \Psi$) defines that bias as the pooled-ATE minus the RCT-ATE.
98. Line 1395
    - Before: Used carefully, these tools improve precision and generalizability. The guiding principle is to always report the RCT-only result alongside the hybrid result, and to be explicit about which population the estimand refers to. Hybrid designs extend the RCT rather than weaken it, but the extension is only as trustworthy as the assumptions and data quality behind the RWD component.
    - After: Always report the RCT-only result alongside the hybrid result, and say which population the estimand refers to. Hybrid methods improve precision and generalizability when they are used carefully, and how far you can trust the hybrid result depends on the assumptions and the data quality behind its RWD component.
99. Line 1405
    - Before: Because the observational data may carry unmeasured confounding that biases the treatment effect estimate. Naive pooling imports that bias into the combined estimate.
    - After: Naive pooling is dangerous because unmeasured confounding in the RWD may bias the RWD estimate of the treatment effect, and the pooled estimate inherits that bias.
100. Line 1405
    - Before: The result is a confident wrong answer.
    - After: (deleted)
101. Line 1412
    - Before: Because A-TMLE's efficiency gain depends on how complex the bias is, not on how large it is, it can still gain efficiency when a large bias leads ES-CV-TMLE to reject the external data, as long as that bias has a low-complexity form, such as a constant shift.
    - After: A-TMLE's efficiency gain depends on how complex the bias is, not on how large it is. A-TMLE can therefore still gain efficiency when a large bias leads ES-CV-TMLE to reject the external data, as long as that bias has a low-complexity form, such as a constant shift.
102. Line 1457
    - Before: Everything so far has assumed that conditioning on measured covariates is enough. @sec-beyond-exchangeability asks what identification is still possible when it is not, through instruments, negative controls, and proximal inference.
    - After: Everything so far has assumed that conditioning on measured covariates is enough to identify the effect. @sec-beyond-exchangeability asks what you can still identify when that assumption fails, and it covers instruments, negative controls, and proximal inference.

## Identification Beyond Conditional Exchangeability (`03-14-identification-beyond-exchangeability.qmd`)

1. Line 13
    - Before: Each one trades the no-unmeasured-confounding assumption for a different structural assumption that may be easier to defend in the problem at hand.
    - After: Each one replaces conditional exchangeability with a different structural assumption that may be easier to defend in the problem at hand.
2. Line 41
    - Before: Confounding by indication is the standard cautionary example.
    - After: The standard example of conditional exchangeability failing is confounding by indication.
3. Line 43
    - Before: That constraint takes the place of the no-unmeasured-confounding assumption. The new assumption is still untestable, but it is a different kind of claim, and in the right problem it is far more defensible because it follows from a known mechanism.
    - After: That constraint takes the place of conditional exchangeability. The constraint is still an untestable assumption, but in the right problem it is far more defensible because it follows from a known mechanism.
4. Line 49
    - Before: A variable that changes who gets treated for reasons unrelated to prognosis would do it, because the variation in treatment it creates is not related to the unmeasured driver.
    - After: You could do it with a variable that changes who gets treated and is itself unrelated to the confounder, because the variation in treatment that such a variable creates is then unrelated to the confounder as well.
5. Line 71
    - Before: Take two similar patients, one who happens to see a doctor with a strong preference for drug A and one who happens to see a doctor who prefers drug B. If the physician a patient sees does not depend on the patient's prognosis, the two patients are on average exchangeable in their own characteristics, yet they receive different treatments because of the prescriber. The prescriber's preference therefore changes treatment without being caused by the patient's prognosis [@hernan2016target].
    - After: Compare the patients of a physician who strongly prefers the first of two drugs with the patients of a physician who prefers the second. If which physician a patient sees does not depend on the patient's prognosis, the two groups are on average exchangeable in their own characteristics, yet they receive different treatments because their physicians prefer different drugs. The physician's preference therefore changes treatment without being caused by the patient's prognosis [@hernan2016target].
6. Line 73
    - Before: An instrument does not recover the average treatment effect under a weaker confounding assumption. It identifies a different estimand. Under a monotonicity assumption (no patient does the opposite of what the instrument encourages, so there are no defiers), an instrument identifies the local average treatment effect, the effect among the patients whose treatment the instrument actually moved [@imbens1994late].
    - After: An instrument does not give you the average treatment effect in exchange for a weaker assumption about confounding. Under a monotonicity assumption (no patient does the opposite of what the instrument encourages, so there are no defiers), it identifies a different estimand, the local average treatment effect, which is the effect among the patients whose treatment the instrument actually moved [@imbens1994late].
7. Line 73
    - Before: That is a real and often policy-relevant group, but it is not everyone.
    - After: Those patients are a real and often policy-relevant group, but they are a subset of the population, and the local effect describes only them.
8. Line 75
    - Before: The second cost is that the instrument's own conditions cannot be checked against the data.
    - After: The second cost is that the exclusion restriction and independence cannot be checked against the data.
9. Line 77
    - Before: Targeted learning extends to instrumental-variable estimands. Doubly robust and machine-learning-based estimators of the local effect exist, and they fit their nuisance models with the same Super Learner used elsewhere in this book.
    - After: The local average treatment effect can be estimated with targeted learning, whose doubly robust and machine-learning-based estimators fit their nuisance models with the same Super Learner used elsewhere in this book.
10. Line 79
    - Before: The simulation below asks a narrower question. When an unmeasured confounder is strong and the true treatment effect is zero, can an instrument recover that null where adjustment cannot? It compares a naive regression of outcome on treatment with a two-stage least squares instrumental-variable estimate on the same simulated data.
    - After: The simulation below uses two-stage least squares instead of those estimators. It simulates a strong unmeasured confounder and a true treatment effect of zero, fits a naive regression of the outcome on treatment and a two-stage least squares estimate to the same data, and asks whether the instrument recovers that null where the regression cannot.
11. Line 100
    - Before: It does not establish that the two estimates answer the same question in general.
    - After: It does not establish that the local effect an instrument identifies is, in general, the average effect in the whole population.
12. Line 100
    - Before: When the effect varies across patients, they are not.
    - After: When the effect varies across patients, the two can differ.
13. Line 108
    - Before: The negative-control diagnostics in @sec-advanced-diagnostics apply the same idea as a falsification check.
    - After: The negative-control diagnostics in @sec-advanced-diagnostics turn the same idea into a falsification test.
14. Line 110
    - Before: Used this way, a negative control is a falsification device. It can reveal bias, but it does not by itself remove it.
    - After: Used this way, a negative control is a falsification test, which can reveal bias but does not by itself remove it.
15. Line 110
    - Before: Proximal causal inference, the third strategy, goes further and turns the negative control from a falsification device into part of an estimator.
    - After: Proximal causal inference, the third strategy, goes further and turns the negative control from a falsification test into part of an estimator.
16. Line 118
    - Before: Answering yes takes two proxies of the unmeasured confounder rather than one.
    - After: The answer is yes, provided you have two proxies of the unmeasured confounder rather than one.
17. Line 118
    - Before: Used together, under conditions that link both of them to the hidden confounder, they identify the causal effect through a bridge function. The bridge function is a function of one proxy defined by an equation that involves the other, and it plays the role the unmeasured confounder would have played if it had been observed [@miao2018proximal].
    - After: Used together, under conditions that link both of them to the unmeasured confounder, they identify the causal effect through a bridge function. The bridge function takes one proxy as its argument and is defined by an equation that involves the other proxy. It plays the role the unmeasured confounder would have played had the confounder been observed [@miao2018proximal].
18. Line 120
    - Before: The reasoning holds even without the equations. Two imperfect, noisy measurements of the same hidden variable can, in combination, stand in for that variable in a way that neither could alone, in the same way that two angle measurements locate a point that one angle alone leaves undetermined.
    - After: Without the equations, the reasoning is that two proxies, each reflecting the same unmeasured confounder imperfectly and with noise, can together stand in for it where neither could alone, as two angle measurements locate a point that one angle leaves undetermined.
19. Line 122
    - Before: A concrete pharmacoepidemiologic instance makes the conditions easier to check. Baseline disease severity is unmeasured.
    - After: Suppose baseline disease severity is the unmeasured confounder in a pharmacoepidemiologic study.
20. Line 134
    - Before: Even when all three conditions hold, monotonicity leaves the effect identified only among the patients the instrument moved.
    - After: Even when all three conditions hold and monotonicity is added, the instrument identifies the effect only among the patients it moved.
21. Line 136
    - Before: A negative-control analysis depends on finding a control that shares the confounding structure of the real analysis while being unaffected by the causal link in question.
    - After: A negative-control analysis depends on finding a control that shares the confounding of the main analysis and that the treatment cannot cause (or, for a control exposure, that cannot cause the outcome).
22. Line 136
    - Before: Proximal inference depends on two valid proxies, on completeness conditions that are hard to verify, and on software and expertise that are still developing.
    - After: Proximal inference depends on two valid proxies, on completeness conditions that cannot be tested, and on software and expertise that are still developing.
23. Line 138
    - Before: None of these strategies escapes untestable assumptions. Each one relocates them. The reason to choose one is that its assumption follows from something you know about how the data were generated: a known prescribing mechanism, a biologically impossible link, a measured proxy for a known confounder. That is a different kind of claim from hoping the covariate list is complete.
    - After: Each of these strategies replaces conditional exchangeability with another untestable assumption, and the reason to choose one is that its assumption follows from something you know about how the data were generated: a known prescribing mechanism, a biologically impossible link, a measured proxy for a known confounder.
24. Line 140
    - Before: When no such substantive justification is available, switching designs gains nothing, because the new design's assumptions are no more defensible than the one you left behind.
    - After: When you have no such justification, changing strategy gains nothing, because the new strategy's assumptions are no more defensible than the conditional exchangeability you gave up.
25. Line 140
    - Before: Partial identification is a second response. When point identification fails, Manski-style nonparametric bounds give up a single number in exchange for an identification region that is guaranteed to contain the effect under much weaker premises [@manski1990bounds].
    - After: A second response is partial identification. When point identification fails, Manski-style nonparametric bounds give up a single number in exchange for an identification region that is guaranteed to contain the effect under much weaker assumptions [@manski1990bounds].
26. Line 146
    - Before: Negative controls appear in @sec-advanced-diagnostics as a falsification diagnostic. Here they are framed as the entry point to an estimation strategy. Transportability (@sec-transportability) is a different identification problem: generalizing an effect to a new population rather than removing unmeasured confounding within one.
    - After: Negative controls appear in @sec-advanced-diagnostics as a falsification test, and this chapter presents them as the starting point for proximal inference, an identification strategy. Transportability is a different identification problem: generalizing an effect to a new population rather than removing unmeasured confounding within one.
27. Line 175
    - Before: It detects the problem. It does not by itself fix it.
    - After: A negative control outcome detects the problem but does not by itself fix it.
28. Line 182
    - Before: A negative control uses one proxy of the unmeasured confounder to test for bias, whereas proximal inference, under conditions on the proxies, combines a treatment-inducing proxy and an outcome-inducing proxy to actually identify and remove the effect of the unmeasured confounder, turning the diagnostic into an estimator.
    - After: A negative control uses one proxy of the unmeasured confounder to test for bias, whereas proximal inference combines a treatment-inducing proxy and an outcome-inducing proxy, under conditions on both, to identify the causal effect despite the unmeasured confounder, and in doing so it turns the negative control from a falsification test into part of an estimator.

## Lessons from the Antiretroviral Therapy Case Study (`04-03-case-study-synthesis.qmd`)

1. Line 11
    - Before: - Retrace the Causal Roadmap as it was applied to the antiretroviral therapy cohort
    - After: - Retrace the Causal Roadmap as it was applied to the HAART cohort
2. Line 13
    - Before: - Name what would have to be true for the final estimate to carry a causal reading
    - After: - Name what would have to be true for an estimate of the protocol's effect to carry a causal reading
3. Line 27
    - Before: Throughout this handbook we have used one running example, the simulated longitudinal HIV antiretroviral therapy cohort [@vanderwal2011ipw], together with chapter-specific simulations.
    - After: Throughout this handbook we have used one running example, the simulated cohort of people living with HIV who may start highly active antiretroviral therapy (the HAART cohort) [@vanderwal2011ipw], together with chapter-specific simulations.
4. Line 31
    - Before: Without the roadmap, a researcher would likely fit a Cox or pooled logistic regression, adjust for time-varying CD4 because it is a confounder, and report the hazard ratio as the effect of highly active antiretroviral therapy (HAART).
    - After: Without the roadmap, a researcher would likely fit a Cox or pooled logistic regression, adjust for time-varying CD4 because it is a confounder, and report the hazard ratio as the effect of HAART.
5. Line 37
    - Before: The protocol also forced the identification assumptions into the open, and each was stated: consistency, sequential exchangeability for treatment and dropout, positivity, and no interference.
    - After: Writing the protocol also required us to state each identification assumption: consistency, sequential exchangeability for treatment and dropout, positivity, and no interference.
6. Line 37
    - Before: Only with the estimand and those assumptions fixed did the estimation chapters fit estimators of it. G-computation [@robins1986gformula] and inverse probability of treatment weighting (IPTW) came first, followed by targeted maximum likelihood estimation (TMLE) [@vanderLaan2006tmle], and each used Super Learner [@vanderLaan2007superlearner] for flexible nuisance estimation. All three were compared on the same cohort, and because all three estimate one estimand, any disagreement among their estimates is a disagreement between estimators and not between questions.
    - After: We fixed the estimand and those assumptions first, and only then did we fit estimators. We then fit g-computation [@robins1986gformula] and inverse probability of treatment weighting (IPTW), followed by targeted maximum likelihood estimation (TMLE) [@vanderLaan2006tmle], each with Super Learner [@vanderLaan2007superlearner] for flexible nuisance estimation. We compared all three on the same cohort, and because they estimate one estimand, any disagreement among their estimates is a disagreement between estimators and not between questions.
7. Line 39
    - Before: One qualification applies to all of those point-treatment analyses. They used a one-row-per-patient snapshot in which treatment means ever initiating HAART during follow-up, which is not the strategy the protocol defines. That snapshot builds in immortal time bias that favors HAART and counts patients who drop out as survivors (@sec-design-time-zero), so those analyses demonstrated the methods without estimating the protocol's effect.
    - After: All three of those analyses were point-treatment analyses of a one-row-per-patient snapshot, in which treatment means ever initiating HAART during follow-up, which is not the strategy the protocol defines. That snapshot counts patients who drop out as survivors and builds in immortal time bias that favors HAART (@sec-design-time-zero), so those analyses demonstrated the methods without estimating the protocol's effect.
8. Line 41
    - Before: ## Why time-dependent confounding required longitudinal methods
    - After: ## Why time-varying confounding required longitudinal methods
9. Line 43
    - Before: Because CD4 is both a consequence of prior treatment and a cause of future treatment, an analyst working inside a single regression has two options and no sound one:
    - After: Because CD4 is both a consequence of prior treatment and a cause of future treatment, an analyst working inside a single regression has to either leave time-varying CD4 out or adjust for it:
10. Line 50
    - Before: Longitudinal TMLE, a doubly robust estimator of the same quantity, uses both models.
    - After: Longitudinal TMLE, a doubly robust estimator of the same estimand, combines the treatment and dropout models that IPTW fits with the outcome models that g-computation fits.
11. Line 54
    - Before: The HIV and HAART example is typical of a pattern that recurs across clinical medicine.
    - After: The HAART example is typical of a pattern that recurs across clinical medicine.
12. Line 67
    - Before: In each of these settings, estimating causal effects correctly calls for the methods covered in this handbook rather than standard regression. The Causal Roadmap supplies the structure, and the estimation methods (g-computation, IPTW, TMLE, longitudinal TMLE) supply the tools.
    - After: In each of these settings, an analyst needs the Causal Roadmap to fix the question, and needs the estimators covered in this handbook (g-computation, IPTW, TMLE, longitudinal TMLE) in place of standard regression to estimate the effect.
13. Line 75
    - Before: "Comparison of approaches for the HAART case study"
    - After: "Comparison of approaches for the HAART cohort"
14. Line 92
    - Before: The first three rows fail on treatment-confounder feedback, and the last three handle it. All three of those last rows address confounding, handle feedback, and estimate a marginal effect, so the only column that separates them is the last one: the bootstrap for g-computation, sandwich standard errors for the marginal structural model fitted with inverse probability weights, and the influence curve for TMLE.
    - After: The crude comparison and the two regressions do not handle treatment-confounder feedback. G-computation, IPTW, and TMLE all address confounding, handle feedback, and estimate a marginal effect, so the table separates them only in the inference column: the bootstrap for g-computation, sandwich standard errors for IPTW of the marginal structural model, and the influence curve for TMLE.
15. Line 94
    - Before: Even after longitudinal methods, the results still rest on untestable identification assumptions.
    - After: Even when we estimate the protocol's effect with longitudinal methods, the estimate still rests on untestable identification assumptions.
16. Line 94
    - Before: Of the gaps named earlier, engagement in care before treatment is a plausible one in a real cohort like this: patients who attend clinic regularly may be both more likely to start HAART and healthier, which can inflate the apparent benefit.
    - After: Of the three places where exchangeability might fail, engagement in care before treatment is a plausible one in a real cohort like this one, because patients who attend clinic regularly may be both more likely to start HAART and healthier, which can inflate the apparent benefit.
17. Line 96
    - Before: Each step in the move from naive regression to longitudinal TMLE solves a concrete problem that the previous approach could not. Because every step used the same cohort, each problem and each solution could be shown in an estimate rather than argued in general terms.
    - After: Each estimator on the way from standard regression to longitudinal TMLE solves a concrete problem that the estimator before it could not. Because we fit every estimator to the same cohort, we could show each problem and each solution in an estimate instead of arguing it in general terms.
18. Line 101
    - Before: - Hernan MA, Brumback B, Robins JM (2000). Marginal structural models to estimate the causal effect of zidovudine on the survival of HIV-positive men. *Epidemiology* 11(5):561-570.
    - After: - [@hernan2000]: a marginal structural model analysis of the effect of zidovudine on the survival of HIV-positive men.

## Glossary of abbreviations and terms (`glossary.qmd`)

1. Line 22
    - Before: **Causal gap.** The difference between a causal estimand and the statistical estimand that equals it when the identification assumptions hold, which is nonzero whenever an identification assumption fails.
    - After: **Causal gap.** The difference between a causal estimand and its statistical estimand. The two are equal when the identification assumptions hold, and they can differ when one fails.
2. Line 28
    - Before: Reduces the credibility cost of investigator degrees of freedom in observational analyses.
    - After: An observational analysis loses credibility when investigators are free to choose among analyses after seeing the outcome, and locking the plan removes that freedom.
3. Line 30
    - Before: Directed Acyclic Graph.** A graph in which nodes are variables and directed arrows encode assumed causal relationships, with no directed cycles.
    - After: Directed Acyclic Graph.** A graph with no directed cycles, in which nodes are variables and directed arrows encode assumed causal relationships.
4. Line 50
    - Before: Combining RWD with trial data is the subject of @sec-hybrid-designs.
    - After: (deleted)
5. Line 68
    - Before: **Positivity / overlap.** Every covariate stratum has nonzero probability of receiving each treatment value:
    - After: **Positivity / overlap.** In every covariate stratum, a patient has a nonzero probability of receiving each treatment value:
6. Line 68
    - Before: *Practical* positivity violations occur when this probability is technically nonzero but extreme; *structural* violations occur when it is exactly zero by design or definition.
    - After: *Practical* positivity violations occur when this probability is technically nonzero but extreme. *Structural* violations occur when it is exactly zero by design or definition.
7. Line 76
    - Before: Consistent if *either* the outcome model *or* the treatment model is correctly specified.
    - After: The estimator is consistent if *either* the outcome model *or* the propensity model is correctly specified.
8. Line 80
    - Before: **Clever covariate.** The covariate built from the estimated propensity score, $H(A, W) = A/g(W) - (1-A)/(1-g(W))$ for the ATE, along which the TMLE targeting step updates the initial outcome model. Very large values signal near-positivity violations.
    - After: **Clever covariate.** The covariate along which the TMLE targeting step updates the initial outcome model. It is built from the estimated propensity score, and for the ATE it is $H(A, W) = A/g(W) - (1-A)/(1-g(W))$. Very large values signal a practical positivity violation.
9. Line 82
    - Before: Useful under near-positivity violations.
    - After: Useful under practical positivity violations.
10. Line 88
    - Before: Parametric models and many regularized learners satisfy it. Aggressive machine learning can violate it. Cross-fitting (CV-TMLE) removes the requirement.
    - After: Parametric models and many regularized learners satisfy the condition, but aggressive machine learning can violate it. Cross-fitting (CV-TMLE) removes the need for it.
11. Line 94
    - Before: **G-formula / g-methods.** Robins's identification formula and the estimation strategies built on it (g-computation, IPTW with MSMs, and g-estimation of structural nested models) that handle time-varying treatments and confounders in the presence of treatment-confounder feedback. TMLE and L-TMLE are not g-methods. They are doubly robust estimators of the same quantities.
    - After: **G-formula / g-methods.** The g-formula is Robins's identification formula. The g-methods are the estimation strategies built on it (g-computation, IPTW with MSMs, and g-estimation of structural nested models), which handle time-varying treatments and confounders in the presence of treatment-confounder feedback. TMLE and L-TMLE estimate the same quantities as the g-methods and are doubly robust, but they are not g-methods.
12. Line 96
    - Before: Highly Adaptive Lasso.** A non-parametric estimator with a convergence-rate guarantee fast enough to support efficient TMLE without sample-splitting.
    - After: Highly Adaptive Lasso.** A non-parametric estimator that is guaranteed to converge fast enough for TMLE to be efficient without cross-fitting.
13. Line 98
    - Before: See @sec-transportability.
    - After: (deleted)
14. Line 116
    - Before: Targeted Maximum Likelihood Estimation.** A doubly robust, semiparametric efficient estimator that updates an initial outcome estimate using a targeting step driven by the propensity score and gives asymptotically normal estimates and valid confidence intervals under weak conditions on the nuisance estimators.
    - After: Targeted Maximum Likelihood Estimation.** A doubly robust, semiparametric efficient estimator. A targeting step driven by the propensity score updates the initial outcome model, and the resulting estimates are asymptotically normal with valid confidence intervals under weak conditions on the nuisance estimators.
15. Line 132
    - Before: The combination antiretroviral regimens used in the running HIV case study; HAART is the historical term from the cohort era and is used throughout because the literature this dataset comes from uses it.
    - After: The combination antiretroviral regimens used in the running HIV case study. The handbook uses HAART throughout because the simulated case-study cohort (`haartdat`) and the marginal structural model literature it is built to reflect use the term, although it is now historical.
16. Line 138
    - Before: **Immortal time bias.** The bias that arises when person-time before a treatment-defining event is misclassified as "exposed," guaranteeing survival for the early portion of follow-up.
    - After: **Immortal time bias.** The bias that arises when the person-time before the event that defines a patient as treated is classified as "exposed," although the patient had to survive that time to be classified as treated.

## Notation cheat sheet (`notation.qmd`)

1. Line 10
    - Before: Each chapter defines its terms at first use. Collecting them here means that a reader who meets a symbol again several chapters later can look it up without backtracking to find where it was introduced. The running example is the HIV antiretroviral therapy cohort, so the plain-language column uses it where helpful.
    - After: Each chapter defines its symbols at first use, and this page collects them so that you can look up a symbol you meet again several chapters later without going back to find where it was introduced. The "Plain meaning" column draws its examples, where helpful, from the running example, the HAART cohort of people living with HIV.
2. Line 12
    - Before: Where a symbol carries more than one meaning in the book, the entry says which chapter uses which meaning, so that a clash such as $\tau$ for a time horizon and $\tau(W)$ for a conditional effect does not go unnoticed.
    - After: Where a symbol carries more than one meaning in the handbook, such as $\tau$ for a time horizon and $\tau(W)$ for a conditional effect, the entry says which chapter uses which meaning.
3. Line 22
    - Before: | $C$ | Censoring indicator | Marks a patient lost to follow-up before the outcome is observed. In the longitudinal chapters $C_t$ marks censoring at visit $t$, and `lmtp` reverses the coding: its censoring indicator is 1 while the patient is still observed (@sec-applied-lmtp).
    - After: | $C$ | Censoring indicator | Equals 1 for a patient lost to follow-up before the outcome is observed. In the longitudinal chapters $C_t$ marks censoring at visit $t$. `lmtp` codes it the other way: its censoring indicator is 1 while the patient is still observed (@sec-applied-lmtp).
4. Line 30
    - Before: | $L_t$ | Time-varying covariate at visit $t$ | For example CD4 measured at each visit; both confounder and consequence of past treatment. |
    - After: | $L_t$ | Time-varying covariate at visit $t$ | For example CD4 measured at each visit. It is a confounder, and it is also a consequence of past treatment. |
5. Line 35
    - Before: | $d(W)$ | Treatment rule | A decision: given covariates $W$, what treatment to assign.
    - After: | $d(W)$ | Treatment rule | A function of the covariates $W$ that returns the treatment to assign.
6. Line 39
    - Before: | $S$ | Study/sample indicator | Marks trial versus target population in transportability (@sec-transportability). |
    - After: | $S$ | Study/sample indicator | Marks trial versus target population in transportability. |
7. Line 51
    - Before: Also written $Y^{a=1}$ for a named level and $Y_a$ (@sec-hybrid-designs); a subscript $i$, as in $Y_i(a)$, marks patient $i$ (@sec-roadmap). |
    - After: Also written $Y^{a=1}$ for a named level; a subscript $i$, as in $Y_i(a)$, marks patient $i$ (@sec-roadmap). |
8. Line 72
    - Before: | $\Psi$, $\hat\Psi$ | Estimand mapping, estimate | $\Psi$ turns a data distribution into the target number; $\hat\Psi$ is its sample estimate.
    - After: | $\Psi$, $\hat\Psi$ | Estimand mapping, estimate | $\Psi$ maps a data distribution to the target parameter (the statistical estimand), and $\hat\Psi$ is the estimate of that parameter from the sample.
9. Line 73
    - Before: | $D(O)$ | Efficient influence function | How much one patient pulls the estimate; its spread gives the standard error (@sec-doubly-robust-tmle). Also written $D_i$ for patient $i$ and $D^*$ (@sec-tte-competing); in code it is often stored as `EIC` or `IC`. |
    - After: | $D(O)$ | Efficient influence function | Its value for one patient measures how far that patient's record moves the estimate, and the spread of the values across patients gives the standard error (@sec-doubly-robust-tmle). Also written $D_i$ for patient $i$ and $D^*$ (@sec-tte-competing). In code it is often stored as `EIC` or `IC`. |
10. Line 75
    - Before: | $\hat Q$, $Q_n$; $\bar Q_0$; $Q^*$ | Estimate, true value, targeted fit | A hat or a subscript $n$ marks a fitted estimate ($\hat g$, $\hat\psi$, $P_n$); a subscript 0 marks the true value ($\bar Q_0$, $g_0$, $\psi_0$, $P_0$); a star marks the fit after targeting. Exceptions: in $Q_n^0$ the superscript 0 marks the initial fit, and $Q_1^*(W)$, $Q_0^*(W)$, $H_1$, and $H_0$ mark the treatment arm (@sec-doubly-robust-tmle); in the longitudinal chapters a subscript $t$ marks the visit. |
    - After: | $\hat Q$, $Q_n$; $\bar Q_0$; $Q^*$ | Estimate, true value, targeted fit | A hat or a subscript $n$ marks a fitted estimate ($\hat g$, $\hat\psi$, $P_n$), a subscript 0 marks the true value ($\bar Q_0$, $g_0$, $\psi_0$, $P_0$), and a star marks the fit after targeting. Exceptions: in $Q_n^0$ the superscript 0 marks the initial fit, and in $H_1$ and $H_0$ the subscript 1 or 0 marks the treatment arm, not the true value (@sec-doubly-robust-tmle). In the longitudinal chapters a subscript $t$ marks the visit. |
11. Line 76
    - Before: | $Q_t$, $Q_t^*$ | Sequential outcome regressions | In L-TMLE, the regression at visit $t$ of the next visit's targeted prediction (of $Y$, at the last visit) on the history up to $t$, before and after targeting (@sec-ltmle-by-hand). |
    - After: | $Q_t$, $Q_t^*$ | Sequential outcome regressions | In L-TMLE, the regression fit at visit $t$. Its outcome is the next visit's targeted prediction (or $Y$ itself at the last visit) and its predictors are the history up to $t$. $Q_t$ is the fit before targeting and $Q_t^*$ the fit after (@sec-ltmle-by-hand). |
12. Line 98
    - Before: | AIPW | A doubly robust estimator: it combines the outcome and treatment models so either one being right suffices (@sec-doubly-robust-tmle). |
    - After: | AIPW | A doubly robust estimator: it combines the outcome model and the propensity model, and it needs only one of the two to be right (@sec-doubly-robust-tmle). |
13. Line 99
    - Before: | TMLE | A doubly robust substitution estimator that updates the outcome model and stays in the valid range (@sec-doubly-robust-tmle). |
    - After: | TMLE | A doubly robust substitution estimator: it updates the outcome model, and its estimate stays in the valid range of the parameter (@sec-doubly-robust-tmle). |
14. Line 101
    - Before: | HAL | A flexible learner with a convergence guarantee targeted learning can rely on. |
    - After: | HAL | A flexible learner that is guaranteed to converge fast enough for TMLE to be efficient. |

## Annotated Bibliography (`anotated_bibliography.Rmd`)

1. Line 12
    - Before: This bibliography is under active development. Entries will be expanded and additional references added.
    - After: We will expand these entries and add more references.
2. Line 15
    - Before: Core readings in modern causal inference, targeted learning, and real-world evidence generation. Each annotation summarizes why the paper matters and what it contributes.
    - After: This appendix lists core readings in causal inference, targeted learning, and real-world evidence. Each annotation says what the entry contributes and why it matters.
3. Line 22
    - Before: The paper introducing the Causal Roadmap as a structured framework for causal analysis. Stresses the separation of causal question, identification, and estimation.
    - After: Introduces the Causal Roadmap and stresses that the causal question, identification, and estimation are separate steps.
4. Line 25
    - Before: Extends the roadmap to RWE settings with explicit data quality assessment and reporting requirements.
    - After: Extends the Causal Roadmap to real-world evidence studies, adding explicit steps for assessing data quality and for reporting.
5. Line 28
    - Before: Defines target trial emulation, a cornerstone idea for translating causal inference to observational study design.
    - After: Defines target trial emulation, in which you write the protocol of the randomized trial that would answer your question and then design the observational study to emulate it.
6. Line 31
    - Before: The standard graduate textbook for causal inference. Covers potential outcomes, DAGs, g-methods, and longitudinal causal inference. Freely available online.
    - After: The standard graduate textbook for causal inference, free online, which covers potential outcomes, DAGs, g-methods, and longitudinal settings.
7. Line 45
    - Before: Establishes balancing properties and conditions for valid causal inference using propensity scores.
    - After: It proves the balancing property of the propensity score and gives the conditions under which adjusting for the score supports valid causal inference.
8. Line 51
    - Before: Introduces ensemble learning via cross-validation for optimal prediction. The oracle inequality guarantees asymptotic optimality relative to the best combination of candidates.
    - After: Introduces Super Learner, which uses cross-validation to weight a library of candidate learners. The paper proves the oracle inequality, which says that, asymptotically, Super Learner predicts as well as the best combination of its candidate learners.
9. Line 57
    - Before: Introduces CV-TMLE, which relaxes Donsker-class conditions for valid inference when using data-adaptive learners.
    - After: Introduces CV-TMLE. TMLE with data-adaptive learners needs Donsker-class conditions for valid inference, and CV-TMLE relaxes them.
10. Line 64
    - Before: The paper that introduced marginal structural models and IPTW for longitudinal data with time-varying confounding.
    - After: Introduces marginal structural models and IPTW for longitudinal data with time-varying confounding.
11. Line 70
    - Before: Introduces the LMTP framework for realistic longitudinal interventions that depend on the natural treatment value. Enables feasible shift interventions that respect positivity.
    - After: Introduces longitudinal modified treatment policies (LMTP), which set treatment at each time point as a function of its natural value. Because the policy depends on the natural value, you can define a policy for which positivity holds.
12. Line 77
    - Before: The standard risk-of-bias assessment tool for observational studies. Organizes bias into domains (confounding, selection, measurement, reporting).
    - After: ROBINS-I, the standard tool for assessing risk of bias in observational studies. It organizes bias into domains (confounding, selection, measurement, reporting).
13. Line 80
    - Before: Introduces E-values for quantifying robustness to unmeasured confounding on the risk ratio scale.
    - After: Introduces the E-value, the minimum strength of association, on the risk ratio scale, that an unmeasured confounder would need with both treatment and outcome to explain away an observed effect.
14. Line 87
    - Before: Establishes the regulatory framework for using RWD/RWE in regulatory decisions.
    - After: Sets out the FDA's framework for using real-world data and real-world evidence in regulatory decisions.

## Other Resources (`other_resources.Rmd`)

1. Line 10
    - Before: External textbooks, courses, software, and reference sites for causal inference and targeted learning. The list favors freely available, actively maintained resources.
    - After: This appendix lists external textbooks, courses, software, research groups, and workshops for causal inference and targeted learning. We favored resources that are free and actively maintained.
2. Line 12
    - Before: ## Foundational textbooks (free online)
    - After: ## Foundational textbooks
3. Line 16
    - Before: A concise modern review of the efficiency theory behind doubly robust and targeted estimators, for readers who want the theory behind the influence-function machinery.
    - After: A concise modern review for readers who want the efficiency theory, including influence functions, behind doubly robust and targeted estimators.
4. Line 26
    - Before: Free Coursera course on confounding, IPW, and g-methods for an epidemiology audience (Jason Roy).
    - After: Free Coursera course for epidemiologists on confounding, matching and propensity scores, IPTW, and instrumental variables (Jason Roy).
5. Line 30
    - Before: Applied, econometrics-flavoured treatment of causal designs (Scott Cunningham).
    - After: Applied introduction to the study designs that econometricians use for causal questions (Scott Cunningham).
6. Line 35
    - Before: Maintenance and channel status below are current as of mid-2026; because that status is the most perishable part of any software list, confirm a package's version and channel before relying on it. A fuller survey of targeted-learning packages, with versions, download counts, and recommendations by estimand, is given in the TMLE software scoping review (Mertens and colleagues).
    - After: For each package below we give the maintenance status and the distribution channel (CRAN, GitHub, r-universe, Bioconductor, or PyPI), both current as of mid-2026. These details go out of date faster than anything else in a software list, so confirm a package's status and channel before you rely on the package.
7. Line 39
    - Before: - [`tmle`](https://cran.r-project.org/package=tmle): point-treatment ATE, risk ratio, odds ratio, and marginal structural model parameters; the reference implementation.
    - After: - [`tmle`](https://cran.r-project.org/package=tmle): the reference implementation, for the point-treatment ATE, risk ratio, odds ratio, and marginal structural model parameters.
8. Line 41
    - Before: - [`ltmle`](https://cran.r-project.org/package=ltmle): longitudinal TMLE for time-varying treatment and confounding; reports the g-computation and IPW estimates alongside the targeted one.
    - After: - [`ltmle`](https://cran.r-project.org/package=ltmle): longitudinal TMLE for time-varying treatment and confounding. It also returns an IPTW estimate, and with `gcomp = TRUE` it returns the g-computation estimate in place of the TMLE estimate.
9. Line 42
    - Before: - [`lmtp`](https://cran.r-project.org/package=lmtp): longitudinal modified treatment policies (static, dynamic, and feasible shifts), point and longitudinal, including survival with competing risks.
    - After: - [`lmtp`](https://cran.r-project.org/package=lmtp): modified treatment policies for point and longitudinal treatments (static interventions, dynamic interventions, and feasible shifts), including survival outcomes with competing risks.
10. Line 43
    - Before: - [`txshift`](https://cran.r-project.org/package=txshift): population mean under an additive shift of a continuous exposure, with two-phase sampling.
    - After: - [`txshift`](https://cran.r-project.org/package=txshift): population mean outcome under an additive shift of a continuous treatment, including in data from two-phase sampling designs.
11. Line 48
    - Before: Both are archived from CRAN and now install from GitHub; `lmtp` is the maintained CRAN alternative for survival with competing risks.
    - After: Both are archived from CRAN and now install from GitHub. `lmtp` is the maintained CRAN alternative for survival with competing risks.
12. Line 50
    - Before: - Near-positivity violations:
    - After: - Near violations of positivity:
13. Line 51
    - Before: - Optimal individualized rules:
    - After: - Optimal treatment regimes:
14. Line 51
    - Before: For exploratory CATE, [`grf`](https://cran.r-project.org/package=grf) and `policytree`.
    - After: To explore conditional average treatment effects (CATE), use [`grf`](https://cran.r-project.org/package=grf) and `policytree`.
15. Line 57
    - Before: - [`hal9001`](https://cran.r-project.org/package=hal9001): highly adaptive lasso; [`origami`](https://cran.r-project.org/package=origami): cross-validation; [`haldensify`](https://cran.r-project.org/package=haldensify): HAL conditional density estimation for shift-intervention nuisances. The [tlverse](https://github.com/tlverse) ecosystem (`sl3`, `tmle3`) ties these together.
    - After: - [`hal9001`](https://cran.r-project.org/package=hal9001) fits the highly adaptive lasso (HAL), [`origami`](https://cran.r-project.org/package=origami) runs cross-validation, and [`haldensify`](https://cran.r-project.org/package=haldensify) uses HAL to estimate the conditional densities that estimators of shift interventions need as nuisance functions. `hal9001` and `origami` are part of the [tlverse](https://github.com/tlverse) ecosystem, with `sl3` for Super Learner and `tmle3` for TMLE.
16. Line 61
    - Before: - [`causalml`](https://pypi.org/project/causalml/) and [`zEpid`](https://pypi.org/project/zepid/): point-treatment TMLE for the ATE; [`pytmle`](https://pypi.org/project/pytmle/): survival and competing risks. No Python package yet spans longitudinal, modified-treatment-policy, mediation, or high-dimensional estimands, so use the R tools for those.
    - After: - [`causalml`](https://pypi.org/project/causalml/) and [`zEpid`](https://pypi.org/project/zepid/) offer point-treatment TMLE for the ATE, and [`pytmle`](https://pypi.org/project/pytmle/) covers survival and competing risks. No Python package yet covers longitudinal treatments, modified treatment policies, mediation, or high-dimensional biomarker importance, so use the R packages for those.

# Findings not applied, for Andrew to decide

These are findings that would change a claim, a number, a hedge, a heading, a label printed by code, or notation, or that need a fact I could not check. Line numbers are those the line editor saw, so they can be a few lines off in the current file.

Policy used throughout: code chunks, code comments, printed labels, chunk options (including `fig-cap`), heading wording, and anything that would change a claim, a number, or a hedge were not edited. Findings on those are listed here.

### index.qmd
1. Line 50, `fig-book-map` caption: "Most Part VI chapters stand alone" can be read as independent of the earlier parts, which contradicts "every part assumes the one above it". Caption is a chunk option. Suggested: "The Part VI chapters do not depend on one another, except that optimal treatment regimes builds on effect modification".
2. Line 57, figure box: "shift interventions" is never tied to "longitudinal modified treatment policies (LMTP)" in the text. Figure code.
3. Line 70: "If you already work with g-methods, Part I and Part IV are where this handbook departs furthest..." states a fact after an instruction. The editor suggested "start with Part I and Part IV, where..."; that adds a recommendation, so it is yours to make.
4. Line 23: "supported by a gift from Gilead Sciences" can attach to the handbook, the work, or the Center. Needs the fact.
5. Line 13 says the emphasis is "pharmacoepidemiology and clinical trial analysis"; line 27 and the brief describe a reader working on observational health data.
6. Headings "Who is this book for?" and "How to use this book" say "book" where the text now says "handbook". Heading wording left alone.
7. "Super Learner" (line 38) and "the Super Learner" (line 13) alternate.

### 00-short-course.qmd
1. Code comment in chunk `m4-lmtp`: "this is the fit the original broken example never created". The reader has never seen a broken example. Suggested: "# Fit the natural-course (reference) regime, which the contrast needs as `ref`".
2. Chunk `m3-gcomp` prints "Naive (biased):" where the prose says "the pooled regression". Suggested label: "Pooled regression:".
3. The intro (line 28) and the comment `# teaching simulation with a known truth` in `m4-lmtp` say the Module 4 simulation has a known truth to compare against, but Module 4 never computes or shows it.
4. In `m4-lmtp`, `A0` is a baseline covariate, but the notation table defines $A$ as treatment and the treatment here is `PDC`.
5. Exercise 2.1 solution: "the cross-validated ensemble is the safer default" has no comparator. The editor proposed "a safer default than a single logistic regression".
6. Line 32 says the setup chunk "loads them, installing any that are missing", but the chunk attaches only `tidyverse`, `ggdag`, and `dagitty`; the other packages are installed there and attached later or not at all.

### 00-case-study.qmd
1. Line 311 writes $Y_t$ and $C_t$ in one sentence and $Y$ and $C$ in the next ("`event` is $Y$, `dropout` is $C$"). Math notation left alone.
2. Lines 336 to 338 (Sources): the Hernan, Brumback, Robins (2000) reference is typed into the text instead of cited by key.
3. Line 145: "That guaranteed survival is the **immortal time bias**". Guaranteed survival is immortal time; the bias comes from counting it as treated time. The editor proposed "That guaranteed survival is immortal time, and counting it as treated time produces the **immortal time bias**...", which adds a clause, so it is left for you.
4. Line 323: "Instead of comparing "treat everyone" with "treat no one,"" although this chapter's contrast is the CD4 threshold rule against never initiating. Left, because it changes which contrast the bullet names.
5. Line 202: "We set a dynamic strategy against a static one on purpose" is now "We compare a dynamic strategy with a static one because a single regression fails for both." The reason was implied by the next sentence, not stated. Check that it is the reason you meant.

### 01-01-regression-vs-causal.qmd
1. Line 124 says "change only the quantity being estimated", then says the logistic and Cox models "differ in the outcome they model and in what we ask them to report"; line 215 attributes the gap between the estimates to "the choice of estimand alone". A reader will notice the tension. Resolving it changes a claim.
2. Line 215: "As stated, the estimate says..." is now "Read at face value, it says...", with the caveat about immortal time moved after the number. Check that "at face value" is what "As stated" meant.
3. Line 95 points the reader to "Treatment-confounder feedback below" for confounding by indication; that section never uses the term "confounding by indication".

### 01-02-causal-roadmap.qmd
1. Line 66 says the seven steps follow @petersen2014causal, while the table beneath gives that source five steps.
2. The no-interference section says interference "is a genuine concern for the running example" and later that assuming no interference is "appropriate for the drug-safety and comparative-effectiveness questions it works through". A reader will ask which holds for the HAART cohort.
3. Step 6: "Four tools do most of this work", where the work is sizing the causal gap. The fourth tool, outcome-blind simulation, checks estimator performance, not the gap.

### 01-03-specifying-the-estimand.qmd
1. "Four estimands in one cohort" works with four of the five strategies; the chapter never says why while-on-treatment is left out of the first cohort.
2. Typed numbers that the chunks compute: "16 and 34 deaths averted per thousand" (line 21) and "nearly twice as often" (line 181). Not checked against the rendered output in this pass.
3. The captions at the Cox table and the drift figure still say "one analysis draw" and "the switching of the cohort", where the text now says "simulated sample" and "`switch_factor` set to 1". Captions are chunk options.

### 01-04-design-and-time-zero.qmd
1. Line 283: "A design table says what had to be true of the data for an estimate to mean what the estimand table claims." The nested "what" clauses hide the actor. The editor proposed "A design table records each decision you made to fit the data to that estimand, and what the decision implies for the meaning of the estimate", which changes the meaning, so it is yours to decide.
2. Line 276: "monthly windows lose almost nothing" does not say relative to what (the editor guessed "relative to the dated records").
3. Line 213: "The artificial censoring, in turn, is ignorable only given the variables in the initiation model." "Ignorable" is not defined in this chapter. The editor's rewrite ("only if the initiation model includes the variables that drive both initiation and death") restates the condition, so it is left.
4. Line 55 now opens "When the comparison has to be with untreated patients, registry data have a structural problem..." (was "Registry data have a structural problem here"). The condition was implied by the paragraph; check that it is the one you meant.
5. Line 86 points to "the treatment weights of @sec-iptw" as if already read; that chapter comes later in the reading order.
6. Lines 71, 73, 41 and 75 open with the same "X gives a benefit, and it costs..." shape, with "and it" where the relation is a contrast. No rewrite was proposed.
- 01-04 line 82: "The treated arm therefore cannot contain an early death" is loose in the same way the day-10 sentence was (a patient who initiates on day 5 and dies on day 10 is treated). Tightening it changes the claim, so it is left as written.

### 02-01-gcomputation.qmd
- Line 202: the paragraph says a wrong functional form "produces no signal" and nothing in the output indicates bias, and the chapter later advises checking residuals. The two statements pull against each other.
- Lines 281 and 308: the Super Learner section asks whether functional form changes the answer in this cohort, and the text never compares `ate` with `ate_sl` in a computed sentence. Adding the comparison needs a computed number, so it is not added here.

### 02-02-iptw.qmd
- Line 42: the text says adjusting for the propensity score "removes confounding by those covariates only if exchangeability given W ... also holds". The balancing property holds without exchangeability; what exchangeability adds is that no other confounding remains. "By those covariates" may say something other than intended.
- Line 304: the gap is described "at high-risk covariate values", and the plot's axis is the propensity score.
- Line 178: "the weighted model" in the fourth sentence can be read as the "weighted regression on treatment alone" named just before it.
- The chapter uses "treatment model", "propensity score model", and "propensity model" for one model. Line 454 now equates two of them; the rest are unchanged.

### 02-03-doubly-robust-tmle.qmd
- Line 270: the heading "The targeting step in the HAART example" sits over a simulation that is not the HAART cohort. Headings are not reworded in this pass; the first paragraph now says the simulation leaves the HAART cohort.
- Lines 175 and 351: the notation changes from Q(1, W) to Q_n^0(1, W_i) without a sentence announcing it, and the EIF equation at line 351 writes Q_1^*(W_i) where the chapter has used Q^*(1, W_i).
- Line 315 (figure caption): "One dataset, one targeting step." is a headline fragment. Captions are chunk options and were not edited.
- Line 61: "TMLE nudges the fitted models" is plural, and line 40 says only Q is modified.
- Line 342 calls EIF-based inference "One major advantage of TMLE", and line 356 says AIPW shares it.
- Lines 408 to 410: the code annotations belong to the chunk at lines 368 to 393 but sit after the figure chunk, so they may not attach when rendered.
- Line 585 says the EIF made the TMLE interval valid when the outcome model is wrong, and line 361 says the EIF-based standard error "can be too large or too small" when only one nuisance model is consistent. Line 585 also discusses coverage for three estimators and leaves out AIPW.
- Line 468 says TMLE's substitution form lets you re-aggregate Q* for subgroups, and line 165 says a subgroup effect needs its own targeting step.
- Line 637 (Q4 option 2): "so the boundedness behavior matters" does not follow from "One nuisance function is much more wrong than the other". The editor's rewrite guesses at the meaning, so it is not applied.

### 02-04-superlearner.qmd
- "Algorithm" names both the Super Learner procedure (lines 87, 170, 236) and a candidate (lines 68, 73, 174, 373), next to "learner", "candidate", and "model". Not changed throughout.
- The property is named "oracle property" (line 13), "oracle selector" (heading, line 71), and "oracle inequality" (line 76).
- Line 516: the heading "Which loss function for which nuisance model?" sits over a table of metalearners by nuisance function. Headings are not reworded; the table column now reads "Recommended metalearner (`method`)".
- Line 408 calls `SL_lib` a "Named character vector", and the vector has no names.
- Line 580 (code annotation) states results in typed text: an infinite risk for one `ranger` variant and "zero weight". Not checked against the rendered output.
- Line 810: the heading says "efficient influence curve"; the paragraph under it now leads with "efficient influence function (EIF)".
- Lines 907 and 913: tip 1 says the intercept-only learner's weight "does not have a single interpretation", and tip 4 says substantial weight on it means "the signal may be weak".
- Line 961: "And for causal inference we care about calibrated probabilities" is unchanged; the "out-of-the-box" modifier was dropped from "xgboost model tuned for classification accuracy" because the two contradicted each other.
- Line 983: "the one assumption that fitting the nuisance functions more flexibly does not address" keeps the original strength, and flexible modeling does not address exchangeability either.
- 02-03 line 59: "Almost any estimator in this book can be rewritten ... as a simple average of one number per patient" reads as if the estimate is an average of numbers that TMLE then makes average to zero. The accurate statement is about the estimate minus the true value; changing it changes the claim, so it is left. Line 61 now says TMLE "updates the fitted outcome model" (was "nudges the fitted models"), matching line 40.
- 02-03 line 585: "none of the 500 replications" is typed where the paragraph before uses inline R.
- 02-04 line 963: "ranking accuracy" and "classification accuracy" appear in adjacent sentences as if they were one thing. The editor's rewrite drops the ranking point, so it is not applied.

### 02-05-advanced-tmle.qmd
- Line 483: "The table below holds the estimand, the data, and the nuisance library fixed", and the A-TMLE column adds a data source. Removing the clause removes a qualification, so it is left.
- The external data source is called "observational data", "external data", "real-world data", and "external controls" across lines 400 to 430 and 524, and "RCT" alternates with "trial". Only line 406 was changed.
- Lines 390 to 391: the chunk prints a "---" dash and a comparison that line 395 then makes in prose.
- Line 442: the code comment says a full implementation "requires the tlverse ecosystem or custom code", and line 434 names the `atmle` package.
- Lines 455 and 522 say "falls back to" the trial-only estimate, and lines 417 and 524 say "toward".
- 02-05 line 295: the plot title "Three doubly robust estimators, same data" is a headline; it is inside the code chunk and was not edited.
- 02-05 lines 184 and 299: "agree to the third decimal place" and "differ very little" are typed descriptions of computed output, not checked against the render.
- 02-05: the same learners are called "aggressive" (lines 10, 21, 104), "highly adaptive" (105), and "flexible" (83, 85); "adaptive" also names A-TMLE. Only line 56 was changed.
- 02-04 line 536: the text says to call `listWrappers()`, and the chunk below calls `listWrappers("SL")`.

### 03-02-positivity-overlap.qmd
- Lines 598 to 611: "stochastic", "shift", "modified treatment policy", and "feasible shift rule" are used without relating them. Line 596 now names the first three once.
- Line 680: "which often means one treatment direction has poor support" uses a phrase the reader has not met; line 682 now says which arm.
- Lines 820 to 823 (Question 1 answer): the patients with near-zero propensity scores were treated, so the "structural violation" branch may not apply to them.
- Line 836 (Question 3): "Your effective sample size is 900 out of 1,000" is a pooled ESS, and line 671 tells the reader to compute ESS within each arm.
- 03-02 line 96: the menu analogy is a second analogy for the same point as the telephone survey (lines 65 to 67), and it drops the covariate strata. Deleting it is a content cut, so it is left.
- 03-02 lines 340 and 342: the checklist flags a maximum stabilized weight "in the tens", the rendered output gives 17.1, and line 342 says the cohort trips three flags without listing the weight, so a reader counting flags will count four.
- 03-02 line 218: the sentence said the empty 66-to-75 cell "is the positivity problem the simulation was built to contain"; the code builds rarity for patients over 75 with high severity. The rewrite now says the empty cell is where the built-in sparsity shows most plainly.
- 03-02 line 279: "If the lowest scores among the treated sit near 0, treated patients are nearly absent from that region" may stall a reader who knows the field, because a treated minimum near 0 means at least one treated patient is in that region; the usual signal of absence is a treated minimum well above the untreated minimum. The paragraph also points only to the minimum and 5th-percentile columns and then reasons from the maximum. Rewriting it changes the claim.
- 03-02 line 671: "A single ESS pooled over both arms would not show this" sits beside a pooled ESS that is low under unstabilized weights.
- 03-02 line 598: "a *stochastic* or *shift* intervention" introduces a third name one sentence after the reader was given two.

### 03-07-longitudinal-td-confounding.qmd
- Lines 43, 76 to 84, 111: the treatment has five names (ART, therapy, intervention, adherence, support). The prose and figure for the two-period example say A1 is ART, and the code comments say adherence. Whether the two-period example treats ART itself and the longer cohort treats adherence is yours to settle; neither the prose nor the code comments were changed.
- Line 111: "repeats at every visit of a longer follow-up" follows a two-year example and precedes a 9-month question.
- Title and line 6: "Time-Dependent Confounding" in the title, "time-varying" in the text. The title was not changed; line 111 now says "time-varying".
- Line 135 and @fig-hiv-feedback: the figure has "ART adherence visit 1" pointing to "CD4 count visit 1", so L1 follows A1, while the definition indexes the covariate as L_t after A_{t-1} and line 125 says CD4 is measured before adherence at each visit. A sentence now maps the subscripts; relabeling the node would be cleaner.
- Line 374: the heading still lists "covariate-adjusted regression" alongside GEE and mixed models; the sentence under it no longer does.
- The same thing is called "a choice" (160), "the dilemma" (354, 372), and "the treatment-confounder feedback problem" (376).
- Line 414: "All three assumptions are harder to satisfy" gives a reason for only two (consistency gets none), and "not only for one baseline covariate pattern" understates point-treatment positivity, which must hold for every baseline pattern.
- Line 424: the text credits "the outer expectation" with what the inner E[Y | .] does, and names two of the formula's three pieces.
- Line 394 calls the two terms of the estimand "virologic failure probability" and "mean outcome".
- 03-07 line 378: "In both cases it helps to ask what each method would converge to" (was "Either way, asking what each method would converge to ... is a useful habit") leaves open whether the two cases are the two conditions just given or adjusting versus omitting.
- 03-07 line 438: the original said shifts "stay close to the treatment patients actually received"; it now says "would otherwise have taken", matching lines 414 and 450. Check that this is the intended quantity.

### 03-09b-ltmle-by-hand.qmd
- Line 109: the heading "Step 2a" appears with no Step 1, inside a Phase A/B/C scheme.
- Line 218: "Each estimator fits the outcome and treatment models it needs as logistic regressions, with main terms only except for an A1 x A2 interaction in the final outcome model" overreaches if the naive model in the chunk has no interaction, and "final outcome model" can mean the last model or the model for the final outcome. The rewrite needs the scope checked against the code.
- The backwards procedure is called "backwards pass" (132), "backwards construction" (218), and "backwards sequential regression" (341). The regime is called "the target regime", "the full regime", "always adhere", and "the regime".
- Lines 163 to 196: four consecutive paragraphs turn on "[premise], so [consequence]".

### 03-03b-adherence-shift-methods.qmd
- Figure at lines 93 to 113 against the code: the diagram draws L1 to PDC1, L2 to PDC2, and L3 to PDC3, but the code (lines 186 to 187) makes adherence depend on the previous block's health, with no health term in block 1. The diagram has no L1 to L2 or L2 to L3 arrow although `betaLag` is in the code. The code comment at line 130 ("W0, A0 -> L_t -> PDC_t") implies the drug affects health, which the code does not do.
- Line 93 caption (chunk option, not edited): "The drug A0 also lowers adherence" does not say which drug (Drug A, A0 = 1), and "is not a drawable edge but a feature of the structural failure model" is hard to parse.
- Line 37: "the study" as the label for the source methods study reads, by line 123, as this chapter's own simulation. "The source study" would separate them (lines 123, 125, 231, 430).
- The feasible shift has six names: "feasible shift" (342), "capped additive shift" (428, 526), "capped 5 percentage point regime" (471, 478), "LMTP shift" (566), "feasible-shift number" (was 579). The cap condition is "strictly below" at 469 and "at or below" at 478; the code is `sh <= cap`, and line 430 now says "at or below".
- Lines 253 and 522: line 253 calls forgiveness itself the estimand, line 522 calls the cross-regimen risk difference "the forgiveness estimand", and line 564 says r_d(a) is "not a comparison across drugs".
- Line 257: the sentence "The practical lesson is to name the estimand before choosing the adjustment." was deleted as a closing maxim the paragraph does not argue for. Restore it if you want the advice stated there.
- Line 568: restates lines 340, 374, and 426 (the curve is well estimated only away from the extremes). Kept, with "therefore" removed.
- Line 589: "This section estimates those risks" (was "them") still says all five strategies are estimated; the section fits four with `lmtp` and one by weighting, and treatment policy appears only as a reference value at line 779.
- 03-03b line 37: no citation follows "a methods study of adherence and forgiveness", so a reader cannot tell which study is meant. Add its bibliography key if it has one.
- 03-03b line 35: the bolded term is "regimen forgiveness" but the definition says "A drug is forgiving".
- 03-03b line 89: "virologic control" has no node in the figure.
- 03-03b line 522: "swap the arm's adherence rule for `make_static_pdc_shift(value)`" where the cross-regimen fit has two arms.
- 03-03b line 733: the four fits "differ only in the outcome columns, the treatment columns and the shift", but the while-on-treatment fit also passes `compete`.

### 03-05-advanced-diagnostics.qmd
- Line 200 tells the reader to compute the effective sample size within each arm; the chunk at lines 206 to 207 computes it pooled.
- Code comment at line 273 says "Ratio of max IC to mean IC"; the code at line 274 divides by the standard deviation.
- "Influence curve" (23 uses) and "influence function" / "EIF" (15 uses) alternate through the chapter. Line 251 now says the `tmle` package reports the EIF as the influence curve; lines 12 and 17 use "influence curve" before that.
- Line 537: "Outcome regression diagnostics therefore matter for all the major estimators" follows a sentence saying IPTW does not use the outcome regression.
- Lines 601 to 626: the residual chunk uses the in-sample `Q_pred` from a logistic model that includes `A`. Line 543 says the mean residual in each arm is then 0 by construction, so the printed means that line 626 interprets cannot show a difference.
- Line 419 uses "discrete Super Learner" before line 422 glosses it.
- Line 1540 heading "Sequential double robustness in L-TMLE" names a property the paragraph says L-TMLE lacks; "therefore" at line 1544 follows from the backward targeting, not from the sentence before it.
- Line 1516: the first sentence conditions the stabilized weights' mean of 1 on both models being correct; the next says the numerator model does not matter.
- Line 1546: "increasing |epsilon_t| at later time points" is attributed to a growing prediction horizon; in the backward recursion the horizon is longest at the early time points.
- Lines 1754 and 1756 are references typed by hand, not cited by key.
- "Near-positivity violation" and "practical positivity violation" alternate across the chapter.
- Idioms the tutorial register excludes, in sentences otherwise left alone: "tell a different story" (1070), "independent read" and "hold up against" (1151), "set beside" (1159), "run anticonservative" (1303), "The logic is plain" and "land in the same place" (1311).
- 03-05 line 882: "The mean at the plug-in shows how much bias correction both estimators are doing", but line 849 and the code define the mean at the plug-in for AIPW only. The paragraph also repeats lines 847 and 849.
- 03-05 line 1009: "the sequence of selected targeting steps, the cross-validated risk at each step" uses "step" for adding a covariate to the propensity score model, where the rest of the section uses "targeting step" for the fluctuation update.
- 03-05 lines 1587 to 1595: the history is written both as H-bar_t and H_t, and the product above line 1454 runs from t = 0 to T, which is T + 1 time points.
- 03-05 line 133: "These methods" refers to a single method (proximal causal inference). Line 531: "buys little and is rarely worth it" says one thing twice.

### 03-05b-sensitivity-analysis.qmd
- Line 41 (possible content error): "That second E-value says how strong a confounder would have to be to move the whole interval across the null, which is a larger demand than moving the point estimate alone." The limit closest to the null is nearer 1 than the point estimate, so its E-value is smaller, and it is the strength needed to make the interval include the null.
- Line 17: "Exchangeability is not testable. Neither is ... the claim that the measured covariates capture every common cause." The third item is exchangeability again, so the reader counts three assumptions where there are two.
- Bias terms: "bias parameters" (47), "confounder parameters" (158), "confounder strength"; the estimate is "bias-adjusted", "bias-corrected", and "corrected".
- Line 369: the note that "the chunks from here to the end of the chapter are templates" marked `eval: false` (now at the end of the paragraph) has the wrong scope, because the library chunk at lines 421 to 455 runs on `dat_sa`.
- Lines 415 and 427 to 433: the text names the library tiers parametric only, moderately flexible, and highly flexible (with boosting, neural networks, and highly adaptive lasso); the code names them Minimal, Standard, and Aggressive, and Aggressive adds only `SL.glm.interaction`.
- Lines 461 to 463 define statistical and causal uncertainty again after lines 49 to 56 and their table.
- Line 584 says the performance curve shows root mean squared error; the chunk records only bias and coverage.
- "Outcome model" means the estimator's regression at line 574 and the simulated truth at lines 485 to 487, 576, and 582 ("outcome mechanism" at 475 and 481). The reader is "you" in some paragraphs and "the analyst" in others (684, 771, 779).
- The symbol delta is the effect size (643), the overlap threshold (702), the additive shift (740), and was the odds multiplier (742, now "a fixed factor").
- Line 916: "cross-fitting" and "CV-TMLE" read as one thing under two names, and the number of folds is asked for twice.

### 03-15-missing-data-measurement-error.qmd
- Line 60: "A missingness indicator works poorly as a repair and well as a predictor." never says what is repaired or what is predicted. In "Including them does not by itself remove the bias", "them" could go in any of three models and "the bias" has no antecedent.
- Line 174: "understates the benefit by about a quarter" is typed by hand while the complete-case percentage in the same paragraph is inline R; "roughly half" (caption, line 217) and "by about a quarter" (line 268) are typed too. Line 174 says the imputation "withholds" the outcome where the table and caption say "excluded".
- Line 233 heading: "A misclassified outcome attenuates by a known factor" (the risk difference is what is attenuated).
- Line 217 caption (chunk option, not edited): "a level many registry proxies would be pleased with".
- Line 296: "quantify how far an estimate would have to move" does not say to what, or what would move it.
- The one process is called "measurement process" (21, 74), "missingness process", "visit process", "measurement schedule", and "monitoring".
- 03-05b line 56 makes "unlikely to be due to chance" conditional on the identification assumptions, while line 465 puts those assumptions on the causal reading only.
- 03-05b line 271: "This is the E-value's bounding factor put to a different use" does not say whether "This" is the formula or the procedure before it.
- 03-05b line 253: "a narrower condition than it sounds" does not say narrower than what. Line 12: "the better move" has no stated comparison.

### 03-08-staged-clean-room.qmd
- The check flags "Stage N" at lines 117, 121, 281, 323, 352, 527 as undotted labels. These are the staged workflow's own stage names and were left.
- Line 103 says the package "exports sixteen functions", but lines 117 and 121 name `mask_outcome()` and `unmask_outcome()`, which are not among the sixteen in the table.
- "Decision record" (was line 12), "decision log" (60), and "design log" (121) name one record; line 121 could say once that the design log is the package's decision log.
- "The ladder" is the estimand ladder through Stages 1 to 2b and at lines 454, 583, 602, and the negative-control ladder at 440 and 550 (now named in full at 440 and 550).
- Lines 363 and 531 say the threats are named by, or written into, the lock; the code passes `threats` to `stress_test()`.
- Line 440 says the feasibility table implicated the severe-renal stratum; line 336 attributes that to `assess_support()`.
- Line 551: "reconstruct every decision", while line 527 says the ladder switch is not in the export.
- Line 567: "the same governance questions" (the word appears nowhere else; the three statistical questions or the institutional layer?).
- "Pre-registered" (550, 583, 590), "prespecified" (590), "prespecification" (553), and "pre-specification" (561) are used for rules written into the lock; "pre-registered" will be read as a public registry.
- "Reading" means a rule applied (279), a diagnostic result (386, 388), and an interpretation of a printout (452).
- Line 613 no longer says "Part V" (hard-coded part number).
- 03-08 line 117: "after an outcome guard" is undefined (the `enforce` check of line 121?).
- 03-08 line 551: the bold lead "The released record supports the claim." has no referent for "the claim"; and see the note above on "every decision".
- 03-08 typed results next to inline-computed ones: "sits on the floor" (417), "excludes zero", STOP and GO (452), SEVERE (467), "nearly all of it the severe-renal stratum" (518), "31 deaths" (132).
- 03-08 line 137 describes one effect as both "mildly harmful" and an eroded benefit; line 138 uses "judgment" and "assessment" for `U`; line 209 "newer agent".

### 05-01-applied-lmtp-workflow.qmd
- Lines 286, 317, 339, 411: each paragraph after a chunk says how to read a result but never states the result (the editor suggests inline R plus the verdict the output supports). Line 317 also uses "the column to read first".
- Lines 422 to 428: the four bold lessons ("The causal question comes first." and so on) read as slogans; the editor suggests stating what was done ("We defined the rule and the estimand before fitting any model.").
- The code comment at line 296 says "Values near 0 or 1 flag positivity strain"; the prose at line 290 says probabilities near 1 do no harm.
- Line 56 onward calls both `haartdat` and the new three-visit cohort "the simulated cohort".
- The title, subtitle, and line 38 call the rule a "dynamic rule"; line 42 classes it as a modified treatment policy (now tied together in one sentence at line 42).

### 03-04-effect-modification.qmd
- Line 264: "The estimated CATEs scatter far more widely than the effect itself" does not say which effect (the editor reads it as the simulated difference between patients above and below a risk score of zero).
- Lines 386 and 557 ("The strongest analyses combine these/use all three") restate the workflow of line 348 with a different condition on the subgroups: prespecified before the discovery step at 386, defined by what discovery found at 348.
- Line 80 writes $ATE_{\text{age<75}}$ inside the CATE callout (math, not edited); line 125 now says the CATE in one subgroup is what the chapter calls the subgroup-specific ATE.
- "TMLE" names both the subgroup estimator contrasted with forests and te-VIM (lines 509, 557) and the estimator used inside te-VIM.
- "One-step", "one-step estimating-equation", and "EE" alternate across lines 270, 282, 288, 333; "influence-curve-based" (171) against "influence function" (114).
- "Optimal treatment rules", "treatment rule", and "individualized treatment rules" at line 517 against "optimal treatment regimes" as the next chapter's title.
- The reader is "you" in most places and "the analyst" at lines 173, 179.
- The paragraph at old line 119 (which estimator carries out step 4) was deleted; its cross-references moved into step 4 of the workflow list.
- 05-01 line 258: "the diagnostics below are how you examine them" covers sequential exchangeability, which the diagnostics below (support, overlap, effective sample size) do not examine.
- 05-01 line 346: "how many deaths per 100 patients would be prevented", while line 222 reports a signed risk difference as a proportion.
- 05-01 line 415: "The choice of learner library therefore matters at any sample size" has no stated premise for "therefore".
- 05-01 line 426: "support" and "positivity" name the same check, and the first diagnostic (does the rule differ from practice) is not in the list.

### 03-04b-interactions-rwe.qmd
- Line 56: the scale example uses a baseline risk group as the second variable, which the callout three paragraphs earlier calls effect modification, and then says "there is no interaction". Lines 58 ("a baseline comorbidity") and 150 ("subgroup analyses") slip the same way.
- Line 246: "the same relative-risk reduction" has no antecedent, because no relative reduction has been named.
- Line 273 says the second layer "adds the TMLE update"; line 337 says the TMLE "is not an update of `Q_fit`".
- Heading at line 492 ("sustained-treatment interactions") names as interaction what line 494 says is strictly effect modification.
- "Cells", "states", "pattern", "stratum", and "level" name the joint-exposure groups (49, 88, 165, 175, 180); the library is "modest" at 238 and "curated" at 405; "treatment models" (337), "propensity score" (382), and "propensity model" (405) name one object.
- "Influence curve" and "influence function" both appear; line 236 now says once that the influence curve is the estimated influence function that `ltmle` returns as `IC`.
- "What comes next" (line 538) points to the diagnostics and sensitivity chapters, which come before this chapter in the book's order.

### 03-04c-optimal-treatment-regimes.qmd
- Line 87: "the optimal decision is undefined" where two sentences later the same condition is "not unique"; "naive confidence intervals" then "a plug-in interval".
- Line 63: "reintroduces the bias of @sec-estimand" does not name the bias (the editor reads it as selection bias from conditioning on a post-treatment collider).
- Line 207: the body never states the result of the held-out comparison, which appears only in the figure caption.
- Code labels (not edited): `CATE rule` at line 160 and the legend's "Learned rule" for what the text calls the treat-if-benefit rule (lines 214, 218 use "learned rule" for the tree); `median estimated benefit` at line 124 prints a beneficial effect on mortality as a negative number.
- Line 246: `policytree` "maximize estimated value", while line 164 says lower is better for these values.
- "Policy", "rule", "regime", "decision", and "assignment" alternate (85, 164, 292); "benefit" means the CATE in most places and the value at line 41.
- "What comes next" (line 292) points to @sec-applied-lmtp, which comes before this chapter in the book's order; the next chapter is the time-to-event chapter.
- 03-04b line 128 names $W_1$ before the chapter introduces it (line 281).
- 03-04b line 480: "Wald tests on derived contrasts assuming independence" does not say what is treated as independent (the four regime estimates?).
- 03-04c line 232: the frozen tree output has a second no-treatment leaf (age above 52, CD4 above the cutpoint) that the paragraph does not mention, and the output prints actions as 1 and 2 on the square-root CD4 scale.

### 03-11-time-to-event-competing-risks.qmd
- Line 32 lists five questions and line 68 offers three families; the composite, principal-stratum, and while-on-treatment options have no row in the table at lines 70 to 74. The last bullet (line 38, "censoring at discontinuation") describes an analysis step in a list of questions.
- The table at lines 72 to 74 says "relapse" where the text above says "recurrence" (line 52 now says "recurrence").
- Heading at line 80 says "(cumulative incidence)" for a quantity that line 88 says not to read as the cumulative incidence function.
- Line 142, 146 and the table caption: "True competing event" for transplant implies that death, called a competing event in the row above, is not one.
- Lines 223 and 224: "On-treatment (right-censoring)" in the callout against "Hypothetical" and "While on treatment" nineteen lines later; the reader has to match them.
- Line 360: the IPCW formula uses $\bar{A}_{j-1}$ and $\bar{L}_{j-1}$, which the chapter never defines, and $W_C$ for a weight when $W$ is the covariate vector.
- Line 407: "independent censoring conditional on the measured history" where the section's only conditioning set is $(A, W)$.
- Line 423: "The last two terms recenter the observation around the marginal target"; $\psi_a(\tau)$ is also "a causal target", "the CIF target", and "the exact parameter of interest".
- Lines 1342 to 1344: the three ESS bullets are fragments, and "nominal sample size" appears nowhere else (number enrolled or number still at risk?).
- Line 1404 says the hypothetical world is "rarely decision-relevant"; line 1410 says "no decision depends on" it.
- Line 1418: "(part of the endpoint, censored as part of a hypothetical, or pathway-decomposed)" does not use the chapter's names and leaves the total effect on the CIF off the list.
- Line 1438: the template fixes "24-month" with no brackets while line 1440 calls the time horizon a bracketed term.
- Headings: "Worked example: Survival TMLE with the ART cohort" (767) where the body says HAART cohort; "Weight trajectories" (1291) for weights the caption says do not change over time. Plot title in code at line 1161: "Three estimands, three different numbers".
- "Observed-world" (313, 321) and "actual probability" (300, 323, 338) name one target.
- Lines 1557 and 1562 type their references ("van der Laan and Rose (2011, 2018)", "ICH E9(R1) addendum (2019)") instead of citing keys.
- Deleted: the sentence at old line 503 on `concrete` (said at 389, 747, and in the subsection at 760), and the closing line of the callout at old line 1431 (its instruction moved into the lead-in).

### 03-06-rwd-meets-rct-hybrid-designs.qmd
- Assumption 4 (old line 138): "the same in the trial and the target population", where line 100 uses "target" for the trial-eligible population and the formula appears to mean the trial and external data combined.
- Old line 247: the list above has four steps and the pseudocode chunk numbers six, so "Step 1" names two things.
- Old line 611: the NCO is described as household members $\leq 18$, and the variable name `Nlt18scale` suggests under 18.
- Old line 685: "The targeting step makes the final estimator solve the efficient influence function equation", but none of the three numbered steps is a targeting step.
- Old line 691: "same ... Super Learner libraries", but the first call passes `g_method = "glm"` and the second `g_method = sl_lib`.
- Old line 823: "trial-sample treatment effect" against "trial-population effect" (667) and "RCT-ATE" (671). A reader may take the sample and population effects as different estimands.
- Old lines 669 and 814: the gain depends on complexity "not only on its magnitude" (669) and "not on how large it is" (814, 1427). Line 814 also describes ES-CV-TMLE as "testing a global null", where the chapter describes a selector on cross-validated bias squared plus variance.
- Old line 1104: "In the last three estimators" of the loop's four includes the biased one (the twin as the control outcome). The same paragraph says the trial needs concurrent controls "to fit, check, and correct the twin", and the twin is fitted on historical data.
- Old line 1319: the text says "confirm" overlap, and the four steps create overlap by matching. The editor's rewrite ("If overlap is poor, one way to improve it is to match, in four steps:") adds a condition, so I did not apply it.
- Old lines 1355 to 1361: four of the five "appropriate when" bullets return, negated, in the callout directly below.
- Old line 1368: borrowing "can introduce more bias than it resolves", while line 1348 describes borrowing as reducing variance.
- Old line 1391: "Audit trail requirements in pre-specified analyses appear in the FDA guidance" (requirements for a pre-specified analysis, or stated in one?).
- $P(S = 1 \mid W)$ has several names: study membership (191 to 242), trial membership (152, 289, a caption), sampling mechanism (180), trial enrollment score (1322 to 1326, 1432), study enrollment score (757). I kept "study membership" in the transportability passages and "trial enrollment score" in the pooling passages. "External data" and "RWD" alternate (Study 2 in the ES-CV-TMLE example is external but not real-world data), as do "outcome model" and "outcome regression" (516, 538) and "trial-eligible population" and "trial population" (468 to 473).
- I introduced the symbol $R$ for the number of simulated trials in the Monte Carlo SE sentence (old line 1065), to state $\sqrt{2(R - 1)}$ as the code computes it.
- The three stem-plus-bullets openings (old lines 40, 50, 60) are now sentences.
- From the second pass: the estimand has five names (trial-eligible population effect, trial-population effect, trial-population ATE, the trial's treatment effect, RCT-ATE), and the RCT-ATE as defined averages over the covariate distribution of the combined data, which is not the trial population. The potential outcome is $Y_a$ (lines 114, 479), $Y^a$ (from 135) and $Y(a)$ (822, which says "We keep the chapter's notation"). Line 124 says the two estimators "are built for the case where it fails" and then "Neither method relaxes assumption 4". The "Covariate shift" subsection (line 160) restates the subsection before it, so "Three mechanisms" (148) may be two. Line 209 says both IOSW problems concern "how much information" the reweighted trial carries, but a wrong membership model was said to bias the estimate. Line 1197 makes double robustness conditional on the two identification conditions.

### 03-14-identification-beyond-exchangeability.qmd
- Line 75: "the instrument's own conditions cannot be checked against the data", but relevance can be checked, and the next sentence names only the exclusion restriction and independence.
- Line 136 says the completeness conditions are "hard to verify"; line 124 says they are "themselves untestable". I left both.
- "No-unmeasured-confounding assumption" is now "conditional exchangeability" (the name line 11 gives it) in the flagged sentences at lines 13, 43, 138, 140. The falsification "check", "device" and "diagnostic" are now "falsification test", the term in the diagnostics chapter.
- From the second pass: line 100 says "When the effect varies across patients, they are not", which is stronger than "in general" two sentences earlier.

### 04-03-case-study-synthesis.qmd
- The heading at line 41 says "time-dependent confounding" and the body says "time-varying" (the mix is book-wide; the title of 03-07 uses "Time-Dependent").
- The cohort has four names: "the antiretroviral therapy cohort" (11), "the simulated longitudinal HIV antiretroviral therapy cohort" (27), "The HIV and HAART example" (54), "HAART case study" (caption at 75).
- Line 13 (learning objective) says "the final estimate", and the chapter reports no estimate.
- Line 37 says the three estimators are "estimators of that estimand" (the protocol's), and line 39 then says those analyses did not estimate the protocol's effect. The original wording ("estimators of it") made the same claim, so I left it.

### glossary.qmd
- Line 82 ("Useful under near-positivity violations.") uses a different name from line 68 ("practical" positivity violation); line 80 now says "a practical positivity violation".
- HAL entry (line 96): "without sample-splitting", where lines 84 and 88 say "cross-fitting". I kept "sample-splitting" in case a different procedure is meant.
- ART / HAART entry (line 132): "the literature this dataset comes from" is now "the literature behind the case-study cohort". The brief says the cohort is simulated, so check what "comes from" should say.
- From the second pass: line 22 says the causal gap "is nonzero whenever an identification assumption fails", which is stronger than needed, since biases can cancel. A semicolon still joins clauses at line 68.

### notation.qmd
- Line 22: the entry for $C$ now says "Equals 1 for a patient lost to follow-up". The original did not state the coding; it follows from "`lmtp` reverses the coding: its censoring indicator is 1 while the patient is still observed" and from the censoring model $P(C = 0 \mid A, W)$ in the Super Learner chapter. Confirm.
- Line 99: the TMLE entry now says "its estimate stays in the valid range of the parameter" (the original said "stays in the valid range" with no subject).
- From the second pass: the $\Psi$ row (line 72) says "target parameter" where the Name column says "Estimand mapping" and the glossary defines "statistical estimand". If the two are synonyms in the book, the row could say so. Semicolons still join clauses at lines 73 and 75.

### anotated_bibliography.Rmd
- Line 28: the target trial entry now says what target trial emulation is and no longer calls it "a cornerstone idea".
- Line 80: the E-value entry now says the E-value "measures how robust an estimate is to unmeasured confounding and is expressed on the risk ratio scale". The editor's fuller definition (how strongly an unmeasured confounder would have to be associated with both treatment and outcome to explain away the estimate) added content, so I did not use it.
- Three openers do one job across entries ("The paper introducing", "The paper that introduced", "Introduces").

### other_resources.Rmd
- Line 35: "(Mertens and colleagues)" is typed, not a citation key. I read "channel" as the distribution channel and listed the ones the entries name (CRAN, GitHub, r-universe, Bioconductor, PyPI).
- Line 57: `origami` and `hal9001` sit outside the tlverse sentence here, and line 21 places them inside the tlverse ecosystem.
- The heading at line 12 says "free online", and the two Springer links at line 15 may not be open access (not checked).
- Semicolons still join clauses on lines 39, 48 and 61.
- From the second pass (the editor's recollection, not checked): line 26, the Coursera course may cover matching, propensity scores, IPTW and instrumental variables, so "and other g-methods" (originally "and g-methods") may not match its syllabus; line 41, `ltmle` may return the g-computation estimate in place of the TMLE estimate when `gcomp = TRUE`, not alongside it. Line 57 still says the tlverse ecosystem "ties these together" without saying how.

### Captions with a closing phrase attached by a comma (14 December)
These eight captions are set in chunk options, so they were not edited when the rule was applied to the prose.
- 00-short-course.qmd line 562: "... for all patients in the HAART cohort, from the Module 2 logistic model."
- 00-case-study.qmd line 152: "... died, or dropped out during follow-up, in the simulated HAART cohort."
- 01-01-regression-vs-causal.qmd line 148: "... if everyone versus no one initiated HAART, in the simulated HAART cohort."
- 02-05-advanced-tmle.qmd line 264: "... (ever minus never initiating), in the HAART cohort, from the same data and nuisance library."
- 03-07-longitudinal-td-confounding.qmd line 259: "Step 1: Full causal structure, with every edge shown and no highlighting."
- 03-03b-adherence-shift-methods.qmd line 764: "... in percentage points, with 95% confidence intervals from the influence function."
- 03-03b-adherence-shift-methods.qmd line 842: "... one analysis draw of 2,500 simulated patients, with 95% percentile bootstrap intervals."
- 03-04c-optimal-treatment-regimes.qmd line 129: "... one per patient, from the causal forest's out-of-bag predictions."
