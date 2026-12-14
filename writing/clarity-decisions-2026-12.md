# Clarity pass, December 2026: decisions for Andrew

Each open finding from `writing/clarity-pass-2026-12.md` is written here as a numbered decision with lettered options and a recommendation. Every finding was checked against the current source, the code, and the frozen output before the options were written, and the line numbers are those of the files as they stood on 14 December 2026. 260 decisions were settled on 14 December 2026 at Andrew's direction, and each is marked "Applied" under its title with the option used, including those where the option was to keep the text as it is. The others are open. Answer by number and letter, for example "12a, 40c, all other recommendations".

Where an option says it needs a re-render, it changes code or a chunk option. Where it says it needs a Zotero entry, the reference is not in `book.bib`. A finding marked "Resolved" needs no decision.



## index.qmd


### 1. Book-map caption: "Most Part VI chapters stand alone" (line 50)

**Applied 14 December 2026: option a.**

Issue: The caption says "every part assumes the one above it" and then "Most Part VI chapters stand alone", which can be read as independent of Parts I to V. Verified the one dependency it names: 03-04c-optimal-treatment-regimes.qmd lines 23 and 70 build on `@sec-effect-modification`. The caption is a mermaid chunk option (`%%| fig-cap`), and its last sentence also has "rather than".
- a. Replace the last two sentences of the caption with: "The Part VI chapters do not depend on one another, except that optimal treatment regimes builds on effect modification, so read the ones your question needs. The two boxes at the top are entry points, not steps."
- b. Replace only the "stand alone" sentence: "Once you have read the parts above, you can take the Part VI chapters in any order (optimal treatment regimes builds on effect modification), so read the ones your question needs."
- c. Leave as is.
Recommend: a, because it says what the chapters are independent of and removes "rather than" in the same edit.


### 2. Figure box says "shift interventions" (line 57)

**Applied 14 December 2026: option a.**

Issue: The Part III box in the figure lists "shift interventions", while the part list at line 39 names the same topic "longitudinal modified treatment policies (LMTP)" and never uses "shift interventions". In the live chapters "modified treatment polic..." is on 58 lines and "shift intervention" on 5 (Grep). Figure code.
- a. Change the box text to "modified treatment policies" (line 57 becomes `time-varying confounding, L-TMLE,<br/>modified treatment policies`).
- b. Keep the box and tie the two names at line 39: "...and longitudinal modified treatment policies (LMTP), also called shift interventions, which shift each person's observed treatment instead of setting it to a fixed value."
- c. Leave as is.
Recommend: a, because it is the term the text and the rest of the book use.


### 3. Advice for readers who already use g-methods (line 70)

**Applied 14 December 2026: option a.**

Issue: The first sentence of the paragraph is an instruction ("read Part I through Part V in order"); the second states a fact ("Part I and Part IV are where this handbook departs furthest from a standard causal inference text") and leaves the reader to infer what to do. Turning it into an instruction adds a recommendation that is yours to make.
- a. "If you already work with g-methods, start with Part I and Part IV, where this handbook departs furthest from a standard causal inference text."
- b. "If you already work with g-methods, Part I and Part IV will be the least familiar, because they are where this handbook departs furthest from a standard causal inference text."
- c. Leave as is.
Recommend: a, because it matches the instruction in the sentence before it; only you know whether you want to send those readers there first.


### 4. What the Gilead gift supported (line 23)

**Applied 14 December 2026: option a.** Written without "his": "as part of work for the".

Issue: "written by Andrew Mertens as part of work for the UC Berkeley Center ..., supported by a gift from Gilead Sciences" lets the gift attach to the handbook, the work, or the Center. The only mention of the gift in the book source is this sentence (Grep), so the fact could not be verified from the files.
- a. If the gift funded this work: "[Andrew Mertens](mailto:amertens@berkeley.edu) wrote this handbook as part of his work for the [UC Berkeley Center for Targeted Machine Learning and Causal Inference](https://ctml.berkeley.edu/). A gift from Gilead Sciences supported that work."
- b. If the gift funds the Center in general: "[Andrew Mertens](mailto:amertens@berkeley.edu) wrote this handbook as part of his work for the [UC Berkeley Center for Targeted Machine Learning and Causal Inference](https://ctml.berkeley.edu/), which is supported by a gift from Gilead Sciences."
- c. Leave as is.
Recommend: a, because a funding statement normally names what was funded and this is the most likely reading; the choice turns on a fact only you know.


### 5. "Clinical trial analysis" in the opening against the stated reader (line 13)

**Applied 14 December 2026: option a.**

Issue: Line 13 says the emphasis is "pharmacoepidemiology and clinical trial analysis"; line 27 and writing/brief.md describe a reader doing causal analysis on observational health data (drug effectiveness, safety, real-world evidence). Trials appear in the book as the target trial, the ICH E9(R1) estimand framework, and the hybrid-designs chapter, not as trial analysis in general.
- a. "...for causal inference in epidemiology, with an emphasis on pharmacoepidemiology and real-world evidence."
- b. "...for causal inference in epidemiology, with an emphasis on pharmacoepidemiology and on studies that combine trials with real-world data."
- c. Leave as is.
Recommend: a, because it agrees with line 27 and the brief; pick b if you want the trial content announced up front.


### 6. "Book" in two headings, "handbook" in the text (lines 25 and 31)

**Applied 14 December 2026: option a.**

Issue: The headings "Who is this book for?" and "How to use this book" say "book"; the prose of index.qmd says "handbook" everywhere else. Neither heading has an explicit `{#...}` label, so their anchors are `#who-is-this-book-for` and `#how-to-use-this-book`. Nothing in the book source links to either anchor (Grep of .qmd, .Rmd, .yml, .md); links from outside the repository could not be checked. writing/brief.md quotes the first heading. The same mix is in 00-case-study.qmd ("the book" at lines 11 and 321, "this book" at line 13).
- a. Reword and keep the old anchors with explicit labels: `## Who is this handbook for? {#who-is-this-book-for}` and `## How to use this handbook {#how-to-use-this-book}`; change "book" to "handbook" at the three places in 00-case-study.qmd.
- b. Reword without labels (anchors become `#who-is-this-handbook-for` and `#how-to-use-this-handbook`).
- c. Leave the headings as is.
Recommend: a, because it makes the name consistent and no existing link can break.


### 7. "Super Learner" with and without "the" (lines 13, 18, 38)

**Applied 14 December 2026: option a.**

Issue: Line 13 has "the **Super Learner**" and "the Super Learner fits"; lines 18, 38 and 135 have the bare "Super Learner". The bare form is the more common one in the book (in 02-04-superlearner.qmd, 9 of 58 lines that name it use "the Super Learner", several of those as "the Super Learner library" or similar).
- a. Bare form throughout index.qmd. Line 13: "...the **Causal Roadmap**, **Targeted Maximum Likelihood Estimation (TMLE)**, and **Super Learner** for causal inference..." and "TMLE then estimates the quantity the roadmap has defined, and Super Learner fits the models TMLE needs so that the answer does not depend on one parametric model being right."
- b. "The Super Learner" throughout index.qmd (lines 18 and 38: "and the Super Learner", "with the Super Learner fitting").
- c. Leave as is.
Recommend: a, because it is the form the Super Learner chapter and most of the book use.


## 00-short-course.qmd


### 8. Code comment about "the original broken example" (lines 533 to 534, chunk `m4-lmtp`)

**Applied 14 December 2026: option a.**

Issue: The comment reads "this is the fit the original broken example never created". Verified: no earlier or broken example appears anywhere in the chapter, so the reader has nothing to attach it to. The matching comment at line 518 is "# Fit the SHIFTED regime".
- a. "# Fit the NATURAL-COURSE (reference) regime, which the contrast needs as `ref`"
- b. "# Fit the NATURAL-COURSE (reference) regime"
Recommend: a, because it keeps the reason the second fit exists and drops the reference to a history the reader never saw.


### 9. Printed label "Naive (biased):" for the pooled regression (line 453, chunk `m3-gcomp`)

**Applied 14 December 2026: option a.** The "True E[Y(1,1)]:" label was padded by two spaces so the three printed values line up.

Issue: The chunk prints "Naive (biased):" for the estimate the prose calls a "pooled regression" (lines 395, 427, 457 and 463). "Naive" appears only in the code (comment at line 447, object names, this label). Changing the label changes printed output, so the chunk has to be re-rendered.
- a. `cat("Pooled regression:      ", round(naive_pred, 4), "\n")`
- b. `cat("Pooled regression (conditions on L1):", round(naive_pred, 4), "\n")`, with the other two labels padded to match.
- c. Leave as is.
Recommend: a, because the printed label then matches the name the paragraph below uses for it.


### 10. Module 4 is said to have a known truth that it never shows (line 28; code comment at line 489)

**Applied 14 December 2026: option a.**

Issue: Line 28 says "Modules 3 and 4 add small teaching datasets... Because we set the true effect ourselves, the estimates can be compared against it", and the comment in `m4-lmtp` says "teaching simulation with a known truth". Verified: Module 3 computes the truth (`true_EY_11`, chunk `m3-gcomp`) and compares against it; Module 4 computes no true value, and line 554 says its output only establishes that the fits and the contrast are set up correctly.
- a. Limit the claim to Module 3. Line 28: "Modules 3 and 4 add small teaching datasets, generated in the chapter, that have the structure of the cohort. In Module 3 we set the true effect ourselves, so the estimates can be compared against it." Line 489 comment: `set.seed(2026)   # teaching simulation; the seed makes it reproducible`.
- b. Add the truth to Module 4: a Monte Carlo value of the survival difference under the shift, and one sentence comparing the contrast with it (needs a computed value from a new chunk).
- c. Leave as is.
Recommend: a, because it makes the text agree with what the chapter does without adding code to a four-hour workshop.


### 11. `A0` is a baseline covariate, but $A$ is the treatment (line 493, chunk `m4-lmtp`)

**Applied 14 December 2026: option a.**

Issue: Verified in the code: `A0` is drawn at baseline, enters only the model for `L_1`, and is passed as `baseline = c("W0", "A0")`; the treatment nodes are `PDC_1` and `PDC_2`. The notation table (line 69) defines $A$ as the treatment, and the prose at line 481 names only `PDC` and `L`. The name occurs at lines 493, 497, 507, 523 and 539.
- a. Rename `A0` to `W1` at those five places and change the comment at line 491 to "# Baseline covariates (two binary variables)". The estimates do not depend on column names, but the chunk has to be re-rendered.
- b. Keep the name and add a comment at line 493: `A0 <- rbinom(n_lmtp, 1, 0.4)   # a second baseline covariate, not the treatment (the treatment is PDC)`.
- c. Leave as is.
Recommend: a, because the name itself contradicts the notation table and a comment leaves `baseline = c("W0", "A0")` in both calls.


### 12. "The safer default" has no comparator (line 354, Exercise 2.1 solution)

**Applied 14 December 2026: option a.**

Issue: "Whether or not the relationships are linear, the cross-validated ensemble is the safer default" does not say safer than what. The sentence before it compares the ensemble with "a single logistic regression".
- a. "Whether or not the relationships are linear, the cross-validated ensemble is a safer default than a single logistic regression."
- b. Delete the sentence; the one before it already makes the comparison.
- c. Leave as is.
Recommend: a, because it supplies the comparator the paragraph has already named.


### 13. "The setup chunk below loads them" (line 32)

**Applied 14 December 2026: option a.**

Issue: Verified against the chunk (lines 38 to 49): it installs any of the eight packages that are missing, attaches only `tidyverse`, `ggdag` and `dagitty`, and sources the cohort loader, which attaches `ipw` (_data/load-haart-cohort.R line 25). `tmle` is attached at line 304 and `lmtp` at line 487. `broom` is listed in the prose ("`broom` for tidy model output") and in `needed`, but no `broom` function is called anywhere in the chapter (Grep), so the text is wrong on both points.
- a. Reword and drop `broom`: end the package list at "...and `ggdag` and `dagitty` for drawing directed acyclic graphs (DAGs)." Then: "The setup chunk below installs any that are missing, attaches `tidyverse`, `ggdag`, and `dagitty`, and loads the shared cohort. The modules attach `tmle` and `lmtp` where they first use them." Remove `"broom"` from `needed` (line 39).
- b. Reword only: "The setup chunk below installs any that are missing, attaches `tidyverse`, `ggdag`, and `dagitty`, and loads the shared cohort. The modules attach `tmle` and `lmtp` where they first use them." Keep `broom`.
- c. Make the chunk do what the sentence says: add `library()` calls for the remaining packages.
Recommend: a, because it corrects the sentence and removes a package the workshop asks readers to install and never uses.


## 00-case-study.qmd


### 14. $Y_t$ and $C_t$ become $Y$ and $C$ in the next sentence (line 311)

**Applied 14 December 2026: option a.**

Issue: The ordering sentence writes $L_t$, $A_t$, $C_t$, $Y_t$; the mapping sentence that follows writes "`event` is $Y$, `dropout` is $C$" next to "`cd4.sqrt` is $L_t$, `haartind` is $A_t$". Both `event` and `dropout` are recorded once per interval (variable dictionary, lines 74 and 79), so the subscript applies.
- a. "The variables map as follows: `cd4.sqrt` is $L_t$, `haartind` is $A_t$, `event` is $Y_t$, `dropout` is $C_t$, and `age` and `sex` are the baseline covariates $W$."
- b. Leave as is.
Recommend: a, because the four time-varying variables then carry the same index in both sentences.


### 15. Hernan, Brumback and Robins (2000) is typed, not cited (lines 336 to 338)

**Applied 14 December 2026: option a.** Added to the Zotero collection from its DOI; cited as @hernan2000 in both chapters.

Issue: The Sources section types the reference in full and says it "has no entry in the bibliography". Verified: book.bib has no entry for it (no match for "zidovudine"; the Hernan keys are `hernan2004selection`, `hernan2008observational`, `hernan2010hazards`, `hernan2016specifying`, `hernan2016target`, `hernan2020whatif`, `hernan2025whatif`). The same typed reference is at 04-03-case-study-synthesis.qmd line 101.
- a. Add the paper to the Zotero collection, re-export book.bib, and cite it by key in both chapters; delete the typed line and the sentence "One applied reference has no entry in the bibliography and is listed here directly:". Needs a Zotero entry.
- b. Delete the typed reference and its lead-in sentence in both chapters; the marginal structural model framework is already cited as `@robins2000msm`.
- c. Leave as is.
Recommend: a, because the house rule is that no reference is typed and the paper is the applied example the cohort is modeled on.


### 16. "That guaranteed survival is the immortal time bias" (line 145)

**Applied 14 December 2026: option a.**

Issue: The sentence equates the guaranteed survival with the bias. Guaranteed survival is immortal time; the bias comes from counting that time as treated. 01-02-causal-roadmap.qmd lines 44 to 45 make the distinction (the period is classified as exposed, and that time is "immortal").
- a. "That guaranteed survival is immortal time, and counting it as treated time produces the **immortal time bias** [@suissa2008immortal] described in @sec-roadmap and repaired in @sec-design-time-zero."
- b. "Counting that guaranteed survival as treated time is the **immortal time bias** [@suissa2008immortal] described in @sec-roadmap and repaired in @sec-design-time-zero."
- c. Leave as is.
Recommend: a, because it names immortal time and then the bias, in the order the roadmap chapter explains them.


### 17. "Treat everyone" against "treat no one" is not this chapter's contrast (line 323)

**Applied 14 December 2026: option a.**

Issue: The bullet opens "Instead of comparing "treat everyone" with "treat no one,"". Verified: the chapter's estimand (lines 188 to 196) contrasts initiating when CD4 first falls below 350 cells/µL with never initiating; "treat everyone" appears nowhere else in the chapter. Changing it changes which contrast the bullet names.
- a. "Instead of comparing a CD4-triggered initiation strategy with never initiating, we can shift the *adherence distribution* and ask how much it matters that a regimen is forgiving, ..."
- b. "Instead of assigning every patient a strategy for when to start, we can shift the *adherence distribution* and ask how much it matters that a regimen is forgiving, ..."
- c. Leave as is (it is the ever-versus-never contrast of the point-treatment chapters, line 141).
Recommend: a, because it names the contrast this chapter defined.


### 18. Confirm the reason given for comparing a dynamic with a static strategy (line 202)

**Applied 14 December 2026: option c.**

Issue: The pass turned "on purpose" into a stated reason. The original gave the reason only by the sentence that followed, so check that the new wording says what you meant. The new wording also ends "which is why Part III turns to the g-methods".
- a. Keep the new wording: "We compare a dynamic strategy with a static one because a single regression fails for both. It cannot estimate the risk under the dynamic strategy without inducing bias, and once CD4 responds to earlier HAART it cannot estimate the risk under the static strategy either, which is why Part III turns to the g-methods."
- b. Restore the original: "We set a dynamic strategy against a static one on purpose. A single regression cannot estimate the risk under the dynamic strategy without inducing bias, and once CD4 responds to earlier HAART it cannot estimate the risk under the static strategy either. That is the failure the g-methods of Part III are built to avoid."
- c. "We chose one dynamic strategy and one static strategy to show that a single regression fails for both kinds. It cannot estimate the risk under the dynamic strategy without inducing bias, and once CD4 responds to earlier HAART it cannot estimate the risk under the static strategy either. The g-methods of @sec-longitudinal-confounding are built to avoid that failure."
Recommend: c, because "to show that" is the most likely meaning of "on purpose" (a regression failing is a reason to pick the pair as an illustration, not a reason to compare them), and it replaces the typed part number with a cross-reference; only you know the reason you intended.


## 01-01-regression-vs-causal.qmd


### 19. "Change only the quantity being estimated" and "the choice of estimand alone" (lines 124 and 215)

**Applied 14 December 2026: option a.**

Issue: Line 124 says we "change only the quantity being estimated" and then that the two models "differ in the outcome they model and in what we ask them to report"; line 215 says the gap "comes from the choice of estimand alone". Verified in the code: the covariates are the same, but the Cox model uses `Surv(total_fup_days, died)` (line 78) and the g-computation uses a logistic model of `died` (line 129), so the model and the form of the outcome change along with the estimand. The two results are also on different scales (a hazard ratio and a risk difference), so "the gap between the two estimates" is not a quantity.
- a. Line 124, first sentence: "To see how much the choice of estimand matters, we hold the data and the adjustment set fixed and change the quantity being estimated, which also changes the model used to estimate it." Line 215, first sentence: "The Cox model and the logistic g-computation use the same data and the same adjustment set, so the two results differ because they estimate different quantities, and not because the data or the confounders differ."
- b. Change line 215 only, as in a.
- c. Leave as is.
Recommend: a, because it keeps your claim (same data and confounders, different question) and removes "only" and "alone", which the next sentence at line 124 and the code contradict.


### 20. Confirm "Read at face value" for "As stated" (line 215)

**Applied 14 December 2026: option c.**

Issue: The original read "As stated, the estimate says that initiating HAART in everyone ... *lowers* the risk", with the immortal-time caveat before the number; the pass moved the caveat after the number and wrote "Read at face value, it says". "At face value" is an idiom, which the tutorial register excludes.
- a. Keep the new wording: "Read at face value, it says that initiating HAART in everyone, compared with no one, *lowers* the risk of death..."
- b. Restore the original lead-in: "As stated, the estimate says that initiating HAART in everyone, compared with no one, *lowers* the risk of death..."
- c. "Read as a causal effect, it says that initiating HAART in everyone, compared with no one, *lowers* the risk of death..."
Recommend: c, because it has no idiom and names the reading that the next sentence (immortal time bias could produce the sign) withdraws; only you know what "As stated" was meant to convey.


### 21. Pointer to "Treatment-confounder feedback below" for confounding by indication (line 95; target section at lines 217 to 223)

**Applied 14 December 2026: option a.**

Issue: The bullet says the estimate "is confounded by indication" and that "We return to this problem under Treatment-confounder feedback below". Verified: line 95 is the only place the chapter uses the term; the target section describes CD4 guiding treatment at each visit and never names it.
- a. Name it in the target section. Line 219: "In the longitudinal HAART data, CD4 count is measured at each visit and used to guide treatment decisions, so the confounding by indication described above recurs at every visit."
- b. Reword the pointer at line 95: "The section on treatment-confounder feedback below shows why adjusting for CD4 measured after baseline does not solve it either."
- c. Leave as is.
Recommend: a, because one clause in the target section lets the reader find what the pointer promised.


## 01-02-causal-roadmap.qmd


### 22. Seven steps "following" a source the table gives five steps (line 66; table at lines 68 to 76)

**Applied 14 December 2026: option a.** Option b was then done as well. The paper (read on PubMed Central) lists seven steps: causal model; observed data and their link to the causal model; target causal quantity; identifiability; statistical model and estimand; estimate; interpret. The table column and the paragraph after the table were corrected to match.

Issue: Line 66 says the handbook presents the roadmap in seven steps "following @petersen2014causal". The table directly beneath lists that source with five steps (Step 1 causal model to Step 5 interpretation), and line 80 says its numbering starts one row lower. The two statements disagree. How many steps the paper itself lists could not be verified from the source (book.bib has no abstract, and the annotated bibliography entry does not say). 00-short-course.qmd line 97 also attaches the citation to "the same seven steps".
- a. Line 66: "This handbook presents the Causal Roadmap in **seven steps** (question, model, estimand, identification, estimation, sensitivity analysis, interpretation), adapted from @petersen2014causal." In 00-short-course.qmd line 97: "Every causal analysis in this handbook follows the same **seven steps**, adapted from @petersen2014causal:".
- b. Check the "Petersen & van der Laan (2014)" column against the paper and correct the column or the sentence, whichever is wrong. Needs the paper in hand.
- c. Leave as is.
Recommend: a, because "adapted from" makes the sentence and the table agree without a claim about the paper; b is still worth doing before the table is relied on.


### 23. Does no interference hold for the running example? (lines 309 and 321)

**Applied 14 December 2026: option a.**

Issue: Line 309 says "Interference is a genuine concern for the running example"; line 321 says the handbook assumes no interference throughout, "which is appropriate for the drug-safety and comparative-effectiveness questions it works through"; and Step 4 for the HAART question (line 408) lists no interference as a condition. The chapter never says how the two fit together for the HAART cohort. "Genuine" is also on the house list of words to thin.
- a. Line 309: "**Infectious disease.** Interference is a real concern for HIV treatment, which is the setting of the running example." Line 321: "This handbook assumes no interference throughout. That is appropriate for the drug-safety and comparative-effectiveness questions it works through. For the running example it means the outcome is each patient's own mortality, and the effect of treatment on transmission to partners is set aside."
- b. Change line 321 only, as in a.
- c. Leave as is.
Recommend: a, because it tells the reader which statement applies to the HAART cohort and what the assumption leaves out there.


### 24. "Four tools do most of this work" (line 366; fourth bullet at line 371)

**Applied 14 December 2026: option a.**

Issue: "This work" is sizing the causal gap (line 364). Verified: the fourth bullet, outcome-blind simulation, evaluates "the operating characteristics of the chosen estimator (Type I error, coverage, bias)", which is estimator performance and is already described under Step 5 (line 358). The roadmap figure lists three tools for Step 6 ("E-values, negative controls, bounds"). The sensitivity chapter does cover outcome-blind simulation (index.qmd line 136).
- a. Keep four bullets and change the lead-in: "Four tools do most of the work in this step. The first three size the causal gap, and the fourth checks the estimator before the outcome is seen:"
- b. Make it three: "Three tools do most of this work:", delete the fourth bullet, and move its last sentence to the end of line 358: "The clean-room workflow later in this chapter runs these simulations as part of its outcome-blind stage, and the simulation-design literature [@morris2019simulation; @sofrygin2017simcausal] lays out the mechanics."
- c. Leave as is.
Recommend: a, because it removes the mismatch in one sentence and keeps the list aligned with what the sensitivity chapter covers.


## 01-03-specifying-the-estimand.qmd


### 25. Why the first cohort leaves out the while-on-treatment strategy (line 84)

**Applied 14 December 2026: option a.**

Issue: The section works with "four of the five strategies (treatment policy, hypothetical, composite, and principal stratum)" and never says why the fifth is missing. Verified in the code: `disc_of()` and `die_of()` (lines 117 and 121 to 128) return 0/1 indicators with no event times, so the cohort cannot say whether a death came before or after discontinuation. The switching section (line 283) does define and compute the while-on-treatment risk.
- a. Add after the sentence at line 84: "The fifth strategy, while on treatment, needs to know whether a death came before or after discontinuation, and this cohort records only whether each happened. It returns in @sec-estimand-switching, where every event has a month."
- b. Add a shorter pointer: "The fifth strategy, while on treatment, is taken up in @sec-estimand-switching."
- c. Leave as is.
Recommend: a, because it answers the question the reader will ask and the reason is the one the code supports; confirm it is the reason you had.


### 26. Typed numbers: "16 and 34 deaths averted per thousand" and "nearly twice as often" (lines 21, 181 and 525)

**Applied 14 December 2026: option a.**

Issue: Checked against _freeze/01-03-specifying-the-estimand/execute-results/html.json. The table from chunk `ice-truths` prints -16 per 1000 for treatment policy and -34 per 1000 for hypothetical, so "16 and 34" matches, in the order of the two analysts. The rendered sentence gives discontinuation of 43% under drug A and 24% under drug B, a ratio of about 1.8, so "nearly twice as often" (lines 181 and 525) is a fair description. All three are typed and would not follow a change of seed. Line 21 comes before any chunk, so it cannot use inline R.
- a. Leave line 21 typed and compute the later ones. Line 181: "The two analysts in the opening paragraph computed these two estimands: the first the treatment-policy estimand (`r abs(estimands[["Per 1000"]][1])` deaths averted per thousand) and the second the hypothetical one (`r abs(estimands[["Per 1000"]][2])`)." and "...drug A is stopped `r sprintf("%.1f", disc_rates["A"] / disc_rates["B"])` times as often." Line 525: "Drug A is discontinued `r sprintf("%.1f", disc_rates["A"] / disc_rates["B"])` times as often as drug B, ...". Objects: `estimands` from chunk `ice-truths`, `disc_rates` from chunk `ice-discont`.
- b. As a, and also take the numbers out of line 21: "They report different numbers of deaths averted per thousand."
- c. Leave all three as typed, since they match the current output.
Recommend: a, because the computed values at line 181 sit next to the reference to the opening paragraph, so any drift from the typed "16 and 34" would show, and the opening keeps its numbers.


### 27. Two captions use wording the text has dropped (lines 360 and 391)

**Applied 14 December 2026: option a.**

Issue: The Cox table caption says the hazard ratios "come from one analysis draw of 5,000 patients"; the text says "a separate simulated sample of 5,000 patients" (line 324) and "a single simulated sample" (line 385). The drift figure caption says "the dotted line marks the switching of the cohort in the table above"; the text describes that setting as "`switch_factor` set to 1" (lines 287 and 428). Verified in the code: the dotted line is drawn at `sw_true["treatment_policy", "switched_A"]`, the run with `switch_factor == 1` (line 412). Both captions are chunk options.
- a. Line 360: "...and their 95% confidence intervals come from one simulated sample of 5,000 patients." Line 391: "...and the dotted line marks that share with `switch_factor` set to 1, the setting of @tbl-switching-truth."
- b. Change line 360 only, as in a.
- c. Leave as is.
Recommend: a, because both captions then use the text's terms and the figure caption points to the table by reference instead of "above".


## 01-04-design-and-time-zero.qmd


### 28. What a design table says (line 283)

**Applied 14 December 2026: option a.**

Issue: "A design table says what had to be true of the data for an estimate to mean what the estimand table claims" nests two "what" clauses and hides who does what. The table it introduces (lines 285 to 293) has the columns "Design element", "Decision" and "Consequence to state". The editor's rewrite changes the meaning, so it is yours to choose.
- a. "A design table records each design decision and what that decision does to the meaning of the estimate."
- b. The editor's wording: "A design table records each decision you made to fit the data to that estimand, and what the decision implies for the meaning of the estimate."
- c. Leave as is.
Recommend: a, because it describes the table by its own columns and adds no claim about fitting the data to the estimand.


### 29. Caption calls the design table "for the running case study" (line 295; not in the findings list)

**Applied 14 December 2026: option a.**

Issue: Found while checking the item above. The caption reads "A design table for the running case study", but the rows describe an active-comparator new-user study (12-month washout, initiators of the active comparator, 6-month grace period, 24-month follow-up), which matches this chapter's examples and simulation (`K <- 24; grace <- 6`, line 98). The running case study's protocol (00-case-study.qmd lines 211 to 220) starts at seroconversion, compares CD4-triggered initiation with never initiating, and has a five-year outcome.
- a. "A design table for an active-comparator new-user study with a 6-month grace period {#tbl-design-table}"
- b. "An example design table {#tbl-design-table}"
- c. Leave as is.
Recommend: a, because the caption is wrong as written and this wording describes the rows.


### 30. "Monthly windows lose almost nothing" (line 276)

**Applied 14 December 2026: option a.**

Issue: The sentence does not say what the monthly grid is compared with. The paragraph is about choosing a grid for timestamped registry records, so the comparison is most likely with the dated records (the editor's guess).
- a. "If treatment status and the outcome rarely change within a month, monthly windows lose almost nothing compared with the dated records."
- b. "If treatment status and the outcome rarely change within a month, a monthly grid keeps almost everything the dated records hold."
- c. Leave as is.
Recommend: a, because it adds the missing comparison and changes nothing else.


### 31. "Ignorable" is not defined (line 213)

**Applied 14 December 2026: option a.**

Issue: "The artificial censoring, in turn, is ignorable only given the variables in the initiation model." Verified: this is the first use of "ignorable" in the reading order (the others are in 03-03b and 03-15), and the chapter does not define it.
- a. Say it without the term: "The weights, in turn, correct for the artificial censoring only if the variables in the initiation model include every common cause of initiation and death."
- b. Keep the term and gloss it: "The artificial censoring, in turn, is ignorable only given the variables in the initiation model. Ignorable means that, among patients with the same values of those variables, who is censored is unrelated to who would die."
- c. Leave as is.
Recommend: a, because the reader has not met the term and the condition can be stated in words they already have.


### 32. Confirm the new opening of the paragraph on untreated comparators (line 55)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The pass replaced "here" with a stated condition. Verified that the paragraph is about the untreated group ("The untreated comparison group therefore has no natural time zero"), while the paragraph before it is about active comparators, so "here" had nothing to point to.
- a. Keep the new wording: "When the comparison has to be with untreated patients, registry data have a structural problem that trial data do not."
- b. Restore the original: "Registry data have a structural problem here that trial data do not."
- c. "Some questions still need an untreated comparison group, and for those registry data have a structural problem that trial data do not."
Recommend: a, because the condition it states is the one the rest of the paragraph works from.


### 33. "The treatment weights of @sec-iptw" as if already read (line 86)

**Applied 14 December 2026: option a.**

Issue: The sentence explains censoring weights as "built on the same reasoning as the treatment weights of @sec-iptw". Verified in the reading order (writing/brief.md): the IPTW chapter comes after this one, so the reader has not seen those weights. The phrase is also attached to the end of the sentence with a comma.
- a. Split the sentence: "The remaining follow-up is therefore weighted by the inverse probability of not yet having been censored. This is inverse probability of censoring weighting, and it uses the reasoning that @sec-iptw later develops for treatment weights."
- b. Drop the comparison: "The remaining follow-up is therefore weighted by the inverse probability of not yet having been censored, a device called inverse probability of censoring weighting."
- c. Leave as is.
Recommend: a, because it keeps the link to the IPTW chapter and tells the reader it lies ahead.


### 34. Repeated "X gives a benefit, and it costs..." sentences (lines 41, 71, 73 and 75; also 57 and 278)

**Applied 14 December 2026: option a.**

Issue: The file has nine ", and it" clauses (Grep). In five of them the second clause contrasts with the first (lines 41, 57, 71, 75, 278); in line 73 it adds to it. These are your original sentences, not the pass's (same wording at HEAD).
- a. Use "but" where the relation is a contrast and leave line 73. Line 41: "Twelve months is a common default in claims data, but it is a convention and not a finding about any particular drug." Line 57: "Matching on calendar day gives the untreated group a time zero, but it also changes the estimand." Line 71: "Taking the first eligible moment gives one time zero per patient, but it distorts the covariate distribution in a way that is easy to miss." Line 75: "This takes more work than the other three conventions, but it discards less data." Line 278: "This takes more code, but it prevents the class of error described above."
- b. Change only the adjacent pair, lines 71 and 75, as in a.
- c. Leave as is.
Recommend: a, because "but" states the contrast each sentence makes, and the edit at line 41 also removes a "rather than".


### 35. "The treated arm therefore cannot contain an early death" (line 82)

**Applied 14 December 2026: option a.**

Issue: The claim is too strong. A patient who initiates on day 5 and dies on day 10 is in the treated arm, and the chapter's own simulation allows a patient to start and die in the same month (lines 107 to 110). What the classification rules out is a death before initiation. Tightening the sentence changes the claim.
- a. "The treated arm therefore cannot contain a death that came before initiation, and the survival advantage that follows is immortal time bias [@suissa2008immortal]."
- b. "Every day before initiation therefore enters the treated arm as a day survived, and the survival advantage that follows is immortal time bias [@suissa2008immortal]."
- c. Leave as is.
Recommend: a, because it is the smallest change that makes the sentence true.


## 02-01-gcomputation.qmd


### 36. "Nothing in the output indicates bias" next to "Always check residuals" (line 202)

**Applied 14 December 2026: option a.**

Issue: The callout says a wrong functional form leaves no sign in the output, and the next sentence tells the reader to check residuals, which implies a sign exists. Line 239 ("In real data, nothing tells you which terms to add") and the Q2 answer at line 361 ("residual checks, comparison across model specifications") show the intended meaning: the fit gives no warning by itself, so you have to look.
- a. Replace the last two sentences with: "When the functional form is wrong, the model still returns a number, and the fitted model prints no warning that the number is biased. You have to look for the misspecification yourself: check residuals, compare alternative specifications, and consider flexible alternatives (see @sec-doubly-robust-tmle)."
- b. Drop the residual advice here: "When the functional form is wrong, the model still returns a number, and nothing in the output indicates that the number is biased. Consider flexible alternatives (see @sec-doubly-robust-tmle)." (Line 361 would still recommend residual checks.)
- c. Leave as is.
Recommend: a, because it keeps both claims and removes the contradiction between them.


### 37. The Super Learner section never states the comparison it sets up (lines 281 and 308)

**Applied 14 December 2026: option a.**

Issue: Line 281 asks whether functional form changes the answer in this cohort, and line 308 only says how to read the two numbers ("If they are close ... If they differ ..."). The chunk prints `c(ate_sl = mean(p1_sl - p0_sl))` and does not store an `ate_sl` object. Frozen output: Super Learner -0.0137, logistic regression -0.0134 (@tbl-gcomp-contrasts), so the two are close.
- a. Insert after "...differ only in how the outcome model was fit.": "Here the Super Learner estimate is `r round(100 * mean(p1_sl - p0_sl), 2)` percentage points and the logistic regression estimate is `r round(100 * ate, 2)` percentage points." (`p1_sl`, `p0_sl` from the Super Learner chunk at line 283; `ate` from chunk `tbl-gcomp-riskdiff`. Two decimals are needed: at one decimal the two round to different values.)
- b. Option a, and also replace the two "If they are close ... If they differ ..." sentences with the verdict the numbers support. Needs your judgment on how close is close, so no wording is proposed.
- c. Leave as is; the reader compares the printed value with the table.
Recommend: a, because it answers the question the section asks without typing a result.


## 02-02-iptw.qmd


### 38. What exchangeability adds to the balancing property (line 42)

**Applied 14 December 2026: option a.**

Issue: The text says adjusting for the score "removes confounding by those covariates only if exchangeability given $W$ ... also holds". Balance on $W$ does not depend on exchangeability (the same sentence calls it "a separate assumption"); what exchangeability adds is that no confounding beyond $W$ remains.
- a. Change three words: "...although adjusting for the score removes all confounding only if exchangeability given $W$, a separate assumption, also holds."
- b. Split it: "That property lets a single number stand in for adjustment on many covariates. Adjusting for the score removes confounding by the measured covariates $W$. It removes all confounding only if exchangeability given $W$, a separate assumption, also holds."
- c. Leave as is.
Recommend: a, because "all confounding" is the claim exchangeability supports and nothing else changes.


### 39. The gap is described on the covariate scale, the plot is on the propensity score scale (line 304)

**Applied 14 December 2026: option a.**

Issue: The sentence tells the reader to plot propensity score densities and then says the gap appears "at high-risk covariate values". The plot's x axis is the estimated propensity score (line 123). Patients who are almost never prescribed the drug have propensity scores near 0.
- a. "For example, if elderly patients with prior cardiovascular disease are almost never prescribed a newer drug, you will see a gap in the treated distribution at the low propensity scores where those patients sit."
- b. "For example, if elderly patients with prior cardiovascular disease are almost never prescribed a newer drug, their propensity scores sit near 0, and the plot shows few or no treated patients at that end."
- c. Leave as is.
Recommend: a, because it keeps "a gap in the treated distribution", which the end of the paragraph refers back to.


### 40. "The weighted model" can be read as the regression named just before it (line 178)

**Applied 14 December 2026: option a.**

Issue: "Stabilizing helps when the weighted model does not give each treatment level its own parameter" follows a sentence about "a weighted regression on treatment alone", which does give each level its own parameter, so "the weighted model" seems to point at the wrong model.
- a. "Stabilizing helps when you fit a weighted model that does not give each treatment level its own parameter, such as a dose-response model for a continuous treatment. There it usually gives narrower confidence intervals."
- b. "Stabilizing helps in a different kind of weighted model, one that does not give each treatment level its own parameter, as in a dose-response model for a continuous treatment. There it usually gives narrower confidence intervals."
- c. Leave as is.
Recommend: a, because "a weighted model that" introduces a new model and cannot point back.


### 41. Three names for the propensity score model (whole chapter)

**Applied 14 December 2026: option a.**

Issue: One model has three names: "treatment model" 7 times (lines 295, 442, 452, 454, 476), "propensity score model" 5 times (99, 291, 292, 330, 454), "propensity model" 8 times (240, 327, 367, 423 twice, 426 in a code comment, 432, 461), plus "model for treatment assignment" twice (18, 24). The only sentence that equates any two is in the Q1 answer at line 454, after all other uses.
- a. Two terms and an early bridge. Keep "treatment model" where it is paired with "outcome model" (295, 442, 452, 454, 476); write "propensity score model" for every "propensity model" (240, 327, 367, 423, 426, 432, 461); and equate them at first use, line 295: "...and IPTW depends on correctly specifying the treatment model $P(A \mid W)$, which is the propensity score model."
- b. One term: "propensity score model" everywhere, including the 7 uses of "treatment model".
- c. Leave as is.
Recommend: a, because "treatment model" against "outcome model" is the contrast the next chapter builds on, and "propensity model" is only a clipped form.


## 02-03-doubly-robust-tmle.qmd


### 42. Heading says "HAART example" over a simulation (line 270)

**Applied 14 December 2026: option a.**

Issue: "### The targeting step in the HAART example" sits over chunk `targeting-demo`, which simulates `W`, `A`, `Y` and does not use the HAART cohort; the first paragraph now says so. The heading has no `{#sec-}` label, and nothing in the book links to `#the-targeting-step-in-the-haart-example` (grep of all `.qmd`, `.Rmd`, `.yml`).
- a. "### The targeting step in a simulated example" (anchor changes; no internal link breaks).
- b. Same wording with the old anchor kept for outside links: "### The targeting step in a simulated example {#the-targeting-step-in-the-haart-example}".
- c. Leave as is; the first paragraph corrects it.
Recommend: a, because the heading states something the section contradicts and no link depends on it.


### 43. Unannounced notation: $Q_n^0$ and $Q_1^*(W_i)$ (lines 175 to 231, and 351)

**Applied 14 December 2026: option a.** The notation table's list of exceptions no longer names $Q_1^*(W)$ and $Q_0^*(W)$, which the chapter no longer writes.

Issue: The chapter writes $Q(1, W)$ up to line 160, then $Q_n^0(1, W_i)$ at lines 175, 176, 228 and 231 (5 uses) with no sentence introducing it. The second EIF equation (line 351) and annotation 2 (line 409) write $Q_1^*(W_i)$ where the chapter otherwise writes $Q^*(1, W_i)$ (4 uses). `notation.qmd` line 75 documents both as exceptions, but the chapter does not.
- a. Announce $Q_n^0$ and use one form for the targeted fit. Replace line 178 with: "We write the fitted model as $Q_n^0$: the subscript $n$ marks an estimate from the sample, and the superscript 0 marks the initial fit, before it has been targeted toward the causal parameter of interest." Replace the equation at line 351 with: `D_i = \frac{A_i}{g(W_i)}\big(Y_i - Q^*(1, W_i)\big) - \frac{1-A_i}{1-g(W_i)}\big(Y_i - Q^*(0, W_i)\big) + Q^*(1, W_i) - Q^*(0, W_i) - \hat{\psi}`, and in line 409 write "$(Q^*(1,W) - Q^*(0,W) - \hat\psi)$".
- b. Drop $Q_n^0$: write $Q$ for the initial fit at lines 175, 176, 228 and 231 (as lines 40 and 160 do), make the line 351 change from option a, and trim the exception from `notation.qmd` line 75.
- c. Leave as is; the Notation appendix covers both.
Recommend: a, because one added sentence and one equation remove both surprises and keep the fluctuation equation's standard notation.


### 44. Caption opens with a headline fragment (line 315, chunk option `fig-cap` of `fig-targeting-step`)

**Applied 14 December 2026: option a.**

Issue: "One dataset, one targeting step." is a verbless fragment. The rest of the caption types three results; all match the frozen output (plug-in 0.3284 against a truth of 0.1560; TMLE 0.1851, SE 0.0258, so the interval covers the truth).
- a. Replace the fragment: "Risk difference estimates from one simulated dataset, before and after one targeting step. The outcome model omits a term that matters, ..." (rest unchanged).
- b. Delete the fragment, so the caption starts "The outcome model omits a term that matters, ...".
- c. Leave as is.
Recommend: a, because a caption should first say what is plotted.


**Resolved: "TMLE nudges the fitted models"** (line 61)

Already resolved: line 61 now reads "TMLE updates the fitted outcome model", which agrees with line 40.


### 45. EIF-based inference called an advantage of TMLE, then said to be shared with AIPW (lines 342 and 356)

**Applied 14 December 2026: option a.**

Issue: Line 342 opens "One major advantage of TMLE is that inference follows directly from the **efficient influence function**", and line 356 says "The same EIF underlies AIPW's variance estimator".
- a. "One major advantage of TMLE, which AIPW shares, is that inference follows directly from the **efficient influence function**."
- b. Name the comparator instead: "TMLE needs no bootstrap for inference: its standard error follows directly from the **efficient influence function**."
- c. Leave as is.
Recommend: a, because it keeps your claim and removes the surprise fourteen lines later.


### 46. Code annotations sit after the figure chunk, not after the chunk they annotate (lines 408 to 410)

**Applied 14 December 2026: option a.**

Issue: The three annotations belong to the EIF chunk at lines 368 to 393 but follow the `fig-tmle-eic` chunk. Everywhere else in the chapter the list is directly under its chunk (lines 221, 241 to 242, 264 to 266). `docs/` was empty while the render ran, so I read the committed page (`git show HEAD:docs/02-03-doubly-robust-tmle.html`; the source placement is the same at HEAD). The annotations do attach (cell `annotated-cell-11`, markers on code lines 7 to 8, 11 and 14), but Quarto moves the annotated chunk down to the list: the page shows the figure code and @fig-tmle-eic first, then the EIF chunk, then the annotations, then the chunk's printed table. The figure of `EIC` therefore appears above the code that computes `EIC`.
- a. Move lines 408 to 410 to directly after the closing fence at line 393, above the `fig-tmle-eic` chunk.
- b. Leave as is.
Recommend: a, because it restores the source order on the page and matches the other four annotated chunks.


### 47. Why TMLE's interval covers, and AIPW left out (line 585, against line 361)

**Applied 14 December 2026: option a.**

Issue: Line 585 says "TMLE covers at close to the nominal rate because its point estimate is doubly robust and its interval is built from the efficient influence function." In this simulation the outcome model is wrong (line 507), and line 361 says that with one consistent nuisance model "the EIF-based standard error can be too large or too small", so the EIF does not explain the coverage. The paragraph covers three estimators; the frozen table has four (coverage: g-computation 0.000, IPTW 0.982, AIPW 0.974, TMLE 0.962).
- a. Replace the last sentence with: "AIPW and TMLE cover in `r round(100 * performance$Coverage[3])`% and `r round(100 * performance$Coverage[4])`% of replications. Both point estimates are doubly robust, so neither interval is centered on a biased estimate. With the outcome model wrong, theory does not guarantee the width of an EIF-based interval (see the box on EIF-based inference above), so read these two coverage rates as results for this simulation only." (`performance` from chunk `dr-simulation`.)
- b. Add AIPW only: "AIPW and TMLE cover at close to the nominal rate because their point estimates are doubly robust and their intervals are built from the efficient influence function."
- c. Leave as is.
Recommend: a, because the current explanation contradicts the chapter's own box and the figure the paragraph describes has an AIPW bar.


### 48. Subgroup effects: "re-aggregate $Q^*$ directly" against "needs its own targeting step" (lines 468 and 165)

**Applied 14 December 2026: option a.**

Issue: Line 468 says to prefer TMLE for subgroup risk differences because its "substitution form lets you re-aggregate $Q^*$ directly". Line 165 says "A different parameter, such as a subgroup effect, needs its own targeting step", and annotation 1 at line 221 says the clever covariate directs the fluctuation "toward the ATE estimand rather than any other parameter". Lines 165 and 221 agree with the code (one $\epsilon$, fit for the ATE); line 468 is the outlier.
- a. Line 468: "- **Do you need to stratify or post-process the estimate?** If yes (e.g., subgroup risk differences, transformations to relative scales), prefer TMLE. Each new parameter needs its own targeting step, and each result is again a mean of valid counterfactual predictions."
- b. Delete the bullet and change "four questions" at line 464 to "three questions".
- c. Leave as is.
Recommend: a, because it keeps the recommendation and brings it into line with lines 165 and 221.


### 49. Q4, cause 2 does not follow (line 637)

**Applied 14 December 2026: option a.**

Issue: "One nuisance function is much more wrong than the other, so the boundedness behavior matters." Boundedness is about extreme propensity scores (cause 1), not about one model being wrong. Line 501 gives the mechanism the chapter uses elsewhere: the two estimates differ by how far the fluctuation moves $Q^*$ from $Q$, and chunk `targeting-demo` shows a wrong outcome model producing a large move (frozen: $\epsilon$ = -0.1148, plug-in 0.3284, TMLE 0.1851). What you meant here is yours to say.
- a. "2. The initial outcome model is badly wrong, so the residuals are large, the fluctuation parameter $\hat\epsilon$ is large, and $Q^*$ moves far from $Q$."
- b. Delete cause 2 and change "one of three causes" to "one of two causes".
- c. Leave as is.
Recommend: a, because it is the explanation line 501 already gives and the chapter's own simulation shows it.


### 50. "Almost any estimator ... can be rewritten ... as a simple average of one number per patient" (line 59)

**Applied 14 December 2026: option a.**

Issue: Read literally, the estimate is an average of influence values, and line 61 then says TMLE makes those values average to zero. The accurate statement is about the estimate minus the true value.
- a. "For almost any estimator in this book, the difference between the estimate and the true value can be written, to a close approximation, as a simple average of one number per patient."
- b. Leave as is.
Recommend: a, because it is the correct statement, costs eight words, and removes the clash with line 61.


### 51. "none of the 500 replications" is typed (line 585)

**Applied 14 December 2026: option a.**

Issue: The paragraph before uses inline R (`performance$Bias[1]`), and this one types the result. It matches the frozen output (g-computation coverage 0.000).
- a. "G-computation's interval contains the truth in `r round(100 * performance$Coverage[1])`% of the 500 replications: the point estimate is wrong and the plug-in standard error has no way to know it."
- b. Leave as is; it matches the current output.
Recommend: a, because a change of seed or sample size would otherwise leave the sentence wrong without notice.


## 02-04-superlearner.qmd


### 52. "Algorithm" names both the Super Learner procedure and a member of the library (whole chapter)

**Applied 14 December 2026: option a.**

Issue: "Algorithm" appears 22 times. Eight name the Super Learner procedure (lines 33 twice, 37, 87, 89, 170, 236, 978). Fourteen name a prediction method: ten as a synonym for a library member that the chapter otherwise calls a "learner" or "candidate" (68 twice, 73 twice, 174, 373 twice, 928, 963 twice), and four for a method that enters the library in several versions (546 twice, 596 twice), where the distinction from "learner" is doing work.
- a. Write "learner" for a library member at lines 68, 73, 174, 373, 928 and 963, and keep "algorithm" for the Super Learner procedure and at lines 546 and 596. For example, line 68: "In practice, **no single learner dominates across all datasets**. The best learner depends on the true data-generating process, which is unknown."; line 73: "whichever candidate learner has the lowest cross-validated risk".
- b. Change only line 73, the callout that defines the terms: "which candidate will perform best" and "whichever candidate learner has the lowest cross-validated risk".
- c. Leave as is.
Recommend: a, because after it "algorithm" has one meaning per context and line 546 ("One algorithm can enter the library several times, as candidate learners") reads as a definition.


### 53. "Oracle property", "oracle selector", "oracle inequality", "oracle guarantee" (lines 13, 71 to 76, 928)

**Applied 14 December 2026: option a.**

Issue: The guarantee is "the oracle property" in the objectives (line 13), "the oracle inequality" where it is explained (lines 76, 978), and "an asymptotic oracle guarantee" in the takeaways (line 928). "Oracle selector" (callout title at line 71, and line 73) is a different thing, the benchmark that picks the best single candidate, and is used consistently.
- a. Use "oracle inequality" for the guarantee. Line 13: "State the oracle inequality in plain language, including what it does not promise". Line 928: "...to produce an ensemble that satisfies an oracle inequality: asymptotically, its excess risk relative to the best combination of the learners in its own library converges to zero as $n$ grows". Keep "oracle selector".
- b. Change line 13 only.
- c. Leave as is.
Recommend: a, because the objective and the takeaway should use the name under which the chapter teaches the result.


### 54. Callout title says "loss function", its table lists metalearners (line 516)

**Applied 14 December 2026: option a.**

Issue: "## Which loss function for which nuisance model?" sits over a table whose column is "Recommended metalearner (`method`)", and the sentence under the title speaks of "the log-likelihood metalearner". It is a callout title with no label, and nothing in the book links to it.
- a. "## Which metalearner for which nuisance function?"
- b. Leave as is.
Recommend: a, because it matches the table's column and the row label "Nuisance function".


### 55. `SL_lib` called a "Named character vector" (line 408, annotation 4)

**Applied 14 December 2026: option a.**

Issue: `SL_lib` (lines 389 to 392) is `c("SL.glm", "SL.mean", "SL.glmnet", "SL.ranger")` with comments and no names. The annotation is wrong against the code above it.
- a. "Character vector of candidate learner wrapper names; learners listed here are all fit in each cross-validation fold"
- b. Leave as is.
Recommend: a, because the vector has no names and a reader may go looking for them.


### 56. Annotation types the printed result of `sl_expanded` (line 582, annotation 1)

**Applied 14 December 2026: option b.**

Issue: The annotation says to "expect an infinite cross-validated risk for one of the `ranger` versions" and that "here it gave this version zero weight". Both match the frozen output (`SL.ranger.mtry4_All`: Risk `Inf`, Coef 0). The chunk is `interactive: true` and sets no seed of its own, so a reader who reruns it in the WebR build can get a different result. The statement that the metalearner trims predictions away from 0 and 1 is a fact about the package that I could not verify from the source.
- a. Leave as is; it matches the rendered output.
- b. Describe what to look for instead of what was found: "In the printed output, look for an infinite cross-validated risk (`Inf`) on a `ranger` version. Under the log-likelihood loss, a learner that predicts exactly 0 or 1 for an observation with the opposite outcome scores an infinite loss. That infinity shows up only in the reported risk: the metalearner fits its weights on predictions trimmed slightly away from 0 and 1, so read that version's weight in the `Coef` column."
Recommend: b, because it stays true whichever version, if any, shows the infinite risk in the reader's run.


### 57. Heading says "efficient influence curve", text says "efficient influence function" (line 812)

**Applied 14 December 2026: option a.**

Issue: "### Inference via the efficient influence curve" sits over a paragraph that leads with "efficient influence function (EIF)" and calls "curve" the less common name; "via" is also on the house list of words to thin. The heading has no label, and nothing in the book links to `#inference-via-the-efficient-influence-curve`.
- a. "### Inference from the efficient influence function" (anchor changes; no internal link breaks).
- b. Same wording with the old anchor kept: "### Inference from the efficient influence function {#inference-via-the-efficient-influence-curve}".
- c. Leave as is.
Recommend: a, because the heading should carry the term the paragraph and the previous chapter use.


### 58. Weight on the intercept-only learner: "no single interpretation" against "the signal may be weak" (lines 909 and 915)

**Applied 14 December 2026: option a.**

Issue: Tip 1 lists four possible causes and says the weight "does not have a single interpretation" (the Q2 answer at line 949 says the same). Tip 4 gives one: "the signal may be weak".
- a. Tip 4: "4. **Inspect the weights.** If one learner gets all the weight, your library may lack diversity. If the intercept-only learner gets substantial weight, work through the possible causes in tip 1."
- b. Tip 4: delete its second sentence, since tip 1 covers it.
- c. Leave as is.
Recommend: a, because it keeps the prompt to look at that weight and stops tip 4 from contradicting tip 1.


### 59. Q3 answer: the dropped "out-of-the-box", and "ranking accuracy" next to "classification accuracy" (line 963; settles the two findings on this passage)

**Applied 14 December 2026: option c.**

Issue: The pass removed "out-of-the-box" from "An out-of-the-box xgboost model tuned for classification accuracy" because a model cannot be both untuned and tuned. The two sentences also name the rival criterion twice, as "ranking accuracy" and then "classification accuracy", as if they were one thing. Line 455 of the chapter states the contrast as "correct ranking of patients rather than calibration".
- a. Keep the new wording: "And for causal inference we care about *calibrated probabilities*, not just ranking accuracy. An xgboost model tuned for classification accuracy may produce poorly calibrated propensity scores that create extreme IPTW weights."
- b. Restore the original second sentence: "An out-of-the-box xgboost model tuned for classification accuracy may produce poorly calibrated propensity scores that create extreme IPTW weights."
- c. Keep the cut and name one criterion in both sentences: "And for causal inference we care about *calibrated probabilities*, not only about ranking patients correctly. An xgboost model tuned to rank patients well may produce poorly calibrated propensity scores that create extreme IPTW weights."
Recommend: c, because it settles both findings and uses the contrast the chapter drew at line 455.


### 60. Positivity as "the one assumption" flexible fitting does not help (line 985)

**Applied 14 December 2026: option a.**

Issue: "positivity, which is the one assumption that fitting the nuisance functions more flexibly does not address" overstates: the book itself says flexible fitting does not help exchangeability either ("No modeling strategy fixes unmeasured confounding", 02-01 line 265). "Address" is also on the house list.
- a. "@sec-positivity-overlap then returns to positivity, an assumption that fitting the nuisance functions more flexibly cannot repair."
- b. "@sec-positivity-overlap then returns to positivity. Like exchangeability, it is an identification assumption, and fitting the nuisance functions more flexibly cannot repair it."
- c. Leave as is.
Recommend: a, because dropping "the one" removes the false claim and nothing else changes.


### 61. Text says `listWrappers()`, the chunk calls `listWrappers("SL")` (line 536)

**Applied 14 December 2026: option a.**

Issue: The text tells the reader to call `listWrappers()` and adds "Any name it prints that begins with `SL.` can go into a library." The chunk at line 541 calls `listWrappers("SL")`, and the frozen output lists 40 names, all beginning with `SL.`, so the qualifier fits only the call the chunk does not make.
- a. Match the text to the code: "To see the learners that ship with the package, call `listWrappers("SL")`. Any name it prints can go into a library."
- b. Match the code to the text: change line 541 to `listWrappers()` and keep the sentence (the output then also lists the screening wrappers, which line 596 introduces later).
- c. Leave as is.
Recommend: a, because it changes no code or output and the sentence then describes what the reader sees.


## 02-05-advanced-tmle.qmd


### 62. "Holds ... the data ... fixed" over a table in which A-TMLE adds data (line 483)

**Applied 14 December 2026: option a.**

Issue: The lead-in says the table "holds the estimand, the data, and the nuisance library fixed", and the table's own row "Borrows external data?" says "Yes" for A-TMLE.
- a. "The table below compares what the four estimators require and provide for the same estimand and the same nuisance library. Standard TMLE, CV-TMLE, and C-TMLE use one dataset, and A-TMLE adds an external data source."
- b. "The table below compares what the four estimators require and provide." (drops the qualification)
- c. Leave as is.
Recommend: a, because it keeps the qualification for the three estimators it is true of.


### 63. Several names for the non-trial data source, and "RCT" against "trial" (lines 400 to 430, 474, 524)

**Applied 14 December 2026: option a.**

Issue: In the A-TMLE passages the second source is "external data" 19 times, "real-world data" 4 times (23, 400, 422, 537), "observational data" 4 times (404, 430, 524 twice), "observational database" once (404), "external controls" 3 times (419, 422, 428), "real-world controls" once (428), and "second data source" 3 times (63, 400, 426). "RCT" appears 15 times and "trial" 19 times; line 400 defines the abbreviation.
- a. Make "external data" the one term and tie the others to it once. Line 404: "Suppose you have a small randomized trial and a large observational database, which we call the external data. Can you use the external data to improve precision without introducing bias?" Line 430: "More generally, whenever you want to combine trial data and external data with formal efficiency guarantees." Line 524: write "external data" for both uses of "observational data". Line 422: "it aims to gain precision from external data only when doing so does not compromise the validity of the effect estimate". Keep "external controls" where the control arm is meant, and leave "RCT" and "trial" alone.
- b. Option a, and also write "trial" for "RCT" in running prose (keep "RCT" in the table and code).
- c. Leave as is.
Recommend: a, because "external data" is already the majority term, and "RCT" and "trial" are one word and its abbreviation, which will not confuse this reader.


### 64. The chunk prints a "---" dash and a comparison the prose then makes (lines 390 to 391)

**Applied 14 December 2026: option a.**

Issue: Two `cat()` lines print "Compare to standard TMLE above---C-TMLE may differ when / it selects a simpler propensity score to stabilize estimation." The frozen output shows them. Line 395 then makes the comparison with both numbers computed inline.
- a. Delete the two `cat()` lines (code change; the printed output loses two lines).
- b. Replace them with a computed line: `cat(sprintf("Standard TMLE ATE (from above): %.4f\n", ate_std))`.
- c. Leave as is.
Recommend: a, because line 395 already says it better and the printed dash is reader-facing text.


### 65. Code comment says A-TMLE "requires the tlverse ecosystem or custom code" (line 442)

**Applied 14 December 2026: option a.**

Issue: Line 434 says A-TMLE "is implemented in the `atmle` R package on GitHub, which builds on the `tlverse` package `sl3`", and @sec-atmle loads it (`library(atmle)`, 03-06 line 687). The comment eight lines later does not mention the package.
- a. Change the comment to: "# (A full implementation is in the atmle package; see the text above)"
- b. Delete the comment line.
- c. Leave as is.
Recommend: a, because the comment then agrees with the paragraph that introduces the chunk.


### 66. "Falls back to" against "falls back toward" the trial-only estimate (lines 455 and 522, against 417 and 524)

**Applied 14 December 2026: option a.**

Issue: The code comment (line 455, "falls back to RCT-only estimate") and the Q4 question (line 522, "fall back to the trial-only estimate") describe a switch. Lines 412, 417 and 524 describe a gradual loss of the gain ("the external data add little", "falls back toward that of the RCT-only analysis", "falls back toward the trial-only estimate"). The chapter's own account of the method (steps 2 and 3 at lines 411 to 412) supports "toward"; I did not check the paper.
- a. Use "toward" in both. Line 455: "# If bias is complex, precision falls back toward the RCT-only analysis". Line 522: "Under what conditions would it fall back toward the trial-only estimate?"
- b. Leave as is.
Recommend: a, because "to" suggests the estimator discards the external data, which lines 412 and 417 say it does not.


### 67. Plot title "Three doubly robust estimators, same data" (line 295, inside chunk `fig-adv-tmle-forest`)

**Applied 14 December 2026: option a.**

Issue: The title is a headline in the code, and the `fig-cap` already says "from three doubly robust estimators with the same data and nuisance library". It is the only plot title in the chapter.
- a. Delete the `title = ...` argument from `labs()` (code change; the caption carries the information).
- b. Retitle: `title = "Risk difference estimates from three doubly robust estimators"`.
- c. Leave as is.
Recommend: a, because the caption makes the title redundant.


### 68. Typed descriptions of computed output: "agree to the third decimal place" and "differ very little" (lines 184 and 299)

**Applied 14 December 2026: option a.**

Issue: Both describe printed results in typed words. Both match the frozen output: standard TMLE -0.0140 (-0.0320, 0.0040), AIPW -0.0143 (-0.0322, 0.0037), CV-TMLE -0.0137 (-0.0314, 0.0040). Line 395 of the same chapter makes this kind of comparison with inline R.
- a. Compute both. Line 184: "The two estimates differ by `r sprintf("%.4f", abs(ate_std - ate_aipw))` on the risk-difference scale, as expected for two doubly robust estimators fit with the same nuisance library." Line 299: "The three point estimates lie within `r sprintf("%.4f", diff(range(c(ate_std, ate_aipw, ate_cv))))` of one another (@tbl-adv-tmle-compare), so on a cohort with moderate propensity scores and a small nuisance library, the choice among these three doubly robust estimators does not determine the answer." (`ate_std` from chunk `adv-tmle-setup`, `ate_aipw` from `adv-tmle-aipw`, `ate_cv` from `cv-tmle-manual`.)
- b. Compute line 184 only, where the claim is specific, and leave "differ very little" at line 299, which sits directly under the table.
- c. Leave both; they match the current output.
Recommend: a, because it follows the chapter's own practice at line 395 and cannot go stale.


### 69. "Aggressive", "highly adaptive", and "flexible" for the same learners, with "adaptive" also naming A-TMLE (whole chapter)

**Applied 14 December 2026: option a.**

Issue: Learners flexible enough to threaten the Donsker condition are "aggressive" machine learning 6 times (lines 10, 21, 104, 400, 467, 488), "flexible" 5 times (56, 83 twice, 85 twice), and "adaptive" 3 times ("highly adaptive algorithms" at 105, "large and adaptive enough" at 299, "highly data-adaptive" at 503). "Adaptive" and "data-adaptively" otherwise belong to A-TMLE (lines 11, 23, 398, 411, 422, 474), and "highly adaptive" can be read as the highly adaptive lasso.
- a. Remove "adaptive" from the learners and leave the rest. Line 105: "If your library includes dozens of candidates or very flexible learners (boosted trees, deep learners), CV-TMLE is the safer choice." Line 299: "...when the library is large and flexible enough to put the Donsker condition in doubt." Line 503: "...the Super Learner ensemble is very flexible and likely violates the Donsker condition."
- b. One term throughout: also replace "aggressive machine learning" with "very flexible machine learning" at lines 10, 21, 104, 400, 467 and 488.
- c. Leave as is.
Recommend: a, because the confusing word is "adaptive", and "aggressive" is the term the previous chapter already uses for the same idea (02-03 line 363).


## 03-02-positivity-overlap.qmd


### 70. Names for the interventions that ease positivity (lines 592 to 611; also 106, 762)

**Applied 14 December 2026: option a.**

Issue: The chapter uses "modified treatment policy" 7 times (lines 51, 106, 592, 596, 610, 762, 787), "stochastic" 3 times (106, 598, 610), "shift intervention" 3 times (592, 596, 598) and "feasible shift rule" once (611), and never says how they relate. Line 596 calls the example ("What if everyone's probability of treatment were shifted slightly upward?") a modified treatment policy, but 03-07 line 386 defines an intervention that modifies the probability of treatment as a stochastic regime, and 03-07 line 414 defines a modified treatment policy as one that sets treatment as a function of the treatment the patient would otherwise have taken.
- a. Relate the names once and use them consistently. Lines 596 to 599: "Interventions that change the probability of treatment are called stochastic interventions. A modified treatment policy, also called a shift intervention, instead sets each patient's treatment as a function of the treatment that patient would otherwise have received. @sec-adherence-shift works through examples in detail. The idea to carry forward is that if the static intervention $\text{do}(A=1)$ (treat everyone) creates positivity problems, an intervention of either kind may not." Table cell at 610: "Switch to a stochastic intervention or a modified treatment policy (@sec-adherence-shift, @sec-applied-lmtp)". Table cell at 611: "Replace the fixed path with a modified treatment policy that shifts treatment by a feasible amount at each visit".
- b. Use one name only. Lines 596 to 599: "Interventions of this kind are called modified treatment policies, and @sec-adherence-shift works through them in detail. The idea to carry forward is that if the static intervention $\text{do}(A=1)$ (treat everyone) creates positivity problems, a modified treatment policy may not." Drop "stochastic" at 106 and 610, and use the 611 cell from option a. The example question at 594 would then also need to describe a shift of the treatment itself, not of its probability.
- c. Leave as is.
Recommend: a, because it is the only option that agrees with the definitions the reader meets in the next chapter (03-07 lines 386 and 414).


**Resolved: "One treatment direction" in the third ESS guide** (line 680)

Issue: Already resolved. Line 680 now reads "which often means that one arm has poor support and the other does not", and line 682 names the arms.


### 71. Structural branch in the answer to Question 2 (lines 821 to 824)

**Applied 14 December 2026: option a.**

Issue: The question says the patients with scores below 0.02 are treated patients, so treatment cannot be impossible for them, yet the answer asks whether treatment "is impossible or merely rare" and gives a structural branch.
- a. Remove the branch. Replace lines 821 to 824 with: "Start by investigating *who* those 5% are. Check which covariate patterns produce near-zero propensity scores. These patients were treated, so treatment is possible for patients like them, and the violation is practical, not structural. Then consider three responses."
- b. Keep the branch and change the question so it can apply (line 815): "but 5% of patients have scores below 0.02".
- c. Leave as is.
Recommend: a, because it keeps the question and corrects the one step in the answer that the question rules out.


### 72. Pooled effective sample size in Question 3 (line 837)

**Applied 14 December 2026: option a.**

Issue: "Your effective sample size is 900 out of 1,000 actual patients" is a single pooled ESS, and lines 648 and 671 tell the reader to compute the ESS within each arm and not to rely on a pooled value.
- a. State it per arm: "**Question 3.** In each arm, the effective sample size is about 90% of the number of patients. Does this mean positivity holds?"
- b. Leave as is.
Recommend: a, because the answer's argument (a stratum with no treated patients adds no large weight) holds unchanged for per-arm values.


### 73. Second analogy for positivity (line 96)

**Applied 14 December 2026: option a.**

Issue: The menu analogy makes the same point as the telephone-survey analogy at lines 65 to 67, and it leaves out the covariate strata that the definition at lines 61 to 63 turns on.
- a. Delete the paragraph at line 96.
- b. Keep the menu paragraph and delete the telephone-survey clause at lines 65 to 67, ending that sentence at "who would never have received it."
- c. Leave as is.
Recommend: a, because the first analogy already covers the point and sits next to the definition.


### 74. Number of checklist flags the cohort trips (lines 340 to 342)

**Applied 14 December 2026: option a.**

Issue: The checklist at line 340 flags a maximum stabilized weight "in the tens or hundreds". The frozen output of `data_support_report()` gives `max_stab_weight` 17.1, with 75.8% of scores below 0.05, a treated-arm ESS of 13.7 against 70 treated, and an age SMD of 0.237 after weighting. So the cohort trips four flags, and line 342 says three and omits the weight.
- a. Count four and add the weight with inline R (the report is not stored, so the call is repeated): "This cohort trips four of those flags at once. A large share of patients have an estimated propensity below 0.05, the largest stabilized weight is `r data_support_report(dat$A, dat$ps_hat, dat[, c("age", "severity")])$max_stab_weight`, the treated arm's effective sample size is a small fraction of the number of patients actually treated, and the imbalance in age shrinks under weighting without going away."
- b. Keep three flags and raise the threshold at line 340 so 17.1 does not trip it: "When the maximum stabilized weight is in the hundreds". This changes the guidance.
- c. Leave as is.
Recommend: a, because the text is wrong against its own output and the guidance should not move to fit one cohort.


### 75. What the empty stratum shows about the simulation's design (lines 217 to 218)

**Applied 14 December 2026: option c.**

Issue: The pass changed this sentence because the original was wrong against the code. The extra penalty at line 183 applies to patients over 75 with `severity == 1`; the empty cell is the 66 to 75 high-severity stratum (0 of 197 in the frozen table), and the over-75 high-severity stratum has 1 treated of 81.
- a. Keep the new wording: "We built the simulation so that older patients with severe disease are almost never treated, and in this sample that design shows most plainly in the stratum with no treated patient."
- b. Restore the original: "That empty cell is the positivity problem the simulation was built to contain, and the rest of this section asks how much of it each diagnostic recovers." This contradicts the code.
- c. Say what the code does: "The simulation makes treatment rarer with age and with severe disease, and rarer still for patients over 75 with severe disease. Which sparse stratum ends up with no treated patient depends on the draw, and in this sample it is the 66 to 75 high-severity stratum. The rest of this section asks how much of that sparse region each diagnostic recovers."
Recommend: c, because the stratum the code penalizes most is not the empty one, and option a still suggests it is.


### 76. How to read the propensity score quantile table (line 279)

**Applied 14 December 2026: option a.**

Issue: "If the lowest scores among the treated sit near 0, treated patients are nearly absent from that region" does not follow, since a treated minimum near 0 means a treated patient is there (frozen table: treated minimum 0.002, untreated minimum 0.0004). The paragraph also points only to the minimum and 5th-percentile columns and then reasons from the maximum.
- a. Rewrite the reading rule and keep the conclusion: "Compare the two rows column by column. At the low end (the minimum and 5th-percentile columns), untreated scores that reach well below the lowest treated scores mark patients with almost no treated counterparts. At the high end (the 95th-percentile and maximum columns), treated scores that reach well above the highest untreated scores mark patients with almost no untreated counterparts. Here both arms reach down close to zero and neither reaches anywhere near 1, which is the numerical signature of a cohort in which treatment is rare throughout."
- b. Fix only the column pointer: "Read the table down the minimum and 5th-percentile columns, and then the maximum column." Leave the rest.
- c. Leave as is.
Recommend: a, because the current rule gives the wrong signal and a reader who knows the field will stop at it.


### 77. "A single ESS pooled over both arms would not show this" (line 671)

**Applied 14 December 2026: option a.**

Issue: The sentence says a pooled ESS would not show the loss in the treated arm, and the next sentence says the pooled ESS is low with unstabilized weights, which does show it.
- a. "A single ESS pooled over both arms is not a dependable way to see this, because the pooled ESS depends on how the weights are scaled."
- b. Restore the original order, which made the point without the contradiction: "A single ESS pooled over both arms depends on how the weights are scaled. With unstabilized weights, the few very large treated weights pull the pooled number down. With stabilized weights, the many untreated weights near 1 hold it up. The two pooled numbers can be far apart, so neither is a dependable summary of the treated arm, where the `r sum(dat$A == 1)` treated patients count as only `r round(ess_treated, 1)` equally weighted patients."
- c. Leave as is.
Recommend: a, because one changed clause removes the contradiction.


## 03-07-longitudinal-td-confounding.qmd


### 78. Whether the two-period example treats ART or adherence (lines 43, 66, 76 to 85, 107, 127, 394)

**Applied 14 December 2026: option a.**

Issue: In the two-period example the prose (43, 66, 107), the figure labels ("ART\nyear 1") and the printed output ("sustained ART") say the treatment is ART, while the code comments in chunk `feedback-simulation` (76, 78, 82 to 83) and line 394 ("always adhere against never adhere") say adherence. From line 113 on the treatment is adherence to ART (table at 121, @fig-hiv-feedback). Line 43 also has "adherence support" and "more aggressive intervention". In the chapter, "adherence" occurs 27 times and "ART" 21.
- a. The two-period example is about receiving ART, and the cohort from line 109 on is about adherence. Change the comments to "# ART in year 1", "# ART in year 2: low CD4 prompts treatment", and "# The quantity we want is the TOTAL effect of sustained ART on the risk scale: failure risk if everyone received ART in both years (A1 = A2 = 1) minus if no one did (A1 = A2 = 0)." At 43: "weighs it against side-effect tolerance before deciding whether to continue or modify therapy" and "because low CD4 prompts treatment". At 127: "As ART does in the two-period example, adherence to ART at visit $t-1$ improves CD4 at visit $t$." At 394: "used a different contrast, ART in both years against ART in neither, and not the contrast with the observed pattern."
- b. Adherence throughout. Change the prose at 43, 66, 68 and 107, the labels in `fig-hiv-feedback-intro` ("ART adherence\nyear 1", "ART adherence\nyear 2"), and the three `cat()` strings, which changes printed output.
- c. Leave as is.
Recommend: a, because the prose, figure and printed output of the example already say ART, so only code comments and three sentences change. Only you know which you meant.


### 79. "A longer follow-up" between a two-year example and a 9-month question (line 111)

**Applied 14 December 2026: option a.**

Issue: The two-period example runs two years (line 43) and the question at line 113 is about 9 months, so "repeats at every visit of a longer follow-up" has the comparison backwards.
- a. "The two-period structure in @fig-hiv-feedback-intro repeats at every visit when follow-up has more visits, and the clinical question we are working toward is about such a follow-up:"
- b. Drop the comparison: "The two-period structure in @fig-hiv-feedback-intro repeats at every visit, and the clinical question we are working toward has several visits:"
- c. Leave as is.
Recommend: a, because what grows is the number of visits, not the calendar time.


### 80. "Time-Dependent" in the title, "time-varying" in the text (line 6)

**Applied 14 December 2026: option a.** The link text for this chapter in the index table was changed to match.

Issue: The title is the chapter's only use of "time-dependent"; the text uses "time-varying" 17 times. The H1 has the explicit label `{#sec-longitudinal-confounding}`, so changing it breaks no link. Book-wide, "time-dependent" appears once each in index.qmd, 01-04, 03-03b (a code comment) and 04-03 (a heading).
- a. Retitle: "# Longitudinal Causal Inference and Time-Varying Confounding {#sec-longitudinal-confounding}".
- b. Keep the title and give both names once at line 111: "CD4 count is the canonical time-varying (also called time-dependent) confounder in the HIV literature".
- c. Leave as is.
Recommend: a, because the label keeps every cross-reference working and the reader then meets one term.


### 81. Visit index of the CD4 node in @fig-hiv-feedback (lines 135, 146 to 147)

**Applied 14 December 2026: option a.**

Issue: The figure code labels A1 "ART adherence\nvisit 1" and L1 "CD4 count\nvisit 1" with the arrow A1 to L1, so CD4 at visit 1 follows adherence at visit 1. The table at lines 120 to 121 and line 125 say CD4 is measured before adherence within a visit, and the formulas index the covariate after $A_{t-1}$ as $L_t$. The pass added a sentence at 135 mapping $A_1$, $L_1$, $A_2$ to $A_{t-1}$, $L_t$, $A_t$. The next two chapters also order the variables $A_1$, $L_1$, $A_2$ (03-09 line 45, 03-09b line 39).
- a. Keep the mapping sentence and relabel the node in the chunk so it no longer says "visit 1": `L1 = "CD4 count\nafter visit 1"`.
- b. Keep the mapping sentence and leave the figure.
- c. Rename the node $L_2$ ("CD4 count\nvisit 2") in this figure, the three step figures and the prose of lines 162 to 372. This matches the table but departs from 03-09 and 03-09b.
Recommend: a, because one label removes the conflict with the table and keeps the notation the next two chapters use.


### 82. "Covariate-adjusted regression" in a heading whose text no longer mentions it (lines 374 to 376)

**Applied 14 December 2026: option a.**

Issue: The heading reads "What about GEE, mixed models, or covariate-adjusted regression?" and the pass removed covariate-adjusted regression from the sentence under it. The heading has no `{#sec-}` label; nothing in the book links to its anchor.
- a. Put it back in the sentence: "GEE, mixed models, and other covariate-adjusted regressions all condition on time-varying covariates in the same way, so none of them escapes the treatment-confounder feedback problem."
- b. Shorten the heading to "### What about GEE or mixed models?" (changes the anchor; no link uses it).
- c. Leave as is.
Recommend: a, because it restores your original scope and leaves the heading alone, as the project style asks.


### 83. "A choice", "the dilemma", "the treatment-confounder feedback problem" (lines 160, 354, 372, 376)

**Applied 14 December 2026: option a.**

Issue: The forced choice between adjusting for $L_t$ and omitting it is "neither choice" at 160, "the dilemma" at 354 and 372 (and in the figure legend at 345), and "the treatment-confounder feedback problem" at 376 and 459. "Dilemma" is used before anything is called one.
- a. Name it where it is introduced, line 160: "Whether you fit a logistic, Cox, or GEE model, you face a dilemma: you have to either adjust for $L_t$ or leave it out, and neither choice gives the right answer." Leave 354, 372 and 376.
- b. Remove "dilemma" from the prose: at 354 "Remove either arrow of that loop and the problem disappears", at 372 "avoid the problem".
- c. Leave as is.
Recommend: a, because it gives "the dilemma" an antecedent and "treatment-confounder feedback" is already defined in bold at line 135.


### 84. "All three assumptions are harder to satisfy" (line 414)

**Applied 14 December 2026: option a.**

Issue: The paragraph gives a reason for exchangeability and positivity and none for consistency. "Not only for one baseline covariate pattern" also understates point-treatment positivity, which @eq-positivity in 03-02 requires at every covariate value.
- a. Claim two: "[Sequential exchangeability](glossary.qmd) and sequential positivity are harder to satisfy than their point-treatment versions. Exchangeability must hold at every visit, and positivity must hold at every visit for every covariate history, where the point-treatment version has to hold once for every baseline covariate pattern."
- b. Keep three and add the missing reason: "All three assumptions are harder to satisfy in the longitudinal setting than in the point-treatment setting. Consistency requires a well-defined treatment at every visit, [sequential exchangeability](glossary.qmd) must hold at every visit, and positivity must hold at every visit for every covariate history, where the point-treatment version has to hold once for every baseline covariate pattern."
- c. Leave as is.
Recommend: a, because it claims only what the paragraph supports; choose b if you want the claim about consistency.


### 85. Which part of the g-computation formula does what (line 424)

**Applied 14 December 2026: option a.**

Issue: The formula at 421 has three pieces (the product term, the inner $E[Y \mid \cdot]$, the outer $E_W$). The text credits "the outer expectation" with giving "the outcome under those trajectories", which the inner expectation does, and never mentions the inner one.
- a. "The product term generates the interventional distribution of covariate trajectories, meaning what CD4 counts would look like under regime $\bar{a}$. The inner expectation gives the mean outcome under each of those trajectories. The sum averages it over the trajectories, and the outer expectation averages the result over the baseline covariates $W$."
- b. Leave as is.
Recommend: a, because the current sentence misassigns a piece of the formula the reader is looking at.


### 86. Two names for the two terms of the estimand (line 394)

**Applied 14 December 2026: option a.**

Issue: $E[Y(\bar{1})]$ is called "the virologic failure probability" and $E[Y]$ "the mean outcome", although $Y$ is binary (line 123) and both are probabilities of failure.
- a. "where $E[Y(\bar{1})]$ is the probability of virologic failure if everyone had maintained high adherence at every visit, and $E[Y]$ is the probability of virologic failure under the adherence patterns actually observed."
- b. Leave as is.
Recommend: a, because the two terms differ only in the regime and the wording should show that.


### 87. "In both cases it helps to ask what each method would converge to" (line 378)

**Applied 14 December 2026: option c.**

Issue: The pass replaced "Either way" with "In both cases", and the paragraph gives no clear pair of cases (the two conditions just stated, or adjusting versus omitting).
- a. Keep the new wording: "In both cases it helps to ask what each method would converge to with unlimited data, because methods that converge to different answers are estimating different things."
- b. Restore the original: "Either way, asking what each method would converge to with unlimited data is a useful habit. If the answers differ, the methods are estimating different things."
- c. Drop the reference to cases: "Whichever regression you are considering, ask what it would converge to with unlimited data, because methods that converge to different answers are estimating different things."
Recommend: c, because the advice applies to every regression in the section and needs no antecedent.


### 88. "Would otherwise have taken" for the natural value of treatment (line 438)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The pass changed "actually received" to "would otherwise have taken". The new wording matches line 450 (yours at HEAD: "whatever each patient would have taken"), line 414 (also changed by the pass), and 03-03b line 342 ("each patient's own natural value of adherence").
- a. Keep the new wording: "Modified treatment policies ease the positivity problem by asking a different question, about an intervention that keeps each patient's treatment close to the treatment that patient would otherwise have taken."
- b. Restore the original: "LMTP eases the problem from a different direction, by changing the question to shifts that stay close to the treatment patients actually received."
- c. Name the quantity: "Modified treatment policies ease the positivity problem by asking a different question: what would happen under an intervention that keeps each patient's treatment close to its natural value, the treatment that patient would otherwise have taken?"
Recommend: a, because it is the quantity the other passages and @sec-adherence-shift define; only you can confirm that it is what you meant.


## 03-09b-ltmle-by-hand.qmd


### 89. "Step 2a" and "Step 2b" with no Step 1 (lines 109, 121)

**Applied 14 December 2026: option a.**

Issue: The chapter is organized as Phase A, B, C, and inside Phase B the two subheadings are "Step 2a: model the final outcome" and "Step 2b: earlier time points"; there is no Step 1. Neither heading has a `{#sec-}` label and nothing in the book links to their anchors. The project style also bars numbers in headings.
- a. Drop the step labels: "### Model the final outcome" and "### Earlier time points".
- b. Leave as is.
Recommend: a, because the labels refer to a numbering the chapter does not have and no link depends on them.


### 90. Which model has the $A_1 \times A_2$ interaction (line 218)

**Applied 14 December 2026: option a.**

Issue: The sentence says each estimator's models have "main terms only except for an $A_1 \times A_2$ interaction in the final outcome model, which here is correctly specified for $Y$". In the code, only `Q2_mod` (line 116) has `A1:A2`; the naive model (line 221) is `Y ~ A1 + A2 + L1 + W` with no interaction. The data-generating process (line 60) has main effects only, so both models are correctly specified for $Y$ given $(A_1, A_2, L_1, W)$.
- a. "Each estimator fits the models it needs as logistic regressions with main terms only, with one exception: the time-2 outcome regression of g-computation and L-TMLE (`Q2_mod`) adds an $A_1 \times A_2$ interaction. The naive regression has no interaction. Both are correctly specified for $Y$, because the data-generating process has main effects only."
- b. Change only the ambiguous phrase: replace "in the final outcome model" with "in the time-2 outcome regression of g-computation and L-TMLE".
- c. Leave as is.
Recommend: a, because it matches the code and tells the reader that the naive regression is biased although its model for $Y$ is correct, which is the point of the comparison.


### 91. Names for the backwards procedure (lines 12, 123, 132, 218, 341)

**Applied 14 December 2026: option a.**

Issue: The procedure is "backwards sequential regression" (12, 341), "backwards, sequential-regression construction" (123), "the backwards pass" (132) and "the backwards construction" (218); the Phase B heading says "sequential outcome regression (backwards)". 03-07 line 424 calls it iterated conditional expectations.
- a. Use "backwards sequential regression" at 132 and 218: "That tells us the backwards sequential regression is coded correctly." and "How much does the backwards sequential regression matter?"
- b. As a, and give the other standard name once at 123: "This backwards sequential regression, also called iterated conditional expectations, is due to @bang2005doubly."
- c. Leave as is.
Recommend: a, because it is the name in the learning objectives and two substitutions settle it.


### 92. Names for the regime (lines 65, 96 to 104, 141, 159)

**Applied 14 December 2026: option a.**

Issue: The one regime in the chapter is "the regime" (10 times), "always adhere" (4 times, in quotation marks, never introduced), "the target regime" (101) and "the full regime" (141).
- a. Introduce the name at line 65 and drop the two variants. Add after the first sentence of 65: "We call this regime "always adhere"." At 101: "*under the regime*". At 141: "the inverse cumulative probability of following the regime at both visits".
- b. Leave as is.
Recommend: a, because "target" and "full" suggest there is more than one regime.


### 93. Four consecutive paragraphs built on "so" (lines 163 to 196)

**Applied 14 December 2026: option a.**

Issue: The paragraphs at 163, 167, 188 and 196 each turn on "[premise], so [consequence]".
- a. Vary two of them. Line 167: "The time-2 update changed the predicted risks under the regime. We therefore refit the time-1 regression on those updated predictions and then fluctuate it along the time-1 clever covariate, the inverse probability of adhering at visit 1." Line 188: "With both time points targeted, the average of the updated time-1 predictions over the sample is the estimate of the risk had every patient adhered at both visits."
- b. Leave as is.
Recommend: a, because the content is unchanged and the repetition is noticeable when the four fall on one screen.


## 03-03b-adherence-shift-methods.qmd


### 94. Diagram and code comment against the data-generating code (lines 93 to 114, 130 to 131)

**Applied 14 December 2026: option a.**

Issue: The code is right and the diagram is off. In `simulate_adherence_data()` adherence depends on the previous block's health (`alphaL * L[, t - 1]`, line 187) and has no health term in block 1; health depends on its own previous value (`betaLag`, line 180); baseline severity enters adherence (`alphaW`) and failure (`gammaW`). The source code in `external docs/adherence simulation/R/sim_v4_dgp.R` (lines 30 and 142) also uses $L_{t-1}$, and the prose at line 227 says the same. The diagram instead draws L1 to PDC1, L2 to PDC2 and L3 to PDC3, and has no L1 to L2 or L2 to L3 arrow. The code comment at 130 to 131 implies A0 affects $L_t$ and that $L_t$ affects $PDC_t$; the code does neither.
- a. Redraw to match the code. In the mermaid chunk delete `L1 --> P1`, `L2 --> P2`, `L3 --> P3` and add `L1 --> P2`, `L2 --> P3`, `L1 --> L2`, `L2 --> L3`. In the caption replace the sentence on health with: "Health status L in each block affects failure in that block and adherence in the next (the arrows L1 to PDC2 and L2 to PDC3), and is itself moved by prior adherence (the feedback arrows PDC1 to L2 and PDC2 to L3). This is treatment-confounder feedback. Baseline severity also affects adherence and failure directly, and those arrows are left out to keep the diagram readable." Replace the comment with: "# Causal structure:  W0 -> A0;  W0, L_{t-1}, PDC_{t-1} -> L_t;  A0, W0, L_{t-1} -> PDC_t;  A0, W0, L_t, PDC_t -> Y_t," and "# with feedback  PDC_{t-1} -> L_t -> PDC_{t+1}  (time-varying confounding)."
- b. Keep the diagram and say in the caption that it is simplified: "The diagram is a simplification: in the simulation, health in one block affects adherence in the next block, and health persists from block to block." Fix the comment as in a.
- c. Change the code so that adherence depends on same-block health. This changes the simulated data and every result in the chapter, and departs from the source code.
Recommend: a, because the figure is the reader's map of the simulation, and the change is confined to the arrows into adherence and between the health nodes.


### 95. Caption: which drug lowers adherence, and the sentence on forgiveness (line 93)

**Applied 14 December 2026: option a.**

Issue: "The drug A0 also lowers adherence" does not say which drug; in the code `alphaA <- -0.35` applies when `A0 = 1`, which is Drug A (line 166). "Is not a drawable edge but a feature of the structural failure model" is hard to parse.
- a. Replace the two sentences with: "Drug A (A0 = 1) lowers adherence at every block (the arrows A0 to PDC1, PDC2, and PDC3). Forgiveness is the drug's modification of the effect of adherence on failure. A diagram of this kind has no arrow for effect modification, so forgiveness appears only in the failure model, as the drug-by-adherence interaction."
- b. Fix only the drug: "Drug A (A0 = 1) also lowers adherence at every block".
- c. Leave as is.
Recommend: a, because both sentences stop a reader and the caption is where the figure's one missing element is explained.


### 96. Name and citation for the source methods study (line 37; 13 uses of "the study")

**Applied 14 December 2026: option b.**

Issue: Line 37 introduces "a methods study of adherence and forgiveness, called "the study" below" with no citation, and by line 123 "the study" reads as this chapter's own simulation. `book.bib` has no entry for it (no key matches "forgiv"). The code comment at line 132 points to `functions/dgp.R`, a file that is not in the book.
- a. Rename and cite. Line 37: "The simulation reproduces the data-generating process of a methods study of adherence and forgiveness [needs a Zotero entry], called "the source study" below." Change "the study" to "the source study" at 123, 125 (three times), 231, 379, 383, 430, 432 and 495, and in the comments at 136, 143, 396 and 397. Line 132: "# Parameters and equations follow the source study's data-generating code at its defaults."
- b. If the study is not yet published, rename as in a and say so in place of a citation: "a methods study of adherence and forgiveness that is not yet published, called "the source study" below".
- c. Leave as is.
Recommend: a, because a reader cannot tell which study is meant; choose b if there is nothing to cite yet, which only you know.


### 97. Names for the feasible shift (lines 342, 428, 471, 478, 526, 566, 573, 579)

**Applied 14 December 2026: option a.**

Issue: One intervention is "feasible shift" (7 times; bolded and defined at 342), "capped additive shift" (heading at 428, and 526), "the capped 5 percentage point regime" (471, 478), "the capped 5 percentage point shift" (573) and "the LMTP shift" (566).
- a. Use "feasible shift" in the prose. 471: "the contrast compares the feasible shift against the natural course." 478: "between the feasible shift and the natural course". 526: "Like the feasible shift, this rule". 566: "The feasible shift estimates something other than a point on the curve". 573: "The feasible shift of 5 percentage points answers a question a program could act on". Leave the heading at 428, which describes the rule's form.
- b. Leave as is.
Recommend: a, because "feasible shift" is the term the chapter defines and the others read as different interventions.


### 98. When the cap applies (lines 430, 446, 469, 478)

**Applied 14 December 2026: option a.**

Issue: The code shifts a patient when the shifted value is at or below the cap (`sh <= cap`, line 446). Lines 430 and 478 say "at or below", which is right. Line 469 says the rule "shifts only patients who stay strictly below the cap", which is wrong. Line 478 also says "Patients already above the cap keep their observed PDC", but with `delta = 0.05` and `cap = 0.95` a patient at 0.92 is below the cap and is not shifted.
- a. Correct both. 469: "The capped rule shifts only patients whose shifted value stays at or below the cap and leaves the rest at their observed value, so no mass piles up at the boundary and the density ratio stays finite." 478: "Patients whose shifted PDC would exceed the cap keep their observed PDC, and everything else follows its natural course."
- b. Correct only 469.
- c. Leave as is.
Recommend: a, because both sentences describe the rule differently from the code the reader has just seen.


### 99. What "the forgiveness estimand" is (lines 253, 493, 522, 564)

**Applied 14 December 2026: option a.**

Issue: Line 253 says "Forgiveness is an **intervention-based estimand**" and describes the within-drug risk under a set adherence level. The heading at 493 and line 522 call the cross-regimen risk difference "the forgiveness estimand". Line 564 says the curve $r_d(a)$ is "not a comparison across drugs". The heading at 493 has no label and nothing links to its anchor.
- a. Name the two quantities apart. 253: "The forgiveness curve is an **intervention-based estimand**, not a within-stratum association." 522: "This cross-regimen risk difference is the study's measure of how the two drugs differ in forgiveness." Heading at 493: "### Cross-regimen risk difference".
- b. Keep the cross-regimen risk difference as the forgiveness estimand and change 253: "Forgiveness is defined by interventions on adherence, not by a within-stratum association."
- c. Leave as is.
Recommend: a, because the chapter already has a name for each quantity (the curve within a drug, the contrast between drugs) and the reader then never has to choose which one "the estimand" is.


### 100. Deleted sentence: "name the estimand before choosing the adjustment" (line 257)

**Applied 14 December 2026: option c.**

Issue: The pass deleted the paragraph's last sentence, "The practical lesson is to name the estimand before choosing the adjustment.", as a closing line the paragraph does not argue for.
- a. Keep it deleted. The paragraph now ends "and still removes the confounding by health."
- b. Restore it as it was.
- c. Restore it tied to the paragraph: "The practical lesson is to choose the estimand, here the risk under an intervention on adherence, before choosing what to adjust for."
Recommend: c, because it keeps your advice and says what it means in this example.


### 101. Fourth statement that the curve is well estimated only away from the extremes (line 568)

**Applied 14 December 2026: option a.**

Issue: Line 568 repeats what lines 340, 374 and 426 say, and line 579 then tells the reader to report the support counts.
- a. Delete the paragraph at 568.
- b. Keep 568 and delete the second sentence of 426 ("Its weakness, shown by the support counts above, is that the ends of the curve rest on little data.").
- c. Leave as is.
Recommend: a, because the point has been made three times by then.


### 102. "This section estimates those risks" (line 589)

**Applied 14 December 2026: option a.**

Issue: @sec-estimand-switching gives true risks under five strategies (treatment policy, hypothetical, while on treatment, composite, principal stratum; 01-03 lines 366 to 371). This section fits four with `lmtp` (sustained use, halved switching, while on treatment, composite), estimates the principal stratum by weighting, and uses treatment policy only as a true reference value at line 779. Halved switching is not one of the five.
- a. "This section estimates four of them (sustained use, while on treatment, composite, and principal stratum) and one more, the risk when the switching probability is halved. The treatment-policy risk is not estimated here, and its true value appears below for reference."
- b. "This section estimates most of them."
- c. Leave as is.
Recommend: a, because the reader can then match the section's tables to the five strategies.


### 103. Bolded term "regimen forgiveness" against the definition "A drug is forgiving" (line 35)

**Applied 14 December 2026: option a.**

Issue: The bolded term appears once in the chapter; the definition and the rest of the chapter say a drug is forgiving and speak of "forgiveness".
- a. "The central concept is **forgiveness**. A drug is forgiving if its patients can miss some doses without a large increase in the risk of virologic failure."
- b. Keep the bolded term and match the definition to it: "The central concept is **regimen forgiveness**. A regimen is forgiving if its patients can miss some doses without a large increase in the risk of virologic failure."
- c. Leave as is.
Recommend: a, because "forgiveness" alone is what the chapter title and every later use say.


### 104. "Virologic control" has no node in the figure (line 89)

**Applied 14 December 2026: option a.**

Issue: The loop is described as adherence to virologic control to health, but in the figure and the code adherence acts on health directly (`betaP`, line 181), and virologic control appears nowhere else in the chapter.
- a. "Worse health lowers adherence through side effects and complications. Lower adherence worsens virologic control and with it health, and health shapes adherence in the next block."
- b. Drop the intermediate step: "Worse health lowers adherence through side effects and complications, lower adherence worsens health, and health shapes adherence in the next block."
- c. Leave as is.
Recommend: a, because it keeps the clinical mechanism and makes clear that the figure's arrow from adherence to health includes it.


### 105. "Arm" in the paragraph after the cross-regimen code (line 522)

**Applied 14 December 2026: option a.**

Issue: "Swap the arm's adherence rule" does not say which arm; `fit_joint_arm()` is called once for each drug and the rule sits inside it. "Within a single arm" is also inaccurate: `fit_shift` and `fit_natural` (lines 459 to 466) are fit on the whole cohort `dat` with `A0` as a baseline covariate.
- a. "In the whole cohort, the contrast of the shift against natural adherence does the opposite. It leaves the drug as observed and changes the adherence rule" and, for the last sentence, "For a static-regime risk difference, replace the adherence rule inside `fit_joint_arm()` with `make_static_pdc_shift(value)` on the PDC nodes and keep `mtp = TRUE`. Both drug arms then use the static rule."
- b. Fix only the last sentence as in a.
- c. Leave as is.
Recommend: a, because both uses of "arm" disagree with the code above them.


### 106. "Differ only in the outcome columns, the treatment columns and the shift" (line 733)

**Applied 14 December 2026: option a.**

Issue: In chunk `switch-sdr` (lines 740 to 745) the halved-switching fit also passes `mtp = TRUE` and the while-on-treatment fit also passes `compete`, so "only" is not correct. The same paragraph describes `compete` two sentences later.
- a. "The four fits below differ in the outcome columns, the treatment columns and the shift. Two take one further argument: the halved-switching fit sets `mtp = TRUE`, and the while-on-treatment fit passes the switch columns to `compete`."
- b. Drop "only": "The four fits below differ in the outcome columns, the treatment columns and the shift."
- c. Leave as is.
Recommend: a, because it tells the reader which arguments to look for in the chunk.


## 03-05-advanced-diagnostics.qmd


### 107. Effective sample size: text says per arm, chunk computes it pooled (line 200; chunk `ess-computation`, lines 204 to 210)

**Applied 14 December 2026: option a.**

Issue: Line 200 says "Compute it within each treatment arm", and the chunk computes one pooled value, `ess <- sum(dat$w)^2 / sum(dat$w^2)`, from unstabilized weights (frozen output: 1656 of 2000). Verified in the source; the numeric `ess` is used nowhere else before line 1692 redefines `ess` as a function, and `dat$w` is used nowhere else.
- a. Change the chunk to compute it by arm and change line 212 to match. Chunk body: `dat$w <- ifelse(dat$A == 1, 1/dat$ps, 1/(1 - dat$ps))`, `ess_by_arm <- tapply(dat$w, dat$A, function(w) sum(w)^2 / sum(w^2))`, `data.frame(arm = c("Untreated", "Treated"), n = as.vector(table(dat$A)), effective_n = round(as.vector(ess_by_arm), 0))`. Line 212: "Compare the two columns within each arm. The gap between them is the precision the weight variability has cost in that arm, expressed in observations."
- b. Keep the chunk and add after line 202: "For brevity the chunk computes the pooled version. @sec-running-example-diagnostics computes it within each arm."
- c. Leave as is.
Recommend: a, because the chunk then does what the sentence above it tells the reader to do (needs a re-render of this chapter).


### 108. Code comment names the wrong ratio (line 273)

**Applied 14 December 2026: option a.**

Issue: The comment says "Ratio of max IC to mean IC", and the code on line 274 computes `max(abs(IC)) / sd(IC)` and prints it as "Max/SD ratio". Verified in the source. The mean of the IC is near zero for TMLE, so the code is the sensible version. The chunk is `eval: false`.
- a. Change the comment to `## Ratio of max |IC| to the SD of the IC - a large ratio signals instability`.
- b. Leave as is.
Recommend: a, because the comment contradicts the line under it.


### 109. "Influence curve" and "efficient influence function (EIF)" for one object (lines 12, 17, 251 and throughout)

**Applied 14 December 2026: option a.**

Issue: The chapter has "influence curve" 29 times (including code comments and printed labels), "influence function" 19 times (including "influence-function-based"), and "EIF" 38 times. Line 251 says the `tmle` package reports the EIF as the influence curve, but lines 12, 17 and 58 use "influence curve" before that.
- a. Tie the names at first use. Line 17: "Or the influence curve, another name for the estimated efficient influence function of @sec-doubly-robust-tmle, might carry a few extreme outliers that drive the entire point estimate." Leave the rest.
- b. Use "efficient influence function (EIF)" in all prose and keep "influence curve" only where the text names the package output `IC` (about 20 prose replacements, at lines 12, 17, 58, 1213 to 1221, 1264, 1374 to 1380, 1546, 1647, 1765).
- c. Leave as is.
Recommend: a, because one clause at first use removes the problem and the book uses both names elsewhere.


### 110. "Therefore ... all the major estimators" after "IPTW does not use it" (line 537)

**Applied 14 December 2026: option a.**

Issue: The paragraph says IPTW does not use the outcome regression, then concludes "Outcome regression diagnostics therefore matter in different ways for all the major estimators." Line 364 says parametric g-computation depends on the outcome regression alone.
- a. Replace the last sentence with "Outcome regression diagnostics therefore matter for TMLE, AIPW, and g-computation, and not for IPTW."
- b. Delete the last sentence.
- c. Leave as is.
Recommend: a, because it states what the paragraph has shown.


### 111. Residual means are zero by construction, and the text reads them as a diagnostic (line 626; chunk at lines 601 to 624)

**Applied 14 December 2026: option a.**

Issue: `Q_pred` comes from `glm(Y ~ A + W1 + W2, family = binomial)` fitted to the same data (line 586), so the mean residual in each arm is 0, as line 543 says. The frozen output prints "Treated: mean = 0" and "Control: mean = 0". Line 626 then says "The printed means show whether the mean residual differs between the arms."
- a. Keep the chunk and replace the first two sentences of line 626 with "The printed means are both zero here, and they have to be. The model was fitted to these data with treatment as a term, which forces the mean residual to zero in each arm. With cross-validated predictions, or an outcome model fitted another way, a difference between the arm means would bias the estimated contrast directly."
- b. Change the chunk to use cross-validated predictions so the means can differ (code change and re-render), and keep line 626.
- c. Leave as is.
Recommend: a, because it corrects the reading without changing code or output.


### 112. "Discrete Super Learner" used before it is glossed (lines 419 and 422)

**Applied 14 December 2026: option a.**

Issue: Line 419 uses the term and line 422 glosses it. The term is defined earlier in the reading order, in 02-04-superlearner.qmd line 73.
- a. Move the gloss to line 419: "the ensemble reduces to approximately the discrete Super Learner (the single best learner chosen by cross-validation)", and drop the parenthesis from line 422.
- b. Leave as is.
Recommend: a, because the gloss costs nothing where the term first appears.


### 113. Heading names a property L-TMLE lacks, and "therefore" has no premise (heading at line 1538; line 1542)

**Applied 14 December 2026: option a.**

Issue: The heading is "Sequential double robustness in L-TMLE" and line 1540 says standard L-TMLE does not have it. Line 1542 opens "Diagnostics for L-TMLE must therefore be applied at each time point", which follows from the backward targeting and not from the sentence before it. The heading has no `{#sec-...}` label, and nothing in the book links to `#sequential-double-robustness-in-l-tmle`.
- a. Keep the heading. Replace the first sentence of line 1542 with "Because the targeting runs backward through the time points, apply the L-TMLE diagnostics at each one."
- b. Option a, and rename the heading "Double robustness and time-point diagnostics in L-TMLE".
- c. Leave as is.
Recommend: a, because it fixes the logic and leaves the heading and its anchor alone.


### 114. Mean of the stabilized weights: which model has to be right (line 1514)

**Applied 14 December 2026: option a.**

Issue: The first sentence says the mean is about 1 "when both the numerator and the denominator models are correctly specified". The next sentence says the expected mean is 1 "whatever numerator model is used". Both are in the current text.
- a. "The mean of the stabilized weights across individuals should be approximately 1 when the denominator model is correctly specified and positivity holds. Departure from 1 points to the denominator model or to practical positivity violations, not to the numerator, because the expected mean is 1 whatever numerator model is used."
- b. Leave as is.
Recommend: a, because the second sentence is the correct one and the first should not ask for more.


### 115. Direction of |epsilon_t| across time points (line 1544)

**Applied 14 December 2026: option b.** Andrew asked for a recommendation; b makes no claim about direction.

Issue: The text says "increasing $|\epsilon_t|$ at later time points" reflects a growing prediction horizon. Line 1540 says the targeting works backward from the final time point, so the regression at the final time point has the shortest horizon and the first time point the longest. The direction contradicts the chapter's own description. Whether $|\epsilon_t|$ grows that way in practice could not be verified from the source.
- a. "A pattern of increasing $|\epsilon_t|$ toward the earlier time points suggests that the initial outcome regression is becoming less accurate as the prediction horizon grows, which is expected but should be monitored."
- b. State no direction: "A large $|\epsilon_t|$ at one time point means the initial outcome regression there needed a large correction. Compare the values across time points to see where the initial fit is weakest."
- c. Leave as is.
Recommend: a, because it keeps your explanation and makes the direction agree with the backward recursion. Choose b if you are not sure the pattern holds in practice.


### 116. Two references typed by hand in Sources (lines 1752 and 1754)

**Applied 14 December 2026: option a.** Both added to the Zotero collection from their DOIs; cited as @gruber2010 and @tchetgentchetgen2013.

Issue: "Gruber S, van der Laan MJ (2010). An application of collaborative targeted maximum likelihood estimation in causal inference and genomics" and "Tchetgen Tchetgen E (2014). The control outcome calibration approach" are typed. `book.bib` has neither. It has `@vanderlaan2010ctmle` (van der Laan and Gruber 2010, "Collaborative Double Robust Targeted Maximum Likelihood Estimation"), which is a different paper.
- a. Add both papers to the Zotero collection and cite them by key (each needs a Zotero entry).
- b. Replace line 1752 with "- @vanderlaan2010ctmle introduces collaborative TMLE." and delete line 1754 or add a Zotero entry for it.
- c. Delete both lines.
Recommend: a, because it keeps the two sources you chose. Option b needs no new entry for the first.


### 117. "Near-positivity violation" and "practical positivity violation" (lines 1141, 1264, 1376, 1514, 1644, 1655, 1765)

**Applied 14 December 2026: option a.** One of the six listed places already read "practical positivity violations" after decision 114.

Issue: "Near-positivity" appears 9 times (7 in prose, 2 in code comments at lines 1772 and 1776), "practical positivity violation" 6 times, and "practical violation" 4 times. @sec-positivity-overlap and the glossary define the practical violation.
- a. Use "practical positivity violation" in prose: replace "near-positivity violations" at lines 1264, 1376, 1514, 1644, 1655, and 1765, and open line 1141 with "A positivity stress test sets the treatment mechanism". Leave the two code comments.
- b. Option a, and change the two code comments as well.
- c. Leave as is.
Recommend: a, because it matches the term the positivity chapter and the glossary define.


### 118. Idioms in five sentences (lines 1070, 1151, 1159, 1303, 1311)

**Applied 14 December 2026: option a.**

Issue: "tell a different story", "independent read", "hold up against", "set beside", "run anticonservative", "The logic is plain", and "land in the same place" are idioms the tutorial register excludes. All are in the current text.
- a. Replace them. Line 1070: "and whether alternative estimation strategies would give a different answer." Line 1151: "The nonparametric bootstrap gives a second estimate of the estimator's variability, which you can compare with the influence-function-based variance estimate." Line 1159: "The bootstrap intervals themselves can be compared with the Wald-type interval." Line 1303: "can be too small in small samples". Line 1311: delete "The logic is plain:" and write "If TMLE, AIPW, IPTW, and g-computation all give similar estimates, the result is less likely to be an artifact of a particular estimation strategy."
- b. Leave as is.
Recommend: a, because each replacement says the same thing in plain words.


### 119. "Both estimators" for a quantity defined for AIPW only (line 882)

**Applied 14 December 2026: option a.**

Issue: "The mean at the plug-in shows how much bias correction both estimators are doing", but line 849 and the chunk define the mean at the plug-in for AIPW only. The paragraph also repeats lines 847 and 849.
- a. "The TMLE mean should be zero, and if it is not, suspect the targeting step. The AIPW mean at the plug-in is the size of the one-step correction. A large correction, moving the estimate well away from the initial plug-in value, signals that the initial outcome regression estimate was substantially biased along the EIF direction, and it is worth finding out why."
- b. Delete the paragraph, since lines 847 and 849 already say it.
- c. Leave as is.
Recommend: a, because the paragraph tells the reader how to read the chunk's output and only its second sentence is wrong.


### 120. "Targeting steps" for adding covariates in C-TMLE (line 1009)

**Applied 14 December 2026: option a.**

Issue: "the sequence of selected targeting steps, the cross-validated risk at each step" uses "step" for adding a covariate to the propensity score model. The rest of the section uses "targeting step" for the fluctuation update.
- a. "Its diagnostics include the order in which covariates entered the propensity score model, the cross-validated risk after each addition, and the comparison with standard TMLE."
- b. Leave as is.
Recommend: a, because it keeps "targeting step" for one thing.


### 121. History written as both $\bar{H}_t$ and $H_t$ (lines 1587 to 1595)

**Applied 14 December 2026: option a.**

Issue: Line 1395 defines $\bar{H}_t = (\bar{L}_t, \bar{A}_{t-1})$ and lines 1397, 1451 and the first formula in 1587 use it. The second formula in line 1587 and lines 1589, 1591 and 1595 write $H_t$.
- a. Write $\bar{H}_t$ in all six places (line 1587 second formula, line 1589 three times, lines 1591 and 1595).
- b. Leave as is.
Recommend: a, because the symbol without the bar is never defined.


### 122. Product from t = 0 to T against the code's T (line 1451; chunk at line 1563)

**Applied 14 December 2026: option a.**

Issue: The product over $t = 0, \ldots, T$ agrees with line 1391, which sets the time points as $t = 0, 1, \ldots, T$, so the math is consistent. The `ltmle` chunk (`eval: false`) writes `rep(1, T)`, which gives T values for T + 1 treatment nodes, and `T` is R's shorthand for `TRUE` unless the reader defines it.
- a. Leave the math. In the chunk, define `a_nodes <- grep("^A_", names(dat_wide), value = TRUE)` and write `abar = list(treatment = rep(1, length(a_nodes)), control = rep(0, length(a_nodes)))`.
- b. Leave both.
Recommend: a, because a reader who copies the chunk gets a regime of the wrong length.


### 123. "These methods" for one method (line 133)

**Applied 14 December 2026: option a.**

Issue: The sentence before names one method, proximal causal inference, and the next opens "These methods correct the bias only under an extra assumption".
- a. "The correction holds only under an extra assumption: the negative control variables must satisfy certain conditional independence relations with respect to the unmeasured confounder."
- b. Leave as is.
Recommend: a, because the plural has no referent.


### 124. "Buys little and is rarely worth it" (line 531)

**Applied 14 December 2026: option a.**

Issue: The two halves say one thing, and "buys little" is an idiom.
- a. "For very large samples, raising $V$ above 10 is rarely worth the added computation."
- b. Leave as is.
Recommend: a, because it says it once.


## 03-05b-sensitivity-analysis.qmd


### 125. E-value for the confidence limit is the smaller one, not the larger (line 41)

**Applied 14 December 2026: option a.**

Issue: The text says the E-value for the limit closest to the null "is a larger demand than moving the point estimate alone". The formula on line 38, $\text{RR} + \sqrt{\text{RR}(\text{RR} - 1)}$, increases with RR, and the limit closest to the null is nearer 1 than the point estimate, so its E-value is smaller. It is the strength needed to make the interval include the null. The text is wrong on this point.
- a. "The same formula applies to the confidence interval limit closest to the null. That second E-value says how strong a confounder would have to be to move the interval far enough to include the null. Because that limit is nearer the null than the point estimate, its E-value is the smaller of the two."
- b. Drop the comparison: "That second E-value says how strong a confounder would have to be to make the interval include the null."
Recommend: a, because it corrects the direction and tells the reader which number to expect to be smaller.


### 126. Three untestable assumptions where there are two (line 17)

**Applied 14 December 2026: option a.**

Issue: "Exchangeability is not testable. Neither is the absence of informative missingness, nor the claim that the measured covariates capture every common cause." The third item is exchangeability again.
- a. "Exchangeability, the claim that the measured covariates capture every common cause of treatment and outcome, is not testable. Neither is the absence of informative missingness."
- b. Leave as is.
Recommend: a, because the reader otherwise counts three assumptions.


### 127. Names for the bias parameters and the adjusted estimate (lines 47, 158, 187, 811, 928)

**Applied 14 December 2026: option a.**

Issue: The parameters are "bias parameters" (5 uses), "confounder parameters" (1, line 158), and "sensitivity parameters" (3, for $\gamma_A$ and $\gamma_Y$ in the bounding-factor section). The estimate is "bias-corrected" (7 uses, including the printed label at line 153 and the caption and plot label of `fig-bias-contour`) and "bias-adjusted" (6 uses: the "bias-adjusted bound" at lines 271, 275, 278, and three times at line 928 for quantitative bias analysis).
- a. Keep "bias-corrected estimate" for quantitative bias analysis and "bias-adjusted bound" for the bounding-factor surface. Change line 158 to "The bias parameters are unknown, so vary them over a plausible range" and change the three "bias-adjusted" at line 928 to "bias-corrected".
- b. Use "bias-adjusted" everywhere: change lines 47, 158, 187 and 811, and the printed label, caption and plot label at lines 153, 162 and 179 (code and chunk option, so a re-render).
- c. Leave as is.
Recommend: a, because two prose edits leave one name per object.


**Resolved: Scope of the "templates" note** (line 369)

Resolved: the note now reads "This chunk and the later chunks marked `eval: false` are templates to adapt", which no longer covers the library chunk that runs on `dat_sa`. (The `eval: false` chunk at lines 787 to 791 only sources the HAART loader and is not written against `dat`.)


### 128. Library tiers in the text against the code (line 415; chunk at lines 427 to 433)

**Applied 14 December 2026: option a.** The sentence before the addition now ends in a period where it had a colon.

Issue: The text describes (1) parametric only (GLM, penalized GLM), (2) add random forests and boosting, (3) add neural networks or highly adaptive lasso. The code has `lib_minimal <- c("SL.glm", "SL.mean")`, `lib_standard` adding `SL.glmnet`, `SL.earth`, `SL.ranger` (no boosting), and `lib_aggressive` adding only `SL.glm.interaction`, under the comment "many flexible learners". Verified in the source: text and code disagree.
- a. Keep the code and say what it runs. Add to line 419: "The three libraries in the chunk are smaller than the hierarchy above: `SL.glm` with `SL.mean`, then those plus `SL.glmnet`, `SL.earth`, and `SL.ranger`, then those plus `SL.glm.interaction`." Change the comment at line 431 to `# Library 3: Standard plus SL.glm.interaction`.
- b. Change the three libraries in the code to match the hierarchy in the text (a library design choice, a longer run, and a re-render with new numbers).
- c. Leave as is.
Recommend: a, because it removes the mismatch without changing any computed result.


### 129. Statistical and causal uncertainty defined twice (lines 49 to 56 and 461 to 463)

**Applied 14 December 2026: option a.** Added as its own short paragraph under the heading.

Issue: Lines 49 to 56 define the two kinds of uncertainty with a table, and lines 461 to 463 define them again 400 lines later as if new.
- a. Add a back-reference before line 461: "@sec-unmeasured-sensitivity named two kinds of uncertainty, statistical and causal. This section says what each one covers and how to report them separately."
- b. Delete the early passage (the sentence at line 49, the table, and line 56), and move "Every observational causal analysis should include at least one formal sensitivity analysis." to the end of line 47.
- c. Leave as is.
Recommend: a, because the early table is a useful preview and the later section is the one the learning objective points to.


### 130. "Root mean squared error" that the chunk does not record (line 584; chunk at lines 586 to 637)

**Applied 14 December 2026: option a.**

Issue: The text says the performance curve shows "bias, root mean squared error, and coverage". The chunk's `stress_results` has `min_ps`, `ess_ratio`, `bias`, and `coverage`, and no RMSE. Verified in the source. The chunk is `eval: false`.
- a. Change the text to "shows how bias and coverage degrade as the violations intensify".
- b. Add RMSE to the chunk (`rmse = NA_real_` in `stress_results`, and `stress_results$rmse[s_idx] <- round(sqrt(mean((ates - true_ate)^2)), 4)`), and end line 584 with "the bias, the root mean squared error, and the coverage at each".
- c. Leave as is.
Recommend: a, because it is the smaller change and the sentence then matches the chunk.


### 131. "Outcome model" for both the simulated truth and the estimator's fit (lines 487, 576, 578, 582)

**Applied 14 December 2026: option a.**

Issue: In the simulation section the simulated truth is "outcome-generating mechanism" (lines 475, 574), "outcome mechanism" (481, 485), and "outcome model" (487 twice, 576, 578, 582), and line 574 uses "outcome regression" for the estimator's fit.
- a. Use "outcome mechanism" for the simulated truth: line 487 "a family of outcome mechanisms" and "For each outcome mechanism in the family", line 576 "parameterize the outcome mechanism", line 578 "the likely complexity of the outcome mechanism", line 582 "while holding the outcome mechanism fixed". Keep "outcome regression" for the fit.
- b. Leave as is.
Recommend: a, because the section then has one name for what is simulated and one for what is fitted.


### 132. "You" and "the analyst" (lines 43, 47, 189, 313, 367, 413, 463, 487, 684, 771, 779, 944)

**Applied 14 December 2026: option a.**

Issue: "The analyst" appears 14 times (13 in prose, one in a code comment), and most of the chapter addresses the reader as "you".
- a. Change "the analyst" to "you" (and "the analyst's" to "your") in the prose lines listed, adjusting the verb, for example line 684 "When this happens, you face a choice" and line 771 "Report:".
- b. Change only the three lines the finding named (684, 771, 779).
- c. Leave as is.
Recommend: a, because the book's register is "you" and "we".


### 133. The symbol delta has three meanings (lines 369, 643, 702, 740)

**Applied 14 December 2026: option a.**

Issue: $\delta$ is the truncation or overlap threshold (lines 369, 702, 704, 732, 852, 914), the minimum detectable effect size (643), and the additive shift (740, with no gloss). The notation appendix does not define $\delta$.
- a. Keep $\delta$ for the threshold. At line 643 write the effect size as $\Delta$ ("$n = (z_{\alpha/2} + z_{\beta})^2 \sigma^2 / \Delta^2$" and "$\Delta$ is the minimum detectable effect size"). At line 740 add "where $\delta$ here is the size of the shift and not the truncation threshold".
- b. Add only the gloss at line 740.
- c. Leave as is.
Recommend: a, because the threshold is the meaning the chapter uses most and the other two then cannot be mistaken for it.


### 134. Cross-fitting and CV-TMLE, and the folds asked for twice (line 916)

**Applied 14 December 2026: option a.**

Issue: "Say how cross-fitting was handled: whether it was used and with how many folds" and "If CV-TMLE was used, report the number of outer folds" ask for the folds twice and read as one procedure under two names. The book treats them as two procedures (02-03-doubly-robust-tmle.qmd line 363).
- a. "Say whether cross-fitting or CV-TMLE was used, and with how many folds, or whether standard TMLE was applied. The `tmle` package, for example, cross-validates the initial outcome fit by default (`cvQinit = TRUE`) but fits the propensity score on the full data." Delete the last sentence.
- b. Leave as is.
Recommend: a, because it asks for each fact once.


### 135. "Unlikely to be due to chance, given that the identification assumptions hold" (line 56)

**Applied 14 December 2026: option a.**

Issue: Line 56 makes the chance statement conditional on the identification assumptions. Line 465 says the interval "says nothing about whether the statistical estimand equals the causal parameter", which puts those assumptions on the causal reading only. Line 465 is the correct one.
- a. "A confidence interval that excludes zero tells you the association is unlikely to be due to chance. It supports a causal conclusion only if the identification assumptions hold, and the interval says nothing about whether they do. That causal uncertainty is what sensitivity analysis examines. Every observational causal analysis should include at least one formal sensitivity analysis."
- b. Leave as is.
Recommend: a, because the two passages then agree.


### 136. "This is the E-value's bounding factor put to a different use" (line 271)

**Applied 14 December 2026: option a.**

Issue: "This" could be the formula or the procedure described before it.
- a. "This formula is the bounding factor behind the E-value (@sec-unmeasured-sensitivity). Where the E-value returns a single summary number, the bounding factor evaluated over a grid produces a full surface of worst-case bounds."
- b. Leave as is.
Recommend: a, because it names what "This" is.


### 137. "A narrower condition than it sounds" (line 253)

**Applied 14 December 2026: option a.**

Issue: The sentence does not say narrower than what. 03-15-missing-data-measurement-error.qmd line 68 states the same condition and says it "is narrower than most papers using complete-case analysis acknowledge".
- a. End the sentence at "in the analysis model." and add "That condition is narrower than most papers that use complete-case analysis acknowledge."
- b. Delete ", a narrower condition than it sounds".
- c. Leave as is.
Recommend: a, because it keeps your point and gives the comparison the missing-data chapter gives.


### 138. "The better move" with no comparison (line 12)

**Applied 14 December 2026: option a.**

Issue: "Changing the estimand is the better move when the data cannot support the question" does not say better than what.
- a. "Change the estimand when the data cannot support the question (thin overlap, say), not when a confounder is missing."
- b. Leave as is.
Recommend: a, because the instruction needs no comparison.


## 03-15-missing-data-measurement-error.qmd


### 139. Callout: what is repaired, what is predicted, and which bias (line 60)

**Applied 14 December 2026: option a.**

Issue: "A missingness indicator works poorly as a repair and well as a predictor" does not say what is repaired or predicted. In "Including them does not by itself remove the bias", "them" could go in any of three models and "the bias" has no antecedent. What you meant is yours to confirm.
- a. "Adding a missingness indicator to a model does not repair the missing value, but the indicator is a useful predictor. Whether a test was ordered, how many contacts a patient had in the window, and how long it had been since the last measurement all describe the clinician's assessment of the patient, which is otherwise unrecorded. Put those variables in the model for whether a value is recorded. Put them in the treatment and outcome models only if they were measured before time zero. Adding them to those models does not by itself remove the bias that informative missingness causes."
- b. Change only the last sentence: "Including them in the treatment and outcome models does not by itself remove the bias from informative missingness."
- c. Leave as is.
Recommend: a, because it is the most likely reading of both sentences.


### 140. Typed results beside inline R (lines 174, 217, 268)

**Applied 14 December 2026: option b.** This also settles decision 143, because the caption sentence is deleted.

Issue: "by about a quarter" (lines 174 and 268) is typed while the complete-case percentage in the same paragraph is inline R. The frozen table gives -0.0829 against a truth of -0.1092, which agrees with "about a quarter". "Roughly half the confounding survives adjustment" (caption, line 217) cannot be checked: the chunk `meas-error` never computes the unadjusted bias (frozen bias at reliability 0.6 is 0.0586, and 0.1082 at reliability 0.2).
- a. Lines 174 and 268: replace "about a quarter" with "about `r round(100 * (truth - results$Estimate[results$Method == "Multiple imputation, outcome excluded"]) / truth)`%" (`truth` from chunk `miss-simulate`, `results` from chunk `miss-impute`). Leave the caption.
- b. Option a, and for the caption: add `crude_bias <- mean(Yt[At == 1]) - mean(Yt[At == 0]) - true_ate` to chunk `meas-error`, state the share in the text at line 231 as "At reliability 0.6, `r round(100 * curve_df$bias[which.min(abs(rel - 0.6))] / crude_bias)`% of the unadjusted bias remains.", and delete the last sentence of the caption.
- c. Leave as is.
Recommend: b, because the caption's "roughly half" is the one number here that no output supports.


### 141. "Withholds" against "excluded" (line 174)

**Applied 14 December 2026: option a.**

Issue: Line 174 says the imputation "withholds the outcome". The table, the caption, and line 268 say "excluded".
- a. "The imputation that excludes the outcome understates the benefit".
- b. Leave as is.
Recommend: a, because the table row the sentence refers to says "outcome excluded".


### 142. Heading: what is attenuated (line 233)

**Applied 14 December 2026: option a.**

Issue: "A misclassified outcome attenuates by a known factor" does not say what is attenuated (the risk difference, line 235). The heading has no `{#sec-...}` label, and nothing in the book links to its anchor.
- a. "### A misclassified outcome attenuates the risk difference by a known factor"
- b. Leave as is.
Recommend: a, because no link depends on the old wording.


### 143. Caption: "a level many registry proxies would be pleased with" (line 217, chunk option `fig-cap`)

**Applied 14 December 2026: option a.** Settled by decision 140.

Issue: The phrase gives proxies a feeling and is an idiom. The claim that 0.6 is good for a registry proxy has no source in the chapter.
- a. "At reliability 0.6, which would count as good for many registry proxies, roughly half the confounding survives adjustment."
- b. Delete the caption's last sentence (this also settles the "roughly half" item above).
- c. Leave as is.
Recommend: a if you keep the sentence, because it keeps your claim in plain words. If you chose option b in the decision above, the sentence is already gone.


### 144. "How far an estimate would have to move" (line 296)

**Applied 14 December 2026: option a.**

Issue: The line does not say to what the estimate would move or what would move it.
- a. "@vanderweele2017evalue and the quantitative bias analysis tools in @sec-sensitivity-analysis quantify how strong an unmeasured confounder or a misclassification would have to be to change the conclusion."
- b. Leave as is.
Recommend: a, because it says what the tools measure.


### 145. Names for the process that decides whether a value is recorded (lines 2, 21, 59, 74, 275, 301)

**Applied 14 December 2026: option a.**

Issue: "Measurement process" appears 4 times (lines 21, 74, 275, 301), "visit process" 4 times (subtitle, callout title at line 59, twice at line 275), "measurement schedule" once (275), and "monitoring" or "monitored" 3 times (260, 275, 282). "Missingness mechanism" (5 uses) is the standard name for the model of $R$ and is used consistently. No "missingness process" remains.
- a. Tie the two names once at line 21: "The measurement process (when visits happen and which tests are ordered at them, also called the visit process) is itself a response to the patient's state."
- b. Use "measurement process" throughout: change the callout title to "The measurement process carries information" and line 275 to "the measurement process is left as it is" and "The natural measurement process drops out of the target". Keep "informative visit processes" in the subtitle as the literature's name.
- c. Leave as is.
Recommend: a, because both names are standard and one clause tells the reader they are the same thing.


## 03-08-staged-clean-room.qmd


### 146. "Stage N" labels (lines 117, 121, 281, 323, 352, 527)

**Applied 14 December 2026: option a.** No change.

Issue: The check flagged "Stage 1" to "Stage 4" (12 uses) as undotted labels. They are the stage names of the staged design and of @tbl-cleantmle-verbs, and the section headings use them.
- a. Leave as is.
- b. Lower-case them in running text ("the stage 4 estimators") and keep the capitals in headings and the table.
Recommend: a, because they are the design's own names and the table defines them.


### 147. "Exports sixteen functions" (line 103)

**Applied 14 December 2026: option b.**

Issue: The table lists sixteen workflow functions, and the chapter also calls `mask_outcome()`, `unmask_outcome()` (lines 117, 121, 475, 476) and `compute_evalue()` (line 539), which are not among them. The installed `cleanTMLE` 0.3.0, the version in the frozen `sessionInfo()`, exports 65 functions in its NAMESPACE. The caption (line 113) and line 275 say "sixteen workflow functions" and "sixteen-function workflow", which are right. Line 103 is wrong.
- a. "Its sixteen workflow functions run in stage order against a single object, the analysis lock, and everything before the final two functions is computable without reading the primary outcome."
- b. Option a, and add "Helper functions such as `mask_outcome()` and `unmask_outcome()` are outside that count."
- c. Leave as is.
Recommend: b, because the next two paragraphs name helpers that are not in the table.


### 148. "Decision log" and "design log" (lines 12, 60, 121, 125, 551)

Issue: "Decision log" (8 uses, with and without the hyphen) is the staged-analysis literature's record. "Design log" (3 uses) is the package's object. Line 121 uses both without saying they are the same record. "Decision record" no longer appears.
- a. Line 121: "which writes the authorization into the lock's design log. The design log is the package's decision log, and `export_design_log(format = "muntner")` releases it in the decision-log structure of the staged-analysis literature: date, stage, issue, decision, rationale, and decided by."
- b. Leave as is.
Recommend: a, because one sentence ties the package's name to the design's name.


### 149. Bare "the ladder" beside the negative-control ladder (lines 454, 467, 602)

Issue: "The ladder" alone appears 15 times and always means the estimand ladder. The negative-control ladder is now named in full every time (5 uses). At lines 454 and 467 the bare form follows the negative-control ladder, so it can be read as that one.
- a. Name it where the other ladder is nearby. Line 454: "and the switch that the estimand ladder pre-registered removes those same patients from the target." Line 467: "the estimand ladder as written". Line 602: "including the alternatives that the estimand ladder draws on."
- b. Leave as is.
Recommend: a, because three edits remove the only places where the two can be confused.


### 150. Threats "the lock names" and "written into the lock" (lines 363 and 531)

Issue: Line 363 says the stress test runs "under each threat the lock names", and line 531 says "The unmeasured-confounding grid written into the lock". In the code, `create_analysis_lock()` (lines 295 to 311) takes `dq_thresholds` and `nc_criteria` and no threats. `threats` is a separate list (line 371) passed to `stress_test()` (line 378), whose result is assigned to `st`, not to `lock`. Whether the package records the threats in the lock internally could not be verified from the source.
- a. Line 363: "first on clean data and then under each declared threat." Line 531: "The unmeasured-confounding grid declared for the stress test also gives the post-outcome sensitivity discussion its vocabulary."
- b. Leave as is, if `stress_test()` does write the threat grid into the lock.
Recommend: a, because the chapter's code shows the threats outside the lock. You know the package, so b is yours to choose.


### 151. Which diagnostic implicated the severe-renal stratum (line 440)

**Applied 14 December 2026: option a.**

Issue: Line 440 says the restriction is "the same stratum the feasibility table implicated". The frozen `print(fea)` lists estimands, weights and effective sample sizes and names no stratum. Line 336 takes the stratum from `assess_support()` (`sup$near_deterministic`), and line 550 says "the same stratum the support analysis flagged".
- a. "which is the same stratum the support verdict flagged."
- b. Leave as is.
Recommend: a, because the feasibility table does not name a stratum.


### 152. "The released record supports the claim" and "every decision" (line 551)

**Applied 14 December 2026: option a.**

Issue: The bold lead has no referent for "the claim". The sentence says a reviewer "can reconstruct every decision from the design log", and line 527 says the ladder switch is "not in this export".
- a. "4. **The released record lets a reviewer check those answers.** An external reviewer can reconstruct the design decisions from the design log, which carries the named approval and is exported in the decision-log format of @muntner2024staging, and can read the ladder switch in the logged decisions of the Stage 4 printout. The lock fingerprint shows that the rules applied were the rules written down."
- b. Keep the bold lead and change only "every decision from the design log" to "the design decisions from the design log and the ladder switch from the Stage 4 printout".
- c. Leave as is.
Recommend: a, because it fixes the overstatement and ties the lead to line 546.


### 153. "The same governance questions" (line 567)

Issue: "Governance" appears nowhere else in the chapter, so the reader cannot tell whether it means the three statistical questions or the institutional layer of line 125. Only you know which.
- a. "face the same three questions with two data sources instead of one."
- b. "raise the same questions of prespecification and independent review with two data sources instead of one."
- c. Leave as is.
Recommend: a, because the three questions are what the chapter has named and answered. Choose b if you meant the institutional layer.


### 154. "Pre-registered" for rules written into the lock (lines 112, 281, 352, 386, 452, 454, 550, 583, 590)

Issue: "Pre-registered" appears 9 times for rules fixed in the lock, and a reader will take it to mean a public registry (line 125 puts protocol registration outside the software). The chapter also has "prespecified" 11 times, "prespecification" twice (93, 553), "pre-specification" twice (60, 561), and "pre-specified" once (600, describing a cited paper).
- a. Replace "pre-registered" with "prespecified" at the nine places (for example line 352 "a prespecified decision and not a new one", line 386 "the estimand switch the ladder prespecified"), and write "prespecification" at lines 60 and 561.
- b. Keep "pre-registered" and define it at line 281: "Pre-registered here means written into the fingerprinted lock before any diagnostic is computed, not posted to a public registry."
- c. Leave as is.
Recommend: a, because "prespecified" is the chapter's majority term and carries no registry meaning.


### 155. "Reading" in three senses (lines 279, 386, 388, 452, 467, 583)

Issue: The noun "reading" means a rule applied (279), a diagnostic result (386, 388, 467, 583), and an interpretation of a printout (452).
- a. Keep it for an interpretation (line 452) and replace the rest. Line 279: "so each verdict that follows applies a rule fixed in advance." Line 386: "That makes the stress test a second, outcome-blind check that finds the same support failure through a different computation". Line 388: "What the review team still needs is the same check for the analysis that will be reported". Line 467: "the stress-test verdict for the locked candidate". Line 583: "The verdict therefore reflects the same support failure the feasibility table found, and it is not a data-quality finding."
- b. Leave as is.
Recommend: a, because the word then has one meaning in the chapter.


**Resolved: Hard-coded "Part V"** (line 613)

Resolved: line 613 now opens "@sec-applied-lmtp introduces no new estimator" and names no part.


### 156. "After an outcome guard" (line 117)

Issue: "that only the Stage 4 estimators join back, after an outcome guard" uses a term the chapter never defines. It may be the `enforce` check that line 121 describes. That could not be verified from the source.
- a. Delete ", after an outcome guard". Line 121 explains the authorization.
- b. "that only the Stage 4 estimators join back, and only once a named approver has unmasked the outcome."
- c. Leave as is.
Recommend: a, because the paragraph two below already explains the check. Choose b if the guard is that check and you want it named here.


### 157. Typed results beside inline-computed ones (lines 132, 417, 452, 467, 518)

Issue: Checked against the frozen output. "Sits on the floor" (417): worst coverage 0.90 against the floor of 0.90, correct. "Excludes zero", STOP and GO (452): the full-cohort interval is 0.013 to 0.117 with verdict STOP, and the restricted one is -0.019 to 0.047 with verdict GO, correct. SEVERE (467): `sup$verdict` prints SEVERE, correct. "31 deaths" (132): the frozen inline `sum(haart_baseline$died)` in 03-04-effect-modification.qmd gives 31, correct. "Nearly all of it the severe-renal stratum" (518): no output computes it (4,242 patients are in the band and 4,246 have no severe renal impairment, which is consistent).
- a. Use inline R where the object is known. Line 467: "The `r sup$verdict` support verdict triggers that switch" (`sup`, chunk `stage2`). Line 518: "`r fmt_pp(1 - mean(in_band))` percent of the cohort sits outside the target, and `r fmt_pp(mean(dat$renal_severe[!in_band] == 1))` percent of those patients are in the severe-renal stratum. No benefit has been demonstrated for them." (`dat`, chunk `dgp`; `in_band`, chunk `stage2b-cs`). Leave lines 132, 417 and 452.
- b. Option a, and also compute STOP and GO at line 452 (needs a computed value from chunk `stage3`; the field of `ncl` that holds the verdict was not verified) and load the HAART cohort in the setup chunk to write line 132 as "`r sum(haart_baseline$died)` deaths".
- c. Leave as is.
Recommend: a, because it computes the one unverified statement and the others match the frozen output.


### 158. Three small wordings (lines 137, 138, 209)

Issue: Line 137 calls one effect "mildly harmful" and says accumulation "erodes the benefit", which describes a smaller benefit, not harm (the generator sets a harmful coefficient of 0.30 in that stratum). Line 138 calls `U` a "clinical judgment" in the bold lead and a "fall-risk assessment" in the next sentence, where the rest of the chapter says "fall-risk judgment". Line 209 says "newer agent" where the chapter says "newer anticoagulant".
- a. Line 137: "and mildly harmful in patients with it, where the drug accumulates." Line 138: "A latent fall-risk judgment `U`". Line 209: "received the newer anticoagulant".
- b. Change line 137 only.
- c. Leave as is.
Recommend: a, because each change makes the wording agree with the rest of the chapter.


## 05-01-applied-lmtp-workflow.qmd


### 159. State the result after the support counts (line 286)

**Applied 14 December 2026: option a.**

Issue: The paragraph gives two readings of the counts and never says which one this cohort is in. Chunk `lmtp-support` defines `support`, so `sum(support)` and `sum(support > 0)` are the two printed counts and can be used inline.
- a. Replace the first sentence ("The two printed counts say which situation this cohort is in.") with: "In this cohort `r sum(support)` person-visits, in `r sum(support > 0)` of the `r nrow(dat_wide)` patients, had CD4 below 350 and no HAART, so the rule changes treatment for `r round(100 * mean(support > 0))`% of patients." Keep the two "If ..." sentences.
- b. Option a, plus a one-sentence verdict that you write after the render (a verdict typed now would be a typed result).
- c. Leave as is.
Recommend: a, because it states the result from computed values and leaves the interpretation sentences untouched.


### 160. State the result after the overlap table (line 317)

**Applied 14 December 2026: option a.**

Issue: The paragraph says what a good minimum would mean and never reports the minimum; it also opens with "is the column to read first". Chunk `lmtp-overlap` defines `g1`, `g2`, `g3` (the fitted probabilities at each visit).
- a. Replace the first sentence with: "Read the minimum fitted probability at each visit first. Across the three visits the smallest is `r round(min(g1, g2, g3), 3)`." Keep the rest of the paragraph.
- b. Replace only the first sentence with "Read the minimum fitted probability at each visit first." and state no result.
- c. Leave as is.
Recommend: a, because the reader gets the number next to the sentence that says how to judge it.


### 161. State the result after the effective sample size (line 339)

**Applied 14 December 2026: option a.**

Issue: The paragraph says what a low effective sample size would mean and never reports it. Chunk `lmtp-ess` defines `ess1` and `w1`.
- a. Insert before "If `ess_visit1` is far below ...": "Here the visit-1 effective sample size is `r round(ess1)` of `r nrow(dat_wide)` patients, and the largest weight is `r round(max(w1), 1)`."
- b. Leave as is.
Recommend: a, because one sentence of computed values turns the conditional reading into a result.


### 162. State the result of the threshold comparison (line 411)

**Applied 14 December 2026: option a.**

Issue: The paragraph after @fig-threshold-doseresponse describes what a benefit that grows with the threshold would mean and never says what the three estimates are. Chunk `lmtp-threshold-sweep` defines the data frame `threshold_results` (columns `threshold`, `risk_diff`, `conf_low`, `conf_high`).
- a. Insert after the first sentence: "The estimated risk difference is `r threshold_results$risk_diff[threshold_results$threshold == 250]` at a threshold of 250, `r threshold_results$risk_diff[threshold_results$threshold == 350]` at 350, and `r threshold_results$risk_diff[threshold_results$threshold == 500]` at 500."
- b. Option a, plus a verdict sentence on the direction of the trend that you write after the render.
- c. Leave as is.
Recommend: a, because it gives the three numbers and lets the two interpretation sentences that follow apply to them.


### 163. Bold leads in the four lessons (lines 422 to 428)

**Applied 14 December 2026: option a.**

Issue: The four bold leads ("The causal question comes first.", "Longitudinal methods are necessary.", "Diagnostics matter as much as estimation.", "Interpretation requires restraint.") are general maxims, while the list is introduced as "Four features of this analysis". Note for lead 3: the chapter estimated first and ran the diagnostics afterward (line 263), so a lead that says the checks came before the estimate would be wrong.
- a. Replace the leads with what was done: "**We defined the rule and the estimand before fitting any model.**" (and delete the next sentence, "The dynamic rule was defined before any model was fit."); "**We used a longitudinal estimator because CD4 and HAART affect each other over time.**"; "**We checked whether the data support the rule.**"; "**We read the estimate as causal only under the identifying assumptions.**"
- b. Keep the wording and remove only the bold.
- c. Leave as is.
Recommend: a, because each lead then reports a feature of this analysis, which is what the list's opening sentence promises.


### 164. Code comment on probabilities near 1 (line 296)

**Applied 14 December 2026: option a.**

Issue: The comment in chunk `lmtp-overlap` says "Values near 0 or 1 flag positivity strain". The prose at line 290 says probabilities near 1 do no harm, and the prose is right for this rule: `shift_cd4_rule` (lines 119 to 124) only ever sets treatment to 1.
- a. Change the comment's second sentence to: "# of initiating. Values near 0 flag positivity strain for this rule; because the" (the rest of the comment unchanged).
- b. Leave as is.
Recommend: a, because the comment contradicts the paragraph directly above it.


### 165. Two cohorts called "simulated" (line 56)

**Applied 14 December 2026: option a.**

Issue: Line 56 says "The simulated `haartdat` cohort" and, three sentences later, "a **simulated cohort modeled on `haartdat`**"; after that "simulated" (5 uses) and "three-visit" (3 uses) both name the new cohort.
- a. Delete "simulated" before `haartdat` at line 56: "The `haartdat` cohort [@vanderwal2011ipw] (introduced in the [Running Case Study](00-case-study.qmd)) follows 1,200 patients ...".
- b. Name the new cohort "the three-visit cohort" everywhere: line 56 "we therefore use a **three-visit cohort simulated for this chapter**: a balanced panel built around the same clinical story as `haartdat`"; line 132 "The three-visit data frame is already in the wide, one-row-per-patient format `lmtp` expects."
- c. Leave as is.
Recommend: a, because deleting one word leaves "simulated cohort" with a single referent in this chapter.


### 166. "Dynamic rule" and "modified treatment policy" (line 42)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The title, subtitle and line 38 call the rule a dynamic (treatment) rule (14 uses in the chapter) and line 42 classes it as a modified treatment policy (9 uses). The pass tied the two in one sentence; confirm it says what you meant.
- a. Keep the new wording: "The rule coded below, which we call a dynamic rule because it responds to CD4, is formally a modified treatment policy: it starts HAART once CD4 has fallen below 350 and otherwise keeps the treatment the patient actually received, so a clinician's earlier start stays in place."
- b. Restore the original: "The rule coded below is of the second kind: it starts HAART once CD4 has fallen below 350 and otherwise keeps the treatment the patient actually received, so a clinician's earlier start stays in place."
- c. Keep the new wording and also flag it at first use, line 38: "This is a dynamic treatment rule in the everyday sense. Formally it is a modified treatment policy, a distinction drawn below."
Recommend: a, because it explains the chapter's working name at the point where the formal class is introduced.


### 167. "The diagnostics below are how you examine them" (line 258)

**Applied 14 December 2026: option a.**

Issue: "Them" covers sequential exchangeability and positivity, but the three diagnostics that follow (support counts, overlap, effective sample size, lines 263 to 339) examine positivity only.
- a. Replace the last sentence with: "In real data those are the assumptions in doubt. The diagnostics below examine positivity. Sequential exchangeability cannot be checked against the data, and the Interpretation section returns to it."
- b. Leave as is.
Recommend: a, because the current sentence promises a check of exchangeability that the chapter does not run.


### 168. Deaths per 100 patients against a risk difference as a proportion (lines 346 and 222)

**Applied 14 December 2026: option a.**

Issue: Line 346 says the estimate answers "how many deaths per 100 patients would be prevented", while line 222 reports the estimate as a signed proportion (`ct$estimates$estimate`, chunk `lmtp-contrast`).
- a. Keep line 346 and add the per-100 figure at the end of line 222: "That is a change of `r round(100 * ct$estimates$estimate, 1)` deaths per 100 patients."
- b. Change line 346 to match line 222: "The estimate answers a concrete question: how much would the risk of death change if HAART were started no later than the first CD4 count below 350, instead of being left entirely to individual clinicians?"
- c. Leave as is.
Recommend: a, because it keeps your concrete question and gives the reader the number in the units the question uses.


### 169. "Therefore" with no premise (line 415)

**Applied 14 December 2026: option a.**

Issue: "The choice of learner library therefore matters at any sample size" follows two sentences on which model combinations give consistency; nothing said so far concerns sample size.
- a. Insert the premise before it: "Under either property, consistency depends on learners that can fit those models, and more data does not repair a library that cannot."
- b. Replace the sentence with: "The estimate is only as good as the nuisance fits, so the choice of learner library matters."
- c. Leave as is.
Recommend: a, because it supplies the step that "therefore" and "at any sample size" both rest on; only you can confirm it is the step you meant.


### 170. The diagnostics listed in lesson 3 (line 426)

**Applied 14 December 2026: option a.**

Issue: Lesson 3 lists "whether the data support the rule, whether positivity holds at each visit, and whether the influence of individual observations is bounded". The first two name the same overlap check, and the chapter's first diagnostic (whether the rule differs from observed practice, lines 267 to 286) is missing.
- a. Replace the sentence with: "Whether the estimate is credible depends on whether the rule differs from observed practice, whether positivity holds at each visit for the patients the rule would treat, and whether a few person-histories dominate the weights."
- b. Leave as is.
Recommend: a, because the list then matches the three checks the chapter ran, in the order it ran them.


## 03-04-effect-modification.qmd


### 171. "Than the effect itself" (line 262)

**Applied 14 December 2026: option a.**

Issue: "The estimated CATEs scatter far more widely than the effect itself" does not say which effect. The code (line 223) sets the true effect to a log odds ratio of -0.05 at or below a risk score of zero and 0.05 above it; no object holds the true effect on the risk-difference scale.
- a. "The estimated CATEs scatter far more widely than the true effects, which differ between patients above and below a risk score of zero by only 0.1 on the log-odds scale (@fig-cate-riskscore)."
- b. "The estimated CATEs range from `r round(min(tau_hat), 2)` to `r round(max(tau_hat), 2)`, far more widely than the true effects, which differ between patients above and below a risk score of zero by only 0.1 on the log-odds scale (@fig-cate-riskscore)." (`tau_hat` is defined in the causal-forest chunk.)
- c. Leave as is.
Recommend: a, because it names the effect using a constant the code sets and needs no computed value.


### 172. Three statements of the combined workflow (lines 346, 384, 555)

**Applied 14 December 2026: option b.**

Issue: Line 346 defines the subgroups from the discovery step and then confirms them in independent data; line 384 says "subgroups prespecified before the discovery step or confirmed in new data"; line 555 says "in new data or on prespecified subgroups". The three are compatible, but 384 and 555 do not say that the new-data route is the one for subgroups that discovery suggested.
- a. Leave as is.
- b. Line 384, last clause: "and, for confirmatory inference, TMLE within subgroups that were prespecified before the discovery step or, for subgroups the discovery step suggested, TMLE in independent data." Line 555, last clause: "and TMLE to estimate confirmatory subgroup-specific effects, in prespecified subgroups or, for subgroups that discovery suggested, in new data."
- c. Delete the last sentence of line 384 ("The strongest analyses combine these: ...") and keep the statement at lines 346 and 555.
Recommend: b, because it gives the two routes the same conditions in all three places.


### 173. $ATE_{\text{age<75}}$ inside the CATE callout (lines 80 and 123)

**Applied 14 December 2026: option b.**

Issue: The callout defines the CATE and then writes a subgroup version as $ATE_{\text{age<75}}$. "Subgroup-specific ATE" is first used at line 110 and is only tied to the CATE at line 123.
- a. Leave as is (line 123 makes the link).
- b. Make the link where the notation first appears: replace "and similarly for other strata." (line 83) with "and similarly for other strata. This chapter calls the CATE in one subgroup the subgroup-specific ATE."
- c. Change the left side of the display to $CATE(\text{age} < 75)$.
Recommend: b, because the reader meets the notation and the term (lines 80 and 110) before the sentence at line 123 that explains them.


### 174. "TMLE" for the subgroup estimator and for the estimator inside te-VIM (lines 507, 553, 555)

**Applied 14 December 2026: option a.**

Issue: The takeaways and Q3 contrast "TMLE, causal forests, and te-VIM", while lines 268 to 286 say te-VIM is itself estimated with a TMLE.
- a. Use line 384's phrase. Line 507: "Use TMLE in prespecified subgroups for confirmatory subgroup effects, causal forests for exploratory CATE surfaces, and te-VIM for inferential ranking of candidate modifiers." Line 553: "Q3. What is the main difference between TMLE in prespecified subgroups, causal forests, and te-VIM for studying effect modification?" Line 555, first sentence: "TMLE in prespecified subgroups is designed for confirmatory inference about a prespecified estimand."
- b. Leave as is.
Recommend: a, because the three items contrasted are then three analyses, and te-VIM can use TMLE without contradiction.


### 175. "One-step", "one-step estimating-equation", "EE" (lines 268, 280, 286, 331, 340, 524, 555)

**Applied 14 December 2026: option a.**

Issue: One estimator is "one-step" (5 uses) and "EE" (5 uses in prose, plus the code labels); line 280 defines "one-step estimating-equation (EE) estimator" once. The other half of this finding is resolved: "influence-curve-based" no longer appears in the chapter.
- a. Use "one-step estimator" in prose and keep "EE" only as the label in the repository's output. Line 280: "a one-step estimator (labeled EE, for estimating equation, in the `te_vim` code)" and "The TMLE and one-step estimators are doubly robust"; line 331: "Analysts usually read the TMLE or one-step estimates and keep the SS estimate as a check on the other two."
- b. Leave as is (line 280 defines EE).
Recommend: a, because the prose then uses one name and "EE" is explained as an output label.


### 176. "Optimal treatment rules" against the next chapter's "regimes" (lines 513 to 515)

**Applied 14 December 2026: option a.**

Issue: The heading "Bridge to optimal treatment rules" has no `{#sec-}` label, and nothing in the book links to its anchor. The paragraph uses "optimal treatment rules", "treatment rule", and "individualized treatment rules"; @sec-optimal-regimes is titled "Optimal Treatment Regimes and Policy Learning" but uses "rule" throughout its body (133 uses, against 5 of "regime").
- a. Keep "optimal treatment rules" and change the one variant: "Optimal treatment rules and policy learning answer that question, ..."
- b. Switch to the next chapter's title word: heading "Bridge to optimal treatment regimes" (anchor changes; nothing links to it), "optimal treatment regimes, which @sec-optimal-regimes develops in full", "which treatment regime", "Optimal treatment regimes and policy learning answer that question".
- c. Leave as is.
Recommend: a, because "rule" is the word the next chapter works with, and only one phrase differs.


### 177. "You" and "the analyst" (lines 171, 177, 187, 280)

**Applied 14 December 2026: option a.**

Issue: The reader is "you" in most of the chapter and "the analyst" in 4 places ("analysts" in the plural at lines 282 and 331 describes common practice).
- a. Change the four: line 171 "and that it asks you to prespecify subgroups large enough to support an estimate in each"; line 177 "When the modifier $V$ is continuous, you often want the entire CATE curve"; line 187 "so the data find the subgroups and you do not name them"; line 280 "so you get a confidence interval for the importance of each candidate modifier and not only a ranking".
- b. Leave as is.
Recommend: a, because the chapter addresses the reader as "you" everywhere else.


### 178. Deleted paragraph on which estimator carries out step 4 (line 113; old line 119)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The pass deleted a paragraph after the workflow list and moved its cross-references into step 4. Verified against `git show HEAD:03-04-effect-modification.qmd`.
- a. Keep the deletion. Step 4 now reads: "**Estimate heterogeneous effects**: with TMLE when the subgroups or the modifier are prespecified (@sec-em-tmle-subgroups, @sec-em-tmle-continuous), and with causal forests (@sec-em-causal-forests, @sec-em-forests-r) or treatment-effect variable importance (@sec-em-tevim) when the analysis is exploratory."
- b. Restore the paragraph after line 117 and return step 4 to "**Estimate heterogeneous effects** using TMLE for prespecified subgroups, causal forests or treatment-effect variable importance for exploratory discovery." The paragraph: "Which estimator carries out step 4 depends on which estimand step 1 settled on. Prespecified subgroups, and projections of the CATE onto a continuous modifier, are estimated with TMLE (@sec-em-tmle-subgroups and @sec-em-tmle-continuous). Subgroups and modifiers that the analysis has to learn from the data instead come from causal forests (@sec-em-causal-forests and @sec-em-forests-r) or from treatment-effect variable importance (@sec-em-tevim)."
- c. Keep the deletion and restore only its first sentence after the list: "Which estimator carries out step 4 depends on which estimand step 1 settled on."
Recommend: a, because step 4 now carries every cross-reference the paragraph had and the list is not repeated.


## 03-04b-interactions-rwe.qmd


### 179. The scale example uses a baseline risk group (lines 56, 58, 150)

**Applied 14 December 2026: option a.**

Issue: The callout at line 53 says a second variable that is a baseline characteristic makes the question effect modification. The example at line 56 then uses low-risk and high-risk patients and concludes "there is no interaction"; line 58 ("in patients with and without a baseline comorbidity") and line 150 ("subgroup analyses") slip the same way.
- a. Use two exposures. Line 56: "Suppose a cohort study finds that an antihypertensive halves stroke risk in patients who also take a statin (relative risk 0.5) and halves it in patients who do not (relative risk 0.5). On the multiplicative scale there is no interaction. If the statin lowers stroke risk on its own, patients who do not take it start from a higher risk, so the same halving prevents more strokes among them. On the additive scale the two drugs therefore interact, and that absolute difference is what a treatment decision turns on." Line 58: "or a drug's safety profile with and without a second medication". Line 150: "because comparisons across joint-exposure cells are especially vulnerable to design errors that mimic a real interaction".
- b. Keep the example and label it, after "(relative risk 0.5).": "Baseline risk is a patient characteristic, so strictly this example shows effect modification, but the arithmetic of scale is the same for two exposures."
- c. Leave as is.
Recommend: a, because the chapter's first worked illustration should not be an instance of what its scope callout rules out.


### 180. "The same relative-risk reduction" (line 246)

**Applied 14 December 2026: option a.**

Issue: The last sentence compares "a 2-percentage-point absolute risk reduction in a high-incidence subgroup" with "the same relative-risk reduction in a low-incidence one"; no relative reduction has been named, so "the same" has nothing to refer to.
- a. "The same relative-risk reduction prevents more cases in a high-incidence subgroup than in a low-incidence one [@basten2025additive; @vanderweele2014tutorial]."
- b. "A 2-percentage-point absolute risk reduction prevents the same number of cases wherever it occurs, while a given relative-risk reduction prevents more cases in a high-incidence subgroup than in a low-incidence one [@basten2025additive; @vanderweele2014tutorial]."
- c. Leave as is.
Recommend: a, because it is the shortest sentence that makes the point the paragraph builds to; whether the two citations support it was not checked.


### 181. "Adds the TMLE update" against "is not an update of `Q_fit`" (lines 273 and 337)

**Applied 14 December 2026: option a.**

Issue: Line 273 says the second layer "adds the TMLE update"; line 337 says the TMLE "is not an update of `Q_fit`". The code agrees with line 337: `run_regime()` (lines 344 to 349) calls `ltmle()`, which fits its own models with a library that leaves out `SL.earth`.
- a. Line 273, last sentence: "The second estimates the same four means with TMLE in `ltmle`, which fits its own outcome regression and adds the targeting step, and it takes a confidence interval from the influence curve."
- b. Leave as is (line 337 corrects the impression).
Recommend: a, because line 273 describes something the code does not do.


### 182. Heading "Longitudinal TMLE for sustained-treatment interactions" (line 492)

**Applied 14 December 2026: option a.**

Issue: The heading names an interaction; the second sentence under it says the question is "strictly ... effect modification", and the code sketch is a single fit run once per level of a baseline modifier. The heading has no `{#sec-}` label, and nothing in the book links to its anchor.
- a. "### Longitudinal TMLE for a sustained treatment across baseline strata" (anchor changes; nothing links to the old one).
- b. Leave as is.
Recommend: a, because the heading then names what the paragraph and the sketch do.


### 183. Names for the joint-exposure groups (lines 49, 88, 136, 165, 175, 212, 259)

**Applied 14 December 2026: option a.**

Issue: The groups are "joint-exposure cells" or "joint exposure cells" (11 uses), "joint cells" (4), "exposure cells" (4 more), "joint regimes" (8), a "stratum" (4: lines 88, 136, 165, 259), "joint exposure pattern" (1), "joint exposure conditions" (1), and "four joint exposures" (1). Two of these are different things: a cell is a group of patients observed with one combination, and a regime is the intervention that sets both exposures.
- a. Keep "joint-exposure cell" and "joint regime" with those two meanings and change the strays: "lowest-risk stratum" to "lowest-risk cell" (lines 88, 136), "the lowest-risk joint stratum" to "the lowest-risk cell" (line 259; line 428 already says this), "the worst stratum's failure" to "the worst cell's failure" (line 165), "under the joint exposure conditions" to "under the four joint regimes" (line 212).
- b. Leave as is.
Recommend: a, because five substitutions leave two terms with two meanings.


### 184. "Modest" and "curated" for the Super Learner library (lines 238 and 405)

**Applied 14 December 2026: option a.**

Issue: Line 238 recommends "a modest Super Learner library" and line 405 "a curated Super Learner library" for the same first-line analysis; a reader cannot tell whether one library is meant. Only you know.
- a. Line 405: "standard TMLE with a modest Super Learner library".
- b. Leave as is, if "modest" (small) and "curated" (chosen by hand) are meant as different properties.
Recommend: a, because both sentences describe the default analysis and one adjective avoids the question.


### 185. Names for the treatment model (lines 226, 337)

**Applied 14 December 2026: option a.**

Issue: One object is "propensity score(s)" (9 uses), "propensity model" (4), "treatment mechanism $g$" (1, line 226), and "treatment models" (1, line 337).
- a. Line 337: "Each `ltmle()` call fits its own outcome regression and propensity score models with the library in `run_regime()`".
- b. Leave as is.
Recommend: a, because "treatment models" appears only once and is the variant most likely to be read as something new.


### 186. "Influence curve" and "influence function" (line 236)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The chapter uses "influence curve" 9 times and "influence function" 3 times (lines 29, 235, 236). The pass added a gloss at line 236; confirm it.
- a. Keep the new wording: "so its influence curve is the same linear combination of the four regime-specific influence curves (the estimated influence functions, which `ltmle` returns as `IC`), and a Wald interval follows from the empirical variance of that combination."
- b. Restore the original: "so its influence curve is the same linear combination of the four regime-specific influence curves, and a Wald interval follows from its empirical variance."
- c. Keep the gloss and write "influence function" in prose from there on, leaving "influence curve" only where it names the `IC` output (lines 337, 456, 458, 480).
Recommend: a, because the gloss sits at the first use of "influence curve" and the rest then reads consistently.


### 187. "What comes next" points backward (line 538; also 03-04 line 561)

**Applied 14 December 2026: option a.**

Issue: The section sends the reader on to @sec-advanced-diagnostics and @sec-sensitivity-analysis. In `_quarto.yml` both are in Part IV, before this chapter; the chapter that follows is 03-04c (@sec-optimal-regimes). 03-04 line 561 does the same with @sec-advanced-diagnostics.
- a. Line 538: "Two questions follow a careful interaction analysis. The first is whether the analysis is trustworthy, and the tools for answering it are ones you have already met: the identifiability checks, nuisance-model assessment, and positivity diagnostics of @sec-advanced-diagnostics and the quantitative bias analysis of @sec-sensitivity-analysis. The second is what to do when the effect differs across patients, and @sec-optimal-regimes takes that up next with treatment rules that assign therapy as a function of covariates." 03-04 line 561, last sentence: "The checks of @sec-advanced-diagnostics apply to either kind of analysis: they show whether its identifiability and modeling assumptions are credible enough to support it."
- b. Drop the backward pointers and keep only the forward one. Line 538: "A careful interaction analysis leaves the question of what to do when the effect differs across patients, and @sec-optimal-regimes covers treatment rules that assign therapy as a function of covariates." 03-04 line 561: delete the last sentence.
- c. Leave as is.
Recommend: a, because it keeps both pointers and makes the reading order true.


### 188. $W_1$ named before it is introduced (line 128)

**Applied 14 December 2026: option a.**

Issue: Line 128 says "a polynomial or a spline for $W_1$"; $W$ is first defined at line 174 and $W_1$ first appears in the simulation code at line 281.
- a. "A causal estimand defined from potential outcomes does not depend on whether you used a polynomial or a spline for a continuous confounder."
- b. Leave as is.
Recommend: a, because the sentence needs no symbol.


### 189. "Wald tests on derived contrasts assuming independence" (line 480)

**Applied 14 December 2026: option a.**

Issue: The checklist's failure mode for inference does not say what is assumed independent. The recommendation in the same row is to take the standard error from the contrast's influence curve, which the worked example does (lines 359 to 360), so the likely meaning is the four regime estimates.
- a. "Wald tests that treat the four regime estimates as independent".
- b. "Standard errors that ignore the covariance between the four regime estimates".
- c. Leave as is.
Recommend: a, because it names what is treated as independent; only you can confirm that the four regime estimates are what you meant.


## 03-04c-optimal-treatment-regimes.qmd


### 190. "Undefined" then "not unique"; "naive" then "plug-in" intervals (lines 87, 239, 266)

**Applied 14 December 2026: option a.**

Issue: Line 87 says the optimal decision is "undefined" where the benefit is zero and, two sentences later, describes the same condition as the optimal rule being "not unique"; with equal outcomes both decisions are optimal, so "not unique" is the accurate one. The interval that fails is "naive" (lines 87, 239) and "plug-in" (lines 87, 266).
- a. Line 87: "Where the true benefit is exactly zero the optimal decision is not unique, because treating and not treating give the same outcome, so noise alone decides which way the estimated rule points." Use one name for the interval: "the usual Wald confidence intervals for it are too narrow" and "use those methods in place of the usual Wald interval" (line 87), "the usual Wald confidence intervals understate the uncertainty" (line 239), "so the usual Wald interval is too narrow even after the optimism is removed" (line 266).
- b. Change only "undefined" to "not unique" at line 87.
- c. Leave as is.
Recommend: a, if the Wald interval is the one you mean ("the usual Wald interval" is the phrase at 03-04 line 280); otherwise b.


### 191. "Reintroduces the bias of @sec-estimand" (line 63)

**Applied 14 December 2026: option a.**

Issue: The sentence does not name the bias. @sec-estimand (01-03 line 437) describes it for comparisons among survivors: conditioning on a post-treatment collider.
- a. "Conditioning on a consequence of treatment also brings back the collider bias that @sec-estimand describes for comparisons among survivors."
- b. "Conditioning on a consequence of treatment also reintroduces selection bias (@sec-estimand)."
- c. Leave as is.
Recommend: a, because it uses the term @sec-estimand and 03-04 line 100 use and tells the reader which passage to recall.


### 192. Result of the held-out comparison (line 207)

**Applied 14 December 2026: option a.**

Issue: The body says only how the two numbers differ in construction; the result appears in the caption of @fig-otr-value in typed words. Chunk `otr-honest` defines `in_sample` and `held_out`, and chunk `otr-value` defines `blanket`.
- a. Append to line 207: "Valued on the patients that selected it, the tree has an estimated risk of death of `r round(mean(in_sample), 4)`. Valued on patients it never saw, the estimate is `r round(mean(held_out), 4)`, against `r round(blanket[["Treat all"]], 4)` for treating everyone."
- b. Leave as is (line 241 gives the gap between the two in percentage points with inline R).
Recommend: a, because the comparison the section was built for should be stated in the text where it is made.


### 193. Code labels `CATE rule` and "Learned rule" (lines 160, 214, 216, 218 to 219)

**Applied 14 December 2026: option b.**

Issue: The output and figure label the treat-if-benefit rule `CATE rule` (line 164 glosses it), and the figure legend calls that bar "Learned rule" while the prose uses "learned rule" for the policy tree as well (lines 85, 241). The legend also uses "Honest", a word the house style thins. These are code changes and need a re-render.
- a. Rename throughout: `CATE rule` to `Treat if benefit` (lines 160, 214, 216), delete "(`CATE rule` in the output)" from line 164, and rename the legend entries "Learned rule" to "Treat-if-benefit rule", "Optimistic" to "Policy tree, in-sample", "Honest" to "Policy tree, held out" (lines 218 to 219 and 224 to 225).
- b. Rename only the three legend entries as in option a, and keep `CATE rule` with its gloss at line 164.
- c. Leave as is.
Recommend: b, because the gloss already covers `CATE rule`, and the legend is the one place where a reader is told the tree is not a learned rule.


### 194. Label `median estimated benefit` (line 124)

**Applied 14 December 2026: option a.**

Issue: The chunk prints the median of `tau_hat` under the label "median estimated benefit"; the frozen output shows a negative number, and a negative effect on mortality is the beneficial direction. This is a code change and needs a re-render.
- a. Change the label to `median estimated effect on mortality`.
- b. Leave the code and add a sentence before line 140: "The median is negative because the estimates are risk differences for death, so a negative value means HAART is predicted to help."
- c. Leave as is.
Recommend: a, because the label then matches the code comment at line 118 and the sign needs no explanation.


### 195. "Maximize estimated value" (line 246)

**Applied 14 December 2026: option a.**

Issue: Line 246 says `policytree` learns trees that "maximize estimated value"; in this chapter the value is a mortality risk, lower is better (lines 52, 164), and the code negates the scores for that reason (line 173). Lines 72 and 168 say "best estimated value".
- a. "`policytree`, used above, pairs naturally with `grf` causal forests and learns shallow interpretable trees with the best estimated value."
- b. Leave as is.
Recommend: a, because "best" is the word the chapter uses everywhere else and is true for either direction of the outcome.


### 196. "Policy", "rule", "regime" (lines 39, 85, 92, 164)

**Applied 14 December 2026: option a.**

Issue: "Rule" is the working term (133 uses). "Policy" appears 36 times, mostly inside the names "policy learning", "policy tree", and `policytree`, but also for the rules themselves ("a blanket policy", line 85; "the blanket policies", line 92; "under each policy", line 164). "Regime" appears 5 times, in the title, `DynTxRegime`, and the sources. The chapter never says the three words name one thing.
- a. Add after the definition at line 39: "The literature also calls a treatment rule a treatment regime or a policy, and those words appear here in the names of methods and packages." Change the three prose uses to "a blanket rule" (line 85), "the blanket rules" (line 92), and "under each rule" (line 164). The figure labels in code ("Blanket policy") stay unless you re-render.
- b. Add the sentence only.
- c. Leave as is.
Recommend: a, because one sentence explains the title and the package names, and three substitutions make the prose consistent with it.


### 197. "Benefit" for the value of a rule (line 41)

**Applied 14 December 2026: option a.**

Issue: "The benefit of following the rule has to be estimated on data other than the data used to learn the rule" uses "benefit" for what line 46 defines as the value; elsewhere "benefit" means the CATE (23 uses in all).
- a. "And what following the rule achieves has to be estimated on data other than the data used to learn the rule."
- b. Leave as is.
Recommend: a, because "value" is not yet defined at line 41 and "benefit" is about to be given another meaning.


### 198. "What comes next" points backward (line 292)

**Applied 14 December 2026: option a.**

Issue: The section sends the reader on to @sec-applied-lmtp, which is Part V in `_quarto.yml` and comes before this chapter. The chapter that follows is 03-11 (@sec-tte-competing).
- a. "The rules in this chapter are applied once at baseline. @sec-applied-lmtp showed a rule applied again at every visit, so that it assigns a sequence of treatments. @sec-tte-competing turns to outcomes that are times to an event, where follow-up can be censored and a competing event can make the event of interest impossible."
- b. Fix only the tense: "The rules in this chapter are applied once at baseline. In @sec-applied-lmtp the rule was applied again at every visit, so it assigned a sequence of treatments and not a single one."
- c. Leave as is.
Recommend: a, because it keeps your link to the longitudinal rule and names the chapter that actually follows.


### 199. The printed tree has a second no-treatment leaf (line 232)

**Applied 14 December 2026: option a.**

Issue: The frozen output of chunk `otr-tree` prints "Actions: 1: control 2: treated", a first split on `cd4_sqrt_baseline` (the square-root scale), and two leaves with action 1: age at or below 32 on the low-CD4 side, and age above 52 on the high-CD4 side. The paragraph mentions only the first and does not say how to read the action codes. The cutpoint in cells/µL would need a computed value from chunk `otr-tree`; the field names of the `tree` object could not be verified from the source.
- a. Replace the second sentence with: "In the printed tree, action 1 is no treatment and action 2 is HAART, and the CD4 split is on the square-root scale used in `W`. The tree assigns *no treatment* to two groups: the younger patients below its CD4 cutpoint and the older patients above it." and change the next sentence to "If essentially everyone in one of those groups was treated, the value estimate for that group rests on almost no untreated patients, so it is an extrapolation from the treated."
- b. Add only the reading aid before the second sentence: "In the printed tree, action 1 is no treatment and action 2 is HAART, and the CD4 split is on the square-root scale used in `W`."
- c. Leave as is.
Recommend: a, because the positivity warning applies to both groups the tree leaves untreated; like the current sentence, it describes seed-dependent output in words, so recheck it after any re-render.


## 03-11-time-to-event-competing-risks.qmd


### 200. Five questions, three families (lines 32 to 38 and 68)

**Applied 14 December 2026: option a.**

Issue: The list at lines 34 to 38 gives five questions and the table at lines 70 to 74 three families, with no row for the composite, principal-stratum, or while-on-treatment questions. The fifth bullet ("The effect while still on treatment, censoring at discontinuation") names an analysis step, and it conflicts with the chapter's own table at line 237, which says that for a risk, censoring at discontinuation targets the hypothetical estimand.
- a. Line 38: "The risk of HF hospitalization while the patient is still on the assigned drug." Line 68, after the first sentence: "The composite, principal-stratum, and while-on-treatment questions from the list above have no row in the table, and @sec-ich-e9r1 returns to them."
- b. Change only the bullet at line 38 as in option a.
- c. Leave as is.
Recommend: a, because the bullet then states a question that agrees with line 237, and the reader is told where the three missing options went.


### 201. "Relapse" and "recurrence" (lines 44 to 52, 72 to 74, and throughout)

**Applied 14 December 2026: option a.** Twenty-one substitutions; four were verbs and became "have a recurrence".

Issue: The oncology example says "recurrence" (9 uses: lines 44 to 52, 1394, 1416) and the table directly after it, and most later text, says "relapse" (21 uses: lines 72 to 74, 174, 194, 202, 277, 1394, 1484 to 1502, 1514). Line 1394 uses both in one row.
- a. "Recurrence" throughout (21 substitutions, including the quiz questions and answers and the glossary entry at line 1514).
- b. Change only the passages that mix the two: the table at lines 72 to 74 and the "Why" cell at line 1394 ("chance of recurrence by 5 years"), 5 substitutions.
- c. Leave as is.
Recommend: a, because the endpoint in the example is "recurrence-free survival", which fixes the word, and the substitution is mechanical.


### 202. Heading "Risk at time *t* (cumulative incidence), RMST, and the hazard ratio problem" (line 80)

**Applied 14 December 2026: option a.**

Issue: The heading equates the risk at time *t* with cumulative incidence; line 88 tells the reader not to read $P(T^a \le t)$ as the cumulative incidence function. The heading has no `{#sec-}` label, and nothing in the book links to its anchor.
- a. "### Risk at time *t*, RMST, and the hazard ratio problem" (anchor changes; nothing links to the old one).
- b. Leave as is.
Recommend: a, because the parenthesis contradicts the subsection's own warning.


### 203. "True competing event" (lines 142, 144, 146)

**Applied 14 December 2026: option a.**

Issue: The table's fifth row is "True competing event (e.g., transplant before waitlist death)", which implies that death, called a competing event in the row above, is not a true one. The caption and line 146 repeat the phrase.
- a. Row label: "**Other competing events (e.g., transplant before waitlist death)**". Caption: "Administrative censoring, loss to follow-up, discontinuation, death, and other competing events are five different things". Line 146: "the last two rows of the table, death and other competing events,".
- b. Leave as is.
Recommend: a, because both rows describe competing events and the text treats them identically.


### 204. SUSTAIN-6 analysis labels against the ICH E9(R1) strategy names (lines 222 to 224)

**Applied 14 December 2026: option a.**

Issue: The callout labels the three analyses "Intent-to-treat", "On-treatment (right-censoring)", and "On-treatment (competing risks)"; the table 12 lines later uses "Treatment policy", "Hypothetical", and "While on treatment". Checked against the table rows at lines 234 to 237, the three correspond in that order. Whether the callout's labels are the cited paper's own could not be verified from the source.
- a. Add as the callout's last line: "In the terms of @tbl-ich-e9r1, the first analysis follows the treatment-policy strategy, the second the hypothetical strategy, and the third the while-on-treatment strategy."
- b. Put the strategy in each label: "**Intent-to-treat (treatment policy)**", "**On-treatment with right-censoring (hypothetical)**", "**On-treatment with competing risks (while on treatment)**".
- c. Leave as is.
Recommend: a, because it keeps the labels as they stand and does the matching for the reader.


### 205. Undefined symbols in the IPCW formula (lines 360 and 371)

**Applied 14 December 2026: option a.**

Issue: The weight formulas condition on $\bar{A}_{j-1}$ and $\bar{L}_{j-1}$, which the chapter never defines (its notation at line 150 is a baseline $A$ and covariates $W$), and call the weight $W_C$ although $W$ is the covariate vector.
- a. Keep the formulas and add after line 360: "Here $\bar{A}_{j-1}$ and $\bar{L}_{j-1}$ are the treatment and covariate histories up to $t_{j-1}$. With a baseline treatment and baseline covariates only, as in this chapter's examples, they reduce to $A$ and $W$. The subscript marks $W_C$ as the censoring weight, which is not the covariate vector $W$."
- b. Rewrite both formulas in the chapter's notation, with $P(C > t_j \mid C > t_{j-1}, A, W)$ in the denominators, and rename the weights $w_C(t_k)$ and $sw_C(t_k)$, lowercase like $w_i(t)$ in the ESS formula at line 1289.
- c. Leave as is.
Recommend: a, because three sentences define the symbols and leave the general, time-varying form of the weight in place.


### 206. "Conditional on the measured history" (line 405)

**Applied 14 December 2026: option a.**

Issue: The identification sentence asks for "independent censoring conditional on the measured history", but this section's only conditioning set is $(A, W)$, and the identifiability table at line 285 says "independent right censoring given $(A,W)$".
- a. "... consistency, conditional exchangeability of $A$ given $W$, positivity, and independent censoring given $(A, W)$."
- b. Leave as is.
Recommend: a, because it matches the table and the hazards defined three lines above.


### 207. Names for $\psi_a(\tau)$ (lines 405, 409, 421)

**Applied 14 December 2026: option a.**

Issue: The parameter is "a causal target" (line 405), "the CIF target" (line 409), and "the marginal target" (line 421), and "The last two terms recenter the observation around the marginal target" does not say which terms. "The exact parameter of interest", also listed in the finding, no longer appears in the chapter.
- a. Line 409: "The efficient influence function (EIF) for $\psi_a(\tau)$ is". Line 421: "The last two terms, $F_1(\tau \mid a, W) - \psi_a(\tau)$, are the patient's conditional cumulative incidence minus its population mean."
- b. Leave as is.
Recommend: a, because the symbol is already defined and removes two of the three names.


### 208. The three ESS rules of thumb (lines 1336 to 1338)

**Applied 14 December 2026: option a.**

Issue: The three bullets are fragments, and "nominal sample size" appears nowhere else in the chapter, so the reader cannot tell whether it means the number enrolled or the number still at risk. The code computes `n_at_risk`, and the answer to Q3 (line 1496) compares the ESS with the number still at risk.
- a. "- If the ESS is below 50 at your target time point, treat the results as unreliable." "- If the ESS falls below 10% of the number of patients still at risk, consider shortening follow-up." "- If the ESS drops suddenly, find out what changed at that time point (for example, a protocol amendment that caused differential censoring)."
- b. As option a, with "10% of the number of patients enrolled" in the second bullet.
- c. Leave as is.
Recommend: a, because the number still at risk is the comparison the chapter itself uses; only you know which denominator the 10% rule was meant for.


### 209. "Rarely decision-relevant" against "no decision depends on" (lines 1398 and 1404)

**Applied 14 December 2026: option a.**

Issue: The table says a world without withdrawals "is rarely decision-relevant"; the paragraph under it says censoring at withdrawal "answers a question that no decision depends on".
- a. Line 1404: "... so censoring at withdrawal answers a question that few decisions depend on."
- b. Line 1398: "A hypothetical "no withdrawals" world is not decision-relevant for the public-health question".
- c. Leave as is.
Recommend: a, because the hedged version is the one that "usually scientifically weak" in the same sentence supports.


### 210. How competing events are handled, in the reporting list (line 1412)

**Applied 14 December 2026: option a.**

Issue: The parenthesis "(part of the endpoint, censored as part of a hypothetical, or pathway-decomposed)" does not use the chapter's names for the options and leaves out the one the chapter recommends, the total effect on the cumulative incidence.
- a. "(counted as a competing event in the total effect on cumulative incidence, included in a composite endpoint, censored under a hypothetical estimand, or split into separable effects)".
- b. Leave as is.
Recommend: a, because the four options then carry the names of the sections that define them (lines 251 to 277).


**Resolved: "24-month" in the interpretation template** (lines 1430 to 1432)

Resolved in the current text: line 1432 now says the time horizon is "24 months in the template" and "has to be fixed as well", and no longer calls it a bracketed term.


### 211. Heading "Worked example: Survival TMLE with the ART cohort" (line 761)

**Applied 14 December 2026: option a.**

Issue: The heading says "ART cohort" and the body under it says "HAART cohort" (line 763), the book's name for the running example. The heading carries the label `{#sec-tte-example}`, so its anchor does not depend on the wording. The code comment at line 780 also says "ART cohort".
- a. "## Worked example: survival TMLE with the HAART cohort {#sec-tte-example}" and the comment "# Load the HAART cohort".
- b. Leave as is.
Recommend: a, because the label keeps every link working and the cohort then has one name.


### 212. Heading "Weight trajectories and effective sample size" (line 1285)

**Applied 14 December 2026: option a.**

Issue: The figure's caption (line 1293) says the weights are baseline IPTW weights that "do not change over time", and the code uses the fixed `sw_trunc`; what the figure tracks is the maximum weight among patients still at risk. The heading has no `{#sec-}` label, and nothing in the book links to its anchor.
- a. "### Maximum weight and effective sample size over follow-up" (anchor changes; nothing links to the old one).
- b. Leave as is.
Recommend: a, because "trajectories" promises weights that change over time and the caption says they do not.


### 213. Plot title "Three estimands, three different numbers" (line 1155)

**Applied 14 December 2026: option a.**

Issue: The title is set in the code of chunk `fig-three-estimands` and reads as a headline; the caption already describes the figure. Changing it needs a re-render.
- a. Delete the `title =` argument.
- b. Replace it with a descriptive title: `title = "24-month risk under three estimands"`.
- c. Leave as is.
Recommend: a, because the caption carries the description and the heading at line 1077 already says "Three estimands".


### 214. "Observed-world" and "actual probability" (lines 298, 321, 336, 1494)

**Applied 14 December 2026: option a.**

Issue: One target is "observed-world" risk (11 uses) and "actual probability" (4 uses: lines 298, 321, 1494, and line 336 inside the flowchart code). Neither is a standard term; the field's term, which the chapter gives alongside, is the cumulative incidence.
- a. Tie them once, at line 298: "This is the observed-world risk, the *cumulative incidence* (CIF) estimand."
- b. Replace "actual probability" with "observed-world probability" at lines 298, 321, and 1494 (line 336 is in the flowchart code).
- c. Leave as is.
Recommend: a, because one clause tells the reader the two phrases and the CIF are the same target.


### 215. Typed references in the sources list (lines 1549 and 1554)

**Applied 14 December 2026: option a.**

Issue: "van der Laan and Rose (2011, 2018)" and "ICH E9(R1) addendum (2019)" are typed. `book.bib` has `vanderLaan2011targeted` (the 2011 book, stored as an `@article` with journal "Springer") and `ich2019estimands`; it has no key for the 2018 book.
- a. "- @vanderLaan2011targeted: *Targeted Learning*, the theory behind TMLE" and "- @ich2019estimands: the ICH E9(R1) addendum on estimands and sensitivity analysis in clinical trials". Drop the 2018 book.
- b. As option a, and keep the 2018 book once it has a key (needs a Zotero entry).
- c. Leave as is.
Recommend: a, because both keys exist today; choose b if you want the 2018 volume listed.


### 216. Deleted sentence on `concrete` (after the `survtmle` chunk, line 499; old line 503)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The pass deleted "For continuous-time problems, `concrete` implements one-step TMLE and supports simultaneous bands over the full CIF curve." Verified against `git show HEAD`; the same content is at lines 387, 741, and 754 to 756, and in the glossary at line 1530.
- a. Keep the deletion.
- b. Restore the sentence after the chunk that ends at line 499.
Recommend: a, because the sentence is stated in four other places, one of them a subsection of its own.


### 217. Deleted closing line of the regulatory-documents callout (lines 1421 to 1423; old line 1431)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The pass deleted the callout's last line and moved its instruction into the lead-in to the example. Verified against `git show HEAD`.
- a. Keep the new wording: "Instead, write one short paragraph that names every intercurrent event and its handling strategy, for example:" with nothing after the example.
- b. Restore the original lead-in "Instead, write something like:" and the closing line "One short paragraph naming every intercurrent event and its handling strategy is worth more than any amount of post-hoc methods detail."
Recommend: a, because the instruction now comes before the example it describes, and the comparison with "post-hoc methods detail" added no instruction.


## 03-06-rwd-meets-rct-hybrid-designs.qmd


### 218. "Target population" in assumption 4 (line 122)

Issue: The formula is $E(Y_a \mid S = 1, W) = E(Y_a \mid W)$, which compares the trial with the trial and external data combined, but the gloss says "the same in the trial and the target population". Line 84 uses "target" for the effect in the trial-eligible population, and the transportability section uses "target population" (37 uses in the chapter) for the population a result is transported to. The next sentence of the same item already speaks of "trial participants and real-world patients".
- a. "The conditional mean outcome under each treatment is the same in the trial and in the external data." (Equivalent to the formula wherever external patients exist, and it matches the next sentence.)
- b. "The conditional mean outcome under each treatment is the same in the trial as in the trial and external data combined." (The formula read literally.)
- c. Leave as is.
Recommend: a, because it removes the clash with "target population" and says what the next sentence goes on to explain.


### 219. Four steps in the list, six in the pseudocode (lines 224 to 265)

**Applied 14 December 2026: option a.**

Issue: Verified. The list (lines 226 to 229) has four steps and the chunk `tmle-transport-pseudo` numbers its comments Step 1 to Step 6 (lines 239 to 263), so "Step 1" is the membership model in the list and "combine the data" in the code, while line 231 says the chunk "gives those steps". List step 4 (average the targeted predictions) has no line in the code.
- a. Renumber the code comments to the list's steps (the chunk is `eval: false`, so nothing is re-run): line 239 "# Combine trial and target population data"; line 243 "# Step 1: Estimate P(S=1 | W), the study membership model"; line 249 "# Step 2: Estimate E(Y | A, W) in the trial only"; line 254 "# Predict both potential outcomes for the target population"; line 260 "# Initial PATE estimate (before the targeting step)"; line 263 "# Step 3: Apply the TMLE targeting (fluctuation) step"; and add after line 264 "# Step 4: Average the targeted predictions over the target population".
- b. Keep the code and change line 231: "The chunk below sketches the procedure as pseudocode. Its comments number six steps, because the code also combines the two datasets and predicts the potential outcomes, and it stops before the targeting step, which is marked but not implemented. The chunk is not run, so no output follows it."
- c. Leave as is.
Recommend: a, because one numbering then serves both the list and the code and no prose has to explain the difference.


### 220. Description of the negative control outcome `Nlt18scale` (line 595)

Issue: The text agrees with the package. `external docs/IORD/EScvtmle-main/R/wash.R` line 32 documents `Nlt18scale` as "Scaled number of household members <= 18 years old", so "$\leq 18$" is right despite the "lt" in the name. The text leaves out "number of", "years old" and the scaling, so "household members $\leq 18$" can be read as a household size.
- a. "`NCO = "Nlt18scale"`: Negative control outcome (the scaled number of household members aged 18 or younger), which the sanitation intervention should not affect."
- b. Leave as is.
Recommend: a, because it matches the package documentation and cannot be misread.


### 221. "The targeting step" when no listed step is a targeting step (line 669)

**Applied 14 December 2026: option a.**

Issue: Verified in the package source (`external docs/IORD/atmle-main/R/atmle.R`): the bias estimate is targeted in a loop (`target_Pi()` and `target_beta_S()`, lines 331 to 392) and the pooled-ATE estimate by `target_beta_A()` (lines 430 to 437). The three listed steps (lines 665 to 667) mention neither, so "The targeting step" has no referent.
- a. "Steps 1 and 2 each end with a targeting step, which makes the final estimator solve the efficient influence function equation."
- b. Leave as is.
Recommend: a, because it tells the reader where the targeting happens and keeps the claim.


### 222. What `nonparametric()` fits, and "same ... Super Learner libraries" (lines 675, 747, 752)

**Applied 14 December 2026: option a.** Checked against version 0.1.0 of the package in `external docs/IORD/atmle-main`, which is the version the chapter's code calls. `atmle` is not installed on this machine. The current GitHub version (0.1.1.9001) exports only `atmle_ate_fusion` and `tmle_pr`, so `atmle()` and `nonparametric()` no longer exist there and the chapter's unrun example would fail against it. That is not fixed here.

Issue: Two statements are wrong, checked against the copy of the package in `external docs/IORD/atmle-main`. First, the libraries differ: `nonparametric()` gets `g_method = "glm"` (line 709) and `atmle()` gets `g_method = sl_lib` (line 726), and the first cannot be changed because `learn_g11W()` accepts only `"glm"` (`R/helper_functions.R` lines 221 to 233). Second, `nonparametric()` is not a pooled estimate without bias correction. It fits $E(Y \mid S, W, A)$, predicts at $S = 1$, and averages over the pooled covariates (`R/nonparametric.R` lines 1 to 2 and 93 to 94; `R/helper_functions.R` lines 161 to 175), so `psi_pooled_W` is a standard TMLE of the RCT-ATE, the target A-TMLE also has. The package README plots it as "Standard TMLE" beside a separate "Pooled-ATE" (`README.md` lines 91 to 96). Line 675 ("a standard TMLE on the pooled data ... they differ in whether the pooling-induced bias is corrected"), line 747 ("the pooled estimate from the standard TMLE") and the printed label at line 752 ("Standard TMLE (pooled, no bias correction)") say otherwise.
- a. Correct all three. Line 675: "The code below fits a standard TMLE of the RCT-ATE with `nonparametric()` and then A-TMLE with `atmle()`. Both calls target the RCT-ATE and use the same dataset, covariates, and Super Learner library for the outcome regressions. `nonparametric()` fits the trial's treatment mechanism by logistic regression, the only `g_method` it accepts, and it uses no working model for the bias:" Line 747: "The code below prints the standard TMLE estimate of the RCT-ATE, then A-TMLE's pooled-ATE estimate, its estimated bias, and the corrected estimate, which is the pooled-ATE estimate minus the estimated bias." Line 752 label: "Standard TMLE of the RCT-ATE (no working model for the bias):".
- b. Fix only the libraries claim at line 675: "Both calls use the same dataset and covariates and the same Super Learner library for the outcome regressions, and they differ in whether the pooling-induced bias is corrected:"
- c. Leave as is.
Recommend: a, because the source contradicts both statements. The chunk is `eval: false` and I read the repository's copy of the source, so confirm against the installed version of `atmle` before you apply it.


### 223. One name for the estimand that ES-CV-TMLE and A-TMLE target (lines 84, 124, 452 to 457, 481 to 493, 651, 807 to 809, 1373)

Issue: This merges the "trial-sample" finding, the five-names finding, and the "trial-eligible population" against "trial population" finding. Current names and counts: "RCT-ATE" 6 (lines 481, 487 twice, 493, 655, 1390); "trial-population effect" 3 (124 twice, 651); "trial-population ATE" 1 (457); "ATE in the trial population" 1 (454); "effect in the trial-eligible population" 2 (84, 452); "trial-sample" effect or estimand 3 (807, 809, 1373). "The trial's treatment effect" no longer occurs. The chapter also defines SATE at line 134 as the effect among enrolled patients, which is what the callout at line 807 calls "trial-sample".
- a. "RCT-ATE" for the target of the two estimators at lines 124 (twice), 454, 457 and 651, written "the RCT-ATE (@sec-naive-pooling)" at the first use before its definition; "SATE" for the effect among enrolled patients (line 807: "consistent for the **SATE** (@sec-transport-targets)"; line 1373: "the distinction between the SATE and the PATE"); line 809 "the trial-sample estimand" becomes "the RCT-ATE"; "trial-eligible population" stays at lines 84 and 452 as plain description.
- b. "Trial-population ATE" everywhere, dropping the label "RCT-ATE". This needs the formula at line 484 changed to condition on $S = 1$ (see the next decision, option b).
- c. Leave as is.
Recommend: a, because "RCT-ATE" and "SATE" are the two names the chapter already defines with a formula, and the other four are paraphrases of them.


### 224. Which covariate distribution the RCT-ATE averages over (lines 481 to 485)

**Applied 14 December 2026: option a.** Only the two added sentences; the renaming to "RCT-ATE" belongs to decision 223, which is open.

Issue: Line 481 and the formula average the trial's outcome regression "over the covariate distribution of the combined data", and the package agrees (`external docs/IORD/atmle-main/R/nonparametric.R` line 1: "Psi (std. over pooled-covariates)", with a separate "Psi_2 (std. over RCT-covariates)"). Lines 124, 454, 457 and 651 call the same target the effect or ATE "in the trial population", which is the formula with $W$ averaged over $S = 1$ only (the SATE of line 135). The two are the same number only when trial and external patients have the same covariate distribution or the effect does not vary with $W$. So the prose contradicts the chapter's own formula.
- a. Keep the formula and add after it: "This is the trial's conditional effect averaged over everyone in the combined data. It equals the SATE of @sec-transport-targets when the trial and the external patients have the same covariate distribution, or when the effect does not vary with $W$." Use "RCT-ATE" where the chapter now says "trial-population" (previous decision, option a).
- b. Change the estimand to the trial population. Line 481: "takes the outcome regression from the trial alone ($S = 1$) and averages it over the covariate distribution of the trial:" with the formula "$\Psi(P_0) = E\big[E(Y \mid S = 1, W, A = 1) - E(Y \mid S = 1, W, A = 0) \mid S = 1\big]$". This no longer matches what `atmle()` and the `psi_pooled_W` output of `nonparametric()` estimate.
- c. Leave as is.
Recommend: a, because the formula matches the software and one added sentence tells the reader how it relates to the effect among enrolled patients.


### 225. Does A-TMLE's gain depend on the size of the bias (lines 653, 798, 1411)

**Applied 14 December 2026: option a.** The published paper (`external docs/advanced tmle/10.1515_jci-2024-0025.pdf`) says the gains are primarily driven by the complexity of the bias working model rather than the bias magnitude.

Issue: Line 653 says the gain depends on the complexity of the bias, "not only on its magnitude". Lines 798 and 1411 say "not on how large" it is, and lines 661 and 1392 say a small working model captures "even a large bias". Could not verify from the source which the paper says (the PDF in `external docs` could not be opened here).
- a. Line 653: "How much precision A-TMLE gains depends on the **complexity** of the bias, not on its magnitude."
- b. Line 798: "its efficiency gain depends on how complex the bias is, not only on how large the bias is". Line 1411: "A-TMLE's efficiency gain depends on how complex the bias is, not only on how large it is."
- c. Leave as is.
Recommend: a, because four of the five statements, including the cited one at line 798, already say the size does not matter. The choice turns on the paper, which only you can check.


### 226. "Instead of testing a global null" (line 798)

**Applied 14 December 2026: option a.**

Issue: The chapter describes ES-CV-TMLE as a selector that minimizes cross-validated bias squared plus variance (lines 513 to 514 and 522 to 523), and the package documentation describes it the same way (`external docs/IORD/EScvtmle-main/R/EScvtmle.R` lines 57 to 60). No test of a null hypothesis appears anywhere else in the chapter, so the phrase has nothing to refer to.
- a. "Because A-TMLE learns the bias function, its efficiency gain depends on how complex the bias is, not on how large the bias is [@vanderlaan2024atmle]."
- b. "Because A-TMLE learns the bias function, where ES-CV-TMLE makes one pool-or-not choice in each fold, its efficiency gain depends on how complex the bias is, not on how large the bias is [@vanderlaan2024atmle]."
- c. Leave as is.
Recommend: a, because the sentence needs no contrast to make its point, and the bullet above it already describes the binary choice.


### 227. "In the last three estimators" (line 1088)

**Applied 14 December 2026: option a.**

Issue: Verified against chunk `twin-repeated` (lines 1064 to 1069). The loop's four estimators are, in order, the difference in means, the twin as the control outcome, the twin corrected by the concurrent controls, and the logistic regression on the twin. The last three include the twin as the control outcome, which line 1086 reports as biased (the code drops it with `perf$bias[-2]`). The sentence is true of the last two.
- a. "In the last two estimators, the twin enters as a fixed function of $W$ and randomization identifies the effect, so a miscalibrated twin costs precision and does not bias the estimate."
- b. "In the twin corrected by the concurrent controls and in the logistic regression on the twin, the twin enters as a fixed function of $W$ and randomization identifies the effect, so a miscalibrated twin costs precision and does not bias the estimate."
Recommend: a, because it is a one-word correction of a verified error.


### 228. Concurrent controls "to fit, check, and correct the twin" (line 1088)

**Applied 14 December 2026: option a.**

Issue: Verified. The twin is fitted on the historical controls (`twin_fit <- earth(Y ~ W1 + W2 + W3, data = hist_ctrl, ...)`, line 921), and line 856 says it "is fitted on independent historical data". The concurrent controls estimate the mean residual and fit the trial's outcome regression (last row of @tbl-twin-uses, line 866).
- a. "and the trial still needs enough concurrent controls to check and correct the twin, or to fit the outcome regression that uses it."
- b. "and the trial still needs enough concurrent controls to check and correct the twin."
- c. Leave as is.
Recommend: a, because it matches the last row of the table and removes the wrong "fit".


### 229. "Confirm" overlap, followed by four steps that create it (line 1303)

Issue: The sentence tells the reader to confirm adequate overlap, and the four steps that follow (lines 1305 to 1308) match patients to produce overlap. The heading is "Pre-processing: Matching for overlap".
- a. "ES-CV-TMLE and A-TMLE need adequate covariate overlap between the RCT and RWD populations. One way to improve overlap before you apply them is to match, in four steps:"
- b. The line editor's version, which adds a condition: "Before applying ES-CV-TMLE or A-TMLE, confirm that the RCT and RWD populations have adequate covariate overlap. If overlap is poor, one way to improve it is to match, in four steps:"
- c. Leave as is.
Recommend: a, because it says what the steps do and adds no condition you did not state.


### 230. "Appropriate when" bullets repeated, negated, in the callout (lines 1339 to 1358)

Issue: Verified. Four of the five bullets (confounders measured, compatible outcome definitions, overlap, underpowered trial) return in the callout as their opposites, each with its consequence. Only "RWD is of reasonable quality" is not repeated.
- a. Replace the five bullets and their stem (lines 1339 to 1345) with one sentence, and keep the callout: "Hybrid designs suit a trial that is underpowered or narrow in scope, when RWD of reasonable quality are available and none of the conditions in the callout below applies."
- b. Leave as is (a checklist, then what goes wrong when an item fails).
Recommend: a, because the callout carries everything the bullets say plus the consequence of each failure.


### 231. "More bias than it resolves" (line 1352)

Issue: Borrowing is described elsewhere as a way to reduce variance (line 1332: "introducing bias rather than reducing variance"), so it has no bias to resolve.
- a. "borrowing from RWD can cost more in bias than it gains in precision."
- b. Leave as is.
Recommend: a, because it names the two quantities the chapter trades against each other.


### 232. "Audit trail requirements in pre-specified analyses" (line 1375)

**Applied 14 December 2026: option b.** Confirmed in the guidance: it asks for the protocol to be finalized before the trial starts and recommends audit trails that track access to the data sources and the analyses run on them.

Issue: The phrase can mean requirements that apply to a pre-specified analysis or requirements stated in one. Could not verify from the source what the guidance says.
- a. "The FDA guidance on externally controlled trials sets out what the audit trail of a pre-specified analysis should contain [@fda2023external]."
- b. "The FDA guidance on externally controlled trials covers pre-specification of the analysis and audit trails [@fda2023external]."
- c. Leave as is.
Recommend: b, because it commits to the least about a document I could not check. Choose a if that is what the guidance does.


### 233. Names for $P(S = 1 \mid W)$ (lines 199 to 448, 741, 1177 to 1418)

Issue: Counts: "study membership" (model or probability) 12, all in the transportability section and the summary; "trial enrollment score" 7 plus the short form "enrollment score" 2, all in the pooling sections; "study enrollment score" 1 (line 741); "probability of trial membership" 2 in chunk code (caption line 277, axis label line 314); "source membership model" 1 (code comment, line 1181). The pass kept one name per half of the chapter, and nothing tells the reader the two names are one quantity. The package calls it "trial enrollment probabilities" (`atmle.R` line 74).
- a. Keep the two names, link them once, and fix the stray. Line 1177: "we model the trial enrollment score, the probability of being in the RCT given the covariates, which @sec-transport-methods called the probability of study membership." Line 741: "study enrollment score" becomes "trial enrollment score".
- b. One name throughout, "trial enrollment score": replace "study membership model" and "probability of study membership" at the 12 places in lines 175 to 448 and 1389, the caption and axis label at lines 277 and 314, and line 741.
- c. Leave as is.
Recommend: a, because two edits remove the reader's doubt and "study membership" reads better where the comparison group is a target population that nobody enrolled.


### 234. "External data" and "RWD" (lines 529 to 643 and throughout)

Issue: Counts: "RWD" 81, "external data" 45, "real-world data" 2. In the WASH example Study 2 is external but randomized (line 534), yet the text says "folds that included the RWD" (line 598). The package's printout itself says "RWD included in X% of folds" (frozen output of the two `ES.cvtmle` chunks; `EScvtmle.R` line 294).
- a. Add one sentence after the last sentence of line 537: "The package calls any external dataset RWD, so its printout reports the share of folds that included the "RWD" even when the external data are randomized, as Study 2 is." Leave the rest.
- b. Use "external data" in the ES-CV-TMLE and A-TMLE sections wherever the source need not be observational (for example line 598: "the percentage of folds that included the external data, which the printout calls RWD"), and keep "RWD" for the claims database, the applied example, and quoted printout.
- c. Leave as is.
Recommend: a, because the mismatch a reader will notice is between the printout and Study 2, and one sentence explains it.


### 235. "Outcome model" and "outcome regression" (lines 122, 500, 661)

Issue: Counts: "outcome regression" 22, "outcome model" 11. The notation appendix separates them (notation.qmd line 67: the outcome regression is the function, "which the outcome model estimates"). Three uses of "outcome model" mean the true function: line 122 ("the outcome model differs between the trial and real-world settings"), line 500 ("If the RWD outcome model differs from the RCT's") and line 661 ("the trial and external outcome models"). The other eight are fitted models.
- a. Change those three to "outcome regression": line 122 "the outcome regression differs between the trial and real-world settings"; line 500 "If the outcome regression in the RWD differs from the RCT's"; line 661 "the discrepancy between the trial and external outcome regressions".
- b. Leave as is.
Recommend: a, because it applies the distinction the notation appendix already makes.


### 236. Symbol $R$ for the number of simulated trials (line 1049)

**Applied 14 December 2026: option c.**

Issue: The pass introduced $R$. It is used only in this sentence (the code calls it `n_rep`), and the formulas match the code (`sqrt(n_rep)`, `sqrt(2 * (n_rep - 1))`, lines 1076 to 1081). In the notation appendix $R$ is the missingness indicator of @sec-missing-data. The original words "the square root of twice the number of trials less one" can be read as $2R - 1$ or $2(R - 1)$.
- a. Keep the new wording: "With $R$ simulated trials, it is the empirical SE divided by $\sqrt{R}$ for the bias, the empirical SE divided by $\sqrt{2(R - 1)}$ for the empirical SE, and $\sqrt{p(1-p)/R}$ for a coverage of $p$."
- b. Restore the original: "For the bias, this is the empirical SE divided by the square root of the number of trials. For the empirical SE, it is the empirical SE divided by the square root of twice the number of trials less one. For a coverage $p$ it is $\sqrt{p(1-p)}$ divided by the square root of the number of trials."
- c. Keep the formulas and tie the symbol to the code: "With $R$ simulated trials (`n_rep` in the code), it is the empirical SE divided by $\sqrt{R}$ for the bias, the empirical SE divided by $\sqrt{2(R - 1)}$ for the empirical SE, and $\sqrt{p(1-p)/R}$ for a coverage of $p$."
Recommend: c, because the formulas remove the ambiguity of the original and the parenthesis keeps $R$ from being taken for the appendix's missingness indicator.


### 237. Three bulleted openings turned into sentences (lines 40, 44, 48)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The pass replaced three stem-plus-bullets lists in "Why combine RCT and RWD?" with sentences. No content was dropped. "Be more adherent and monitored" became "more adherent and more closely monitored".
- a. Keep the sentences, for example line 40: "Trials may be underpowered for rare safety endpoints, for important subgroups, and for long-term secondary endpoints."
- b. Restore the bullets, for example "Trials may be underpowered for:" followed by "Rare safety endpoints", "Important subgroups", "Long-term secondary endpoints".
Recommend: a, because each list held three short phrases that read as one sentence.


### 238. Three notations for the potential outcome (lines 114 to 122, 135 to 187, 487, 822 to 854)

Issue: The chapter writes $Y_a$ (lines 114, 116, 122, 487), $Y^a$ or $Y^{a=1}$ (lines 135, 139, 156, 173, 187) and $Y(a)$ (lines 822, 825, 854), and line 822 says "We keep the chapter's notation" while introducing $Y(a)$. Across the live book $Y(a)$ is the main form (13 chapters, plus the glossary and the assumptions table of the notation appendix); $Y_a$ occurs only here.
- a. Write $Y(a)$ throughout the chapter (nine lines of math: 114, 116, 122, 135, 139, 156, 173, 187, 487), and drop "and $Y_a$ (@sec-hybrid-designs)" from notation.qmd line 51.
- b. Keep the math and correct the sentence at line 822: "We keep the chapter's notation for the data, with $S = 1$ for the trial and $S = 0$ for the historical source, $W$ for the baseline covariates, $A$ for the randomized treatment, and $Y$ for the outcome, and we write the potential outcome under treatment $a$ as $Y(a)$."
- c. Leave as is.
Recommend: a, because the sentence at line 822 then becomes true and the chapter matches the rest of the book.


### 239. "Built for the case where it fails" and "Neither method relaxes assumption 4" (line 124)

**Applied 14 December 2026: option a.**

Issue: The paragraph says the two estimators "are built for the case where it fails" and ends "Neither method relaxes assumption 4, but each limits how much a violation of it distorts the estimate". A reader takes "built for the case where it fails" to mean the methods do not need the assumption, which is what "relaxes" usually means. The original had the same two statements.
- a. Drop the clause: "Each limits how much a violation of assumption 4 distorts the estimate of the trial-population effect."
- b. Say what you meant by "relaxes": "Neither method makes assumption 4 hold, but each limits how much a violation of it distorts the estimate of the trial-population effect."
- c. Leave as is.
Recommend: a, because the paragraph has already said the methods are built for a violation, and the clause adds only the apparent contradiction. What "relaxes" was meant to rule out is yours to say.


### 240. "Three mechanisms" or two (lines 148 to 160)

**Applied 14 December 2026: option a.**

Issue: Verified. The "Covariate shift" subsection (line 160) opens "Covariate shift is the case just described", that is, the case in the last sentence of "Effect modification across populations" (line 156). The third mechanism is the second restated. The "#### Covariate shift" heading has no label, and nothing in the book links to its anchor.
- a. Line 148: "Two mechanisms drive SATE and PATE apart:". Delete the "#### Covariate shift" heading and keep its paragraph as the last paragraph of "Effect modification across populations".
- b. Leave as is.
Recommend: a, because the count then matches the content and no sentence is lost.


### 241. IOSW callout: "both problems concern how much information" (line 209)

**Applied 14 December 2026: option a.**

Issue: The callout names two problems: a wrong study membership model, which it says biases the estimate, and extreme weights, which inflate variance. The last sentence then says both concern "how much information the reweighted trial carries", which fits the second and not the first.
- a. "Randomization handles confounding inside the trial, so neither of these is a confounding problem."
- b. "Randomization handles confounding inside the trial, so neither of these is a confounding problem. The first comes from a wrong model for study membership, and the second from how little information the reweighted trial carries about the target population."
- c. Leave as is.
Recommend: a, because it keeps the point of the sentence (this is not confounding) and drops the part that is wrong for the first problem.


### 242. Double robustness made conditional on the identification conditions (line 1197)

**Applied 14 December 2026: option a.**

Issue: "If the RWD has no unmeasured confounding and the sources share one treatment effect, the estimator is doubly robust and its confidence interval ... is valid." Double robustness and the influence-function interval are properties of the estimator for its statistical estimand, and they do not depend on those two conditions. The conditions are what give the estimate a causal reading. Line 1217 ("Under the two conditions named above") depends on this sentence.
- a. "The estimator is doubly robust, and its confidence interval is based on the influence function. The estimate has a causal reading for the pooled population only if the RWD has no unmeasured confounding and the sources share one treatment effect." (Line 1217 still works.)
- b. Leave as is.
Recommend: a, because it puts the two conditions on the causal reading, where line 1217 already puts them.


## 03-14-identification-beyond-exchangeability.qmd


### 243. "The instrument's own conditions cannot be checked against the data" (line 75)

**Applied 14 December 2026: option a.**

Issue: Relevance, one of the three conditions named at line 49, is an association between instrument and treatment and can be checked. The same paragraph goes on to discuss a weak instrument, and the next sentence names only the exclusion restriction and independence.
- a. "The second cost is that the exclusion restriction and independence cannot be checked against the data."
- b. "The second cost is that two of the instrument's three conditions, the exclusion restriction and independence, cannot be checked against the data. Relevance can be checked, because it is an association between the instrument and treatment."
- c. Leave as is.
Recommend: a, because it limits the claim to the two conditions the next sentence is about.


### 244. Completeness conditions: "hard to verify" or "untestable" (lines 124, 136)

**Applied 14 December 2026: option a.**

Issue: Line 124 says the completeness conditions "are themselves untestable". Line 136 says proximal inference depends "on completeness conditions that are hard to verify", which is weaker.
- a. Line 136: "on completeness conditions that cannot be tested".
- b. Line 124: "and they are hard to verify".
- c. Leave as is.
Recommend: a, because line 124 is where the conditions are explained and line 138 calls every assumption in the chapter untestable.


### 245. "Conditional exchangeability" and "falsification test" as the chapter's terms (lines 13, 43, 108, 110, 138, 140, 146, 182)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The pass replaced "the no-unmeasured-confounding assumption" with "conditional exchangeability" (now 10 uses; line 11 gives the assumption that name) and "falsification check", "device" and "diagnostic" with "falsification test" (now 6 uses; the diagnostics chapter uses "falsification test"). The subtitle in the YAML header (line 2) still says "no unmeasured confounding".
- a. Keep the new wording, for example line 13: "Each one replaces conditional exchangeability with a different structural assumption that may be easier to defend in the problem at hand."
- b. Restore the original, for example line 13: "Each one trades the no-unmeasured-confounding assumption for a different structural assumption that may be easier to defend in the problem at hand.", and "falsification device" at line 110.
- c. Keep the new wording and tie it to the subtitle once, at line 13: "Each one replaces conditional exchangeability, the assumption of no unmeasured confounding, with a different structural assumption that may be easier to defend in the problem at hand."
Recommend: a, because line 11 already defines the term in plain words two sentences earlier.


### 246. "When the effect varies across patients, they are not" (line 100)

**Applied 14 December 2026: option a.**

Issue: Two sentences earlier the paragraph says the local effect is not "in general" the population average. The last sentence says that when the effect varies the two "are not" the same, which is stronger: they can coincide when the effect among compliers happens to equal the average.
- a. "When the effect varies across patients, the two can differ."
- b. Leave as is.
Recommend: a, because it agrees with "in general" and is true in every case.


## 04-03-case-study-synthesis.qmd


### 247. Heading says "time-dependent", body says "time-varying" (line 41)

**Applied 14 December 2026: option a.**

Issue: Across the live book "time-varying" has 105 uses and "time-dependent" 6, three of which are this heading, the title of 03-07 and its row in the index table. The heading has no `{#sec-}` label, and nothing in the book links to its anchor.
- a. "## Why time-varying confounding required longitudinal methods" (the anchor changes; no link depends on it).
- b. Leave as is until the title of 03-07 is decided, and change both together.
Recommend: a, because the body of this chapter and nearly all of the book say "time-varying", and the change breaks no link.


### 248. Four names for the cohort (lines 11, 27, 54, 75)

**Applied 14 December 2026: option a.** Line 31 was changed as well, as the option says, because the long form of HAART moved up to line 27.

Issue: "the antiretroviral therapy cohort" (line 11), "the simulated longitudinal HIV antiretroviral therapy cohort" (27), "The HIV and HAART example" (54), "the HAART case study" (caption, 75). Across the live book "HAART cohort" has 26 uses, and it is the name in the notation appendix and the brief.
- a. "HAART cohort" throughout. Line 11: "as it was applied to the HAART cohort". Line 27: "one running example, the simulated cohort of people living with HIV who may start highly active antiretroviral therapy (the HAART cohort) [@vanderwal2011ipw], together with chapter-specific simulations". Line 31 then says "as the effect of HAART". Line 54: "The HAART example is typical of a pattern that recurs across clinical medicine." Caption (chunk option): "Comparison of approaches for the HAART cohort".
- b. Leave as is.
Recommend: a, because one name lets the reader see that the closing chapter is about the cohort used since the start.


### 249. Objective refers to "the final estimate" (line 13)

**Applied 14 December 2026: option a.**

Issue: Verified. The chapter has one chunk, the table of approaches at line 73, and reports no estimate, so "the final estimate" has nothing to refer to.
- a. "Name what would have to be true for an estimate of the protocol's effect to carry a causal reading"
- b. Leave as is.
Recommend: a, because it keeps the objective and matches what the chapter contains (line 94 discusses the assumptions behind such an estimate).


### 250. "Estimators of that estimand" against "without estimating the protocol's effect" (lines 37, 39)

**Applied 14 December 2026: option a.**

Issue: Line 37 says "only then did we fit estimators of that estimand", where the estimand is the protocol's. Line 39 says those three analyses were point-treatment analyses of a snapshot and "demonstrated the methods without estimating the protocol's effect". The original said the same ("estimators of it").
- a. Line 37: "We fixed the estimand and those assumptions first, and only then did we fit estimators." (Line 39 then says what those first estimators estimated.)
- b. Line 37: "We fixed the estimand and those assumptions first, and only then did we fit estimators, starting with a point-treatment version of the question."
- c. Leave as is.
Recommend: a, because it removes the claim that line 39 takes back and leaves the correction where it already is.


## glossary.qmd


### 251. "Near-positivity violations" in the C-TMLE entry (line 82)

**Applied 14 December 2026: option a.**

Issue: The Positivity entry (line 68) defines "practical" and "structural" violations, and the Clever covariate entry (line 80) now says "a practical positivity violation". The C-TMLE entry still says "Useful under near-positivity violations."
- a. "Useful under practical positivity violations."
- b. Leave as is.
Recommend: a, because it is the term the glossary defines two entries earlier.


### 252. "Without sample-splitting" in the HAL entry (line 96)

**Applied 14 December 2026: option a.**

Issue: The CV-TMLE and Donsker entries (lines 84, 88) say "cross-fitting". The book treats the two as one thing: 02-03-doubly-robust-tmle.qmd line 363 writes "**Cross-fitting** (sample splitting)". Across the live book "cross-fitting" has 54 uses and "sample splitting" or "sample-splitting" 14.
- a. "A non-parametric estimator that is guaranteed to converge fast enough for TMLE to be efficient without cross-fitting."
- b. Leave as is, if you mean a procedure other than cross-fitting.
Recommend: a, because the neighboring entries use "cross-fitting" for the device this entry says HAL makes unnecessary. Only you know whether a different procedure was meant.


### 253. Why the handbook says HAART (line 132)

**Applied 14 December 2026: option b.**

Issue: The original said "the literature this dataset comes from". The cohort is simulated: 00-case-study.qmd line 55 calls it "a *simulated* cohort (not a prospective study) built to reproduce the structure of real HIV cohorts used in the marginal structural model literature". The pass wrote "the literature behind the case-study cohort", which is vague about that.
- a. Keep the new wording: "The handbook uses HAART throughout because the literature behind the case-study cohort uses it, although the term is now historical."
- b. "The handbook uses HAART throughout because the simulated case-study cohort (`haartdat`) and the marginal structural model literature it is built to reflect use the term, although it is now historical."
- c. Restore the original: "HAART is the historical term from the cohort era and is used throughout because the literature this dataset comes from uses it."
Recommend: b, because it says what the case-study page says about where the cohort comes from.


### 254. Causal gap "is nonzero whenever an identification assumption fails" (line 22)

**Applied 14 December 2026: option a.**

Issue: The claim is stronger than needed. When an assumption fails the gap is usually nonzero, but biases can cancel, so "whenever" is not true in every case.
- a. "The two are equal when the identification assumptions hold, and they can differ when one fails."
- b. Leave as is.
Recommend: a, because it is true in every case and the entry loses nothing.


### 255. Semicolon joining two clauses in the Positivity entry (line 68)

**Applied 14 December 2026: option a.**

Issue: "*Practical* positivity violations occur when this probability is technically nonzero but extreme; *structural* violations occur when it is exactly zero by design or definition."
- a. "*Practical* positivity violations occur when this probability is technically nonzero but extreme. *Structural* violations occur when it is exactly zero by design or definition."
- b. Leave as is.
Recommend: a, because the two definitions are separate sentences and this is the glossary's only semicolon.


## notation.qmd


### 256. Coding of the censoring indicator $C$ (line 22)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The pass wrote "Equals 1 for a patient lost to follow-up", which the original did not state. Verified against the chapters that give a coding: 00-case-study.qmd line 79 ("`dropout` | Censoring indicator: 1 if patient dropped out"), 02-04-superlearner.qmd lines 525 to 528 (the censoring model is $P(C = 0 \mid A, W)$, "the probability of remaining under observation"), and 05-01-applied-lmtp-workflow.qmd line 51 (`lmtp`'s indicator is "coded 1 if the patient is still observed"). All three agree with the new entry. 03-07 line 122 ("Still in study? | Censoring $C_t$") gives no coding.
- a. Keep the new wording: "Equals 1 for a patient lost to follow-up before the outcome is observed."
- b. Restore the original: "Marks a patient lost to follow-up before the outcome is observed."
- c. State both values: "Equals 1 for a patient lost to follow-up before the outcome is observed and 0 for a patient who stays under observation."
Recommend: a, because it agrees with every chapter that states the coding, and the `lmtp` remark that follows needs a stated coding to reverse.


### 257. TMLE entry: "its estimate stays in the valid range of the parameter" (line 99)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The original said TMLE "updates the outcome model and stays in the valid range", with no subject for "stays". The pass supplied "its estimate" and "of the parameter".
- a. Keep the new wording: "A doubly robust substitution estimator: it updates the outcome model, and its estimate stays in the valid range of the parameter (@sec-doubly-robust-tmle)."
- b. Restore the original: "A doubly robust substitution estimator that updates the outcome model and stays in the valid range (@sec-doubly-robust-tmle)."
- c. Give the example: "A doubly robust substitution estimator: it updates the outcome model, and its estimate stays in the valid range of the parameter, so an estimated risk stays between 0 and 1 (@sec-doubly-robust-tmle)."
Recommend: a, because it says what stays in range and adds nothing else.


### 258. $\Psi$ row: "target parameter", "estimand mapping", "statistical estimand" (line 72)

**Applied 14 December 2026: option a.**

Issue: The Name column says "Estimand mapping", the Plain meaning says "target parameter" (twice), and the glossary defines "statistical estimand" (line 20) and has no entry for "target parameter". Across the live book "statistical estimand" has 34 uses and "target parameter" 11.
- a. Say once that they are the same: "$\Psi$ maps a data distribution to the target parameter (the statistical estimand), and $\hat\Psi$ is the estimate of that parameter from the sample."
- b. Use the glossary's term in the row: "$\Psi$ maps a data distribution to the statistical estimand, and $\hat\Psi$ is the estimate of it from the sample. Most chapters write the statistical estimand as lowercase $\psi$, with true value $\psi_0=\Psi(P_0)$ and estimate $\hat\psi$."
- c. Leave as is.
Recommend: a, because the chapters use both terms and the row is where a reader would look to connect them. This assumes the two are synonyms in the book, which is yours to confirm.


### 259. Semicolons joining clauses in the $D(O)$ and estimate-marking rows (lines 73, 75)

**Applied 14 December 2026: option a.**

Issue: Line 73 has "...and $D^*$ (@sec-tte-competing); in code it is often stored as `EIC` or `IC`." Line 75 has "A hat or a subscript $n$ marks a fitted estimate (...); a subscript 0 marks the true value (...); a star marks the fit after targeting." Six other cells in the tables use a semicolon the same way (lines 51, 54, 56, 68, 71, 84).
- a. Rewrite the two rows. Line 73: "Also written $D_i$ for patient $i$ and $D^*$ (@sec-tte-competing). In code it is often stored as `EIC` or `IC`." Line 75: "A hat or a subscript $n$ marks a fitted estimate ($\hat g$, $\hat\psi$, $P_n$), a subscript 0 marks the true value ($\bar Q_0$, $g_0$, $\psi_0$, $P_0$), and a star marks the fit after targeting."
- b. Leave all of them: table cells are compressed, and the semicolons separate short notes.
Recommend: a, because the two rows hold full sentences. The six shorter cells can stay.


## anotated_bibliography.Rmd


### 260. Target trial entry (line 28)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The pass replaced "a cornerstone idea for translating causal inference to observational study design" with a statement of what target trial emulation is. The new text agrees with the glossary's Target trial entry (glossary.qmd line 56).
- a. Keep the new wording: "Defines target trial emulation, in which you write the protocol of the randomized trial that would answer your question and then design the observational study to emulate it."
- b. Restore the original: "Defines target trial emulation, a cornerstone idea for translating causal inference to observational study design."
Recommend: a, because it tells the reader what the paper is about and the original only praised it.


### 261. E-value entry (line 80)

**Applied 14 December 2026: option b.**

Issue: The pass wrote "measures how robust an estimate is to unmeasured confounding and is expressed on the risk ratio scale" and held back the fuller definition as added content. The glossary already carries that definition (glossary.qmd line 120), so using it adds nothing new to the book.
- a. Keep the new wording: "Introduces the E-value, which measures how robust an estimate is to unmeasured confounding and is expressed on the risk ratio scale."
- b. Use the glossary's definition: "Introduces the E-value, the minimum strength of association, on the risk ratio scale, that an unmeasured confounder would need with both treatment and outcome to explain away an observed effect."
- c. Restore the original: "Introduces E-values for quantifying robustness to unmeasured confounding on the risk ratio scale."
Recommend: b, because it says what the number is, in words the book already uses.


### 262. Three openers for one job (lines 45, 48, 64)

**Applied 14 December 2026: option a.**

Issue: Current openers: "Introduces" (lines 22, 51, 57, 70, 80), "The original ... paper." (lines 45, 48), and "The paper that introduced" (line 64). "The paper introducing" no longer occurs.
- a. Change line 64 only: "Introduces marginal structural models and IPTW for longitudinal data with time-varying confounding." Keep "The original propensity score paper." and "The original TMLE paper.", which say something more (that the paper came first).
- b. Change all three: line 45 "Introduces the propensity score. It proves the balancing property ..."; line 48 "Introduces TMLE and the targeting step that makes substitution estimators doubly robust and efficient."; line 64 as in a.
- c. Leave as is.
Recommend: a, because one edit leaves two openers, each with its own meaning.


## other_resources.Rmd


### 263. Typed reference "(Mertens and colleagues)" (line 35)

**Applied 14 December 2026: option b.**

Issue: The scoping review is named in words with no citation. `book.bib` has no entry for it (the only first-author Mertens key is `mertens2026cleantmle`, a different work).
- a. Cite it by key: "see the TMLE software scoping review [@key]". Needs a Zotero entry.
- b. Delete the sentence until the review has a reference a reader can follow.
- c. Leave as is.
Recommend: a, because the sentence sends the reader to a source and gives no way to find it. Whether the review is public yet is yours to say; if it is not, choose b.


### 264. Reading of "channel" (line 35)

**Applied 14 December 2026: option a.** Kept as the pass left it; no further edit.

Issue: The original said "Maintenance and channel status below are current as of mid-2026". The pass read "channel" as the distribution channel and listed the ones the entries name.
- a. Keep the new wording: "For each package below we give the maintenance status and the distribution channel (CRAN, GitHub, r-universe, Bioconductor, or PyPI), both current as of mid-2026."
- b. Restore the original: "Maintenance and channel status below are current as of mid-2026; because that status is the most perishable part of any software list, confirm a package's version and channel before relying on it."
Recommend: a, because the five channels listed are the ones the entries name (lines 37 to 61).


### 265. `origami`, `hal9001` and the tlverse (lines 21, 57)

**Applied 14 December 2026: option a.**

Issue: Line 21 lists `origami` and `hal9001` as part of the tlverse ecosystem ("`sl3`, `tmle3`, `origami`, `hal9001`"). Line 57 presents them first and then says "The tlverse ecosystem (`sl3`, `tmle3`) ties these together", which places them outside it and does not say how they are tied. Could not verify from the source how `sl3` and `tmle3` use the three packages.
- a. State membership only, as line 21 does: "`hal9001` and `origami` are part of the [tlverse](https://github.com/tlverse) ecosystem, with `sl3` for Super Learner and `tmle3` for TMLE."
- b. Delete the sentence. Line 21 already describes the ecosystem.
- c. Leave as is.
Recommend: a, because it agrees with line 21 and claims nothing about how the packages depend on one another.


### 266. Heading says "free online" (line 12)

**Applied 14 December 2026: option a.** Both Springer pages offer the books for purchase or institutional login.

Issue: The two Springer links at line 15 may not be open access. Could not verify (no web access in this check). The *What If* entry says its PDF is free, and the Kennedy review is on arXiv. The heading has no `{#sec-}` label, and nothing in the book links to its anchor.
- a. "## Foundational textbooks" (the anchor changes; no link depends on it). The entries that are free already say so or link to arXiv.
- b. Leave as is, after you confirm that both Springer books open without a subscription.
Recommend: a, because the heading then makes no claim that one entry may break.


### 267. Semicolons joining clauses in the software list (lines 39, 48, 61)

**Applied 14 December 2026: option a.**

Issue: Three entries join two statements with a semicolon.
- a. Rewrite them. Line 39: "[`tmle`](https://cran.r-project.org/package=tmle): the reference implementation, for the point-treatment ATE, risk ratio, odds ratio, and marginal structural model parameters." Line 48: "Both are archived from CRAN and now install from GitHub. `lmtp` is the maintained CRAN alternative for survival with competing risks." Line 61: "[`causalml`](https://pypi.org/project/causalml/) and [`zEpid`](https://pypi.org/project/zepid/) offer point-treatment TMLE for the ATE, and [`pytmle`](https://pypi.org/project/pytmle/) covers survival and competing risks."
- b. Leave as is.
Recommend: a, because each rewrite is a plain sentence and no information changes.


### 268. Topics of the Coursera course (line 26)

**Applied 14 December 2026: option c.** Wording changed after reading the syllabus: "confounding, matching and propensity scores, IPTW, and instrumental variables". The course page lists modules on causal effects, confounding and directed acyclic graphs, matching and propensity scores, IPTW, and instrumental variables. "Free" was kept as written; the page shows a "Join for Free" button but does not say the whole course is free.

Issue: The pass changed "confounding, IPW, and g-methods" to "confounding, IPTW, and other g-methods". The line editor recalls that the course covers matching, propensity scores, IPTW and instrumental variables, in which case "other g-methods" is wrong. I could not check the syllabus (no web access in this check), so neither version is verified.
- a. Keep the new wording: "Free Coursera course for epidemiologists on confounding, IPTW, and other g-methods (Jason Roy)."
- b. Restore the original list: "Free Coursera course for epidemiologists on confounding, IPW, and g-methods (Jason Roy)."
- c. Name only the two topics both versions and the editor's recollection agree on: "Free Coursera course for epidemiologists on confounding and IPTW (Jason Roy)."
Recommend: c, because it cannot be wrong about the syllabus. Choose a if you know the course teaches g-computation or g-estimation.


### 269. What `ltmle` reports (line 41)

**Applied 14 December 2026: option c.** Confirmed in the help page of `ltmle` 1.3.0: TMLE and IPTW both run by default, and `gcomp = TRUE` runs g-computation instead of TMLE.

Issue: The entry says `ltmle` "reports the g-computation and IPTW estimates alongside the TMLE estimate". The line editor recalls that `gcomp = TRUE` returns the g-computation estimate in place of the TMLE estimate. No live chapter uses or describes `gcomp`: the only uses of the fitted object are `summary(result)`, whose frozen output prints "Estimator:  tmle" (03-09-illustrated-ltmle), and `fit$estimates["tmle"]` (03-04b-interactions-rwe.qmd line 353). Could not verify from the source what else `ltmle` returns.
- a. Drop the sentence: "[`ltmle`](https://cran.r-project.org/package=ltmle): longitudinal TMLE for time-varying treatment and confounding."
- b. Leave as is, after you check `?ltmle`.
- c. If the editor's recollection is right: "It also returns an IPTW estimate, and with `gcomp = TRUE` it returns the g-computation estimate in place of the TMLE estimate." Needs the same check.
Recommend: a, because nothing in the book supports the sentence and the entry is complete without it. Choose b or c once you have checked the help page.


## Captions with a closing phrase attached by a comma


### 270. 00-short-course.qmd, `fig-sc-positivity` (line 562)

**Applied 14 December 2026: option a.**

Issue: "Histogram of the estimated propensity scores for all patients in the HAART cohort, from the Module 2 logistic model."
- a. "Histogram of the propensity scores that the Module 2 logistic model estimates for all patients in the HAART cohort."
- b. Leave as is.
Recommend: a, because the model becomes the subject of "estimates" and the trailing phrase goes.


### 271. 00-case-study.qmd, baseline table (line 152)

**Applied 14 December 2026: option a.**

Issue: "Number of patients, percent female, median age (years), and median CD4 count (cells/µL) at baseline, and the percentages who initiated HAART, died, or dropped out during follow-up, in the simulated HAART cohort."
- a. "The simulated HAART cohort: number of patients, percent female, median age (years), and median CD4 count (cells/µL) at baseline, and the percentages who initiated HAART, died, or dropped out during follow-up."
- b. Leave as is.
Recommend: a, because the reader learns which cohort before the list of seven quantities.


### 272. 01-01-regression-vs-causal.qmd, `tbl-cox-vs-gcomp` (line 148)

**Applied 14 December 2026: option a.**

Issue: "Adjusted Cox hazard ratio for ever versus never initiating HAART, and g-computation estimates of the marginal risk of death over the observed follow-up if everyone versus no one initiated HAART, in the simulated HAART cohort."
- a. "Two analyses of the simulated HAART cohort: the adjusted Cox hazard ratio for ever versus never initiating HAART, and g-computation estimates of the marginal risk of death over the observed follow-up if everyone versus no one initiated HAART."
- b. Leave as is.
Recommend: a, because the cohort moves to the front, and the following sentence ("Both models adjust for ...") still reads on.


### 273. 02-05-advanced-tmle.qmd, estimates table (line 264)

**Applied 14 December 2026: option a.** The figure caption near line 281 got the same second sentence.

Issue: "Three doubly robust estimates of the average treatment effect (ATE) of ever initiating HAART, as a risk difference for death during follow-up (ever minus never initiating), in the HAART cohort, from the same data and nuisance library." The figure caption at line 281 ends the same way ("from three doubly robust estimators with the same data and nuisance library").
- a. "Three doubly robust estimates of the average treatment effect (ATE) of ever initiating HAART in the HAART cohort, as a risk difference for death during follow-up (ever minus never initiating). All three use the same data and nuisance library."
- b. Leave as is.
Recommend: a, because the sentence has three trailing phrases and the last one becomes a sentence with a verb. If you take a, give line 281 the same second sentence.


### 274. 03-07-longitudinal-td-confounding.qmd, `fig-dag-step1` (line 259)

**Applied 14 December 2026: option a.**

Issue: "Step 1: Full causal structure, with every edge shown and no highlighting."
- a. "Step 1: The full causal structure. Every edge is shown and none is highlighted."
- b. Leave as is.
Recommend: a, because the trailing phrase becomes a clause with a verb.


### 275. 03-03b-adherence-shift-methods.qmd, switching strategies table (line 764)

**Applied 14 December 2026: option a.**

Issue: "Sequentially doubly robust estimates of the 12-month risk of the adverse event under four strategies for treatment switching, in one analysis draw of 2,500 simulated patients." The next sentence has the same shape: "Risk differences are drug A minus drug B, in percentage points, with 95% confidence intervals from the influence function."
- a. "Sequentially doubly robust estimates of the 12-month risk of the adverse event under four strategies for treatment switching. The estimates come from one analysis draw of 2,500 simulated patients. Risk differences are drug A minus drug B in percentage points, and their 95% confidence intervals come from the influence function."
- b. Leave as is.
Recommend: a, because each trailing phrase gets its own verb and no fact changes.


### 276. 03-03b-adherence-shift-methods.qmd, principal stratum table (line 842)

**Applied 14 December 2026: option a.**

Issue: "The first columns are from one analysis draw of 2,500 simulated patients, with 95% percentile bootstrap intervals." The sentence before it also ends with a comma phrase: "Risk differences are drug A minus drug B, in percentage points."
- a. "Risk differences are drug A minus drug B in percentage points. The first columns are from one analysis draw of 2,500 simulated patients, and their 95% intervals are percentile bootstrap intervals."
- b. Leave as is.
Recommend: a, because the interval type becomes a clause of its own.


### 277. 03-04c-optimal-treatment-regimes.qmd, `fig-otr-cate` (line 129)

**Applied 14 December 2026: option a.**

Issue: "Estimated conditional average treatment effects of HAART on death during follow-up, one per patient, from the causal forest's out-of-bag predictions."
- a. "The causal forest's out-of-bag estimate of each patient's conditional average treatment effect of HAART on death during follow-up."
- b. Leave as is.
Recommend: a, because both trailing phrases ("one per patient", "from the causal forest's out-of-bag predictions") move to where they modify.


## Found while checking, not in the findings list


### 278. 03-05-advanced-diagnostics.qmd: "Ensemble improvement" always prints 0% (lines 398 to 413, chunk is `eval: false`)

**Applied 14 December 2026: option a.** Also changed the stale code comment above the remaining line, and the sentence before the chunk now says the fit does not hold the ensemble's own cross-validated risk.

Issue: The table's "SuperLearner" row is given the cross-validated risk `min(sl_Q$cvRisk)`, which is the best single learner's risk and not the ensemble's, and the last line computes `1 - sl_Q$cvRisk[which.min(sl_Q$cvRisk)] / discrete_SL_risk`, which is 1 minus a number divided by itself. A `SuperLearner` fit does not store the ensemble's cross-validated risk; `CV.SuperLearner()` estimates it.
- a. Remove what the fit cannot supply: drop "SuperLearner" from the `Learner` column (so `CV_Risk = sl_Q$cvRisk` and `Coefficient = sl_Q$coef`), delete the three "Ensemble improvement" lines, and keep the "Discrete SL risk" line.
- b. Compute the ensemble's risk with `CV.SuperLearner()` in the chunk and report the improvement from it (more code, and the chunk stays `eval: false`).
- c. Leave as is.
Recommend: a, because a reader who runs the chunk now gets a 0% that means nothing, and option a needs no new code.


### 279. Part numbers typed in running text (03-08 line 27, 03-15 line 301, and about ten other lines outside `index.qmd`)

**Applied 14 December 2026: option a.** No change.

Issue: The project rule is to refer to chapters by `@sec-` label and never by a typed chapter or part number. "Part II", "Part III", "Part IV" and "Part VI" are typed in running text in 02-04 (line 20), 02-05 (545), 03-03b (867), 03-07 (442), 03-08 (27), 03-15 (301), 05-01 (448), and 00-short-course (602 to 604), and they break if a part moves, as positivity did. `index.qmd` defines the parts and is not in question.
- a. Leave as is: the rule was written for chapter numbers, the parts are named in `index.qmd`, and Quarto has no cross-reference for a part.
- b. Replace each with the part's name or its chapters, for example 03-08 line 27 "the estimators of @sec-doubly-robust-tmle and @sec-superlearner" and 03-15 line 301 "@sec-clean-room turns the checks of the preceding chapters into a plan".
Recommend: a, because there are few of them and each names a part the index page defines. Choose b if you expect to move chapters between parts again.
