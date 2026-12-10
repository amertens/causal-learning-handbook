# Handbook structure review and shortening plan

December 2026, against commit `a0f1763`. No chapter file was changed by this review.

## Status

**Step 1 of section 10 (whole-chapter moves and the reorder) was applied on 2026-12-08, uncommitted.** Line numbers in this plan still hold for the chapters: the edits changed wording inside existing lines, apart from the last few lines of `00-short-course`, `02-05` and `03-09b` and two lines of `index.qmd`.

- Decisions taken as recommended in section 9: item 2 (order of Part II), item 3 (time-to-event closes Part II), item 4 (short course is an appendix), item 9 (synthesis is a standalone chapter after Part IV).
- `_quarto.yml`: new chapter order, and a `book: appendices:` list (Advanced TMLE, L-TMLE by hand, Short course, then the reference pages). Parts keep their names. The old Part V is gone and the old Part VI is "Part V: Extensions".
- `index.qmd`: reading path, book map and chapter tables match the new order.
- Each chapter whose successor changed has a new closing hand-off, and 15 sentences that assumed the old order were reworded.
- Not done: the book and workshop sites are not rebuilt. Every edited chapter will re-execute at the next render.

Left for later steps, because step 1 does no rewriting:

- The Super Learner chapter's last two sections run TMLE one chapter before TMLE is explained. They now carry a pointer forward. Step 3 deletes the first and moves the `tmle()` call to the TMLE chapter.
- The positivity chapter keeps its subsection on the clever covariate, reworded as a forward pointer.
- The time-to-event chapter is in the core path at its full 9,100 words.
- Fix-list item 26 is half done: `03-14` no longer promises a side-by-side table of estimates, and `04-03` L96 is unchanged.

**Step 2 of section 10 (splits) was applied on 2026-12-08, uncommitted.** The line numbers this plan gives for `01-03`, `02-04`, `03-03b`, `03-04`, `03-04b`, `03-05`, `03-05b`, `03-06` and `03-11` refer to commit `a0f1763` and no longer hold for the files on disk.

- Decision 5 in section 9 taken as recommended: treatment switching and digital twins are chapters of Part V.
- Moved text is word for word. The only new prose is the summary and link left where each block came out, the opening paragraph of each new file, learning objectives and a closing hand-off for the two new chapters, and first-use definitions of abbreviations in the new files.
- The appendices are lettered in the order of the chapters that link to them, so the letters differ from those in section 4.

| New file | Place in the book | Holds | Prose words |
|---|---|---|---|
| `01-03b-treatment-switching.qmd` | Part V, chapter 25 | the switching sections of `01-03` and `03-03b` | 2,762 |
| `03-06c-prognostic-covariate-adjustment.qmd` | Part V, chapter 27 | the digital-twins section of `03-06` | 2,601 |
| `02-04c-superlearner-by-hand.qmd` | Appendix A | hand-coded Super Learner, metalearner and loss, custom libraries | 1,585 |
| `03-11c-survival-tmle-detail.qmd` | Appendix C | derivation, `survtmle` template, R, Python and Julia prototypes, `concrete` | 1,341 |
| `03-03c-adherence-forgiveness-detail.qmd` | Appendix E | data-generating process, three unrun reference fits, forgiveness curve | 1,368 |
| `03-05c-diagnostics-reference.qmd` | Appendix F | detail of the nuisance-model, influence-function, estimator-performance and longitudinal diagnostics | 7,707 |
| `03-05d-sensitivity-reference.qmd` | Appendix G | bias functions, bounds, selection bias, sample size, reporting detail | 2,455 |
| `03-04d-heterogeneity-interaction-detail.qmd` | Appendix H | treatment-effect variable importance, design challenges, scale detail, three checklists | 2,071 |
| `03-06b-data-fusion-estimators.qmd` | Appendix I | bias of pooling, ES-CV-TMLE and A-TMLE algorithms and applications | 1,166 |

Advanced TMLE is now Appendix B and L-TMLE by hand is Appendix D.

| Chapter | Prose words before | After | Target in section 5 |
|---|---|---|---|
| `01-03` | 4,156 | 2,971 | |
| `02-04` | 4,939 | 3,575 | |
| `03-11` | 9,117 | 7,944 | |
| `03-03b` | 4,851 | 2,427 | 2,000 |
| `03-05` | 14,214 | 6,864 | 3,500 |
| `03-05b` | 9,358 | 7,150 | |
| `03-04` | 5,240 | 4,588 | 4,000 with `03-04b` |
| `03-04b` | 6,593 | 5,423 | |
| `03-06` | 9,556 | 6,263 | 3,500 |

The core path (preface, case study, Parts I to IV, synthesis) is now about 83,900 words against the target of 57,000. Part V holds about 24,600 and the nine technical appendices about 23,500.

- Code that a chapter and its appendix both need is in one script each under `_data/`: `sensitivity-analysis-cohort.R`, `haart-survival-cohort.R`, `haart-survival-tmle.R` and `simulate-adherence-cohort.R`. The file that shows the code uses the chunk option `file:` and the other file sources it. `freeze: auto` does not track these scripts, so after editing one, re-render the files that use it.
- Interactive (WebR) cells: the Super Learner chapter keeps 11 and Appendix A has 15. The seven cells of the digital-twins section are in the new chapter.
- Checked: each of the 18 changed or new files knits on its own with no R error and reproduces the numbers in the last built book. A stub build of the new structure numbers chapters 1 to 27 and appendices A to N with no unresolved cross-reference, and no label is duplicated.
- Not done: the book and workshop sites are not rebuilt.

Left for later steps:

- `03-05` is at 6,864 words. The rest of the cut to 3,500 is in sections that step 2 does not touch (the DAG review protocol, the positivity section, the software section). Three diagnostics-appendix sections cite `@sec-positivity-diagnostics` and `@sec-ess-weighting`, and the influence-function paragraphs kept in the chapter rely on the definition in the positivity section, so step 3 has to keep those targets or repoint them.
- `03-04b`: only the design-challenges box moved from the design section. The subsections on the common target population, the identification assumptions and positivity are still in the chapter.
- The Python and Julia prototypes moved to Appendix C. Section 5 proposes deleting them.
- `03-06` still has the applied example that section 5 proposes deleting. `02-05` still has its copy of A-TMLE, and `02-03` L45 has not moved to Appendix B.
- One paragraph on why switching needs its own estimand appears in both `01-03` and `01-03b`.
- `03-06c` carries an unresolved citation placeholder for the EMA qualification opinion on PROCOVA, and the "In development" note of its source chapter.
- The reading-time lines of the split chapters are unchanged and now too long.
- Rendering on this machine: the shell's `QUARTO_R` points at R 4.4.2, which lacks `ipw` and `EScvtmle`. R 4.6.1 has every package the split files use. Step 6 should render with R 4.6.1.

**Step 3 of section 10 (condense and delete duplicates) was applied on 2026-12-09, uncommitted.** Decision 7 is not taken: the interaction chapter stays a separate file, written so that it could later become a section of `03-04`.

- The state after step 2 is kept under the git ref `refs/backup/structure-step2` (not on a branch). Restore one file with `git checkout refs/backup/structure-step2 -- <file>`. Git keeps every deleted passage.
- Prose words by the rule of section 4, before step 3, after, and the target in sections 4 and 5:

| File | Before | After | Target |
|---|---|---|---|
| `index` (preface) | 2,292 | 2,016 | 1,400 |
| `00-case-study` | 3,101 | 1,498 | 1,500 |
| `01-01` | 2,447 | 1,932 | 1,800 |
| `01-02` | 5,596 | 4,073 | 3,800 |
| `01-03` | 2,971 | 2,699 | 2,500 |
| `01-04` | 3,496 | 2,674 | 2,600 |
| `02-01` | 2,974 | 2,057 | 2,000 |
| `02-02` | 3,360 | 2,276 | 2,200 |
| `03-02` | 4,386 | 3,321 | 3,000 |
| `02-04` | 3,575 | 2,583 | 2,400 |
| `02-03` | 5,028 | 3,530 | 3,300 |
| `03-11` | 7,944 | 4,693 | 4,200 |
| `03-07` | 3,027 | 3,094 | 3,000 |
| `03-09` | 1,884 | 1,822 | 1,700 |
| `05-01` | 3,088 | 3,088 | 3,400 |
| `03-03b` | 2,427 | 2,150 | 2,000 |
| `03-05` | 6,864 | 3,796 | 3,500 |
| `03-05b` | 7,150 | 4,043 | 3,800 |
| `03-14` | 2,722 | 2,150 | 2,000 |
| `03-15` | 2,441 | 2,441 | 2,300 |
| `03-08` | 5,708 | 4,663 | 3,500 |
| `04-03` | 1,416 | 971 | 900 |
| `03-04` | 4,588 | 2,422 | 2,300 |
| `03-04b` | 5,423 | 1,919 | 1,800 |
| `03-04c` | 2,931 | 2,596 | 2,500 |
| `01-03b` | 2,762 | 2,709 | 2,600 |
| `03-06` | 6,263 | 3,834 | 3,500 |
| `03-06c` | 2,601 | 2,464 | 2,400 |

- Totals: the core path went from about 83,900 to 61,600 words (target 56,800), Part V from 24,600 to 15,900 (target 15,100), and the nine technical appendices from 23,500 to 23,900, because detail moved into them. The book went from about 141,100 to 110,900.
- Furthest over target: the preface, `03-08` (the traditional blinded analysis stays as it is until fix-list item 25 and your decision on it), `03-11` (still about 700 words over the 4,000-word cap of section 7), and `03-02`. `03-07` grew because it received two sections.

Moves between files:

- The case study's causal question, target trial and causal graphs (`fig-simple-dag`, `fig-longitudinal-dag`) are now the section "Applying the roadmap to the HAART question" in `01-02`.
- The time grid (`sec-time-grid`, with `fig-discretization`) left `01-04` and longitudinal positivity (`sec-longitudinal-positivity`) left `03-02`. Both are in `03-07`.
- The truncation explanation (`sec-truncation-tradeoff`) moved from `02-02` to `03-02`, and "Uses of the efficient influence function" from `02-03` to Appendix B.
- `03-11`: the method comparison table (`tbl-cr-methods`) moved to Appendix C, and the chapter's glossary terms that the book glossary lacked went into `glossary.qmd`. Appendix C now shows the cohort build itself (`_data/haart-survival-cohort.R`) and says it is a template that carries immortal time.
- The design simulation of `03-05b` (`sec-simulation`) went into `03-08` in under 200 words.
- Matching for overlap (`sec-fusion-matching`) moved from `03-06` to Appendix I.
- From `03-04b`, the common target population, the sparse joint-cell example, "From estimand to estimator", and the software section moved to Appendix H.

Main deletions:

- `00-case-study`: the formulations table, the immortal-time simulation, "Other questions" and "Limitations". `tchetgen2012interference` is no longer cited.
- `03-11`: the antiretroviral worked example (`sec-tte-example`) and the Python and Julia prototypes.
- `03-05`: the positivity section apart from the clever-covariate check, plus the running example and the software block.
- `03-08`: the `cleanTMLE` internals and the opening summary.
- `02-05`: its copy of A-TMLE (`sec-a-tmle`).
- `03-06`: the applied example (`sec-hybrid-applied`), "When to use" (`sec-hybrid-when`) and `fig-smd-transport`.
- `03-04b`: C-TMLE and time-varying interactions.
- `sessionInfo()` is gone from every chapter in the book (`03-10-tmle-mediation.qmd`, which is commented out of `_quarto.yml`, still prints it).

Labels:

- Deleted: 40 labels in all. No file refers to any of them.
- Added: `sec-tte-hazard-ratio`, `sec-cross-fitting`, `sec-time-grid`, `sec-fusion-matching`, `sec-negative-control-example` and `sec-reporting-toolkit`.

Changes across the book:

- **Preface.** The chapter descriptions match the chapters now. The row for `01-01` had promised a "Table 2 fallacy" section that was not in the chapter even before step 3. The note on the interactive version gives the current cell counts, and the reading guide is shorter.
- **Chapter template (section 7).** "What comes next" now comes before the sources in every chapter. Closing boxes are called "Key takeaways". The opening summaries of `03-05b` and `03-04b` became their key takeaways, and `03-08`'s was deleted because its first section says the same.
- **Reading times.** They are recomputed from the text at 130 prose words and 20 code lines a minute, rounded to 5 minutes. Change the rate in one place if you prefer another.

Checks:

- Each changed file knits on its own with R 4.6.1. The printed numbers and figures match the last built book, apart from the drift listed below.
- The cross-reference check finds 0 references without a target and 0 duplicate labels.
- A stub build of the whole book renders with no unresolved cross-reference.
- Every citation key is in `book.bib`, every file keeps CRLF line endings, and `docs/` and `_freeze/` are unchanged.

Not verified, or for you to look at:

- **`03-04c` was not run.** `policytree` is installed in neither R version here (fix-list item 36), and the next book render fails on `03-04c` until it is. Its code is unchanged from step 2.
- **`03-08` matches the built book only with `cleanTMLE` 0.3.0.** R 4.6.1 has 0.4.0 installed.
- **Small drift in printed numbers**, quoted in no prose:
  - the Super Learner library table in `03-05b` (fourth decimal);
  - the simultaneous confidence limits from `concrete` in Appendix C (third and fourth decimals);
  - the ES-CV-TMLE confidence limits in Appendix I (second and third decimals);
  - one causal-forest quartile in `03-04` (sixth decimal).
- **Material added beyond the brief**, to review:
  - key-takeaways lists in `03-14` and `03-03b`, built from existing sentences;
  - three new questions in `03-03b`;
  - `03-04c`, whose "Limitations" section became its key takeaways.
- **Cuts you may want back:**
  - in `03-04b`, the reporting-essentials list, the note that unmeasured confounding can act unevenly across exposure cells, and the time-varying interactions section;
  - in `03-04`, the paragraph on using all three discovery tools.
- **Fix-list item 35:** the frailty-by-treatment sentence moved word for word to Appendix H, so the inconsistency now sits there. Fixed in step 4.
- **Template gaps:**
  - `03-04b` has no questions, and never had any.
  - `02-03` and `02-04` keep their closing sections as subsections of "Summary".
  - `01-03b` and `03-06c` have no reading-time line.

Left for steps 4 to 6: the fix list and the single notation (step 4), the additions in section 6 (step 5), and rendering both sites with R 4.6.1 (step 6).

**Step 4 of section 10 (the fix list and the single notation) was applied on 2026-12-09, uncommitted.** The state after step 3 is kept under the git ref `refs/backup/structure-step3`. Restore a file with `git checkout refs/backup/structure-step3 -- <file>`.

Section 8, item by item:

| # | Outcome |
|---|---|
| 1 | Fixed. `tbl-design-table` in `01-04` now describes the protocol in `01-02` row by row: seroconversion as time zero, the CD4-below-350 rule against never initiating, 100-day intervals with CD4 before each treatment decision, follow-up to death, dropout or end of study, mortality read at day 1825. This also settles item 1 of `judgment-calls-2026-12.md`. |
| 2 | Fixed. Every sentence that counts the identification assumptions now says four, or names the three it checks and adds no interference (short course, `01-01`, `02-02`, `03-04`, `03-05`, `03-06`). |
| 3 | Fixed. The `02-03` simulation no longer computes a standard error for g-computation. Its coverage panel shows IPTW, AIPW and TMLE, and the text says why g-computation has none. |
| 4 | Fixed. `02-01` offers the bootstrap only for a parametric outcome model. `02-04` says why it does not work after a Super Learner fit. |
| 5 | Fixed. The short course and `03-02` call 1/ps weights in a weighted mean "Hajek (self-normalized)". |
| 6 | Fixed. The heading is now "The targeting step in a simulated dataset". |
| 7 | Fixed. One bound, 0.01 and 0.99, is explained once in `02-04` (tip 3) and used in `02-03` and `02-05`. `02-05` moved from 0.025 to 0.01 with no change in its numbers. |
| 8 | Fixed. In `01-03`, censoring at discontinuation serves while-on-treatment only for a rate. A risk by a fixed date treats discontinuation as a competing event, as in `tbl-ich-e9r1`. |
| 9 | Fixed. The sentence now ties the treatment-policy number to a formulary decision. |
| 10 | Fixed in the prose. `03-02` now says its simulation has near-violations from a shortage of treated patients, and its outcome model is a logistic regression. No new simulation. |
| 11 | No longer applies. No "no harm" wording is left, and `02-05` says "asymptotically". |
| 12 | Fixed. `03-07` says `03-09` estimates the same always-against-never contrast. |
| 13 | Fixed. In `03-07` the treatment is now adherence to ART, as in `03-09`, and low CD4 lowers later adherence in both simulations. |
| 14 | Fixed. Appendix F now reads the influence-curve values for heavy tails and checks normality on the bootstrap distribution of the estimate. The Shapiro-Wilk test of individual values is gone. |
| 15 | For you (below). |
| 16 | Fixed. The forgiveness curve in Appendix E is now defined as a joint intervention on drug and adherence, which is what the oracle computes. |
| 17 | Fixed. Appendix F writes the density ratio as the shifted over the natural density, both at the observed treatment. |
| 18 | Fixed. `05-01` computes effective sample size from the density ratios the `lmtp` fit returns, one row per visit. |
| 19 | Fixed. The E-value table in `03-05b` no longer grades values. It says what an E-value means relative to plausible confounders. This settles item 9 of `judgment-calls-2026-12.md`. |
| 20 | Fixed. The unsourced cut-offs are removed, or called conventions that the analysis plan sets in advance. This settles item 12 of `judgment-calls-2026-12.md`. |
| 21 | Fixed. The bootstrap is a check on the interval, and supplies the interval only when the nuisance models are parametric or smooth. |
| 22 | No longer applies. The case-study E-value was deleted in step 3. |
| 23 | Fixed. `03-15` gives the correction for a misclassified outcome and points to the bias-analysis grid in `03-05b`. The glossary entry for quantitative bias analysis points to both chapters. |
| 24 | Fixed. The unrun templates in `03-05` and Appendices F and G create or name every object they use. Running them also exposed one-line errors, now fixed, such as the influence-curve path in `tmle` 2.1.1. |
| 25 | Left for decision 8. |
| 26 | Fixed. `04-03` describes its table as properties of the approaches, with no estimates. |
| 27 | Fixed. The PATE is defined on the population outside the trial ($S = 0$), and the fusion target is named the pooled population of trial and external patients. |
| 28 | Fixed. The placeholder cites `zotero-item-19625`, the EMA qualification opinion. Its title in Zotero is a file name. |
| 29 | Fixed. Appendix I reports what its ES-CV-TMLE code prints, with inline R. |
| 30, 31, 32 | No longer apply. The passages were deleted in step 3. |
| 33 | Fixed. `03-11` says once that `survtmle` and `concrete` are archived from CRAN and installs them from GitHub. `tbl-cr-methods` and `other_resources.Rmd` agree, and the `concrete` link points to the right account. |
| 34 | Fixed. Continuous age stays in the adjustment set of the under-75 subgroup. |
| 35 | Fixed. `03-04b` and Appendix H follow the chapter's rule on the word "interaction". |
| 36 | Fixed. The install list in `index.qmd` adds `earth`, `grf`, `policytree`, `tmle3` (from the tlverse r-universe), and `survtmle`, `concrete` and `EScvtmle` (from GitHub, as their installed copies record). |
| 37 | No longer applies. The book uses `hernan2025whatif` throughout. |

Section 7:

- **One notation.** Potential outcomes are $Y(a)$ everywhere, with $Y(a, e)$ for joint exposures, $Y(\bar a)$ and $Y(d)$ for regimes, and $T(a)$, $J(a)$ for event time and type. Named functions of the counterfactual distribution keep a superscript, as in $F_1^{a}(t)$ and $\text{RMST}^{a}(\tau)$, and are defined with the parenthesis form. The case-study estimand writes death by the horizon as $Y_\tau(d)$. `notation.qmd` and the glossary match.
- **One list of roadmap steps.** The lists in `03-08` and `03-11` went in step 3. `01-02`, the glossary, the preface and the case study give the same seven steps.
- **One time ordering.** $L_t$ is measured at visit $t$ before $A_t$ everywhere. In the two-period examples (`03-07`, `03-09`, Appendix D, the short course) the CD4 count after the first treatment is now $L_2$, and the R objects are renamed to match.

Printed output that changed: the `03-07` simulation (its CD4-adjusted estimate and $A_1$ coefficient) and its two graphs, the `03-09` node-order graph, the `03-02` g-computation estimate, the `02-03` coverage table and figure (and the fourth decimal of one TMLE estimate), the `03-04` subgroup interval, and the `05-01` effective-sample-size table. Every sentence that quotes these numbers uses inline R or still holds.

Checks: each file with changed code knits on its own with R 4.6.1. The cross-reference check finds 0 references without a target and 0 duplicate labels. A stub build of the whole book renders with no warnings. Every citation key is in `book.bib`, no `[cite:` placeholder is left, every file keeps CRLF, and `docs/` and `_freeze/` are unchanged. The writing check on new and changed lines found one clause-joining semicolon, one "serves as" and one late definition of CRAN, now fixed. The book's prose grew from about 110,900 to 112,600 words.

For you:

- **Item 15 (Appendix E).** A single value of continuous adherence has no density ratio, so the reference fit that sets adherence to 0.70 cannot be rescued by wording. Rewrite that chunk on the banded adherence columns (`PDC_cat_t`), or delete it. The text now says what is wrong.
- **Item 25** waits on decision 8.
- **Design table.** The protocol in `01-02` has no grace period, so HAART starts in the interval where CD4 first falls below 350. In `haartdat` initiation is random, so few patients may start in exactly that interval. A window of one or two intervals would change the protocol table in `01-02` as well.
- **Source checks, unverified.** The full texts of Petersen and van der Laan (2014) and of the statin account in `01-02` could not be read here (paywall and a browser check). The attribution of the seven steps (`01-02` and the short course) and the statin example stand as they were.
- **Lookback window.** The `01-04` learning objective still promises one (item 2 of `judgment-calls-2026-12.md`).
- **`zotero-item-19625`.** Give it a proper title in Zotero, then re-export `book.bib`.
- **`03-04c`** still cannot run without `policytree`.

Noticed and not fixed, because each needs new code, a source, or one of your decisions:

- `02-05` recommends C-TMLE for near-violations of positivity, while `03-02` says to fix the problem directly.
- The overlap check in `03-04b` fits only P(A | E, W), and its checklist also asks for P(E | W).
- The S-exchangeability paragraph in `03-06` mixes independence, equal means and equal effects.
- Whether ES-CV-TMLE targets the trial's covariate distribution or the pooled one should be checked against Dang et al. (2022).
- In Appendix F, the Super Learner template's "ensemble improvement" is always 0%, the small-sample template presents `drtmle` as cross-validated TMLE, and the prose speaks of one fluctuation parameter where `tmle` 2.1.1 returns two.
- The `03-03b` graph draws $L_t \to \text{PDC}_t$, while the simulation uses $L_{t-1}$.
- The `03-07` example runs over two years, while its guiding question asks about failure by 9 months.
- `03-06` and `03-06c` still carry "In development" callouts.
- The hand-typed reference to Hernán, Brumback and Robins (2000) in `00-case-study` and `04-03` has no `book.bib` key.

Left for steps 5 and 6: the additions in section 6, including the running-cohort decision (step 5), and rendering both sites with R 4.6.1 (step 6).

**Step 5 of section 10 (additions) was done on 2026-12-09, uncommitted.** All eleven additions in section 6 are in. For decision 1 you chose one simulated cohort. The state before the cohort work is in the git ref `refs/backup/structure-step5a`.

Done first, without new data:

- **5. TMLE in a randomized trial.** A new section in `02-03` (`sec-tmle-rct`), before the software section, covers four points. The allocation probability is known, so TMLE is consistent whatever the outcome model. Covariates buy precision. The target stays the marginal effect. The FDA 2023 guidance allows adjusted estimators of an unconditional effect when the procedure is specified before unblinding, and says it does not cover machine-learning adjustment. Those statements were checked against the guidance text. The guidance is not in `book.bib`, so it is cited with a `[cite: ...]` placeholder that gives its title and link. Add it to Zotero and re-export. The preface now has a reading path for trial statisticians.
- **6. Modified treatment policy.** It is defined at first use, in the list of estimands in `01-02`, next to stochastic interventions. The section of `03-02` that described a stochastic intervention under the policy heading now names both.
- **8, in part. The effect in the treated.** It is defined in the same `01-02` list, with the positivity it needs.
- **9. DAG basics.** A subsection of Step 2 in `01-02`, "Choosing what to adjust for", covers confounders and backdoor paths, mediators and colliders. It then states the backdoor criterion and gives the adjustment set for the HAART question.
- **10. Why targeting.** A paragraph in the opening section of `02-03` says why a plug-in built on Super Learner is biased and what the targeting step removes.
- **11. Glossary.** Twelve entries: censoring, modified treatment policy, RERI and AP, statistical analysis plan, SATE and PATE, transportability, A-TMLE, cross-fitting, density ratio, double robustness, ES-CV-TMLE, and PROCOVA. Competing event and cumulative incidence were added in step 3.

**Decision 1, the running cohort.** `_data/simulate-haart-cohort.R` (base R only) simulates 2,000 patients seen every six months for five years, following the design of the `haartdat` cohort. It builds two versions:

- `haart_baseline`, in which HAART is decided once, at seroconversion, and nobody drops out. Part II, Appendices B and J, `03-04`, `03-04c` and the synthesis use it.
- `haart_long`, in which HAART can start at any visit and dropout is censoring. `05-01` and Appendix C use it.

`true_risk()` computes the true value of any strategy from the model, over a million simulated patients. The true values are -0.206 for the average treatment effect, -0.312 for the effect in the treated, and -0.194 for the protocol estimand (start when CD4 first falls below 350, against never starting). Mortality is set higher than in real cohorts, so the differences are larger than published ones.

Every chapter that used `haartdat` or `ever_haart` now runs on this cohort, and the immortal-time caveats are gone. Files changed: `00-case-study`, `01-01`, `01-02`, `01-04`, `index`, `02-01`, `02-02`, `02-03`, `02-04b` (source line), `02-05`, `03-04`, `03-04c`, `00-short-course`, `05-01`, `03-11c` with `_data/haart-survival-cohort.R` and `_data/haart-survival-tmle.R`, and wording in `03-02`, `03-03b`, `03-07`, `03-09`, `03-09b` and `04-03`. `ipw` is no longer used by any chapter and is out of the preface's install list. `MatchIt` is in it.

The additions that waited on the cohort:

- **1. Censoring node.** `05-01` reshapes `haart_long` with a censoring node per visit and passes it to `lmtp_tmle()`, which models dropout with treatment.
- **2. Protocol estimate and table of estimates.** `05-01` estimates the protocol estimand with `mtp = FALSE` against never starting, as the protocol in `01-02` specifies, with a sweep over thresholds of 200, 350 and 500. `04-03` has a new section, "The estimates side by side", with every estimate from the chapters beside its true value.
- **3. Point-treatment example.** Part II now runs on `haart_baseline`, where treatment is fixed at seroconversion.
- **4. Executed package calls.** `02-03` runs `tmle()` with the recommended library, reporting the average treatment effect and the effect in the treated, and a cross-fitted `lmtp_tmle()` with five folds.
- **7. Balance after weighting.** `02-02` has `tbl-iptw-balance`, with standardized mean differences before and after weighting.
- **8. Propensity scores and a Cox model.** `04-03` has a new section with propensity-score matching (1:1, with replacement) and a weighted Cox model beside TMLE. Its text explains the two differences, the population (treated against whole cohort) and the scale (a hazard ratio that changes over follow-up).

Estimates of the five-year risk difference from the knits, with 95% confidence intervals:

| Chapter | Estimator | Estimand | Estimate (95% CI) | True value |
|---|---|---|---|---|
| `04-03` | Unadjusted difference | ATE | -0.173 (-0.197, -0.149) | -0.206 |
| `02-01` | G-computation, logistic regression | ATE | -0.223 (-0.248, -0.197) | -0.206 |
| `02-02` | IPTW, stabilized weights | ATE | -0.212 | -0.206 |
| `02-03` | AIPW, logistic regression | ATE | -0.218 (-0.246, -0.190) | -0.206 |
| `02-03` | TMLE, logistic regression | ATE | -0.218 (-0.246, -0.190) | -0.206 |
| `02-03` | TMLE, Super Learner | ATE | -0.221 (-0.246, -0.196) | -0.206 |
| `02-03` | Cross-fitted TMLE, Super Learner | ATE | -0.221 (-0.249, -0.192) | -0.206 |
| `02-03` | TMLE, Super Learner | ATT | -0.324 (-0.361, -0.287) | -0.312 |
| `04-03` | Propensity-score matching, risk difference | ATT | -0.324 (-0.387, -0.261) | -0.312 |
| `05-01` | Longitudinal TMLE, `lmtp` | Protocol | -0.153 (-0.241, -0.066) | -0.194 |

Every adjusted interval contains its true value. The unadjusted interval does not.

**Results passed between chapters.** `02-01`, `02-02`, `02-03` and `05-01` each save their estimates to `_data/results/<file>.rds`, and `04-03` reads them. The folder does not exist until the book is rendered. With `freeze: auto`, a chapter that is not re-executed writes no file, so commit `_data/results/` with `_freeze/` after the step 6 render. If the folder is ever lost, re-render those four chapters before `04-03`. The new `tmle()` and `lmtp` chunks in `02-03` are cached, and the cache does not track the cohort script: delete `02-03-doubly-robust-tmle_cache/` if the script changes.

Checks: each changed chapter was knit on its own with R 4.6.1, with no R error, and every sentence that reads output was checked against the knit. The synthesis was rendered with the four chapters' real results files. The cross-reference check finds 0 references without a target and 0 duplicate labels, and a skeleton build of the whole book resolves every cross-reference. Every citation key is in `book.bib`, and every file keeps CRLF. Reading times were recomputed (`01-02` 40, `01-03` 30, `02-02` 25, `02-03` 45 and `04-03` 15 minutes). Step 5 as a whole added about 1,850 words, about 1,400 in the first part and 450 with the cohort. The book is now about 114,400 words of prose.

For you, not fixed:

- **IPTW balance.** The propensity model in `02-02` has one smooth term for CD4, while the cohort starts HAART in steps at CD4 thresholds. Weighting leaves a CD4 difference of 0.31 standard deviations, and the chapter now says so and points to a more flexible model. Adding the two thresholds to the model would bring it to 0.06.
- **`policytree` is not installed here.** `03-04c` was rendered with a stand-in for the policy-tree chunks. The printed tree and one inline value are unverified until the book is rendered with the package.
- **Appendix C is imprecise.** Only 138 patients start HAART at seroconversion in `haart_long`, and 5 of them die. Its censoring models use baseline covariates only, while dropout in the cohort depends on later CD4, and the text says so.
- **FDA guidance.** `02-03` still cites it with a `[cite: ...]` placeholder. Add it to Zotero and re-export `book.bib`.
- **Pre-existing.** The cut-offs for extreme weights in the `02-02` callout, the titles printed inside the `01-01` and `02-03` figures, and the hand-typed Hernán, Brumback and Robins (2000) reference in `00-case-study` and `04-03`. `01-02` is about 4,460 words, above the cap of about 4,000 for a core chapter.
- **Unused data files.** No chapter sources `_data/load-haart-cohort.R` or uses `_data/haartdat.rda` any more. The root `load-haart-cohort.R` is still downloaded by an archived chapter. Delete the two `_data/` files if you agree.

**Step 6 of section 10 (render and check) was done on 2026-12-10, uncommitted.** Both sites are rebuilt with R 4.6.1.

- **How.** Every chapter was rendered on its own in book order, so that `04-03` reads the results files that `02-01`, `02-02`, `02-03` and `05-01` write. A full `quarto render` then rebuilt `docs/` from the frozen output, and `_build-workshop.R` followed by `quarto render _workshop-src` rebuilt `docs/workshop/`. Both exit with no warning. The longest chapters are `05-01` (about 4 minutes), `03-08` (about 4.5) and `02-03` (about 2).
- **`policytree`.** Version 1.2.5 was installed from CRAN with your approval. `03-04c` now runs on the real package, and its inline values hold.
- **`03-08` and `cleanTMLE`.** The chapter's code and its table of sixteen functions were written for `cleanTMLE` 0.3.0, the version of the last site build. R 4.6.1 here has 0.4.0, and the source tree is at 0.5.0, the first public version. Both have a different `create_analysis_lock()`. As you chose, the chapter was rendered with 0.3.0, installed from the tag `v0.3.0` of the clean-room-sim repository into a separate library in the scratchpad, so the 0.4.0 install was left alone. Its printed output and its three tables are identical to the last build. `_freeze/` now holds that output. Any later edit to `03-08` makes Quarto run it again, so render it with 0.3.0 on `R_LIBS` until the chapter is moved to 0.5.0. Moving it is open.
- **Checks.** Every book file has a page in both sites, and neither site has a leftover page. No page shows an R error, an unresolved cross-reference or placeholder text, apart from the FDA `[cite: ...]` in `02-03`.
- **WebR cells could not read `_data/` (pre-existing, fixed).** In the browser, cells that source a script from `_data/` failed with "cannot open file", because the project's files are not in WebR's file system. The published site failed the same way with `load-haart-cohort.R`. `_build-workshop.R` now finds the `_data/` scripts that a page's interactive cells source, and any `_data/` scripts those source in turn. It adds a hidden `#| context: setup` cell after the page's header that writes them into the browser's file system at page load. The visible cells are unchanged. This applies to `02-01`, `02-02` and `02-03`. All 25 of their cells now run in the browser and reproduce the static page (g-computation -0.2229, IPTW -0.2117, TMLE -0.218).
- **Cells that need `earth` or `ranger` are static in the workshop (pre-existing, fixed as you chose).** Every interactive cell on the ten pages that had them was run in the browser, and 14 of 56 failed. `earth` is in the workshop's WebR package list but not in the WebR binary repository, and `ranger` cannot start a thread in WebR ("thread constructor failed"). The `#| interactive: true` tag was removed from 21 chunks: the cells that use either package and the cells that need their results, some of which had printed no error while working on a matrix of missing predictions. Those are 3 of 4 in `02-04` (the Super Learner fit, its cross-validation and `fig-cvsl`), 12 of 15 in Appendix A (`02-04c`, the learner functions and everything built on them) and 6 of 7 in `03-06c` (the digital twin and everything that uses it). The workshop shows them as ordinary code with output. The static book is unchanged: the three chapters' printed output and tables are identical. All 35 cells left interactive run in the browser. On `03-06c`, the cell left interactive sets the design constants, which only the static cells now use, so editing it in the browser changes nothing that follows.
- **What to commit.** `docs/`, `_freeze/` and `_data/results/` go together. The new `*_cache/` folders at the root (`02-03`, `03-11`, `05-01`, more entries for `03-03b`) and the root `*_files/` folders are knitr by-products of single-chapter renders. The `figure-docx` folders under the root and `docs/` are copied out of the docx figures that `_freeze/` tracks. None of these is needed by the site. `_workshop-src/` is ignored by git.

## 1. Bottom line

The rendered book holds 138,000 words of prose and 7,700 lines of R in 33 files. The chapters' own reading-time estimates add up to about 19 hours, plus the four-hour short course. Parts IV and VI hold half the words, and one chapter (diagnostics) is 14,200 words.

Four reviewers read the whole book independently. Every one of them proposed cutting the main text of the part they read by about half, and their chapter targets agree closely.

The plan below gives:

| Tier | Chapters | Words proposed |
|---|---|---|
| Core path (preface, case study, Parts I to IV, synthesis) | 20 | about 57,000 |
| Extensions (optional applied chapters) | 5 | about 15,000 |
| Technical appendices and reference pages | 10 + 3 | about 35,000 |
| Deleted or condensed away (duplicates, unrun code, repeated checklists) | | about 32,000 |

The path the preface gives a new reader today (front matter and Parts I to V) is about 96,000 words. The proposed core path is about 57,000 words and includes time-to-event, which today's path lacks. About 107,000 words remain in the book in total.

Three findings matter more than the cuts:

1. **Censoring and time-to-event outcomes sit in Part VI, which the preface tells new readers to treat as reference.** The running outcome is mortality with dropout, Part II counts dropouts as survivors, and no longitudinal fit in Parts III to V has a censoring node. All four reviewers of Part VI, and the pharmacoepidemiologist and trial statistician in every segment, asked for a trimmed time-to-event chapter in the core path.
2. **The applied `lmtp` chapter (Part V) uses nothing from Part IV and is the easier introduction to `lmtp`**, yet 32,000 words of Part IV sit between it and the chapters that prepare it. All four reviewers of Parts III to V would move it into Part III.
3. **The running case study does not run through the book.** Part II teaches every estimator on an exposure the book itself calls immortal-time biased (the caveat is repeated seven times). Parts III to V use about ten unrelated simulated cohorts, two chapters say the HAART cohort cannot support their analysis, the case study's own estimand is never estimated, and the synthesis chapter promises a side-by-side table of estimates that it does not contain. This needs a decision from you (section 9, item 1).

## 2. How the review was run

Four reviewers, each given only a persona, the section inventory, the preface, and the chapters to read:

1. an experienced pharmacoepidemiologist working in real-world data;
2. a pharmaceutical-company trial biostatistician;
3. a causal inference methodologist;
4. a recent epidemiology MPH graduate.

The book with its code is too long for one reviewer to hold at once, so each persona read it in three segments (front matter to Part II; Parts III to V; Part VI, synthesis and appendices). That made twelve independent reads. No reviewer saw another's report. The skill's standard reviewers (methods, claims, target reader) were replaced by these four at your request.

Files in this folder:

- `inventory.md`: every chapter's heading tree with prose words, code lines and source line numbers.
- `reviews/`: the twelve reports, unedited.
- `plan.md`: this file.

Line numbers below (L) refer to the source files at `a0f1763`.

**What I checked myself.** I verified eleven of the reviewers' concrete claims against the source and all eleven held (marked "checked" in section 8). The other findings are the reviewers' and are not independently verified. Two are flagged by the reviewers themselves as needing a check against the cited paper.

## 3. Where the reviewers agreed and where they split

**All four agreed** (for the chapters each read):

- The short course should leave the linear reading path. Read in order, a new reader meets the clever covariate and `lmtp` before potential outcomes are defined.
- L-TMLE by hand becomes a technical appendix.
- Advanced TMLE becomes an appendix, with about 350 words on cross-fitting kept in the main text (three reviewers; the trial statistician would keep 1,200 words on CV-TMLE). A-TMLE is taught twice (02-05 and 03-06); one copy survives.
- Super Learner loses its hand-coded ensemble, metalearner detail and custom-learner sections to an appendix (4,900 to about 2,400 words).
- Diagnostics drops from 14,200 to 3,000 to 4,000 words. 24 of its 35 code chunks are `eval: false` (checked), and it re-teaches positivity, Super Learner, TMLE and CV-TMLE.
- Sensitivity analysis drops from 9,400 to 3,000 to 4,000 words.
- Time-to-event moves into the core path at 4,000 to 5,500 words. Its Python and Julia prototypes are deleted.
- Interaction (6,600 words) shrinks to a section or a short chapter. Its time-varying section is deleted (the chapter concedes it is effect modification).
- Hybrid designs (9,600 words) splits into shorter pieces, and its fifth worked example is deleted.
- Identification beyond exchangeability moves into Part IV. The synthesis moves to the end of the core path.
- Missing data and measurement error stays as it is.

**Splits**, with my recommendation (each is also a judgment call in section 9):

| Question | Positions | Recommendation |
|---|---|---|
| Order of Part II | Pharmacoepidemiologist and trial statistician: positivity straight after IPTW. Methodologist: Super Learner before TMLE, because g-computation already uses it and the case for TMLE needs learners. | G-computation, IPTW, positivity, Super Learner, TMLE. Satisfies both. |
| Where time-to-event goes | Close of Part II (methodologist, pharmacoepidemiologist) or end of Part III (MPH graduate, trial statistician). | Close of Part II, so Part III can use censoring nodes. |
| 03-03b adherence chapter: which half stays | Practitioners want the treatment-switching estimation; MPH graduate and methodologist want the shift-intervention idea. | Shift idea stays in Part III. Switching becomes its own Extensions chapter, joined with its definition half from 01-03. |
| Optimal treatment regimes | Supplement (pharmacoepidemiologist, trial statistician); keep at about 2,500 (methodologist, MPH graduate). | Extensions, 2,500. |
| Digital twins section | Supplement (three); must keep (trial statistician: it is the only place the book says what TMLE does in a randomized trial). | Its own Extensions chapter, plus a 300-word randomized-trial section in the TMLE chapter. |
| Clean-room chapter | 1,800 (MPH graduate) to 4,500 (pharmacoepidemiologist). | 3,500; package internals to the `cleanTMLE` vignette. |
| 01-03: which simulation stays | Pharmacoepidemiologist keeps the switching one; the other three keep "Four estimands in one cohort". | Keep four estimands; the switching table and one paragraph stay. |
| 01-04 clone-censor-weight code | Keep (pharmacoepidemiologist: "why I would open the book"); appendix (other three: it needs weighting not yet taught). | Keep prose and figure, fold the code in place. |

## 4. Proposed structure

"Now" and "Target" are prose words.

### Core path

| # | Chapter | Source file | Now | Target |
|---|---|---|---|---|
| | Preface | `index.qmd` | 1,863 | 1,400 |
| | Running case study | `00-case-study.qmd` | 3,096 | 1,500 |
| | **Part I. Foundations** | | 15,695 | 10,700 |
| 1 | Regression and causal effects | `01-01` | 2,447 | 1,800 |
| 2 | The Causal Roadmap | `01-02` | 5,596 | 3,800 |
| 3 | Specifying the estimand | `01-03` | 4,156 | 2,500 |
| 4 | Design and time zero | `01-04` | 3,496 | 2,600 |
| | **Part II. Estimating the effect of a treatment given once** | | | 17,100 |
| 5 | G-computation | `02-01` | 2,974 | 2,000 |
| 6 | IPTW | `02-02` | 3,305 | 2,200 |
| 7 | Positivity and overlap (moved up) | `03-02` | 4,378 | 3,000 |
| 8 | Super Learner (moved before TMLE) | `02-04` | 4,939 | 2,400 |
| 9 | TMLE, with cross-fitting | `02-03` | 5,016 | 3,300 |
| 10 | Censoring, time-to-event outcomes and competing risks (moved from Part VI) | `03-11` | 9,117 | 4,200 |
| | **Part III. Treatment that changes over time** | | | 10,100 |
| 11 | Time-varying confounding (receives the time-grid section of 01-04 and longitudinal positivity from 03-02) | `03-07` | 3,025 | 3,000 |
| 12 | Longitudinal TMLE | `03-09` | 1,875 | 1,700 |
| 13 | Modified treatment policies with `lmtp` (moved from Part V) | `05-01` | 3,024 | 3,400 |
| 14 | Adherence: a shift-intervention application | `03-03b` | 4,851 | 2,000 |
| | **Part IV. Can the analysis be believed?** | | | 15,100 |
| 15 | Diagnostics | `03-05` | 14,214 | 3,500 |
| 16 | Sensitivity analysis | `03-05b` | 9,358 | 3,800 |
| 17 | When exchangeability is not credible (moved from Part VI) | `03-14` | 2,734 | 2,000 |
| 18 | Missing data and measurement error | `03-15` | 2,441 | 2,300 |
| 19 | Staged and clean-room analysis | `03-08` | 5,712 | 3,500 |
| 20 | Lessons from the case study (moved up; closes the core path) | `04-03` | 1,311 | 900 |

Part V dissolves: its one chapter moves into Part III.

### Extensions (read the ones your question needs)

| # | Chapter | Source | Now | Target |
|---|---|---|---|---|
| E1 | Effect modification and interaction | `03-04` plus the core of `03-04b` | 11,833 | 4,000 |
| E2 | Optimal treatment regimes | `03-04c` | 2,911 | 2,500 |
| E3 | Estimands under treatment switching | `01-03` L208–430 plus `03-03b` L587–854 | 2,628 | 2,600 |
| E4 | Trials with external data: hybrid designs and transportability | `03-06` | 7,135 | 3,500 |
| E5 | Prognostic covariate adjustment ("digital twins") in randomized trials | `03-06` L832–1104 | 2,421 | 2,400 |

### Technical appendices

| | Appendix | Receives |
|---|---|---|
| A | L-TMLE by hand | `03-09b`, whole (1,764 words). Linked from the end of chapter 12. |
| B | Super Learner by hand, metalearners and custom libraries | `02-04` L106–373, L439–526, L530–611 (about 1,900). |
| C | Advanced TMLE: CV-TMLE and C-TMLE | `02-05`, less A-TMLE; plus `02-03` L45 "Uses of the efficient influence function" (about 3,600). |
| D | Diagnostics reference | `03-05` L360–815 (nuisance models), L819–1064 (influence function), L1068–1387 (estimator performance), L1391–1637 (longitudinal). About 8,500 before its duplicates are removed. |
| E | Sensitivity analysis reference | `03-05b` L261–361 (bias functions, bounds), L641 (sample size), L815–945 (reporting detail). About 2,300. |
| F | TMLE for survival and competing risks: derivation and prototype | `03-11` L391–579, L733–764, L953–1006. The unrendered `03-11b-continuous-time-tmle-concrete.qmd` could join it. |
| G | Data-fusion estimators: ES-CV-TMLE and A-TMLE | `03-06` L487–818; the A-TMLE copy in `02-05` L398–459 is deleted. |
| H | Adherence and forgiveness: simulation and reference code | `03-03b` L119–249, L493–585. |
| I | Heterogeneity and interaction: detail | `03-04` L268–353 (treatment-effect variable importance); `03-04b` design, scale and checklist sections. |
| J | Short course | `00-short-course.qmd`, whole (4,536 words, 309 code lines). |
| | Glossary, Notation, Resources, References | The annotated bibliography (a 360-word stub) merges into Resources. The glossary absorbs the time-to-event chapter's own glossary (`03-11` L1514). |

Quarto letters these if they are listed under `book: appendices:`. Cross-references use `@sec-` labels, so they survive the moves.

## 5. Actions by current chapter

Only the larger actions are listed. The reviewer reports give the rest with line numbers.

**`00-short-course`** Whole chapter to Appendix J. The preface keeps its pointer. Its `tmle()` call on the cohort (L298–318) is reused in the TMLE chapter.

**`00-case-study`** (3,096 to 1,500). Keep the motivation, variable dictionary (L66) and trajectories figure (L92). Move "The causal question", "The target trial" and "Causal structure" (L184–311, 1,143 words) into the roadmap chapter, where they replace "Running example" (`01-02` L391–416): one copy instead of two, placed after the concepts are defined. Delete "Other questions this cohort will answer" (L319).

**`01-01`** (2,447 to 1,800). State the hazard-ratio point once (now L13, L86, L215, L234, L242), using the numeric demonstration at `03-11` L110–125. Retitle "Bias from model misspecification" (L119): the section shows a hazard ratio against a risk difference.

**`01-02`** (5,596 to 3,800). Delete the roadmap-formulation table (L64–81) and the immortal-time simulation (L148–193; `01-04` L90 is the fuller copy). Condense no interference and direction of bias (L303–323, 457 words) to about 90, and the clean-room preview (L383, 327 words) to about 80, keeping the prespecification point.

**`01-03`** (4,156 to 2,500). Treatment switching (L208–430; 1,302 words, 177 code lines) moves to E3. The strategy-against-usual-Cox-analysis table and one paragraph stay. Principal strata (L492) condenses to about 60 words.

**`01-04`** (3,496 to 2,600). Fold the clone-censor-weight code (L123–171). Move "Mapping continuous records onto a time grid" (L216–278, 638 words) to chapter 11, where node order is first needed.

**`02-01`** (2,974 to 2,000). Delete prevented and attributable fractions (L136–168). Keep one of the six statements that a coefficient is not the marginal effect (L183).

**`02-02`** (3,305 to 2,200). Stabilized weights (L166, 410 words) to about 120: the chapter says they change nothing for a binary point treatment. Truncation trade-off and overlap simulation (L361–432) merge into the positivity chapter.

**`03-02`** (4,378 to 3,000). Moves to follow IPTW. Define effective sample size before it is used (merge L628–690 into L306). Delete the HAART overlap plot (L694–731; the fourth copy in the book). Longitudinal positivity (L735) moves to Part III.

**`02-04`** (4,939 to 2,400). Keep the cross-validation box, the algorithm box, the package call, `CV.SuperLearner`, and the recommended library. Delete "Super Learner in the causal inference pipeline" (L654–845; 536 words, 130 code lines): it is the fourth by-hand TMLE in the book. Run the `tmle()` call at L849, which is `eval: false`.

**`02-03`** (5,016 to 3,300). Reorder: by-hand targeting, influence-function box, coverage simulation, AIPW as a short contrast, software. AIPW against TMLE is argued in four or five places (L29, L44, L158, L416–501); keep one section of about 300 words. Replace "When is EIF-based inference valid?" (L359) with the cross-fitting explanation from `02-05` L68–85.

**`02-05`** Whole chapter to Appendix C.

**`03-11`** (9,117 to 4,200); moves to close Part II. Keep the opening examples, the censoring table (L130–146), cumulative incidence, assumptions by estimand (L251–292), the heart-failure example (L1009–1166) and the regulatory wording (L1425–1440). The choice of estimand is presented eight times (about 2,200 words); condense to about 500. Delete the Python and Julia prototypes (L581–731; checked) and the antiretroviral example (L767–1006; 667 words, 185 code lines), which carries immortal time and codes dropout as a competing event against the chapter's own rule.

**`03-07`** (3,025 to 2,200 of its own). The adjust-or-omit dilemma is told three to five times with five drawings of one graph. Keep L43–107 and the step-2 graph (L270); cut the 182-line three-panel figure to one panel.

**`03-09`** (1,875 to 1,700). Keep "Sequential regression" (L102–140); the MPH graduate named it as what made L-TMLE make sense. Delete the repeated naive regression (L143–162). Bring the four-estimators-against-truth figure from `03-09b` L216–298 and set the `ltmle` result beside the truth.

**`03-09b`** Whole chapter to Appendix A.

**`05-01`** Becomes chapter 13 (3,024 to 3,400). It gains a 400-word definition of a modified treatment policy before first use, a censoring node, and about 400 words of longitudinal diagnostics from `03-05` L1391.

**`03-03b`** (4,851 to 2,000). Keep the clinical question, why the naive analysis is biased, the estimands, the capped-shift fit and its density-ratio check (L251–374, L428–491). The forgiveness generator and the three unrun reference fits go to Appendix H. Switching (L587–854) goes to E3.

**`03-05`** (14,214 to 3,500). Open with the priority list now at L1641. Keep negative controls (L102–131), the clever-covariate check (L214–247), about 500 words on nuisance fits, about 400 on influence values, and "run a second estimator and investigate disagreement" (L1361–1369). Delete the positivity section (L157–330, 1,670 words; it repeats `03-02`), the running-example block (L1655–1706) and the software block (L1765–1856). The rest goes to Appendix D.

**`03-05b`** (9,358 to 3,800). Keep the E-value and bias analysis (L31–187), what the analysis plan must fix (L651–678), estimand against estimator (L686–694 and the table at L752), the checklist (L947) and the wording template (L942). Merge the design-simulation section (L471–649, code not run) into the clean-room chapter, which runs the same idea. Delete L247–255, L363, L459 and L785–811.

**`03-14`** Moves to Part IV after sensitivity analysis (2,734 to 2,000). Proximal inference (L114–126) condenses to about 150 words.

**`03-08`** (5,712 to 3,500). Package internals (L101–126, L277–323) go to the `cleanTMLE` vignette.

**`04-03`** (1,311 to 900). Closes the core path. Delete L41–67, which repeats `03-07`. Replace the Yes/No table with estimates.

**`03-04` and `03-04b`** Become E1 (11,833 to 4,000). From interaction, keep the estimand, the toy example (L62–141), joint positivity and the worked example (L271–378). Delete time-varying interactions (L488–522), the C-TMLE section (L403) and three of the four checklists. Causal forests condense from about 700 to 300 words.

**`03-06`** Becomes E4, E5 and Appendix G. Delete the applied example (L1108–1290; 571 words, 128 code lines): its pooled analyses are the naive pooling the chapter warns against. Keep one of the four or five overlap figures.

## 6. Additions

Each is short. Several replace longer text.

1. **A censoring node in one `lmtp` fit** (chapter 13). Three reviewers; none of the longitudinal fits has one.
2. **An estimate of the case study's own estimand, and a table of every chapter's estimate in the synthesis.** Seven of the twelve reports noted its absence.
3. **A point-treatment example with treatment fixed at baseline** for Part II. All four reviewers of Part II.
4. **One executed package workflow**: `tmle()` with the recommended library on the cohort, and one cross-fitted call. The recommended library is never run and the default advice ("Start with CV-TMLE", `02-05` L467; checked) matches no worked example.
5. **TMLE in a randomized trial**, about 300 words in the TMLE chapter: known allocation probability, consistency whatever the outcome model, precision gain, the FDA 2023 covariate-adjustment guidance. The preface promises "clinical trial analysis" and Part II never mentions a trial. Add a reading path for trial statisticians to the preface.
6. **A definition of a modified treatment policy before its first use** (it is now used at `03-02` L592 and `03-05` L312 before any definition).
7. **Covariate balance after weighting** in the IPTW chapter (a weighted table of standardized differences).
8. **A bridge from current practice**: one table setting propensity-score matching or weighting with a Cox model beside TMLE on the same data, and a definition of the effect in the treated, which is named three times and never defined.
9. **About 250 words of DAG basics** in the roadmap chapter (confounder, mediator, collider, one adjustment-set choice). The causal model step has 231 words.
10. **One plain paragraph before TMLE** on why a machine-learned plug-in is biased and what targeting buys.
11. **Glossary terms**: censoring, competing event, cumulative incidence, cross-fitting, double robustness, modified treatment policy, density ratio, transportability, and the Part VI abbreviations.

## 7. Order and coherence

Apart from the moves in section 4:

- **One chapter template.** Learning objectives, body, key takeaways, three or four questions, one line on what comes next, sources. Chapters now differ (two question blocks in `03-06`, a private glossary in `03-11`, summary first in `03-04b`). Quiz answers are already collapsed, so they do not need to move.
- **A length cap of about 4,000 words for a core chapter**, and reading times recomputed from the text. The stated times do not track length (30 minutes for 3,025 words in `03-07`; 55 for 3,024 in `05-01`; 45 for 9,358 in `03-05b`).
- **"What comes next" lines** need rewriting after the reorder. Several already point backward (`03-04` L563, `03-04b` L538, `03-04c` L292).
- **One notation.** Potential outcomes are written Y(a), Y^a, Y_a and Y^{a=1}; `notation.qmd` records the clashes instead of removing them. Pick Y(a).
- **One list of roadmap steps.** `03-08` L76–82 and `03-11` L209–215 each list seven steps that differ from `01-02`.
- **One time ordering.** `03-07` puts L_t before A_t in its table and conditions on it, while its graphs and those of `03-09` put L1 after A1.
- **Remove `sessionInfo()`** from the six rendered chapters that print it (checked).

## 8. Errors and inconsistencies to fix

"Reports" counts the independent reports that raised the item, out of the four that read that part.

| # | Where | Problem | Reports |
|---|---|---|---|
| 1 | `01-04` L283–295 | "A design table for the running case study" describes a different study (12-month washout, active comparator, 24 months); the case study has seroconversion, never initiating and five years. Checked. Already item 1 in `judgment-calls-2026-12.md`. | 4 |
| 2 | Short course L137, `01-01` L108, `02-02` L52 against `01-02` L405, `02-01` L30 | Three identification assumptions in some chapters, four in others. Checked. | 2 |
| 3 | `02-03` L528, L585 | The g-computation "standard error" is the standard deviation of Q1 − Q0 over root n, which is not a valid standard error; `02-01` L315 says the plug-in has none. | 3 |
| 4 | `02-01` L315 | Offers the bootstrap for g-computation straight after a Super Learner fit; `02-04` L917 says never to do this. | 1 |
| 5 | Short course L210, `03-02` L402 | "Stabilized (Hajek)" labels 1/ps weights; `02-02` L183 treats the two as different. Label checked. | 4 |
| 6 | `02-03` L270 | "The targeting step in the HAART example" heads a simulation. | 4 |
| 7 | `02-03` L194, `02-04` L752, `02-05` L164 | Propensity-score bounds of none, 0.01 and 0.025 with no explanation. | 4 |
| 8 | `01-03` L78 against L283 | While-on-treatment is a rate in one place and a risk by month 12 in the other. | 2 |
| 9 | `01-03` L183 | "A regulator reviewing a safety signal wants the treatment-policy number." Safety analyses are conventionally on-treatment. | 2 |
| 10 | `03-02` L183–219 | The positivity simulation shows a rare exposure, not an overlap gap. L432 fits `lm` to a binary outcome. | 3 |
| 11 | `02-05` L23, L474 | "Guaranteeing no harm" drops the asymptotic qualifier; contradicts `03-06` L685. | 2 |
| 12 | `03-07` L394 against `03-09` L43 | The always-against-never contrast "is not the estimand the later chapters carry forward"; the next chapter uses it. Checked. | 4 |
| 13 | `03-07` L78 against `03-09` L90 | The sign of the CD4-to-adherence effect flips. | 2 |
| 14 | `03-05` L1219–1223, L1376 | Recommends Q-Q plots and Shapiro-Wilk tests of individual influence-curve values. Wald intervals do not need those values to be normal. | 2 |
| 15 | `03-03b` L407–424 | Sets continuous adherence to exactly 0.70. A point value of a continuous exposure has no density ratio. | 2 |
| 16 | `03-03b` L561 against L278 | The forgiveness curve is defined given the drug received; the oracle sets the drug for everyone. | 3 |
| 17 | `03-05` L1591 | The density ratio is written with the shift applied to the numerator's argument. | 1 |
| 18 | `05-01` L329 against L290 | Weights the untreated by 1/(1 − g) after saying those probabilities do no harm; does not use the fit's own density ratios. | 4 |
| 19 | `03-05b` L121–126 against L1020 | The E-value grading table reads as a verdict; the quiz answer says it is not one. Already item 9 in `judgment-calls-2026-12.md`. | 3 |
| 20 | `03-05` L969, L1221; `03-05b` L760–765 | Cut-offs given as rules with no source. Already item 12 in `judgment-calls-2026-12.md`. | 3 |
| 21 | `03-05` L1211 against L1264, L1386; `03-05b` L766 | Says not to default to the bootstrap, then defaults to it. | 2 |
| 22 | `03-05b` L797 | The case-study E-value is computed from a supposed risk ratio of 0.70 that no chapter estimates. | 3 |
| 23 | `03-15` L260 and `03-05b` L251 | Each sends the reader to the other for misclassification bias analysis; neither has it. | 3 |
| 24 | `03-05` L263, L392, L864 | Template code uses `tmle_fit`, `W3` and `Q_model` before they exist. | 4 |
| 25 | `03-08` L215–262 | The "traditional" analysis labels a 1:1 matched estimate a population effect and keeps contraindicated patients, so the comparison changes the estimand and the estimator together. | 2 |
| 26 | `03-14` L188, `04-03` L80–96 | The synthesis is said to set "every estimate the handbook produced side by side"; it has a Yes/No table and no estimates. Checked. | 4 |
| 27 | `03-06` L155 against L213, L232; L473 against L497 | The population effect is defined unconditionally but the estimators target the non-trial population; the fusion target is called trial-population but averages over the pooled covariates. | 4 |
| 28 | `03-06` L872 | Unresolved placeholder "[cite: EMA CHMP 2022 qualification opinion for PROCOVA]". Checked. | 4 |
| 29 | `03-06` L1110 against L569–648 | "Without running either one on data"; ES-CV-TMLE is run, and the prose reports only "we expect". | 4 |
| 30 | `03-11` L846 against L132–146 | Dropout shown as a competing event, against the chapter's own rule. | 4 |
| 31 | `03-11` L1355 | The "censoring model" regresses not-dying on covariates. | 3 |
| 32 | `03-11` L1342 against `03-02` L675 | Effective-sample-size rules of "below 50" and 10% against "no universal cutoff", 50% and 20%. | 4 |
| 33 | `other_resources.Rmd` L48 against `03-11` L326 | `survtmle` and `concrete` are archived from CRAN yet rated the best advanced choice; both examples are built on them. Checked. | 4 |
| 34 | `03-04` L157–168 | Drops continuous age from the adjustment set inside the under-75 subgroup. | 3 |
| 35 | `03-04b` L53 against L56, L189, L434 | Forbids calling a baseline characteristic an interaction, then does. | 3 |
| 36 | `index.qmd` L189–217 | The install list omits `grf`, `policytree`, `survtmle`, `concrete`, `EScvtmle`, `earth` and `tmle3`. | 4 |
| 37 | `00-case-study` L260 | `hernan2020whatif` here, `hernan2025whatif` elsewhere. | 3 |

**To verify against the source paper** (the reviewers flagged these from memory):

- `01-02` L66–76 attributes the handbook's seven steps to Petersen and van der Laan (2014) and shows that paper with five. Two reviewers recall seven different steps.
- `01-02` L41: the statin account may conflate immortal time bias with healthy-adherer bias. Two reviewers.

## 9. Decisions for you

1. **The running cohort.** Options: (a) build one simulated teaching cohort modelled on the HAART study, large enough to run, with a baseline-fixed exposure for Part II and time-varying treatment for Part III, and estimate the protocol estimand once; (b) keep `haartdat` for Part I only and stop calling it a running example. Option (a) is the larger rewrite but removes seven immortal-time caveats and three explanations of other data generators, and it is what makes the synthesis table possible. I recommend (a).
2. **Order of Part II**: g-computation, IPTW, positivity, Super Learner, TMLE.
3. **Time-to-event at the close of Part II** (recommended) or the end of Part III.
4. **The short course**: Appendix J in the book (recommended), or on the workshop site only.
5. **Treatment switching and digital twins**, both added this week: Extensions chapters E3 and E5 (recommended), technical appendices, or left where they are.
6. **Optimal treatment regimes**: Extensions (recommended) or out of the book.
7. **Interaction**: merged into effect modification (three reviewers; recommended) or kept as a separate trimmed chapter (MPH graduate).
8. **Clean-room chapter**: redo the "traditional" comparator as a correctly labelled matched analysis (fix-list item 25), and how much of the package tour to keep.
9. **Synthesis**: a standalone closing chapter (recommended) or the last section of the `lmtp` chapter.
10. **Off-book chapters** (`02-04b` HAL, `03-10` mediation, `03-11b` continuous-time TMLE): restore any as appendices? A-TMLE in Appendix G leans on HAL, which is commented out of the book.

## 10. Suggested order of work

1. **Whole-chapter moves and the reorder** (no rewriting): `03-09b`, `02-05` and the short course to appendices; Part II reorder; `05-01`, `03-14`, `04-03` and `03-11` to their new places; preface and "what comes next" lines. File names can stay, so links do not break.
2. **Splits**: cut the named sections of `03-05`, `03-05b`, `02-04`, `03-11`, `03-06`, `03-03b`, `01-03` and `03-04b` into appendix or Extensions files, leaving a one- or two-sentence summary and a link.
3. **Condense and delete duplicates**, chapter by chapter.
4. **Fix list** (section 8) and the single notation.
5. **Additions** (section 6), including the cohort decision.
6. **Render both sites and run the checks.**

Build notes: `_build-workshop.R` copies `_quarto.yml` as is, so appendices carry over to the WebR site. 24 of the book's 65 interactive cells are in the Super Learner chapter; those in the hand-coded section move with it to Appendix B.
