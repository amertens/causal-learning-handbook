# Reviewer: causal inference expert — Part VI, Synthesis, Appendices

Keys: EM = 03-04-effect-modification.qmd; INT = 03-04b-interactions-rwe.qmd; OTR = 03-04c-optimal-treatment-regimes.qmd; TTE = 03-11-time-to-event-competing-risks.qmd; HYB = 03-06-rwd-meets-rct-hybrid-designs.qmd; IBE = 03-14-identification-beyond-exchangeability.qmd; SYN = 04-03-case-study-synthesis.qmd.

## A. Chapter verdicts

- **EM** (5,240): SPLIT; 3,000 plus a 1,200-word interaction section. te-VIM and the tool catalogue are beyond a first course.
- **INT** (6,593): MERGE into EM as that section, rest to supplement. Four checklists, and much of it is effect modification by its own definition.
- **OTR** (2,911): TRIM; 2,500. Limitations, Software and Connections repeat the body.
- **TTE** (9,117; 737 code lines): SPLIT; 4,000, promoted to the spine. The estimand material is essential; the EIF derivation, three-language prototypes and second example are not.
- **HYB** (9,556; 622 code lines): SPLIT; 2,500. Estimator mechanics and digital twins are specialist.
- **IBE** (2,734): TRIM; 2,200, relocated to Part IV. Proximal section over-long.
- **SYN** (1,311): KEEP; 1,200, relocated after Part V. It must report estimates (E8).
- **glossary.qmd**: KEEP; 2,300, absorbing TTE's local glossary.
- **notation.qmd**: TRIM; 900 once notation is standardised (E1).
- **anotated_bibliography.Rmd**: MERGE into other_resources.Rmd. "In development" (L11); duplicates chapter-end sources.
- **other_resources.Rmd**: TRIM; 500. The software status list is perishable.

Part VI main text: 36,151 to about 15,400 words.

## B. Section-level actions (largest savings first)

1. **INT, about 5,400 words.** MOVE TO SUPPLEMENT: L144–204, L206–240, L271–399, L409–449, L452–465, L488–522. DELETE: L403–405 (C-TMLE, "needs custom code"), L469–484 and L524–534 (third and fourth checklists). Stay in EM: L62–141 condensed, plus "All four joint-exposure cells need support, and all four means must be averaged over one target population."
2. **HYB L832–1104, digital twins** (2,421 words, 165 code): MOVE TO SUPPLEMENT. Stay: "External data can also enter as a prediction used as a covariate; under randomisation a miscalibrated prediction costs precision, not bias, whereas substituting it for controls is an external control arm."
3. **HYB L522–660 and L663–790, ES-CV-TMLE and A-TMLE** (1,301 words, 138 code): MOVE TO APPENDIX. Stay (250 words): select versus correct; neither relaxes mean exchangeability (L140); report the RCT-only estimate (L820–828). A-TMLE is duplicated at 02-05-advanced-tmle.qmd L398–459; the appendix copy survives.
4. **TTE L409–731** (EIF, pseudo-code, R/Python/Julia prototypes; 223 code lines): MOVE the EIF and R prototype TO APPENDIX. DELETE Python and Julia (L581–731), which call undefined helpers in an R book. Stay: L380–389 and the `survtmle` call.
5. **HYB L1108–1290** (571 words, 128 code; the chapter's fifth worked example): MOVE TO SUPPLEMENT. L1294–1392 (720) CONDENSE to 200. L249–281 pseudocode DELETE. L162–181 CONDENSE to 80: one mechanism stated three times.
6. **TTE L767–1006, ART example** (667 words, 185 code): CONDENSE to 150; it contains no competing event. The heart-failure example (L1009–1286) survives. `concrete` (L760–764, L953–1006) MOVE TO APPENDIX.
7. **TTE L1396–1476** (900 words: scenarios, template, two checklists, default strategy): CONDENSE to 300. L1289–1375 DELETE (E4). L1514–1544 MERGE into glossary.qmd. L205–215 DELETE.
8. **EM L268–353, te-VIM and tool table** (698 words, 40 unrunnable lines): MOVE TO SUPPLEMENT. Stay: "Variable-importance parameters rank candidate modifiers with confidence intervals; they are exploratory." L404–429 DELETE (repeats L123–173). L357–386 CONDENSE to 100.
9. **Duplicates.**
   - Non-collapsibility: TTE L110–125 is the only numeric demonstration. Move it to 01-02-causal-roadmap.qmd L256–258; reduce 01-01-regression-vs-causal.qmd L93 and TTE L103 to pointers.
   - Intercurrent-event strategies: TTE L230–248 repeats 01-03-specifying-the-estimand.qmd L56–77. Keep TTE's table only.
   - Aalen–Johansen is explained three times (TTE L180–194, L1194–1239). Keep one.
10. **IBE L114–126** (420): CONDENSE to 150. **other_resources.Rmd L33–69** (441): CONDENSE to a table of packages the book uses.

## C. Must keep

- TTE L28–78 and L128–146 (five estimands; censoring at a competing event changes the estimand), L96–108 (hazard ratios), L172–202 (cumulative incidence), L251–292 (assumptions per estimand), L1009–1166 (three-estimand example).
- EM L96–102 (pre-treatment modifier; positivity within subgroups), L117 (prespecification), L392–400 (multiplicity), and two sentences from L197 (a CATE surface has no ordinary confidence interval).
- INT L56 (scale dependence) and L106–122 (toy table).
- OTR L87 and L184–207 (in-sample value is optimistic; the optimal value is non-regular).
- HYB L130–140, L144–160, L477–518, L820–828.
- IBE L73 (an instrument identifies a local effect) and L110 (a negative control detects bias, does not remove it).

## D. Order and coherence

1. TTE sits in Part VI, which index.qmd L70 calls reference. Yet the case-study outcome is mortality with dropout, and IPCW is first explained at TTE L356. Move the trimmed chapter to follow Part II.
2. SYN follows Part VI, but index.qmd L70 ends the first-time path at Part V. Place SYN directly after Part V; IBE L188 ("closes the book") then needs rewording.
3. IBE answers "exchangeability is not credible" and hands back to sensitivity analysis (L140). It belongs in Part IV after 03-05b-sensitivity-analysis.qmd.
4. "What comes next" pointers send readers backwards: EM L563 and INT L538 to Part IV, OTR L292 to Part V.
5. INT presumes C-TMLE, CV-TMLE, `drtmle`, marginal structural models and survival `lmtp` (L238, L405, L514–520), more than its topic needs.
6. Templates differ: INT opens with Summary and Key takeaways and has no questions; TTE has its own glossary; HYB has two question blocks (L1415, L1438).

## E. Inconsistencies and errors

1. **Potential-outcome notation.** Y(a) in 01-02-causal-roadmap.qmd L273–281 and glossary.qmd L16; Y^a in OTR L49, INT L68, TTE L86. HYB alone uses Y_a (L132), Y^{a=1} (L151) and Y(a) (L841). notation.qmd L51 records the variants instead of fixing them. Also: τ is a horizon (TTE L90, L399) and the CATE (OTR L56); Y_k is an at-risk indicator (TTE L399); W_C is a weight (TTE L362); the modifier is V (EM L18), then M (INT L53).
2. **Roadmap steps.** TTE L209–215 lists seven steps that differ from 01-02 and glossary.qmd L24 (no target trial, no interpretation).
3. **HYB target population.** PATE is defined unconditionally (L155), but the estimators target S=0 (L213, L232). The fusion estimand is called "trial-population" (L140, L473) yet averages over the pooled W (L497–501). The transport assumption appears at three strengths (L138, L180, L189).
4. **TTE diagnostics.** The "censoring model" (L1355–1357) regresses not-died on covariates, pooling administrative censoring and ignoring time; it says nothing about censoring weights. The ESS figure "falls only because fewer patients remain" (L1299). "ESS < 50" and 10% (L1342–1343) contradict 50% and 20% in 03-02-positivity-overlap.qmd L678–679.
5. **TTE, other.** L846–861 codes dropout as a competing event, contradicting L132–146. L1279 discards the covariance that `tmle_fit$var` supplies and calls the result "conservative", against L741. L272 writes an intervention as conditioning: "| competing event eliminated".
6. **EM.** L157–159 adjusts only for `cvd` and `eGFR` within age < 75; L168 teaches excluding the subgroup variable without saying continuous age still confounds. `tau_true` (L225) is a log-odds shift, and the forest "does not clearly recover" it (L264). Takeaways L511 cite scale and recoding that the body never covers.
7. **INT** breaks its own rule (L53) at L56, L58, L189 and L434, all baseline modifiers; L494 concedes "that is effect modification". L388 checks P(A | E, W) only, not the joint propensity L197 requires.
8. **SYN.**
   - IBE L188 promises "every estimate ... side by side"; SYN contains none (hard-coded table, L80–88).
   - L39 concedes the point-treatment analyses did not estimate the protocol's effect, and no rendered chapter fits `ltmle` or `lmtp` to the cohort.
   - 05-01-applied-lmtp-workflow.qmd simulates (L59) and contrasts with observed treatment (L36), not "never" (SYN L35).
   - L92 says only the standard-error method separates g-computation, IPTW and TMLE, omitting double robustness.
9. **Software.**
   - other_resources.Rmd L48 says `survtmle` and `concrete` are archived from CRAN. TTE builds both examples on them (L916, L963) and rates `survtmle` "Best advanced choice" (L326), never using `lmtp`.
   - `EScvtmle` is on CRAN per other_resources.Rmd L52, on GitHub per HYB L558.
   - index.qmd L193–209 omits `grf`, `policytree`, `survtmle`, `concrete`, `EScvtmle`, `earth`.
10. **HYB.** L872 has an unresolved "[cite: EMA CHMP 2022 ...]". L1110 says ES-CV-TMLE was not run; L569–648 run it, and the text reports no result ("we expect", L614, L650).
11. EM L474, OTR L92 and TTE L769 each analyse "ever initiated HAART" and disclaim the immortal time bias Part I teaches readers to avoid.

## F. Missing or unclear

1. Scale dependence of effect modification in EM's body (asserted only at L511; explained only at INT L56).
2. A longitudinal analysis of the running cohort for the protocol estimand, so SYN can compare numbers.
3. A worked IPCW example. TTE gives the formula (L362) and never computes censoring weights, and nothing links discrete-time hazards to the censoring nodes of Part III.
4. Generalizability versus transportability (trial nested in the target or not; inverse-probability versus inverse-odds weights). HYB's title promises both; L144–245 treats one.
5. EM never estimates a contrast of two subgroup effects with a confidence interval; the HAART subgroup TMLE is `eval: false` (L477).
6. OTR L65 promises a positivity check on rule-created groups; L232 only says "if".
7. RMST is defined (TTE L90–94) and never estimated: show it or cut it.
8. glossary.qmd lacks censoring, competing event, cumulative incidence, cross-fitting, double robustness, static/dynamic regime, modified treatment policy, transportability, local average treatment effect.
