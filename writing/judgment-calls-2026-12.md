# Judgment calls from the 2026-12 prose clarity pass

Items I did not decide on my own, from the independent target-reader review of three
chapters (one per part of the book) and from the chapter edits themselves. Each is
quoted so you can find it.

## 01-04 Design and time zero

1. **The design table contradicts itself in three places** (`@tbl-design-table`).
   "Time zero | First prescription date; for combinations, the later of the two | One
   entry per patient" sits beside "Repeat eligibility | Sequential trials at each
   eligible month, pooled | patients recur across trials". One entry per patient or
   many? And if time zero is the first prescription date, the grace period row
   ("Initiation within 6 months of eligibility") has nothing to grant, because
   eligibility and initiation are then the same day. Resolving this needs a decision
   about the running case study's design, so I left the table as it stands.
2. **A learning objective promises a lookback window** ("Set washout and lookback
   windows"). The chapter covers washout; "lookback" never reappears. Drop the word
   or add the material.
3. **Two figure captions restate their paragraphs almost sentence for sentence**
   (`@fig-ccw-comparison` and the discretization figure). Captions are chunk options,
   which this pass left alone.
4. **The `ccw-panel` chunk prints nothing**, so a reader cannot tell whether the panel
   came out as intended. One printed line would close it, but that is a code change.

## 02-05 Advanced TMLE

5. **Prose and a code comment disagree about `cvQinit`.** The prose says the `tmle`
   package cross-validates the initial outcome fit by default; the chunk comment says
   "Standard TMLE (no cross-validation)" and the call never sets the argument. The
   prose matches what the package does, so the comment is the loose one, but it is
   inside a chunk.
6. **"The two estimates agree to the third decimal place" is a verbal claim about
   computed numbers.** I checked it against the frozen output and it is true
   (-0.0140 and -0.0143), but it would be safer as an inline computation.
7. **`Y`, `A`, `Q0`, `Q1` are redefined mid-chapter with a different learner library.**
   A reader following along will think they are the same objects.
8. **The chapter carries three summary tables plus a table and a forest plot of the
   same three numbers.** Cutting one is a structural decision.

## 03-05b Sensitivity analysis

9. **The E-value grading table reads as a verdict scale** ("> 3.0 Strong",
   "Reasonably robust"), which Q3 of Check your understanding then rebuts ("a scale,
   not a verdict"). The table and the answer should not disagree.
10. **"Bias-corrected ATE" labels a quantity that rests on a bias parameter the
    analyst typed** (`gamma_sa = 0.08`, `delta_p_sa = 0.15`). "ATE under assumed bias"
    would be honest, but the label is inside a code chunk.
11. **The chunk at the contour plot abandons the running cohort for `psi_hat <- 0.15`**
    with no reason given, so the reader cannot connect it to the earlier contour.
12. **Thresholds given as rules with no provenance**: effective sample size below 0.5,
    clever covariate above 50, more than 20 percent affected, weights above 1000.

## Book-wide

13. **Captions are reader-facing prose but sit in chunk options**, which this pass was
    told not to touch. Three caption-level issues are therefore out of reach: two
    clause-joining semicolons and one personified proxy.
14. **Six classes of check false alarm remain**, now all logged as lessons: backticked
    R names read as internal labels; PAT-S12 on bulleted list items; PAT-W01 on
    "emulation" and "adhere"; PAT-S19 inside code annotations and `fig-cap` options;
    "cross-validated TMLE (CV-TMLE)" read as redefining TMLE; glossary entries of the
    form `**ABBR: Long Form.**` read as undefined acronyms; author initials and page
    numbers in a hand-written reference list. Configuring `writing/glossary.yml`'s
    `allow:` list and `config.yml`'s `allow_words` would silence most of them. Say the
    word and I will.
15. **Abbreviations dropped under G-12 because each was used once**: "(LATE)" and
    "(2SLS)" in the identification chapter, "(NCE)" and "(IPW)" in the diagnostics
    chapter. LATE in particular is a term many readers know by its abbreviation.
