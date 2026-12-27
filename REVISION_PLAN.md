# Revision Plan: Retention Advantage Ratio, Version 1.1 to 2.0

Status as of 27 December 2026. Phases 1 to 4 are done and are what version 2.0 contains. Phase 5 is what stands between version 2.0 and a journal submission.

## The problem with version 1.1

Version 1.1 claimed that the ratio R(t) = P_spaced / P_massed measures how the spacing advantage grows with the retention interval. Three things were wrong with that.

1. **The claim is scale-dependent.** "Grows with delay" is an interaction between schedule and retention interval. Loftus (1978) showed that a non-crossover interaction can be created or removed by rescaling the dependent variable, and the Slamecka and Loftus exchange of 1983 to 1985 fought this exact fight over degree of learning. Version 1.1 cited none of it.
2. **The ratio has a built-in ceiling.** Because P_spaced cannot exceed 1, R cannot exceed 1 / P_massed. Both conditions start near perfect recall, so R must rise as the massed baseline falls. Its growth over short delays is arithmetic.
3. **The evidence was a fitted surface.** The numbers came from the five-parameter surface in Cepeda et al. (2008), which misses massed recall at one year by a factor of 3.5 (0.036 predicted, 0.125 observed) and therefore inflates the one-year ratio to 5.16 against an observed 1.76.

## The contribution of version 2.0

One sentence: on the cell-level data, whether the spacing advantage grows with delay depends on the scale, except for a decline after 70 days that every scale shows, and a scale-free measure (how many times longer the spaced memory lasts) gives a stable answer of about 2.4 for well-chosen gaps.

Four parts, each tested:

- **Ceiling and identity.** log odds ratio = log success ratio + log failure ratio, and log success ratio is bounded by −ln P_massed. Analytic; checked numerically in `test_analysis.py`.
- **Three-scale reanalysis.** From 7 to 70 days the mean change over four gaps is +0.52 (95% CI 0.36 to 0.70) on the ratio scale, +0.34 (−0.08 to 0.76) on the odds scale and −0.18 (−0.51 to 0.14) on the failure scale. From 70 to 350 days it is negative on all three; on the ratio scale −0.33 (−0.61 to −0.06). The interim note in chat gave the upper bound as −0.07; −0.06 is the final value.
- **Retention-time multiplier κ.** Adapted from Loftus's horizontal comparison. Pooled κ for gaps of 5 to 50% of the delay is 2.4 (2.0 to 2.8) over 10 cells; 1.4 for shorter gaps and 1.3 for longer ones. Recall and recognition give the same multipliers (ratio 1.14, 0.91 to 1.47). A state-trace test supports the equal-state assumption (Spearman .994).
- **Floor.** Surfaces with a common floor near 0.12 halve the misfit of the published form and reproduce the late decline. A pure shared-scale power law cannot.

## What was done

**Phase 1. Literature.** Forgetting-rate measurement (Slamecka, Loftus, Wixted), removable interactions (Loftus, Wagenmakers), state-trace analysis (Bamber, Prince), gap by retention-interval studies, retrieval-practice forgetting-rate work, models. Written up in `LITERATURE_REVIEW.md`. All 37 reference DOIs resolve to the papers named, none retracted.

**Phase 2. Data.** The 26 recall and 26 recognition cell means of Cepeda et al. (2008) were read from the 600-ppi raster of their Figure 3, with standard errors read from the error bars where visible and imputed elsewhere. Validation: the digitized cells reproduce the four published t statistics (6.5, 8.7, 8.5, 3.9 against 6.5, 8.9, 8.6, 3.9) and percentage improvements (10, 57, 109, 76 against 10, 59, 111, 77). Cells were also taken from Küpper-Tetzel et al. (2014), Rohrer and Taylor (2006), Ebersbach and Barzagar Nazari (2020), Bahrick et al. (1993) and Rohrer et al. (2015).

**Phase 3. Analysis.** `run_analysis.py`: vertical contrasts with delta-method errors, between-interval contrasts by parametric bootstrap (10,000 draws), state trace by isotonic regression, κ by inverting a piecewise massed curve, six fitted surfaces, a design simulation. About half a minute to run. Twelve checks in `test_analysis.py` pass.

**Phase 4. Manuscript.** Rewritten from the title down. Every number in the prose is a macro written by `make_tables.py`, so text and results cannot drift apart. Eleven pages, five figures, six tables.

## Decisions that are yours

- **Title (settled: keep the new one).** Changed to "Does the Spacing Advantage Grow With Delay? The Retention Advantage Ratio, Its Scale Dependence, and a Time-Based Alternative". The old title promised a framework the data do not support. If you want the old name kept for continuity on Zenodo, change one line in the tex and `CITATION.cff`.
- **What was cut.** The optimal-gap ratio table, the cost-adjusted ratio, and the sections on contextual interference, variability of practice and the new theory of disuse. None of them is touched by the new analysis, and the motor-learning material was the weakest part of version 1.1. They are in git history if you want any of them back as a separate paper.
- **Old scripts.** `compute_Rt_analytical.py`, `generate_figures.py` and `test_model.py` are deleted from the working copy because the table they produce is withdrawn.
- **Nothing is committed or pushed.** The Zenodo new-version step is also yours.

## Phase 5. Before a journal submission

In order of how much each would strengthen the paper.

1. **Get the raw data.** Write to Cepeda or Pashler for the subject-level data of the 2008 study. That replaces digitization, gives real standard errors for all 52 cells, and allows item-level and subject-level bootstraps. It also lets the paper report κ for every gap with honest intervals at 350 days. This is the single largest upgrade available.
2. **Read the two papers the argument leans on.** Loftus (1985), "Evaluating forgetting curves", and Wixted (2022), "Absolute versus relative forgetting", could not be obtained in full. The manuscript's account of them rests on Loftus's own reply to Slamecka, on Wixted (1990) and on Rivera-Lares et al. (2023). Check both against the text before submitting. The other references cited without a full read are marked in `LITERATURE_REVIEW.md`; they carry less weight.
3. **Test the 5 to 50% band out of sample.** The band was chosen after seeing the Cepeda data. Two candidate datasets: the workplace training records of Kim et al. (2019), on request from the authors, and the Duolingo practice traces released with Settles and Meeder (2016). Both are observational, so they test whether κ is stable, not whether it is causal.
4. **Run one experiment designed for κ.** The simulation says four retention intervals with 50 per cell give a standard error of 0.11 on ln κ; two intervals bias the estimate from 2.5 down to 1.8. A massed baseline and two gaps at four log-spaced delays is about 600 participants online. Your planned Japanese flashcard self-experiment could serve as a single-subject pilot if it includes a massed baseline tested at four or more delays.
5. **Add a second response measure wherever possible.** The state-trace check is what licenses the horizontal comparison, and it currently rests on one study.
6. **Venue.** The paper is now a methods note with a reanalysis. That fits Memory & Cognition or Psychonomic Bulletin & Review better than Educational Psychology Review, which you weighed for version 1.1. Check current article types and fees before choosing.

## Known limits of version 2.0

- Digitized means; 13 of 26 recall standard errors imputed.
- The Rohrer and Taylor (2006) crossover is not reliable at the early delay, and a larger study of the same kind of task (Ebersbach and Barzagar Nazari, 2020) found no reliable spacing effect. κ = 2.4 is a result about verbal facts.
- One primary dataset; the other four have two retention intervals or four participants, and their κ intervals are wide (for example 3.4, 1.4 to more than 20).
- κ is unidentified where the massed curve is flat. Recall at 350 days is in that region.
- The data cannot separate a lower decay exponent from a stretched time scale.
- The floor is inferred from one massed cell.
