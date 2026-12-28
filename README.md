# Does the Spacing Advantage Grow With Delay?

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23484598.svg)](https://doi.org/10.5281/zenodo.23484598)

Code, data and manuscript for:

> Wish, M. J. (2026). *Does the Spacing Advantage Grow With Delay? The Retention Advantage Ratio, Its Scale Dependence, and a Time-Based Alternative* (Version 2.0) [Preprint]. Zenodo. https://doi.org/10.5281/zenodo.23484598

Preprint, not peer reviewed. The PDF is `retention-advantage-ratio-preprint.pdf`. Version 2.0 supersedes version 1.1 (*The Retention Advantage Ratio: A Time-Indexed Framework for Evaluating Distributed Practice Efficiency*).

---

## What the paper says

Version 1.1 proposed the ratio R(t) = P_spaced(t) / P_massed(t) as a measure of how the spacing advantage grows with the retention interval. Version 2.0 tests that idea against cell-level data and finds that the answer depends on the measurement scale.

The practical message: an effect of a learning method is an effect at a delay. Every study should report exactly when its test was given, any claim that a benefit lasts needs a second, later test, and measuring how long it lasts takes about four.

1. **The ratio has a ceiling of 1 / P_massed.** It must rise as the massed baseline leaves the ceiling, whatever spacing does to forgetting.
2. **Three scales, three answers.** In the 26 cells of Cepeda et al. (2008), the mean change from 7 to 70 days is positive on the success-ratio scale, indistinguishable from zero on the odds scale, and negative in sign on the failure scale. For a 1-day gap the log success ratio rises while the log odds ratio falls.
3. **One result holds on every scale.** The advantage shrinks between 70 and 350 days at all four gaps tested at every delay. A power law with a shared time scale cannot produce that; a common floor near 12% recall can.
4. **A scale-free alternative.** The retention-time multiplier κ(t) = t / t_massed(P_spaced(t)), adapted from Loftus (1985), asks how many times longer the spaced condition takes to fall to a given level. Gaps of 5 to 50% of the delay give κ = 2.4 (95% CI 2.0 to 2.8). Recall and recognition give the same multipliers, and four other datasets give mostly similar but imprecise estimates. The largest of them, on a mathematical procedure, found no reliable spacing effect.

| Retention interval | Massed recall | Best-gap log ratio | Ceiling on the log ratio | κ at the 21-day gap |
|---|---|---|---|---|
| 7 days | 0.89 | 0.09 | 0.12 | 1.7 (extrapolated) |
| 35 days | 0.52 | 0.45 | 0.65 | 2.4 |
| 70 days | 0.29 | 0.74 | 1.22 | 2.7 |
| 350 days | 0.12 | 0.57 | 2.08 | 2.8 |

**Caveats.** The cell means were read from a published figure, and half of the recall standard errors were imputed. The detailed results rest on one study. The 5 to 50% band was chosen after seeing the data. See the Limitations section of the manuscript.

---

## Repository structure

```
.
├── main_rebuilt.tex                       # LaTeX manuscript (version 2.0)
├── retention-advantage-ratio-preprint.pdf # Compiled manuscript
├── data/
│   ├── cepeda2008_fig3.csv                # 26 cells digitized from Cepeda et al. (2008), Figure 3
│   └── other_studies.csv                  # Cells from five other experiments
├── retention_scales.py                    # The measures: three log contrasts, the multiplier, surfaces
├── run_analysis.py                        # All analyses; writes results/
├── make_tables.py                         # Writes tables/*.tex and every number used in the prose
├── make_figures.py                        # Writes figures/figure1.png ... figure5.png
├── test_analysis.py                       # Checks on the measures, the data and the manuscript numbers
├── results/                               # Output of run_analysis.py (CSV and JSON)
├── tables/                                # Output of make_tables.py
├── figures/                               # Output of make_figures.py
├── REVISION_PLAN.md                       # Why and how version 1.1 was reworked
├── LITERATURE_REVIEW.md                   # The literature behind the rework
├── requirements.txt
├── CITATION.cff
├── LICENSE
└── README.md
```

---

## Reproducing

```bash
pip install -r requirements.txt
python run_analysis.py        # about half a minute; writes results/
python make_tables.py         # writes tables/, including tables/numbers.tex
python make_figures.py        # writes figures/
python test_analysis.py       # 12 checks
pdflatex main_rebuilt.tex && pdflatex main_rebuilt.tex
```

No number in the manuscript is typed by hand: the prose reads its values from `tables/numbers.tex`. The bootstrap uses a fixed seed, so a rerun reproduces the manuscript exactly on the pinned versions.

---

## Data sources

- Cepeda, N. J., Vul, E., Rohrer, D., Wixted, J. T., & Pashler, H. (2008). Spacing effects in learning: A temporal ridgeline of optimal retention. *Psychological Science*, 19, 1095-1102. https://doi.org/10.1111/j.1467-9280.2008.02209.x
- Küpper-Tetzel, C. E., Erdfelder, E., & Dickhäuser, O. (2014). *Instructional Science*, 42, 373-388. https://doi.org/10.1007/s11251-013-9285-2
- Rohrer, D., & Taylor, K. (2006). *Applied Cognitive Psychology*, 20, 1209-1224. https://doi.org/10.1002/acp.1266
- Ebersbach, M., & Barzagar Nazari, K. (2020). *Frontiers in Psychology*, 11, 811. https://doi.org/10.3389/fpsyg.2020.00811
- Bahrick, H. P., Bahrick, L. E., Bahrick, A. S., & Bahrick, P. E. (1993). *Psychological Science*, 4, 316-321. https://doi.org/10.1111/j.1467-9280.1993.tb00571.x
- Rohrer, D., Dedrick, R. F., & Stershic, S. (2015). *Journal of Educational Psychology*, 107, 900-908. https://doi.org/10.1037/edu0000001

The header of each CSV in `data/` says how every value was obtained.

---

## Versions

- **v2.0.0** (December 2026): rebuilt around a reanalysis of cell-level data. New: ceiling on the log ratio, three-scale comparison, state-trace test, retention-time multiplier, surfaces with a common floor, design simulation. Removed: surface-derived optimal-gap ratios, the cost-adjusted ratio, and the sections on contextual interference, variability of practice and the new theory of disuse. The manuscript ends with a full list of changes.
- **v1.1.0** (October 2026): log-ratio reframing; corrected crossover formula, citations, DOIs, and the Bahrick and Phelps cost adjustment; long-delay model values qualified.
- **v1.0.1** (October 2026): first Zenodo archive of the original preprint.
- **v1.0-preprint**: original manuscript as first submitted.

---

## License

Code: MIT License.
Manuscript text and figures: © Michael J. Wish, released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The digitized values in `data/` are facts read from the cited publications; cite the original papers when using them.
