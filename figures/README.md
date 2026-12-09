# Figure scripts and plotted data

Scripts that redraw Figure 1 and Supplementary Figure S1 of the manuscript from aggregate numbers only. They do not refit any model and use no clinician-level, licensed, or transaction-level records.

## Run

Use Python 3.10 or newer with matplotlib (already listed in the repository `requirements.txt`). From this directory:

```sh
python scripts/plot_figure_1.py
python scripts/plot_figure_s1.py
```

Each script writes PNG (300 dpi), TIFF (600 dpi, lossless LZW), PDF and SVG files to `rendered_figures/` (PNG, PDF and SVG copies are included here). Both scripts accept `--data-dir` and `--output-dir`.

## Contents

- `scripts/plot_figure_1.py`: two-panel Figure 1 (A, adjusted event-study coefficients with 95% CIs relative to year −1; B, descriptive weighted mean final scores by event year).
- `scripts/plot_figure_s1.py`: Supplementary Figure S1, cohort selection. The script checks the flow-chart arithmetic before drawing.
- `data/event_study.csv`: event-study coefficients, confidence bounds and nominal P values at full precision (`k` is event year; year −1 is the zero reference). Same values as `expected/event_study.csv`.
- `data/trajectories_and_support.csv`: weighted descriptive means by event year with the numbers of contributing surgeons and parent organizations. Same values as `expected/trajectories_and_support.csv`.
- `data/cohort_flow.csv`: every cohort-selection count shown in Supplementary Figure S1 (see Supplementary Table S3). The 3,304 noncontributing comparison surgeons equal 5,562 minus 2,258 and are an overall count, not a reason-specific breakdown.
- `rendered_figures/`: output of the scripts above.
- `FIGURE_LEGENDS.txt`: figure legends.

## Notes

The plotting scripts were rewritten from the retained aggregate outputs because the original plotting source was not kept. They reproduce the plotted numbers and the black-and-white layout; fonts and spacing may differ slightly from the images in the manuscript. Panel B is descriptive: follow-up composition changes by event year, and no error bars are shown.
