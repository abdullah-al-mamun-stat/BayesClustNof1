# Guide: Borrowing Strength Across a Series of N-of-1 Trials

The guide explains global and local borrowing of patient-specific treatment effects
in a series of N-of-1 trials, and how to use **BayesClustNof1** for it. It is published
twice, with the same text:

- as a PDF, `nof1_borrowing_guide.pdf` (20 pages), from the LaTeX source
  `nof1_borrowing_guide.tex`;
- as an article on the package website,
  <https://abdullah-al-mamun-stat.github.io/BayesClustNof1/articles/nof1-borrowing-guide.html>,
  from `vignettes/articles/nof1-borrowing-guide.Rmd`.

## Files

| File | Content |
|---|---|
| `nof1_borrowing_guide.tex`, `nof1_borrowing_guide.pdf` | the guide |
| `fig1_homehost.tex`, `fig1_homehost.pdf` | Figure 1, the home–host model and its moves (TikZ) |
| `fig2_prior.pdf`, `fig3_example.pdf`, `fig4_raynaud.pdf` | Figures 2–4 |
| `scripts/guide_numbers.R` | computes every number in the guide and writes the tables for Figures 2–4 |
| `scripts/guide_figures.py` | draws Figures 2–4 (PDF here, SVG in `vignettes/articles/figures/`) |
| `scripts/convert_guide.py` | turns the LaTeX guide into the website article |

## Rebuilding

From the package root, with BayesClustNof1 0.4.0 installed:

```sh
Rscript guide/scripts/guide_numbers.R                  # about 2 minutes; prints every number
python3 guide/scripts/guide_figures.py                 # Figures 2-4 (matplotlib, pandas)
cd guide && pdflatex fig1_homehost.tex                 # Figure 1
pdftocairo -svg fig1_homehost.pdf ../vignettes/articles/figures/fig1_homehost.svg
pdflatex nof1_borrowing_guide.tex && pdflatex nof1_borrowing_guide.tex && cd ..
python3 guide/scripts/convert_guide.py guide/nof1_borrowing_guide.tex \
  vignettes/articles/nof1-borrowing-guide.Rmd          # needs pandoc
```

All fits use the defaults of `nof1_fit()` (AR(1) errors, 20,000 iterations, first half
discarded) with seed 1 for `nof1_example` and seed 123 for `raynaud`, so the numbers are
the same on every computer. The website is built by the GitHub Actions workflow
`.github/workflows/pkgdown.yaml` and served from the `gh-pages` branch.
