# G1 reports (Agent C, 2026-12-08)

| file | what | pages |
|---|---|---|
| `G1_hmc_report.pdf` | G1 rerun: tangent estimators as side runs on B's HMC ensembles. The current G1 report. | 3 |
| `G1_ensembles_report.pdf` | Generation of the HMC production ensembles: cost, Monte Carlo history, observables against exact, error analysis. | 1 |
| `G1_first_run_report.pdf` | First G1 run, on a self-generated Langevin chain. Kept for reference; its cost comparison is superseded by the rerun. | 3 |

The reports name `f611299` as the final commit: that is the commit of the results they describe. The commit that
added this folder only adds the report files.

## Sources

Each subfolder holds the LaTeX source, the vector figures and the generator of one report. The generators build the
tables from the csv files in `results/G1/` and `results/G1/hmc/`, so no number in a table is typed by hand.

- `g1_hmc/`: `make_g1h_report_tex.py`, `prose.json` (the text), `G1_hmc_report.tex`, figures.
- `ensembles/`: `make_ens_report_tex.py`, `ens_report.tex`, figure.
- `g1_first_run/`: `make_report_tex.py`, `G1_report.tex`, figures.

To rebuild one, from its subfolder (LaTeX engine: `tectonic`; `pdflatex` works on the `.tex` as well):

    python3 make_g1h_report_tex.py ../../hmc G1_hmc_report.tex prose.json && tectonic G1_hmc_report.tex
    python3 make_ens_report_tex.py ../../hmc ens_report.tex 4860c31 && tectonic ens_report.tex
    python3 make_report_tex.py ../.. G1_report.tex && tectonic G1_report.tex

The figure PDFs are the vector versions of the PNG plots in `results/G1/` and `results/G1/hmc/`, made by the plot
scripts in `src/est/` (`g1_plot.py`, `g1h_plot.py`, `g1h_ens_plot.py`; the last two take `pdf` as second argument).
