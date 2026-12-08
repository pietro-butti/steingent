# Commit hashes of c/g1: workspace branch and GitHub branch

The branch prepared for GitHub (column `GitHub`) has the commits of the workspace branch with the `*.pdf`, `*.png` and `*.csv` files of `results/G1/`
filtered out, so from the third commit on the hashes differ. Ledgers, tables and reports cite the workspace hashes as code
versions; this table maps them. The code in `src/` is identical in both columns.

| workspace | GitHub | cited as | subject |
|---|---|---|---|
| `1f716dc` | `1f716dc` |  | C: Langevin dynamics with tangent, G1 checks, run, analysis and cost scripts, G1 specification |
| `2935394` | `2935394` | code of the first G1 runs | C: g1_run.jl: code version as String (clean tree gave a SubString) |
| `25dfb54` | `455685a` |  | C: G1 results (table, csv, plots, cost ratio), plot script, ledger entries, request to B |
| `caf1f42` | `af3a852` |  | C: G1 plots resized for print, ledger: kurtosis and variance ranges corrected |
| `20b4558` | `a7f816c` |  | C: ledger: the cost ratio does not include the step-size extrapolation |
| `b1a6173` | `c5f2ce0` |  | C: g1_acceptance.jl: acceptance an accept/reject step would have given on the Langevin chains |
| `4860c31` | `37ceb70` | code of B's generator for the HMC ensembles (src/mc as on main) | C: G1: would-be acceptance of the Langevin chains (table, ledger entry) |
| `aa593d4` | `d713dab` |  | C: G1 on HMC ensembles: side runs from stored configurations (side_run!, g1h_run.jl), ensemble check, cost, analysis scripts |
| `21d8514` | `a201fec` |  | C: G1 on HMC ensembles: plot script |
| `3d726b6` | `1113e28` |  | C: g1h_cost.jl: two decimals for the cost ratios |
| `3c7b4f4` | `0e123b6` | code of the side runs on HMC configurations | C: g1h_plot.py: shorter axis label |
| `469c270` | `f9951a1` | code of the diagnostic repeat | C: g1h_run.jl: --noise-offset for independent repeats; analysis: variance ratio against the horizon; diagnostic repeat script |
| `b71ada1` | `5e369ba` | code of the small-step diagnostic | C: diagnostic side runs at L=4 beta=1 with a smaller step size; analysis works with two step sizes |
| `9152d8a` | `14ab9ec` |  | C: G1 rerun on HMC ensembles: ensemble check, cost, results, diagnostics at L=4 beta=1, ledger entries |
| `7d02b46` | `366bc1d` |  | C: ledger and README: wall times and step-size correlations corrected |
| `f611299` | `0c7649e` | final commit named in the reports | C: diagnostic at L=4 beta=1: linear fits of the combined sets; ledger corrected |
| `28def46` | `56e8b43` |  | C: G1 reports (PDF, LaTeX sources, figures, generators) in results/G1/report |
| `eddcac3` | `213f524` |  | C: note on the branch for GitHub (PDF, PNG and csv files of results/G1 filtered out) |
