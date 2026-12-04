# Vendored pre-existing code (imported before the fellowship)

| package | origin | version / commit | copied | licence | local changes |
|---|---|---|---|---|---|
| Lattice.jl (in src/mc/) | github.com/pietro-butti/Lattice.jl | <commit> | 2026-12-xx | MIT; Geometry adapted from LatticeGPU.jl (<licence>) | none |
| FormalSeries.jl | github.com/pietro-butti/FormalSeries.jl (fork of A. Ramos) | <commit> | 2026-12-xx | beer-ware notice per file | none |
| ADerrors.jl | local copy, upstream GitLab (unreachable) | <version from Project.toml> | 2026-12-xx | beer-ware notice per file | none |
| BDIO.jl | local copy, upstream GitLab (unreachable) | <version> | 2026-12-xx | <check> | none |

Rule: nobody edits vendor/. Changes go through the project lead.
Julia version used to build Manifest.toml: 1.11.4