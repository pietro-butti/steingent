# Vendored pre-existing code (imported before the fellowship)

| package | origin | version / commit | copied | licence | local changes |
|---|---|---|---|---|---|
| Lattice.jl (in src/mc/) | github.com/pietro-butti/Lattice.jl | 62e51b2 | 2026-12-04 | MIT; Geometry adapted from LatticeGPU.jl (licence to be checked) | none |
| FormalSeries.jl | github.com/pietro-butti/FormalSeries.jl (fork of A. Ramos) | 6092661 | 2026-12-04 | beer-ware notice per file | none |
| ADerrors.jl | local copy, upstream GitLab (unreachable) | 0.1.0 | 2026-12-04 | beer-ware notice per file | none |
| BDIO.jl | local copy, upstream GitLab (unreachable) | 0.1.0 | 2026-12-04 | beer-ware (LICENSE in directory) | none |

Rule: nobody edits vendor/. Changes go through the project lead.
Julia version used to build Manifest.toml: 1.11.4