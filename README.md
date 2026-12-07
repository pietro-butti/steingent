# steingent

Study of the stability of tangent-based estimators (HAD, twin walkers) for
derivatives of expectation values in lattice gauge theory. Testbed: 2D U(1),
where exact results exist, so every number can be checked.

## Question

Does the tangent estimator stay usable as β grows, and which dynamics
(Langevin, HMC, friction HMC) makes it cheapest at equal cost?

## Start here

1. Read `ledger/MASTER.md`: the current gate, decisions, open questions.
2. Restate the current gate in 3 lines before doing anything else.
3. Read your own ledger (`ledger/<A|B|C|D>.md`) and the latest entries in `ledger/requests.md`.
4. Theory and notation: `docs/summary.md`. Candidate theories and exact
   results: `docs/theories.md`. Conventions: `docs/conventions.md`.

## Agents

| agent | role | writes to |
|---|---|---|
| A | theory sparring partner (no code) | `ledger/A.md` |
| B | Monte Carlo code and configurations | `src/mc/`, `ledger/B.md` |
| C | estimator code (HAD, Langevin, FK) | `src/est/`, `ledger/C.md` |
| D | trial design and test cards | `results/`, `ledger/D.md` |

## Rules

- Do not modify another agent's code. Ask in `ledger/requests.md`.
- Each ledger entry, one or two lines: `date | agent | what | evidence | status`.
- Only the project lead writes decisions into `ledger/MASTER.md`.
- Every result records the command, code version and seed.
- Reports: at most 10 lines, at most 3 points you are unsure about.
- Open a new gate only after the current one has passed.

## Layout

    ledger/     MASTER.md, A.md, B.md, C.md, D.md, requests.md
    docs/       summary.md, theories.md, conventions.md
    reference/  exact values (tables + script)
    vendor/     pre-existing dependencies, read-only (see vendor/VENDOR.md)
    src/mc/     Monte Carlo (B only); Lattice.jl lives in src/mc/Lattice.jl
    src/est/    estimators (C only)
    results/    one folder per trial: spec, command, table, plot

Language: Julia 1.11 (see `Manifest.toml`). Baseline of pre-existing code: git tag `pre-existing`.
