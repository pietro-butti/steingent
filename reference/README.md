# reference/: exact results for 2D U(1)

- `exact_u1.py`: computes everything below (mpmath, 20 digits). `python3 exact_u1.py > u1_exact.md`.
- `u1_exact.md`: the table. Infinite volume, and torus L = 4 and L = 8, at beta = 0.5, 1, 2, 4, 8.
  Columns: plaquette, d(plaquette)/dbeta, Wilson loops of area 1, 2, 4 plaquettes, chi_t.
- `check_mc.py`: independent Metropolis run (L = 4, beta = 1, 2, 4) that validated the formulas.
  Agreement within 1.4 sigma on all of plaquette, W(1x2), W(2x2), chi_t (400k sweeps each).

Use for G0: B compares its plaquette (and, later, Wilson loops, chi_t) against the torus table at the same L and beta,
with autocorrelation-aware errors. Note the plaquette on the torus differs from I1/I0 at the 1e-3 level for L = 4,
and agrees with it to better than 1e-6 for L = 8 at beta <= 2: always compare with the table for the same L.
Sources of the formulas: character expansion; see the docstring of `exact_u1.py`.

Not included: SU(2) (Z = sum_j (2 I_{2j+1}(beta)/beta)^{N_P}) and fermions; add when needed.
