# Numerical checks of the sum over states of chi_0 (Sec. IV A of the article)

Checks of the expressions of chi_0 = 6 chi3(w; w, wP, -wP) in the exciton basis written in
`Paper-PumpProbe-NL-Chi/main.tex` (paragraph "Origin in the poles of chi^(3)"), on a small model: three excitons
(12.9, 14.1, 15.2 eV) and their pairs, dipoles to the ground state and between the excitons, one damping
gamma = 0.6 eV for all the elements of the density matrix, pump 1.55 eV. The model only tests the algebra: its
dipoles are arbitrary, and the relative sizes of the terms say nothing about LiF.

Run with any python 3 with numpy, from this folder: `python3 <script>.py > <script>.out`.

| Script | What it checks | Output |
|---|---|---|
| `chi0_sos.py` | The 8 Liouville pathways = density-matrix recursion, Eq. chi0_sos; bosons without dipoles between excitons give chi_0 = 0; exploratory: the sequences within the single-exciton coherences alone differ from the full chi_0 by 6-9% | `chi0_sos.out` |
| `check_independent_excitons.py` | Independent excitons (the case of the article): first line of Eq. chi0_double = all the sequences with two resonant coherences, at every w; simple fractions, Eq. pf; Laurent coefficients of the full chi_0 at E_x - i gamma vs Eq. chi0_poles | `check_independent_excitons.out` |
| `check_general_EB.py` | General two-exciton states (any E_B, any dipoles): the expression of Appendix C (sequences with the probe first, Eq. chi0_general) = the same sequences of the density-matrix recursion, with interaction U and Pauli blocking; for independent excitons it reduces to the first line of Eq. chi0_double at every w | `check_general_EB.out` |
| `check_general_pairs.py` | General pairs (Pauli blocking): double pole weight with Pi_xx', weight moved to the sidebands with Pi'_xx', decomposition of the simple pole; interaction and Pauli blocking make chi_0 nonzero | `check_general_pairs.out` |
| `check_line_fit.py` | Fit of Im chi_0 near the exciton with the change of the line (dS, dE, dGamma, Eq. line_change), vs the weight at the complex pole (Eq. dE_pole, real) and at the centre of the line (Eq. dE): with one exciton a at Delta = -0.35 eV and gamma = 0.6 eV the fit gives dGamma >> dE although the weight at the pole is real | `check_line_fit.out` |
| `pair_model.py` | Shared helpers (model, Laurent coefficients by contour integrals, classes of pathways) | |

Conventions: density matrix rho^(k)_nm(s) = E_k [mu, rho^(k-1)]_nm / (E_n - E_m - s - i gamma), chi_0 = sum over the
6 orderings of (w, wP, -wP) of Tr[mu rho^(3)] (unit fields, unit volume). f(w, E) = E - i gamma - w,
Delta^n_ab = E_a - E_b + n wP.

Results (2026-12-09): see the `.out` files. In short: pathways = recursion to 1e-15; bosons without dipoles between
the excitons give chi_0 ~ 1e-15; the double pole of Eq. chi0_double is exact (1e-15) and its weight is real; in this
model the simple pole is 95% weight moved to the sidebands, 0.5% mixing with the other excitons and 4.7% sequences
not written in the article (pump before the probe, ...).

2026-12-16, `check_line_fit.py`: pole dE 9.19, dGamma 0; line centre dE 0.99, dGamma 5.6; fit of Im of the first line
of Eq. chi0_double dE 0.33, dGamma 8.1 (residual 0.24); full chi_0 dE -1.06, dGamma 8.5 (residual 0.30).
