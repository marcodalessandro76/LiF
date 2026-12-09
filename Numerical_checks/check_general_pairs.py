"""Checks of the general version (pairs with energy E_x + E_x' but dipoles not bosonic: Pauli blocking), kept in the
LaTeX comments of the article and in the earlier drafts.

  Double pole weight  A_x = |mu_xg|^2 sum_pm sum_x' [ |mu_x'x|^2/(E_x'-E_x-+wP) + Pi_xx'/(E_x'-+wP) ],
                      Pi_xx' = |mu_{xx',x}|^2 - (1+delta_xx')|mu_x'g|^2
  Weight moved to the sidebands  C_x = |mu_xg|^2 sum_pm sum_x' [ |mu_x'x|^2/(E_x'-E_x-+wP)^2 + Pi'_xx'/(E_x'-+wP)^2 ],
                      Pi'_xx' = |mu_{xx',x}|^2 + (1+delta_xx')|mu_x'g|^2 - 2 M_xx'/|mu_xg|^2,
                      M_xx' = mu_xg mu_gx' mu_{xx',x} mu_{x',xx'}
  Simple pole  B_x = -C_x + (sequences with one resonant coherence).
Also: bosons without dipoles between the excitons give chi_0 = 0; interaction and Pauli blocking give chi_0 != 0.
"""
import numpy as np

import chi0_sos as m
import pair_model as pm

g, g0, wP = 0, pm.gam0, pm.wP
sgn = (1, -1)

print('1) chi_0 of bosonic excitons (3 excitons, damping 0.6 eV), max over 11-15 eV')
ws = np.linspace(11, 15, 9)
m0 = np.zeros((3, 3))
for label, kw in [('no dipoles between excitons', dict(m_intra=m0)),
                  ('interaction U = 0.2 eV', dict(m_intra=m0, U=0.2)),
                  ('Pauli blocking 0.1', dict(m_intra=m0, phase_filling=0.1)),
                  ('dipoles between excitons', dict(m_intra=pm.mint))]:
    E, mu, nq = m.boson_model(pm.Ex, pm.mug, **kw)
    gam = pm.uniform_gamma(E)
    print(f'   {label:30s} max|chi_0| = {max(abs(pm.chi0(E, mu, gam, w)) for w in ws):.3e}')

for pf in (0.0, 0.15):
    E, mu, nq, states, idx = pm.model(phase_filling=pf)
    gam = pm.uniform_gamma(E)
    X = [pm.single(idx, j) for j in range(3)]
    x = X[0]
    m2 = abs(mu[x, g]) ** 2
    w0 = E[x] - 1j * g0
    A, B = pm.laurent(lambda w: pm.chi0(E, mu, gam, w), w0)
    A_eq = C_eq = 0
    for s in sgn:
        for j, xp in enumerate(X):
            P = pm.pair(idx, 0, j)
            M = mu[x, g] * mu[g, xp] * mu[P, x] * mu[xp, P]
            dlt = 1 + (xp == x)
            Pi = abs(mu[P, x]) ** 2 - dlt * abs(mu[xp, g]) ** 2
            Pi2 = abs(mu[P, x]) ** 2 + dlt * abs(mu[xp, g]) ** 2 - 2 * M / m2
            A_eq += m2 * (abs(mu[xp, x]) ** 2 / (E[xp] - E[x] - s * wP) + Pi / (E[xp] - s * wP))
            C_eq += m2 * (abs(mu[xp, x]) ** 2 / (E[xp] - E[x] - s * wP) ** 2 + Pi2 / (E[xp] - s * wP) ** 2)
    cls = lambda w: pm.chi_classified(E, mu, gam, w, x)
    one = pm.regular_value(lambda w: (cls(w)['L'] + cls(w)['R']) * (E[x] - 1j * g0 - w), w0)
    print(f'2) Pauli blocking {pf}: double pole numerical {A:.8f}  formula {A_eq.real:.8f}')
    print(f'   simple pole numerical {B:.6f}   -C_x + one-resonance sequences {-C_eq + one:.6f}'
          f'   (-C_x = {-C_eq:.6f})')
