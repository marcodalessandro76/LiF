"""Check of the general expression of Appendix C (two-exciton states |B> with any energy E_B and any dipoles).

Sequences in which the probe acts first and creates |x><g|, followed by two pump photons (s = -+wP), radiating from a
coherence reached from |x><g|:
  (i)   ket, ket:  |x><g| -> |a><g|  -> |x><g|     weight  |mu_xg|^2 |mu_ax|^2,          a = g, x', B
  (ii)  bra, bra:  |x><g| -> |x><x'| -> |x><g|     weight  |mu_xg|^2 |mu_x'g|^2
  (iii) ket, bra:  |x><g| -> |B><g|  -> |B><x'|    weight -mu_xg mu_Bx mu_gx' mu_x'B
        bra, ket:  |x><g| -> |x><x'| -> |B><x'|    same weight
  chi_0 >= (1/V) sum_s { |mu_xg|^2/f_x^2 [ sum_a |mu_ax|^2/f(w,E_a+s) + sum_x' |mu_x'g|^2/f(w,E_x-E_x'+s) ]
           - sum_{x',B} mu_xg mu_gx' mu_Bx mu_x'B / [f_x f(w,E_B-E_x')] [1/f(w,E_B+s) + 1/f(w,E_x-E_x'+s)] }
  with f(w,E) = E - i gamma - w.  For E_B = E_x + E_x' and bosonic dipoles everything but a = x' cancels.
Numerical: the same sequences extracted from the density-matrix recursion of the model (pair_model.py).
"""
import itertools

import numpy as np

import chi0_sos as m
import pair_model as pm

g, g0, wP = 0, pm.gam0, pm.wP
f = lambda w, e: e - 1j * g0 - w


def sequences(E, mu, w, x, final):
    """Sum of the sequences with the probe first creating |x><g| and radiating from the coherences in `final`."""
    n = len(E)
    dE = E[:, None] - E[None, :]
    out = 0
    for p in itertools.permutations([w, wP, -wP]):
        if p[0] != w:
            continue
        D = lambda s: dE - s - 1j * g0
        r0 = np.zeros((n, n), complex); r0[0, 0] = 1
        r1 = (mu @ r0 - r0 @ mu) / D(p[0])
        r1m = np.zeros_like(r1); r1m[x, g] = r1[x, g]
        r2 = (mu @ r1m - r1m @ mu) / D(p[0] + p[1])
        r3 = (mu @ r2 - r2 @ mu) / D(sum(p))
        out += sum(mu[mm, nn] * r3[nn, mm] for nn, mm in final)
    return out


def formula(E, mu, w, x, X, pairs):
    """pairs[j] = index of the two-exciton state B = (x, X[j])."""
    tot = 0
    m2 = abs(mu[x, g]) ** 2
    A = [g] + X + list(pairs.values())
    for s in (wP, -wP):
        t1 = sum(abs(mu[a, x]) ** 2 / f(w, E[a] + s) for a in A)
        t2 = sum(abs(mu[xp, g]) ** 2 / f(w, E[x] - E[xp] + s) for xp in X)
        tot += m2 / f(w, E[x]) ** 2 * (t1 + t2)
        for j, xp in enumerate(X):
            B = pairs[j]
            wgt = mu[x, g] * mu[g, xp] * mu[B, x] * mu[xp, B]
            tot -= wgt / (f(w, E[x]) * f(w, E[B] - E[xp])) * (1 / f(w, E[B] + s) + 1 / f(w, E[x] - E[xp] + s))
    return tot


for label, kw in [('independent excitons (E_B = E_x + E_x\', bosons), no dipoles between excitons',
                   dict(m_intra=np.zeros((3, 3)))),
                  ('independent excitons, dipoles between excitons', dict(m_intra=pm.mint)),
                  ('interaction U = 0.2 eV (E_B = E_x + E_x\' + U)', dict(m_intra=pm.mint, U=0.2)),
                  ('Pauli blocking 0.15', dict(m_intra=pm.mint, phase_filling=0.15))]:
    E, mu, nq = m.boson_model(pm.Ex, pm.mug, **kw)
    _, _, _, states, idx = pm.model()
    X = [pm.single(idx, j) for j in range(3)]
    x = X[0]
    pairs = {j: pm.pair(idx, 0, j) for j in range(3)}
    final = [(x, g)] + [(pairs[j], X[j]) for j in range(3)]
    print(label)
    for w in (12.0, 12.9, 13.6):
        num = sequences(E, mu, w, x, final)
        frm = formula(E, mu, w, x, X, pairs)
        print(f'   w = {w:5.2f} eV  sequences {num:.6e}  formula {frm:.6e}  '
              f'rel. diff {abs(num - frm) / max(abs(num), 1e-300):.1e}')
    # with only the transitions between the excitons (a = x') kept
    w = 12.9
    only = sum(abs(mu[x, g]) ** 2 / f(w, E[x]) ** 2 * abs(mu[a, x]) ** 2 / f(w, E[a] + s) for s in (wP, -wP) for a in X)
    print(f'   at 12.9 eV, only the terms a = x\' (Eq. 19, first line): {only:.10f}')
