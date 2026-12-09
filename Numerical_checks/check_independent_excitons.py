"""Checks of the equations of the article for independent excitons (Sec. IV A, "Origin in the poles of chi^(3)").

Notation of the article: f(w, E) = E - i gamma - w, Delta^n_ab = E_a - E_b + n wP.
  Eq. chi0_double: chi_0 ~ |mu_xg|^2 / (V f(w,E_x)^2) sum_pm sum_a |mu_ax|^2 / f(w, E_a pm wP)
                          + (1/V) sum_pm sum_{x' != x} sum_a 2 mu_xg mu_gx' mu_x'a mu_ax / [f(w,E_x) f(w,E_x') f(w,E_a pm wP)]
  Eq. pf: simple fractions (exact identities).
  Eq. chi0_poles: double pole weight |mu_xg|^2 sum |mu_ax|^2 / Delta^{pm1}_ax,
                  simple pole weight -|mu_xg|^2 sum |mu_ax|^2 / (Delta^{pm1}_ax)^2
                                     + 2 mu_xg sum_x' mu_gx' sum mu_x'a mu_ax / (Delta^0_x'x Delta^{pm1}_ax).
Model: three independent excitons (bosons) with dipoles between them, one damping 0.6 eV (pair_model.py).
"""
import numpy as np

import pair_model as pm

E, mu, nq, states, idx = pm.model(phase_filling=0.0)
gam = pm.uniform_gamma(E)
g, g0, wP = 0, pm.gam0, pm.wP
X = [pm.single(idx, j) for j in range(3)]
x = X[0]
f = lambda w, e: e - 1j * g0 - w
m2 = abs(mu[x, g]) ** 2
sgn = (1, -1)

print('1) First line of Eq. chi0_double vs all the sequences with two resonant coherences (full model)')
for w in (12.0, 12.9, 13.6, 14.5):
    full = pm.chi_classified(E, mu, gam, w, x)['double']
    eq = m2 / f(w, E[x]) ** 2 * sum(abs(mu[a, x]) ** 2 / f(w, E[a] + s * wP) for s in sgn for a in X)
    print(f'   w = {w:5.2f} eV   sequences {full:.10f}   Eq. {eq:.10f}   rel. diff {abs(full - eq) / abs(full):.1e}')

print('2) Simple fraction identities, Eq. pf (random complex d, real Delta)')
rng = np.random.default_rng(0)
for _ in range(3):
    d = complex(*rng.normal(size=2))
    D, e = rng.normal(size=2) * 2
    l1, r1 = 1 / (d * d * (d + D)), 1 / (D * d * d) - 1 / (D * D * d) + 1 / (D * D * (d + D))
    l2 = 1 / (d * (d + e) * (d + D))
    r2 = 1 / (e * D * d) - 1 / (e * (D - e) * (d + e)) + 1 / (D * (D - e) * (d + D))
    print(f'   rel. errors {abs(l1 - r1) / abs(l1):.1e}  {abs(l2 - r2) / abs(l2):.1e}')

print('3) Laurent coefficients of the full chi_0 at w_x = E_x - i gamma vs Eq. chi0_poles')
w0 = E[x] - 1j * g0
A, B = pm.laurent(lambda w: pm.chi0(E, mu, gam, w), w0)
Dl = lambda a, b, n: E[a] - E[b] + n * wP
A_eq = m2 * sum(abs(mu[a, x]) ** 2 / Dl(a, x, s) for s in sgn for a in X)
C_eq = m2 * sum(abs(mu[a, x]) ** 2 / Dl(a, x, s) ** 2 for s in sgn for a in X)
L_eq = sum(2 * mu[x, g] * mu[g, xp] * mu[xp, a] * mu[a, x] / (Dl(xp, x, 0) * Dl(a, x, s))
           for s in sgn for xp in X if xp != x for a in X)
print(f'   double pole: numerical {A:.10f}   Eq. {A_eq:.10f}')
print(f'   simple pole: numerical {B:.6f}')
print(f'      Eq. chi0_poles: weight term {-C_eq:.6f} + mixing {L_eq:.6f} = {-C_eq + L_eq:.6f}')
print(f'      rest (sequences not written: pump before the probe, ...) {B + C_eq - L_eq:.6f} '
      f'({abs(B + C_eq - L_eq) / abs(B) * 100:.1f}% of the simple pole)')
print(f'   shares of the simple pole: weight {abs(C_eq / B) * 100:.1f}%, mixing {abs(L_eq / B) * 100:.1f}%')
