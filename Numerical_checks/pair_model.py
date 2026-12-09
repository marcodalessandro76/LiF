"""Helpers shared by the checks: a model of three excitons with their pairs, the Laurent coefficients of chi_0 at the
exciton pole, and chi_0 split into classes of pathways by the resonance of the first and last coherence.

Model: excitons as bosons b_x (Fock states up to 3 quanta), energies Ex, dipoles mu_xg to the ground state, dipoles
m_x'x between excitons; optional phase filling (Pauli blocking: dipoles to the pairs smaller than for bosons). One
damping gamma for all the elements of the density matrix. Units: eV for energies, dipoles arbitrary.
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chi0_sos as m  # noqa: E402

wP, gam0 = 1.55, 0.6
Ex = np.array([12.9, 14.1, 15.2])
mug = np.array([1.0, 0.4, 0.2])
mint = np.array([[0, 2.0, 0.7], [2.0, 0, 1.5], [0.7, 1.5, 0]])


def model(phase_filling=0.0):
    """Return energies, dipole matrix, number of quanta, list of Fock states, index map."""
    nx = len(Ex)
    states = [s for s in itertools.product(range(4), repeat=nx) if sum(s) <= 3]
    E, mu, nq = m.boson_model(Ex, mug, m_intra=mint, phase_filling=phase_filling)
    idx = {s: i for i, s in enumerate(states)}
    return E, mu, nq, states, idx


def single(idx, j, nx=3):
    """Index of the single exciton j."""
    return idx[tuple(int(k == j) for k in range(nx))]


def pair(idx, i, j, nx=3):
    """Index of the pair of excitons i, j."""
    s = [0] * nx
    s[i] += 1
    s[j] += 1
    return idx[tuple(s)]


def uniform_gamma(E, g=gam0):
    return np.full((len(E), len(E)), g)


def chi0(E, mu, gam, w):
    return m.chi0_recursion(E, mu, gam, w, wP)


def laurent(fun, w0, r=0.05, N=256):
    """Coefficients A, B of chi = A/d^2 + B/d + regular, d = w0 - w, from contour integrals around w0."""
    th = 2 * np.pi * np.arange(N) / N
    z = r * np.exp(1j * th)
    vals = np.array([fun(w0 + zz) for zz in z])
    c = lambda k: np.mean(vals * z ** (-k))
    return c(-2), -c(-1)


def regular_value(fun, w0, r=0.05, N=128):
    """Value at w0 of a function regular at w0 (mean over a circle)."""
    z = r * np.exp(2j * np.pi * np.arange(N) / N)
    return np.mean([fun(w0 + zz) for zz in z])


def regular_derivative(fun, w0, r=0.05, N=128):
    z = r * np.exp(2j * np.pi * np.arange(N) / N)
    return np.mean([fun(w0 + zz) / zz for zz in z])


def chi_classified(E, mu, gam, w, x, tol=1e-9):
    """chi_0 split by the resonance with E_x of the first coherence (probe first) and of the radiating one.
    'double': both resonant; 'L': only the first; 'R': only the last; 'other': none."""
    n = len(E)
    dE = E[:, None] - E[None, :]
    resmask = np.abs(dE - E[x]) < tol
    out = {'double': 0, 'L': 0, 'R': 0, 'other': 0}
    for f in itertools.permutations([w, wP, -wP]):
        s1, s2, s3 = f[0], f[0] + f[1], sum(f)
        D = lambda s: dE - s - 1j * gam
        r0 = np.zeros((n, n), complex)
        r0[0, 0] = 1
        r1 = (mu @ r0 - r0 @ mu) / D(s1)
        r1res = np.where(resmask, r1, 0) if f[0] == w else np.zeros_like(r1)
        r1nr = r1 - r1res
        for lab, rr1 in (('res', r1res), ('nr', r1nr)):
            r2 = (mu @ rr1 - rr1 @ mu) / D(s2)
            r3 = (mu @ r2 - r2 @ mu) / D(s3)
            P_res = np.sum(mu.T * np.where(resmask, r3, 0))
            P_nr = np.sum(mu.T * np.where(resmask, 0, r3))
            if lab == 'res':
                out['double'] += P_res
                out['L'] += P_nr
            else:
                out['R'] += P_res
                out['other'] += P_nr
    return out
