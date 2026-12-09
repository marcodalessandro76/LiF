"""Checks of the sum over states of chi_0 = 6 chi3(w; w, wP, -wP) in a damped density-matrix model.

Model: eigenstates |n> (ground g = 0), dipole matrix mu, dampings gamma_nm (coherences) and gamma_nn (populations).
Recursion (hbar = 1, V = -mu E, E(t) = sum E(w) e^{-iwt}):
    rho^(k)_nm(s_k) = E_k [mu, rho^(k-1)]_nm / (E_n - E_m - s_k - i gamma_nm)
chi_0(w) = sum over the 6 orderings of (w, wP, -wP) of Tr[mu rho^(3)(w)] (unit fields, unit volume).
"""
import itertools
import numpy as np

rng = np.random.default_rng(1)


def chi0_recursion(E, mu, gam, w, wP):
    n = len(E)
    rho0 = np.zeros((n, n), complex)
    rho0[0, 0] = 1
    tot = 0
    for f in itertools.permutations([w, wP, -wP]):
        rho, s = rho0, 0.0
        for fk in f:
            s += fk
            D = E[:, None] - E[None, :] - s - 1j * gam
            rho = (mu @ rho - rho @ mu) / D
        tot += np.trace(mu @ rho)
    return tot


def chi0_pathways(E, mu, gam, w, wP):
    """Explicit 8 Liouville pathways (K = ket, B = bra action), sign (-1)^(number of B)."""
    D = lambda s: E[:, None] - E[None, :] - s - 1j * gam
    g = 0
    tot = 0
    for f in itertools.permutations([w, wP, -wP]):
        s1, s2, s3 = f[0], f[0] + f[1], sum(f)
        D1, D2, D3 = D(s1), D(s2), D(s3)
        m = mu
        # KKK: (a,g)->(b,g)->(c,g), final mu_gc
        tot += np.einsum('c,cb,ba,a,a,b,c->', m[g], m, m, m[:, g], 1 / D1[:, g], 1 / D2[:, g], 1 / D3[:, g])
        # KKB: (a,g)->(b,g)->(b,c), final mu_cb
        tot -= np.einsum('cb,c,ba,a,a,b,bc->', m, m[g], m, m[:, g], 1 / D1[:, g], 1 / D2[:, g], 1 / D3)
        # KBK: (a,g)->(a,b)->(c,b), final mu_bc ; factors mu_ag, -mu_gb, mu_ca
        tot -= np.einsum('bc,ca,b,a,a,ab,cb->', m, m, m[g], m[:, g], 1 / D1[:, g], 1 / D2, 1 / D3)
        # KBB: (a,g)->(a,b)->(a,c), final mu_ca ; mu_ag, -mu_gb, -mu_bc
        tot += np.einsum('ca,bc,b,a,a,ab,ac->', m, m, m[g], m[:, g], 1 / D1[:, g], 1 / D2, 1 / D3)
        # BKK: (g,a)->(b,a)->(c,a), final mu_ac ; -mu_ga, mu_bg, mu_cb
        tot -= np.einsum('ac,cb,b,a,a,ba,ca->', m, m, m[:, g], m[g], 1 / D1[g], 1 / D2, 1 / D3)
        # BKB: (g,a)->(b,a)->(b,c), final mu_cb ; -mu_ga, mu_bg, -mu_ac
        tot += np.einsum('cb,ac,b,a,a,ba,bc->', m, m, m[:, g], m[g], 1 / D1[g], 1 / D2, 1 / D3)
        # BBK: (g,a)->(g,b)->(c,b), final mu_bc ; -mu_ga, -mu_ab, mu_cg
        tot += np.einsum('bc,c,ab,a,a,b,cb->', m, m[:, g], m, m[g], 1 / D1[g], 1 / D2[g], 1 / D3)
        # BBB: (g,a)->(g,b)->(g,c), final mu_cg ; -mu_ga, -mu_ab, -mu_bc
        tot -= np.einsum('c,bc,ab,a,a,b,c->', m[:, g], m, m, m[g], 1 / D1[g], 1 / D2[g], 1 / D3[g])
    return tot


def boson_model(Ex, mu_gx, m_intra, U=0.0, nmax=3, phase_filling=0.0):
    """Excitons as bosons b_x, Fock states up to nmax quanta. H = sum E_x n_x + U/2 sum n_x(n_x-1) (+ cross U).
    mu = sum mu_gx (b_x + b_x^+) [1 - phase_filling * N] + sum m_xx' b_x^+ b_x'."""
    nx = len(Ex)
    states = [s for s in itertools.product(range(nmax + 1), repeat=nx) if sum(s) <= nmax]
    idx = {s: i for i, s in enumerate(states)}
    N = len(states)
    b = [np.zeros((N, N)) for _ in range(nx)]
    for s in states:
        for x in range(nx):
            if s[x] > 0:
                t = list(s); t[x] -= 1
                b[x][idx[tuple(t)], idx[s]] = np.sqrt(s[x])
    nop = [bx.T @ bx for bx in b]
    Ntot = sum(nop)
    H = sum(E * n for E, n in zip(Ex, nop)) + U / 2 * (Ntot @ Ntot - Ntot)
    A = sum(m * bx for m, bx in zip(mu_gx, b))
    A = A - phase_filling * (Ntot @ A + A @ Ntot) / 2
    mu = A + A.T + sum(m_intra[i, j] * b[i].T @ b[j] for i in range(nx) for j in range(nx))
    E = np.diag(H).copy()
    assert np.allclose(H, np.diag(E))
    order = np.argsort([sum(s) for s in states], kind='stable')
    assert order[0] == 0
    return E, mu, np.array([sum(s) for s in states])


def gammas(nq, gc, gp):
    gam = np.full((len(nq), len(nq)), gc)
    np.fill_diagonal(gam, gp)
    return gam


if __name__ == '__main__':
    wP = 1.55
    # 1) pathways == recursion, random model
    n = 6
    E = np.r_[0, np.sort(rng.uniform(10, 30, n - 1))]
    mu = rng.normal(size=(n, n)); mu = mu + mu.T
    gam = rng.uniform(0.2, 0.7, (n, n)); gam = (gam + gam.T) / 2
    for w in (12.0, 13.3):
        a, b2 = chi0_recursion(E, mu, gam, w, wP), chi0_pathways(E, mu, gam, w, wP)
        print('pathways vs recursion', w, abs(a - b2) / abs(a))

    # 2) bosonic excitons, uniform damping
    Ex = np.array([12.9, 13.6, 14.4])
    mug = np.array([1.0, 0.3, 0.0])
    m0 = np.zeros((3, 3))
    mint = np.array([[0, 2.0, 0.5], [2.0, 0, 1.5], [0.5, 1.5, 0]])
    ws = np.linspace(11, 15, 9)
    for label, kw in [('bosons, no intra dipole', dict(m_intra=m0)),
                      ('bosons, U = 0.2', dict(m_intra=m0, U=0.2)),
                      ('bosons, phase filling 0.1', dict(m_intra=m0, phase_filling=0.1)),
                      ('bosons, intra dipoles', dict(m_intra=mint))]:
        E, mu, nq = boson_model(Ex, mug, **kw)
        gam = gammas(nq, 0.6, 0.6)
        chi = np.array([chi0_recursion(E, mu, gam, w, wP) for w in ws])
        print(f'{label:28s} max|chi0| = {abs(chi).max():.3e}')

    # 3) bosons with intra dipoles: chi0 from the single-exciton manifold only (ket-only + bra-only pathways)
    E, mu, nq = boson_model(Ex, mug, m_intra=mint)
    gam = gammas(nq, 0.6, 0.6)
    keep = nq <= 1
    E1, mu1, g1 = E[keep], mu[np.ix_(keep, keep)], gam[np.ix_(keep, keep)]

    def coh_only(E, mu, gam, w, wP):
        D = lambda s: E[:, None] - E[None, :] - s - 1j * gam
        X = np.arange(1, len(E))
        tot = 0
        for f in itertools.permutations([w, wP, -wP]):
            s1, s2, s3 = f[0], f[0] + f[1], sum(f)
            dk = lambda s: 1 / D(s)[X, 0]
            db = lambda s: 1 / D(s)[0, X]
            M, v = mu[np.ix_(X, X)], mu[X, 0]
            tot += v @ (dk(s3) * (M @ (dk(s2) * (M @ (dk(s1) * v)))))
            tot -= v @ (db(s3) * (M @ (db(s2) * (M @ (db(s1) * v)))))
        return tot

    for w in (12.0, 12.9, 13.8):
        a = chi0_recursion(E, mu, gam, w, wP)
        c = coh_only(E1, mu1, g1, w, wP)
        print(f'w={w}: full {a:.5e}  single-exciton coherences {c:.5e}  rel diff {abs(a - c) / abs(a):.1e}')
