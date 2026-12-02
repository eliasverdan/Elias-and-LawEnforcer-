"""sgl_variant_generic_orbits.py -- variant (not verdict-bearing) of the frozen protocol
RESULTS_2026-09-27_sigma2_gauss_lead.md: is the Gauss block B = |H|^2 - |II|^2 of a generic (principal) U(n)-orbit
in Sym^2(C^n) (flat trace metric) zero at every point, or only at the frozen run's random point (T3)?

Same orbit routine as scripts/sgl_tests.py (orbit_block). First run inline on 27 Sep; this file reproduces it.
"""
import numpy as np

rng = np.random.default_rng(1234567)


def orbit_block(gens, w, tol=1e-10):
    A = np.array(gens)
    T = np.einsum('amn,n->am', A, w)
    h = T @ T.T
    ev, U = np.linalg.eigh(h)
    keep = ev > tol * ev.max()
    k = int(keep.sum())
    C = (U[:, keep] / np.sqrt(ev[keep])).T
    E = C @ T
    XXw = np.einsum('amn,bn->abm', A, T)
    IIr = np.einsum('ia,jb,abm->ijm', C, C, XXw)
    IIs = 0.5 * (IIr + IIr.transpose(1, 0, 2))
    IIp = IIs - np.einsum('ijm,lm,ln->ijn', IIs, E, E)
    Hm = np.einsum('iim->m', IIp)
    return float(Hm @ Hm - np.einsum('ijm,ijm->', IIp, IIp)), float(Hm @ Hm), float(np.einsum('ijm,ijm->', IIp, IIp)), k


def setup(n):
    WB = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n), complex)
            if i == j:
                E[i, i] = 1
            else:
                E[i, j] = E[j, i] = 1 / np.sqrt(2)
            WB += [E, 1j * E]
    WB = np.array(WB)

    def co(H):
        return np.array([np.real(np.trace(H @ B.conj().T)) for B in WB])
    ub = []
    for j in range(n):
        m = np.zeros((n, n), complex); m[j, j] = 1j; ub.append(m)
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = 1; m[k, j] = -1; ub.append(m)
            m = np.zeros((n, n), complex); m[j, k] = 1j; m[k, j] = 1j; ub.append(m)
    gens = [np.array([co(X @ B + B @ X.T) for B in WB]).T for X in ub]
    return co, gens


for n in (2, 3, 4, 8):
    co, gens = setup(n)
    vals = []
    for _ in range(5 if n < 8 else 3):
        M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        H = M + M.T
        H = H / np.sqrt(np.trace(H @ H.conj().T).real)
        vals.append(orbit_block(gens, co(H)))
    print('U(%d) on Sym^2(C^%d): generic orbits' % (n, n))
    for B, H2, II2, k in vals:
        print('   dim %2d   |H|^2 = %12.6f   |II|^2 = %12.6f   B = %+.3e' % (k, H2, II2, B))
