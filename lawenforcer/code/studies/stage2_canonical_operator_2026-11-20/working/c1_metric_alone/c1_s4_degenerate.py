# c1_s4_degenerate.py -- Test CFO / C1, script 4: the degenerate stratum in which the irreps a and d drop out.
# WHY: script 3 (F5) shows a and d are isotropic for every invariant Hermitian kinetic form, so a nondegenerate
# Lagrangian member is never positive. The only place a positive form could hide is a degenerate member whose
# kinetic form lives on b + c alone (edges bs, cp real; bp <-> cs a Hermitian-conjugate pair): the operator then
# does not contain a and d at all (they are undetermined), and b + c = (1,1/2) + (1,3/2) is a traceless symmetric
# tensor-spinor of one chirality, 18 components.
# DEFINITION (fixed before the run): K(xi) = B sigma(xi) on b + c with B any invariant pairing; "positive" = K(e^0)
# definite on b + c. K(e^0) is rotation invariant, so it is block-diagonal over spins: 5/2 (c only), 3/2 (b,c), 1/2 (b,c).
# EXPECTATIONS (written before the first run, not edited afterwards):
#  D1  The single-edge form K_bs(e^0) on b = spin 3/2 + spin 1/2 has eigenvalues of OPPOSITE sign on the two spins;
#      K_cp(e^0) on c = spin 5/2 + 3/2 + 1/2 is also indefinite. (Expectation by analogy with the Rarita-Schwinger
#      spin-1/2 component; not derived.) A definite form on b + c needs both diagonal blocks definite of one sign
#      (diagonal entries of a positive Hermitian matrix are positive), so D1 implies: no positive member anywhere.
#  D2  The symbol restricted to b + c -> p + s (18 x 18) is generically invertible with det = const g(xi,xi)^9, and
#      is not of Dirac type for any weights (no solution of the Clifford relations found from random starts).
# Output: out_s4_degenerate.txt
import numpy as np, sys, os
from scipy.optimize import least_squares
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from c1_common import nullspace

out = open(os.path.join(here, 'out_s4_degenerate.txt'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); out.write(s + '\n'); out.flush()

Z = np.load(os.path.join(here, 'data_s2b.npz'))
E, enames, Bs, src, tgt, Ps, Pt = Z['E'], [str(x) for x in Z['enames']], Z['Bs'], Z['src'], Z['tgt'], Z['Ps'], Z['Pt']
idx = {k: i for i, k in enumerate(enames)}
eta = np.diag([-1.0, 1, 1, 1])
rng = np.random.default_rng(11)
def rb(Pm):
    u, s, vh = np.linalg.svd(Pm); k = int((s > 1e-8).sum()); return u[:, :k]
bas = {x: rb(Ps[i]) for i, x in enumerate('abcd')}
tb = {t: rb(Pt[i]) for i, t in enumerate('pqrs')}
J = src[:3]
def spin_of(vecs):
    """spins of an invariant subspace spanned by columns vecs"""
    C = -sum(j @ j for j in J)
    Cr = np.linalg.lstsq(vecs, C @ vecs, rcond=None)[0]
    ev = np.linalg.eigvals(Cr).real
    return np.round((-1 + np.sqrt(1 + 4 * ev)) / 2, 3)

P('D1 single-edge Hermitian forms at xi = e^0')
for x, e in (('b', 'bs'), ('c', 'cp')):
    V = bas[x]
    # the invariant pairing restricted to conj(x) x partner is unique up to a complex scale; fix the phase so K is Hermitian
    Ks = [V.conj().T @ B @ E[idx[e]][0] @ V for B in Bs]
    K = max(Ks, key=lambda k: np.abs(k).max())
    # all B give proportional restrictions?
    prop = np.linalg.matrix_rank(np.array([k.reshape(-1) for k in Ks]), tol=1e-8)
    z = K[np.unravel_index(np.abs(K).argmax(), K.shape)]
    best = None
    for ph in np.exp(1j * np.linspace(0, np.pi, 3601)):
        d = np.abs(ph * K - (ph * K).conj().T).max()
        if best is None or d < best[0]: best = (d, ph)
    K = best[1] * K
    P('   edge %s on irrep %s: restrictions for the 4 pairings span a space of dim %d ; Hermiticity defect after phase fix %.1e' % (e, x, prop, best[0]))
    K = (K + K.conj().T) / 2
    ev, U = np.linalg.eigh(K)
    # eigenvalue by spin
    C = -sum(j @ j for j in J); Cr = V.conj().T @ C @ V   # V orthonormal columns; C preserves range
    res = {}
    for lam, u in zip(ev, U.T):
        c = (u.conj() @ Cr @ u).real
        res.setdefault(round((-1 + np.sqrt(1 + 4 * c)) / 2, 2), []).append(round(lam, 5))
    P('      eigenvalues of K(e^0) by rotation spin: %s' % {k: sorted(set(v)) for k, v in sorted(res.items())})
    P('      signature (%d,%d)' % ((ev > 1e-9).sum(), (ev < -1e-9).sum()))

P('D2 the symbol on b + c -> p + s')
Vs = np.hstack([bas['b'], bas['c']]); Vt = np.hstack([tb['p'], tb['s']])
sub = ['bp', 'bs', 'cp', 'cs']
def ssym(w):
    s = sum(w[i] * E[idx[e]] for i, e in enumerate(sub))
    return np.array([Vt.conj().T @ s[m] @ Vs for m in range(4)])
P('   sizes: source %d, target %d' % (Vs.shape[1], Vt.shape[1]))
for t in range(2):
    w = rng.normal(size=4) + 1j * rng.normal(size=4)
    s = ssym(w)
    vals = []
    for xi in (np.array([1.0, 0, 0, 0]), np.array([0.3, 1.1, -0.4, 0.2]), np.array([2.0, 0.5, 0.5, 1.0])):
        vals.append(np.linalg.det(np.tensordot(xi, s, axes=(0, 0))) / (xi @ eta @ xi) ** 9)
    P('   random weights %d: det/g^9 at three xi: %s' % (t, np.round(vals, 6)))
import itertools
inv = []
for r in range(1, 5):
    for ss in itertools.combinations(range(4), r):
        w = np.zeros(4, dtype=complex); w[list(ss)] = rng.normal(size=r) + 1j * rng.normal(size=r)
        if np.linalg.matrix_rank(ssym(w)[0], tol=1e-9) == 18: inv.append([sub[i] for i in ss])
P('   supports with invertible 18 x 18 symbol:', inv)
def dres(w):
    s = ssym(w); s0i = np.linalg.inv(s[0]); M = [s0i @ s[i] for i in (1, 2, 3)]
    r = []
    for i in range(3):
        for j in range(i, 3):
            r.append((M[i] @ M[j] + M[j] @ M[i] - 2 * (i == j) * np.eye(18)).reshape(-1))
    return np.concatenate(r)
def fun(x):
    try: r = dres(x[:4] + 1j * x[4:])
    except np.linalg.LinAlgError: return np.full(2 * 6 * 324, 1e3)
    return np.concatenate([r.real, r.imag])
best = np.inf; nconv = 0
for t in range(200):
    x0 = rng.normal(size=8)
    try: res = least_squares(fun, x0, method='lm', max_nfev=2000)
    except Exception: continue
    r = np.abs(fun(res.x)).max()
    best = min(best, r); nconv += (r < 1e-8)
P('   Dirac-type search on b + c: 200 random starts, %d converged ; smallest max-residual reached %.3e' % (nconv, best))
# Jordan structure for random weights and for the Hermitian sub-family
def jordan(w):
    s = ssym(w); M = np.linalg.inv(s[0]) @ s[3]
    ev = np.linalg.eigvals(M)
    return np.round(np.sort_complex(ev), 4), [18 - np.linalg.matrix_rank(np.linalg.matrix_power(M - lam * np.eye(18), n), tol=1e-7) for lam in (1.0, -1.0) for n in (1, 2, 3, 4)]
w = rng.normal(size=4) + 1j * rng.normal(size=4)
ev, jr = jordan(w)
P('   random weights: eigenvalues of sigma_0^-1 sigma_3 (expected +-1 only): min/max |ev| = %.4f / %.4f ; dim ker (M-1)^n n=1..4, (M+1)^n n=1..4: %s' % (np.abs(ev).min(), np.abs(ev).max(), jr))
out.close()
