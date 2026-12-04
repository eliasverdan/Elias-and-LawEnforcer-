"""TS-N2: count of real quartic invariants of SU(2)_L x SU(2)_R x U(1)_{B-L} on (Phi, Delta_L, Delta_R), 20 real scalars,
with and without parity, by independent methods. numpy + pure python only.
 Method E (enumeration + numerical rank): all single-trace words of length 4 and products of two traces of length 2 in
          {Phi, Phi^dag, Phi~, Phi~^dag, D_L, D_L^dag, D_R, D_R^dag}; gauge-invariant ones are kept (tested on finite
          group elements); Re and Im parts; rank of the value matrix on random points.
 Method C (characters, exact integers): constant term of chi_{Sym^4}(a, b, z) (1 - a^2)(1 - b^2) on the torus.
 Method W (weight-space linear algebra): quartic polynomials in (z, zbar) of zero weight annihilated by the raising
          operators of both SU(2)s; parity acts on that kernel, trace -> even count.
Parity is applied in two forms: P (Phi -> Phi^dag, D_L <-> D_R) and C (Phi -> Phi^T, D_L <-> D_R^*), and CP.
Usage: python tsn2_counts.py > tsn2_counts_run1_output.txt
"""
import itertools
import sys
from collections import defaultdict

import numpy as np

import lr_model as lr

rng = np.random.default_rng(20261112)
print('python', sys.version.split()[0], 'numpy', np.__version__)

# ------------------------------------------------------------------ Method C: characters
def padd(p, q):
    r = defaultdict(int)
    for k, v in p.items():
        r[k] += v
    for k, v in q.items():
        r[k] += v
    return r

def pmul(p, q):
    r = defaultdict(int)
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            r[(k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])] += v1 * v2
    return r

def ppow_arg(p, n):
    """chi(g^n): exponents multiplied by n."""
    return {(k[0] * n, k[1] * n, k[2] * n): v for k, v in p.items()}

def chi_content(which):
    """character of the complex 10 (or sub-content) plus its conjugate: exponents (2 T3L, 2 T3R, B)."""
    p = defaultdict(int)
    if 'P' in which:
        for a in (1, -1):
            for b in (1, -1):
                p[(a, b, 0)] += 1
    if 'L' in which:
        for a in (2, 0, -2):
            p[(a, 0, 1)] += 1
    if 'R' in which:
        for b in (2, 0, -2):
            p[(0, b, 1)] += 1
    conj = {(-k[0], -k[1], -k[2]): v for k, v in p.items()}
    return padd(p, conj)

def count_sym4(which):
    chi = chi_content(which)
    p1, p2, p3, p4 = chi, ppow_arg(chi, 2), ppow_arg(chi, 3), ppow_arg(chi, 4)
    terms = [(1, pmul(pmul(p1, p1), pmul(p1, p1))), (6, pmul(pmul(p1, p1), p2)), (3, pmul(p2, p2)), (8, pmul(p1, p3)),
             (6, p4)]
    h4 = defaultdict(int)
    for c, t in terms:
        for k, v in t.items():
            h4[k] += c * v
    weyl = pmul({(0, 0, 0): 1, (2, 0, 0): -1}, {(0, 0, 0): 1, (0, 2, 0): -1})
    tot = pmul(h4, weyl)
    c0 = tot[(0, 0, 0)]
    assert c0 % 24 == 0
    return c0 // 24

print('\n=== Method C (characters, exact) ===')
cC = {}
for which in ('P', 'L', 'R', 'LR', 'PR', 'PL', 'PLR'):
    cC[which] = count_sym4(which)
    print('  content %-4s : %d invariant quartics' % (which, cC[which]))

# ------------------------------------------------------------------ Method E: enumeration
KEYS = ['P', 'Pd', 'Pt', 'Ptd', 'L', 'Ld', 'R', 'Rd']

def mats(x):
    P, L, R = lr.fields(x)
    Pt = lr.s2 @ P.conj() @ lr.s2
    return {'P': P, 'Pd': P.conj().T, 'Pt': Pt, 'Ptd': Pt.conj().T, 'L': L, 'Ld': L.conj().T, 'R': R, 'Rd': R.conj().T}

def random_group_element():
    def su2():
        v = rng.normal(size=4); v /= np.linalg.norm(v)
        return np.array([[v[0] + 1j * v[1], v[2] + 1j * v[3]], [-v[2] + 1j * v[3], v[0] - 1j * v[1]]])
    return su2(), su2(), np.exp(1j * rng.uniform(0, 2 * np.pi))

def act(x, g):
    uL, uR, z = g
    P, L, R = lr.fields(x)
    return lr.coords(uL @ P @ uR.conj().T, z * uL @ L @ uL.conj().T, z * uR @ R @ uR.conj().T)

words4 = list(itertools.product(KEYS, repeat=4))
cands = [('tr4', w) for w in words4] + [('tr22', w) for w in words4]
npts = 90
pts = [rng.normal(size=20) for _ in range(npts)]
gels = [random_group_element() for _ in range(3)]
tpts = [[act(x, g) for g in gels] for x in pts[:2]]

def evalc(kind, w, m):
    if kind == 'tr4':
        return np.trace(m[w[0]] @ m[w[1]] @ m[w[2]] @ m[w[3]])
    return np.trace(m[w[0]] @ m[w[1]]) * np.trace(m[w[2]] @ m[w[3]])

M0 = [mats(x) for x in pts]
MT = [[mats(y) for y in row] for row in tpts]
inv = []
for kind, w in cands:
    ok = True
    for i in range(2):
        v0 = evalc(kind, w, M0[i])
        for mt in MT[i]:
            if abs(evalc(kind, w, mt) - v0) > 1e-9 * (1 + abs(v0)):
                ok = False; break
        if not ok:
            break
    if ok:
        inv.append((kind, w))
print('\n=== Method E (enumeration + numerical rank) ===')
print('  candidates: %d words; gauge-invariant: %d' % (len(cands), len(inv)))
vals = np.array([[evalc(kind, w, m) for m in M0] for kind, w in inv])          # (ninv, npts) complex
real_rows = np.concatenate([vals.real, vals.imag], axis=0)
contents = {'P': {'P'}, 'L': {'L'}, 'R': {'R'}, 'LR': {'L', 'R'}, 'PR': {'P', 'R'}, 'PL': {'P', 'L'}, 'PLR': {'P', 'L', 'R'}}
cE = {}
for which, allowed in contents.items():
    sel = [i for i, (kind, w) in enumerate(inv) if all(k[0] in allowed for k in w)]
    rows = np.concatenate([vals[sel].real, vals[sel].imag], axis=0)
    sv = np.linalg.svd(rows, compute_uv=False)
    rank = int(np.sum(sv > 1e-9 * sv[0]))
    gap = sv[rank - 1] / sv[rank] if rank < len(sv) and sv[rank] > 0 else float('inf')
    cE[which] = rank
    print('  content %-4s : rank %d  (singular-value gap at the rank %.1e)' % (which, rank, gap))

# the 27 named invariants of lr_model span the same space?
B = lr.TensorBasis()
Vn = np.array([B.val(x) for x in pts]).T                                           # (27, npts)
svn = np.linalg.svd(Vn, compute_uv=False)
rank_named = int(np.sum(svn > 1e-9 * svn[0]))
both = np.concatenate([Vn, real_rows], axis=0)
svb = np.linalg.svd(both, compute_uv=False)
print('  named basis of lr_model: %d elements, rank %d (smallest/largest singular value %.2e);' %
      (B.K, rank_named, svn[-1] / svn[0]))
print('  rank of named + enumerated together: %d' % int(np.sum(svb > 1e-9 * svb[0])))
gens, gf = lr.gauge_generators()
worst = 0.0
for x in pts[:5]:
    G = B.grad(x)
    for t in gens:
        worst = max(worst, np.abs(G @ (t @ x)).max())
print('  named basis: max |t_A x . grad I_m| over 7 generators, 5 points: %.1e' % worst)

# parity on the named basis: I_m(P x) = sum_n Pmat[m, n] I_n(x)
def parity_matrix(fn):
    Vp = np.array([B.val(fn(x)) for x in pts]).T
    Pm, res, *_ = np.linalg.lstsq(Vn.T, Vp.T, rcond=None)
    Pm = Pm.T
    r = np.linalg.norm(Pm @ Vn - Vp) / np.linalg.norm(Vp)
    return Pm, r
print('  parity on the named basis (trace -> even count = (27 + trace)/2):')
PM = {}
for name, fn in (('P', lr.parity_P), ('C', lr.parity_C), ('CP', lr.cp)):
    Pm, r = parity_matrix(fn)
    PM[name] = Pm
    tr = np.trace(Pm)
    print('    %-2s: fit residual %.1e, involution error %.1e, trace %+.6f -> even %.6f' %
          (name, r, np.abs(Pm @ Pm - np.eye(B.K)).max(), tr, (B.K + tr) / 2))
# joint: even under both P and C (hence CP): projector trace
proj = (np.eye(B.K) + PM['P']) @ (np.eye(B.K) + PM['C']) / 4
print('    even under P and C together: %.6f' % np.trace(proj))
np.save('parity_matrices_named.npy', np.array([PM['P'], PM['C'], PM['CP']]))
for name in ('P', 'C', 'CP'):
    Pm = PM[name]
    even = [B.names[m] for m in range(B.K) if abs(Pm[m, m] - 1) < 1e-9]
    odd = [B.names[m] for m in range(B.K) if abs(Pm[m, m] + 1) < 1e-9]
    swap = [(B.names[m], B.names[n], round(float(Pm[m, n]), 6)) for m in range(B.K) for n in range(m + 1, B.K)
            if abs(Pm[m, n]) > 1e-9]
    print('    %-2s fixed (+1): %s' % (name, ' '.join(even)))
    print('       fixed (-1): %s' % ' '.join(odd))
    print('       exchanged pairs (sign): %s' % swap)

# ------------------------------------------------------------------ Method W: weight-space linear algebra
# complex coordinates u (10): Phi entries (row-major), Delta_L in (e12, s3/rt2, e21), Delta_R same; w = (u, ubar)
e12 = np.array([[0, 1], [0, 0]], complex); e21 = np.array([[0, 0], [1, 0]], complex)
CB = []
for k in range(4):
    E = np.zeros((2, 2), complex); E.reshape(-1)[k] = 1; CB.append(('P', E))
for nm in ('L', 'R'):
    for m in (e12, lr.s3 / lr.RT2, e21):
        CB.append((nm, m))

def cvec(P, L, R):
    out = np.zeros(10, complex)
    out[:4] = P.reshape(-1)
    for i, m in enumerate((e12, lr.s3 / lr.RT2, e21)):
        out[4 + i] = np.trace(m.conj().T @ L); out[7 + i] = np.trace(m.conj().T @ R)
    return out

def cfields(u):
    P = u[:4].reshape(2, 2)
    L = u[4] * e12 + u[5] * lr.s3 / lr.RT2 + u[6] * e21
    R = u[7] * e12 + u[8] * lr.s3 / lr.RT2 + u[9] * e21
    return P, L, R

def hol_generator(kind, T):
    """10x10 matrix G with delta u = i G u (holomorphic representation)."""
    G = np.zeros((10, 10), complex)
    Z = np.zeros((2, 2), complex)
    for j in range(10):
        e = np.zeros(10, complex); e[j] = 1
        P, L, R = cfields(e)
        if kind == 'L':
            d = (T @ P, T @ L - L @ T, Z)
        elif kind == 'R':
            d = (-P @ T, Z, T @ R - R @ T)
        else:
            d = (Z, L, R)
        G[:, j] = cvec(*d)
    return G

GL = [hol_generator('L', T) for T in lr.SU2]; GR = [hol_generator('R', T) for T in lr.SU2]; GB = hol_generator('B', None)

def deriv_matrix(Gplus, Gminus):
    """A (20x20) with delta w = A w for the complexified generator: block(G_plus, -conj(G_minus)) (factor i dropped)."""
    A = np.zeros((20, 20), complex)
    A[:10, :10] = Gplus; A[10:, 10:] = -Gminus.conj()
    return A

A_T3L = deriv_matrix(GL[2], GL[2]); A_T3R = deriv_matrix(GR[2], GR[2]); A_B = deriv_matrix(GB, GB)
A_Lp = deriv_matrix(GL[0] + 1j * GL[1], GL[0] - 1j * GL[1]); A_Rp = deriv_matrix(GR[0] + 1j * GR[1], GR[0] - 1j * GR[1])
for A in (A_T3L, A_T3R, A_B):
    assert np.allclose(A, np.diag(np.diag(A)), atol=1e-13), 'Cartan not diagonal in the chosen coordinates'
wt = np.array([np.diag(A_T3L).real, np.diag(A_T3R).real, np.diag(A_B).real]).T                  # (20, 3)

def weight_kernel(allowed):
    var = [i for i in range(20) if CB[i % 10][0] in allowed]
    monos = list(itertools.combinations_with_replacement(var, 4))
    W0 = [m for m in monos if np.allclose(sum(wt[i] for i in m), 0, atol=1e-9)]
    index0 = {m: i for i, m in enumerate(W0)}
    # build explicitly: D(w_j) = sum_k A[j, k] w_k
    mats_ = []
    for A in (A_Lp, A_Rp):
        tgt = {}
        ent = []
        for col, m in enumerate(W0):
            for pos in range(4):
                j = m[pos]
                for k in np.nonzero(np.abs(A[j, :]) > 1e-13)[0]:
                    mm = tuple(sorted(m[:pos] + (int(k),) + m[pos + 1:]))
                    r = tgt.setdefault(mm, len(tgt))
                    ent.append((r, col, A[j, k]))
        Mx = np.zeros((len(tgt), len(W0)), complex)
        for r, c, v in ent:
            Mx[r, c] += v
        mats_.append(Mx)
    Mx = np.concatenate(mats_, axis=0)
    u, s, vh = np.linalg.svd(Mx, full_matrices=True)
    rank = int(np.sum(s > 1e-9 * s[0]))
    ker = vh[rank:].conj().T                                 # columns: kernel basis in W0 coordinates
    gap = s[rank - 1] / max(s[rank] if rank < len(s) else 0.0, 1e-300)
    return W0, index0, ker, gap

print('\n=== Method W (zero-weight quartics killed by both raising operators) ===')
cW = {}
for which, allowed in contents.items():
    W0, index0, ker, gap = weight_kernel(allowed)
    cW[which] = ker.shape[1]
    print('  content %-4s : zero-weight monomials %4d, kernel dimension %d (gap %.1e)' % (which, len(W0), ker.shape[1], gap))

W0, index0, ker, gap = weight_kernel({'P', 'L', 'R'})
# parity as a linear map on the variables w -> S w (signed permutation here), then on monomials
# P-type: Phi -> Phi^dag = conj(Phi^T): antilinear on Phi but linear on Delta: handle per field below
def S_matrix(kind):
    S = np.zeros((20, 20), complex)
    for j in range(10):
        e = np.zeros(10, complex); e[j] = 1
        P, L, R = cfields(e)
        Z = np.zeros((2, 2), complex)
        if kind == 'P':
            lin = cvec(Z, R, L); anti = cvec(P.T, Z, Z)          # Phi -> conj(Phi)^T ; Delta_L <-> Delta_R
        elif kind == 'C':
            lin = cvec(P.T, Z, Z); anti = cvec(Z, R, L)          # Phi -> Phi^T ; Delta_L <-> conj(Delta_R)
        else:
            lin = np.zeros(10, complex); anti = cvec(P, L, R)    # CP: everything conjugated
        S[:10, j] += lin; S[10:, 10 + j] += lin.conj()
        S[:10, 10 + j] += anti; S[10:, j] += anti.conj()
    return S

def mono_action(S):
    """matrix of f(w) -> f(S w) on the span of W0 (S is a permutation here)."""
    assert np.allclose(np.abs(S).sum(axis=0), 1) and np.allclose(np.abs(S).max(axis=0), 1), 'not a signed permutation'
    Mx = np.zeros((len(W0), len(W0)), complex)
    ok = True
    for col, m in enumerate(W0):
        # f = prod w_j ; f(S w) = prod (S w)_j = prod sum_k S[j,k] w_k
        coeff = 1.0 + 0j; new = []
        for j in m:
            k = int(np.argmax(np.abs(S[j, :]))); coeff *= S[j, k]; new.append(k)
        mm = tuple(sorted(new))
        if mm in index0:
            Mx[index0[mm], col] += coeff
        else:
            ok = False
    return Mx, ok

print('  parity on the kernel (content PLR, dimension %d):' % ker.shape[1])
SW = {}
for kind in ('P', 'C', 'CP'):
    Mx, ok = mono_action(S_matrix(kind))
    Pk = ker.conj().T @ Mx @ ker
    leak = np.linalg.norm(Mx @ ker - ker @ Pk)
    SW[kind] = Pk
    tr = np.trace(Pk).real
    print('    %-2s: maps zero-weight space to itself: %s; kernel preserved to %.1e; trace %+.6f -> even %.6f' %
          (kind, ok, leak, tr, (ker.shape[1] + tr) / 2))
projW = (np.eye(ker.shape[1]) + SW['P']) @ (np.eye(ker.shape[1]) + SW['C']) / 4
print('    even under P and C together: %.6f' % np.trace(projW).real)

print('\n=== summary ===')
print('  content   characters  enumeration  weight-space')
for which in ('P', 'L', 'R', 'LR', 'PR', 'PL', 'PLR'):
    print('  %-8s  %6d      %6d       %6d' % (which, cC[which], cE[which], cW[which]))
agree = all(cC[w] == cE[w] == cW[w] for w in cC)
print('  all three methods agree on every sub-content:', agree)
print('  the group contains U(1)_{B-L} with B-L = 2 on both triplets and 0 on Phi, so every invariant is neutral under')
print('  fermion number; no further projection is needed (unlike SU(4), which contains B-L only mod 4).')
