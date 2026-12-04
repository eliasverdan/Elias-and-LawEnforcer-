"""rr1_chk_u.py -- CHK-U of PROTOCOL_RR1.txt (12 Nov 2026).

Question: do the two facts behind ITL s.2(b) (Schur; the U(8) rotation V_W preserves every sector and commutes with
the base data) still give U(8) invariance when
  (i)  the Majorana field is operator-valued on H_X (a field depending on the fibre coordinate, not commuting with A),
  (ii) the functional is a PS-invariant functional other than Tr K f(A (x) 1 + 1 (x) D^2): odd/first-order forms,
       complex powers, log det, Krein-adjoint products, relative traces, split regulators, singular-value-ordered
       (Dixmier-like) sums, diagonal-kernel densities at one fibre point, products of several such?
Controls (the check is void unless all behave as stated):
  K1  ITL C4 reproduced with constant H (n = 1): invariant.
  K2  ITL C5: a weight outside the commutant breaks the invariance at O(1).
  K3  a PS-generator insertion  sum_a Tr(T_a D T_a D)  is NOT invariant (ITL l.141-142, PSG control C1).
  K4  a generic L-R (Dirac-type, complex) block switched on breaks it (ITL s.2(e)).
  K5  a Pati-Salam action on H_X with a generator coupling sum_a rho(T_a) (x) pi(T_a) in the operator breaks it.

The finite space is copied from N/indefinite_trace_lemma_2026-10-28/working/itl_checks.py l.15-160 (which copies
scripts/fst_check.py and fst_check2.py). numpy only.
"""
import itertools
import sys
import numpy as np

rng = np.random.default_rng(20261112)
TOL = 1e-9
I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def close(a, b, tol=TOL):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))) < tol


def mx(a):
    return float(np.max(np.abs(a)))


def real_structures(G):
    n, dim, found = len(G), G[0].shape[0], {}
    for eta in (+1, -1):
        for r in range(n + 1):
            for T in itertools.combinations(range(n), r):
                C = np.eye(dim, dtype=complex)
                for a in T:
                    C = C @ G[a]
                Ci = np.linalg.inv(C)
                if all(close(C @ np.conj(G[a]) @ Ci, eta * G[a]) for a in range(n)):
                    found[eta] = (T, C)
                    break
            if eta in found:
                break
    return found


results = []


def line(tag, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}")
    results.append(ok)
    return ok


# ------------------------------------------------------------------ the record's Cl(6,4) module (copied)
g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [1j * kr(s1, I2), 1j * kr(s2, I2), 1j * kr(s3, s1), 1j * kr(s3, s2)]
chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
I8, I4, N = np.eye(8), np.eye(4), 32
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
chi_p = np.kron(chi6, I4)
chi_m = np.kron(I8, chi4)
gF = chi_p @ chi_m
T_C, C = real_structures(Gam)[+1]
Ci = np.linalg.inv(C)


def Jop(X):
    return C @ np.conj(X) @ Ci


def Jv(v):
    return C @ np.conj(v)


so6 = [np.kron(0.5 * g6[a] @ g6[b], I4) for a in range(6) for b in range(a + 1, 6)]
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]


def M4(a, b):
    return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]


qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (I4 + chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
suL = [np.kron(I8, q) for q in qL]
suR = [np.kron(I8, q) for q in qR]
PS = so6 + suL + suR

Pp, Pm = (np.eye(N) + chi_p) / 2, (np.eye(N) - chi_p) / 2
PLw, PRw = (np.eye(N) + chi_m) / 2, (np.eye(N) - chi_m) / 2
SECT = {'L': Pp @ PLw, 'R': Pp @ PRw, 'Lb': Pm @ PLw, 'Rb': Pm @ PRw}
sect_ok = (all(close(SECT[s] @ SECT[s], SECT[s]) for s in SECT) and close(sum(SECT.values()), np.eye(N))
           and close(Jop(SECT['R']), SECT['Rb']) and all(close(G @ SECT[s], SECT[s] @ G) for G in PS for s in SECT))


def basis_in(P):
    idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
    assert close(P, np.diag(np.diag(P)))
    vs = []
    for i in idx:
        v = np.zeros(P.shape[0], complex)
        v[i] = 1.0
        vs.append(v)
    return vs


e4 = [np.asarray(v) for v in basis_in((I8 + chi6) / 2)]
e2R = [np.asarray(v) for v in basis_in((I4 - chi4) / 2)]
e2L = [np.asarray(v) for v in basis_in((I4 + chi4) / 2)]
rb = [np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2)]      # r_(I,t), a = 2I + t   (sector R)
lb = [np.kron(e4[I], e2L[t]) for I in range(4) for t in range(2)]      # sector L
line('S0 setup', sect_ok and all(close(SECT['R'] @ r, r) for r in rb) and all(close(SECT['L'] @ v, v) for v in lb),
     'copied finite space: sectors PS-invariant, J: R -> Rb, r_a in R, l_a in L')

# matrix units of the Majorana block:  E[a][b] = |J r_a><r_b|   (R -> Rb)
E = [[np.outer(Jv(rb[a]), rb[b].conj()) for b in range(8)] for a in range(8)]


def Dmaj_const(H):
    M = sum(H[a, b] * E[a][b] for a in range(8) for b in range(8))
    return M + M.conj().T


def Dmaj_op(h):
    """h[a][b] : n x n matrices (operators on H_X) with h[a][b] = h[b][a];  D = M + M^dag on H_X (x) H_F."""
    M = sum(np.kron(h[a][b], E[a][b]) for a in range(8) for b in range(8))
    return M + M.conj().T


def rot(h, W):
    """(W h W^T)_ab = sum_cd W_ac h_cd W_bd, with operator entries."""
    n = h[0][0].shape[0]
    out = [[np.zeros((n, n), complex) for _ in range(8)] for _ in range(8)]
    for a in range(8):
        for b in range(8):
            out[a][b] = sum(W[a, c] * W[b, d] * h[c][d] for c in range(8) for d in range(8))
    return out


def VW(W):
    """the unitary on C^32 with V D(H) V^dag = D(W H W^T): u = conj(W) on R, J u J^-1 on Rb, 1 on L, Lb."""
    u = sum(np.conj(W[b, d]) * np.outer(rb[b], rb[d].conj()) for b in range(8) for d in range(8))
    return u + Jop(u) + SECT['L'] + SECT['Lb']


def rand_unitary(n):
    Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, Rr = np.linalg.qr(Z)
    return Q @ np.diag(np.diag(Rr) / np.abs(np.diag(Rr)))


def rand_c(n):
    return rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))


def rand_herm(n):
    X = rand_c(n)
    return (X + X.conj().T) / 2


def rand_sym8(scale=1.0):
    X = rand_c(8)
    return scale * (X + X.T) / 2


def fun_h(Hm, f):
    w, V = np.linalg.eigh(Hm)
    return (V * f(w)) @ V.conj().T


def fun_g(Mx, f):
    """f of a general (non-normal) matrix by eigendecomposition; random matrices are diagonalisable."""
    w, V = np.linalg.eig(Mx)
    return (V * f(w)) @ np.linalg.inv(V)


def rel(a, b):
    return abs(a - b) / max(1.0, abs(a), abs(b))


# ------------------------------------------------------------------ S1  V_W is what the argument needs
W0 = rand_unitary(8)
V0 = VW(W0)
H0 = rand_sym8()
s1_ok = (close(V0 @ V0.conj().T, np.eye(N)) and close(V0 @ Dmaj_const(H0) @ V0.conj().T, Dmaj_const(W0 @ H0 @ W0.T))
         and all(close(V0 @ SECT[s], SECT[s] @ V0) for s in SECT) and close(Jop(V0), V0)
         and close(V0 @ gF, gF @ V0) and close(V0 @ chi_p, chi_p @ V0) and close(V0 @ chi_m, chi_m @ V0))
ncomm = max(mx(V0 @ G - G @ V0) for G in PS)
line('S1 V_W', s1_ok and ncomm > 1e-2,
     f'V_W unitary, V D(H) V^dag = D(W H W^T), commutes with the four sector projectors, J, gamma_F, chi_+-: {s1_ok}; '
     f'it does NOT commute with the PS generators (max |[V_W, T_a]| = {ncomm:.3f})')

# ------------------------------------------------------------------ K1, K2  ITL C4 / C5 with constant H
dev_inv, dev_bad = 0.0, 0.0
Hm_ = rand_c(N)
Kbad = SECT['R'] @ (Hm_ + Hm_.conj().T) @ SECT['R']
for t in range(10):
    H = rand_sym8(rng.uniform(0.3, 1.5))
    W = rand_unitary(8)
    Q1 = Dmaj_const(H) @ Dmaj_const(H)
    Q2 = Dmaj_const(W @ H @ W.T) @ Dmaj_const(W @ H @ W.T)
    k = rng.normal(size=4) + 1j * rng.normal(size=4)
    K = sum(kk * SECT[s] for kk, s in zip(k, SECT))
    for f in (lambda x: np.exp(-x), lambda x: np.exp(-x) * np.cos(3 * x)):
        dev_inv = max(dev_inv, rel(np.trace(K @ fun_h(Q1, f)), np.trace(K @ fun_h(Q2, f))))
        dev_bad = max(dev_bad, abs(np.trace(Kbad @ fun_h(Q1, f)) - np.trace(Kbad @ fun_h(Q2, f))))
line('K1 control (ITL C4)', dev_inv < 1e-10, f'constant H, sector weights: rel. dev {dev_inv:.1e}')
line('K2 control (ITL C5)', dev_bad > 1e-2, f'weight outside the commutant: |difference| up to {dev_bad:.3f} (must be O(1))')

# ------------------------------------------------------------------ K3  generator insertion on D5 and E (PSG C1)
def gen_fun(D):
    return float(np.real(sum(np.trace(G @ D @ G @ D) for G in PS)))


x = np.array([1.0, 0, 0, 0])
l_prod = np.kron(x, np.array([1.0, 0.0]))                       # product line  x (x) y            (D5)
l_ent = (np.kron(np.array([1.0, 0, 0, 0]), np.array([1.0, 0.0])) +
         np.kron(np.array([0, 1.0, 0, 0]), np.array([0.0, 1.0]))) / np.sqrt(2)   # maximally entangled line   (E)
nrm = 1.3
D_d5 = Dmaj_const(nrm * np.outer(l_prod, l_prod))
D_e = Dmaj_const(nrm * np.outer(l_ent, l_ent))
spec_same = close(np.sort(np.linalg.eigvalsh(D_d5)), np.sort(np.linalg.eigvalsh(D_e)))
g_d5, g_e = gen_fun(D_d5), gen_fun(D_e)
line('K3 control (generator insertion)', spec_same and abs(g_d5 - g_e) > 1e-2,
     f'D5 and E isospectral: {spec_same}; sum_a Tr(T_a D T_a D) = {g_d5:+.4f} (D5, product line) against {g_e:+.4f} '
     f'(E, entangled line), ||H|| = {nrm}; the record quotes 3.3800 and 0.8450 for the intended pair (ITL l.142). '
     f'The generators here are anti-Hermitian, so the sign is opposite to a Hermitian-generator convention')

# ------------------------------------------------------------------ the generalised setting
n = 5                                              # H_X = C^n: a discretised fibre coordinate q_1..q_n


def setting(profile='diag'):
    """Returns (A-data, h) : base operators and an operator-valued Majorana field."""
    lap = 2 * np.eye(n) - np.diag(np.ones(n - 1), 1) - np.diag(np.ones(n - 1), -1)
    sgn = np.diag([1, 1, -1, 1, -1]).astype(complex)                 # an indefinite 'fibre' form
    A0 = sgn @ lap @ sgn * 0.7 + np.diag(rng.normal(size=n))          # Hermitian, both signs in the spectrum
    A0 = (A0 + A0.conj().T) / 2
    if profile == 'diag':                                             # H(q): multiplication operator in q
        Hq = [rand_sym8(rng.uniform(0.3, 1.2)) for _ in range(n)]
        h = [[np.diag([Hq[j][a, b] for j in range(n)]) for b in range(8)] for a in range(8)]
    else:                                                             # general operator coefficients on H_X
        raw = [[rand_c(n) * 0.4 for _ in range(8)] for _ in range(8)]
        h = [[(raw[a][b] + raw[b][a]) / 2 for b in range(8)] for a in range(8)]
    return A0, h


def build(A0, h, extra):
    """Op = A0 (x) 1 + sum_s A_s (x) P_s + B (x) gamma_F + L-Lbar Majorana block + D(h).  All but D(h) commute with
    1 (x) V_W.  Not assumed: that D(h) commutes with the rest, Hermiticity of 'extra', any sign."""
    Op = np.kron(A0, np.eye(N)) + extra + Dmaj_op(h)
    return Op


def rand_extra(hermitian=True):
    ex = sum(np.kron(rand_herm(n) * 0.3, SECT[s]) for s in SECT) + np.kron(rand_herm(n) * 0.2, gF)
    # a Majorana-type block for L (L -> Lb): acts on L, Lb only, where V_W is the identity
    EL = [[np.outer(Jv(lb[a]), lb[b].conj()) for b in range(8)] for a in range(8)]
    HL = rand_sym8(0.3)
    ML = sum(HL[a, b] * np.kron(np.eye(n), EL[a][b]) for a in range(8) for b in range(8))
    ex = ex + ML + ML.conj().T
    if not hermitian:
        ex = ex + 1j * 0.2 * np.kron(rand_herm(n), chi_m)             # Krein-type anti-Hermitian piece
    return ex


def rand_weight_big():
    return sum(np.kron(rand_c(n), SECT[s]) for s in SECT)              # K = sum_s K_s (x) P_s, K_s arbitrary


def functionals(Op, Kw, Kw2, A0, Op0=None):
    """A list of PS-invariant functionals of the operator data (values, possibly complex)."""
    dim = Op.shape[0]
    out = {}
    herm = close(Op, Op.conj().T, 1e-10)
    Q = Op @ Op
    if herm:
        out['Tr K exp(-Op^2)'] = np.trace(Kw @ fun_h(Q, lambda x: np.exp(-x)))
        out['Tr K sign-changing f(Op^2)'] = np.trace(Kw @ fun_h(Q, lambda x: np.exp(-x) * np.cos(3 * x)))
        out['first order: Tr K Op exp(-Op^2)'] = np.trace(Kw @ Op @ fun_h(Q, lambda x: np.exp(-x)))
        out['first order: Tr K g(Op), g not even'] = np.trace(Kw @ fun_h(Op, lambda x: np.exp(-(x - 0.4) ** 2)))
        out['complex power Tr K |Op|^(-s), s=0.7+0.3i'] = np.trace(Kw @ fun_h(Q + 0.3 * np.eye(dim),
                                                                    lambda x: x.astype(complex) ** (-(0.7 + 0.3j) / 2)))
        out['eta-type Tr K Op |Op|^-1.5'] = np.trace(Kw @ Op @ fun_h(Q + 0.3 * np.eye(dim), lambda x: x ** (-0.75)))
        out['log det (1 + Op^2)'] = np.linalg.slogdet(np.eye(dim) + Q)[1]
        out['split regulator Tr K g(A) f(Op^2)'] = np.trace(
            Kw @ np.kron(fun_h(A0, lambda x: 1 / (1 + x ** 2)), np.eye(N)) @ fun_h(Q, lambda x: np.exp(-x)))
        if Op0 is not None:                                   # run 2: a real reference operator (h = 0), see report
            Q0 = Op0 @ Op0
            out['relative Tr K [f(Op^2) - f(Op0^2)], Op0 at h = 0'] = np.trace(
                Kw @ (fun_h(Q, lambda x: np.exp(-x)) - fun_h(Q0, lambda x: np.exp(-x))))
        # singular-value-ordered (Dixmier-like) sum of T = K f(Op^2): sum_k s_k(T) / (k+1)
        sv = np.linalg.svd(Kw @ fun_h(Q, lambda x: 1 / (1 + x)), compute_uv=False)
        out['singular-value-ordered sum of K (1+Op^2)^-1'] = float(np.sum(sv / (1 + np.arange(sv.size))))
        # density at one fibre point q_1 with internal weight: Tr[(|q1><q1| (x) k) f]
        P1 = np.zeros((n, n), complex)
        P1[0, 0] = 1
        kint = sum(c * SECT[s] for c, s in zip((0.3, -1.1, 2.0j, 0.7), SECT))
        out['kernel density at one fibre point'] = np.trace(np.kron(P1, kint) @ fun_h(Q, lambda x: np.exp(-x)))
        out['product of two weighted traces'] = (np.trace(Kw @ fun_h(Q, lambda x: np.exp(-x))) *
                                                 np.trace(Kw2 @ fun_h(Q, lambda x: 1 / (1 + x) ** 2)))
        out['nested Tr K f(Op^2) K2 g(Op^2)'] = np.trace(Kw @ fun_h(Q, lambda x: np.exp(-x)) @ Kw2 @
                                                         fun_h(Q, lambda x: np.exp(-x ** 2)))
    else:
        out['non-Hermitian: Tr K exp(-Op^2)'] = np.trace(Kw @ fun_g(Q, lambda x: np.exp(-x)))
        beta = np.kron(np.diag([1, 1, -1, 1, -1]).astype(complex), chi_m)     # a fundamental symmetry B_X (x) chi_-
        Kr = beta @ Op.conj().T @ beta @ Op                                    # Krein-adjoint product, complex spectrum
        out['Krein: Tr K exp(-Op^+ Op), Op^+ = beta Op^dag beta'] = np.trace(Kw @ fun_g(Kr, lambda x: np.exp(-x)))
        out['Krein: beta-weighted Tr beta exp(-Op^2)'] = np.trace(beta @ fun_g(Q, lambda x: np.exp(-x)))
        out['non-Hermitian: det(1 + Op^2) (complex)'] = np.linalg.det(np.eye(dim) + Q / 10)
        out['non-Hermitian resolvent Tr K (Op - z)^-1'] = np.trace(Kw @ np.linalg.inv(Op - (0.3 + 1.7j) * np.eye(dim)))
    return out


worst = {}
ncases = 0
for profile in ('diag', 'general'):
    for hermitian in (True, False):
        for trial in range(3):
            A0, h = setting(profile)
            W = rand_unitary(8)
            ex = rand_extra(hermitian)
            Kw, Kw2 = rand_weight_big(), rand_weight_big()
            Op1 = build(A0, h, ex)
            Op2 = build(A0, rot(h, W), ex)
            # the commutator of D(h) with the rest must be non-zero, or the case is ITL's own
            Dh = Dmaj_op(h)
            noncomm = mx(Dh @ Dh @ np.kron(A0, np.eye(N)) - np.kron(A0, np.eye(N)) @ Dh @ Dh)
            assert noncomm > 1e-3
            # exact conjugation check
            Vb = np.kron(np.eye(n), VW(W))
            assert close(Vb @ Op1 @ Vb.conj().T, Op2, 1e-9)
            zero_h = [[np.zeros((n, n), complex) for _ in range(8)] for _ in range(8)]
            Op0 = build(A0, zero_h, ex)
            f1, f2 = functionals(Op1, Kw, Kw2, A0, Op0), functionals(Op2, Kw, Kw2, A0, Op0)
            for key in f1:
                tag = f'{key}'
                worst[tag] = max(worst.get(tag, 0.0), rel(f1[key], f2[key]))
            ncases += 1
print(f'\nU1  fibre-dependent (operator-valued) Majorana field, H -> W H W^T with constant W in U(8); {ncases} cases '
      f'(profiles: multiplication operator in q, general operator coefficients; n = {n}; [D(h)^2, A (x) 1] != 0)')
for key, val in worst.items():
    print(f'      {key:58s} max rel. dev {val:.1e}')
line('U1 generalised Fact 1', max(worst.values()) < 1e-8,
     f'{len(worst)} functionals, max rel. dev {max(worst.values()):.1e}: all U(8)-invariant although the operator is not '
     f'A (x) 1 + 1 (x) D^2 with commuting summands and the functionals are not Tr K f(total D^2)')

# ------------------------------------------------------------------ U2  D5 against E with a fibre profile
prof = np.array([1.0, 0.6, -0.3, 0.9, 0.2])
hD5 = [[np.diag(prof * nrm * l_prod[a] * l_prod[b]).astype(complex) for b in range(8)] for a in range(8)]
hE = [[np.diag(prof * nrm * l_ent[a] * l_ent[b]).astype(complex) for b in range(8)] for a in range(8)]
A0, _ = setting('diag')
ex = rand_extra(True)
Kw, Kw2 = rand_weight_big(), rand_weight_big()
fD, fE = functionals(build(A0, hD5, ex), Kw, Kw2, A0), functionals(build(A0, hE, ex), Kw, Kw2, A0)
u2 = max(rel(fD[k], fE[k]) for k in fD)
line('U2 D5 against E with a profile', u2 < 1e-8,
     f'H(q) = y(q) l l^T with l the product line (D5) or the entangled line (E), same profile y: all '
     f'{len(fD)} functionals agree, max rel. dev {u2:.1e} (E = W D5 W^T for a W in U(8))')

# ------------------------------------------------------------------ K4  a complex L-R block breaks it
A0, h = setting('diag')
W = rand_unitary(8)
ex = rand_extra(True)
LR = sum(rand_c(1)[0, 0] * np.outer(rb[a], lb[b].conj()) for a in range(8) for b in range(8))      # generic L -> R
LRb = np.kron(np.eye(n), LR + LR.conj().T + Jop(LR + LR.conj().T)) * 0.5
Kw, Kw2 = rand_weight_big(), rand_weight_big()
f1 = functionals(build(A0, h, ex + LRb), Kw, Kw2, A0)
f2 = functionals(build(A0, rot(h, W), ex + LRb), Kw, Kw2, A0)
k4 = max(abs(f1[k] - f2[k]) for k in f1)
line('K4 control (Dirac-type L-R block)', k4 > 1e-3,
     f'with a generic J-real L-R block the same functionals differ by up to {k4:.3f}: the invariance is lost, as '
     f'ITL s.2(e) says')

# ------------------------------------------------------------------ K5  a PS action on H_X with a generator coupling
# H_X = C^6 carrying the vector of so(6) (the '6' of SU(4)); rho(T_ab) = E_ab - E_ba; SU(2)s act trivially on H_X.
def so6_vec(a, b):
    X = np.zeros((6, 6), complex)
    X[a, b], X[b, a] = 1.0, -1.0
    return X


rho = [so6_vec(a, b) for a in range(6) for b in range(a + 1, 6)]
# check that rho and pi (so6 on C^32) have the same structure constants up to the convention: [T_ab, T_cd] pattern
c_rho = rho[0] @ rho[5] - rho[5] @ rho[0]          # [T_01, T_12]
c_pi = so6[0] @ so6[5] - so6[5] @ so6[0]
k_match = None
for sgn_ in (+1, -1):
    for idx in range(15):
        if close(c_rho, sgn_ * rho[idx]) and close(c_pi, sgn_ * so6[idx]):
            k_match = (sgn_, idx)
        if close(c_rho, sgn_ * rho[idx]) and close(c_pi, -sgn_ * so6[idx]):
            k_match = (sgn_, idx, 'opposite')
SO = sum(np.kron(r, p) for r, p in zip(rho, so6))                    # sum_a rho(T_a) (x) pi(T_a)
if k_match is not None and len(k_match) == 3:
    SO = -SO                                                         # make the two sets a common homomorphic image
SOh = 1j * SO if not close(SO, SO.conj().T) else SO
SOh = (SOh + SOh.conj().T) / 2
Ax = np.kron(np.diag(rng.normal(size=6)) * 0.0 + 0.8 * np.eye(6), np.eye(N))   # PS-invariant base part
lam = 0.5


def op_so(H):
    return Ax + lam * SO @ SO * (-1.0) + np.kron(np.eye(6), Dmaj_const(H))     # -lam (sum rho T (x) pi T)^2: Hermitian


diag_inv = max(mx((np.kron(r, np.eye(N)) + np.kron(np.eye(6), p)) @ (SO @ SO) -
                  (SO @ SO) @ (np.kron(r, np.eye(N)) + np.kron(np.eye(6), p))) for r, p in zip(rho, so6))
vD = np.trace(fun_h(op_so(nrm * np.outer(l_prod, l_prod)) @ op_so(nrm * np.outer(l_prod, l_prod)), lambda x: np.exp(-x)))
vE = np.trace(fun_h(op_so(nrm * np.outer(l_ent, l_ent)) @ op_so(nrm * np.outer(l_ent, l_ent)), lambda x: np.exp(-x)))
line('K5 control (PS acting on H_X)', diag_inv < 1e-9 and abs(vD - vE) > 1e-4,
     f'operator with the coupling (sum_a rho(T_a) (x) pi(T_a))^2, invariant under the diagonal so(6) action '
     f'(max commutator {diag_inv:.1e}; structure-constant match {k_match}): the PLAIN trace Tr exp(-Op^2) is '
     f'{vD.real:.6f} at D5 and {vE.real:.6f} at E, difference {(vE - vD).real:+.3e}. With PS acting on H_X the bit is '
     f'visible to an ordinary trace; this is the horn-1 / Kaluza-Klein branch, not horn 2')

print(f'\n{sum(results)}/{len(results)} checks pass')
sys.exit(0 if all(results) else 1)
