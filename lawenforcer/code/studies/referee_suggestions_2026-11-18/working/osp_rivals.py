# Side session, 18 Nov 2026. S8's rival question asked on the ghost-extended space. Exploratory.
# Run: py -3.11 osp_rivals.py > osp_rivals_output.txt
#
# PREDICTIONS, written before the first run (author of the script):
#   U (vector 4|2)                : Maxwell with ghost and antighost; cohomology at ghost number 0 = 2 states, positive.
#   Sym^2_0 U (10|8)              : graviton; even part (6,4); cohomology = 2 states, positive.            PASSES
#   Lambda^2_gr U (9|8)           : two-form with ghosts and three even ghosts-for-ghosts; cohomology = 1 state.
#   Lambda^2_gr U + U             : even part 13-dimensional. Excluded by the dimension ten (this is Maxwell + two-form).
#   U + 6 scalars                 : (9,1) with positive scalars; (6,4) only with three negative physical scalars. Excluded.
#   U + U + 2 scalars             : (6,4) only with a split or wrong-sign pairing; four physical vector modes not positive. Excluded.
#   Lambda^2_gr U + 1 scalar      : even part 10-dimensional, Lorentz content Lambda^2 + 4.1. UNCERTAIN: may pass if the
#                                   invariant form has signature (6,4) with positive cohomology. This is the case to watch.
#   scalars with a shift symmetry : no module (the odd generators carry a vector index). Excluded.
import itertools, numpy as np
np.set_printoptions(linewidth=170, suppress=True, precision=4)
def rk(M, tol=1e-9):
    if M.size == 0: return 0
    s = np.linalg.svd(M, compute_uv=False); return int((s > tol * max(1.0, s[0])).sum())
def nullsp(A, tol=1e-9):
    if A.shape[0] == 0: return np.eye(A.shape[1])
    u, s, vh = np.linalg.svd(A); r = int((s > tol * max(1.0, s[0])).sum()); return vh[r:].conj().T
eta = np.diag([-1.0, 1, 1, 1]); eps = np.array([[0.0, 1], [-1, 0]])
par = np.array([0, 0, 0, 0, 1, 1]); gs = np.zeros((6, 6)); gs[:4, :4] = eta; gs[4:, 4:] = eps
sig = np.diag((-1.0) ** par)
def osp_basis(p):
    idxs = [(i, j) for i in range(6) for j in range(6) if (par[i] + par[j]) % 2 == p]
    rows = []
    for a in range(6):
        for b in range(6):
            row = np.zeros(len(idxs))
            for n_, (i, j) in enumerate(idxs):
                row[n_] = (1 if j == a else 0) * gs[i, b] + ((-1) ** (p * par[a])) * (1 if j == b else 0) * gs[a, i]
            rows.append(row)
    out = []
    for c in nullsp(np.array(rows)).T:
        X = np.zeros((6, 6))
        for n_, (i, j) in enumerate(idxs): X[i, j] = c[n_]
        out.append(X)
    return out
even, odd = osp_basis(0), osp_basis(1)
def pick_even(block44, block22):
    Mx = np.array([np.concatenate([X[:4, :4].ravel(), X[4:, 4:].ravel()]) for X in even]).T
    c = np.linalg.lstsq(Mx, np.concatenate([block44.ravel(), block22.ravel()]), rcond=None)[0]
    X = sum(c[i] * even[i] for i in range(len(even)))
    assert np.allclose(X[:4, :4], block44) and np.allclose(X[4:, 4:], block22)
    return X
Ngh = pick_even(np.zeros((4, 4)), np.diag([1.0, -1.0]))             # ghost number (Cartan of sp(2))
Lz = np.zeros((4, 4)); Lz[1, 2] = 1; Lz[2, 1] = -1
Jz = pick_even(Lz, np.zeros((2, 2)))                                # rotation about the axis of k = (1,0,0,1)
def odd_gen(mu, al):
    blk = np.array([X[:4, 4:].ravel() for X in odd]).T
    want = np.zeros((4, 2)); want[mu, al] = 1
    c = np.linalg.lstsq(blk, want.ravel(), rcond=None)[0]
    return sum(c[i] * odd[i] for i in range(len(odd)))
kv = np.array([1.0, 0, 0, 1])
Qv = [sum(kv[mu] * odd_gen(mu, al) for mu in range(4)) for al in (0, 1)]

class Module:
    def __init__(self, name, Bm, pm, rep):
        self.name, self.B, self.p, self.rep = name, Bm, pm, rep     # basis (cols), parities, rep(X, parity)
        self.d = Bm.shape[1]
def vector_module():
    return Module('U', np.eye(6), par.copy(), lambda X, p: X)
def tensor2(kind):
    P2 = np.array([(par[a] + par[b]) % 2 for a in range(6) for b in range(6)])
    tau = np.zeros((36, 36))
    for a in range(6):
        for b in range(6): tau[b * 6 + a, a * 6 + b] = (-1) ** (par[a] * par[b])
    Sy = nullsp(tau - (1 if kind == 'sym' else -1) * np.eye(36)).real
    Pm = np.diag((-1.0) ** P2); w, v = np.linalg.eigh(Sy.T @ Pm @ Sy); Sy = Sy @ v; pS = np.where(w > 0, 0, 1)
    rho = lambda X, p: np.kron(X, np.eye(6)) + np.kron(np.linalg.matrix_power(sig, p), X)
    return Sy, pS, (lambda X, p: Sy.T @ rho(X, p) @ Sy)
def gens_of(rep): return [(rep(X, 0), 0) for X in even] + [(rep(X, 1), 1) for X in odd]
def inv_forms(rep, pS):
    d = len(pS); gens = gens_of(rep)
    unk = [(i, j) for i in range(d) for j in range(d) if pS[i] == pS[j]]
    rows = []
    for (R, p) in gens:
        for i in range(d):
            for j in range(d):
                row = np.zeros(len(unk)); hit = False
                for n_, (a, b) in enumerate(unk):
                    v = (R[a, i] if b == j else 0.0) + (((-1) ** (p * pS[i])) * R[b, j] if a == i else 0.0)
                    if v != 0: row[n_] = v; hit = True
                if hit: rows.append(row)
    out = []
    for c in nullsp(np.array(rows)).T:
        Bf = np.zeros((d, d))
        for n_, (a, b) in enumerate(unk): Bf[a, b] = c[n_]
        out.append(Bf)
    return out
def sub(rep, pS, K):          # restrict to an invariant subspace with orthonormal basis K (cols), homogeneous
    w, v = np.linalg.eigh(K.T @ np.diag((-1.0) ** pS) @ K); K = K @ v; kp = np.where(w > 0, 0, 1)
    return K, kp, (lambda X, p: K.T @ rep(X, p) @ K)
def sgn(M):
    ev = np.linalg.eigvalsh((M + M.T) / 2); return (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()))
def analyse(name, rep, pS):
    d = len(pS); forms = inv_forms(rep, pS)
    ev_i = np.where(pS == 0)[0]; od_i = np.where(pS == 1)[0]
    print(f'=== {name}: dimension {len(ev_i)}|{len(od_i)}; invariant even forms: {len(forms)}')
    Q = rep(Qv[0], 1); Q2 = rep(Qv[1], 1)
    print('    Q_1^2, Q_2^2, {Q_1,Q_2} vanish at null k:', np.allclose(Q @ Q, 0, atol=1e-9), np.allclose(Q2 @ Q2, 0, atol=1e-9), np.allclose(Q @ Q2 + Q2 @ Q, 0, atol=1e-9))
    G = rep(Ngh, 0); J = rep(Jz, 0)
    # Lorentz and sp(2) content of the even part: Casimirs
    so31 = [rep(pick_even(Lm, np.zeros((2, 2))), 0) for Lm in lorentz_basis()]
    sp2 = [rep(pick_even(np.zeros((4, 4)), Sm), 0) for Sm in (np.diag([1.0, -1.0]), np.array([[0.0, 1], [0, 0]]), np.array([[0.0, 0], [1, 0]]))]
    Csp = sp2[0] @ sp2[0] + 2 * (sp2[1] @ sp2[2] + sp2[2] @ sp2[1])
    ce = np.round(np.linalg.eigvals(Csp[np.ix_(ev_i, ev_i)]).real, 4)
    print('    sp(2) Casimir on the even part (0 = singlet, 8 = triplet):', sorted({float(x): int((ce == x).sum()) for x in set(ce)}.items()))
    for Bf in forms:
        Be = Bf[np.ix_(ev_i, ev_i)]; Bo = Bf[np.ix_(od_i, od_i)]
        print('    invariant form: even part symmetric:', np.allclose(Be, Be.T, atol=1e-9), ' signature', sgn(Be), '; odd part antisymmetric:', np.allclose(Bo, -Bo.T, atol=1e-9), ' rank', rk(Bo))
    # cohomology of Q_1
    Kq = nullsp(Q); Im = Q
    coh_dim = Kq.shape[1] - rk(Q)
    print('    cohomology of Q_1: total dimension', coh_dim)
    if coh_dim > 0 and forms:
        # representatives: complement of im Q inside ker Q
        Kr = np.linalg.qr(Kq.real)[0]
        Hrep = Kr @ nullsp((Kr.T @ Q).T).real                          # in ker Q, Euclid-orthogonal to im Q
        assert Hrep.shape[1] == coh_dim
        Gh = np.linalg.lstsq(Hrep, G @ Hrep, rcond=None)[0]; Jh = np.linalg.lstsq(Hrep, J @ Hrep, rcond=None)[0]
        Ph = np.linalg.lstsq(Hrep, np.diag((-1.0) ** pS) @ Hrep, rcond=None)[0]
        print('    on the cohomology: ghost numbers', sorted(np.round(np.linalg.eigvals(Gh).real, 3)), '; parities (+1 even, -1 odd)', sorted(np.round(np.linalg.eigvals(Ph).real, 3)),
              '; helicities', sorted(np.round(np.abs(np.linalg.eigvals(Jh).imag), 3)))
        for Bf in forms:
            print('    invariant form on the cohomology: signature', sgn(Hrep.T @ Bf @ Hrep), ' symmetric part rank', rk(Hrep.T @ (Bf + Bf.T) @ Hrep))
    return forms
def lorentz_basis():
    out = []
    for (m, n) in itertools.combinations(range(4), 2):
        Lg = np.zeros((4, 4)); Lg[m, n] = eta[n, n]; Lg[n, m] = -eta[m, m]; out.append(Lg)
    return out

Umod = vector_module()
analyse('U (vector)', Umod.rep, Umod.p)
Sy, pS, repS = tensor2('sym')
tf = nullsp(np.vstack([R.T for (R, p) in gens_of(repS)]))[:, 0]
K, kp, repS0 = sub(repS, pS, nullsp(tf.reshape(1, -1)).real)
analyse('Sym^2_0 U (supertraceless graded-symmetric)', repS0, kp)
Ay, pA, repA = tensor2('asym')
formsA = analyse('Lambda^2_gr U (graded-antisymmetric)', repA, pA)
# even part of Lambda^2_gr U in detail: the two-form block and the sp(2) triplet block
ev_i = np.where(pA == 0)[0]
Bf = formsA[0]; Be = Bf[np.ix_(ev_i, ev_i)]
sp2c = [repA(pick_even(np.zeros((4, 4)), Sm), 0) for Sm in (np.diag([1.0, -1.0]), np.array([[0.0, 1], [0, 0]]), np.array([[0.0, 0], [1, 0]]))]
Csp = (sp2c[0] @ sp2c[0] + 2 * (sp2c[1] @ sp2c[2] + sp2c[2] @ sp2c[1]))[np.ix_(ev_i, ev_i)]
w, v = np.linalg.eig(Csp); w = w.real
sing = np.linalg.qr(v[:, np.abs(w) < 1e-6].real)[0]; trip = np.linalg.qr(v[:, np.abs(w) > 1e-6].real)[0]
s1, s2 = sgn(sing.T @ Be @ sing), sgn(trip.T @ Be @ trip)
print('    even part of Lambda^2_gr U: two-form block (sp(2) singlets, dim %d) signature %s; ghost-for-ghost block (triplet, dim %d) signature %s; cross terms vanish: %s'
      % (sing.shape[1], s1, trip.shape[1], s2, np.allclose(sing.T @ Be @ trip, 0, atol=1e-9)))
print('    so Lambda^2_gr U + one scalar (sign +/-) has even signature', (s1[0] + s2[0] + 1, s1[1] + s2[1]), 'or', (s1[0] + s2[0], s1[1] + s2[1] + 1),
      '; with the overall sign of the form reversed:', (s1[1] + s2[1] + 1, s1[0] + s2[0]), 'or', (s1[1] + s2[1], s1[0] + s2[0] + 1))
