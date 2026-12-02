"""RF stage 2: invariants, boundedness on the real Lorentzian form, compact images. Uses rf_data.npz (rf_build.py).
Content: Sym^2(16) = 10_C + 126 (complex), Spin(6,4) acting S -> g S g^T; U(8,8) = group of h.
Parts: A self-duality (Cartan spectra); B invariance checks under finite group elements; C U(8,8) quartics
(Tr X)^2, Tr X^2: explicit configurations + multistart; D RF-a: LP over the phase-invariant mixed cone
(a Q10^2 + b |P10|^2 + lam Q126^2 + c Q10 Q126 + d J10.J126) and, without U(1)_10, the extra Re/Im (Q126 P10),
(Q10 P10); multistart checks; E compact images (S^bar -> h S^bar h) and their PS content.
py -3.11; OPENBLAS/OMP threads 1."""
import sys, time, json, numpy as np, scipy.linalg as sla
from scipy.optimize import linprog, minimize
sys.stdout.reconfigure(encoding='utf-8')
np.set_printoptions(precision=5, suppress=True, linewidth=150)
d = np.load('rf_data.npz')
X16, kind, h, SB, rho, Kinv = d['X16'], d['kind'], d['h'], d['SB'], d['rho'], d['Kinv']
assert np.abs(Kinv.imag).max() < 1e-12; Kinv = Kinv.real
P10, P126, MB, M10, M126, beta10, U10 = d['P10'], d['P126'], d['MB'], d['M10'], d['M126'], d['beta10'], d['U10']
mLL, mRR, mLR = d['mLL'], d['mRR'], d['mLR']
SBf = SB.reshape(136, -1)
rng = np.random.default_rng(7)
to_vec = lambda S: SBf.conj() @ S.ravel()
to_mat = lambda v: np.tensordot(v, SB, axes=1)
print('P10 Hermitian (orthogonal projector in the U(16) norm):', np.allclose(P10, P10.conj().T, atol=1e-12))
res = {}

# ---------------- A. self-duality via a generic compact Cartan element (weights symmetric under negation?)
pairs = [(a, b) for a in range(10) for b in range(a + 1, 10)]
cart = [pairs.index(p) for p in [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)]]
t = rng.normal(size=5)
H16 = sum(c * X16[i] for c, i in zip(t, cart)); Hs = sum(c * rho[i] for c, i in zip(t, cart))
def selfdual(M, Pm):
    U = sla.orth(Pm); Mr = np.linalg.lstsq(U, M @ U, rcond=None)[0]
    ev = np.sort_complex(np.round(np.linalg.eigvals(Mr), 8))
    return np.allclose(np.sort_complex(ev), np.sort_complex(-ev), atol=1e-6)
print('A. weights symmetric under negation (self-dual): 16:', selfdual(H16, np.eye(16)), ' 10:', selfdual(Hs, P10),
      ' 126:', selfdual(Hs, P126), ' (126 not self-dual => no invariant bilinear form, no holomorphic quadratic on it)')

# ---------------- invariants
MBr = np.einsum('ij,ajk->aik', MB, rho)            # MB rho_A
def parts(v):
    return P10 @ v, P126 @ v
def Q(M, v):
    return float(np.real(v.conj() @ M @ v))
def P10hol(v):
    c = U10.conj().T @ (P10 @ v)
    return c @ beta10 @ c
def J(v):
    return np.real(-1j * np.einsum('i,aij,j->a', v.conj(), MBr, v))
def JJ(v):
    v10, v126 = parts(v)
    return float(J(v10) @ Kinv @ J(v126))
def Xmat(v):
    S = to_mat(v); return S @ h @ S.conj() @ h          # h real diagonal: hbar = h; S symmetric: S^dag = conj(S)
def trX(v):
    return float(np.real(np.trace(Xmat(v))))
def trX2(v):
    X = Xmat(v); return float(np.real(np.trace(X @ X)))
def inv_all(v):
    v10, v126 = parts(v); q10 = Q(M10, v); q126 = Q(M126, v); p = P10hol(v)
    return dict(Q10=q10, Q126=q126, P10=p, JJ=JJ(v), trX=trX(v), trX2=trX2(v))

# ---------------- B. invariance under finite Spin(6,4) elements (noncompact included)
def g16(scale=0.6):
    return sla.expm(np.tensordot(scale * rng.normal(size=45), X16, axes=1))
mx = {}
for _ in range(4):
    g = g16(); v = rng.normal(size=136) + 1j * rng.normal(size=136)
    vg = to_vec(g @ to_mat(v) @ g.T)
    a, b = inv_all(v), inv_all(vg)
    for k in a:
        mx[k] = max(mx.get(k, 0), abs(b[k] - a[k]) / (abs(a[k]) + 1e-12))
print('B. relative change under random Spin(6,4) elements:', {k: f'{x:.1e}' for k, x in mx.items()})
print('   check TrX = Q10 + Q126:', abs(trX(v) - Q(M10, v) - Q(M126, v)) / abs(trX(v)))
# U(8,8) invariance of TrX, TrX2 but NOT of Q10 separately
Z = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16))
Ah = Z - h @ Z.conj().T @ h                       # A with A^dag h + h A = 0  (u(8,8))
gU = sla.expm(0.3 * Ah)
assert np.allclose(gU.conj().T @ h @ gU, h)
v = rng.normal(size=136) + 1j * rng.normal(size=136); vg = to_vec(gU @ to_mat(v) @ gU.T)
print('   random U(8,8) element: dTrX/TrX', f'{abs(trX(vg) - trX(v)) / abs(trX(v)):.1e}', ' dTrX2/TrX2',
      f'{abs(trX2(vg) - trX2(v)) / abs(trX2(v)):.1e}', ' dQ10/Q10', f'{abs(Q(M10, vg) - Q(M10, v)) / abs(Q(M10, v)):.2e}',
      '(Q10 not U(8,8)-invariant: U(8,8) mixes the 10 and the 126)')

# ---------------- C. U(8,8): (Tr X)^2 and Tr X^2 on {Tr X = 0}
def blockvec(LL=None, RR=None, LR=None):
    S = np.zeros((16, 16), complex)
    if LL is not None: S[:8, :8] = LL
    if RR is not None: S[8:, 8:] = RR
    if LR is not None: S[:8, 8:] = LR; S[8:, :8] = LR.T
    return to_vec(S)
E11 = np.zeros((8, 8)); E11[0, 0] = 1
E22 = np.zeros((8, 8)); E22[1, 1] = 1
# config 1: S_LL = alpha E11 (TrX = |alpha|^2), S_LR = mu E22 (TrX = -2|mu|^2), disjoint indices -> TrX^2 = |a|^4 + 2|mu|^4
v1 = blockvec(LL=np.sqrt(2) * E11, LR=E22)
# config 2: 1x1 analog a = 1 (LL), d = -1 (RR), m = 1 (LR) on the same index pair: TrX = 0, TrX^2 = -8
E1R = np.zeros((8, 8)); E1R[0, 0] = 1
v2 = blockvec(LL=E11, RR=-E11, LR=E1R)
for nm, vv in (('config 1 (disjoint LL + LR)', v1), ('config 2 (a=1, d=-1, m=1)', v2)):
    print(f'C. {nm}: TrX {trX(vv):+.6f}  TrX^2 {trX2(vv):+.6f}')
res['U88_config'] = dict(c1=(trX(v1), trX2(v1)), c2=(trX(v2), trX2(v2)))
# multistart: min of (TrX)^2 + r TrX^2 on the unit sphere (real 272 coordinates), analytic gradients
def vec_of(x):
    return x[:136] + 1j * x[136:]
def grad_from_A(Amat):
    tk = SBf @ Amat.T.ravel()
    return np.concatenate([2 * tk.real, -2 * tk.imag])
def fU(x, r):
    v = vec_of(x); S = to_mat(v); Sb = S.conj(); X = S @ h @ Sb @ h
    t1 = np.real(np.trace(X)); t2 = np.real(np.trace(X @ X))
    f = t1 ** 2 + r * t2
    g = 2 * t1 * grad_from_A(h @ Sb @ h) + r * grad_from_A(2 * h @ Sb @ h @ X)
    n2 = x @ x
    return f / n2 ** 2, g / n2 ** 2 - 4 * f * x / n2 ** 3
outC = {}
for r in (+0.05, -0.05, +0.005, -0.005):
    best = np.inf
    for k in range(8):
        m = minimize(fU, rng.normal(size=272), args=(r,), jac=True, method='L-BFGS-B', options=dict(maxiter=5000))
        best = min(best, m.fun)
    outC[r] = best
    print(f'   multistart min over the unit sphere of (TrX)^2 + {r:+.3f} TrX^2: {best:+.4e}')
res['U88_multistart'] = outC
print('   lambda (TrX)^2 alone: min 0 (null cone of the (8,8)-induced form), bounded.')

# ---------------- D. RF-a: the mixed cone, LP outer approximation
def krein_null(v):
    """rescale the Krein-positive and -negative parts of the 10 and of the 126 separately so that Q10 = Q126 = 0."""
    out = np.zeros(136, complex)
    for M, Pm in ((M10, P10), (M126, P126)):
        w = Pm @ v
        ev, U = np.linalg.eigh(M)
        cp = U[:, ev > 1e-9].conj().T @ w; cm = U[:, ev < -1e-9].conj().T @ w
        Ep, Em = U[:, ev > 1e-9], U[:, ev < -1e-9]
        lp = ev[ev > 1e-9]; lm = -ev[ev < -1e-9]
        np_ = np.sqrt(np.sum(lp * np.abs(cp) ** 2)); nm_ = np.sqrt(np.sum(lm * np.abs(cm) ** 2))
        out += Ep @ cp / np_ + Em @ cm / nm_
    return out
def p10_zero(v, iters=200):
    """move the 10 part to P10 = 0 (holomorphic null) keeping it nonzero: subtract along the gradient (Newton on a ray)."""
    v10 = P10 @ v; v126 = P126 @ v
    for _ in range(iters):
        p = P10hol(v10)
        if abs(p) < 1e-13: break
        c = U10.conj().T @ v10; g = 2 * beta10 @ c                  # dp/dc
        dc = -p * g.conj() / (g.conj() @ g)
        v10 = U10 @ (c + dc)
    return v10 + v126
cols = ['Q10^2', '|P10|^2', 'Q126^2', 'Q10Q126', 'JJ', 'ReQ126P10', 'ImQ126P10', 'ReQ10P10', 'ImQ10P10']
def row(v):
    I = inv_all(v); p = I['P10']
    return np.array([I['Q10'] ** 2, abs(p) ** 2, I['Q126'] ** 2, I['Q10'] * I['Q126'], I['JJ'],
                     (I['Q126'] * p).real, (I['Q126'] * p).imag, (I['Q10'] * p).real, (I['Q10'] * p).imag])
t0 = time.time()
pts = []
NP = 1600
for k in range(NP):
    v = rng.normal(size=136) + 1j * rng.normal(size=136)
    r_ = k % 8
    if r_ == 1:
        v = krein_null(v)
    elif r_ == 2:
        v = p10_zero(v)
    elif r_ == 3:
        v = krein_null(p10_zero(v)); v = p10_zero(v)              # nearly joint-null (P10 restored to 0)
    elif r_ == 4:
        v = P10 @ v * rng.uniform(0.2, 3) + P126 @ v               # random 10:126 ratio
    elif r_ == 5:
        w = krein_null(v); v = P10 @ w * rng.uniform(0.05, 3) + P126 @ w   # Q10 = Q126 = 0 with a ratio
    elif r_ == 6:
        w = p10_zero(krein_null(v)); w = krein_null(w); w = p10_zero(w)
        v = P10 @ w * rng.uniform(0.05, 3) + P126 @ w
    elif r_ == 7:
        w = krein_null(v); v = P10 @ w * rng.uniform(0.5, 2) * rng.choice([1, 1j]) + P126 @ w
    pts.append(v / np.linalg.norm(v))
A = np.array([row(v) for v in pts])
print(f'D. {NP} sample points in {time.time() - t0:.0f} s; joint-null quality: median |Q10|,|Q126|,|P10| on class-3 points',
      np.median(np.abs(A[3::8, [0, 2, 1]]) ** 0.5, axis=0))
def lp(cobj, eq=None, ncol=9, bounds=None):
    Aeq = []; beq = []
    for (vec, val) in (eq or []):
        Aeq.append(vec); beq.append(val)
    r = linprog(cobj, A_ub=-A[:, :ncol], b_ub=np.zeros(len(A)), A_eq=np.array(Aeq)[:, :ncol] if Aeq else None,
                b_eq=beq if Aeq else None, bounds=bounds or [(None, None)] * ncol, method='highs')
    return (r.status, (r.fun if r.status == 0 else None), (r.x if r.status == 0 else None))
e = lambda i, n=9: np.eye(n)[i]
outD = {}
# phase-invariant cone (5 columns): fix a = lam = 1/2 (normalisation), b = 0 / 1
for bval in (0.0, 1.0):
    eqs = [(e(0, 5), 0.5), (e(2, 5), 0.5), (e(1, 5), bval)]
    for k, nm in ((3, 'c'), (4, 'd')):
        lo = lp(e(k, 5), eqs, ncol=5); hi = lp(-e(k, 5), eqs, ncol=5)
        outD[f'phase-inv b={bval} {nm}'] = (lo[1], None if hi[1] is None else -hi[1])
        print(f'   phase-invariant cone, a = lam = 1/2, b = {bval}: {nm} in [{lo[1]}, {None if hi[1] is None else -hi[1]}]'
              f'  (expect c in [-1, 1] = +-2 sqrt(a lam); d = 0)')
# b: min with a = lam = 1/2 (expect 0)
lo = lp(e(1, 5), [(e(0, 5), 0.5), (e(2, 5), 0.5)], ncol=5)
print(f'   min b at a = lam = 1/2: {lo[1]}  (expect 0)')
# can a be 0 with lam = 1 and c != 0 ? min a at lam = 1, c = 0.2 (expect 0.01)
lo = lp(e(0, 5), [(e(2, 5), 1.0), (e(3, 5), 0.2)], ncol=5)
print(f'   min a at lam = 1, c = 0.2: {lo[1]}  (expect c^2/(4 lam) = 0.01; the LP outer bound is below it)')
# without U(1)_10: the e-terms, at a = lam = 1/2, b = 1, c = 0
eqs = [(e(0), 0.5), (e(2), 0.5), (e(1), 1.0), (e(3), 0.0), (e(4), 0.0), (e(7), 0.0), (e(8), 0.0), (e(6), 0.0)]
lo = lp(e(5), eqs); hi = lp(-e(5), eqs)
print(f'   no U(1)_10: Re(Q126 P10) coefficient at a = lam = 1/2, b = 1: [{lo[1]}, {None if hi[1] is None else -hi[1]}]'
      f'  (expect +-2 sqrt(lam b) = +-1.414 for 2Re(e Q126 P10) with |e|^2 <= lam b)')
outD['ReQ126P10'] = (lo[1], None if hi[1] is None else -hi[1])
eqs = [(e(0), 0.5), (e(2), 0.5), (e(1), 1.0), (e(3), 0.0), (e(4), 0.0), (e(5), 0.0), (e(6), 0.0), (e(8), 0.0)]
lo = lp(e(7), eqs); hi = lp(-e(7), eqs)
print(f'   no U(1)_10: Re(Q10 P10) coefficient: [{lo[1]}, {None if hi[1] is None else -hi[1]}]')
outD['ReQ10P10'] = (lo[1], None if hi[1] is None else -hi[1])
res['RFa_LP'] = outD
# direct test of the J.J term on joint-null points: its sign range there
jn = [i for i in range(len(pts)) if i % 8 in (3, 6)]
vals = A[jn, 4]; q = np.abs(A[jn][:, [0, 1, 2]]).max(axis=1)
print(f'   J10.J126 on {len(jn)} near-joint-null points (max of Q10^2, |P10|^2, Q126^2 <= {q.max():.1e}): min {vals.min():+.3e} max {vals.max():+.3e}')
res['JJ_jointnull'] = (float(vals.min()), float(vals.max()), float(q.max()))
# multistart with analytic gradients: real quadratic forms R (272x272) for Q10, Q126, ReP10, ImP10, J10_A, J126_A
def realH(M):
    return np.block([[M.real, -M.imag], [M.imag, M.real]])
def realHol(B):
    return np.block([[B.real, -B.imag], [-B.imag, -B.real]]), np.block([[B.imag, B.real], [B.real, -B.imag]])
W = U10.conj().T @ P10; Bv = W.T @ beta10 @ W; Bv = 0.5 * (Bv + Bv.T)
RQ10, RQ126 = realH(M10), realH(M126); RReP, RImP = realHol(Bv)
H10 = np.array([P10 @ (-1j * MB @ r) @ P10 for r in rho]); H126 = np.array([P126 @ (-1j * MB @ r) @ P126 for r in rho])
R10 = np.array([realH(0.5 * (Hm + Hm.conj().T)) for Hm in H10]); R126 = np.array([realH(0.5 * (Hm + Hm.conj().T)) for Hm in H126])
xt = rng.normal(size=272); vt = vec_of(xt)
assert abs(xt @ RQ10 @ xt - Q(M10, vt)) < 1e-8 * abs(Q(M10, vt)) + 1e-9
assert abs((xt @ RReP @ xt) - P10hol(vt).real) < 1e-8 and abs((xt @ RImP @ xt) - P10hol(vt).imag) < 1e-8
assert abs(np.einsum('i,aij,j->a', xt, R10, xt) @ Kinv @ np.einsum('i,aij,j->a', xt, R126, xt) - JJ(vt)) < 1e-8 * (1 + abs(JJ(vt)))
def fA(x, coef):
    a, b, lam, c, dd = coef
    q1 = x @ RQ10 @ x; q2 = x @ RQ126 @ x; pr = x @ RReP @ x; pi = x @ RImP @ x
    g1 = 2 * RQ10 @ x; g2 = 2 * RQ126 @ x; gpr = 2 * RReP @ x; gpi = 2 * RImP @ x
    f = a * q1 ** 2 + b * (pr ** 2 + pi ** 2) + lam * q2 ** 2 + c * q1 * q2
    g = 2 * a * q1 * g1 + 2 * b * (pr * gpr + pi * gpi) + 2 * lam * q2 * g2 + c * (q1 * g2 + q2 * g1)
    if dd:
        R10x = R10 @ x; R126x = R126 @ x
        j10 = R10x @ x; j126 = R126x @ x
        k1 = Kinv @ j126; k2 = Kinv.T @ j10
        f += dd * (j10 @ k1); g += dd * (2 * R10x.T @ k1 + 2 * R126x.T @ k2)
    n2 = x @ x
    return f / n2 ** 2, g / n2 ** 2 - 4 * f * x / n2 ** 3
for nm, coef in (('(Q10+Q126)^2 + 0.05 JJ', (1, 0, 1, 2, 0.05)), ('(Q10+Q126)^2 - 0.05 JJ', (1, 0, 1, 2, -0.05)),
                 ('Q10^2+Q126^2+2.04 Q10Q126', (1, 0, 1, 2.04, 0)), ('(Q10+Q126)^2', (1, 0, 1, 2, 0)),
                 ('(Q10-Q126)^2 + |P10|^2', (1, 1, 1, -2, 0)), ('0.3 Q10^2 + Q126^2 + 2 sqrt0.3 Q10Q126', (0.3, 0, 1, 2 * np.sqrt(0.3), 0))):
    best = np.inf
    for k in range(6):
        m = minimize(fA, rng.normal(size=272), args=(coef,), jac=True, method='L-BFGS-B', options=dict(maxiter=5000))
        best = min(best, m.fun)
    print(f'   multistart min on the unit sphere of {nm}: {best:+.4e}')
    res[f'ms {nm}'] = best

# ---------------- E. compact images: S^bar -> h S^bar h  <=>  M -> D M (D = +1 on LL, RR; -1 on LR)
D = np.diag(np.where(mLR, -1.0, 1.0))
N10 = D @ M10; N126 = D @ M126
print('E. images: D MB = identity (U(16) norm Tr S S^dag):', np.allclose(D @ MB, np.eye(136), atol=1e-10))
for nm, M in (('N10', N10), ('N126', N126)):
    ev = np.linalg.eigvalsh(0.5 * (M + M.conj().T))
    print(f'   {nm}: Hermitian {np.allclose(M, M.conj().T, atol=1e-10)}, eigenvalues in [{ev.min():+.3f}, {ev.max():+.3f}], rank {int((ev > 1e-9).sum())}; equals the orthogonal projector P:',
          np.allclose(M, P10 if nm == 'N10' else P126, atol=1e-10))
# compact so(10) = k + i p acting on Sym^2: invariance of N10, N126
rc = np.array([r if k == 'k' else 1j * r for r, k in zip(rho, kind)])
print('   compact generators anti-Hermitian on Sym^2:', all(np.allclose(r.conj().T, -r, atol=1e-10) for r in rc),
      '; [N10, rho_c] =', f'{max(np.abs(N10 @ r - r @ N10).max() for r in rc):.1e}')
# PS content of N10 and N126 in the record's fields: sextet cross terms between LL and RR blocks
# 10's sextet = (Y + phase X)/sqrt2: N10 restricted to LL (+) RR sextet subspace has off-diagonal (LL-RR) entries
U10b = sla.orth(P10)
LLs = U10b[mLL]; RRs = U10b[mRR]
off = np.abs(P10[np.ix_(mLL, mRR)]).max()
print(f'   P10 has LL-RR off-diagonal entries of size {off:.3f} (the 10 sextet mixes the LL and RR sextets => N10 alone, or'
      ' a 10:126 weight != 1, contains the PQ-charged bilinear <X_L, X_R>)')
res['P10_LLRR_offdiag'] = float(off)
json.dump(res, open('rf_bound_results.json', 'w'), indent=1, default=lambda o: o if not isinstance(o, complex) else str(o))
print('saved rf_bound_results.json')
