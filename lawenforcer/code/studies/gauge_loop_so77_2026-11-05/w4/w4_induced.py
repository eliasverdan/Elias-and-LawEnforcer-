"""W4 N1 (decisive): loop-induced kinetic terms of the gravitational connection of class N, and the naturalness test
(protocol working/W4_PROTOCOL.txt, frozen 41f50c81...648f).

N1a. One-loop logarithmic fermion contribution to the quadratic action of the connection components omega^X_mu:
  Pi^{mu nu}_{XY}(p) = c0 L tr_{S+}[B_X^mu Khat^alpha B_Y^nu Khat^beta] (p^2 eta_ab + 2 p_a p_b),  L = log(Lambda^2/p^2),
  B_X^mu = antisymmetric part of K^mu Sigma(X) on S+, Khat^a = eta^aa (K^a)^-1, convention L_quad = (1/2) phi Pi phi.
  The momentum integral: int d^4k/(2pi)^4 k_a (k+p)_b/(k^2 (k+p)^2) -> -(i L/(96 pi^2)) (p^2 eta_ab + 2 p_a p_b).
  c0 is calibrated on the compact generators: Pi = -Delta kappa (p^2 eta - p p). Runs 1-4 used Delta kappa =
  (4/3) L/(16 pi^2) per family, the value for generators with T(vector) = 1; but the fields are components along
  gen(A,B), which has T(vector) = 2, so the correct value is (8/3) L/(16 pi^2) (referee M1; run 5 on).
N1b. Tree-level forms of W3 (functions copied verbatim from w3/w3_gravity.py, run 3 = run 2), induced forms added in
  the same convention (M(k) = T(k)^dag Q T(k); healthy scalar M = k^2 - m^2), poles from det(A + s D).
N1c. Naturalness: with kappa(mu) = r kappa_1 [log(Lambda^2/mu^2) + c], a bad pole is inside the EFT iff
  |s_1| <= r (Lambda/M)^2 e^(c-1), where s_1 = m_1^2/M^2 is the pole at unit L (equivalent to |q| <= q_thr).
"""
import sys, json, math, itertools
import numpy as np
from scipy.linalg import eig
sys.stdout.reconfigure(encoding='utf-8')
out = {}
PI = math.pi; KK = 16 * PI * PI
# ---------------------------------------------------------------- Clifford algebra (as w3/w3_clifford.py)
s1 = np.array([[0., 1.], [1., 0.]]); ep = np.array([[0., 1.], [-1., 0.]]); s3 = np.diag([1., -1.]); I2 = np.eye(2)
def kron(ms):
    r = np.array([[1.]])
    for m in ms: r = np.kron(r, m)
    return r
pos = [kron([s3] * k + [s1] + [I2] * (6 - k)) for k in range(7)]
neg = [kron([s3] * k + [ep] + [I2] * (6 - k)) for k in range(7)]
G = [pos[0], neg[0], neg[1], neg[2]] + pos[1:7] + neg[3:7]
eta = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float)
for a in range(14):
    for b in range(14):
        assert np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * eta[a] * (a == b) * np.eye(128))
Gstar = np.eye(128)
for g in G: Gstar = Gstar @ g
w, U = np.linalg.eig(Gstar)
Sp = np.real(U[:, np.abs(w - 1) < 1e-8]); Sp, _ = np.linalg.qr(Sp)
assert Sp.shape[1] == 64
def R(M): return Sp.T @ M @ Sp
J = G[0] @ G[1] @ G[2] @ G[3]; G4 = G[10] @ G[11] @ G[12] @ G[13]
Cm = G[1] @ G[2] @ G[3] @ G[10] @ G[11] @ G[12] @ G[13]
Ku = [R(Cm @ J @ (eta[a] * G[a]) @ G4) for a in range(4)]                      # K^a (upper a)
assert all(np.allclose(K, K.T, atol=1e-12) for K in Ku)
Kh = [eta[a] * np.linalg.inv(Ku[a]) for a in range(4)]                          # Khat^a
cl = max(np.abs(Ku[a] @ Kh[b] + Ku[b] @ Kh[a] - 2 * eta[a] * (a == b) * np.eye(64)).max() for a in range(4) for b in range(4))
print(f'N1a check: K^a Khat^b + K^b Khat^a = 2 eta^ab on S+, max deviation {cl:.1e}')
# identity found while preparing: K^a = -Gamma_0 Gamma^a on S+ (reported, not used)
dev0 = max(np.abs(Ku[a] - R(-G[0] @ (eta[a] * G[a]))).max() for a in range(4))
print(f'   (K^a = -Gamma_0 Gamma^a on S+: max deviation {dev0:.1e})')
out['check_Khat'] = float(cl); out['K_equals_minus_G0Ga'] = float(dev0)

def gen(A, B):
    X = np.zeros((14, 14)); X[A, B] = 1.0; X[B, A] = -eta[A] * eta[B]; return X
def Sig128(A, B): return 0.5 * eta[B] * G[A] @ G[B]
# homomorphism check: [Sigma(X), Gamma_C] = sum_D X[D, C] Gamma_D
hm = 0.0
for (A, B) in [(0, 1), (0, 5), (2, 11), (4, 5), (10, 12), (6, 13), (1, 3)]:
    X = gen(A, B); S = Sig128(A, B)
    for C in range(14):
        lhs = S @ G[C] - G[C] @ S; rhs = sum(X[D, C] * G[D] for D in range(14))
        hm = max(hm, np.abs(lhs - rhs).max())
print(f'N1a check: Sigma(gen(A,B)) = (eta_B/2) Gamma_A Gamma_B represents gen(A,B): max deviation {hm:.1e}')
out['check_hom'] = float(hm)
plane, Vp, Vm = range(0, 4), range(4, 10), range(10, 14)
def block(A, B):
    sA = 'P' if A in plane else ('+' if A in Vp else '-'); sB = 'P' if B in plane else ('+' if B in Vp else '-')
    return {'PP': 'Lorentz', '++': 'so(6)', '--': 'so(4)', '+-': 'boost', '+P': 'mixedV+', '-P': 'mixedV-'}[''.join(sorted(sA + sB))]
gens = [(A, B) for A in range(14) for B in range(A + 1, 14)]
fields = [(A, B, mu) for (A, B) in gens for mu in range(4)]                     # omega^X_mu, X = gen(A, B)
nf = len(fields)
Bm = []
for (A, B, mu) in fields:
    V = Ku[mu] @ R(Sig128(A, B)); Bm.append(0.5 * (V - V.T))
# T[(i, alpha), (j, beta)] = tr(B_i Khat^alpha B_j Khat^beta)
Mlist = np.array([Bm[i] @ Kh[al] for i in range(nf) for al in range(4)])        # index i*4 + alpha
V1 = Mlist.reshape(nf * 4, -1); V2 = np.transpose(Mlist, (0, 2, 1)).reshape(nf * 4, -1)
T = (V1 @ V2.T).reshape(nf, 4, nf, 4)                                           # T[i, alpha, j, beta]
del V1, V2
eta4 = np.diag([1., -1., -1., -1.])
def Pi_unnorm(i_idx, j_idx, p_up):
    p_lo = eta4 @ p_up; p2 = p_up @ p_lo
    S = p2 * eta4 + 2 * np.outer(p_lo, p_lo)                                    # (p^2 eta_ab + 2 p_a p_b)
    return np.einsum('iajb,ab->ij', T[np.ix_(i_idx, range(4), j_idx, range(4))], S)
fidx = {f: n for n, f in enumerate(fields)}
# ---------------------------------------------------------------- block structure and calibration
blk = np.array([block(A, B) for (A, B, mu) in fields])
names = ['so(6)', 'so(4)', 'boost', 'Lorentz', 'mixedV+', 'mixedV-']
Tn = np.sqrt((T ** 2).sum(axis=(1, 3)))
cross = {}
for x in names:
    for y in names:
        cross[f'{x}|{y}'] = float(Tn[np.ix_(blk == x, blk == y)].max())
offdiag = max(v for k, v in cross.items() if k.split('|')[0] != k.split('|')[1])
print(f'N1a: largest |T| between different blocks {offdiag:.2e}; within blocks: ' +
      ', '.join(f'{x} {cross[x + "|" + x]:.3g}' for x in names))
out['T_block_norms'] = cross
p_test = np.array([1.3, 0.4, -0.7, 0.2])
p_lo = eta4 @ p_test; p2 = p_test @ p_lo
Ptrans = p2 * eta4 - np.outer(p_test, p_test)          # (p^2 eta^{mu nu} - p^mu p^nu), eta^{..} = diag same
def calib(A, B):
    idx = [fidx[(A, B, mu)] for mu in range(4)]
    P = Pi_unnorm(idx, idx, p_test)
    ratio = P / np.where(np.abs(Ptrans) > 1e-12, Ptrans, np.nan)
    rc = np.nanmean(ratio); resid = np.abs(P - rc * Ptrans).max() / np.abs(P).max()
    return rc, resid
cal = {}
for (A, B) in [(4, 5), (6, 9), (10, 11), (12, 13)]:
    rc, resid = calib(A, B); cal[f'{A},{B}'] = (rc, resid)
    print(f'N1a calibration gen({A},{B}) [{block(A, B)}]: Pi_unnorm = {rc:.6f} (p^2 eta - pp), transversality residual {resid:.1e}')
Rc = cal['4,5'][0]
# Referee M1 (working/referee_w4.txt): the frozen value (4/3) per family holds for generators with T(vector) = 1.
# The fields here (and W3's tree forms) are components along gen(A,B), which has tr_10(gen^2) = -2, i.e. T(vector) = 2;
# the 16 Weyl fermions of a family carry charges +-1/2 under it, so T_gen(16) = 4 and Delta kappa = (2/3) 4 = 8/3.
c0 = -(8.0 / 3.0) / (KK * Rc)
print(f'   c0 = -(8/3)/(16 pi^2 Rc) = {c0:.6e} (per family; field components along gen(A,B), T_gen(16) = 4: referee M1); '
      f'so(6) vs so(4) Rc ratio {cal["10,11"][0] / Rc:.12f}')
out['calibration'] = {k: [float(v[0]), float(v[1])] for k, v in cal.items()}; out['c0'] = c0
trS = np.trace(R(Sig128(4, 5)) @ R(Sig128(4, 5)))
print(f'   tr_S+(Sigma Sigma) for gen(4,5) = {trS:.3f} (= -4 T_gen(16), T_gen(16) = 4 per family in the gen(A,B) basis)')
# ---------------------------------------------------------------- second method: 4x4 Dirac traces (textbook ratios)
g0 = np.array([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]], complex)
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
gam = [g0] + [np.block([[np.zeros((2, 2)), s], [-s, np.zeros((2, 2))]]) for s in (sx, sy, sz)]
g5 = 1j * gam[0] @ gam[1] @ gam[2] @ gam[3]
def dirac_T(Va, Vb):
    # T^{alpha beta} = tr(Va gamma^alpha Vb gamma^beta); vertex structure (p^2 eta + 2pp)
    return np.array([[np.trace(Va @ gam[al] @ Vb @ gam[be]) for be in range(4)] for al in range(4)])
def contract(Tab, p_up):
    pl = eta4 @ p_up; S = (p_up @ pl) * eta4 + 2 * np.outer(pl, pl)
    return np.sum(Tab * S)
PV = np.array([[contract(dirac_T(gam[m], gam[n]), p_test) for n in range(4)] for m in range(4)])
PA = np.array([[contract(dirac_T(gam[m] @ g5, gam[n] @ g5), p_test) for n in range(4)] for m in range(4)])
PS_ = contract(dirac_T(np.eye(4), np.eye(4)), p_test); PP_ = contract(dirac_T(1j * g5, 1j * g5), p_test)
rV = np.real(np.nanmean(PV / np.where(np.abs(Ptrans) > 1e-12, Ptrans, np.nan)))
ZV = -rV                          # Pi^{mu nu} = -Z (p^2 eta - pp) -> Z_V
ZS = np.real(PS_) / p2            # Pi = Z p^2 for a healthy scalar
print(f'N1a second method (4x4 Dirac): vector Pi = {rV:.3f}(p^2 eta - pp) (transverse residual '
      f'{np.abs(PV - rV * Ptrans).max():.1e}); axial equals vector: {np.allclose(PA, PV)}; scalar Pi = {ZS:.3f} p^2, '
      f'pseudoscalar {np.real(PP_) / p2:.3f} p^2; Z_S/Z_V = {ZS / ZV:.4f} (textbook 3/2: delta Z_phi = y^2/(8 pi^2 eps), '
      f'delta Z_A = e^2/(12 pi^2 eps))')
out['dirac'] = {'ZV': ZV, 'ZS': ZS, 'ZS_over_ZV': ZS / ZV}
# the same structure check on the 64-dimensional compact computation: sign of Z for a healthy gauge field
print(f'   sign check: the calibrated compact Pi = c0 Rc (p^2 eta - pp) = {c0 * Rc:.4e} (p^2 eta - pp) -> -Delta kappa < 0 '
      f'(healthy: L = -(kappa/4) F^2)')

# ---------------------------------------------------------------- W3 tree-level machinery (verbatim)
E14 = np.diag(eta); e4 = eta[:4]
th0 = np.diag([0.] * 4 + [1.] * 6 + [-1.] * 4)
class Sector:
    def __init__(self, fields_):
        self.f = fields_; self.n = n = len(fields_)
        self.Ph = np.zeros((n, 4, 4)); self.GW = np.zeros((n, 4, 14, 14))
        for i, fl in enumerate(fields_):
            if fl[0] == 'h': self.Ph[i, fl[1], fl[2]] = 1.0
            else: self.GW[i, fl[3]] = gen(fl[1], fl[2])
    def lin(self, v):
        n = self.n; phi = v[:n]; d = v[n:].reshape(4, n)
        H = np.einsum('i,iam->am', phi, self.Ph); dH = np.einsum('ni,iam->nam', d, self.Ph)
        W = np.einsum('i,imAB->mAB', phi, self.GW); dW = np.einsum('ni,imAB->nmAB', d, self.GW)
        return H, dH, W, dW
def terms(sec, v):
    H, dH, W, dW = sec.lin(v)
    F1 = dW - dW.transpose(1, 0, 2, 3)
    F2 = np.einsum('mAC,nCB->mnAB', W, W) - np.einsum('nAC,mCB->mnAB', W, W)
    F1u = F1 @ E14; F2u = F2 @ E14
    trH = np.trace(H); Hi = H
    F1p = F1u[:, :, :4, :4]
    pal = sum(F2u[m, n, m, n] for m in range(4) for n in range(4) if m != n)
    pal += trH * sum(F1p[m, n, m, n] for m in range(4) for n in range(4))
    pal -= np.einsum('ma,mnan->', Hi, F1p) + np.einsum('nb,mnmb->', Hi, F1p)
    pal *= 0.5
    Tt = W.transpose(1, 0, 2)[:, :, :4].copy()
    Tt = Tt - Tt.transpose(0, 2, 1)
    Tt[:4] += dH.transpose(1, 0, 2) - dH.transpose(1, 2, 0)
    Tp = Tt[:4]
    Tl = np.einsum('a,amn->amn', e4, Tp); Tu = np.einsum('m,n,amn->amn', e4, e4, Tp)
    I1 = np.einsum('amn,amn->', Tl, Tu)
    I2 = np.einsum('lmn,mln->', Tl, Tu)
    Tvec = np.einsum('lln->n', Tp)
    I3 = np.sum(e4 * Tvec * Tvec)
    IV = np.einsum('A,Amn,m,n,Amn->', eta[4:], Tt[4:], e4, e4, Tt[4:])
    C = np.einsum('mAB,BC->mAC', W, th0) - np.einsum('AB,mBC->mAC', th0, W)
    sig = -(1 / 16) * np.einsum('m,mAB,mBA->', e4, C, C)
    return {'pal': pal, 't1': I1, 't2': I2, 't3': I3, 'tV': IV, 'sig': sig}
def quads(sec):
    N = sec.n * 5; I = np.eye(N)
    base = [terms(sec, I[i]) for i in range(N)]
    keys = base[0].keys(); Q = {k: np.zeros((N, N)) for k in keys}
    for i in range(N):
        t2 = terms(sec, 2 * I[i])
        for k in keys: Q[k][i, i] = t2[k] - 2 * base[i][k]
        for j in range(i + 1, N):
            tij = terms(sec, I[i] + I[j])
            for k in keys: Q[k][i, j] = Q[k][j, i] = tij[k] - base[i][k] - base[j][k]
    return Q
def combine(Q, p):
    return (p.get('sP', 1.0) * Q['pal'] + p.get('t1', 0) * Q['t1'] + p.get('t2', 0) * Q['t2'] + p.get('t3', 0) * Q['t3']
            + p.get('tV', 0) * Q['tV'] + p.get('f2', 0) * Q['sig'])
def Mk(n, Q, k):
    Tm = np.zeros((5 * n, n), complex); Tm[:n] = np.eye(n)
    for nu in range(4): Tm[n + nu * n: n + (nu + 1) * n] = -1j * k[nu] * np.eye(n)
    M = Tm.conj().T @ Q @ Tm
    return 0.5 * (M + M.conj().T)
sP = None  # fixed below as in W3 C2(ii): the sign that makes the graviton healthy (W3 found s_P = -1)
# ---------------------------------------------------------------- induced forms in the W3 convention
def Q_induced(sec_fields, nfam=3):
    """Q_ind (5n x 5n) at unit L for nfam families: Q[(rho, i), (sig, j)] = nfam c0 sum_ab T_ij^ab (eta^rs eta_ab + 2 d^r_a d^s_b)."""
    n = len(sec_fields); idx = [fidx[(fl[1], fl[2], fl[3])] for fl in sec_fields]
    Tij = T[np.ix_(idx, range(4), idx, range(4))]                                # i, a, j, b
    Q = np.zeros((5 * n, 5 * n))
    for r in range(4):
        for s in range(4):
            blockrs = eta4[r, s] * np.einsum('iajb,ab->ij', Tij, eta4) + 2 * Tij[:, r, :, s]
            Q[n + r * n: n + (r + 1) * n, n + s * n: n + (s + 1) * n] = nfam * c0 * blockrs
    return 0.5 * (Q + Q.T)
def pencil(n, Q):
    """rest frame: M(w) = A + w^2 D (checked: no odd terms); returns A, D, max deviation."""
    A = np.real(Mk(n, Q, np.array([0., 0, 0, 0])))
    D = np.real(Mk(n, Q, np.array([1., 0, 0, 0]))) - A
    dev = 0.0
    for wv in (0.37, 1.7, 3.1):
        dev = max(dev, np.abs(Mk(n, Q, np.array([wv, 0, 0, 0])) - (A + wv * wv * D)).max())
    return A, D, dev
def pencil_space(n, Q):
    A = np.real(Mk(n, Q, np.array([0., 0, 0, 0])))
    D = np.real(Mk(n, Q, np.array([0., 0, 0, 1.]))) - A                        # M = A + kappa^2 D', s = -kappa^2
    return A, D
def poles(A, D, tol=1e-9):
    ev, vec = eig(A, -D)
    res = []
    for k in range(len(ev)):
        s = ev[k]
        if not np.isfinite(s) or abs(s) > 1e8: continue
        v = vec[:, k]
        if abs(np.imag(s)) > 1e-7 * max(1.0, abs(s)):
            res.append({'s': complex(s), 'type': 'complex'}); continue
        s = float(np.real(s)); v = np.real(v); v = v / np.linalg.norm(v)
        slope = float(v @ D @ v)
        if abs(slope) < tol: continue
        typ = 'tachyon' if s < 0 else ('healthy' if slope > 0 else 'ghost')
        res.append({'s': s, 'type': typ, 'slope': slope})
    return res
def collapse(pl, tol=1e-6):
    """group equal poles: (s, type, multiplicity)"""
    out_ = []
    for p in sorted(pl, key=lambda x: (np.real(x['s']), x['type'])):
        if out_ and abs(np.real(out_[-1][0]) - np.real(p['s'])) < tol * max(1, abs(np.real(p['s']))) and out_[-1][1] == p['type']:
            out_[-1][2] += 1
        else:
            out_.append([p['s'], p['type'], 1])
    return out_
# ---------------------------------------------------------------- sectors
fLor = [('w', A, B, mu) for A in range(4) for B in range(A + 1, 4) for mu in range(4)]
fLh = [('h', a, mu) for a in range(4) for mu in range(4)] + fLor
secLor = Sector(fLor); QLor = quads(secLor)
secLh = Sector(fLh); QLh = quads(secLh)
fVp = [('w', a, 4, mu) for a in range(4) for mu in range(4)]
fVm = [('w', a, 10, mu) for a in range(4) for mu in range(4)]
secVp = Sector(fVp); QVp = quads(secVp)
secVm = Sector(fVm); QVm = quads(secVm)
QiLor = Q_induced(fLor); QiVp = Q_induced(fVp); QiVm = Q_induced(fVm)
# graviton sign (W3 C2(ii)): the TT form at timelike k must be positive
def tt_form(sgn):
    nL = secLh.n; nh = 16
    k = np.array([1.5, 0, 0, 0.5]); M = Mk(nL, combine(QLh, {'sP': sgn}), k)
    Me = M[:nh, :nh] - M[:nh, nh:] @ np.linalg.solve(M[nh:, nh:], M[nh:, :nh])
    hTT = np.zeros(nh, complex); hTT[5] = 1; hTT[10] = -1
    return float(np.real(hTT.conj() @ Me @ hTT)) / (k[0] ** 2 - k[3] ** 2)
sP = 1.0 if tt_form(1.0) > 0 else -1.0
print(f'\nN1b: graviton TT form / k^2: s_P = +1 gives {tt_form(1.0):.6f}, s_P = -1 gives {tt_form(-1.0):.6f}; '
      f'healthy graviton needs s_P = {sP:+.0f} (W3: -1); used below')
out['sP'] = sP
# axial subspace of the Lorentz connection: omega_{AB mu} = eps_{AB mu d}, phi_(A,B,mu) = eta_A eps_{AB mu d}
eps = np.zeros((4, 4, 4, 4))
for perm in itertools.permutations(range(4)):
    sgn = np.linalg.det(np.eye(4)[list(perm)]); eps[perm] = sgn
Uax = np.zeros((len(fLor), 4))
for i, (_, A, B, mu) in enumerate(fLor):
    for d in range(4): Uax[i, d] = eta[A] * eps[A, B, mu, d]
Uax /= np.linalg.norm(Uax, axis=0)
# the fermion-coupled Lorentz directions: range of the induced form's derivative blocks
DLor = np.real(Mk(len(fLor), QiLor, np.array([1.3, 0.2, -0.4, 0.7])))
evD, vecD = np.linalg.eigh(DLor); rng = vecD[:, np.abs(evD) > 1e-9 * np.abs(evD).max()]
proj_ax = np.linalg.norm(rng - Uax @ (Uax.T @ rng)) / max(1e-30, np.linalg.norm(rng))
print(f'N1b: induced Lorentz form has rank {rng.shape[1]} at generic k; its range lies in the axial subspace '
      f'(residual {proj_ax:.1e})')
out['Lorentz_induced_rank'] = int(rng.shape[1]); out['Lorentz_range_in_axial'] = float(proj_ax)
# Lorentz-irreducible parts of omega_{AB mu} = eta_A phi_(A,B,mu): axial (4), vector trace (4), tensor (16)
def lift(Ufield, n):
    """field-space directions -> (field, 4 derivative) space"""
    m = Ufield.shape[1]; L = np.zeros((5 * n, 5 * m))
    for blk_ in range(5): L[blk_ * n:(blk_ + 1) * n, blk_ * m:(blk_ + 1) * m] = Ufield
    return L
Uvec = np.zeros((len(fLor), 4))
for i, (_, A, B, mu) in enumerate(fLor):
    for d in range(4): Uvec[i, d] = eta[A] * ((A == mu) * eta[A] * (B == d) - (B == mu) * eta[B] * (A == d))
cons = []                                         # linear conditions: total antisymmetrisation and trace vanish
o_of_phi = np.zeros((4, 4, 4, len(fLor)))         # o[A,B,mu] as a linear function of phi
for i, (_, A, B, mu) in enumerate(fLor):
    o_of_phi[A, B, mu, i] = eta[A]; o_of_phi[B, A, mu, i] = -eta[A]
for d in range(4):
    cons.append(sum(eps[A, B, mu, d] * o_of_phi[A, B, mu] for A in range(4) for B in range(4) for mu in range(4)))
    cons.append(sum(eta[A] * o_of_phi[A, d, A] for A in range(4)))
cons = np.array(cons); _, sv, Vt = np.linalg.svd(cons); Uten = Vt[np.sum(sv > 1e-10):].T
print(f'N1b: Lorentz-irreducible parts of the connection: axial {Uax.shape[1]}, vector {Uvec.shape[1]}, tensor {Uten.shape[1]}')
nLh = secLh.n
def emb(Uf): Z = np.zeros((nLh, Uf.shape[1])); Z[16:] = Uf; return Z
Eh = np.zeros((nLh, 16)); Eh[:16] = np.eye(16)
Ehs = np.zeros((nLh, 10)); Eha = np.zeros((nLh, 6)); cs = ca = 0          # symmetric / antisymmetric parts of
for a in range(4):                                                             # h_{a mu} = eta_a H[a, mu] (lowered)
    for m in range(a, 4):
        if m == a: Ehs[a * 4 + a, cs] = 1; cs += 1
        else:
            Ehs[a * 4 + m, cs] = eta[a]; Ehs[m * 4 + a, cs] = eta[m]; cs += 1
            Eha[a * 4 + m, ca] = eta[a]; Eha[m * 4 + a, ca] = -eta[m]; ca += 1
Lax, Lvec, Lten, Lh_ = lift(emb(Uax), nLh), lift(emb(Uvec), nLh), lift(emb(Uten), nLh), lift(Eh, nLh)
Lhs, Lha = lift(Ehs, nLh), lift(Eha, nLh)
xmax = {'axial-h': 0.0, 'axial-h_sym': 0.0, 'axial-h_antisym': 0.0, 'axial-vector': 0.0, 'axial-tensor': 0.0}
for tset in ((0, 0, 0), (0.5, -0.3, 0.2), (1.7, 1.1, -1.9)):
    Qt = combine(QLh, {'sP': sP, 't1': tset[0], 't2': tset[1], 't3': tset[2]})
    xmax['axial-h'] = max(xmax['axial-h'], np.abs(Lax.T @ Qt @ Lh_).max())
    xmax['axial-h_sym'] = max(xmax['axial-h_sym'], np.abs(Lax.T @ Qt @ Lhs).max())
    xmax['axial-h_antisym'] = max(xmax['axial-h_antisym'], np.abs(Lax.T @ Qt @ Lha).max())
    xmax['axial-vector'] = max(xmax['axial-vector'], np.abs(Lax.T @ Qt @ Lvec).max())
    xmax['axial-tensor'] = max(xmax['axial-tensor'], np.abs(Lax.T @ Qt @ Lten).max())
print(f'N1b: tree-level cross terms of the axial directions, max over three torsion sets: {xmax}')
out['axial_decoupling'] = xmax
# mixed sector: (a, mu) parts of omega_{a I mu} = eta_a phi_(a,I,mu): trace (1), antisymmetric (6), symmetric traceless (9)
def mixed_parts():
    om = np.zeros((4, 4, 16))
    for i, (_, a, I, mu) in enumerate(fVp): om[a, mu, i] = eta[a]
    tr = np.array([sum(eta[a] * om[a, a] for a in range(4))])                   # eta^{a mu} o_{a mu}
    anti = np.array([om[a, m] - om[m, a] for a in range(4) for m in range(a + 1, 4)])
    _, sv, Vt = np.linalg.svd(np.vstack([tr, anti])); sym = Vt[np.sum(sv > 1e-10):].T
    Utr = np.linalg.pinv(tr); Uan = np.linalg.pinv(anti)
    return Utr / np.linalg.norm(Utr, axis=0), np.linalg.qr(Uan)[0], sym
Utr, Uan, Usym = mixed_parts()
print(f'N1b: mixed parts per internal direction: trace {Utr.shape[1]}, antisymmetric {Uan.shape[1]}, symmetric traceless {Usym.shape[1]}')
mixblocks = {}
for lab, Qs, Qi in (('V+', QVp, QiVp), ('V-', QVm, QiVm)):
    for tag, Qm in (('tree', combine(Qs, {'sP': sP, 'tV': 0.3, 'f2': 0.7})), ('induced', Qi)):
        Ls = {k: lift(u, 16) for k, u in (('trace', Utr), ('anti', Uan), ('sym', Usym))}
        for k1, k2 in (('trace', 'anti'), ('trace', 'sym'), ('anti', 'sym')):
            mixblocks[f'{lab}|{tag}|{k1}-{k2}'] = float(np.abs(Ls[k1].T @ Qm @ Ls[k2]).max())
        for k in ('trace', 'anti', 'sym'):
            mixblocks[f'{lab}|{tag}|{k}'] = float(np.abs(Ls[k].T @ Qm @ Ls[k]).max())
print('N1b: mixed-sector block norms (cross terms should vanish):', {k: f'{v:.1e}' for k, v in mixblocks.items()})
out['mixed_blocks'] = mixblocks
# ---------------------------------------------------------------- poles at unit L, three families, r = 1
def sector_poles(which, p):
    if which == 'axial':
        Lr = lift(Uax, len(fLor))
        Qt = Lr.T @ (combine(QLor, {'sP': sP, 't1': p.get('t1', 0), 't2': p.get('t2', 0), 't3': p.get('t3', 0)}) + p.get('kap', 1) * QiLor) @ Lr
        n = 4
    elif which == 'lor24':
        Qt = combine(QLor, {'sP': sP, 't1': p.get('t1', 0), 't2': p.get('t2', 0), 't3': p.get('t3', 0)}) + p.get('kap', 1) * QiLor
        n = len(fLor)
    elif which == 'V+':
        Qt = combine(QVp, {'sP': sP, 'tV': p.get('tV', 0), 'f2': p.get('f2', 0)}) + p.get('kap', 1) * QiVp; n = 16
    else:
        Qt = combine(QVm, {'sP': sP, 'tV': p.get('tV', 0), 'f2': p.get('f2', 0)}) + p.get('kap', 1) * QiVm; n = 16
    A, D, dev = pencil(n, Qt)
    pl = poles(A, D)
    As, Ds = pencil_space(n, Qt)
    ev = eig(As, -Ds, right=False); spc = sorted(-float(np.real(x)) for x in ev if np.isfinite(x) and abs(x) < 1e8 and abs(np.imag(x)) < 1e-7 * max(1, abs(x)))
    return pl, dev, spc, A, D
print('\nN1b: poles at the Palatini point (t = 0), unit L, three families (s = m^2/M^2; type; multiplicity):')
pal_rows = {}
for which in ('axial', 'lor24', 'V+', 'V-'):
    for f2 in (0.0, 0.5, 1.0, 2.0):
        pl, dev, spc, A, D = sector_poles(which, {'f2': f2})
        cp = collapse(pl)
        neg_rest = sorted(round(x['s'], 6) for x in pl if x['type'] == 'tachyon')
        print(f'   {which:6s} f2 = {f2:.1f}: {[(round(float(np.real(s)), 5), t, m) for s, t, m in cp]}   '
              f'(odd-term deviation {dev:.1e}; spacelike-frame s<0 roots {[round(x, 5) for x in spc if x < 0]})')
        pal_rows[f'{which}|{f2}'] = {'poles': [(float(np.real(s)), t, m) for s, t, m in cp], 'dev': float(dev),
                                    'spacelike_neg': [x for x in spc if x < 0], 'rank_D': int(np.linalg.matrix_rank(D, 1e-9))}
        if which in ('axial', 'lor24'): break                                   # f2 does not enter the Lorentz block
out['palatini_poles'] = pal_rows
# induced kinetic structures: rank of D and the induced coefficient relative to the compact calibration
for which, Qi, n in (('axial', lift(Uax, len(fLor)).T @ QiLor @ lift(Uax, len(fLor)), 4), ('V+', QiVp, 16), ('V-', QiVm, 16)):
    Dr = np.real(Mk(n, Qi, np.array([1., 0, 0, 0]))); Ds_ = np.real(Mk(n, Qi, np.array([0., 0, 0, 1.])))
    er = np.linalg.eigvalsh(Dr); es = np.linalg.eigvalsh(Ds_)
    print(f'N1b induced kinetic form {which}: rest-frame eigenvalues {np.round(er[np.abs(er) > 1e-10], 6)}; '
          f'spacelike-frame {np.round(es[np.abs(es) > 1e-10], 6)}  (units: per unit L, three families)')
    out[f'induced_eigs_{which}'] = {'rest': [float(x) for x in er[np.abs(er) > 1e-10]], 'space': [float(x) for x in es[np.abs(es) > 1e-10]]}
print(f'   compare: compact gauge field along gen(A,B), three families, per unit L: Delta kappa = 3 (8/3)/(16 pi^2) = {3 * (8 / 3) / KK:.6f}')
print('stage 1 done')

# ---------------------------------------------------------------- N1c: the naturalness test (frozen rule)
# In units s = m^2/M^2 at unit L: a bad pole is inside the EFT iff |s_1| <= r (Lambda/M)^2 g(c), with the frozen
# g(c) = e^(c-1). (The exact maximum of y (log(1/y) + c) on 0 < y < 1 is e^(c-1) for c <= 1 and c for c >= 1, so the
# frozen formula is conservative for c = 2; both are reported.)
def gfro(c): return math.exp(c - 1)
def gex(c): return math.exp(c - 1) if c <= 1 else c
Mred = 1.0; MP = math.sqrt(8 * PI); Nsp = 340
cutoffs = {'M (reduced Planck)': 1.0, 'species M_P/sqrt(340)': MP / math.sqrt(Nsp), 'M_P (non-reduced)': MP}
par = {'reference': (3.0, 2.0), 'central': (1.0, 0.0)}
f2grid = np.round(np.linspace(0, 2, 41), 4)
modes = {}
for which, lab in (('axial', 'Lorentz axial vector'), ('V+', 'mixed V+ trace scalar'), ('V-', 'mixed V- antisymmetric tensor')):
    grid = f2grid if which != 'axial' else [0.0]
    rows = []
    for f2 in grid:
        pl, *_ = sector_poles(which, {'f2': float(f2)})
        rows.append([(float(np.real(s)), t, m) for s, t, m in collapse(pl)])
    # mode = pole family; record min |s| over f2 for each type
    fam = {}
    for f2, r_ in zip(grid, rows):
        for s, t, m in r_:
            key = f'{lab} ({t}, x{m})'
            if key not in fam or abs(s) < abs(fam[key][0]): fam[key] = (s, float(f2))
    modes.update(fam)
print('\nN1c: Palatini-point modes (t1 = t2 = t3 = tV = 0), min |s_1| over f^2/M^2 in [0, 2] (s_1 = m^2/M^2 at unit L):')
for k, (s, f2) in modes.items(): print(f'   {k:52s} s_1 = {s:+9.4f} (at f^2 = {f2:.2f});  fixed-L illustration only, not '
                                      f'self-consistent (referee S2): M sqrt(|s_1|/L) = {math.sqrt(abs(s)):.2f} M (L=1), '
                                      f'{math.sqrt(abs(s) / 10):.2f} M (L=10)')
smin = min(abs(s) for s, _ in modes.values())
thr = {}
for pk, (r_, c_) in par.items():
    for ck, lam in cutoffs.items():
        thr[(pk, ck)] = (r_ * lam ** 2 * gfro(c_), r_ * lam ** 2 * gex(c_))
print(f'\nN1c thresholds |s_1| for a bad pole inside the EFT (frozen g = e^(c-1); exact g in brackets):')
for (pk, ck), (tf, te) in thr.items(): print(f'   {pk:9s} Lambda = {ck:24s}: {tf:9.4f}  [{te:9.4f}];  x10 for the verdict: {10 * tf:9.3f}')
ref, cen = thr[('reference', 'M (reduced Planck)')][0], thr[('central', 'M (reduced Planck)')][0]
if smin >= 10 * ref: verdict = 'NATURAL-AUXILIARY'
elif smin >= 10 * cen: verdict = 'NATURAL-CENTRAL'
else: verdict = 'UNNATURAL'
print(f'N1 verdict (protocol words): smallest Palatini-point |s_1| = {smin:.4f}; 10 x threshold: reference {10 * ref:.3f}, '
      f'central {10 * cen:.3f}  ->  {verdict}')
out['N1c'] = {'modes': {k: v for k, v in modes.items()}, 'smin': smin, 'thresholds': {f'{a}|{b}': v for (a, b), v in thr.items()},
              'verdict': verdict}
# F_bad over W3's box (reference parameters, Lambda = M), seed 4
rs = np.random.default_rng(4); NS = 20000
X = np.column_stack([rs.uniform(-2, 2, (NS, 4)), rs.uniform(0, 2, NS)])          # t1, t2, t3, tV, f2
lim_f = thr[('reference', 'M (reduced Planck)')][0]; lim_e = thr[('reference', 'M (reduced Planck)')][1]
lim_c = thr[('central', 'M (reduced Planck)')][0]
bad_f = np.zeros(NS, bool); bad_e = np.zeros(NS, bool); bad_c = np.zeros(NS, bool); light_healthy = np.zeros(NS, bool)
worst = {'axial': np.inf, 'V+': np.inf, 'V-': np.inf}
for n_ in range(NS):
    t1, t2, t3, tV, f2 = X[n_]
    for which, p in (('axial', {'t1': t1, 't2': t2, 't3': t3}), ('V+', {'f2': f2}), ('V-', {'tV': tV, 'f2': f2})):
        pl, *_ = sector_poles(which, p)
        for x in pl:
            sabs = abs(x['s'])
            if x['type'] in ('tachyon', 'ghost', 'complex'):
                worst[which] = min(worst[which], sabs)
                bad_f[n_] |= sabs <= lim_f; bad_e[n_] |= sabs <= lim_e; bad_c[n_] |= sabs <= lim_c
            elif sabs <= lim_f: light_healthy[n_] = True
Fb = {'reference_frozen': float(bad_f.mean()), 'reference_exact': float(bad_e.mean()), 'central': float(bad_c.mean()),
      'light_healthy_pole_reference': float(light_healthy.mean())}
print(f'N1c: F_bad over 20000 points of W3 box (bad induced pole below Lambda = M): reference (frozen g) {Fb["reference_frozen"]:.4f}, '
      f'reference (exact g) {Fb["reference_exact"]:.4f}, central {Fb["central"]:.4f}; points with a light healthy pole: '
      f'{Fb["light_healthy_pole_reference"]:.4f}')
print(f'   smallest |s_1| of a bad pole anywhere in the box: axial {worst["axial"]:.4f}, V+ {worst["V+"]:.4f}, V- {worst["V-"]:.4f}')
out['N1c']['F_bad'] = Fb; out['N1c']['worst_in_box'] = worst
# where the bad set lies: the linear dependence of the induced poles on the coefficients (finite differences at t = 0)
dep = {}
for which, keys in (('axial', ('t1', 't2', 't3')), ('V+', ('f2',)), ('V-', ('tV', 'f2'))):
    base_s = sorted(x['s'] for x in sector_poles(which, {})[0])
    for k in keys:
        s2 = sorted(x['s'] for x in sector_poles(which, {k: 0.1})[0])
        dep[f'{which}|{k}'] = [(b, (a - b) / 0.1) for a, b in zip(s2, base_s)] if len(s2) == len(base_s) else 'pole count changed'
print('N1c: d s_1 / d coefficient at the Palatini point (pole, slope):', dep)
out['N1c']['slopes'] = dep
json.dump(out, open('w4_induced_output.json', 'w'), indent=1, default=lambda x: str(x))
print('done')
