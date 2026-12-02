"""Referee of W6, part 3: the channels W6 left out. Class N's gauge kinetic term is majorant-dependent,
  L_YM = -(1/4 g^2) K_theta(F, F),  K_theta(X, Y) = -tr(X theta Y theta),  theta = e^Pi theta0 e^-Pi,
so (unlike a compact parent with an invariant metric) it couples the Goldstones to the transverse vectors:
  L = -(1/4) Kc_IJ(pi) Ft^I . Ft^J,   Kc_IJ(pi) = -tr(T_I theta(pi) T_J theta(pi))   (canonical T_I; g drops out),
with T_I = gen/sqrt2 for the 21 compact generators and X/sqrt2 for the 24 boosts (W3/W4 normalisation, kappa = 2/g^2
along gen(A,B), equal couplings: scenario A, involutive majorant). Expanding, with phi = f pi (f = 1 here):
  O(pi^1): C_IJa phi^a Ft^I.Ft^J,  C = -(1/4) dKc/dpi^a  (a dimension-5, O(1)/f coupling of one compact and one boost
           field strength to a Goldstone: the Stueckelberg form of the boosts' anomalous moment, g_m = 0);
  O(pi^2): D_IJab phi^a phi^b Ft^I.Ft^J (W2's operator, (kappa_b +/- kappa_c) tr([pi, F]^2)).
These give 2 -> 2 amplitudes that grow like s/f^2 in J = 0 channels with transverse vectors:
  pi pi -> A A   (contact D + t/u exchange of a transverse vector between two C vertices),
  A A -> A A     (s/t/u exchange of a Goldstone between two C vertices).
By Cauchy interlacing, adding channels can only raise the largest |eigenvalue| of the O(s) partial-wave matrix, so
W6's Goldstone-only Lambda_U is an upper bound; this script computes how much lower the complete tree-level
O(s/f^2) J = 0 scale is. Everything at sqrt(s) >> M_b, m_R (massless kinematics); O(g^2) terms dropped as in W6.
Helicity states: J = 0 needs lambda_1 = lambda_2; states (I <= J, lambda), 1/sqrt2 for identical pairs.
"""
import sys, math, json, itertools, time
import numpy as np
from scipy.linalg import expm
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi; T0 = time.time()
def log(*a): print(*a, flush=True)
OUT = {}
# ---------------------------------------------------------------- algebra (10 x 10, eta = theta0 = diag(1_6, -1_4))
n = 10; eta = np.array([1.0] * 6 + [-1.0] * 4); th0 = np.diag(eta)
def gen(A, B):
    X = np.zeros((n, n)); X[A, B] = 1.0; X[B, A] = -eta[A] * eta[B]; return X
cpt = [gen(i, j) for i in range(6) for j in range(i + 1, 6)] + [gen(i, j) for i in range(6, 10) for j in range(i + 1, 10)]
bst = [gen(i, j) for i in range(6) for j in range(6, 10)]
Tc = [x / math.sqrt(2) for x in cpt]; Tb = [x / math.sqrt(2) for x in bst]
T = np.array(Tc + Tb)                 # 45 canonical generators; 0..20 compact (h), 21..44 boosts (b)
X = np.array(bst)                     # Goldstone directions, G = 1 normalisation
nh, nb, nG = 21, 24, 24
cm = lambda P, Q: P @ Q - Q @ P
Kc0 = np.array([[-np.trace(T[I] @ th0 @ T[J] @ th0) for J in range(45)] for I in range(45)])
log(f'canonical kinetic matrix at the vacuum: Kc(0) = 1 to {np.abs(Kc0 - np.eye(45)).max():.1e}')
# ---------------------------------------------------------------- expansion of Kc(pi): first and second order
th1 = np.array([cm(X[a], th0) for a in range(nG)])
th2 = np.array([[0.25 * (cm(X[a], cm(X[b], th0)) + cm(X[b], cm(X[a], th0))) for b in range(nG)] for a in range(nG)])
def trprod(A, B):
    """tr(A_x B_y) for stacks A (..., n, n), B (..., n, n): returns array over (A-stack, B-stack)"""
    a = A.reshape(-1, n, n); b = B.reshape(-1, n, n)
    out = a.reshape(len(a), n * n) @ b.transpose(0, 2, 1).reshape(len(b), n * n).T
    return out.reshape(A.shape[:-2] + B.shape[:-2])
U1 = np.einsum('Iij,ajk->Iaik', T, th1)                 # T_I theta1_a
B0 = np.einsum('Jij,jk->Jik', T, th0)                   # T_J theta0
M1 = trprod(U1, B0)                                     # [I, a, J] = tr(T_I th1_a T_J th0)
K1 = -(np.transpose(M1, (0, 2, 1)) + np.transpose(M1, (2, 0, 1)))       # second term: tr(T_I th0 T_J th1_a) = M1[J, a, I]
W11 = trprod(U1, U1)                                    # [I, a, J, b] = tr(T_I th1_a T_J th1_b)
V2 = np.einsum('Iij,abjk->Iabik', T, th2)               # T_I theta2_ab
M2 = trprod(V2, B0)                                     # [I, a, b, J] = tr(T_I th2_ab T_J th0)
K2 = -(0.5 * (np.transpose(W11, (0, 2, 1, 3)) + np.transpose(W11, (0, 2, 3, 1)))
       + np.transpose(M2, (0, 3, 1, 2)) + np.transpose(M2, (3, 0, 1, 2)))
# check against the exact Kc(pi) at small random pi
rng = np.random.default_rng(7)
dev = 0.0
for _ in range(3):
    pv = rng.normal(size=nG); eps = 1e-3
    for sgn in (1, -1):
        P_ = sgn * eps * np.einsum('a,aij->ij', pv, X)
        th = expm(P_) @ th0 @ expm(-P_)
        Kex = np.array([[-np.trace(T[I] @ th @ T[J] @ th) for J in range(45)] for I in range(45)])
        Kap = np.eye(45) + np.einsum('IJa,a->IJ', K1, sgn * eps * pv) + np.einsum('IJab,a,b->IJ', K2, eps * pv, eps * pv)
        dev = max(dev, float(np.abs(Kex - Kap).max()) / eps ** 3)
log(f'expansion of Kc(pi) to second order checked against expm at |pi| ~ 1e-3: remainder / eps^3 <= {dev:.2f} (O(pi^3), as expected)')
C = -0.25 * K1; D = -0.25 * K2
blk = lambda I: 'h' if I < nh else 'b'
nz1 = sorted({blk(I) + blk(J) for I in range(45) for J in range(45) if np.abs(C[I, J]).max() > 1e-12})
nz2 = sorted({blk(I) + blk(J) for I in range(45) for J in range(45) if np.abs(D[I, J]).max() > 1e-12})
log(f'O(pi) couplings C nonzero only for blocks {nz1}; O(pi^2) couplings D only for {nz2} (Z2 parity: Goldstones and boosts odd)')
# isotropy action t_i (canonical) on the Goldstones: [T_i, X_a] = sum_c t_i[c, a] X_c, <X, Y> = tr(XY)/2
t = np.array([[[0.5 * np.trace(X[c] @ cm(Tc[i], X[a])) for a in range(nG)] for c in range(nG)] for i in range(nh)])
Cpred = -(1 / math.sqrt(2)) * t                        # C_(h i)(b c) a = -(1/sqrt2) t_i[c, a]  (hand derivation)
dC = max(np.abs(C[:nh, nh:, :] - Cpred).max(), np.abs(C[nh:, :nh, :] - Cpred.transpose(1, 0, 2)).max())
Dpred = -0.5 * (np.einsum('ica,jcb->ijab', t, t) + np.einsum('jca,icb->ijab', t, t))
dD = np.abs(D[:nh, :nh] - Dpred).max()
log(f'hand-derived couplings: C = -(1/sqrt2) t_i[c,a] to {dC:.1e}; D_hh = -(1/2)[(t_i^T t_j) + (t_j^T t_i)]_(ab) to {dD:.1e} '
    f'(i.e. L = -(1/f^2) (t_i^T t_j)_ab phi^a phi^b F^i.F^j, coefficient +2 tr([pi,F]^2) in K_theta)')
OUT['coupling_checks'] = dict(C=float(dC), D=float(dD), expansion=float(dev))

# ---------------------------------------------------------------- kinematics, s = 1
def mdot(p, q): return p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3]
def ry(th, v): return np.array([v[0] * math.cos(th) + v[2] * math.sin(th), v[1], -v[0] * math.sin(th) + v[2] * math.cos(th)])
def mom(th): return 0.5 * np.array([1.0, math.sin(th), 0.0, math.cos(th)])
def pol(th, lam):
    e = -lam * np.array([1.0, 1j * lam, 0.0]) / math.sqrt(2)     # e_+ = -(1, i, 0)/sqrt2, e_- = (1, -i, 0)/sqrt2
    v = ry(th, e); return np.array([0.0, v[0], v[1], v[2]], dtype=complex)
def G(k1, e1, k2, e2): return mdot(k1, k2) * mdot(e1, e2) - mdot(k1, e2) * mdot(k2, e1)
def Gvec(k1, e1, k2): return mdot(k1, k2) * e1 - mdot(k2, e1) * k1      # coefficient of e2 in G(k1, e1; k2, e2)
NGL = 64
xs, ws = np.polynomial.legendre.leggauss(NGL)
lams = (1, -1)
# (1) pi pi -> A A (out helicity lam, lam): all-incoming legs K1 = p1, K2 = p2, K3 = -k3 (E3 = eps3*), K4 = -k4
def kin_pp_AA(lam):
    Kc_ = Kt_ = Ku_ = 0.0
    for x, w in zip(xs, ws):
        th = math.acos(x)
        p1, p2 = mom(0.0), mom(PI); k3, k4 = mom(th), mom(th + PI)
        E3, E4 = pol(th, lam).conj(), pol(th + PI, lam).conj()
        K3, K4 = -k3, -k4
        kc = G(K3, E3, K4, E4)
        q1 = -(p1 + K3); kt = mdot(Gvec(K3, E3, q1), Gvec(K4, E4, -q1)) / mdot(q1, q1)
        q1u = -(p1 + K4); ku = mdot(Gvec(K4, E4, q1u), Gvec(K3, E3, -q1u)) / mdot(q1u, q1u)
        Kc_ += w * kc; Kt_ += w * kt; Ku_ += w * ku
    return Kc_, Kt_, Ku_
# (2) A A -> A A by Goldstone exchange: in (along +-z, helicity lam), out (theta, helicity lamp)
def kin_AA_AA(lam, lamp):
    Ks_ = Kt_ = Ku_ = 0.0
    for x, w in zip(xs, ws):
        th = math.acos(x)
        k1, k2 = mom(0.0), mom(PI); k3, k4 = mom(th), mom(th + PI)
        E1, E2 = pol(0.0, lam), pol(PI, lam); E3, E4 = pol(th, lamp).conj(), pol(th + PI, lamp).conj()
        K3, K4 = -k3, -k4
        ks = G(k1, E1, k2, E2) * G(K3, E3, K4, E4) / mdot(k1 + k2, k1 + k2)
        kt = G(k1, E1, K3, E3) * G(k2, E2, K4, E4) / mdot(k1 + K3, k1 + K3)
        ku = G(k1, E1, K4, E4) * G(k2, E2, K3, E3) / mdot(k1 + K4, k1 + K4)
        Ks_ += w * ks; Kt_ += w * kt; Ku_ += w * ku
    return Ks_, Kt_, Ku_
kpp = {lam: kin_pp_AA(lam) for lam in lams}
kaa = {(l1, l2): kin_AA_AA(l1, l2) for l1 in lams for l2 in lams}
log('\nkinematic J = 0 integrals (int dcos theta, s = 1):')
for lam in lams:
    log(f'   pi pi -> A A ({lam:+d}{lam:+d}): contact {kpp[lam][0]:.6f}, t-exchange {kpp[lam][1]:.6f}, u-exchange {kpp[lam][2]:.6f}')
for k_, v in kaa.items():
    log(f'   A A ({k_[0]:+d}{k_[0]:+d}) -> A A ({k_[1]:+d}{k_[1]:+d}): s {v[0]:.6f}, t {v[1]:.6f}, u {v[2]:.6f}')
# convergence check of the quadrature
NGL0 = NGL; NGL = 128; xs, ws = np.polynomial.legendre.leggauss(NGL)
chk = max(abs(np.array(kin_pp_AA(1)) - np.array(kpp[1])).max(), abs(np.array(kin_AA_AA(1, -1)) - np.array(kaa[(1, -1)])).max())
NGL = NGL0; xs, ws = np.polynomial.legendre.leggauss(NGL)
log(f'   quadrature: 64 vs 128 nodes differ by {chk:.1e}')

# ---------------------------------------------------------------- partial-wave matrix, J = 0, units s/f^2
# Goldstone block from the curvature (Lie basis, W3 metric): T_0 = N N (R_acbd + R_adbc)/(32 pi)
XX = np.einsum('aij,bjk->abik', X, X) - np.einsum('bij,ajk->abik', X, X)
Y = np.einsum('abij,djk->abdik', XX, X) - np.einsum('dij,abjk->abdik', X, XX)
YC = np.einsum('abdij,jk->abdik', Y, th0) - np.einsum('ij,abdjk->abdik', th0, Y)
Ct = np.array([cm(x, th0) for x in X])
R = -np.transpose(-(1 / 8.0) * np.einsum('abdij,cji->abdc', YC, Ct), (0, 1, 3, 2))
S = np.einsum('acbd->abcd', R) + np.einsum('adbc->abcd', R)
pp = [(a, b) for a in range(nG) for b in range(a, nG)]
Npp = np.array([1 / math.sqrt(2) if a == b else 1.0 for a, b in pp])
ia = np.array([p[0] for p in pp]); ib = np.array([p[1] for p in pp])
P = S[ia[:, None], ib[:, None], ia[None, :], ib[None, :]] * np.outer(Npp, Npp) / (32 * PI)
log(f'\nGoldstone block (W6\'s matrix): largest |eigenvalue| {np.abs(np.linalg.eigvalsh(P)).max():.6f} = 1/(4 pi) x {np.abs(np.linalg.eigvalsh(P)).max() * 4 * PI:.6f}')
# vector-pair states
AA = [(I, J, lam) for lam in lams for I in range(45) for J in range(I, 45)]
NAA = np.array([1 / math.sqrt(2) if I == J else 1.0 for I, J, lam in AA])
par = lambda I: 0 if I < nh else 1
# pi pi -> A A block
Gt = np.transpose(np.tensordot(C, C, axes=([1], [1])), (1, 3, 0, 2))     # tensordot -> [I, a, J, b]; Gt[a, b, I, J]
Gu = np.transpose(np.tensordot(C, C, axes=([1], [1])), (1, 3, 2, 0))     # td[J, a, I, b] -> Gu[a, b, I, J]
assert np.allclose(Gt[:, :, 3, 30], np.einsum('Ka,Kb->ab', C[3], C[30])) and np.allclose(Gu[:, :, 3, 30], np.einsum('Ka,Kb->ab', C[30], C[3]))
Q = np.zeros((len(pp), len(AA)), dtype=complex)
for col, (I, J, lam) in enumerate(AA):
    kc, kt, ku = kpp[lam]
    amp = -8 * D[I, J][ia, ib] * kc + 16 * Gt[ia, ib, I, J] * kt + 16 * Gu[ia, ib, I, J] * ku
    Q[:, col] = Npp * NAA[col] * amp / (32 * PI)
log(f'pi pi -> A A block (J = 0): largest |entry| {np.abs(Q).max():.2e} (contact and exchange cancel: '
    f'{"identically zero" if np.abs(Q).max() < 1e-12 else "NOT zero"})')
for lam in lams:
    # for I, J compact: D = -(1/2)[(t_i^T t_j) + (t_j^T t_i)], sum_K C_IKa C_JKb = (1/2)(t_i^T t_j)_ab, so the amplitude per unit
    # (t_i^T t_j)_ab is 4 kc + 8 kt (and the same with kt -> ku for (t_j^T t_i)): hand result kc = 1, kt = ku = -1/2 -> 0
    log(f'   check ({lam:+d}{lam:+d}): per unit (t_i^T t_j)_ab, contact 4 kc = {4 * kpp[lam][0].real:+.6f}, exchange 8 kt = {8 * kpp[lam][1].real:+.6f}; '
        f'sum {4 * kpp[lam][0] + 8 * kpp[lam][1]:.1e}')
# A A -> A A block
CCs = np.tensordot(C, C, axes=([2], [2]))                 # [I, J, K, L] = sum_a C[I,J,a] C[K,L,a]
CCt = np.transpose(CCs, (0, 2, 1, 3))                     # sum_a C[I,K,a] C[J,L,a]: CCs[I,K,J,L] -> axes (I,J,K,L)
CCu = np.transpose(CCs, (0, 2, 3, 1))                     # sum_a C[I,L,a] C[J,K,a] = CCs[I,L,J,K]
assert np.isclose(CCt[2, 30, 25, 7], np.dot(C[2, 25], C[30, 7])) and np.isclose(CCu[2, 30, 25, 7], np.dot(C[2, 7], C[30, 25]))
iI = np.array([s_[0] for s_ in AA]); iJ = np.array([s_[1] for s_ in AA]); il = np.array([s_[2] for s_ in AA])
Mblk = np.zeros((len(AA), len(AA)), dtype=complex)
for l1 in lams:
    for l2 in lams:
        r = np.where(il == l1)[0]; c_ = np.where(il == l2)[0]
        ks, kt, ku = kaa[(l1, l2)]
        A_ = (CCs[iI[r][:, None], iJ[r][:, None], iI[c_][None, :], iJ[c_][None, :]] * ks
              + CCt[iI[r][:, None], iJ[r][:, None], iI[c_][None, :], iJ[c_][None, :]] * kt
              + CCu[iI[r][:, None], iJ[r][:, None], iI[c_][None, :], iJ[c_][None, :]] * ku)
        Mblk[np.ix_(r, c_)] = -16 * A_ * np.outer(NAA[r], NAA[c_]) / (32 * PI)
herm = np.abs(Mblk - Mblk.conj().T).max()
log(f'A A -> A A block: hermiticity {herm:.1e}; largest |entry| {np.abs(Mblk).max():.4f}')
Full = np.block([[P.astype(complex), Q], [Q.conj().T, Mblk]])
Full = 0.5 * (Full + Full.conj().T)
ev = np.linalg.eigvalsh(Full)
# sectors
st_par = np.array([0] * len(pp) + [(par(I) + par(J)) % 2 for I, J, lam in AA])
mix = np.abs(Full[np.ix_(st_par == 0, st_par == 1)]).max()
ev_even = np.linalg.eigvalsh(Full[np.ix_(st_par == 0, st_par == 0)]); ev_odd = np.linalg.eigvalsh(Full[np.ix_(st_par == 1, st_par == 1)])
evAAe = np.linalg.eigvalsh(Mblk[np.ix_(st_par[len(pp):] == 0, st_par[len(pp):] == 0)])
def top(e, k=6): return [round(float(v), 6) for v in sorted(e, key=lambda v: -abs(v))[:k]]
log(f'parity blocks decouple: {mix:.1e}')
log(f'   even sector (pi pi, hh, bb): |largest eigenvalues| {top(ev_even)}; vector-pair part alone {top(evAAe)}')
log(f'   odd sector (h b pairs):      |largest eigenvalues| {top(ev_odd)}')
def mult(e, v, tol=1e-9): return int(np.sum(np.abs(e - v) < tol))
for nm, e in (('even', ev_even), ('odd', ev_odd)):
    lo, hi = float(e.min()), float(e.max())
    log(f'   {nm} sector: most negative {lo:+.6f} (x{mult(e, lo)}), most positive {hi:+.6f} (x{mult(e, hi)}); in units of 1/(4 pi): '
        f'{lo * 4 * PI:+.4f}, {hi * 4 * PI:+.4f}')
OUT['odd_min_mult'] = mult(ev_odd, float(ev_odd.min())); OUT['odd_min'] = float(ev_odd.min()); OUT['odd_max'] = float(ev_odd.max())
OUT['even_min'] = float(ev_even.min()); OUT['even_max'] = float(ev_even.max())
cmax_full = float(np.abs(ev).max()); cmax_G = float(np.abs(np.linalg.eigvalsh(P)).max())
LU_full = 1 / math.sqrt(2 * cmax_full); LU_G = 1 / math.sqrt(2 * cmax_G)
log(f'\nc_max: Goldstones only {cmax_G:.6f} (W6) -> with the transverse-vector channels {cmax_full:.6f} (x{cmax_full / cmax_G:.3f})')
log(f'Lambda_U = f/sqrt(2 c_max): {LU_G:.4f} f (W6) -> {LU_full:.4f} f; soft {math.sqrt(2) * LU_G:.4f} f -> {math.sqrt(2) * LU_full:.4f} f')
for nm, f in (('S3', 1.284e15), ('S1', 2.197e15), ('S4', 1.643e15)):
    log(f'   {nm} (f = {f:.3e}): Lambda_U {LU_G * f:.3e} -> {LU_full * f:.3e} GeV (soft {math.sqrt(2) * LU_G * f:.3e} -> {math.sqrt(2) * LU_full * f:.3e})')
OUT.update(cmax_goldstone=cmax_G, cmax_full=cmax_full, LU_over_f_full=LU_full, even_top=top(ev_even), odd_top=top(ev_odd),
           Q_max=float(np.abs(Q).max()), kin_pp=str(kpp), kin_aa=str(kaa))
json.dump(OUT, open('ref_w6_amom_output.json', 'w'), indent=1, default=float)
log(f'done in {time.time() - T0:.1f} s')
