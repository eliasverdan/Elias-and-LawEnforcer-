"""Referee check of W3 C4 / R4 with an independent Cl(7,7).
Construction: reversed-grading tensor product of Cl(1,1) blocks, a permuted assignment of directions to slots, and a
random (non-orthogonal) GL(128) similarity. Charge conjugations are SOLVED from Gamma_A^T C = -/+ C Gamma_A by
commuting projectors (not built as products of gammas). Everything is then basis-covariant.
Directions (index A): 0 = e0 (+), 1-3 = e1..e3 (-), 4-9 = V+ (+), 10-13 = V- (-) with 10-12 = s1..s3, 13 = s4."""
import sys, json
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rng = np.random.default_rng(20261106)
s1 = np.array([[0., 1.], [1., 0.]]); ep = np.array([[0., 1.], [-1., 0.]]); s3 = np.diag([1., -1.]); I2 = np.eye(2)
def kron(ms):
    r = np.array([[1.]])
    for m in ms: r = np.kron(r, m)
    return r
# reversed grading: slot k carries (I2)^k (x) X (x) (s3)^(6-k)
P = [kron([I2] * k + [s1] + [s3] * (6 - k)) for k in range(7)]      # square to +1
N = [kron([I2] * k + [ep] + [s3] * (6 - k)) for k in range(7)]      # square to -1
# permuted assignment of the 14 directions to the 14 slot generators
G0 = [None] * 14
G0[0] = P[3]                                   # e0
G0[1], G0[2], G0[3] = N[5], N[0], N[2]         # e1, e2, e3
for A, k in zip(range(4, 10), (0, 1, 2, 4, 5, 6)): G0[A] = P[k]   # V+
for A, k in zip(range(10, 14), (1, 3, 4, 6)): G0[A] = N[k]        # V-
eta = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float)
S = np.eye(128) + 0.3 * rng.normal(size=(128, 128)) / np.sqrt(128)  # well-conditioned GL(128)
Si = np.linalg.inv(S)
G = [S @ g @ Si for g in G0]
err = max(np.abs(G[a] @ G[b] + G[b] @ G[a] - 2 * eta[a] * (a == b) * np.eye(128)).max() for a in range(14) for b in range(14))
print(f'Clifford relations (14x14 anticommutators): max error {err:.1e}; cond(S) = {np.linalg.cond(S):.2f}')
out = {'clifford_err': float(err)}
def solve_C(sign):
    """C with Gamma_A^T C = sign * C Gamma_A for all A: common +1 eigenspace of commuting involutions."""
    X = rng.normal(size=(128, 128))
    for A in range(14):
        X = 0.5 * (X + sign * eta[A] * G[A].T @ X @ G[A])
    return X / np.abs(X).max()
Cm = solve_C(-1.0); Cp = solve_C(+1.0)
for nm, C, sg in (('C_-', Cm, -1.0), ('C_+', Cp, +1.0)):
    r = max(np.abs(G[A].T @ C - sg * C @ G[A]).max() for A in range(14))
    print(f'{nm}: residual {r:.1e}; C^T = {"+C" if np.allclose(C.T, C, atol=1e-9) else ("-C" if np.allclose(C.T, -C, atol=1e-9) else "?")}')
Gs = np.eye(128)
for g in G: Gs = Gs @ g
print('Gamma_* squares to +1:', np.allclose(Gs @ Gs, np.eye(128), atol=1e-8))
w, U = np.linalg.eig(Gs)
Bp = np.real(U[:, np.abs(w - 1) < 1e-6]); Bm = np.real(U[:, np.abs(w + 1) < 1e-6])
Bp = np.linalg.qr(Bp)[0]; Bm = np.linalg.qr(Bm)[0]
print('dim S+ =', Bp.shape[1], ', dim S- =', Bm.shape[1])
def restr(M, B): return B.T @ M @ B
def act(M, B): return np.linalg.lstsq(B, M @ B, rcond=None)[0]   # even operator restricted to span(B)
J = G[0] @ G[1] @ G[2] @ G[3]                 # plane volume element
Gm4 = G[10] @ G[11] @ G[12] @ G[13]           # V- volume element (Gamma_(4))
Gp6 = G[4] @ G[5] @ G[6] @ G[7] @ G[8] @ G[9] # V+ volume element
up = lambda a: eta[a] * G[a]                   # Gamma^a
plane, Vp, Vm = range(0, 4), range(4, 10), range(10, 14)
def blk(A):
    return 'P' if A in plane else ('+' if A in Vp else '-')
names = {'PP': 'Lorentz', '++': 'so(6)', '--': 'so(4)', '+-': 'boost', '+P': 'mixed P-V+', '-P': 'mixed P-V-'}
gens = [(A, B, names[''.join(sorted(blk(A) + blk(B)))]) for A in range(14) for B in range(A + 1, 14)]
def symstat(M, tol=1e-8):
    s = np.linalg.norm(M + M.T); a = np.linalg.norm(M - M.T); n = max(np.linalg.norm(M), 1e-300)
    return ('sym' if a < tol * n else ('anti' if s < tol * n else 'mixed')), a / 2, s / 2
# ---- 1. candidate kinetic structures K_X^a = C X Gamma^a on S+ and S-
struct = {'1': np.eye(128), 'J': J, 'G4': Gm4, 'J G4': J @ Gm4, 'G6': Gp6, 'J G6': J @ Gp6}
res = {}
print('\n1. Kinetic structures psi^T C X Gamma^a d_a psi (needs C X Gamma^a SYMMETRIC on the Weyl space):')
for Cn, C in (('C_-', Cm), ('C_+', Cp)):
    for Xn, X in struct.items():
        for Bn, B in (('S+', Bp), ('S-', Bm)):
            st = [symstat(restr(C @ X @ up(a), B))[0] for a in range(4)]
            K0 = restr(C @ X @ up(0), B)
            sig = None
            if st[0] == 'sym':
                ev = np.linalg.eigvalsh(0.5 * (K0 + K0.T)); sig = (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()))
            res[(Cn, Xn, Bn)] = (st, sig)
            print(f'   {Cn} {Xn:5s} on {Bn}: a=0..3 {st}; K^0 signature {sig}')
out['kinetic'] = {' '.join(k): v for k, v in res.items()}
# ---- 2. linear couplings per block for the frozen K^a = C_- J Gamma^a Gamma_(4) and for K'^a = C_- J Gamma^a
def couplings(Kfun, B):
    tab = {}
    for (A, Bb, nm) in gens:
        Sig = act(0.5 * G[A] @ G[Bb], B)
        for a in range(4):
            Nm = restr(Kfun(a), B) @ Sig
            st, an, sy = symstat(Nm)
            d = tab.setdefault(nm, [0, 0, 0.0])
            d[0] += 1; d[1] += (an > 1e-8 * max(1.0, np.linalg.norm(Nm))); d[2] = max(d[2], an)
    return tab
for lab, Kf in (('frozen K = C_- J G^a G4', lambda a: Cm @ J @ up(a) @ Gm4), ("K' = C_- J G^a (no majorant)", lambda a: Cm @ J @ up(a))):
    for Bn, B in (('S+', Bp), ('S-', Bm)):
        tab = couplings(Kf, B)
        print(f'\n2. {lab} on {Bn}: block: cases, coupled (antisym part != 0)')
        for nm in ('so(6)', 'so(4)', 'boost', 'Lorentz', 'mixed P-V+', 'mixed P-V-'):
            print(f'      {nm:11s}: {tab[nm][0]:3d} cases, {tab[nm][1]:3d} coupled')
        out[f'couplings {lab} {Bn}'] = tab
# relative strength: compact minimal (frozen K) vs boost via K' (axial structure), normalised like the author (Frobenius
# norm of the antisymmetric part)
B = Bp
comp = [np.linalg.norm(0.5 * (lambda N_: N_ - N_.T)(restr(Cm @ J @ up(a) @ Gm4, B) @ act(0.5 * G[A] @ G[Bb], B))) for (A, Bb, nm) in gens if nm == 'so(6)' for a in range(4)]
bst = [np.linalg.norm(0.5 * (lambda N_: N_ - N_.T)(restr(Cm @ J @ up(a), B) @ act(0.5 * G[A] @ G[Bb], B))) for (A, Bb, nm) in gens if nm == 'boost' for a in range(4)]
K0n = np.linalg.norm(restr(Cm @ J @ up(0) @ Gm4, B))
print(f'\n   norms (S+): compact minimal {min(comp):.4f}-{max(comp):.4f}; boost via C_- J G^a {min(bst):.4f}-{max(bst):.4f}; |K^0| = {K0n:.4f}')
out['norms'] = dict(compact=(min(comp), max(comp)), boost_axial=(min(bst), max(bst)), K0=K0n)
# ---- 3. parity under the frame part g_P = Gamma_e1 e2 e3 s1 s2 s3
gP = G[1] @ G[2] @ G[3] @ G[10] @ G[11] @ G[12]
FP = np.diag([1, -1, -1, -1] + [1] * 6 + [-1, -1, -1, 1]).astype(float)
gPi = np.linalg.inv(gP)
okv = all(np.allclose(gP @ G[A] @ gPi, sum(FP[Bb, A] * G[Bb] for Bb in range(14)), atol=1e-8) or
          np.allclose(gP @ G[A] @ gPi, -sum(FP[Bb, A] * G[Bb] for Bb in range(14)), atol=1e-8) for A in range(14))
sgn = np.array([1 if np.allclose(gP @ G[A] @ gPi, G[A], atol=1e-8) else -1 for A in range(14)])
print('\n3. g_P G_A g_P^-1 = (+-) G_A per direction:', sgn.tolist(), '(frame part of P, up to an overall sign:',
      bool(np.all(sgn * sgn[0] == np.diag(FP)) or np.all(-sgn * sgn[0] == np.diag(FP))), ')')
gPr = act(gP, Bp)
print('   g_P preserves S+ (span residual):', f'{np.linalg.norm(Bp @ gPr - gP @ Bp) / np.linalg.norm(gP @ Bp):.1e}')
par = {}
for Xn, X in struct.items():
    vals = []
    for a in range(4):
        K = restr(Cm @ X @ up(a), Bp)
        T = gPr.T @ K @ gPr
        Pa = FP[a, a]
        vals.append('even' if np.allclose(T, Pa * K, atol=1e-7 * np.abs(K).max()) else ('odd' if np.allclose(T, -Pa * K, atol=1e-7 * np.abs(K).max()) else 'neither'))
    par[Xn] = vals
    print(f'   C_- {Xn:5s} Gamma^a: g_P^T K g_P = (+/-) P_a K  ->  {vals}')
out['parity'] = par
# boost adjoint signs r_b and the axial term's parity directly: N^a_b = C_- J Gamma^a Sigma_b
axial_par = set()
for A in Vp:
    for Bb in Vm:
        Sb = 0.5 * G[A] @ G[Bb]
        rb = 1.0 if np.allclose(gP @ Sb @ gPi, Sb, atol=1e-8) else -1.0
        for a in range(4):
            Nm = restr(Cm @ J @ up(a) @ Sb, Bp)
            T = gPr.T @ Nm @ gPr
            Pa = FP[a, a]
            if np.allclose(T, Pa * rb * Nm, atol=1e-7 * np.abs(Nm).max()): axial_par.add('even')
            elif np.allclose(T, -Pa * rb * Nm, atol=1e-7 * np.abs(Nm).max()): axial_par.add('odd')
            else: axial_par.add('neither')
print('   axial term C_- J Gamma^a Sigma_b (boost field transforming with P_a r_b):', sorted(axial_par))
out['axial_parity'] = sorted(axial_par)
# 3b. every boost-current structure C_- X Gamma^a Sigma_b, X in {1, J, G4, J G4} (complete on S+, G6 ~ J G4 there):
#     does it survive the Grassmann antisymmetrisation, and what is its parity?
print('   boost-current structures psi^T C_- X Gamma^a Sigma_b psi u^b_a on S+ (complete set at dimension 4):')
for Xn in ('1', 'J', 'G4', 'J G4'):
    X = struct[Xn]; nz = 0; pr = set()
    for A in Vp:
        for Bb in Vm:
            Sb = 0.5 * G[A] @ G[Bb]
            rb = 1.0 if np.allclose(gP @ Sb @ gPi, Sb, atol=1e-8) else -1.0
            for a in range(4):
                Nm = restr(Cm @ X @ up(a) @ Sb, Bp); An = 0.5 * (Nm - Nm.T)
                if np.linalg.norm(An) > 1e-8 * max(1.0, np.linalg.norm(Nm)): nz += 1
                T = gPr.T @ Nm @ gPr; Pa = FP[a, a]; sc = np.abs(Nm).max()
                pr.add('even' if np.allclose(T, Pa * rb * Nm, atol=1e-7 * sc) else ('odd' if np.allclose(T, -Pa * rb * Nm, atol=1e-7 * sc) else 'neither'))
    print(f'      X = {Xn:5s}: couples in {nz:2d}/96 cases; parity {sorted(pr)}')
    out[f'boost_current_{Xn}'] = (nz, sorted(pr))
# ---- 4. gauge invariance of the axial term (finite transformation) and invariance of C_-
def Sigma(X):
    """spinor image of X in so(7,7) (X^A_B acting on vectors): Sigma(X) = (1/4) X_AB Gamma^A Gamma^B"""
    XL = np.diag(eta) @ X
    return 0.25 * sum(XL[A, Bb] * up(A) @ up(Bb) for A in range(14) for Bb in range(14))
def gen(A, Bb):
    X = np.zeros((14, 14)); X[A, Bb] = 1.0; X[Bb, A] = -eta[A] * eta[Bb]; return X
X1 = gen(4, 10); v = rng.normal(size=14)
lhs = Sigma(X1) @ sum(v[A] * G[A] for A in range(14)) - sum(v[A] * G[A] for A in range(14)) @ Sigma(X1)
rhs = sum((X1 @ v)[A] * G[A] for A in range(14))
print('\n4. convention check [Sigma(X), Gamma(v)] = Gamma(X v):', np.allclose(lhs, rhs, atol=1e-8))
from scipy.linalg import expm
eps = sum(rng.normal() * 0.3 * gen(A, Bb) for A in range(14) for Bb in range(A + 1, 14))
Lam = expm(eps); Ssp = expm(Sigma(eps))
print('   S Gamma(v) S^-1 = Gamma(Lam v):', np.allclose(Ssp @ sum(v[A] * G[A] for A in range(14)) @ np.linalg.inv(Ssp),
                                                   sum((Lam @ v)[A] * G[A] for A in range(14)), atol=1e-6))
print('   S^T C_- S = C_- :', np.allclose(Ssp.T @ Cm @ Ssp, Cm, atol=1e-6 * np.abs(Cm).max()))
E = np.eye(14)
th0 = np.diag([0.] * 4 + [1.] * 6 + [-1.] * 4)
u = sum(rng.normal() * gen(A, Bb) for A in Vp for Bb in Vm) + 0.2 * sum(rng.normal() * gen(A, Bb) for A in range(14) for Bb in range(A + 1, 14))
def Gam(vv): return sum(vv[A] * G[A] for A in range(14))
def Naxial(frame, uu, a):
    Jf = Gam(frame[:, 0]) @ Gam(frame[:, 1]) @ Gam(frame[:, 2]) @ Gam(frame[:, 3])
    eup = eta[a] * frame[:, a]
    return Cm @ Jf @ Gam(eup) @ Sigma(uu)
frame0 = E[:, :4]
dev = max(np.abs(Ssp.T @ Naxial(Lam @ frame0, Lam @ u @ np.linalg.inv(Lam), a) @ Ssp - Naxial(frame0, u, a)).max() /
          np.abs(Naxial(frame0, u, a)).max() for a in range(4))
print(f'   axial term: S^T N(Lam e, Lam u Lam^-1) S = N(e, u): max rel. deviation {dev:.1e} (gauge invariant)')
out['axial_gauge_dev'] = float(dev)
# (D theta) theta in unitary gauge: [w, theta0] theta0 = 2 w on boosts, 0 on compact
wb = gen(5, 11); wc = gen(5, 6)
print('   [w,theta0]theta0: boost -> 2w:', np.allclose((wb @ th0 - th0 @ wb) @ th0, 2 * wb), '; compact -> 0:',
      np.allclose((wc @ th0 - th0 @ wc) @ th0, 0))
# ---- 5. field redefinition psi -> exp(c Gamma_(4)) psi relates the K' kinetic term and the axial term
c = 0.37
Uc = np.cosh(c) * np.eye(128) + np.sinh(c) * Gm4
print('\n5. Gamma_(4)^2 = +1:', np.allclose(Gm4 @ Gm4, np.eye(128), atol=1e-8))
for a in (0, 2):
    K = restr(Cm @ J @ up(a) @ Gm4, Bp); Kp = restr(Cm @ J @ up(a), Bp)
    T = restr(Uc.T @ Cm @ J @ up(a) @ Gm4 @ Uc, Bp)
    coef = np.linalg.lstsq(np.stack([K.ravel(), Kp.ravel()], 1), T.ravel(), rcond=None)
    resid = np.linalg.norm(np.stack([K.ravel(), Kp.ravel()], 1) @ coef[0] - T.ravel()) / np.linalg.norm(T)
    print(f'   a={a}: U^T K U = {coef[0][0]:+.5f} K {coef[0][1]:+.5f} K\'  (cosh2c = {np.cosh(2*c):.5f}, sinh2c = {np.sinh(2*c):.5f}); residual {resid:.1e}')
    # derivative piece: U^T K^a (D_a U) with D_a U = [Sigma(w_b), U] for a boost w_b
    Sb = 0.5 * G[5] @ G[11]
    D = Sb @ Uc - Uc @ Sb
    Tn = restr(Uc.T @ Cm @ J @ up(a) @ Gm4 @ D, Bp); Tn = 0.5 * (Tn - Tn.T)
    Ax = restr(Cm @ J @ up(a) @ Sb, Bp); Ax = 0.5 * (Ax - Ax.T)
    co = (Tn.ravel() @ Ax.ravel()) / (Ax.ravel() @ Ax.ravel())
    print(f'        non-derivative boost piece generated: {co:+.5f} x (axial structure C_- J G^a Sigma_b); residual '
          f'{np.linalg.norm(Tn - co * Ax) / max(np.linalg.norm(Tn), 1e-300):.1e}')
json.dump(out, open(__file__.replace('.py', '_output.json'), 'w'), indent=1, default=str)
print('\ndone')
