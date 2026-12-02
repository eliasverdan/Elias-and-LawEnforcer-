"""P2 T3: sequential doublet-splitting analysis at the nu_R Majorana vacuum.
Part A (exact tree, all-left Weyl basis M_F = [[0,B],[B^T,N]]): B in the full (1+15,2,2) Dirac block (128 real),
  N = w e e^T at the nu_R slot. Quadratic form of Tr(M^dag M)^2 in B; up/down columns; PQ; Weyl monotonicity;
  structure of the light space; tree EW quartic on the light bidoublet; the Li-regime alternative.
Part B (one loop): the Stage D engine with the quaternionic phi replaced by a COMPLEX colour-singlet bidoublet
  (8 real); one-loop beta of the Majorana-induced bidoublet mass matrix, by piece, up vs down.
Writes only to this scratch directory."""
import sys, json, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from p2_common import *
OUT = {}
def show(k, v):
    OUT[k] = v; print(k, '=', v, flush=True)
    (HERE/'p2_t3_ew.json').write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
rng = np.random.default_rng(3)
# ---------------- Part A ----------------
Scol = [np.eye(4)/2] + [np.sqrt(2)*T for T in su(4)]            # orthonormal: tr S_k S_l = delta
E2 = [E(2, a, b) for a in range(2) for b in range(2)]
basis = []   # (matrix, colour k, alpha, a, re/im)
for k, S in enumerate(Scol):
    for idx, Ek in enumerate(E2):
        al, a = idx//2, idx % 2
        for ph, tag in ((1, 're'), (1j, 'im')):
            basis.append((ph*np.kron(S, Ek), k, al, a, tag))
nB = len(basis)
def Bof(x): return sum(xi*b[0] for xi, b in zip(x, basis))
def MF(B, N):
    M = np.zeros((16, 16), complex); M[:8, 8:] = B; M[8:, :8] = B.T; M[8:, 8:] = N; return M
def V4(B, N):
    M = MF(B, N); A = M.conj().T@M; return float(np.real(np.trace(A@A)))
def V2(B, N):
    M = MF(B, N); return float(np.real(np.trace(M.conj().T@M)))
w = 1.0; e = np.zeros(8); e[2*3+0] = 1.0; N0 = w*np.outer(e, e).astype(complex)
def Qform(B, N): return float(np.real(2*np.trace(B.conj().T@B@N.conj().T@N) + 2*np.trace(B.conj()@N@N.conj().T@B.T)))
# check the analytic quadratic term against the exact polynomial
errs = []
for _ in range(5):
    Bx = Bof(rng.normal(size=nB)); eps = 1e-3
    fd = (V4(eps*Bx, N0) + V4(-eps*Bx, N0) - 2*V4(0*Bx, N0))/(2*eps**2)
    errs.append(abs(fd - Qform(Bx, N0))/max(1, abs(fd)))
show('A0 CHECK analytic quadratic term of Tr(M^dag M)^2 vs finite difference (max rel err)', max(errs))
Q = np.zeros((nB, nB))
for i in range(nB):
    for j in range(i, nB):
        v = (Qform(basis[i][0] + basis[j][0], N0) - Qform(basis[i][0] - basis[j][0], N0))/4
        Q[i, j] = Q[j, i] = v
up = [i for i, b in enumerate(basis) if b[3] == 0]; dn = [i for i, b in enumerate(basis) if b[3] == 1]
show('A1 up-down cross block of the Majorana-induced mass form (max |.|)', float(np.max(np.abs(Q[np.ix_(up, dn)]))))
show('A1 down-down block (max |.|)', float(np.max(np.abs(Q[np.ix_(dn, dn)]))))
evu = np.linalg.eigvalsh(Q[np.ix_(up, up)])
show('A1 up-up block eigenvalues (distinct, multiplicity)', sorted({round(float(v), 8): int(np.sum(np.abs(evu - v) < 1e-8)) for v in evu}.items()))
# PQ invariance of the full tree functional (B -> e^{i a} B)
pq = max(abs(V4(np.exp(0.7j)*Bof(x), N0) - V4(Bof(x), N0)) + abs(V2(np.exp(0.7j)*Bof(x), N0) - V2(Bof(x), N0)) for x in [rng.normal(size=nB) for _ in range(5)])
show('A2 PQ U(1) (B -> e^{ia}B) invariance of Tr D^2, Tr D^4 at the Majorana vacuum (max residual)', pq)
# universal mass: tr(B^dag B) = sum x^2 (orthonormal basis) -> M^2 = m^2 1 + c4 Q ; Weyl: lambda_min(up) >= lambda_min(down)
G = np.array([[np.real(np.trace(bi[0].conj().T@bj[0])) for bj in basis] for bi in basis])
show('A2 CHECK tr(B^dag B) is the identity form in these coordinates', float(np.max(np.abs(G - np.eye(nB)))))
# null space of the up block: which fermions do the massless up-type states couple to?
Qu = Q[np.ix_(up, up)]; ev, vecs = np.linalg.eigh(Qu); null = vecs[:, np.abs(ev) < 1e-9]
def couplings(xvec_up):
    x = np.zeros(nB); x[up] = xvec_up; B = Bof(x)
    return dict(top=abs(B[2*0+0, 2*0+0]), nu_Dirac=abs(B[2*3+0, 2*3+0]), leptoquark_Lq_Rl=abs(B[2*0+0, 2*3+0]), leptoquark_Ll_Rq=abs(B[2*3+0, 2*0+0]))
# project the colour-universal-quark direction S = diag(1,1,1,0) x E_00 (top-type) onto the null space
x_top = np.zeros(nB)
Sq = np.diag([1, 1, 1, 0]).astype(complex)/np.sqrt(3); Bt = np.kron(Sq, E2[0])
for i, b in enumerate(basis): x_top[i] = np.real(np.trace(b[0].conj().T@Bt))
xt_up = x_top[up]; frac = float(np.linalg.norm(null.T@xt_up)**2/np.linalg.norm(xt_up)**2)
show('A3 up-type null space dim (real) / up-block dim', [int(null.shape[1]), len(up)])
show('A3 fraction of the quark-universal up direction diag(1,1,1,0)xE_uu in the massless up space', frac)
show('A3 its couplings (|B| entries): top, nu Dirac, leptoquark entries', couplings(null@(null.T@xt_up)))
x_col1 = np.zeros(nB); B1 = np.kron(np.eye(4)/2, E2[0])
for i, b in enumerate(basis): x_col1[i] = np.real(np.trace(b[0].conj().T@B1))
show('A3 colour-universal (10) up direction I4 x E_uu: Majorana-induced mass (Q value) and fraction massless',
     [Qform(B1, N0), float(np.linalg.norm(null.T@x_col1[up])**2/np.linalg.norm(x_col1[up])**2)])
# ---- tree EW quartic on neutral bidoublet directions, fixed norm, for S = I/2 (10) and S = quark-universal ----
def neutral_B(S, ku, kd): return np.kron(S, np.array([[ku, 0], [0, kd]], complex))
rowsE = []
for S, name in ((np.eye(4)/2, 'I4/2 (1,2,2)'), (Sq, 'quark diag(1,1,1,0)/sqrt3')):
    vals = []
    for th in np.linspace(0, np.pi/2, 7):
        B = neutral_B(S, np.cos(th), np.sin(th)); vals.append(round(V4(B, 0*N0), 6))
    rowsE.append(dict(S=name, theta_from_up_to_down=[round(float(x), 4) for x in np.linspace(0, np.pi/2, 7)], TrD4_B_only=vals))
show('A4 tree Tr D^4 on neutral (k_u, k_d) = (cos th, sin th) at fixed norm (minimum = preferred)', rowsE)
# ---- Li regime alternative: V = -c1 Tr(M^dag M)^2 + c2 (Tr M^dag M)^2 ----
c1, c2 = 1.0, 1.5
def VLi(B, N): return -c1*V4(B, N) + c2*V2(B, N)**2
QLi_up = -c1*evu + 2*c2*V2(0*N0, N0)*2 if False else None
# quadratic forms at the Majorana vacuum: up vs down
xs_up = np.zeros(nB); xs_up[[i for i in up if basis[i][1] == 0 and basis[i][2] == 0 and basis[i][4] == 're']] = 1
xs_dn = np.zeros(nB); xs_dn[[i for i in dn if basis[i][1] == 0 and basis[i][2] == 1 and basis[i][4] == 're']] = 1
def quad(Vf, x, N, eps=1e-3):
    B = Bof(x); return (Vf(eps*B, N) + Vf(-eps*B, N) - 2*Vf(0*B, N))/(2*eps**2)/float(x@x)
show('A5 Li regime (-Tr D^4 + 1.5 (Tr D^2)^2): quadratic coefficient of the colour-singlet up vs down neutral direction',
     [quad(VLi, xs_up, N0), quad(VLi, xs_dn, N0)])
show('A5 spectral (+Tr D^4): same two numbers', [quad(V4, xs_up, N0), quad(V4, xs_dn, N0)])
vals = []
for th in np.linspace(0, np.pi/2, 7):
    B = neutral_B(np.eye(4)/2, np.cos(th), np.sin(th)); vals.append(round(VLi(B, 0*N0), 6))
show('A5 Li regime EW quartic on neutral (cos th, sin th) at fixed norm', vals)

# ---------------- Part B: one-loop, complex colour-singlet bidoublet ----------------
Cb = [E(2, a, b)*ph for a in range(2) for b in range(2) for ph in (1, 1j)]      # 8 real directions, tr(Cb_A^dag Cb_B) = delta
nS2 = 80
def theta2(dH, dPhi):
    th = np.zeros((nS2, nS2))
    for Bi in range(72):
        d_ = dH(Hbasis[Bi])
        for A in range(72): th[A, Bi] = 2*np.real(np.trace(Hbasis[A].conj().T@d_))
    for Bi in range(8):
        d_ = dPhi(Cb[Bi])
        for A in range(8): th[72+A, 72+Bi] = np.real(np.trace(Cb[A].conj().T@d_))
    return th
th2 = []; tf2 = []; gr2 = []
for T in T4:
    tau = anti(T); tE = np.kron(tau, I2)
    th2.append(theta2(lambda H, tE=tE: tE@H + H@tE.T, lambda P: np.zeros((2, 2)))); tf2.append(blockdiag(np.kron(tau, I2), np.kron(np.conj(tau), I2))); gr2.append(0)
for T in T2:
    tau = anti(T)
    th2.append(theta2(lambda H: np.zeros((8, 8)), lambda P, tau=tau: tau@P)); tf2.append(blockdiag(np.kron(I4, tau), np.zeros((8, 8)))); gr2.append(1)
for T in T2:
    tau = anti(T); tE = np.kron(I4, tau)
    th2.append(theta2(lambda H, tE=tE: tE@H + H@tE.T, lambda P, tau=tau: -P@tau)); tf2.append(blockdiag(np.zeros((8, 8)), np.kron(I4, np.conj(tau)))); gr2.append(2)
th2 = np.array(th2)
def build_Y2(yD, yM, conj_phi):
    Y = np.zeros((nS2, 16, 16), complex)
    for A in range(nS2):
        M = np.zeros((16, 16), complex)
        if A < 72: M[8:, 8:] = yM*Hbasis[A]
        else:
            C_ = Cb[A-72]; C_ = np.conj(C_) if conj_phi else C_
            BA = yD*np.kron(I4, C_)/np.sqrt(2); M[:8, 8:] = BA; M[8:, :8] = BA.T
        Y[A] = M
    return Y
G0SQ = 0.28; g0 = np.sqrt(G0SQ); yD0 = g0/np.sqrt(2); yM0 = np.sqrt(8)*g0
choice = None
for cp in (False, True):
    if invariance_residual(build_Y2(yD0, yM0, cp), th2, tf2, rng) < 1e-9: choice = cp
show('B0 complex-bidoublet Yukawa gauge-invariant convention conj_phi', choice)
Y2 = build_Y2(yD0, yM0, choice)
eng2 = Engine(th2, tf2, gr2, 3, 3, [4, 2, 2])
lam2 = Engine.three_channels(eng2.fermion_tensor(Y2))/G0SQ
# PQ check of the tree tensor: phi -> e^{ia} phi is the rotation J on the 8 bidoublet coordinates
Jpq = np.zeros((nS2, nS2))
for Bi in range(8):
    d_ = 1j*Cb[Bi]
    for A in range(8): Jpq[72+A, 72+Bi] = np.real(np.trace(Cb[A].conj().T@d_))
Lr = lam2.reshape(nS2*nS2, nS2*nS2); pqres = 0.0
for _ in range(5):
    q = rng.normal(size=nS2); grad = (Lr@np.kron(q, q)).reshape(nS2, nS2)@q; pqres = max(pqres, abs(float((Jpq@q)@grad)))
show('B1 PQ invariance of the complex-bidoublet tree quartic (max |dV|)', pqres)
qH = np.zeros(nS2); qH[:72] = q_of_H(np.outer(e, e))[:72]          # nu_R vev direction, unit-ish
def Bmass(T):     # (1/2) T_{BB'HH} qH qH, restricted to the 8 bidoublet coordinates
    M = np.einsum('abcd,c,d->ab', T[72:, 72:, :, :], qH, qH)/2; return M
up2 = [72 - 72 + i for i in range(8) if (i//2) % 2 == 0]   # Cb index = (a,b,ph): E(2,a,b); column b: i//2 = 2a+b -> b = (i//2)%2
upI = [i for i in range(8) if ((i//2) % 2) == 0]; dnI = [i for i in range(8) if ((i//2) % 2) == 1]
def updown(M):
    return dict(up_eigs=[round(float(v), 6) for v in np.linalg.eigvalsh(M[np.ix_(upI, upI)])],
                down_eigs=[round(float(v), 6) for v in np.linalg.eigvalsh(M[np.ix_(dnI, dnI)])],
                cross_max=round(float(np.max(np.abs(M[np.ix_(upI, dnI)]))), 8))
show('B2 tree Majorana-induced bidoublet mass matrix (up column = R index b=0)', updown(Bmass(lam2)))
g = np.array([g0, g0, g0])
t0 = time.time(); pcs, _, _ = eng2.beta(lam2, Y2, g, pieces=True); show('B3 beta seconds', round(time.time()-t0, 1))
for k, T in pcs.items():
    show('B3 16pi^2 d/dt of the Majorana-induced bidoublet mass matrix, piece %s' % k, updown(Bmass(T)))
show('B3 total', updown(Bmass(sum(pcs.values()))))
print('DONE', flush=True)
