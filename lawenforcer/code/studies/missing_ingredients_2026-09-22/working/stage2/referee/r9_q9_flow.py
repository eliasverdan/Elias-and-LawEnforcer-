"""P4 referee r9: RG-improved (RK4) one-loop flow of Q9 from Lambda to m_R. Built on r8 (same arena, same checks).
Original r8 docstring follows. First step of the named next calculation for M1b / Q9.
One-loop boundary rates (at Lambda) of the Q9 potential V = kappa_s * ( -c1 Tr D^4 + c2 (Tr D^2)^2 ) on P2's 80-field arena
(72 H + complex colour-singlet bidoublet), using P2's guarded copy of the corpus Stage D engine (p2_common.Engine; import-safe).
Questions: (i) does the Li sign (eta > 0 on the cone) erode or grow at Lambda; (ii) does the up-lighter-than-down portal split
survive (sign of d(down - up)/dt); (iii) does the double trace (boundedness) run towards zero?
CONSISTENCY CHECK first: c1 = -1, c2 = 0 must reproduce the spectral tensor (cone fit g^2 (8,-32,32) and P2's portal (0.56, 0)).
Writes only to this folder."""
import sys, pathlib, time, json
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from p2_common import *   # engine, Hbasis, su, blockdiag, cone fit (76-field version) ...
# ---- 80-field arena (copied from P2 p2_t3_ew.py Part B, unchanged) ----
Cb = [E(2, a, b)*ph for a in range(2) for b in range(2) for ph in (1, 1j)]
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
rng = np.random.default_rng(3)
choice = [cp for cp in (False, True) if invariance_residual(build_Y2(yD0, yM0, cp), th2, tf2, rng) < 1e-9][0]
Y2 = build_Y2(yD0, yM0, choice)
eng2 = Engine(th2, tf2, gr2, 3, 3, [4, 2, 2])
lam_spec = Engine.three_channels(eng2.fermion_tensor(Y2))/G0SQ          # P2's spectral tree tensor (Tr D^4-type)
# normalisation: V_spec(q) = lam q^4/24 = kappa_s * Tr (M(q)^dag M(q))^2, with M(q) = sum q_A Y_A (16x16)
def Mq(q): return np.tensordot(q, Y2, axes=(0, 0))
def V_of(lam, q): qq = np.kron(q, q); return float(qq@(lam.reshape(nS2*nS2, nS2*nS2)@qq))/24
qs = [rng.normal(size=nS2) for _ in range(3)]
ks = [V_of(lam_spec, q)/np.real(np.trace(np.linalg.matrix_power(Mq(q).conj().T@Mq(q), 2))) for q in qs]
print("normalisation kappa_s = V_spec / Tr(M^dag M)^2 at 3 random points:", np.round(ks, 10))
kappa_s = ks[0]
# double-trace tensor: Tr(M^dag M) = q.Q.q
Qm = np.real(np.einsum('aij,bij->ab', np.conj(Y2), Y2)); Qm = (Qm + Qm.T)/2
lam_dt = 8*(np.einsum('ab,cd->abcd', Qm, Qm) + np.einsum('ac,bd->abcd', Qm, Qm) + np.einsum('ad,bc->abcd', Qm, Qm))
print("CHECK double-trace tensor: V_dt / (Tr M^dag M)^2 =", round(V_of(lam_dt, qs[0])/np.real(np.trace(Mq(qs[0]).conj().T@Mq(qs[0])))**2, 10), "(expect 1)")
# cone fit on the 80-field space (H-part only): use P2's 76-field helpers by embedding
def cone_q80(x, yv):
    q = np.zeros(nS2); q[:72] = cone_coords(x, yv)[:72]; return q
def cone_fit80(lam):
    return cone_fit_values(np.array([V_of(lam, cone_q80(x, yv)) for x, yv in pts]))
e = np.zeros(8); e[2*3+0] = 1.0
qH = np.zeros(nS2); qH[:72] = q_of_H(np.outer(e, e))[:72]
upI = [i for i in range(8) if ((i//2) % 2) == 0]; dnI = [i for i in range(8) if ((i//2) % 2) == 1]
def Bmass(T):
    return np.einsum('abcd,c,d->ab', T[72:, 72:, :, :], qH, qH)/2
def updown(M):
    return (float(np.mean(np.linalg.eigvalsh(M[np.ix_(upI, upI)]))), float(np.mean(np.linalg.eigvalsh(M[np.ix_(dnI, dnI)]))),
            float(np.max(np.abs(M[np.ix_(upI, dnI)]))))
c, r = cone_fit80(lam_spec)
print("CHECK spectral tensor: cone fit / g^2 =", np.round(c/G0SQ, 6), "(P2: 8,-32,32); portal (up, down, cross) =", np.round(updown(Bmass(lam_spec)), 6), "(P2: 0.56, 0, 0)")

c2r = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
c1 = 1.0
lamQ = -c1*lam_spec + c2r*c1*kappa_s*lam_dt
w8 = np.zeros(8); w8[2*3+0] = 1.0
q_rank1 = np.zeros(nS2); q_rank1[:72] = q_of_H(np.outer(w8, w8))[:72]
q_spread = np.zeros(nS2); q_spread[:72] = q_of_H(np.eye(8)/np.sqrt(8))[:72]
def diag(lam):
    cf, _ = cone_fit80(lam); dd = np.linspace(0, 0.25, 251); vals = cf[0] + cf[1]*dd + cf[2]*dd**2
    u, d, x = updown(Bmass(lam))
    return dict(cone=[float(v) for v in cf], cone_min_over_delta=float(vals.min()), cone_argmin_delta=float(dd[np.argmin(vals)]),
                lin_rank1=V_of(lam, q_rank1), lin_spread=V_of(lam, q_spread), up=u, down=d, split_down_minus_up=d - u, cross=x)
g = np.array([g0, g0, g0]); state = (lamQ, Y2, g); t = 0.0; DT = 0.25; TEND = -4.0; traj = []
def rhs(lam, Y, gg):
    dl, dY, dg = eng2.beta(lam, Y, gg); return dl/PI16, dY/PI16, dg/PI16
while True:
    rec = dict(t=t, g=[float(x) for x in state[2]], **diag(state[0])); traj.append(rec)
    print('STEP', json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in rec.items()}), flush=True)
    (HERE/('r9_q9_flow_c2r_%.2f.json' % c2r)).write_text(json.dumps(traj, indent=1), encoding='utf-8')
    if t <= TEND + 1e-9: break
    h = -DT; s0 = state
    k1 = rhs(*s0); k2 = rhs(*[x + h/2*k for x, k in zip(s0, k1)]); k3 = rhs(*[x + h/2*k for x, k in zip(s0, k2)]); k4 = rhs(*[x + h*k for x, k in zip(s0, k3)])
    state = tuple(x + h*(a + 2*b + 2*c_ + dd)/6 for x, a, b, c_, dd in zip(s0, k1, k2, k3, k4)); del k1, k2, k3, k4
    t += h
print('DONE', flush=True)
