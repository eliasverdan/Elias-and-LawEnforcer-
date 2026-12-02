"""P2 T3 (flow): RG-improved one-loop running of the Majorana-induced bidoublet masses (up vs down) on the
80-field linear arena (H in Sym^2(C^8) + complex colour-singlet bidoublet), spectral boundary values.
Records split(t) = (1/2)[lambda_{BuBuHH} - lambda_{BdBdHH}] w^2 and the sphere-free diagnostics.
Writes only to this scratch directory."""
import sys, json, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from p2_common import *
OUT = {}
def show(k, v):
    OUT[k] = v; print(k, '=', v, flush=True)
    (HERE/'p2_t3_run.json').write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
rng = np.random.default_rng(3)
e = np.zeros(8); e[2*3+0] = 1.0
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
g = np.array([g0, g0, g0]); state = (lam2, Y2, g); t = 0.0; DT = 0.25; TEND = float(sys.argv[1]) if len(sys.argv) > 1 else -4.25
traj = []
def rhs(lam, Y, g):
    dl, dY, dg = eng2.beta(lam, Y, g); return dl/PI16, dY/PI16, dg/PI16
while True:
    lam, Y, gg = state; M = Bmass(lam)
    u = float(np.mean(np.linalg.eigvalsh(M[np.ix_(upI, upI)]))); d = float(np.mean(np.linalg.eigvalsh(M[np.ix_(dnI, dnI)])))
    c, _ = cone_fit(lam[:76, :76, :76, :76]) if False else (None, None)
    rec = dict(t=t, up=u, down=d, split=u-d, cross=float(np.max(np.abs(M[np.ix_(upI, dnI)]))), g=[float(x) for x in gg])
    traj.append(rec); print('STEP', json.dumps(rec), flush=True)
    (HERE/'p2_t3_run_traj.json').write_text(json.dumps(traj, indent=1), encoding='utf-8')
    if t <= TEND + 1e-9: break
    h = -DT; s0 = state
    k1 = rhs(*s0); k2 = rhs(*[x + h/2*k for x, k in zip(s0, k1)]); k3 = rhs(*[x + h/2*k for x, k in zip(s0, k2)]); k4 = rhs(*[x + h*k for x, k in zip(s0, k3)])
    state = tuple(x + h*(a + 2*b + 2*c_ + dd)/6 for x, a, b, c_, dd in zip(s0, k1, k2, k3, k4)); del k1, k2, k3, k4
    t += h
print('DONE', flush=True)
