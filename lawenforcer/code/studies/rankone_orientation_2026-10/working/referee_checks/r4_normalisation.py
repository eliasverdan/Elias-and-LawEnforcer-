"""Referee check r4: the Dirac-Yukawa normalisation of P2's complex-bidoublet engine (NOTE sec. 0 'A normalisation finding').

 (a) The record's canonical phi: kinetic Z tr|d phi|^2, Z = 2 f0/pi^2 = 1/g^2 (g^2 = pi^2/(2 f0), RS l.1690); in P2's
     coordinates (1/2)(dp)^2, phi_P2 = sum p_A Cb_A with tr(Cb^dag Cb) = 1, this is phi_mass = (g/sqrt2) phi_P2.
     The H side: H_P2 = sum q_A Hbasis_A has tr|dH_P2|^2 = (1/2)(dq)^2, and b tr|dH|^2 = tr|dH_P2|^2 gives H_mass = y_M H_P2.
 (b) P2's 80-field fermion mass matrix (built here from P2's formula in p2_t3_run.py l.37-46; Hbasis and q_of_H imported
     read-only from stage2/p2_common.py): which yD makes spec(M_F M_F^dag) x2 = spec(D_E^2) of the record's operator
     (referee's own D_E, r0_ps), scanning yD continuously?
 (c) The engine's tree quartic, three_channels(fermion_tensor(Y))/g^2 (P2's Engine, imported), equals
     tr[(M_F^dag M_F)^2]/(8 g^2) = Tr D_E^4/(16 g^2) = (f0/8pi^2) Tr D_E^4: checked on the 76-field model (smaller tensor).
 (d) The tree up/down phi mass^2 at P2's qH = q_of_H(e e^T) for yD = g/sqrt2 (P2) and yD = g (record), at P2's g^2 = 0.28,
     against the record's sigma = w^2/2 with w the Takagi value of H_mass at qH; and M11's arithmetic.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, pathlib
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
STAGE2 = pathlib.Path(str(_REPO / "code/studies/missing_ingredients_2026-09-22/working/stage2"))
import numpy as np
import r0_ps as R
sys.path.insert(0, str(STAGE2))
import p2_common as P2          # read-only: import-safe module (no flow, no writes)

def say(*a): print(*a, flush=True)
rng = np.random.default_rng(2718)

# ---------------- (a) normalisations ----------------
f0 = 1.3; g2 = np.pi**2/(2*f0); g = np.sqrt(g2); Z = 2*f0/np.pi**2; b = f0/(4*np.pi**2)
say(f'(a) f0 = {f0}: Z = {Z:.10f}, 1/g^2 = {1/g2:.10f}; b = {b:.10f}, 1/(8g^2) = {1/(8*g2):.10f}; y_M^2 = 1/b = {1/b:.6f} = 8 g^2 = {8*g2:.6f}')
nb = np.array([np.real(np.trace(A.conj().T@A)) for A in P2.Hbasis])
say(f'    P2 Hbasis: tr(Hb^dag Hb) in {set(np.round(nb, 12))} -> tr|dH_P2|^2 = (1/2) sum (dq)^2')
Cb = [P2.E(2, a, bb)*ph for a in range(2) for bb in range(2) for ph in (1, 1j)]
say(f'    phi_mass = c phi_P2 with Z c^2 = 1/2: c = {1/np.sqrt(2*Z):.10f} = g/sqrt2 = {g/np.sqrt(2):.10f}')

# ---------------- (b) which yD reproduces D_E? ----------------
def p2_MF(qH, p, yD, yM, conj_phi):
    """P2 p2_t3_run.py build_Y2 formula, contracted: M_F = sum_A q_A Y^A (16 x 16 Weyl mass matrix)."""
    M = np.zeros((16, 16), complex)
    Hc = sum(qH[A]*P2.Hbasis[A] for A in range(72)); M[8:, 8:] = yM*Hc
    Ph = sum(p[A]*(np.conj(Cb[A]) if conj_phi else Cb[A]) for A in range(8))
    BA = yD*np.kron(np.eye(4), Ph)/np.sqrt(2); M[:8, 8:] = BA; M[8:, :8] = BA.T
    return M, Hc, sum(p[A]*Cb[A] for A in range(8))
def to_mine(H_p2):
    """P2's C^8 index 2I + a  ->  referee's 4a + I"""
    Hm = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for bb in range(2):
                    Hm[R.k8(I, a), R.k8(J, bb)] = H_p2[2*I + a, 2*J + bb]
    return Hm
yM = np.sqrt(8*g2)
pts = [(rng.normal(size=72), rng.normal(size=8)) for _ in range(5)]
def mismatch(yD, conj_phi, conj_map):
    worst = 0.0
    for qH, p in pts:
        MF, Hc, Phi = p2_MF(qH, p, yD, yM, conj_phi)
        sv2 = np.sort(np.concatenate([np.linalg.eigvalsh(MF@MF.conj().T)]*2))
        phm = (g/np.sqrt(2))*(np.conj(Phi) if conj_map else Phi)
        D = R.D_E(phm, to_mine(yM*Hc)); sp = np.sort(np.linalg.eigvalsh(D@D))
        worst = max(worst, float(np.max(np.abs(sp - sv2))/np.max(sv2)))
    return worst
for cp in (False, True):
    for cm in (False, True):
        ys = np.linspace(0.3*g, 1.5*g, 241)
        mm = np.array([mismatch(y, cp, cm) for y in ys])
        k = int(np.argmin(mm))
        # refine
        lo, hi = ys[max(k-1, 0)], ys[min(k+1, len(ys)-1)]
        for _ in range(60):
            a1 = lo + (hi - lo)/3; a2 = hi - (hi - lo)/3
            if mismatch(a1, cp, cm) < mismatch(a2, cp, cm): hi = a2
            else: lo = a1
        yb = 0.5*(lo + hi)
        say(f'(b) conj_phi={cp!s:5s} conj_map={cm!s:5s}: best yD/g = {yb/g:.10f}, mismatch there {mismatch(yb, cp, cm):.2e}; '
            f'at yD = g: {mismatch(g, cp, cm):.2e}; at yD = g/sqrt2: {mismatch(g/np.sqrt(2), cp, cm):.2e}')

# ---------------- (c) engine quartic = tr[(M^dag M)^2]/(8 g^2) (76-field model, P2's Engine) ----------------
g2p = 0.28; gp = np.sqrt(g2p)
Y76 = P2.build_Y_PS(gp/np.sqrt(2), np.sqrt(8)*gp, True, False)
eng = P2.Engine(P2.ps_theta, P2.ps_tauF, P2.ps_grp, 3, 3, [4, 2, 2])
lam = P2.Engine.three_channels(eng.fermion_tensor(Y76))/g2p
dev = 0.0
for k in range(4):
    q = rng.normal(size=76)
    MF = np.tensordot(q, Y76, axes=(0, 0))
    lhs = P2.quartic_value(lam, q); rhs = float(np.real(np.trace(np.linalg.matrix_power(MF.conj().T@MF, 2))))/(8*g2p)
    dev = max(dev, abs(lhs - rhs)/abs(rhs))
say(f'(c) 76-field engine tree quartic vs tr[(M^dag M)^2]/(8 g^2): max rel dev {dev:.2e}')
del lam

# ---------------- (d) tree up/down masses at P2's qH ----------------
e = np.zeros(8); e[2*3 + 0] = 1.0
qH = P2.q_of_H(np.outer(e, e))[:72]
Hc = sum(qH[A]*P2.Hbasis[A] for A in range(72))
wc = np.linalg.svd(Hc, compute_uv=False)[0]
say(f'(d) P2 qH = q_of_H(e e^T): |qH|^2 = {qH@qH:.12f}; Takagi value of H_P2 = {wc:.12f}; w^2 = y_M^2 wc^2 = {8*g2p*wc**2:.6f} (g^2 = 0.28)')
def V4(qH, p, yD, gg2):
    MF, _, _ = p2_MF(qH, p, yD, np.sqrt(8*gg2), True)
    return float(np.real(np.trace(np.linalg.matrix_power(MF.conj().T@MF, 2))))/(8*gg2)
def phi_hessian(yD, gg2, h=0.01):
    """d^2 V4/dp_A dp_B at (qH, p = 0): exact for the quartic polynomial via symmetric differences"""
    Hs = np.zeros((8, 8))
    f0_ = V4(qH, np.zeros(8), yD, gg2)
    for A in range(8):
        for B in range(A, 8):
            eA = np.zeros(8); eA[A] = h; eB = np.zeros(8); eB[B] = h
            if A == B:
                # V(p) - V(0) = (1/2) H p^2 + c4 p^4: use h and 2h
                d1 = V4(qH, eA, yD, gg2) - f0_; d2 = V4(qH, 2*eA, yD, gg2) - f0_
                Hs[A, A] = 2*(16*d1 - d2)/(12*h*h)
            else:
                pp = V4(qH, eA + eB, yD, gg2); pm = V4(qH, eA - eB, yD, gg2)
                Hs[A, B] = Hs[B, A] = (pp - pm)/(4*h*h)
    return Hs
upI = [i for i in range(8) if ((i//2) % 2) == 0]; dnI = [i for i in range(8) if ((i//2) % 2) == 1]
for lab, yD in (('P2 yD = g/sqrt2', gp/np.sqrt(2)), ('record yD = g', gp)):
    Hs = phi_hessian(yD, g2p)
    up = np.linalg.eigvalsh(Hs[np.ix_(upI, upI)]); dn = np.linalg.eigvalsh(Hs[np.ix_(dnI, dnI)])
    w2 = 8*g2p*wc**2
    say(f'(d) {lab}: tree up mass^2 {np.round(up, 6).tolist()}, down {np.round(dn, 8).tolist()}; up/w^2 = {up.mean()/w2:.6f}; '
        f'record sigma = w^2/2 = {w2/2:.6f}')
say('(d) M11 (bidoublet referee, l.138-140) reads 0.56 = 2 g^2 = s(w) -> w^2/2 = 4 g^2 w_c^2, which needs w_c^2 = 1/2 at qH;'
    f' here w_c^2 = {wc**2:.12f}, so s = 4 g^2 = {4*g2p:.4f}, twice P2\'s 0.56.')
print('DONE')
