"""P2 T2a: mass-independent one-loop running of the PS-invariant mass tensor (m_10^2, m_6^2, m_phi^2)
alongside the Stage D flow of (lambda, Y, g), from equal masses at Lambda down to m_R.
16 pi^2 beta_{m^2_AB} = lambda_ABCD m^2_CD + (gamma m^2 + m^2 gamma)_AB   (no fermion mass parameters at the symmetric point)
Validated on the SM Higgs: 16 pi^2 beta_{m^2} = m^2 (12 lambda + 6 y_t^2 - 9/2 g^2 - 3/2 g'^2).
Writes only to this scratch directory."""
import sys, json, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from p2_common import *
OUT = {}
def show(k, v):
    OUT[k] = v; print(k, '=', v, flush=True)
    (HERE/'p2_massrun.json').write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
rng = np.random.default_rng(7)
# ---- validation on the Standard Model (copy of Stage D D2 construction) ----
Hb = [np.array([1, 0])/np.sqrt(2), 1j*np.array([1, 0])/np.sqrt(2), np.array([0, 1])/np.sqrt(2), 1j*np.array([0, 1])/np.sqrt(2)]
T3 = su(3); I3 = np.eye(3)
sm_tau_H = [np.zeros((2, 2), complex)]*8 + [anti(T) for T in T2] + [-0.5j*np.eye(2)]
sm_theta = []
for tau in sm_tau_H:
    th = np.zeros((4, 4))
    for A in range(4):
        for B in range(4): th[A, B] = 2*np.real(np.conj(Hb[A])@(tau@Hb[B]))
    sm_theta.append(th)
sm_tauF = [blockdiag(np.kron(anti(T), I2), np.conj(anti(T))) for T in T3]
sm_tauF += [blockdiag(np.kron(I3, anti(T)), np.zeros((3, 3))) for T in T2]
sm_tauF += [blockdiag(-1j/6*np.eye(6), 2j/3*np.eye(3))]
sm_grp = [0]*8 + [1]*3 + [2]
yt, lamSM, g3, g2, g1 = 0.95, 0.13, 1.2, 0.65, 0.36
eps = np.array([[0, 1], [-1, 0]])
def sm_Y(conj_phi):
    Y = np.zeros((4, 9, 9), complex)
    for A in range(4):
        b, part = A//2, A % 2
        dphi = np.zeros(2, complex); dphi[b] = (1 if part == 0 else 1j)/np.sqrt(2)
        if conj_phi: dphi = np.conj(dphi)
        M = np.zeros((9, 9), complex)
        for c in range(3):
            for a in range(2):
                M[2*c+a, 6+c] = yt*(eps[a]@dphi); M[6+c, 2*c+a] = M[2*c+a, 6+c]
        Y[A] = M
    return Y
YSM = None
for cp in (False, True):
    if invariance_residual(sm_Y(cp), sm_theta, sm_tauF, rng) < 1e-9: YSM = sm_Y(cp)
engSM = Engine(sm_theta, sm_tauF, sm_grp, 3, 1, [3, 2, 0])
d4 = np.eye(4); lamSM4 = 2*lamSM*(np.einsum('ab,cd->abcd', d4, d4) + np.einsum('ac,bd->abcd', d4, d4) + np.einsum('ad,bc->abcd', d4, d4))
gamSM, _ = engSM.gamma16(YSM, np.array([g3, g2, g1]))
m2 = np.eye(4)            # V = -mu^2|H|^2 corresponds to m^2_AB = -mu^2 delta; linear, so use unit
bm = np.einsum('abcd,cd->ab', lamSM4, m2) + gamSM@m2 + m2@gamSM
expect = 12*lamSM + 6*yt**2 - 4.5*g2**2 - 1.5*g1**2
show('CHECK_SM_mass_beta engine vs formula', [float(bm[0, 0]), float(expect), float(np.max(np.abs(bm - expect*np.eye(4))))])
assert np.max(np.abs(bm - expect*np.eye(4))) < 1e-9
# ---- PS model ----
G0SQ = float(sys.argv[1]) if len(sys.argv) > 1 else 0.28
DT = 0.25; TEND = float(sys.argv[2]) if len(sys.argv) > 2 else -4.25
g0 = np.sqrt(G0SQ); y0 = g0/np.sqrt(2); yM0 = np.sqrt(8)*g0
Y0 = build_Y_PS(y0, yM0, True, False)
eng = Engine(ps_theta, ps_tauF, ps_grp, 3, 3, [4, 2, 2])
lam0 = Engine.three_channels(eng.fermion_tensor(Y0))/G0SQ
c0, _ = cone_fit(lam0); assert np.max(np.abs(c0/G0SQ - np.array([8, -32, 32]))) < 1e-8
P6 = proj_matrix('6'); P10 = proj_matrix('10'); PH = np.zeros((nS, nS)); PH[:72, :72] = np.eye(72); Pphi = np.eye(nS) - PH
PR = [P10, P6, Pphi]; nR = [np.trace(P) for P in PR]
def mass_beta_matrix(lam, Y, g):
    """3x3 matrix B with 16 pi^2 d m_r^2/dt = sum_s B_rs m_s^2 (PS-invariant masses)."""
    gam, _ = eng.gamma16(Y, g); L = lam.reshape(nS*nS, nS*nS); B = np.zeros((3, 3)); offd = 0.0
    for s, Ps in enumerate(PR):
        Ks = (L@Ps.reshape(-1)).reshape(nS, nS) + gam@Ps + Ps@gam
        for r, Pr in enumerate(PR): B[r, s] = np.trace(Pr@Ks)/nR[r]
        # check the image stays PS-invariant (block-scalar)
        recon = sum(B[r, s]*PR[r] for r in range(3)); offd = max(offd, float(np.max(np.abs(Ks - recon))))
    return B, offd
def rhs(lam, Y, g):
    dl, dY, dg = eng.beta(lam, Y, g); return dl/PI16, dY/PI16, dg/PI16
def unit(q): return q/np.sqrt(q@q)
def rank_one_q(s2):
    w = np.zeros(8, complex); w[2*3+0] = np.sqrt(1-s2**2); w[2*0+1] += s2; return unit(q_of_H(np.outer(w, w)))
q_prod, q_ent = rank_one_q(0.0), rank_one_q(1/np.sqrt(2))
state = (lam0, Y0, np.array([g0, g0, g0])); t = 0.0
U = np.eye(3)          # m^2(t) = U(t) m^2(0)
traj = []
B0, off0 = mass_beta_matrix(*state)
show('boundary 16pi^2 mass-beta matrix rows (10,6,phi) x cols (10,6,phi); offdiag-structure residual', [B0.round(6).tolist(), off0])
while True:
    lam, Y, g = state
    c, _ = cone_fit(lam)
    m_eq = U@np.array([-1.0, -1.0, -1.0])     # equal tachyonic masses at Lambda, units |m^2(Lambda)| = 1
    rec = dict(t=t, g=[float(v) for v in g], alpha=float(c[0]), eta=float(c[1]), eta_over_alpha=float(c[1]/c[0]),
               m10=float(m_eq[0]), m6=float(m_eq[1]), mphi=float(m_eq[2]),
               split_over_abs_m10=float((m_eq[1]-m_eq[0])/abs(m_eq[0])),
               balance_needed=float(-(c[1]/c[0])/2),
               V_prod=quartic_value(lam, q_prod), V_ent=quartic_value(lam, q_ent), U=U.tolist())
    traj.append(rec); print('STEP', json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in rec.items() if k != 'U'}), flush=True)
    (HERE/'p2_massrun_traj.json').write_text(json.dumps(traj, indent=1), encoding='utf-8')
    if t <= TEND + 1e-9: break
    h = -DT
    # RK4 for (lam, Y, g, U); U' = B(lam, Y, g) U / 16pi^2
    def full(s):
        lam_, Y_, g_, U_ = s
        a = rhs(lam_, Y_, g_); Bm, _ = mass_beta_matrix(lam_, Y_, g_); return a + ((Bm@U_)/PI16,)
    s0 = (lam, Y, g, U)
    k1 = full(s0)
    k2 = full(tuple(x + h/2*k for x, k in zip(s0, k1)))
    k3 = full(tuple(x + h/2*k for x, k in zip(s0, k2)))
    k4 = full(tuple(x + h*k for x, k in zip(s0, k3)))
    new = tuple(x + h*(a + 2*b + 2*c_ + d)/6 for x, a, b, c_, d in zip(s0, k1, k2, k3, k4))
    del k1, k2, k3, k4
    state = new[:3]; U = new[3]; t += h
show('final', traj[-1])
print('DONE', flush=True)
