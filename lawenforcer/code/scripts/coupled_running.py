"""Stage D: coupled one-loop running of the full quartic tensor with spectral boundary values.

Usage: python coupled_running.py [g0sq] [dt] [tend] [--validate-only]
"""
import sys, pathlib, json, hashlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'_deps'))
import numpy as np
O = HERE.parent/'results'
checks = {}; record = {}
def dump():
    O.joinpath('coupled_running.json').write_text(json.dumps(dict(record, checks=checks), indent=2, default=str), encoding='utf-8')
def check(name, ok):
    checks[name] = bool(ok); print(name, 'PASS' if ok else 'FAIL', flush=True); dump()
    if not ok: raise AssertionError(name)
def show(name, val):
    record[name] = val; print(name, '=', val, flush=True); dump()
proto = (HERE.parent/'RESULTS_2026-09-22_coupled_running.md').read_bytes()
marker = b'(Results follow below; nothing above this line was edited after the run.)'
show('frozen_prefix_sha256', hashlib.sha256(proto[:proto.index(marker)+len(marker)]).hexdigest())
show('source_sha256', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
args = [a for a in sys.argv[1:] if not a.startswith('--')]
G0SQ = float(args[0]) if len(args) > 0 else 0.28
DT = float(args[1]) if len(args) > 1 else 0.25
TEND = float(args[2]) if len(args) > 2 else -14.0
VALIDATE_ONLY = '--validate-only' in sys.argv
show('inputs', dict(g0sq=G0SQ, dt=DT, tend=TEND, validate_only=VALIDATE_ONLY))
PI16 = 16*np.pi**2

# ---------------- generic helpers ----------------
def E(n, i, j):
    M = np.zeros((n, n), complex); M[i, j] = 1; return M
def su(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            out.append((E(n, i, j)+E(n, j, i))/2); out.append((-1j*E(n, i, j)+1j*E(n, j, i))/2)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k; out.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return out
def anti(T): return -1j*T
def blockdiag(a, b):
    n, m = a.shape[0], b.shape[0]; M = np.zeros((n+m, n+m), complex); M[:n, :n] = a; M[n:, n:] = b; return M

class Engine:
    """One-loop RG for real scalars q_A (V = lambda q^4/24), Weyl fermions (L = -1/2 q_A psi Y^A psi + h.c.), gauge fields."""
    def __init__(self, theta, tauF, grp, ngroups, nfam, C2G):
        self.theta = np.array(theta, float); self.tauF = np.array(tauF, complex); self.grp = np.array(grp, int)
        self.nG = ngroups; self.nfam = nfam; self.C2G = np.array(C2G, float)
        self.nS = self.theta.shape[1] if self.theta.ndim == 3 else theta.shape[1]
        self.nF = self.tauF.shape[1]
        b = np.zeros(ngroups)
        for a in range(ngroups):
            X = int(np.where(self.grp == a)[0][0])
            TF = np.real(np.trace(self.tauF[X].conj().T@self.tauF[X]))
            TS = np.trace(self.theta[X].T@self.theta[X])
            b[a] = (11/3)*self.C2G[a] - (2/3)*nfam*TF - (1/6)*TS
        self.b = b
    def C2S(self, g):
        if len(self.grp) == 0: return np.zeros((self.nS, self.nS))
        w = g[self.grp]**2; return -np.einsum('x,xab,xbc->ac', w, self.theta, self.theta)
    def C2F(self, g):
        if len(self.grp) == 0: return np.zeros((self.nF, self.nF), complex)
        w = g[self.grp]**2; return -np.einsum('x,xab,xbc->ac', w, self.tauF, self.tauF)
    @staticmethod
    def three_channels(S4):
        out = S4.copy(); out += S4.transpose(0, 2, 1, 3); out += S4.transpose(0, 2, 3, 1); return out
    def fermion_tensor(self, Y):
        nS, nF = self.nS, self.nF
        P = np.matmul(np.conj(Y)[:, None], Y[None, :])            # Y^A^dagger Y^B, (nS,nS,nF,nF)
        Q = (P + P.transpose(1, 0, 2, 3))/2
        Qf = Q.reshape(nS*nS, nF*nF); QTf = Q.transpose(0, 1, 3, 2).reshape(nS*nS, nF*nF)
        return np.real(Qf @ QTf.T).reshape(nS, nS, nS, nS)
    def vector_tensor(self, g):
        nS = self.nS
        if len(self.grp) == 0: return np.zeros((nS,)*4)
        gx = g[self.grp]
        Th = np.einsum('xba,ybc->xyac', self.theta, self.theta)
        Th = (Th + Th.transpose(0, 1, 3, 2))/2
        W = ((gx[:, None]*gx[None, :])[:, :, None, None]*Th).reshape(-1, nS*nS)
        return (W.T @ W).reshape(nS, nS, nS, nS)
    def beta(self, lam, Y, g):
        nS = self.nS
        L = lam.reshape(nS*nS, nS*nS)
        S4 = (L @ L).reshape(nS, nS, nS, nS); del L
        out = self.three_channels(S4); del S4
        out += 12*self.three_channels(self.vector_tensor(g))
        out -= 8*self.three_channels(self.fermion_tensor(Y))
        GammaY = np.real(np.einsum('aij,bij->ab', np.conj(Y), Y))
        gamma16 = GammaY - 3*self.C2S(g)
        G1 = np.tensordot(gamma16, lam, axes=([1], [0]))
        out += G1; out += G1.transpose(1, 0, 2, 3); out += G1.transpose(1, 2, 0, 3); out += G1.transpose(1, 2, 3, 0)
        del G1
        Y2F = np.einsum('aij,ajk->ik', np.conj(Y), Y)
        C2F = self.C2F(g); Yc = np.conj(Y)
        t1 = 0.5*(np.einsum('ij,ajk->aik', Y2F.T, Y) + np.einsum('aij,jk->aik', Y, Y2F))
        t2 = np.zeros_like(Y)
        for B in range(nS): t2 += 2*np.matmul(np.matmul(Y[B], Yc), Y[B])
        t3 = np.einsum('ab,bij->aij', GammaY, Y)
        t4 = -3*(np.einsum('ij,ajk->aik', C2F.T, Y) + np.einsum('aij,jk->aik', Y, C2F))
        return out, t1+t2+t3+t4, -self.b*g**3

def invariance_residual(Y, theta, tauF, rng):
    nS = Y.shape[0]; q = rng.normal(size=nS); M = np.tensordot(q, Y, axes=(0, 0)); res = 0.0
    for X in range(len(theta)):
        Mth = np.tensordot(theta[X]@q, Y, axes=(0, 0))
        res = max(res, float(np.max(np.abs(tauF[X].T@M + M@tauF[X] + Mth))))
    return res

# ---------------- D1: Yukawa model ----------------
y, lm = 0.7, 0.9
Y1 = np.zeros((1, 2, 2), complex); Y1[0] = y*np.array([[0, 1], [1, 0]])
eng1 = Engine(np.zeros((0, 1, 1)), np.zeros((0, 2, 2), complex), np.zeros(0, int), 0, 1, [])
dl, dY, dg = eng1.beta(np.array([[[[lm]]]]), Y1, np.zeros(0))
check('D1_yukawa_model_beta_lambda', abs(dl[0, 0, 0, 0] - (3*lm**2 + 8*lm*y**2 - 48*y**4)) < 1e-9)
check('D1_yukawa_model_beta_y', np.max(np.abs(dY[0] - 5*y**3*np.array([[0, 1], [1, 0]]))) < 1e-9)

# ---------------- D2: Standard Model with the top ----------------
rng = np.random.default_rng(7)
Hb = [np.array([1, 0])/np.sqrt(2), 1j*np.array([1, 0])/np.sqrt(2), np.array([0, 1])/np.sqrt(2), 1j*np.array([0, 1])/np.sqrt(2)]
T3 = su(3); T2 = su(2); I2 = np.eye(2); I3 = np.eye(3)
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
sm_choice = None
for cp in (False, True):
    r = invariance_residual(sm_Y(cp), sm_theta, sm_tauF, rng)
    if r < 1e-9: sm_choice = cp
show('D2_SM_yukawa_conjugation_convention_conj_phi', sm_choice)
check('D2_SM_yukawa_gauge_invariant', sm_choice is not None)
YSM = sm_Y(sm_choice)
engSM = Engine(sm_theta, sm_tauF, sm_grp, 3, 1, [3, 2, 0])
d = np.eye(4); lamSM4 = 2*lamSM*(np.einsum('ab,cd->abcd', d, d) + np.einsum('ac,bd->abcd', d, d) + np.einsum('ad,bc->abcd', d, d))
gSM = np.array([g3, g2, g1])
dl, dY, dg = engSM.beta(lamSM4, YSM, gSM)
beta_lam = dl[0, 0, 0, 0]/6
expected = 24*lamSM**2 - 6*yt**4 + 12*lamSM*yt**2 + (3/8)*(2*g2**4 + (g2**2+g1**2)**2) - lamSM*(9*g2**2 + 3*g1**2)
show('D2_SM_beta_lambda_engine_vs_formula', (float(beta_lam), float(expected)))
check('D2_SM_beta_lambda', abs(beta_lam - expected) < 1e-9)
iso = dl - 2*beta_lam*(np.einsum('ab,cd->abcd', d, d) + np.einsum('ac,bd->abcd', d, d) + np.einsum('ad,bc->abcd', d, d))
check('D2_SM_beta_tensor_isotropic', np.max(np.abs(iso)) < 1e-9)
cY = yt**2*4.5 - 8*g3**2 - 9/4*g2**2 - 17/12*g1**2
show('D2_SM_beta_top_coefficient_engine_vs_formula', (float(np.real(dY[0][0, 6]/YSM[0][0, 6])), float(cY)))
check('D2_SM_beta_top', np.max(np.abs(dY - cY*YSM)) < 1e-9)

# ---------------- D3: Pati-Salam spectral model ----------------
T4 = su(4); I4 = np.eye(4)
Hbasis = []
for i in range(8):
    for j in range(i, 8):
        B = E(8, i, j) + (E(8, j, i) if j != i else 0); c = 1/np.sqrt(2) if i == j else 0.5
        for ph in (1, 1j): Hbasis.append(ph*c*B)
Qb = [np.eye(2, dtype=complex), np.diag([1j, -1j]), np.array([[0, 1], [-1, 0]], complex), np.array([[0, 1j], [1j, 0]])]
nS = 76
def theta_from(dH, dPhi):
    th = np.zeros((nS, nS))
    for Bi in range(72):
        d_ = dH(Hbasis[Bi])
        for A in range(72): th[A, Bi] = 2*np.real(np.trace(Hbasis[A].conj().T@d_))
    for Bi in range(4):
        d_ = dPhi(Qb[Bi])
        for A in range(4): th[72+A, 72+Bi] = 0.5*np.real(np.trace(Qb[A].conj().T@d_))
    return th
ps_theta = []; ps_tauF = []; ps_grp = []
for T in T4:
    tau = anti(T); tE = np.kron(tau, I2)
    ps_theta.append(theta_from(lambda H, tE=tE: tE@H + H@tE.T, lambda P: np.zeros((2, 2))))
    ps_tauF.append(blockdiag(np.kron(tau, I2), np.kron(np.conj(tau), I2))); ps_grp.append(0)
for T in T2:
    tau = anti(T)
    ps_theta.append(theta_from(lambda H: np.zeros((8, 8)), lambda P, tau=tau: tau@P))
    ps_tauF.append(blockdiag(np.kron(I4, tau), np.zeros((8, 8)))); ps_grp.append(1)
for T in T2:
    tau = anti(T); tE = np.kron(I4, tau)
    ps_theta.append(theta_from(lambda H, tE=tE: tE@H + H@tE.T, lambda P, tau=tau: -P@tau))
    ps_tauF.append(blockdiag(np.zeros((8, 8)), np.kron(I4, np.conj(tau)))); ps_grp.append(2)
check('D3_scalar_generators_antisymmetric', max(np.max(np.abs(t+t.T)) for t in ps_theta) < 1e-12)
def build_Y_PS(yD, yM, conj_phi, conj_H):
    Y = np.zeros((nS, 16, 16), complex)
    for A in range(nS):
        M = np.zeros((16, 16), complex)
        if A < 72:
            HA = Hbasis[A]; M[8:, 8:] = yM*(np.conj(HA) if conj_H else HA)
        else:
            QA = Qb[A-72]; PhiA = np.conj(QA) if conj_phi else QA
            BA = (yD/np.sqrt(2))*np.kron(I4, PhiA); M[:8, 8:] = BA; M[8:, :8] = BA.T
        Y[A] = M
    return Y
g0 = np.sqrt(G0SQ); y0 = g0/np.sqrt(2); yM0 = np.sqrt(8)*g0
ps_choice = None
for cp in (False, True):
    for ch in (False, True):
        r = invariance_residual(build_Y_PS(y0, yM0, cp, ch), ps_theta, ps_tauF, rng)
        if r < 1e-9 and ps_choice is None: ps_choice = (cp, ch)
show('D3_PS_yukawa_convention_conj_phi_conj_H', ps_choice)
check('D3_PS_yukawa_gauge_invariant', ps_choice is not None)
Y0 = build_Y_PS(y0, yM0, *ps_choice)
eng = Engine(ps_theta, ps_tauF, ps_grp, 3, 3, [4, 2, 2])
show('D3_gauge_b_coefficients_beta_equals_minus_b_g3', [float(v) for v in eng.b])
check('D3_gauge_b_values', np.max(np.abs(eng.b - np.array([22/3, 19/6, -7/2]))) < 1e-9)
def composite(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2): H[2*I+a, 2*J+b] = X[J, a]*X[I, b]
    return H
def Xof(x, yv):
    X = np.zeros((4, 2), complex); X[3, 0] = x; X[0, 1] = yv; return X
def cone_coords(x, yv):
    H = composite(Xof(x, yv)); q = np.zeros(nS)
    for A in range(72): q[A] = 2*np.real(np.trace(Hbasis[A].conj().T@H))
    return q
q10 = cone_coords(1, 0); check('D3_cone_coordinates_reproduce_H', np.max(np.abs(sum(q10[A]*Hbasis[A] for A in range(72)) - composite(Xof(1, 0)))) < 1e-12)
gtest = np.array([1.0, 1.0, np.sqrt(2.0)])
MV = np.array([[gtest[eng.grp[X]]*gtest[eng.grp[Yi]]*np.dot(ps_theta[X]@q10, ps_theta[Yi]@q10) for Yi in range(21)] for X in range(21)])
ev = np.sort(np.linalg.eigvalsh(MV)); expected_ev = np.sort(np.array([0]*12 + [1]*6 + [2]*2 + [7]))
show('D3_unit_rank_one_vector_spectrum', [round(float(e), 9) for e in ev])
check('D3_unit_rank_one_vector_spectrum', np.max(np.abs(ev - expected_ev)) < 1e-9)
t0 = time.time()
lam0 = Engine.three_channels(eng.fermion_tensor(Y0))/G0SQ
show('D3_tree_tensor_seconds', round(time.time()-t0, 2))
def quartic_value(lam, q):
    qq = np.kron(q, q); return float(qq@(lam.reshape(nS*nS, nS*nS)@qq))/24
pts = [(1, 0), (1, 1), (2, 1), (1, 2), (3, 1), (2, 3)]
Amat = np.array([[(x*x+yv*yv)**4, (x*x+yv*yv)**2*x*x*yv*yv, (x*x*yv*yv)**2] for x, yv in pts], float)
def cone_fit(lam):
    vals = np.array([quartic_value(lam, cone_coords(x, yv)) for x, yv in pts])
    c = np.linalg.lstsq(Amat, vals, rcond=None)[0]; res = float(np.max(np.abs(Amat@c - vals))/max(1.0, np.max(np.abs(vals))))
    return c, res
c0, res0 = cone_fit(lam0)
show('D3_tree_cone_fit_alpha_eta_kappa', [float(v) for v in c0])
check('D3_tree_cone_fit', res0 < 1e-9 and np.max(np.abs(c0 - G0SQ*np.array([8, -32, 32]))) < 1e-9)
qphi = np.zeros(nS); qphi[72] = 1.0
check('D3_tree_doublet_quartic_g2_over_8', abs(quartic_value(lam0, qphi) - G0SQ/8) < 1e-12)
show('D3_tree_max_abs_tensor_entry', float(np.max(np.abs(lam0))))

# ---------------- flow ----------------
def rhs(lam, Y, g):
    dl, dY, dg = eng.beta(lam, Y, g); return dl/PI16, dY/PI16, dg/PI16
def sphere_min(lam, rng, nsamp=1000, ndesc=10, steps=120):
    L = lam.reshape(nS*nS, nS*nS)
    Qs = rng.normal(size=(nsamp, nS))
    extra = [cone_coords(1, 0), cone_coords(1, 1), cone_coords(2, 1), qphi, cone_coords(1, 0)+qphi, cone_coords(1, 1)-qphi]
    Qs = np.vstack([Qs, np.array(extra)]); Qs /= np.linalg.norm(Qs, axis=1)[:, None]
    QQ = np.einsum('na,nb->nab', Qs, Qs).reshape(len(Qs), -1)
    vals = np.einsum('ni,ni->n', QQ@L, QQ)/24
    best = float(vals.min()); bestq = Qs[int(np.argmin(vals))]
    for idx in np.argsort(vals)[:ndesc]:
        q = Qs[idx].copy(); step = 0.05; vq = quartic_value(lam, q)
        for _ in range(steps):
            grad = ((L@np.kron(q, q)).reshape(nS, nS)@q)/6; grad -= q*(grad@q)
            qn = q - step*grad; qn /= np.linalg.norm(qn); vn = quartic_value(lam, qn)
            if vn < vq: q, vq, step = qn, vn, step*1.2
            else: step *= 0.5
        if vq < best: best, bestq = vq, q
    return best, bestq
def couplings_ok(Y, g, yv):
    return bool(np.max(np.abs(g)) < np.sqrt(4*np.pi) and max(abs(v) for v in yv) < np.sqrt(4*np.pi))
def yukawa_values(Y):
    # Dirac: entry (0, 8) of Y[72] is (y/sqrt2)*(conj or not of Q_0 = identity) -> |.|*sqrt2; Majorana: Y[A for H_00] entry (8,8) = yM/sqrt2
    return float(abs(Y[72][0, 8])*np.sqrt(2)), float(abs(Y[0][8, 8])*np.sqrt(2))
show('D3_boundary_yukawas_y_yM', yukawa_values(Y0))
if VALIDATE_ONLY:
    print('VALIDATION ONLY: all checks pass; flow not run', flush=True); sys.exit(0)

state = (lam0.copy(), Y0.copy(), np.array([g0, g0, g0]))
t = 0.0; traj = []; crossing = None; stop_reason = None; step_i = 0
rng_s = np.random.default_rng(11)
while True:
    tstep = time.time()
    lam, Y, g = state
    k1 = rhs(lam, Y, g)
    if step_i == 0: show('D4_first_rhs_seconds', round(time.time()-tstep, 2))
    c, res = cone_fit(lam); yv = yukawa_values(Y)
    r = float(np.linalg.norm(k1[0])/np.linalg.norm(lam))
    smin, sq = sphere_min(lam, rng_s)
    rec = dict(t=t, g4=float(g[0]), gL=float(g[1]), gR=float(g[2]), y=yv[0], yM=yv[1], alpha=float(c[0]), eta=float(c[1]), kappa=float(c[2]),
               eta_over_alpha=float(c[1]/c[0]) if c[0] != 0 else None, cone_fit_residual=res, rate=r, max_lambda=float(np.max(np.abs(lam))),
               sphere_min=smin, sphere_min_H_fraction=float(np.linalg.norm(sq[:72])**2), couplings_ok=couplings_ok(Y, g, yv))
    traj.append(rec)
    print('STEP', step_i, json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in rec.items()}), 'sec', round(time.time()-tstep, 1), flush=True)
    if len(traj) >= 2 and traj[-2]['eta'] < 0 <= rec['eta'] and crossing is None:
        e0, e1 = traj[-2]['eta'], rec['eta']; t0_, t1_ = traj[-2]['t'], rec['t']
        crossing = dict(t_c=t0_ + (t1_-t0_)*(-e0)/(e1-e0), rate_at_crossing=max(traj[-2]['rate'], rec['rate']),
                        couplings_ok=traj[-2]['couplings_ok'] and rec['couplings_ok'],
                        no_negative_direction_so_far=all(x['sphere_min'] > 0 for x in traj), state=rec)
        show('D5_eta_crossing', crossing)
    if not np.isfinite(r) or not np.all(np.isfinite(lam)): stop_reason = 'NaN'; break
    if r > 2: stop_reason = 'rate>2 (perturbativity lost)'; break
    if smin < 0: stop_reason = 'negative quartic direction found'; break
    if t <= TEND: stop_reason = 't reached tend'; break
    h = -DT
    s2 = (lam + h/2*k1[0], Y + h/2*k1[1], g + h/2*k1[2]); k2 = rhs(*s2); del s2
    s3 = (lam + h/2*k2[0], Y + h/2*k2[1], g + h/2*k2[2]); k3 = rhs(*s3); del s3
    s4 = (lam + h*k3[0], Y + h*k3[1], g + h*k3[2]); k4 = rhs(*s4); del s4
    lam_new = lam + h*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0])/6
    Y_new = Y + h*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])/6
    g_new = g + h*(k1[2] + 2*k2[2] + 2*k3[2] + k4[2])/6
    del k1, k2, k3, k4
    state = (lam_new, Y_new, g_new); t += h; step_i += 1
    if step_i % 4 == 0: np.savez_compressed(O/'coupled_running_state.npz', lam=state[0], Y=state[1], g=state[2], t=t)
    O.joinpath('coupled_running_trajectory.json').write_text(json.dumps(traj, indent=1), encoding='utf-8')
O.joinpath('coupled_running_trajectory.json').write_text(json.dumps(traj, indent=1), encoding='utf-8')
show('D4_stop_reason', stop_reason); show('D4_final_t', t); show('D4_steps', step_i)
if crossing is None:
    verdict = 'FAIL: eta never crossed zero before stopping (%s)' % stop_reason
    checks['D5_physical_eta_crossing_within_control'] = False
else:
    ok = crossing['rate_at_crossing'] < 1 and crossing['couplings_ok'] and crossing['no_negative_direction_so_far']
    verdict = ('PASS' if ok else 'FAIL') + ': crossing at t_c=%.4f (Lambda/mu=%.3g), rate %.3f, couplings_ok %s, no_negative_direction %s' % (
        crossing['t_c'], np.exp(-crossing['t_c']), crossing['rate_at_crossing'], crossing['couplings_ok'], crossing['no_negative_direction_so_far'])
    checks['D5_physical_eta_crossing_within_control'] = bool(ok)
show('D5_verdict', verdict)
print('STAGE D DONE', flush=True)
