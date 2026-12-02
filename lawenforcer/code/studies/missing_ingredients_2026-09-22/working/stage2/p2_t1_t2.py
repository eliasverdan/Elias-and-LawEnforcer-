"""P2 tasks 1-2 (static parts): U(8) audit, gauge alignment energies, cone constant c,
thermal-mass coefficients, one-loop orientation/shape pieces at the boundary.
Writes only to this scratch directory."""
import sys, json, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from p2_common import *
OUT = {}
def show(k, v):
    OUT[k] = v; print(k, '=', v, flush=True)
    (HERE/'p2_t1_t2.json').write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
rng = np.random.default_rng(5)
G0SQ = 0.28; g0 = np.sqrt(G0SQ); y0 = g0/np.sqrt(2); yM0 = np.sqrt(8)*g0
# conventions as fixed by the Stage D gauge-invariance check
ps_choice = None
for cp in (False, True):
    for ch in (False, True):
        r = invariance_residual(build_Y_PS(y0, yM0, cp, ch), ps_theta, ps_tauF, rng)
        if r < 1e-9 and ps_choice is None: ps_choice = (cp, ch)
show('convention_conj_phi_conj_H', ps_choice)
Y0 = build_Y_PS(y0, yM0, *ps_choice)
eng = Engine(ps_theta, ps_tauF, ps_grp, 3, 3, [4, 2, 2])
t0 = time.time(); lam0 = Engine.three_channels(eng.fermion_tensor(Y0))/G0SQ; show('tree_tensor_s', round(time.time()-t0, 1))
c0, res0 = cone_fit(lam0)
show('CHECK_tree_cone_fit_over_g2 (expect 8,-32,32)', [round(float(v/G0SQ), 10) for v in c0])
assert np.max(np.abs(c0/G0SQ - np.array([8, -32, 32]))) < 1e-8
# projectors
P6 = proj_matrix('6'); P10 = proj_matrix('10'); PH = np.zeros((nS, nS)); PH[:72, :72] = np.eye(72); Pphi = np.eye(nS) - PH
show('CHECK_projectors idempotent/complementary/ranks', [float(np.max(np.abs(P6@P6-P6))), float(np.max(np.abs(P6+P10-PH))), int(round(np.trace(P6))), int(round(np.trace(P10)))])
comm = max(float(np.max(np.abs(th@P6 - P6@th))) for th in ps_theta)
show('CHECK_P6 commutes with PS generators (max residual)', comm)
g = np.array([g0, g0, g0])
gam, GammaY = eng.gamma16(Y0, g)
def rq(M, P): return float(np.trace(P@M@P)/np.trace(P))
show('CHECK_16pi2_gamma_10, gamma_6, gamma_phi (corpus -4.34,-0.98,-0.14)', [round(rq(gam, P10), 4), round(rq(gam, P6), 4), round(rq(gam, Pphi), 4)])
C2 = eng.C2S(g)
show('Casimir g^2 C2 on 10, 6 (expect 13/2 g^2 = %.3f, 5/2 g^2 = %.3f)' % (6.5*G0SQ, 2.5*G0SQ), [round(rq(C2, P10), 6), round(rq(C2, P6), 6)])
show('Yukawa Gamma on 10, 6 (U(8)-universal?)', [round(rq(GammaY, P10), 6), round(rq(GammaY, P6), 6), float(np.max(np.abs(PH@GammaY@PH - rq(GammaY, P10)*PH)))])

# ---------------- T1: U(8) audit ----------------
U8 = [anti(T) for T in su(8)] + [-1j*np.eye(8)/np.sqrt(8)]
def theta_H_only(t):   # H -> tH + H t^T, phi inert
    return theta_from(lambda H, t=t: t@H + H@t.T, lambda P: np.zeros((2, 2)))
thU = [theta_H_only(t) for t in U8]
def sym_dim(T4tensor, thetas, nsamp=40, sub=None):
    """dimension of the span of generators leaving the quartic form T(q,q,q,q) invariant (numerical kernel)."""
    L = T4tensor.reshape(nS*nS, nS*nS)
    cols = []
    for _ in range(nsamp):
        q = rng.normal(size=nS)
        if sub is not None: q = sub@q
        grad = (L@np.kron(q, q)).reshape(nS, nS)@q          # T(., q, q, q)
        cols.append([float((th@q)@grad) for th in thetas])
    A = np.array(cols); s = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(s < 1e-9*max(1.0, s[0]))) + max(0, len(thetas) - A.shape[0]), s
# tree quartic, H-only part
lamHH = lam0.copy(); lamHH[72:, :, :, :] = 0; lamHH[:, 72:, :, :] = 0; lamHH[:, :, 72:, :] = 0; lamHH[:, :, :, 72:] = 0
d_tree_H, _ = sym_dim(lamHH, thU, sub=PH)
show('T1 u(8) generators preserving tree H-quartic tr(H^dag H)^2 (of 64)', d_tree_H)
d_tree_full, _ = sym_dim(lam0, thU)
show('T1 u(8) generators (phi inert) preserving the FULL tree quartic incl. H-phi portal (of 64)', d_tree_full)
vt = eng.vector_tensor(g)
d_vec, _ = sym_dim(vt, thU, sub=PH)
show('T1 u(8) generators preserving the one-loop vector box on H (of 64)', d_vec)
# leg (Casimir) term: quadratic form q^T C2 q
colsC = []
for _ in range(40):
    q = PH@rng.normal(size=nS); colsC.append([float(2*(th@q)@(C2@q)) for th in thU])
sC = np.linalg.svd(np.array(colsC), compute_uv=False); show('T1 u(8) generators preserving the gauge Casimir form on H (of 64)', int(np.sum(sC < 1e-9*sC[0])))
colsG = []
for _ in range(40):
    q = PH@rng.normal(size=nS); colsG.append([float(2*(th@q)@(GammaY@q)) for th in thU])
sG = np.linalg.svd(np.array(colsG), compute_uv=False); show('T1 u(8) generators preserving the Yukawa anomalous-dimension form on H (of 64)', int(np.sum(sG < 1e-9*max(sG[0], 1e-30))))
# Majorana Yukawa: invariance with the fermion block rotating by conj(t) (engine convention: H -> tH+Ht^T, psi_R block by conj(tau))
res_maj = 0.0
YM_only = Y0.copy(); YM_only[72:] = 0
for t, th in zip(U8, thU):
    tauF = blockdiag(np.zeros((8, 8)), np.conj(t)) if not ps_choice[1] else blockdiag(np.zeros((8, 8)), t)
    for _ in range(3):
        q = PH@rng.normal(size=nS); M = np.tensordot(q, YM_only, axes=(0, 0)); Mth = np.tensordot(th@q, YM_only, axes=(0, 0))
        res_maj = max(res_maj, float(np.max(np.abs(tauF.T@M + M@tauF + Mth))))
show('T1 Majorana Yukawa U(8)-invariance residual (psi_R rotating)', res_maj)
# Dirac Yukawa: which u(8)_R rotations of psi_R can be compensated by some u(8) rotation of psi_L (phi inert)?
YD_only = Y0.copy(); YD_only[:72] = 0
gensL = [anti(T) for T in su(8)] + [-1j*np.eye(8)/np.sqrt(8)]
rows = []
qs = [Pphi@rng.normal(size=nS) for _ in range(6)]
def resid_vec(tL, tR):
    tauF = blockdiag(tL, np.conj(tR) if not ps_choice[1] else tR); out = []
    for q in qs:
        M = np.tensordot(q, YD_only, axes=(0, 0)); R = tauF.T@M + M@tauF; out.append(np.concatenate([R.real.ravel(), R.imag.ravel()]))
    return np.concatenate(out)
A = np.array([resid_vec(tL, np.zeros((8, 8))) for tL in gensL] + [resid_vec(np.zeros((8, 8)), tR) for tR in U8]).T
u_, s_, vt_ = np.linalg.svd(A, full_matrices=True); ker = vt_[int(np.sum(s_ > 1e-9*s_[0])):]
kerR = ker[:, 64:]; rR = int(np.sum(np.linalg.svd(kerR, compute_uv=False) > 1e-8)) if kerR.size else 0
show('T1 u(8)_R rotations of psi_R compensable in the Dirac Yukawa with phi inert (dim)', rR)

# ---------------- T2b: gauge alignment energy on the rank-one U(8) orbit ----------------
def e_idx(I, a): return 2*I + a
def rank_one_q(s1, s2, ent=True):
    w = np.zeros(8, complex); w[e_idx(3, 0)] = s1
    w[e_idx(0, 1) if ent else e_idx(3, 1)] += s2       # entangled: (quark colour 0, R down); 'product' partner: (lepton, down) = rotated product
    H = np.outer(w, w); return q_of_H(H)
def Egauge(q):  # sum_X g_X^2 ||theta^X q||^2 = q^T (g^2 C2) q
    return float(q@C2@q)
def MV2(q):
    v = np.array([ps_theta[X]@q for X in range(21)]); gx = g[np.array(ps_grp)]
    return (gx[:, None]*gx[None, :])*(v@v.T)
rows = []
for s2 in [0.0, 0.3, 0.5, 1/np.sqrt(2)]:
    s1 = np.sqrt(1-s2**2)
    for ent in (True, False):
        q = rank_one_q(s1, s2, ent); nq = float(q@q)
        sext = float(q@P6@q)/nq
        ev = np.linalg.eigvalsh(MV2(q))
        rows.append(dict(s2=round(s2, 4), entangled=ent, sextet_fraction=round(sext, 6), Egauge_over_g2_norm=round(Egauge(q)/(G0SQ*nq), 6),
                         trMV2_over_g2_norm=round(float(np.sum(ev))/(G0SQ*nq), 6), trMV4_over_g4_norm2=round(float(np.sum(ev**2))/(G0SQ**2*nq**2), 6),
                         n_massive=int(np.sum(ev > 1e-9)), tree_V=round(quartic_value(lam0, q)/nq**2, 8)))
show('T2b rank-one orbit: sextet fraction, Casimir energy, tr M_V^2, tr M_V^4, #massive vectors, tree quartic (per norm)', rows)

# ---------------- cone constant c: ||P6 q||^2 = c' d ----------------
crow = []
for (x, yv) in [(1, 0), (1, 1), (2, 1), (1, 3)]:
    q = cone_coords(x, yv); d = (x*x*yv*yv); z = x*x + yv*yv
    crow.append(dict(x=x, y=yv, qq_over_2z2=float(q@q)/(2*z*z), P6_over_d=(float(q@P6@q)/d if d else float(q@P6@q))))
show("cone: ||q||^2/(2 z^2) and ||P6 q||^2/d  (c' in q-normalisation)", crow)

# ---------------- T4b: thermal-mass coefficients Pi/T^2 ----------------
lamtrace = np.einsum('abcc->ab', lam0)
Pi = lamtrace/24 + GammaY/12 + C2/4
show('T4b thermal Pi/T^2 on 10, 6, phi: [quartic, Yukawa, gauge, total]',
     {r: [round(rq(lamtrace/24, P), 5), round(rq(GammaY/12, P), 5), round(rq(C2/4, P), 5), round(rq(Pi, P), 5)] for r, P in (('10', P10), ('6', P6), ('phi', Pphi))})
show('T4b check quartic trace universal on H (max dev)', float(np.max(np.abs(PH@lamtrace@PH - rq(lamtrace, P10)*PH))))

# ---------------- one-loop pieces at the boundary: cone fit and orientation ----------------
t0 = time.time(); pcs, _, _ = eng.beta(lam0, Y0, g, pieces=True); show('beta_pieces_s', round(time.time()-t0, 1))
fits = {}
for k, T in pcs.items():
    cfit, res = cone_fit(T); fits[k] = [float(v) for v in cfit] + [res]
tot = sum(np.array(fits[k][:3]) for k in fits)
fits['total'] = [float(v) for v in tot]
show('boundary 16pi^2 d(alpha,eta,kappa)/dt by piece (+fit residual), g0^2=0.28', fits)
lam_ = 8*G0SQ
show('pieces per g^4 or lambda^2: vec/g^4, ferm/g^4, scal/lambda^2 (eta column)', [fits['vec'][1]/G0SQ**2, fits['ferm'][1]/G0SQ**2, fits['scal'][1]/lam_**2])
al, et = c0[0], c0[1]
dratio = {k: float((fits[k][1] - (et/al)*fits[k][0])/al) for k in fits}
show('boundary 16pi^2 d(eta/alpha)/dt by piece', dratio)
orient = []
for s2 in [0.0, 1/np.sqrt(2)]:
    q = rank_one_q(np.sqrt(1-s2**2), s2, True); q = q/np.sqrt(q@q)
    orient.append(dict(s2=round(s2, 4), **{k: round(quartic_value(T, q), 6) for k, T in pcs.items()}))
show('one-loop 16pi^2 dV/dt on the unit rank-one orbit: product (s2=0) vs maximally entangled', orient)
print('DONE', flush=True)
