"""RO Q1: structure and fidelity checks (RO_FROZEN.txt Q1a-Q1g, with pre-run corrections C1-C3).

Usage: python ro_q1_structure.py <run_id>
Writes ro_q1_structure_run<id>.json in this folder (stdout is captured to ro_q1_structure_run<id>_output.txt).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, json, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ro_common import *
STAGE2 = pathlib.Path(str(_REPO / "code/studies/missing_ingredients_2026-09-22/working/stage2"))
sys.path.insert(0, str(STAGE2))
import p2_common as P2          # read-only import (import-safe: no flow runs, nothing is written)

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
OUT = {'checks': []}
JS = HERE/f'ro_q1_structure_run{RUN}.json'
def dump(): JS.write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
def show(k, v):
    OUT[k] = v; print(k, '=', v, flush=True); dump()
def check(name, ok, detail=''):
    OUT['checks'].append(dict(name=name, ok=bool(ok), detail=str(detail)))
    print(('PASS ' if ok else 'FAIL ') + name + ' | ' + str(detail), flush=True); dump()
rng = np.random.default_rng(20261019)
T0 = time.time()
def el(): return round(time.time() - T0, 1)
def rq(M, P): return float(np.trace(P@M@P)/np.trace(P))
DGRID = [k/40 for k in range(11)]

# =====================================================================================================
# Q1a  Engine fidelity (76 fields, P2's model at g^2 = 0.28)
# =====================================================================================================
m76 = PSModel('quat')
d_theta = float(np.max(np.abs(m76.theta - P2.ps_theta)))
d_hb = max(float(np.max(np.abs(a - b))) for a, b in zip(Hbasis, P2.Hbasis))
check('Q1a engine copy: 76-field theta and Hbasis identical to P2 p2_common', d_theta == 0 and d_hb == 0,
      f'max |diff| theta {d_theta}, Hbasis {d_hb}')
G0SQ = 0.28; g0 = np.sqrt(G0SQ); y0 = g0/np.sqrt(2); yM0 = np.sqrt(8)*g0
choice = None
for cp in (False, True):
    for ch in (False, True):
        r = invariance_residual(m76.build_Y(y0, yM0, cp, ch), m76.theta, m76.tauF, rng)
        if r < 1e-9 and choice is None: choice = (cp, ch)
check('Q1a 76-field gauge-invariant Yukawa convention (conj_phi, conj_H) = P2 (True, False)', choice == (True, False), choice)
Y76 = m76.build_Y(y0, yM0, *choice)
eng76 = Engine(m76.theta, m76.tauF, m76.grp, 3, 3, [4, 2, 2])
lam76 = Engine.three_channels(eng76.fermion_tensor(Y76))/G0SQ
c0, _ = P2.cone_fit(lam76)
check('Q1a tree cone fit / g^2 = (8, -32, 32)', float(np.max(np.abs(c0/G0SQ - np.array([8, -32, 32])))) < 1e-8,
      [float(v) for v in c0/G0SQ])
g3 = np.array([g0]*3)
gam76, GY76 = eng76.gamma16(Y76, g3)
gams = [rq(gam76, m76.P10), rq(gam76, m76.P6), rq(gam76, m76.Pphi)]
check('Q1a 16pi^2 gamma_(10,6,phi) = (-4.34, -0.98, -0.14) within 5e-5 (printed to 4 decimals)',
      max(abs(a - b) for a, b in zip(gams, [-4.34, -0.98, -0.14])) <= 5e-5, gams)
B76, off76 = mass_beta_matrix(eng76, m76, lam76, Y76, g3)
Btarget = np.array([[58.52, 13.44, 2.24], [67.2, 11.48, 2.24], [33.6, 6.72, 1.4]])
check('Q1a boundary 16pi^2 mass-beta matrix = P2 within 5e-7 (printed to 6 decimals)',
      float(np.max(np.abs(B76 - Btarget))) <= 5e-7, [B76.round(9).tolist(), off76])
t1 = time.time(); pcs76, _, _ = eng76.beta(lam76, Y76, g3, pieces=True); show('Q1a beta_pieces_s_76', round(time.time()-t1, 1))
qp76 = m76.rank_one_q(0.0); qe76 = m76.rank_one_q(1/np.sqrt(2))
targ = {'prod': dict(scal=60.368, vec=0.9702, ferm=-1.2544, legs=-9.7216),
        'ent': dict(scal=60.368, vec=0.441, ferm=-1.2544, legs=-7.84)}
vals = {k: {p: quartic_value(T, q) for p, T in pcs76.items()} for k, q in (('prod', qp76), ('ent', qe76))}
dev = max(abs(vals[k][p] - targ[k][p]) for k in targ for p in targ[k])
check('Q1a rank-one 16pi^2 dV/dt pieces = P2 within 5e-7 (printed to 6 decimals)', dev <= 5e-7, dict(vals=vals, maxdev=dev))
del pcs76

def rhs(eng, lam, Y, g, bare=False):
    dl, dY, dg = eng.beta(lam, Y, g, bare=bare); return dl/PI16, dY/PI16, dg/PI16
def rk4_step(eng, model, s0, h, bare=False):
    """P2's RK4 driver (p2_massrun.py) for (lam, Y, g, U), U' = B U/16pi^2."""
    def full(s):
        lam_, Y_, g_, U_ = s
        a = rhs(eng, lam_, Y_, g_, bare); Bm, _ = mass_beta_matrix(eng, model, lam_, Y_, g_, bare)
        return a + ((Bm@U_)/PI16,)
    k1 = full(s0)
    k2 = full(tuple(x + h/2*k for x, k in zip(s0, k1)))
    k3 = full(tuple(x + h/2*k for x, k in zip(s0, k2)))
    k4 = full(tuple(x + h*k for x, k in zip(s0, k3)))
    new = tuple(x + h*(a + 2*b + 2*c_ + d)/6 for x, a, b, c_, d in zip(s0, k1, k2, k3, k4))
    del k1, k2, k3, k4
    return new

P2traj = json.loads((STAGE2/'p2_massrun_traj.json').read_text(encoding='utf-8'))
P2rows = {round(r['t'], 6): r for r in P2traj}
state = (lam76, Y76, g3.copy(), np.eye(3)); t = 0.0; rk_rows = []
t1 = time.time()
for step in range(4):
    state = rk4_step(eng76, m76, state, -0.25); t -= 0.25
    lam_, Y_, g_, U_ = state; m_eq = U_@np.array([-1.0, -1.0, -1.0])
    rec = dict(t=t, m10=float(m_eq[0]), m6=float(m_eq[1]), mphi=float(m_eq[2]),
               V_prod=quartic_value(lam_, qp76), V_ent=quartic_value(lam_, qe76))
    rk_rows.append(rec); print('Q1a RK4 row', rec, flush=True)
show('Q1a RK4 rerun (4 x dt=0.25) seconds', round(time.time() - t1, 1))
devs = []
for rec in rk_rows:
    if round(rec['t'], 6) in (-0.5, -1.0):
        ref = P2rows[round(rec['t'], 6)]
        for k in ('m10', 'm6', 'mphi', 'V_prod', 'V_ent'):
            devs.append(abs(rec[k] - ref[k])/abs(ref[k]))
check('Q1a RK4 rerun of p2_massrun reproduces P2 rows t=-0.5, -1.0 to 1e-9 relative', max(devs) < 1e-9,
      f'max rel dev {max(devs):.3e}')
show('Q1a RK4 rows', rk_rows)
del state, lam_, Y_, lam76, Y76

# =====================================================================================================
# Q1b  Complex-bidoublet normalisation against the record's D_E (80 fields, Test M's g)
# =====================================================================================================
m80 = PSModel('complex')
gM = 0.53513; GSQ = gM**2; yM = np.sqrt(8)*gM; yD_rec = gM; yD_p2 = gM/np.sqrt(2)
bM = 1/(8*GSQ)
show('Test M coupling', dict(g=gM, g2=GSQ, b=bM, yM=yM, yD_record=yD_rec, yD_P2=yD_p2))
choice80 = None
for cp in (False, True):
    for ch in (False, True):
        r = invariance_residual(m80.build_Y(yD_rec, yM, cp, ch), m80.theta, m80.tauF, rng)
        if r < 1e-9 and choice80 is None: choice80 = (cp, ch)
check('Q1b 80-field gauge-invariant Yukawa convention (conj_phi, conj_H) = (True, False) as P2 B0', choice80 == (True, False), choice80)
Yrec = m80.build_Y(yD_rec, yM, *choice80); Yp2 = m80.build_Y(yD_p2, yM, *choice80)
eng80 = Engine(m80.theta, m80.tauF, m80.grp, 3, 3, [4, 2, 2])
lam_rec = Engine.three_channels(eng80.fermion_tensor(Yrec))/GSQ
lam_p2 = Engine.three_channels(eng80.fermion_tensor(Yp2))/GSQ
combos = [(cphi, cH) for cphi in (False, True) for cH in (False, True)]
match = {('rec', c): 0.0 for c in combos}; match.update({('p2', c): 0.0 for c in combos})
quart = []
for k in range(5):
    q = rng.normal(size=80)
    Hc = m80.H_of_q(q); phc = m80.phi_of_q(q)
    for lab, Yt in (('rec', Yrec), ('p2', Yp2)):
        MF = np.tensordot(q, Yt, axes=(0, 0))
        sv2 = np.sort(np.concatenate([np.linalg.eigvalsh(MF@MF.conj().T)]*2))
        for (cphi, cH) in combos:
            Hm = yM*(np.conj(Hc) if cH else Hc); phm = (gM/np.sqrt(2))*(np.conj(phc) if cphi else phc)
            D = D_E(phm, Hm); spec = np.sort(np.linalg.eigvalsh(D@D))
            match[(lab, (cphi, cH))] = max(match[(lab, (cphi, cH))], float(np.max(np.abs(spec - sv2))/np.max(sv2)))
best_rec = min(combos, key=lambda c: match[('rec', c)])
best_p2 = min(combos, key=lambda c: match[('p2', c)])
show('Q1b max rel. deviation spec(D_E^2) vs spec(M_F M_F^dag) x2, per (conj phi, conj H) mapping',
     {f'{lab} {c}': v for (lab, c), v in match.items()})
check('Q1b yD = g: the record D_E(phi_mass = (g/sqrt2) phi_P2, H_mass = y_M H_can) has the engine spectrum (1e-12)',
      match[('rec', best_rec)] < 1e-12, dict(mapping=best_rec, dev=match[('rec', best_rec)]))
check('Q1b yD = g/sqrt2 (P2 p2_t3_run): no mapping reproduces the record spectrum', match[('p2', best_p2)] > 1e-6,
      dict(best_mapping=best_p2, dev=match[('p2', best_p2)]))
qdev = 0.0
for k in range(5):
    q = rng.normal(size=80); Hc = m80.H_of_q(q); phc = m80.phi_of_q(q)
    cphi, cH = best_rec
    Hm = yM*(np.conj(Hc) if cH else Hc); phm = (gM/np.sqrt(2))*(np.conj(phc) if cphi else phc)
    D = D_E(phm, Hm); D2 = D@D
    lhs = float(np.real(np.trace(D2@D2)))/(16*GSQ); rhs_ = quartic_value(lam_rec, q)
    qdev = max(qdev, abs(lhs - rhs_)/abs(rhs_))
check('Q1b Tr D_E^4/(16 g^2) = (f0/8pi^2) Tr D_E^4 equals the engine tree quartic (yD = g), 1e-12', qdev < 1e-12, f'{qdev:.2e}')
e6 = np.zeros(8); e6[2*3+0] = 1.0
qH = m80.q_of_H(np.outer(e6, e6))           # H_can = e_nu e_nu^T: w_c = 1, w^2 = y_M^2 = 8 g^2
upI = [i for i in range(8) if ((i//2) % 2) == 0]; dnI = [i for i in range(8) if ((i//2) % 2) == 1]
def updown(lam):
    Mphi = quartic_hess(lam, qH)[72:, 72:]
    return (np.linalg.eigvalsh(Mphi[np.ix_(upI, upI)]), np.linalg.eigvalsh(Mphi[np.ix_(dnI, dnI)]),
            float(np.max(np.abs(Mphi[np.ix_(upI, dnI)]))))
u_r, d_r, x_r = updown(lam_rec); u_p, d_p, x_p = updown(lam_p2)
w2 = yM**2
check('Q1b yD = g: tree up/down mass^2 at D5 = (w^2/2, 0), w^2 = 8 g^2 (record s_a4)',
      float(np.max(np.abs(u_r - w2/2))) < 1e-12 and float(np.max(np.abs(d_r))) < 1e-12 and x_r < 1e-12,
      dict(up=u_r.tolist(), down=d_r.tolist(), w2_over_2=w2/2))
show('Q1b yD = g/sqrt2 (P2): tree up/down mass^2 at D5 (in units of w^2)', dict(up=(u_p/w2).tolist(), down=(d_p/w2).tolist()))

# =====================================================================================================
# Q1c  Boundary pieces on the rank-one orbit (80 fields, yD = g, Test M's g)
# =====================================================================================================
g3M = np.array([gM]*3)
t1 = time.time(); pcs80, _, _ = eng80.beta(lam_rec, Yrec, g3M, pieces=True); show('Q1c beta_pieces_s_80', round(time.time()-t1, 1))
W4 = 16*GSQ**2                                   # unit q-norm <-> w^4 (RO_FROZEN O2)
qd = {d: m80.rank_one_q(s2_of_delta(d)) for d in DGRID}
def Lq(lam, q):
    nS = q.shape[0]; return (lam.reshape(nS*nS, nS*nS)@np.kron(q, q)).reshape(nS, nS)
prof = {}
for d, q in qd.items():
    Lmat = Lq(lam_rec, q)
    sHH = float(np.trace(Lmat[:72, :72]@Lmat[:72, :72]))/8; sPP = float(np.trace(Lmat[72:, 72:]@Lmat[72:, 72:]))/8
    sAll = quartic_value(pcs80['scal'], q)
    prof[d] = dict(scal=sAll, scal_HH=sHH, scal_phiphi=sPP, vec=quartic_value(pcs80['vec'], q),
                   ferm=quartic_value(pcs80['ferm'], q), legs=quartic_value(pcs80['legs'], q),
                   mixed_check=sAll - sHH - sPP)
mix = max(abs(prof[d]['mixed_check'])/abs(prof[d]['scal']) for d in DGRID)
check('Q1c scal piece = scal_HH + scal_phiphi on H-only q (no H-phi mixed loop at phi = 0), 1e-10', mix < 1e-10, f'{mix:.2e}')
rates = {p: 4*(prof[0.25][p] - prof[0.0][p])/W4 for p in ('scal_HH', 'scal_phiphi', 'vec', 'ferm', 'legs')}
show('Q1c 16pi^2 d eta/dt by piece at Lambda (mass units; t = ln mu/Lambda)', rates)
for p in ('scal_HH', 'ferm'):
    dv = max(abs(prof[d][p] - prof[0.0][p]) for d in DGRID)/abs(prof[0.0][p])
    check(f'Q1c {p} is delta-independent on the rank-one orbit (U(8)-invariant), 1e-10 relative', dv < 1e-10, f'{dv:.2e}')
Qspec = quartic_value(lam_rec, qd[0.0])/W4
show('Q1c spectral Q = V4(D5)/w^4 and b', dict(Q=Qspec, b=bM))
expect = dict(vec=-27/16, scal_phiphi=-1.0, legs=48*GSQ*Qspec)
for p, ev in expect.items():
    check(f'Q1c {p} rate = {ev:.10f} (RO_FROZEN Q1c [A]), 1e-8 absolute', abs(rates[p] - ev) < 1e-8, f'{rates[p]:.12f}')
check('Q1c spectral Q equals b = 1/(8 g^2), 1e-12 relative', abs(Qspec - bM)/bM < 1e-12, f'{Qspec:.15f} vs {bM:.15f}')
show('Q1c profiles of 16pi^2 dV/dt (unit q-norm) on the delta grid', {str(d): prof[d] for d in DGRID})
eta_prof = {p: [4*(prof[d][p] - prof[0.0][p])/W4 for d in DGRID] for p in ('vec', 'scal_phiphi', 'legs')}
show('Q1c 4[dV(delta)-dV(0)]/w^4 profiles (vec, scal_phiphi, legs)', eta_prof)
# random H of rank 1-8: scal_phiphi = t^2/4 + 2|G_(1,3)|^2 in mass units (bidoublet NOTE r6 identity, read as an RG step)
def P13norm2(G):
    TcG = sum(G[2*I:2*I+2, 2*I:2*I+2] for I in range(4)); tG = np.trace(G)
    return float(np.real(0.25*np.trace(TcG@TcG) - 0.125*tG*tG))
rdev = 0.0; rrows = []
for rank in range(1, 9):
    V = rng.normal(size=(8, rank)) + 1j*rng.normal(size=(8, rank)); Hc = (V@V.T)*0.3
    q = m80.q_of_H(Hc); Lmat = Lq(lam_rec, q); sPP = float(np.trace(Lmat[72:, 72:]@Lmat[72:, 72:]))/8
    Hm = yM*Hc; G = Hm@Hm.conj().T; tG = float(np.real(np.trace(G)))
    pred = tG*tG/4 + 2*P13norm2(G)
    rdev = max(rdev, abs(sPP - pred)/abs(pred)); rrows.append(dict(rank=rank, engine=sPP, predicted=pred))
check('Q1c bidoublet box = t^2/4 + 2|G_(1,3)|^2 (i.e. delta c3 rate -2, delta gamma rate +1/4 per unit t) on random H, rank 1-8, 1e-10',
      rdev < 1e-10, f'{rdev:.2e}')
show('Q1c random-H bidoublet-box rows', rrows)
# P2's yD: scal_phiphi rate
Lp0 = Lq(lam_p2, qd[0.0]); Lp1 = Lq(lam_p2, qd[0.25])
rate_p2 = 4*(float(np.trace(Lp1[72:, 72:]@Lp1[72:, 72:])) - float(np.trace(Lp0[72:, 72:]@Lp0[72:, 72:])))/8/W4
show('Q4 diagnostic: scal_phiphi rate with P2 yD = g/sqrt2 (expected -1/4)', rate_p2)
del pcs80

# =====================================================================================================
# Q1d  80-field boundary mass-beta matrix
# =====================================================================================================
B80, off80 = mass_beta_matrix(eng80, m80, lam_rec, Yrec, g3M)
B80b, off80b = mass_beta_matrix(eng80, m80, lam_rec, Yrec, g3M, bare=True)
gam80, GY80 = eng80.gamma16(Yrec, g3M)
g10, g6, gphi = rq(gam80, m80.P10), rq(gam80, m80.P6), rq(gam80, m80.Pphi)
split_rate = -float(np.sum(B80[1] - B80[0]))     # 16pi^2 d(m6^2 - m10^2)/dt at equal masses -1
check('Q1d 80-field PS block-scalar structure of the mass beta (offdiag residual < 1e-12)', max(off80, off80b) < 1e-12, [off80, off80b])
check('Q1d split rate 16pi^2 d(m6^2-m10^2)/dt = 2(gamma_10 - gamma_6) |m^2| (legs only), 1e-10',
      abs(split_rate - 2*(g10 - g6)) < 1e-10, dict(split_rate=split_rate, two_gamma_diff=2*(g10 - g6), expected_m24g2=-24*GSQ))
check('Q1d bare (lambda-contraction) mass beta is U(8)-universal on H: rows 10 and 6 equal, 1e-10',
      float(np.max(np.abs(B80b[0] - B80b[1]))) < 1e-10, B80b.round(9).tolist())
show('Q1d 80-field boundary mass-beta matrix (renormalised, bare) and 16pi^2 gamma_(10,6,phi)',
     dict(B=B80.round(9).tolist(), B_bare=B80b.round(9).tolist(), gammas=[g10, g6, gphi]))

# =====================================================================================================
# Q1e  The leg / mass-split identity at radially stationary rank-one points (O3, C2)
# =====================================================================================================
Gam = gam80/PI16
qD = qd[0.0]; qE = qd[0.25]
def Gmat(q):
    Hm = yM*m80.H_of_q(q); return Hm@Hm.conj().T
def V4_tensor(q): return quartic_value(lam_rec, q)
def mk_poly(a1, a2):
    def f(q):
        G = Gmat(q); return float(np.real(a1*np.trace(G@G) + a2*np.trace(G)**2))
    return f
cdecl = 1.07*bM
def V_dec(q):
    """declared U(8)-symmetric exchange -c|G_0|^2 = -c (tr G^2 - (tr G)^2/8), c = 1.07 b (RO_FROZEN D5)."""
    G = Gmat(q); trG = np.trace(G); trG2 = np.trace(G@G)
    return float(np.real(-cdecl*(trG2 - trG*trG/8)))
def V4_decl(q):
    return V4_tensor(q) + V_dec(q)
def num_grad(f, q, h=None):
    """exact for quartic polynomials: 5-point stencil."""
    h = 1e-3*max(1.0, float(np.sqrt(q@q))) if h is None else h
    gr = np.zeros_like(q)
    for i in range(q.shape[0]):
        e = np.zeros_like(q); e[i] = h
        gr[i] = (-f(q + 2*e) + 8*f(q + e) - 8*f(q - e) + f(q - 2*e))/(12*h)
    return gr
def grad_of(f, q):
    """tensor part exact (quartic_grad), function parts by the exact-for-quartics stencil."""
    if f is V4_tensor: return quartic_grad(lam_rec, q)
    if f is V4_decl: return quartic_grad(lam_rec, q) + num_grad(V_dec, q)
    return num_grad(f, q)
cases = [('spectral', V4_tensor, None), ('spectral + declared window (c = 1.07 b)', V4_decl, None)]
for k in range(3):
    a1 = float(rng.uniform(-1, 1))*bM; a2 = float(rng.uniform(0.2, 1.2))*bM
    if a1 + a2 <= 0: a2 = abs(a1) + 0.3*bM
    cases.append((f'random a1 tr G^2 + a2 (tr G)^2, (a1, a2)/b = ({a1/bM:.4f}, {a2/bM:.4f})', mk_poly(a1, a2), None))
m2 = -1.0
e_rows = []; ok_stat = True; ok_sum = True; ok_ctrl = True
for name, f, _ in cases:
    QD = f(qD); QE = f(qE)
    rowc = dict(case=name, Q_D5=QD/W4, Q_E=QE/W4)
    pts = {}
    for lab, qh, Qv in (('D5', qD, QD), ('E', qE, QE)):
        rs = np.sqrt(-m2/(4*Qv)); qs = rs*qh
        g4 = grad_of(f, qs)
        gV = m2*qs + g4
        stat = float(np.linalg.norm(gV)/np.linalg.norm(g4))
        legs_ = float((PI16*Gam@qs)@g4); split_ = float(m2*(qs@(PI16*Gam)@qs))
        qc = 1.1*qs
        g4c = grad_of(f, qc)
        ctrl = float(((PI16*Gam)@qc)@(m2*qc + g4c))
        pts[lab] = dict(r=rs, stationarity=stat, legs=legs_, split=split_, sum=legs_ + split_, control_sum_1p1=ctrl,
                        w4=(yM**2*rs**2/2)**2)
        ok_stat &= stat < 1e-10
        ok_ctrl &= abs(ctrl) > 1e-6*abs(legs_)
    w4 = pts['D5']['w4']
    eta_legs = 4*(pts['E']['legs'] - pts['D5']['legs'])/w4; eta_split = 4*(pts['E']['split'] - pts['D5']['split'])/w4
    rowc.update(points=pts, eta_legs_rate=eta_legs, eta_split_rate=eta_split, eta_sum_rate=eta_legs + eta_split,
                predicted_legs=48*GSQ*QD/W4)
    ok_sum &= abs(eta_legs + eta_split) < 1e-10*abs(eta_legs) and abs(eta_legs - 48*GSQ*QD/W4) < 1e-8*abs(eta_legs)
    e_rows.append(rowc); print('Q1e', name, dict(eta_legs=eta_legs, eta_split=eta_split, sum=eta_legs + eta_split), flush=True)
show('Q1e rows', e_rows)
check('Q1e radially stationary rank-one points are stationary in all 80 directions (|grad V|/|grad V4| < 1e-10)', ok_stat)
check('Q1e one-step eta_split + eta_legs = 0 at the vacuum and eta_legs = 48 g^2 Q (1e-10 / 1e-8 relative)', ok_sum)
check('Q1e control: at 1.1 r* the leg + split change is nonzero', ok_ctrl)

# =====================================================================================================
# Q1f  Gauge-invariance form of the Casimir terms (C3)
# =====================================================================================================
C2 = eng80.C2S(g3M); gx = g3M[np.array(m80.grp)]
fdev = 0.0; first = 0.0
for k in range(3):
    q = rng.normal(size=80)
    Hs = quartic_hess(lam_rec, q); gr = quartic_grad(lam_rec, q)
    lhs = sum(gx[a]**2*float((m80.theta[a]@q)@Hs@(m80.theta[a]@q)) for a in range(len(m80.theta)))
    rhs_ = float((C2@q)@gr)
    fdev = max(fdev, abs(lhs - rhs_)/abs(rhs_))
    first = max(first, max(abs(float((m80.theta[a]@q)@gr)) for a in range(len(m80.theta)))/float(np.linalg.norm(gr)*np.linalg.norm(q)))
check('Q1f sum_a g_a^2 (theta_a q).Hess.(theta_a q) = (C2 q).grad for the tree quartic (pair form = Casimir form), 1e-10',
      fdev < 1e-10, f'{fdev:.2e}')
check('Q1f gauge invariance of the tree quartic, max |(theta_a q).grad|/(|grad||q|) < 1e-12', first < 1e-12, f'{first:.2e}')

# =====================================================================================================
# Q1g  Piece 5 at the tree vacuum: pure-H Hessian and Majorana fermion spectra equal at D5 and E
# =====================================================================================================
g_rows = {}
for name, f in (('spectral', V4_tensor), ('spectral + declared window', V4_decl)):
    out = {}
    for lab, qh in (('D5', qD), ('E', qE)):
        Qv = f(qh); rs = np.sqrt(-m2/(4*Qv)); qs = rs*qh
        if f is V4_tensor:
            Hs = m2*np.eye(80) + quartic_hess(lam_rec, qs)
        else:
            hh = 1e-3*float(np.sqrt(qs@qs)); Hd = np.zeros((80, 80))
            for i in range(80):
                e = np.zeros(80); e[i] = hh
                Hd[:, i] = (-num_grad(V_dec, qs + 2*e) + 8*num_grad(V_dec, qs + e) - 8*num_grad(V_dec, qs - e)
                            + num_grad(V_dec, qs - 2*e))/(12*hh)
            Hs = m2*np.eye(80) + quartic_hess(lam_rec, qs) + 0.5*(Hd + Hd.T)
        MF = np.tensordot(qs, Yrec, axes=(0, 0))
        out[lab] = dict(H_eigs=np.sort(np.linalg.eigvalsh(Hs[:72, :72])), phi_eigs=np.sort(np.linalg.eigvalsh(Hs[72:, 72:])),
                        F_sv=np.sort(np.linalg.svd(MF, compute_uv=False)), w=float(yM*rs/np.sqrt(2)))
    dH = float(np.max(np.abs(out['D5']['H_eigs'] - out['E']['H_eigs']))/np.max(np.abs(out['D5']['H_eigs'])))
    dF = float(np.max(np.abs(out['D5']['F_sv'] - out['E']['F_sv']))/np.max(out['D5']['F_sv']))
    w2c = out['D5']['w']**2
    g_rows[name] = dict(H_spectrum_D5_vs_E=dH, F_singular_values_D5_vs_E=dF,
                        H_eigs_D5=out['D5']['H_eigs'].round(10).tolist(),
                        phi_portal_D5_over_w2=((out['D5']['phi_eigs'] - m2)/w2c).round(12).tolist(),
                        phi_portal_E_over_w2=((out['E']['phi_eigs'] - m2)/w2c).round(12).tolist())
    tol = 1e-10 if f is V4_tensor else 1e-7
    check(f'Q1g [{name}] pure-H Hessian spectrum equal at D5 and E ({tol:g})', dH < tol, f'{dH:.2e}')
    check(f'Q1g [{name}] Majorana-fermion singular values equal at D5 and E (1e-10)', dF < 1e-10, f'{dF:.2e}')
show('Q1g rows', g_rows)

npass = sum(c['ok'] for c in OUT['checks']); ntot = len(OUT['checks'])
show('SUMMARY', f'{npass}/{ntot} checks pass; elapsed {el()} s')
print('DONE', flush=True)
