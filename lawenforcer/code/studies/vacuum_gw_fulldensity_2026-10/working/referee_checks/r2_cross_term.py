"""Referee r2: the spectral cross term from the record's 32 x 32 D_E, the portals, the flip, the mixing, the phi = 0 slice
and the bidoublet quartic, from an independent matrix construction (rcommon), then compared with the test's tensors.

Part 1 (independent): Tr D_E^4 against 2 Tr (M^dag M)^2 at random inputs; the polynomial pieces in (H, phi); the cross
term of the full trace against Tr J^2 alone; portals by polarisation at D5; kappa_flip; mixing; phi = 0 slice; the phi
quartic's minimum on the unit sphere (own random-restart optimiser) and along one doublet.
Part 2 (comparison): V_4 of the test's lam_spec, lam_X (gw_common) and lam_XF (fd23_common.exchange_tensor) at random
points against the matrix potential.
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
T0 = time.time()
OUT = {}


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


log(f'conjugation choice (conj_phi, conj_H) = {R.CHOICE}; invariance residuals {R.RESID}')
rng = np.random.default_rng(424242)

# ---------------------------------------------------------------- 1a. the Weyl mass matrix's blocks
q = rng.normal(size=72)
p = rng.normal(size=8)
x = np.concatenate([q, p])
M = R.Mw(x)
H, Phi = R.H_of(q), R.Phi_of(p)
cands = {}
for nmH, HH in (('H', H), ('conj H', np.conj(H))):
    cands['B=yM ' + nmH] = float(np.max(np.abs(M[8:, 8:] - R.YM*HH)))
for nmP, PP in (('Phi', Phi), ('conj Phi', np.conj(Phi))):
    cands['A=(yD/sqrt2)(1x' + nmP + ')'] = float(np.max(np.abs(M[:8, 8:] - (R.YD/np.sqrt(2))*np.kron(np.eye(4), PP))))
cands['symmetric'] = float(np.max(np.abs(M - M.T)))
cands['M[:8,:8] = 0'] = float(np.max(np.abs(M[:8, :8])))
log(f'1a. blocks of M(x) (max abs deviation): {cands}')
OUT['blocks'] = cands

# ---------------------------------------------------------------- 1b. Tr D_E^4 against the Weyl full trace
def trD4(phi_DE, H_DE):
    D = R.RC.D_E(phi_DE, H_DE)
    D2 = D @ D
    return float(np.real(np.trace(D2 @ D2)))


best = None
for cp in (False, True):
    for chh in (False, True):
        devs = []
        for _ in range(6):
            q = rng.normal(size=72)
            p = rng.normal(size=8)
            x = np.concatenate([q, p])
            H, Phi = R.H_of(q), R.Phi_of(p)
            phD = (R.YD/np.sqrt(2))*(np.conj(Phi) if cp else Phi)
            HD = R.YM*(np.conj(H) if chh else H)
            devs.append(trD4(phD, HD)/R.pieces(x)[0])
        spread = max(devs) - min(devs)
        log(f'1b. D_E(phi = (yD/sqrt2){"conj " if cp else ""}Phi, H = yM {"conj " if chh else ""}H): '
            f'Tr D^4 / Tr(M^dag M)^2 = {np.round(devs, 12).tolist()}')
        if best is None or spread < best[0]:
            best = (spread, cp, chh, devs)
OUT['trD4_over_full_trace'] = dict(spread=best[0], conj_phi=best[1], conj_H=best[2], ratios=best[3])
log(f'    best mapping: conj_phi {best[1]}, conj_H {best[2]}: ratio {np.mean(best[3]):.15f} (spread {best[0]:.1e})')
cpb, chb = best[1], best[2]

# polynomial pieces in (s, t): Tr D_E(s phi, t H)^4 = a s^4 + c s^2 t^2 + e t^4, at random H and phi
rows = []
for _ in range(4):
    q = rng.normal(size=72)
    p = rng.normal(size=8)
    H, Phi = R.H_of(q), R.Phi_of(p)
    phD = (R.YD/np.sqrt(2))*(np.conj(Phi) if cpb else Phi)
    HD = R.YM*(np.conj(H) if chb else H)
    a = trD4(phD, 0*HD)
    e = trD4(0*phD, HD)
    c = trD4(phD, HD) - a - e
    x = np.concatenate([q, p])
    xq, xp = np.concatenate([q, 0*p]), np.concatenate([0*q, p])
    full = R.pieces(x)
    fq, fp = R.pieces(xq), R.pieces(xp)
    # Weyl pieces of the cross term: (full) - (H only) - (phi only), for Tr P^2, Tr J^2, Tr J_L^2, 2 Tr O O^dag
    cross = [full[i] - fq[i] - fp[i] for i in range(4)]
    # 4 Tr(B^dag B A^dag A) directly
    Mx = R.Mw(x)
    A_, B_ = Mx[:8, 8:], Mx[8:, 8:]
    tBA = float(np.real(np.trace(B_.conj().T @ B_ @ A_.conj().T @ A_)))
    rows.append(dict(DE_cross_over_DE_H=c/e, Weyl_cross_over_Weyl_H=cross[0]/fq[0], DE_c_over_2Weyl_cross=c/(2*cross[0]),
                     cross_TrJ2=cross[1]/tBA, cross_TrJL2=cross[2]/tBA, cross_2TrOO=cross[3]/tBA, cross_full=cross[0]/tBA,
                     DE_phi4_over_2Weyl_phi4=a/(2*fp[0]), DE_H4_over_2Weyl_H4=e/(2*fq[0])))
for r in rows:
    log('1b. pieces: ' + ', '.join(f'{k} {v:.12f}' for k, v in r.items()))
OUT['pieces'] = rows

# ---------------------------------------------------------------- 1c. portals at D5, mixing, kappa_flip
grid = [1.00, 1.01, 1.02, 1.03, 1.05, 1.07, 1.10, 1.13, 1.1425, 8/7]
iu = [i - 72 for i in R.PHI_U]
idd = [i - 72 for i in R.PHI_D]
Ks = R.portal_matrix(R.V_spec, R.XD5)
Kxh = R.portal_matrix(R.X_H, R.XD5)
Kxf = R.portal_matrix(R.X_FD, R.XD5)


def summ(K):
    return dict(k_u=float(np.mean(np.linalg.eigvalsh(K[np.ix_(iu, iu)]))),
                k_d=float(np.mean(np.linalg.eigvalsh(K[np.ix_(idd, idd)]))),
                spread_u=float(np.ptp(np.linalg.eigvalsh(K[np.ix_(iu, iu)]))),
                spread_d=float(np.ptp(np.linalg.eigvalsh(K[np.ix_(idd, idd)]))),
                mixing=float(np.max(np.abs(K[np.ix_(iu, idd)]))))


ss, sh, sf = summ(Ks), summ(Kxh), summ(Kxf)
log(f'1c. spectral portal at D5 (unit T): {ss}; 8b k_u = {8*R.B*ss["k_u"]:.12f}, 8b k_d = {8*R.B*ss["k_d"]:.3e}')
log(f'    record exchange (H only) per unit kappa: {sh}')
log(f'    full-density exchange per unit kappa: {sf}; 8b k_u {8*R.B*sf["k_u"]:+.12f}, 8b k_d {8*R.B*sf["k_d"]:+.12f}')
# pieces of the spectral portal: b Tr J^2, b Tr J_L^2, 2b Tr O O^dag
pk = {}
for nm, idx in (('b Tr J^2', 1), ('b Tr J_L^2', 2), ('2b Tr O O^dag', 3)):
    pk[nm] = 8*R.B*summ(R.portal_matrix(lambda z, i=idx: R.B*R.pieces(z)[i], R.XD5))['k_u']
log(f'    8b k_u by piece: {pk}')
kf = (ss['k_u'] - ss['k_d'])/(sf['k_d'] - sf['k_u'])
log(f'    kappa_flip (k_u = k_d, full density) = {kf:.12f}; record model: k_d - k_u = {ss["k_d"] - ss["k_u"]:+.6f} '
    f'+ kappa x {sh["k_d"] - sh["k_u"]:+.3e} (no flip)')
tab = []
for k in grid:
    ku, kd = ss['k_u'] + k*sf['k_u'], ss['k_d'] + k*sf['k_d']
    tab.append(dict(kappa=k, k_u=ku, k_d=kd, ku_closed=(4 - k)/(8*R.B), kd_closed=k/(8*R.B), ratio=kd/ku,
                    mix=float(np.max(np.abs((Ks + k*Kxf)[np.ix_(iu, idd)])))))
dev = max(max(abs(r['k_u'] - r['ku_closed']), abs(r['k_d'] - r['kd_closed'])) for r in tab)*8*R.B
log(f'    grid: max |k - closed form| x 8b = {dev:.2e}; k_d/k_u at 1, 1.07, 8/7: '
    f'{tab[0]["ratio"]:.6f}, {tab[5]["ratio"]:.6f}, {tab[-1]["ratio"]:.6f}; max mixing {max(r["mix"] for r in tab):.1e}')
OUT['portals'] = dict(spec=ss, exch_H=sh, exch_FD=sf, pieces_8b_ku=pk, kappa_flip=kf, grid=tab, closed_dev=dev)

# ---------------------------------------------------------------- 1d. the phi = 0 slice
dmax = 0.0
for _ in range(20):
    q = rng.normal(size=72)
    xq = np.concatenate([q, np.zeros(8)])
    dmax = max(dmax, abs(R.X_FD(xq) - R.X_H(xq))/abs(R.X_H(xq)))
log(f'1d. phi = 0 slice: max |X_FD - X_H| / |X_H| over 20 random q = {dmax:.2e}')
OUT['phi0_slice'] = dmax

# ---------------------------------------------------------------- 1e. the bidoublet's own quartic
def V4phi(p, kap, model):
    return R.V4(np.concatenate([np.zeros(72), p]), kap, model)


def formula(p, kap, model):
    Phi = R.Phi_of(p)
    ev = np.linalg.eigvalsh(Phi.conj().T @ Phi)
    a_, c_ = ev[1], ev[0]
    if model == 'FD':
        return R.GSQ/16*(4*(a_*a_ + c_*c_) - kap*(a_ - c_)**2)
    return R.GSQ/4*(a_*a_ + c_*c_)


ph = []
for model in ('FD', 'Honly'):
    for kap in (1.00, 1.07, 1.1425):
        fdev = max(abs(V4phi(p_, kap, model) - formula(p_, kap, model))/formula(p_, kap, model)
                   for p_ in rng.normal(size=(10, 8)))
        best_v = None
        for _ in range(30):
            p0 = rng.normal(size=8)
            r = minimize(lambda z: V4phi(z/np.linalg.norm(z), kap, model), p0, method='BFGS', options=dict(gtol=1e-12))
            v = V4phi(r.x/np.linalg.norm(r.x), kap, model)
            if best_v is None or v < best_v[0]:
                best_v = (v, r.x/np.linalg.norm(r.x))
        sv = np.linalg.svd(R.Phi_of(best_v[1]), compute_uv=False)
        eu = np.zeros(8)
        eu[0] = 1.0
        ph.append(dict(model=model, kappa=kap, min=best_v[0], g2_over_8=R.GSQ/8, sv=sv.tolist(),
                       along_up=V4phi(eu, kap, model),
                       closed_along=(R.GSQ/16*(4 - kap) if model == 'FD' else R.GSQ/4), formula_dev=fdev))
        log(f'1e. {model} kappa {kap}: phi-sphere min {best_v[0]:.12f} (g^2/8 = {R.GSQ/8:.12f}; Phi sv '
            f'{np.round(sv, 6).tolist()}); along phi_u {ph[-1]["along_up"]:.12f} (closed {ph[-1]["closed_along"]:.12f}); '
            f'formula deviation {fdev:.1e}')
OUT['phi_quartic'] = ph

# ---------------------------------------------------------------- 1f. the plane scalars at mu0 and the tv_A closed forms
W = HERE.parent
A = json.loads((W/'tv_A_run1.json').read_text(encoding='utf-8'))
worst = 0.0
for row in A['rows']:
    kap, model = row['kappa'], row['model']
    Vf = lambda z, k=kap, m=model: R.V4(z, k, m)  # noqa: E731
    Q = Vf(R.XD5)
    K = R.portal_matrix(Vf, R.XD5)
    ku = float(np.mean(np.linalg.eigvalsh(K[np.ix_(iu, iu)])))
    du = Vf(R.E_U)
    Qr = Vf(R.XD5R)
    Kr = R.portal_matrix(Vf, R.XD5R)
    kur = float(np.mean(np.linalg.eigvalsh(Kr[np.ix_(iu, iu)])))
    ratio = ku*ku/(16*Q*du)
    closed = (4 - kap)/(8 - 7*kap) if model == 'FD' else 4/(8 - 7*kap)
    sc = row['scalars']
    d_ = max(abs(Q - sc['Q'])/abs(sc['Q']), abs(ku - sc['k_u'])/abs(sc['k_u']), abs(du - sc['d_u'])/abs(sc['d_u']),
             abs(Qr - sc['Q_rot'])/abs(sc['Q_rot']), abs(kur - sc['k_u_rot'])/max(abs(sc['k_u_rot']), 1e-300) if
             abs(sc['k_u_rot']) > 0 else abs(kur), abs(ratio - closed)/closed, abs(ratio - row['tuned']['ratio'])/closed,
             abs(Q - (1 - 7*kap/8)/R.B)/abs(Q))
    worst = max(worst, d_)
    if kap in (1.0, 1.07, 1.1, 1.1425):
        log(f'1f. {model} kappa {kap}: Q {Q:.10e} k_u {ku:.10e} d_u {du:.10e} Q_rot {Qr:.10e} k_u_rot {kur:+.3e} '
            f'ratio {ratio:.10f} closed {closed:.10f}')
log(f'1f. all 32 rows of tv_A: max relative deviation (mine vs theirs vs closed forms) = {worst:.2e}')
OUT['tvA_dev'] = worst

# ---------------------------------------------------------------- 2. the test's tensors against the matrix potential
log('2. building the record tensors (gw_common.setup_engine) and lam_XF (fd23_common.exchange_tensor) ...')
WORK = HERE.parent
sys.path.insert(0, str(WORK))
import fd23_common as F23  # noqa: E402  (verifies the S23, S1, BD and GW prefixes on import)
E = F23.GC.setup_engine()
lam_spec, lam_X, Y0t = E['lam_spec'], E['lam_X'], E['Y0']
log(f'   record Y0 equals mine: {bool(np.array_equal(Y0t, R.Y0))} (choice {E["choice"]})')
del E
lXF = F23.exchange_tensor(Y0t)


def V4t(lam, z):
    zz = np.kron(z, z)
    return float(zz @ (lam.reshape(6400, 6400) @ zz))/24


dev2 = dict(spec=0.0, X_H=0.0, X_FD=0.0)
for _ in range(8):
    z = rng.normal(size=80)
    dev2['spec'] = max(dev2['spec'], abs(V4t(lam_spec, z) - R.V_spec(z))/abs(R.V_spec(z)))
    dev2['X_H'] = max(dev2['X_H'], abs(V4t(lam_X, z) - R.X_H(z))/abs(R.X_H(z)))
    dev2['X_FD'] = max(dev2['X_FD'], abs(V4t(lXF, z) - R.X_FD(z))/abs(R.X_FD(z)))
log(f'2. tensors vs matrices at 8 random points (relative): {dev2}')
# the batched gradient against finite differences (for the multi-starts in r4)
z = rng.normal(size=(80, 2))*0.3
gd = 0.0
for model in ('Honly', 'FD'):
    V0, G0 = R.V4_grad_batch(z, 1.07, model, extra_phi4=0.01)
    for i in range(80):
        dz = np.zeros((80, 2))
        dz[i] = 1e-6
        Vp, _ = R.V4_grad_batch(z + dz, 1.07, model, extra_phi4=0.01)
        Vm, _ = R.V4_grad_batch(z - dz, 1.07, model, extra_phi4=0.01)
        gd = max(gd, float(np.max(np.abs((Vp - Vm)/2e-6 - G0[i]))/np.max(np.abs(G0))))
    vb = R.V4_grad_batch(z, 1.07, model)[0]
    vs = [R.V4(z[:, j], 1.07, model) for j in range(2)]
    log(f'   batched V4 vs pointwise ({model}): {np.max(np.abs(vb - vs)/np.abs(vs)):.2e}')
log(f'   batched gradient vs central differences: {gd:.2e}')
OUT['tensor_dev'] = dev2
OUT['grad_dev'] = gd
(HERE/'r2_cross_term.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
