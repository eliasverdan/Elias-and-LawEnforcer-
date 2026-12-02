"""Stage E: one-loop effective potential of the constrained (cone) sigma model versus the linear model."""
import sys, pathlib, json, hashlib, types
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'_deps'))
sys.argv = ['coupled_running.py', '0.28', '0.25', '-14', '--validate-only']
ns = {'__file__': str(HERE/'coupled_running.py'), '__name__': 'cr_ns'}
try:
    exec(compile((HERE/'coupled_running.py').read_text(encoding='utf-8'), 'coupled_running.py', 'exec'), ns)
except SystemExit:
    pass
cr = types.SimpleNamespace(**ns)
import numpy as np
from scipy.linalg import eigh, expm
O = HERE.parent/'results'
checks = {}; record = {}
def dump():
    O.joinpath('cone_sigma_model.json').write_text(json.dumps(dict(record, checks=checks), indent=2, default=str), encoding='utf-8')
def check(name, ok):
    checks[name] = bool(ok); print(name, 'PASS' if ok else 'FAIL', flush=True); dump()
    if not ok: raise AssertionError(name)
def show(name, val):
    record[name] = val; print(name, '=', val, flush=True); dump()
proto = (HERE.parent/'RESULTS_2026-09-22_cone_sigma_model.md').read_bytes()
marker = b'(Results follow below; nothing above this line was edited after the run.)'
show('frozen_prefix_sha256', hashlib.sha256(proto[:proto.index(marker)+len(marker)]).hexdigest())
show('source_sha256', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())

nS, eng, Hbasis, lam0, Y0, g0, G0SQ, PI16 = cr.nS, cr.eng, cr.Hbasis, cr.lam0, cr.Y0, cr.g0, cr.G0SQ, cr.PI16
theta = np.array(cr.ps_theta); gx = np.array([g0, g0, g0])[eng.grp]
L = lam0.reshape(nS*nS, nS*nS)
T4, T2 = cr.su(4), cr.su(2)

def Ex(i, a):
    M = np.zeros((4, 2), complex); M[i, a] = 1; return M
EXb = [ph*Ex(i, a) for i in range(4) for a in range(2) for ph in (1, 1j)]
def dcomp(X, Y):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2): H[2*I+a, 2*J+b] = Y[J, a]*X[I, b] + X[J, a]*Y[I, b]
    return H
def Hcoords(H): return np.array([2*np.real(np.trace(E.conj().T@H)) for E in Hbasis])
def Xof_x(x): return sum(x[a]*EXb[a] for a in range(16))
def x_of_X(X): return np.array([np.real(np.sum(np.conj(EXb[a])*X)) for a in range(16)])
def Q_of(x, qphi): return np.concatenate([Hcoords(dcomp(Xof_x(x), Xof_x(x))/2), qphi])
KF = np.zeros((nS, 20, 20))
for a in range(16):
    for b in range(16): KF[:72, a, b] = Hcoords(dcomp(EXb[a], EXb[b]))
def jacobian(x):
    X = Xof_x(x); J = np.zeros((nS, 20))
    for a in range(16): J[:72, a] = Hcoords(dcomp(X, EXb[a]))
    J[72:, 16:] = np.eye(4); return J
check('E0_x_coordinates_roundtrip', np.max(np.abs(x_of_X(Xof_x(np.arange(16.0))) - np.arange(16.0))) < 1e-12)
def V_derivs(Q):
    VAB = 0.5*(L@np.kron(Q, Q)).reshape(nS, nS); VA = VAB@Q/3; V = float(Q@VAB@Q/12)
    return V, VA, VAB
def cone_data(x, qphi):
    Q = Q_of(x, qphi); J = jacobian(x); G = J.T@J
    V, VA, VAB = V_derivs(Q)
    KV = np.einsum('A,Aab->ab', VA, KF)
    naive = J.T@VAB@J + KV
    Ginv = np.linalg.inv(G)
    Gam = np.einsum('de,Ae,Aab->dab', Ginv, J, KF)
    dV = J.T@VA
    cov = naive - np.einsum('dab,d->ab', Gam, dV)
    return dict(Q=Q, J=J, G=G, V=V, VA=VA, VAB=VAB, naive=naive, cov=cov, Gam=Gam, Ginv=Ginv, dV=dV)

# ---------------- E1: geometry checks ----------------
rng = np.random.default_rng(5)
x0 = rng.normal(size=16); p0 = rng.normal(size=4)
D = cone_data(x0, p0)
dG = np.einsum('Aac,Ab->cab', KF, D['J']) + np.einsum('Aa,Abc->cab', D['J'], KF)      # dG[c,a,b] = d_c G_ab
Gam_low = 0.5*(np.einsum('aeb->eab', dG) + np.einsum('bae->eab', dG) - np.einsum('eab->eab', dG))  # Gamma_{e a b}
Gam2 = np.einsum('de,eab->dab', D['Ginv'], Gam_low)
check('E1_gauss_formula_christoffel', np.max(np.abs(Gam2 - D['Gam'])) < 1e-9)
compat = dG - np.einsum('dca,db->cab', D['Gam'], D['G']) - np.einsum('dcb,ad->cab', D['Gam'], D['G'])
check('E1_metric_compatibility', np.max(np.abs(compat)) < 1e-9)
# isometry: random gauge transformation of the background
eps = 0.3*rng.normal(size=21)
U4 = expm(sum(eps[i]*cr.anti(T4[i]) for i in range(15))); UL = expm(sum(eps[15+i]*cr.anti(T2[i]) for i in range(3))); UR = expm(sum(eps[18+i]*cr.anti(T2[i]) for i in range(3)))
X0 = Xof_x(x0); Phi0 = sum(p0[k]*cr.Qb[k] for k in range(4))
X1 = U4@X0@UR.T; Phi1 = UL@Phi0@UR.conj().T
p1 = np.array([0.5*np.real(np.trace(cr.Qb[k].conj().T@Phi1)) for k in range(4)])
check('E1_phi_stays_quaternionic', np.max(np.abs(sum(p1[k]*cr.Qb[k] for k in range(4)) - Phi1)) < 1e-12)
D1 = cone_data(x_of_X(X1), p1)
ev0 = eigh(D['cov'], D['G'], eigvals_only=True); ev1 = eigh(D1['cov'], D1['G'], eigvals_only=True)
check('E1_covariant_spectrum_gauge_invariant', np.max(np.abs(ev0 - ev1)) < 1e-8*max(1, np.max(np.abs(ev0))))
nv0 = eigh(D['naive'], D['G'], eigvals_only=True); nv1 = eigh(D1['naive'], D1['G'], eigvals_only=True)
show('E1_naive_spectrum_change_under_gauge_transformation', float(np.max(np.abs(nv0 - nv1))))
show('E1_christoffel_correction_relative_size', float(np.linalg.norm(D['cov'] - D['naive'])/np.linalg.norm(D['cov'])))
show('E1_tree_value_and_transformed', (D['V'], D1['V']))
check('E1_tree_value_invariant', abs(D['V'] - D1['V']) < 1e-9*abs(D['V']))  # run-2 repair: relative tolerance (V is O(1e5) at a Gaussian random point)

# ---------------- E2: tree potential, vector and fermion masses on the cone ----------------
w = float(p0@p0); XX = X0.conj().T@X0; z = float(np.real(np.trace(XX))); d = float(np.real(np.linalg.det(XX)))
closed = G0SQ/8*w*w + G0SQ*w*z*z + 8*G0SQ*(z*z - 2*d)**2
check('E2_tree_closed_form_on_cone', abs(D['V'] - closed) < 1e-9*max(1, closed))
def vector_masses(Q):
    tq = theta@Q; return np.linalg.eigvalsh((gx[:, None]*gx[None, :])*(tq@tq.T))
kx = []
for i in range(21):
    if i < 15: dX = cr.anti(T4[i])@X0; dPhi = np.zeros((2, 2))
    elif i < 18: dX = np.zeros((4, 2)); dPhi = cr.anti(T2[i-15])@Phi0
    else: dX = X0@cr.anti(T2[i-18]).T; dPhi = -Phi0@cr.anti(T2[i-18])
    kx.append(np.concatenate([x_of_X(dX), [0.5*np.real(np.trace(cr.Qb[k].conj().T@dPhi)) for k in range(4)]]))
kx = np.array(kx)
MV_cone = (gx[:, None]*gx[None, :])*(kx@D['G']@kx.T)
tq = theta@D['Q']; MV_lin = (gx[:, None]*gx[None, :])*(tq@tq.T)
check('E2_vector_masses_pullback_equals_linear', np.max(np.abs(MV_cone - MV_lin)) < 1e-9*max(1.0, np.max(np.abs(MV_lin))))
def fermion_masses(Q):
    MF = np.tensordot(Q, Y0, axes=(0, 0)); return np.linalg.eigvalsh(MF.conj().T@MF)
show('E2_sample_fermion_masses_squared', [round(float(v), 6) for v in fermion_masses(D['Q'])])

# ---------------- effective potential machinery ----------------
def spectra(x, qphi):
    Dd = cone_data(x, qphi)
    return dict(V=Dd['V'], cone=eigh(Dd['cov'], Dd['G'], eigvals_only=True), naive=eigh(Dd['naive'], Dd['G'], eigvals_only=True),
                lin=np.linalg.eigvalsh(Dd['VAB']), vec=vector_masses(Dd['Q']), fer=fermion_masses(Dd['Q']), Q=Dd['Q'])
def str4(ms, mv, mf): return float(np.sum(ms**2) + 3*np.sum(mv**2) - 2*np.sum(mf**2))
def finite(ms, mv, mf):
    def f(m2, n, c):
        m2 = m2[np.abs(m2) > 1e-12]; return float(np.sum(n*m2**2*(np.log(np.abs(m2)) - c)))
    return f(ms, 1, 1.5) + f(mv, 3, 5/6) + f(mf, -2, 1.5)
def veff(V, ms, mv, mf, t): return V + finite(ms, mv, mf)/(64*np.pi**2) + t*str4(ms, mv, mf)/(32*np.pi**2)
def unit_cone_point(X, qphi):
    """Scale (X, phi) -> (s^{1/2} X, s phi) so that ||Q|| = 1."""
    Q = Q_of(x_of_X(X), qphi); n2 = float(Q@Q)
    # ||Q||^2 = 2||H||^2 + |phi|^2 scales as s^2 for both parts, so the scaling is exact
    s = 1/np.sqrt(n2); return x_of_X(np.sqrt(s)*X), s*qphi

# ---------------- E3/E4: shape family on the cone ----------------
deltas = [0.0] + [k/100 for k in range(1, 26)]
def X_of_delta(delta):
    if delta == 0: y2 = 0.0
    else: y2 = ((1-2*delta) - np.sqrt(max(0.0, 1-4*delta)))/(2*delta)
    X = np.zeros((4, 2), complex); X[3, 0] = 1.0; X[0, 1] = np.sqrt(y2); return X
fam = []
for dl in deltas:
    xx, pp = unit_cone_point(X_of_delta(dl), np.zeros(4)); sp = spectra(xx, pp)
    fam.append(dict(delta=dl, V=sp['V'], S_cone=str4(sp['cone'], sp['vec'], sp['fer']), S_naive=str4(sp['naive'], sp['vec'], sp['fer']),
                    S_lin=str4(sp['lin'], sp['vec'], sp['fer']), Ssc_cone=float(np.sum(sp['cone']**2)), Ssc_lin=float(np.sum(sp['lin']**2)),
                    fin_cone=finite(sp['cone'], sp['vec'], sp['fer']), fin_lin=finite(sp['lin'], sp['vec'], sp['fer']),
                    cone_eigs=[round(float(v), 6) for v in sp['cone']]))
check('E3_shape_family_finite', all(np.isfinite(f['S_cone']) for f in fam))
show('E3_family_delta_V_Scone_Snaive_Slin', [(f['delta'], round(f['V'], 6), round(f['S_cone'], 6), round(f['S_naive'], 6), round(f['S_lin'], 6)) for f in fam])
show('E3_rank_one_cone_scalar_masses_squared_unit_Q', fam[0]['cone_eigs'])
show('E3_spread_cone_scalar_masses_squared_unit_Q', fam[-1]['cone_eigs'])
# quadratic fit of S(delta) on the unit-Q family (z fixed): S = A + B delta + C delta^2 ?
A = np.array([[1, f['delta'], f['delta']**2] for f in fam]);
for key in ('Ssc_cone', 'Ssc_lin'):
    vals = np.array([f[key] for f in fam]); c = np.linalg.lstsq(A, vals, rcond=None)[0]; res = float(np.max(np.abs(A@c - vals))/np.max(np.abs(vals)))
    show(f'E5_quadratic_fit_in_delta_{key}_A_B_C_residual', ([float(v) for v in c], res))
def crossing_and_unbounded(Skey):
    V0, S0 = fam[0]['V'], fam[0][Skey]; tcs = []; ok = True
    for f in fam[1:]:
        dV = f['V'] - V0; dS = f[Skey] - S0
        if dS >= 0: ok = False; break
        tcs.append(32*np.pi**2*dV/(-dS) if dV < 0 else 0.0)   # threshold t_delta (negative)
    tc = min(tcs) if ok else None
    tun = max((-32*np.pi**2*f['V']/f[Skey]) if f[Skey] > 0 else -np.inf for f in fam)
    return tc, tun
tc_cone, tun_cone_fam = crossing_and_unbounded('S_cone'); tc_lin, tun_lin_fam = crossing_and_unbounded('S_lin')
show('E4_cone_leading_log_t_c', tc_cone); show('E4_cone_family_t_unbounded', tun_cone_fam)
show('E5_linear_leading_log_t_c', tc_lin); show('E5_linear_family_t_unbounded', tun_lin_fam)

# ---------------- unboundedness search over other directions ----------------
dirs = []
for _ in range(300):
    X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)); pp = rng.normal(size=4)*rng.choice([0.0, 1.0]); dirs.append(('random', X, pp))
dirs.append(('doublet', np.zeros((4, 2), complex) + 1e-6*Ex(3, 0), np.array([1.0, 0, 0, 0])))
dirs.append(('rank_one_plus_doublet', Ex(3, 0), np.array([1.0, 0, 0, 0])))
dirs.append(('spread_plus_doublet', Ex(3, 0) + Ex(0, 1), np.array([1.0, 0, 0, 0])))
tun = {'cone': (-np.inf, None), 'lin': (-np.inf, None)}
for name, X, pp in dirs:
    xx, p2 = unit_cone_point(X, pp); sp = spectra(xx, p2)
    for key, ms in (('cone', sp['cone']), ('lin', sp['lin'])):
        S = str4(ms, sp['vec'], sp['fer'])
        if S > 0:
            t_ = -32*np.pi**2*sp['V']/S
            if t_ > tun[key][0]: tun[key] = (t_, name if name != 'random' else 'random:' + ','.join(f'{v:.2f}' for v in np.linalg.svd(X, compute_uv=False)))
show('E4_cone_t_unbounded_all_directions', tun['cone']); show('E5_linear_t_unbounded_cone_directions', tun['lin'])
# linear model's off-cone maximally spread direction (not available to the cone model)
Hspread = np.eye(8, dtype=complex); Qs = np.concatenate([Hcoords(Hspread), np.zeros(4)]); Qs /= np.linalg.norm(Qs)
Vs, VAs, VABs = V_derivs(Qs); Slin_spread = str4(np.linalg.eigvalsh(VABs), vector_masses(Qs), fermion_masses(Qs))
show('E5_linear_offcone_spread_decuplet_V_S_t_unbounded', (Vs, Slin_spread, -32*np.pi**2*Vs/Slin_spread if Slin_spread > 0 else None))
t_unb_cone = max(tun_cone_fam, tun['cone'][0]); t_unb_lin_all = max(tun_lin_fam, tun['lin'][0], -32*np.pi**2*Vs/Slin_spread if Slin_spread > 0 else -np.inf)
show('E4_cone_t_unbounded_overall', t_unb_cone); show('E5_linear_t_unbounded_overall', t_unb_lin_all)

# ---------------- fixed-order check at t_c (and at a few t) ----------------
def fixed_order_table(key, tlist):
    out = []
    for t in tlist:
        row = [veff(f['V'], None, None, None, 0) for f in []]
        vals = [f['V'] + f['fin_'+key]/(64*np.pi**2) + t*f['S_'+key]/(32*np.pi**2) for f in fam]
        out.append(dict(t=t, V_rank_one=vals[0], V_min_over_family=min(vals), delta_at_min=deltas[int(np.argmin(vals))], rank_one_preferred=bool(vals[0] <= min(vals) + 1e-15)))
    return out
tl = [0.0, -0.5, -1.0, -1.5, -2.0, -3.0, -4.0] + ([tc_cone] if tc_cone is not None else [])
show('E4_cone_fixed_order_table', fixed_order_table('cone', tl))
show('E5_linear_fixed_order_table', fixed_order_table('lin', [0.0, -1.0, -2.0, -3.0]))
verdict = None
if tc_cone is None: verdict = 'FAIL: no leading-log crossing on the cone (some spread delta keeps S(delta) >= S(0))'
elif tc_cone <= t_unb_cone: verdict = 'FAIL: unboundedness (t_unb = %.3f) before the crossing (t_c = %.3f)' % (t_unb_cone, tc_cone)
else:
    fo = fixed_order_table('cone', [tc_cone])[0]
    verdict = ('PASS' if fo['rank_one_preferred'] and fo['V_min_over_family'] > 0 else 'FAIL: fixed-order check contradicts leading log') + \
              ': t_c = %.3f (Lambda/mu = %.2f), t_unb = %.3f' % (tc_cone, np.exp(-tc_cone), t_unb_cone)
checks['E4_physical_cone_shape_selection'] = verdict.startswith('PASS'); dump()
show('E4_verdict', verdict)
print('STAGE E DONE', flush=True)
