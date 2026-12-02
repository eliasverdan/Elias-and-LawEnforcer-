"""Stage F: RG-improved one-loop flow of the constrained (cone) model potential v(delta; t) with running metric."""
import sys, pathlib, json, hashlib, types
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'_deps'))
_args = [a for a in sys.argv[1:] if not a.startswith('--')]
G0SQ_ARG = float(_args[0]) if _args else 0.28
TAG = 'g%.2f' % G0SQ_ARG
sys.argv = ['coupled_running.py', str(G0SQ_ARG), '0.25', '-14', '--validate-only']
ns = {'__file__': str(HERE/'coupled_running.py'), '__name__': 'cr_ns'}
try:
    exec(compile((HERE/'coupled_running.py').read_text(encoding='utf-8'), 'coupled_running.py', 'exec'), ns)
except SystemExit:
    pass
cr = types.SimpleNamespace(**ns)
import numpy as np
from scipy.linalg import eigh
O = HERE.parent/'results'
checks = {}; record = {}
def dump():
    O.joinpath(f'cone_rg_flow_{TAG}.json').write_text(json.dumps(dict(record, checks=checks), indent=2, default=str), encoding='utf-8')
def check(name, ok):
    checks[name] = bool(ok); print(name, 'PASS' if ok else 'FAIL', flush=True); dump()
    if not ok: raise AssertionError(name)
def show(name, val):
    record[name] = val; print(name, '=', val, flush=True); dump()
proto = (HERE.parent/'RESULTS_2026-09-22_cone_rg_flow.md').read_bytes()
marker = b'(Results follow below; nothing above this line was edited after the run.)'
show('frozen_prefix_sha256', hashlib.sha256(proto[:proto.index(marker)+len(marker)]).hexdigest())
show('source_sha256', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())

nS, eng, Hbasis, lam0, Y0, g0, G0SQ, PI16 = cr.nS, cr.eng, cr.Hbasis, cr.lam0, cr.Y0, cr.g0, cr.G0SQ, cr.PI16
theta = np.array(cr.ps_theta); grp = eng.grp
show('inputs', dict(g0sq=G0SQ))

# ---------------- cone geometry ----------------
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
KH = np.zeros((72, 16, 16))
for a in range(16):
    for b in range(16): KH[:, a, b] = Hcoords(dcomp(EXb[a], EXb[b]))
def jacH(x):
    X = Xof_x(x); J = np.zeros((72, 16))
    for a in range(16): J[:, a] = Hcoords(dcomp(X, EXb[a]))
    return J
def sextet_part(H):
    S = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2): S[2*I+a, 2*J+b] = (H[2*I+a, 2*J+b] - H[2*I+b, 2*J+a])/2
    return S
P6 = np.array([Hcoords(sextet_part(E)) for E in Hbasis]).T
P10 = np.eye(72) - P6
check('F2_projectors_complementary_idempotent', np.max(np.abs(P6@P6 - P6)) < 1e-12 and np.max(np.abs(P6 - P6.T)) < 1e-12)
check('F2_projectors_commute_with_gauge_action', max(np.max(np.abs(th[:72, :72]@P6 - P6@th[:72, :72])) for th in theta) < 1e-12)
show('F2_sextet_dimension', int(round(np.trace(P6))))

# ---------------- invariants and exact derivatives ----------------
def invariant_derivs(x):
    X = Xof_x(x); Q = X.conj().T@X
    Qa = [EXb[a].conj().T@X + X.conj().T@EXb[a] for a in range(16)]
    Qab = [[EXb[a].conj().T@EXb[b] + EXb[b].conj().T@EXb[a] for b in range(16)] for a in range(16)]
    z = float(np.real(np.trace(Q))); z_a = np.array([np.real(np.trace(q)) for q in Qa]); z_ab = np.array([[np.real(np.trace(Qab[a][b])) for b in range(16)] for a in range(16)])
    d = float(np.real(Q[0, 0]*Q[1, 1] - Q[0, 1]*Q[1, 0]))
    d_a = np.array([np.real(Qa[a][0, 0]*Q[1, 1] + Q[0, 0]*Qa[a][1, 1] - Qa[a][0, 1]*Q[1, 0] - Q[0, 1]*Qa[a][1, 0]) for a in range(16)])
    d_ab = np.zeros((16, 16))
    for a in range(16):
        for b in range(16):
            d_ab[a, b] = np.real(Qab[a][b][0, 0]*Q[1, 1] + Qa[a][0, 0]*Qa[b][1, 1] + Qa[b][0, 0]*Qa[a][1, 1] + Q[0, 0]*Qab[a][b][1, 1]
                                 - Qab[a][b][0, 1]*Q[1, 0] - Qa[a][0, 1]*Qa[b][1, 0] - Qa[b][0, 1]*Qa[a][1, 0] - Q[0, 1]*Qab[a][b][1, 0])
    return z, z_a, z_ab, d, d_a, d_ab

class Node:
    """All t-independent data at a cone point."""
    def __init__(self, x):
        self.x = x; z, z_a, z_ab, d, d_a, d_ab = invariant_derivs(x)
        self.z = z; self.delta = d/z**2
        self.z_a, self.z_ab = z_a, z_ab
        self.del_a = d_a/z**2 - 2*d*z_a/z**3
        self.del_ab = d_ab/z**2 - 2*np.outer(d_a, z_a)/z**3 - 2*np.outer(z_a, d_a)/z**3 - 2*d*z_ab/z**3 + 6*d*np.outer(z_a, z_a)/z**4
        J = jacH(x); self.J = J
        self.G10 = J.T@P10@J; self.G6 = J.T@P6@J
        self.A10 = np.tensordot(P10@J, KH, axes=([0], [0])); self.A6 = np.tensordot(P6@J, KH, axes=([0], [0]))   # (16e, 16a, 16b)
        X = Xof_x(x); H = dcomp(X, X)/2; self.Q = np.concatenate([Hcoords(H), np.zeros(4)])
        tq = theta@self.Q; tqH = tq[:, :72]
        self.T10 = tqH@P10@tqH.T; self.T6 = tqH@P6@tqH.T
        self.hh = np.linalg.eigvalsh(H.conj().T@H)
    def potential_derivs(self, v, vp, vpp):
        z, z_a, z_ab, del_a, del_ab = self.z, self.z_a, self.z_ab, self.del_a, self.del_ab
        V = z**4*v; V_a = 4*z**3*z_a*v + z**4*vp*del_a
        V_ab = 12*z**2*np.outer(z_a, z_a)*v + 4*z**3*z_ab*v + 4*z**3*(np.outer(z_a, del_a) + np.outer(del_a, z_a))*vp + z**4*vpp*np.outer(del_a, del_a) + z**4*vp*del_ab
        return V, V_a, V_ab
    def str_m4(self, v, vp, vpp, Z10, Z6, Zphi, y_M, g, return_ms=False):
        V, V_a, V_ab = self.potential_derivs(v, vp, vpp)
        G = Z10*self.G10 + Z6*self.G6; JZK = Z10*self.A10 + Z6*self.A6
        Gam = np.tensordot(np.linalg.inv(G), JZK, axes=([1], [0]))
        cov = V_ab - np.einsum('dab,d->ab', Gam, V_a)
        ms = eigh(cov, G, eigvals_only=True)
        gx = g[grp]; MV = (gx[:, None]*gx[None, :])*(Z10*self.T10 + Z6*self.T6); mv = np.linalg.eigvalsh(MV)
        mf = y_M**2*self.hh
        mphi = 2*G0SQ*self.z**2/Zphi
        S = float(np.sum(ms**2) + 3*np.sum(mv**2) - 2*np.sum(mf**2) + 4*mphi**2)
        return (S, ms) if return_ms else S

# ---------------- Chebyshev collocation ----------------
def cheb(N):
    k = np.arange(N+1); xk = np.cos(np.pi*k/N); c = np.ones(N+1); c[0] = c[-1] = 2; c = c*(-1)**k
    Xm = np.tile(xk, (N+1, 1)).T; dX = Xm - Xm.T
    Dm = np.outer(c, 1/c)/(dX + np.eye(N+1)); Dm = Dm - np.diag(Dm.sum(axis=1)); return xk, Dm
def setup(N):
    xk, Dm = cheb(N); delta = 0.125*(1 + xk); Dd = Dm/0.125; nodes = []
    for dl in delta:
        y2 = (1 - np.sqrt(max(0.0, 1 - 4*dl)))/2; x2 = 1 - y2
        X = np.zeros((4, 2), complex); X[3, 0] = np.sqrt(x2); X[0, 1] = np.sqrt(y2); nodes.append(Node(x_of_X(X)))
    return delta, Dd, nodes

# ---------------- running couplings ----------------
def yukawa_gauge_beta(Y, g):
    GammaY = np.real(np.einsum('aij,bij->ab', np.conj(Y), Y))
    Y2F = np.einsum('aij,ajk->ik', np.conj(Y), Y); C2F = eng.C2F(g); Yc = np.conj(Y)
    t1 = 0.5*(np.einsum('ij,ajk->aik', Y2F.T, Y) + np.einsum('aij,jk->aik', Y, Y2F))
    t2 = np.zeros_like(Y)
    for B in range(nS): t2 += 2*np.matmul(np.matmul(Y[B], Yc), Y[B])
    t3 = np.einsum('ab,bij->aij', GammaY, Y)
    t4 = -3*(np.einsum('ij,ajk->aik', C2F.T, Y) + np.einsum('aij,jk->aik', Y, C2F))
    return (t1+t2+t3+t4)/PI16, -eng.b*g**3/PI16
def gammas(Y, g, gauge_scale=1.0):
    GammaY = np.real(np.einsum('aij,bij->ab', np.conj(Y), Y)); C2S = eng.C2S(g)
    g10 = (np.trace(P10@GammaY[:72, :72]@P10) - 3*gauge_scale*np.trace(P10@C2S[:72, :72]@P10))/np.trace(P10)/PI16
    g6 = (np.trace(P6@GammaY[:72, :72]@P6) - 3*gauge_scale*np.trace(P6@C2S[:72, :72]@P6))/np.trace(P6)/PI16
    gphi = (np.trace(GammaY[72:, 72:]) - 3*gauge_scale*np.trace(C2S[72:, 72:]))/4/PI16
    return g10, g6, gphi
yM0 = cr.yukawa_values(Y0)[1]
g10_0, g6_0, gphi_0 = gammas(Y0, np.array([g0, g0, g0]))
show('F2_16pi2_gamma_10_6_phi_at_boundary', (g10_0*PI16, g6_0*PI16, gphi_0*PI16))
check('F2_gamma_10', abs(g10_0*PI16 - (4*G0SQ - 3*(4.5 + 2)*G0SQ)) < 1e-9)
check('F2_gamma_6', abs(g6_0*PI16 - (4*G0SQ - 3*2.5*G0SQ)) < 1e-9)

# ---------------- F1/F3: validation at t = 0 against the direct Stage E construction ----------------
L = lam0.reshape(nS*nS, nS*nS)
KF = np.zeros((nS, 20, 20)); KF[:72, :16, :16] = KH
def direct_str(node):
    Q = node.Q; VAB = 0.5*(L@np.kron(Q, Q)).reshape(nS, nS); VA = VAB@Q/3
    J = np.zeros((nS, 20)); J[:72, :16] = node.J; J[72:, 16:] = np.eye(4); G = J.T@J
    Gam = np.tensordot(np.linalg.inv(G), np.tensordot(J, KF, axes=([0], [0])), axes=([1], [0]))
    cov = J.T@VAB@J + np.einsum('A,Aab->ab', VA, KF) - np.einsum('dab,d->ab', Gam, J.T@VA)
    ms = eigh(cov, G, eigvals_only=True)
    tq = theta@Q; gx = g0*np.ones(21); MV = (gx[:, None]*gx[None, :])*(tq@tq.T); mv = np.linalg.eigvalsh(MV)
    MF = np.tensordot(Q, Y0, axes=(0, 0)); mf = np.linalg.eigvalsh(MF.conj().T@MF)
    return float(np.sum(ms**2) + 3*np.sum(mv**2) - 2*np.sum(mf**2)), ms
delta, Dd, nodes = setup(16)
v0 = 8*G0SQ*(1 - 2*delta)**2; vp0 = Dd@v0; vpp0 = Dd@vp0
check('F3_tree_v_derivatives_spectral', np.max(np.abs(vp0 + 32*G0SQ*(1 - 2*delta))) < 1e-9 and np.max(np.abs(vpp0 - 64*G0SQ)) < 1e-8)
worst = 0.0; worst_sc = 0.0
for i, nd in enumerate(nodes):
    S_chain, ms_chain = nd.str_m4(v0[i], vp0[i], vpp0[i], 1.0, 1.0, 1.0, yM0, np.array([g0, g0, g0]), return_ms=True)
    S_direct, ms_direct = direct_str(nd)
    worst = max(worst, abs(S_chain - S_direct)/abs(S_direct))
    worst_sc = max(worst_sc, abs(np.sum(ms_chain**2) + 4*(2*G0SQ*nd.z**2)**2 - np.sum(ms_direct**2))/abs(np.sum(ms_direct**2)))
show('F1_max_relative_difference_chain_vs_direct_Str', worst); show('F1_max_relative_difference_scalar_sum', worst_sc)
check('F1_chain_rule_covariant_hessian_matches_direct', worst < 1e-8 and worst_sc < 1e-8)
i0 = int(np.argmin(delta)); S0 = nodes[i0].str_m4(v0[i0], vp0[i0], vpp0[i0], 1.0, 1.0, 1.0, yM0, np.array([g0, g0, g0]))
show('F3_Str_at_rank_one_z1', S0)
if abs(G0SQ - 0.28) < 1e-12: check('F3_Str_rank_one_matches_stage_E_times_4', abs(S0 - 4*90.062) < 0.05)

# ---------------- the flow ----------------
def run_flow(N, P=4, gauge_scale=1.0, freeze_metric=False, dt=0.02, tend=-14.0, label='primary'):
    """Run-2 scheme: Galerkin projection onto polynomials of degree P in u = 4 delta (least squares on the Chebyshev nodes).
    The collocation scheme of run 1 is ill-posed towards the infrared (the RHS is quadratic in v'', so its linearisation is
    anti-diffusive and high-order modes grow with N^2); the low-degree projection is the cone analogue of the Stage D tensor flow."""
    delta, Dd, nodes = setup(N); u = 4*delta
    Vand = np.vander(u, P+1, increasing=True); Vd1 = np.zeros((N+1, P+1)); Vd2 = np.zeros((N+1, P+1))
    for k in range(1, P+1): Vd1[:, k] = 4*k*u**(k-1)
    for k in range(2, P+1): Vd2[:, k] = 16*k*(k-1)*u**(k-2)
    c = np.linalg.lstsq(Vand, 8*G0SQ*(1 - 2*delta)**2, rcond=None)[0]
    Z = np.array([1.0, 1.0, 1.0]); Y = Y0.copy(); g = np.array([g0, g0, g0])
    t = 0.0; traj = []; t_c = None; t_unb = None; stop = None; next_report = 0.0; max_proj_res = 0.0
    i0 = int(np.argmin(delta)); i1 = int(np.argmax(delta))
    def rhs(c, Z, Y, g):
        nonlocal max_proj_res
        v = Vand@c; vp = Vd1@c; vpp = Vd2@c; y_M = cr.yukawa_values(Y)[1]
        dv = np.array([nodes[i].str_m4(v[i], vp[i], vpp[i], Z[0], Z[1], Z[2], y_M, g) for i in range(len(nodes))])/(32*np.pi**2)
        dc = np.linalg.lstsq(Vand, dv, rcond=None)[0]
        max_proj_res = max(max_proj_res, float(np.linalg.norm(Vand@dc - dv)/np.linalg.norm(dv)))
        dY, dg = yukawa_gauge_beta(Y, g)
        if freeze_metric: dZ = np.zeros(3)
        else:
            g10, g6, gphi = gammas(Y, g, gauge_scale); dZ = -2*np.array([g10, g6, gphi])*Z
        return dc, dZ, dY, dg
    rec = None
    while True:
        k1 = rhs(c, Z, Y, g); v = Vand@c
        r = float(np.linalg.norm(Vand@k1[0])/np.linalg.norm(v)); y_M = cr.yukawa_values(Y)[1]
        gap = v - v[i0]; gap[i0] = np.inf
        rec = dict(t=round(t, 4), v_rank_one=float(v[i0]), v_spread=float(v[i1]), v_min=float(v.min()), delta_at_min=float(delta[int(np.argmin(v))]),
                   min_gap_to_rank_one=float(np.min(gap)), rank_one_preferred=bool(np.min(gap) >= 0), rate=r, Z10=float(Z[0]), Z6=float(Z[1]), Zphi=float(Z[2]),
                   yM=float(y_M), g4=float(g[0]), gR=float(g[2]), coeffs=[float(x) for x in c])
        if t <= next_report + 1e-9: traj.append(rec); next_report -= 0.25
        if t_c is None and rec['rank_one_preferred'] and t < 0: t_c = rec
        if t_unb is None and v.min() < 0: t_unb = rec
        if not np.isfinite(r): stop = 'NaN'; break
        if r > 2: stop = 'rate>2'; break
        if v.min() < 0: stop = 'unbounded before crossing' if t_c is None else 'unbounded after crossing'; break
        if t <= tend: stop = 'tend'; break
        if max(abs(g).max(), y_M) > np.sqrt(4*np.pi): stop = 'perturbativity'; break
        h = -dt
        s2 = (c + h/2*k1[0], Z + h/2*k1[1], Y + h/2*k1[2], g + h/2*k1[3]); k2 = rhs(*s2)
        s3 = (c + h/2*k2[0], Z + h/2*k2[1], Y + h/2*k2[2], g + h/2*k2[3]); k3 = rhs(*s3)
        s4 = (c + h*k3[0], Z + h*k3[1], Y + h*k3[2], g + h*k3[3]); k4 = rhs(*s4)
        c = c + h*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0])/6; Z = Z + h*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])/6
        Y = Y + h*(k1[2] + 2*k2[2] + 2*k3[2] + k4[2])/6; g = g + h*(k1[3] + 2*k2[3] + 2*k3[3] + k4[3])/6; t += h
    if traj[-1]['t'] != rec['t']: traj.append(rec)
    return dict(label=label, N=N, P=P, gauge_scale=gauge_scale, freeze_metric=freeze_metric, stop=stop, t_final=round(t, 4), t_c=t_c, t_unb=t_unb,
                max_projection_residual=max_proj_res, trajectory=traj, final_v=[float(x) for x in (Vand@c)], delta=[float(x) for x in delta])

res = run_flow(16, label='primary')
show('F5_primary_max_projection_residual', res['max_projection_residual']); show('F5_primary_stop', res['stop']); show('F5_primary_t_final', res['t_final']); show('F5_primary_crossing', res['t_c']); show('F5_primary_unbounded', res['t_unb'])
show('F5_primary_trajectory', res['trajectory'])
show('F5_primary_final_v_on_nodes', [(round(a, 4), round(b, 6)) for a, b in zip(res['delta'], res['final_v'])])
ok = res['t_c'] is not None and (res['t_unb'] is None or res['t_unb']['t'] < res['t_c']['t']) and res['t_c']['rate'] < 1
checks['F5_physical_cone_rg_shape_selection'] = bool(ok); dump()
show('F5_verdict', ('PASS' if ok else 'FAIL') + ': crossing %s; unbounded %s; stop %s' % (
    None if res['t_c'] is None else res['t_c']['t'], None if res['t_unb'] is None else res['t_unb']['t'], res['stop']))
variants = {}
for lab, kw in [('metric_frozen', dict(freeze_metric=True)), ('gauge_gamma_halved', dict(gauge_scale=0.5)), ('N24_convergence', dict(N=24)), ('P3', dict(P=3)), ('P6', dict(P=6))]:
    r2 = run_flow(kw.get('N', 16), P=kw.get('P', 4), gauge_scale=kw.get('gauge_scale', 1.0), freeze_metric=kw.get('freeze_metric', False), label=lab)
    variants[lab] = dict(max_projection_residual=r2['max_projection_residual'], stop=r2['stop'], t_final=r2['t_final'], t_c=None if r2['t_c'] is None else r2['t_c']['t'], t_unb=None if r2['t_unb'] is None else r2['t_unb']['t'],
                         at_minus2=[x for x in r2['trajectory'] if abs(x['t'] + 2.0) < 1e-6][:1], last=r2['trajectory'][-1])
    show('F6_variant_' + lab, variants[lab])
O.joinpath(f'cone_rg_flow_{TAG}_trajectories.json').write_text(json.dumps(dict(primary=res, variants=variants), indent=1, default=str), encoding='utf-8')
print('STAGE F DONE', flush=True)
