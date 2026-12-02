"""Full-density exchange test, steps 2 and 3 (S23_FROZEN.txt): common module.

Import-safe apart from one check: once S23_SHA is pinned, importing verifies the frozen prefix's sha256 and refuses to
continue on a mismatch. Nothing heavy is built on import.

Canonical units, mu0 = 1; the 80 fields of bd_common. Tree quartic at mu0: lam_FD(kappa) = lam_spec + kappa lam_XF
(S1 F4). Treatment T2 only: the resummed RK4 flow of (lam, Y, g) of gw_common and bd_common, with the full 80 x 80
mass matrix M run in the same RK4 stages, 16 pi^2 dM/dt = lam.M + gam M + M gam (S23 D2). The flow carries
M(0) = P_u (unit mass on the up-type doublet); case (a) ignores it, step 3 scales it by the declared m_u^2(mu0).
"""
import sys
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import fd_common as FD  # noqa: E402  (step 1's module, unchanged; it verifies S1_FROZEN.txt and, below it, the rest)
import numpy as np  # noqa: E402
BC, GC, EC = FD.BC, FD.GC, FD.EC
from ro_common import PI16  # noqa: E402  (unchanged record engine module)

S23_PROTOCOL = HERE / 'S23_FROZEN.txt'
S23_SHA = 'c28d9d13bf3fd79aec813719ead26522ab541fa2ad07313fcfc7fb35209d75a6'
S23_FROZEN = S23_SHA != 'PLACEHOLDER'
S23_SHA_NOW = FD.prefix_sha(S23_PROTOCOL) if S23_PROTOCOL.exists() else None
if S23_FROZEN and S23_SHA_NOW != S23_SHA:
    raise RuntimeError(f'S23_FROZEN.txt frozen prefix sha256 {S23_SHA_NOW} != pinned {S23_SHA}')

SCR = FD.SCR
KAP_REF = 1.07
GRID = [1.000, 1.010, 1.020, 1.030, 1.040, 1.050, 1.060, 1.070, 1.080, 1.090, 1.095, 1.100, 1.105, 1.110, 1.130,
        1.1425]
K_TOL = 2.5e-3
H_STEP = -0.5
T_FLOOR = -12.0
M_CAP = 1.0                    # |declared mass| at mu0 above the matching scale is outside the EFT
TOL_H = 5.0e-4                 # the record's tolerance on a positive H mass, mu0^2 (compared only if positive)
FAR = 5.0                      # a competitor beyond FAR mu is reported as far (D9)
PHI_U, PHI_D = FD.PHI_U, FD.PHI_D
IU = [i - 72 for i in PHI_U]
ID = [i - 72 for i in PHI_D]
PU = np.zeros((80, 80))
PU[PHI_U, PHI_U] = 1.0
ND5 = BC.ND5
XD5 = BC.XD5
QC4 = EC.q_of_H(EC.named_points()['C4_decuplet'])           # unit T
NC4 = np.concatenate([QC4, np.zeros(8)])
NC4 = NC4/np.linalg.norm(NC4)
UNIT_PHI = np.zeros(80)
UNIT_PHI[72 + 0] = UNIT_PHI[72 + 6] = 1.0                   # Phi proportional to the identity
UNIT_PHI = UNIT_PHI/np.linalg.norm(UNIT_PHI)


def plog(s):
    print(s, flush=True)


def jsonable(x):
    return GC.jsonable(x)


def strip(d):
    return {k: v for k, v in d.items() if not k.startswith('_') and k != 'x'}


# ---------------------------------------------------------------- the tree quartic and the engine (D1)
def exchange_tensor(Y0):
    """lam_XF of S1 F4 (fd_common.lam_XF), built from the Tr J^2 and t forms only."""
    S = FD.sym_blocks(Y0)
    KJ = np.ascontiguousarray(S[:, :, 8:, 8:])
    del S
    TJ = FD.trace_form(KJ)
    t = np.real(np.einsum('abii->ab', KJ))
    lam = FD.lam_of_form(TJ, -FD.B)
    del TJ
    lam += FD.lam_of_form(np.einsum('ab,cd->abcd', t, t), FD.B/8)
    return lam


def setup_fd(kap, model='FD'):
    """The record's engine (bd_common.setup) and the tree quartic at mu0: model 'FD' = lam_spec + kap lam_XF (this test),
    'record' = lam_spec + kap lam_X (the record's model, for the K checks)."""
    E = BC.setup()
    if model == 'FD':
        del E['lam_X']
        lam0 = E['lam_spec'] + kap*exchange_tensor(E['Y0'])
    elif model == 'record':
        lam0 = E['lam_spec'] + kap*E['lam_X']
    else:
        raise ValueError(model)
    out = dict(eng=E['eng'], Y0=E['Y0'], g0=E['g0'], ker=E['ker'], lam0=lam0, choice=E['choice'])
    del E
    return out


# ---------------------------------------------------------------- the flow with the full mass matrix (D2)
def mass_rhs(eng, lam, Y, g, M):
    """16 pi^2 dM/dt = lam.M + gam M + M gam: ro_common.mass_beta_matrix's K_s before the block projection."""
    gam, _ = eng.gamma16(Y, g)
    dM = (np.ascontiguousarray(lam).reshape(6400, 6400) @ M.reshape(-1)).reshape(80, 80)
    return dM + gam @ M + M @ gam


def rk4M_step(eng, lam, Y, g, M, h):
    """One RK4 step of (lam, Y, g), arithmetically identical to bd_common.rk4m_step (and so to gw_common.rk4_step),
    and of the 80 x 80 mass matrix with mass_rhs at every stage."""
    accL = np.zeros_like(lam)
    accY = np.zeros_like(Y)
    accg = np.zeros_like(g)
    accM = np.zeros_like(M)
    lam_s, Y_s, g_s, M_s = lam, Y, g, M
    for wgt, fac in ((1, 0.5), (2, 0.5), (2, 1.0), (1, None)):
        dl, dY, dg = eng.beta(lam_s, Y_s, g_s)
        dM = mass_rhs(eng, lam_s, Y_s, g_s, M_s)
        accL += wgt*dl
        accY += wgt*dY
        accg += wgt*dg
        accM += wgt*dM
        if fac is not None:
            lam_s = lam + fac*h*dl/PI16
            Y_s = Y + fac*h*dY/PI16
            g_s = g + fac*h*dg/PI16
            M_s = M + fac*h*dM/PI16
        del dl
    return lam + h*accL/(6*PI16), Y + h*accY/(6*PI16), g + h*accg/(6*PI16), M + h*accM/(6*PI16)


class FlowFD:
    def __init__(self, S, M0=None):
        self.eng = S['eng']
        self.lam = S['lam0']
        self.Y = S['Y0'].copy()
        self.g = S['g0'].copy()
        self.M = np.zeros((80, 80)) if M0 is None else np.array(M0, float)
        self.t = 0.0

    def step(self, h):
        self.lam, self.Y, self.g, self.M = rk4M_step(self.eng, self.lam, self.Y, self.g, self.M, h)
        self.t += h


def M_summary(M):
    """The mass matrix per unit m_u^2(mu0): its blocks and the leaks that must stay zero (K6)."""
    mx = max(float(np.max(np.abs(M))), 1e-300)
    Mp = M[72:, 72:]
    return dict(uu=float(np.mean(np.diag(Mp)[IU])), dd=float(np.mean(np.diag(Mp)[ID])),
                uu_spread=float(np.ptp(np.linalg.eigvalsh(Mp[np.ix_(IU, IU)]))),
                dd_spread=float(np.ptp(np.linalg.eigvalsh(Mp[np.ix_(ID, ID)]))),
                ud_leak=float(np.max(np.abs(Mp[np.ix_(IU, ID)])))/mx, Hphi_leak=float(np.max(np.abs(M[:72, 72:])))/mx,
                asym=float(np.max(np.abs(M - M.T)))/mx,
                D5=float(ND5 @ M @ ND5), H10=float(np.trace(BC.P10 @ M)/np.trace(BC.P10)),
                H6=float(np.trace(BC.P6 @ M)/np.trace(BC.P6)))


def portal_at(L):
    """k_u, k_d at QD5 (unit T) from the prepared quartic matrix (dense or CSR): K_phi = lam[phi phi H H].(QD5 QD5)/2."""
    K = (L @ np.kron(XD5, XD5)).reshape(80, 80)[72:, 72:]/2
    eu, ed = np.linalg.eigvalsh(K[np.ix_(IU, IU)]), np.linalg.eigvalsh(K[np.ix_(ID, ID)])
    mx = max(float(np.max(np.abs(K))), 1e-300)
    return dict(k_u=float(np.mean(eu)), k_d=float(np.mean(ed)), mix=float(np.max(np.abs(K[np.ix_(IU, ID)])))/mx,
                spread=float(max(np.ptp(eu), np.ptp(ed))))


# ---------------------------------------------------------------- crossings (bd_common A1, B0, with M)
def crossing_full_fd(eng, prev, h, nxt, scale, warm=()):
    """bd_common.crossing_full with rk4M_step: prev = (lam, Y, g, M, t, F, x, R_D5); nxt = (F, x).
    Returns (lam, Y, g, M, t, F, x, iterations)."""
    lam0, Yp, gp, Mp, tp, Fp, xp, _ = prev
    Fn, xn = nxt
    ta, fa, tb, fb = 0.0, Fp, h, Fn
    cur = None
    for it in range(60):
        tc = tb - fb*(tb - ta)/(fb - fa)
        lam_c, Y_c, g_c, M_c = rk4M_step(eng, lam0, Yp, gp, Mp, tc)
        L = BC.Lsparse(lam_c)
        cand = [xp, xn] + ([cur[6]] if cur is not None else []) + list(warm)
        best = None
        for x0 in cand:
            R, x, _ = BC.polish_sphere(L, x0, scale)
            if best is None or R < best[0]:
                best = (R, x)
        cur = (lam_c, Y_c, g_c, M_c, tp + tc, best[0], best[1], it + 1)
        del lam_c, L
        fc = best[0]
        if abs(fc) < BC.SEC_TOL or abs(tb - ta) < 1e-13:
            break
        if fc*fb < 0:
            ta, fa = tb, fb
        else:
            fa = fa/2
        tb, fb = tc, fc
    return cur


def crossing_D5_fd(eng, prev, h, Rn):
    """bd_common.crossing_D5 with rk4M_step. Returns (lam, Y, g, M, t, R, iterations)."""
    lam0, Yp, gp, Mp, tp, _, _, Rp = prev
    ta, fa, tb, fb = 0.0, Rp, h, Rn
    cur = None
    for it in range(60):
        tc = tb - fb*(tb - ta)/(fb - fa)
        lam_c, Y_c, g_c, M_c = rk4M_step(eng, lam0, Yp, gp, Mp, tc)
        fc = BC.R80(XD5, BC.Lmat(lam_c))
        cur = (lam_c, Y_c, g_c, M_c, tp + tc, fc, it + 1)
        del lam_c
        if abs(fc) < BC.SEC_TOL or abs(tb - ta) < 1e-13:
            break
        if fc*fb < 0:
            ta, fa = tb, fb
        else:
            fa = fa/2
        tb, fb = tc, fc
    return cur


# ---------------------------------------------------------------- starts (D4)
def _phi_dir(idx, rng):
    v = np.zeros(80)
    v[idx] = rng.normal(size=len(idx))
    return v/np.linalg.norm(v)


def sphere_starts_fd(ker, seed=20261025):
    """bd_common's 174 sphere directions plus 16 D5 + up-type doublet directions, 8 C4 + down-type and 8 C4 + up-type
    directions, C4 itself, Phi proportional to the identity, and 2 random pure up-type and 2 pure down-type
    directions (212)."""
    rng = np.random.default_rng(seed)
    out = list(BC.sphere_starts(ker))
    for i in range(16):
        th = (i + 0.5)/16*np.pi/2
        out.append((f'D5up{i:02d}', np.cos(th)*ND5 + np.sin(th)*_phi_dir(PHI_U, rng)))
    for pl, idx in (('C4dn', PHI_D), ('C4up', PHI_U)):
        for i in range(8):
            th = (i + 0.5)/8*np.pi/2
            out.append((f'{pl}{i:02d}', np.cos(th)*NC4 + np.sin(th)*_phi_dir(idx, rng)))
    out.append(('C4', NC4.copy()))
    out.append(('phi_unitary', UNIT_PHI.copy()))
    for idx, nm in ((PHI_U, 'phi_up'), (PHI_D, 'phi_dn')):
        for i in range(2):
            out.append((f'{nm}{i}', _phi_dir(idx, rng)))
    return out


def light_starts_fd(ss):
    """bd_common's 32 light starts plus the 16 D5 + up-type, the 16 C4-plane directions, C4, Phi proportional to the
    identity and the 4 pure-doublet directions (70)."""
    extra = [s for s in ss if s[0].startswith(('D5up', 'C4dn', 'C4up', 'phi_up', 'phi_dn')) or s[0] in ('C4',
                                                                                                       'phi_unitary')]
    return list(BC.light_starts(ss)) + extra


def arena_starts_fd(x_ref, ker, mu, x_vac_a=None, seed=20261026):
    """bd_common's 120 arena starts (scaled by |x_ref|) plus the far-valley starts from the outset (D4):
    case (a)'s vacuum rescaled by 0.5, 0.7, 1, 1.4 and 2 (when there is one); the (D5, down), (D5, up), (C4, down) and
    (C4, up) planes at phi shares 0.3 and 0.5 and |x| = 3, 10, 20, 40 and 80 mu; and pure up-type, pure down-type and
    Phi proportional to the identity at 0.3, 0.6, 1, 1.5, 2, 3 and 5 |x_ref|."""
    rng = np.random.default_rng(seed)
    out = list(BC.arena_starts(x_ref, ker))
    s = float(np.linalg.norm(x_ref))
    if x_vac_a is not None:
        xv = np.asarray(x_vac_a, float)
        for c in (0.5, 0.7, 1.0, 1.4, 2.0):
            out.append((f'vac_a_x{c}', c*xv))
    for pl, base, idx in (('D5dn', ND5, PHI_D), ('D5up', ND5, PHI_U), ('C4dn', NC4, PHI_D), ('C4up', NC4, PHI_U)):
        for sh in (0.3, 0.5):
            for r in (3, 10, 20, 40, 80):
                d = np.sqrt(1 - sh)*base + np.sqrt(sh)*_phi_dir(idx, rng)
                out.append((f'far_{pl}_sh{sh}_r{r}', r*mu*d))
    for nm, mk in (('up', lambda: _phi_dir(PHI_U, rng)), ('dn', lambda: _phi_dir(PHI_D, rng)),
                   ('unitary', lambda: UNIT_PHI.copy())):
        for c in (0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 5.0):
            out.append((f'phi_{nm}_c{c}', c*s*mk()))
    return out


# ---------------------------------------------------------------- case (a) (S23 A1-A7)
def analyse_a_fd(cur, Y0, ker, ss, scale, log=None, save=None):
    """bd_common.analyse_a with sphere_starts_fd at t1 and arena_starts_fd in GLOBAL; plus A7 (first_is_D5)."""
    lam, Y, g, M, t, F, x1, nit = cur
    mu = float(np.exp(t))
    out = dict(t1=t, mu1=mu, F_t1=F, secant_iterations=nit, g=np.asarray(g).tolist(), yM=GC.yM_of(Y),
               plane=BC.plane80(lam), flat=BC.classify80(x1, Y0))
    L = BC.Lsparse(lam)
    out['portal_t1'] = portal_at(L)
    first = BC.sphere_min80(L, ss + [('tracked', x1)], scale, Y0)
    out['first'] = strip({k: v for k, v in first.items() if k != 'x'})
    out['first']['tracked_is_best_orbit'] = BC.same_orbit80(first['x'], x1)
    out['first_is_D5'] = bool(first['cls']['D5_orbit80'])
    if save is not None:
        np.savez_compressed(save, lam=lam, Y=Y, g=g, M=M, t=np.array(t), x1=x1)
    if first['Rmin'] < -BC.FLAT_TOL:
        out['reason'] = 'CROSSING-MISSED'
        out['_missed_x'] = first['x']
        return out
    pot = BC.Pot80(L, Y, g, t, Y0)
    rad = BC.radial80(pot, x1, mu)
    out['radial'] = rad
    out['analytic'] = BC.gw_analytic80(pot, x1, mu)
    if not rad['GW']:
        out['reason'] = 'NO-GW'
        return out
    x_gw = rad['s']*x1/np.linalg.norm(x1)
    scl = abs(rad['V'])
    V_vac, x_vac, nitp = BC.polish(pot, x_gw, scl)
    cls = BC.classify80(x_vac, Y0)
    out['vacuum'] = dict(V=V_vac, dV_from_gw_point=(V_vac - rad['V'])/scl, nit=nitp, cls=cls,
                         scales=BC.scales_of(x_vac, pot), label=BC.vacuum_label(cls),
                         moved=float(np.linalg.norm(x_vac - x_gw)/np.linalg.norm(x_gw)))
    if log is not None:
        log(f"(a) GW point s {rad['s']:.6e} V {rad['V']:+.6e}; vacuum V {V_vac:+.6e} label {out['vacuum']['label']} "
            f"phi share {cls['phi_share']:.4f}")
    out['x_vac'] = x_vac.tolist()
    if cls['wall']:
        out['reason'] = 'NO-GW'
        out['no_gw_detail'] = 'the local minimum from the GW point lies at the wall'
        return out
    if out['vacuum']['label'] == 'PHI0':
        def on_orbit(x_, c_):
            return c_['D5_orbit80']
    else:
        def on_orbit(x_, c_):
            return BC.same_orbit80(x_, x_vac)
    ar = BC.arena80(pot, arena_starts_fd(x_vac, ker, mu), V_vac, on_orbit, abs(V_vac), Y0)
    if ar['_worst_bad_x'] is not None:
        xb = ar['_worst_bad_x']
        out['competitor'] = dict(cls=ar['worst_bad']['cls'], label=BC.vacuum_label(ar['worst_bad']['cls']),
                                 scales=BC.scales_of(xb, pot), norm_over_mu=float(np.linalg.norm(xb)/mu))
    out['arena'] = BC.strip(ar)
    out['reason'] = 'VACUUM' if ar['GLOBAL'] else 'NOT-GLOBAL'
    return out


# ---------------------------------------------------------------- the D5 point (S23 B0, B3)
def d5_point_fd(L, Y, g, t, Y0, M2=None, hessians=True):
    """The D5 radial minimum (bd_common.radial80 along ND5) with the mass matrix M2 at mu = e^t; the phi Hessian split
    into the up-type and down-type blocks; the H Hessian if hessians. Returns (result, pot, x)."""
    mu = float(np.exp(t))
    pot = BC.Pot80(L, Y, g, t, Y0, M2=M2)
    r = BC.radial80(pot, ND5, mu)
    res = dict(radial=r, V0=pot.V0)
    if not r['GW']:
        return res, pot, None
    x = r['s']*ND5
    Hp = BC.hess80(pot, x, BC.PHI_IDX)
    eu, ed = np.linalg.eigvalsh(Hp[np.ix_(IU, IU)]), np.linalg.eigvalsh(Hp[np.ix_(ID, ID)])
    ep = np.linalg.eigvalsh(Hp)
    npn, tp = BC.n_negative(ep)
    res.update(phi_u_eig=eu.tolist(), phi_d_eig=ed.tolist(), phi_eig=ep.tolist(), phi_neg=npn, phi_tol=tp,
               phi_mix=float(np.max(np.abs(Hp[np.ix_(IU, ID)]))/max(float(np.max(np.abs(Hp))), 1e-300)),
               depth=r['V'] - pot.V0)
    if hessians:
        eh = np.linalg.eigvalsh(BC.hess80(pot, x, BC.H_IDX))
        nhn, th = BC.n_negative(eh)
        res.update(H_eig_low=eh[:14].tolist(), H_neg=nhn, H_tol=th, scales=BC.scales_of(x, pot))
    return res, pot, x


# ---------------------------------------------------------------- step 3: the tuned up-type doublet (S23 B1-B6)
def _bisect_keep_positive(f, m_pos, m_neg, rel=1e-9, maxit=200):
    """Bisection on [m_neg, m_pos] (m_neg < m_pos <= 0) for the zero of f (f(m_pos) >= 0 > f(m_neg)); returns the end
    with f >= 0 once the bracket is below rel |m_neg|, with the number of evaluations."""
    n = 0
    while abs(m_pos - m_neg) > rel*abs(m_neg) and n < maxit:
        mid = 0.5*(m_pos + m_neg)
        v = f(mid)[0]
        n += 1
        if v is not None and v >= 0:
            m_pos = mid
        else:
            m_neg = mid
    return m_pos, m_neg, n


def analyse_t(st, Y0, ker, ss, x_vac_a=None, state_t1=None, log=None, save=None):
    """B0-B6 at D5's crossing st = (lam, Y, g, U, t, R, iterations); U = the run mass matrix per unit m_u^2(mu0)."""
    lam, Y, g, U, t, Rc, nit = st
    mu = float(np.exp(t))
    out = dict(t_D5=t, mu_star=mu, R_at_t=Rc, secant_iterations=nit, g=np.asarray(g).tolist(), yM=GC.yM_of(Y),
               plane=BC.plane80(lam), U=M_summary(U))
    if save is not None:
        np.savez_compressed(save, lam=lam, Y=Y, g=g, U=U, t=np.array(t))
    L = BC.Lsparse(lam)
    del lam
    out['portal'] = portal_at(L)
    sc0 = max(abs(out['plane']['Q'])/4, 1e-3)
    full = BC.sphere_min80(L, ss, sc0, Y0)
    out['full_sphere_at_tD5'] = strip({k: v for k, v in full.items() if k != 'x'})
    # B0: the reference D5 GW point (no masses) and step 2's question: is phi = 0 stable there?
    ref, pot0, xs = d5_point_fd(L, Y, g, t, Y0)
    out['ref'] = ref
    if not ref['radial']['GW']:
        out['reason'] = 'NO-REF'
        out['PHISTABLE'] = False
        out['TUNEDOK'] = False
        return out
    out['PHISTABLE'] = bool(ref['phi_neg'] == 0)
    rho = ref['radial']['rho_eq']
    Uuu = out['U']['uu']
    k_u = out['portal']['k_u']
    out['m_tree'] = float(-k_u*rho*rho/Uuu) if Uuu > 0 else None
    if log is not None:
        log(f"(D5) ref rho* {rho:.8f} V* {ref['radial']['V']:+.6e}; phi_u {ref['phi_u_eig'][0]:+.4e} phi_d "
            f"{ref['phi_d_eig'][0]:+.4e}; PHISTABLE {out['PHISTABLE']}; k_u {k_u:+.5f} k_d {out['portal']['k_d']:+.5f}; "
            f"U_uu {Uuu:.5f}; m_tree {out['m_tree']}")

    # B1: the tuning (m < 0 with the lowest up-type eigenvalue at the self-consistent D5 point equal to zero)
    def f(m):
        p_, _, _ = d5_point_fd(L, Y, g, t, Y0, M2=m*U, hessians=False)
        return (float(p_['phi_u_eig'][0]) if p_['radial']['GW'] else None), p_
    f0 = ref['phi_u_eig'][0]
    if f0 < 0:
        out['reason'] = 'NO-TUNE'
        out['tune_detail'] = 'the up-type doublet is already tachyonic at D5 without a mass'
        out['TUNEDOK'] = False
        return out
    if out['m_tree'] is None or out['m_tree'] >= 0:
        out['reason'] = 'NO-TUNE'
        out['tune_detail'] = 'no negative tree estimate (U_uu <= 0 or k_u <= 0)'
        out['TUNEDOK'] = False
        return out
    scan = []
    m_pos, m_neg = 0.0, None
    m = out['m_tree']/8
    for _ in range(40):
        v, p_ = f(m)
        scan.append(dict(m=m, phi_u_min=v, GW=p_['radial']['GW'], rho=p_['radial'].get('rho_eq'),
                         depth=(p_['radial']['V'] - p_['V0']) if p_['radial']['GW'] else None))
        if v is None:
            m_neg = m
            break
        if v < 0:
            m_neg = m
            break
        m_pos = m
        if abs(m) > M_CAP:
            break
        m *= 2
    out['tune_scan'] = scan
    if m_neg is None:
        out['reason'] = 'NO-TUNE'
        out['tune_detail'] = 'the up-type eigenvalue stays positive up to the EFT cap'
        out['TUNEDOK'] = False
        return out
    if scan[-1]['phi_u_min'] is None:
        # the GW minimum disappeared first: locate where (B2), then report
        lo, hi = m_pos, m_neg              # GW at lo, none at hi
        for _ in range(60):
            if abs(hi - lo) <= 1e-6*abs(hi):
                break
            mid = 0.5*(lo + hi)
            v, _ = f(mid)
            if v is None:
                hi = mid
            elif v < 0:
                m_neg = mid
                break
            else:
                lo = mid
        if f(m_neg)[0] is None:
            vlo, plo = f(lo)
            out['reason'] = 'NO-GW-TUNED'
            out['gw_lost_at'] = [lo, hi]
            mlast = float(lo*(ND5 @ U @ ND5))
            out['last_gw_point'] = dict(m=lo, phi_u_min=vlo, rho=plo['radial']['rho_eq'],
                                        depth=plo['radial']['V'] - plo['V0'], induced_D5=mlast,
                                        term=float(mlast*plo['radial']['rho_eq']**2),
                                        ratio_to_depth=float(mlast*plo['radial']['rho_eq']**2
                                                             / abs(plo['radial']['V'] - plo['V0'])),
                                        vs_record_tolerance=(dict(tol=TOL_H, ratio=mlast/TOL_H,
                                                                  exceeds=bool(mlast > TOL_H)) if mlast > 0 else None))
            out['TUNEDOK'] = False
            if log is not None:
                log(f"(t) NO-GW-TUNED: the D5 minimum disappears at m_u^2(mu0) in {[lo, hi]} with the up-type "
                    f"eigenvalue still {vlo:+.4e} > 0")
            return out
        m_pos = lo
    m_t, m_t_neg, nb = _bisect_keep_positive(f, m_pos, m_neg)
    out['m_tune'] = m_t
    out['m_tune_bracket'] = [m_t, m_t_neg]
    out['m_tune_over_tree'] = m_t/out['m_tree']
    M2 = m_t*U
    p, pot, x = d5_point_fd(L, Y, g, t, Y0, M2=M2, hessians=True)
    out['tuned'] = p
    rho_t = p['radial']['rho_eq']
    mD5 = float(ND5 @ M2 @ ND5)
    out['induced'] = dict(m_D5=mD5, m10=float(np.trace(BC.P10 @ M2)/np.trace(BC.P10)),
                          m6=float(np.trace(BC.P6 @ M2)/np.trace(BC.P6)),
                          m_u_origin=float(np.mean(np.diag(M2)[PHI_U])), m_d_origin=float(np.mean(np.diag(M2)[PHI_D])),
                          term_on_D5=mD5*rho_t*rho_t, depth=p['depth'],
                          ratio_to_depth=mD5*rho_t*rho_t/abs(p['depth']),
                          ref_depth=ref['depth'], ratio_to_ref_depth=mD5*rho*rho/abs(ref['depth']),
                          sign=('positive' if mD5 > 0 else 'negative' if mD5 < 0 else 'zero'),
                          vs_record_tolerance=(dict(tol=TOL_H, ratio=mD5/TOL_H, exceeds=bool(mD5 > TOL_H))
                                               if mD5 > 0 else None))
    # B4 estimates (reported): the up-type doublet's own vacuum at the origin, and the dilaton-induced quartic
    du = BC.R80(np.concatenate([np.zeros(72), np.eye(8)[IU[0]]]), L)
    mu_o = out['induced']['m_u_origin']
    out['estimates'] = dict(d_u=du, k_u=k_u, k_d=out['portal']['k_d'],
                            doublet_vacuum_depth=(-mu_o*mu_o/(16*du) if mu_o < 0 and du > 0 else None),
                            ratio_to_D5_depth=((mu_o*mu_o/(16*du))/abs(p['depth']) if mu_o < 0 and du > 0 else None),
                            d2V_drho2=p['radial']['d2_rho'],
                            dilaton_quartic_shift=(-(k_u*rho_t)**2/(2*p['radial']['d2_rho'])
                                                   if p['radial']['d2_rho'] > 0 else None))
    if log is not None:
        log(f"(t) m_tune {m_t:+.6e} (= {out['m_tune_over_tree']:.4f} tree); D5 rho {rho_t:.6e} depth {p['depth']:+.5e}; "
            f"phi_u {p['phi_u_eig'][0]:+.3e} phi_d {p['phi_d_eig'][0]:+.4e}; H_neg {p['H_neg']}; induced m_D5^2 "
            f"{mD5:+.4e} ({out['induced']['sign']}), term/depth {out['induced']['ratio_to_depth']:+.3f}")
    # B5: the labels in order, and GLOBAL (always run, so that every label's evidence is reported)
    bottom_ok = bool(p['phi_d_eig'][0] > p['phi_tol'])
    out['BOTTOM_POSITIVE'] = bottom_ok
    out['H_STABLE'] = bool(p['H_neg'] == 0)
    ar = BC.arena80(pot, arena_starts_fd(x, ker, mu, x_vac_a), p['radial']['V'], lambda x_, c_: c_['D5_orbit80'],
                    abs(p['depth']), Y0)
    if ar['_worst_bad_x'] is not None:
        xb = ar['_worst_bad_x']
        cb = ar['worst_bad']['cls']
        out['competitor'] = dict(cls=cb, label=BC.vacuum_label(cb), scales=BC.scales_of(xb, pot),
                                 norm_over_mu=float(np.linalg.norm(xb)/mu), dV_rel=ar['worst_bad']['dV_rel'],
                                 far=bool(np.linalg.norm(xb)/mu > FAR))
        # D9 (reported): a far mixed competitor evaluated at the case-(a) crossing scale t1, with the masses there
        if out['competitor']['far'] and state_t1 is not None and cb['phi_share'] > BC.SHARE_TOL:
            lam1, Y1, g1, U1, t1 = state_t1
            if t1 > t + 0.5:
                pot1 = BC.Pot80(BC.Lsparse(lam1), Y1, g1, t1, Y0, M2=m_t*U1)
                V1, x1v, _ = BC.polish(pot1, xb, abs(p['depth']), pot1.V0)
                out['competitor']['at_t1'] = dict(t1=t1, depth=V1 - pot1.V0, dV_over_D5_depth=(V1 - pot1.V0)/abs(p['depth']),
                                                  cls=BC.classify80(x1v, Y0), norm_over_mu1=float(np.linalg.norm(x1v)
                                                                                                  / np.exp(t1)))
    out['arena'] = BC.strip(ar)
    out['GLOBAL'] = bool(ar['GLOBAL'])
    order = [('BOTTOM-TACHYONIC', bottom_ok), ('H-UNSTABLE', out['H_STABLE']), ('NOT-GLOBAL', out['GLOBAL'])]
    fail = [nm for nm, ok in order if not ok]
    out['reason'] = fail[0] if fail else 'TUNED-OK'
    out['all_failures'] = fail
    out['TUNEDOK'] = not fail
    if log is not None:
        log(f"(t) GLOBAL {ar['GLOBAL']} ({ar['n_orbit']}/{ar['n']} on D5, bad {ar['n_bad']}); reason {out['reason']}")
    return out


# ---------------------------------------------------------------- the per-kappa task (S23 D2, A1, B0)
def task_fd(kap, save=False, log=plog):
    t0 = time.time()
    S = setup_fd(kap)
    eng, Y0, ker = S['eng'], S['Y0'], S['ker']
    fl = FlowFD(S, M0=PU)
    out = dict(kappa=kap, nodes=[], protocol_sha256=S23_SHA, choice=S['choice'])
    del S

    def note(s):
        if log is not None:
            log(f'  k={kap}: {s} [{round(time.time() - t0)} s]')
    # D10 (reported): the portals' slopes at mu0
    dl0 = eng.beta(fl.lam, fl.Y, fl.g)[0]/PI16
    sl = portal_at(BC.Lmat(dl0))
    del dl0
    out['portal_slope_mu0'] = dict(dk_u_dt=sl['k_u'], dk_d_dt=sl['k_d'])
    ss = sphere_starts_fd(ker)
    ls = light_starts_fd(ss)
    L = BC.Lsparse(fl.lam)
    R0 = BC.R80(XD5, L)
    scale = abs(R0) if R0 != 0 else 1.0
    first0 = BC.sphere_min80(L, ss, scale, Y0)
    out['R0_D5'] = R0
    out['first_t0'] = strip({k: v for k, v in first0.items() if k != 'x'})
    out['portal_mu0'] = portal_at(L)
    note(f"mu0: R_D5 {R0:.6e}, 80-sphere min {first0['Rmin']:.6e} (phi share {first0['cls']['phi_share']:.3f}); "
         f"k_u {out['portal_mu0']['k_u']:+.5f} k_d {out['portal_mu0']['k_d']:+.5f}; slopes dk_u/dt {sl['k_u']:+.5f} "
         f"dk_d/dt {sl['k_d']:+.5f}")
    a = b = None
    if first0['Rmin'] <= 0:
        a = dict(reason='UV')
    if R0 <= 0:
        b = dict(reason='UV', PHISTABLE=False, TUNEDOK=False)
    prev = None
    xprev = first0['x']
    retry = False
    state_t1 = None
    while a is None or b is None:
        Rd = BC.R80(XD5, L)
        lt = BC.sphere_light(L, ls + [('prev', xprev)], scale)
        pa = portal_at(L)
        node = dict(t=fl.t, R_D5=Rd, F=lt[0], F_start=lt[2], F_cls=BC.classify80(lt[1], Y0), plane=BC.plane80(fl.lam),
                    portal=pa, U=M_summary(fl.M), g=fl.g.tolist())
        out['nodes'].append(node)
        note(f"node t={fl.t:+.2f} R_D5={Rd:+.6e} F={lt[0]:+.4e} (phi share {node['F_cls']['phi_share']:.3f}) "
             f"k_u={pa['k_u']:+.5f} k_d={pa['k_d']:+.5f} U_uu={node['U']['uu']:.5f} U_D5={node['U']['D5']:+.5f}")
        if prev is not None:
            if a is None and lt[0] < -BC.FLAT_TOL:
                h = fl.t - prev[4]
                cur = crossing_full_fd(eng, prev, h, (lt[0], lt[1]), scale)
                note(f"full-space crossing t1 = {cur[4]:+.7f} ({cur[7]} secant steps), F = {cur[5]:+.2e}")
                sv = (SCR/f'fd_state_t1_{kap:.6f}.npz') if save else None
                a = analyse_a_fd(cur, Y0, ker, ss, scale, log=note, save=sv)
                if a['reason'] == 'CROSSING-MISSED' and not retry:
                    retry = True
                    xm = a.pop('_missed_x')
                    Rm, _, _ = BC.polish_sphere(BC.Lsparse(prev[0]), xm, scale)
                    note(f'crossing missed: a direction is below at t1; at the previous node it has R = {Rm:+.3e}')
                    if Rm >= -BC.FLAT_TOL:
                        del cur
                        cur = crossing_full_fd(eng, prev, h, (lt[0], lt[1]), scale, warm=(xm,))
                        a2 = analyse_a_fd(cur, Y0, ker, ss, scale, log=note, save=sv)
                        a2['first_attempt'] = {k: v for k, v in a.items() if not k.startswith('_')}
                        a = a2
                if a['reason'] == 'CROSSING-MISSED':
                    a.pop('_missed_x', None)
                    a['reason'] = 'CROSSING-UNRESOLVED'
                state_t1 = (cur[0], cur[1], cur[2], cur[3], cur[4])
                del cur
                note(f"(a) reason {a['reason']}; first is D5: {a.get('first_is_D5')}")
            if b is None and Rd <= 0:
                h = fl.t - prev[4]
                st = crossing_D5_fd(eng, prev, h, Rd)
                note(f"D5 crossing t_D5 = {st[4]:+.7f} ({st[6]} secant steps), R = {st[5]:+.2e}")
                sv = (SCR/f'fd_state_tD5_{kap:.6f}.npz') if save else None
                xva = (a or {}).get('x_vac') if (a or {}).get('vacuum') else None
                b = analyse_t(st, Y0, ker, ss, x_vac_a=xva, state_t1=state_t1, log=note, save=sv)
                del st
                note(f"(t) reason {b['reason']}; PHISTABLE {b.get('PHISTABLE')}")
        if a is not None and b is not None:
            break
        if fl.t < T_FLOOR:
            if a is None:
                a = dict(reason='NOCROSS')
            if b is None:
                b = dict(reason='NOCROSS', PHISTABLE=False, TUNEDOK=False)
            break
        prev = (fl.lam, fl.Y, fl.g, fl.M, fl.t, lt[0], lt[1], Rd)
        xprev = lt[1]
        fl.step(H_STEP)
        L = BC.Lsparse(fl.lam)
    out['a'] = {k: v for k, v in a.items() if not k.startswith('_')}
    out['b'] = b
    out['PHI0'] = bool(a.get('reason') == 'VACUUM' and a.get('vacuum', {}).get('label') == 'PHI0')
    out['FIRSTD5'] = bool(a.get('first_is_D5'))
    out['PHISTABLE'] = bool(b.get('PHISTABLE'))
    out['TUNEDOK'] = bool(b.get('TUNEDOK'))
    out['t1_minus_tD5'] = (a.get('t1') - b.get('t_D5')) if ('t1' in a and 't_D5' in b) else None
    out['leaks'] = dict(ud=max(n_['U']['ud_leak'] for n_ in out['nodes']), Hphi=max(n_['U']['Hphi_leak'] for n_ in out['nodes']),
                        asym=max(n_['U']['asym'] for n_ in out['nodes']), portal_mix=max(n_['portal']['mix'] for n_ in out['nodes']))
    out['sparse_gap'] = dict(n=len(BC.GAP_LOG), dropped_max_rel=max(i_['dropped_max_rel'] for i_ in BC.GAP_LOG),
                             kept_min_rel=min(i_['kept_min_rel'] for i_ in BC.GAP_LOG),
                             dense_fallbacks=int(sum(i_['dense'] for i_ in BC.GAP_LOG)))
    out['seconds'] = round(time.time() - t0, 1)
    note(f"done: (a) {out['a']['reason']} {out['a'].get('vacuum', {}).get('label')} first D5 {out['FIRSTD5']} | "
         f"PHISTABLE {out['PHISTABLE']} | (t) {b.get('reason')}")
    return jsonable(out)
