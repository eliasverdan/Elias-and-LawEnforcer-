"""pl_common.py -- shared code for the frozen Planck-scale tests P, Q and VA.

Protocol: RESULTS_2026-09-24_planck_scale_tests.md (frozen 24 Sep 2026, prefix sha256 31f5796c...5fa0).
Every script that imports this module must call startup(__file__) first. It recomputes the sha256 of the frozen
prefix, prints it and aborts on mismatch.

ENGINE.
- pt_engine.py (the 24 Sep engine) is imported unchanged; its own start-up check, which refers to the 24 Sep protocol,
  is not called.
- One function binding is replaced at run time, in this process only: pt_engine.upper_start -> pl_upper_start below.
  - It generalises the start of the downward PS run, so that the Yukawas at Lambda can be free unknowns (P, Q)
    instead of the spectral relations, and so that the quartics at k_tr can carry the W9 offsets.
  - With cfg['pl_yukawa'] == 'spectral' and no offsets it is the original function line for line. Control K-PL2 checks
    this end to end.

PARAMETRISATION (P, Q).
- The protocol's unknowns y_t(k_tr), y_nu(k_tr) and f(k_tr) are parametrised by their values at Lambda.
- Gauge and Yukawa running between Lambda and k_tr do not involve the quartics, so along each gauge solution the two
  sets correspond one to one. The values at k_tr are the ones reported.
- The Dirac condition is n(m_R) = cfg['n_target'] (default 1). In W4, N is removed at M_N > m_R, where y_nu ceases to
  exist, so the condition is imposed at M_N (recorded as n_scale).
- S3 (left-right parity at m_R, no Lambda) uses lr_run_point: the unknowns are the PS couplings at m_R.

VA MACHINERY.
- X in M_{4x2}(C); z = vec(X) with index 2*alpha + i (alpha the SU(4) index, i the SU(2)_R index).
- Real coordinates phi = (x, y) with z = (x + i y)/sqrt2, the engine's real_form convention.
- V4 = alpha (tr X^+X)^2 + beta_X tr((X^+X)^2), i.e. lambda_abcd = alpha T1 + beta_X T2, with V = lambda_abcd phi^4/4!.
- One-loop general formula (engine header): 16 pi^2 beta_abcd = Lambda2 - 8 kappa H + 3 A + LambdaY - 3 LambdaS.
"""
import sys, pathlib, hashlib, math, time, json
HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import pt_engine as E                      # puts scripts/_deps on sys.path
import numpy as np
import scipy
from scipy.optimize import root, brentq

ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-24_planck_scale_tests.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '31f5796ce167de4cb7f971bb493fd8db6de68944b3f9303d007ff241fd3c5fa0'
# The committed 24 Sep engine (18338dc), used by every 24 Sep run2 log. The run1 logs recorded earlier drafts of the
# same file (0a0de675..., 30c3b3ca...), with identical numbers. pl_controls run1 compared against 30c3b3ca by mistake.
ENGINE_SHA_24SEP = '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777'
PI = math.pi
K1 = E.K1
I = E.INPUTS
MNU_TARGET = 0.050          # eV, protocol section 0
MNU_TARGET_W8 = 0.058       # eV, variation W8
# the 24 Sep gauge fit (A and C.1), used only as a starting guess
A_GUESS_X = np.array([math.log(3.8216e13), math.log(1.2201e15 / 3.8216e13), 4 * PI / 0.53128 ** 2])


# ----------------------------------------------------------------------------------------------------------------
# 0. start-up: frozen-prefix hash
# ----------------------------------------------------------------------------------------------------------------
def protocol_hash():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def startup(script_file):
    h = protocol_hash()
    print('protocol', PROTO.name, flush=True)
    print('frozen_prefix_sha256 =', h, flush=True)
    if h != EXPECTED_SHA:
        print('ABORT: frozen prefix hash differs from', EXPECTED_SHA, flush=True)
        sys.exit(2)
    print('frozen_prefix_check = PASS', flush=True)
    for f in (script_file, __file__, E.__file__):
        p = pathlib.Path(f).resolve()
        print('source_sha256', p.name, '=', sha_file(p), flush=True)
    print('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__, flush=True)
    print('interpreter', sys.executable, flush=True)
    print('run_started', time.strftime('%Y-%m-%d %H:%M:%S'), flush=True)
    return h


def save_json(name, obj):
    (RESULTS / name).write_text(json.dumps(obj, indent=2, default=E.json_default), encoding='utf-8')


# ----------------------------------------------------------------------------------------------------------------
# 1. the generalised start of the downward PS run (replaces pt_engine.upper_start in this process)
# ----------------------------------------------------------------------------------------------------------------
def pl_upper_start(x, n, cfg):
    """Returns (t_start, y_start, up) for the downward PS run.
    cfg['pl_yukawa'] = 'spectral': the spectral relations at Lambda (A.1), as the original function;
                     = 'free'    : gauge (g, g, g) at Lambda and Yukawas cfg['pl_yuk_L'] = (y_t, y_nu, f) at Lambda.
    Planck quartics: run gauge (two loop) and Yukawas (one loop) up from Lambda to k_tr with the quartics frozen at
    zero, then set the quartics to cfg['pl_q_ktr'] (default zero; W9 uses +-0.003)."""
    tR, u, aU = x
    tL = tR + u
    g = math.sqrt(4 * PI / aU)
    mode = cfg.get('pl_yukawa', 'spectral')
    if mode == 'spectral':
        yL = E.boundary_at_Lambda(g, n)
    elif mode == 'free':
        yt, yn, f = cfg['pl_yuk_L']
        yL = [g, g, g, yt, yn, f, 0.0, 0.0, 0.0]
    else:
        raise ValueError('pl_yukawa must be spectral or free')
    if cfg['quartics'] == 'spectral':
        if mode != 'spectral':
            raise ValueError('free Yukawas are used only with Planck-scale quartics')
        return tL, yL, None
    tk = math.log(cfg['k_tr'])
    y_up = list(yL); y_up[6] = y_up[7] = y_up[8] = 0.0
    P = E.ps_params(cfg, True, True); P['freeze_quartics'] = True
    up = E.integrate(E.ps_rhs, tL, tk, y_up, args=(P,), dense=False)
    yk = list(up.y[:, -1])
    q = cfg.get('pl_q_ktr', (0.0, 0.0, 0.0))
    yk[6], yk[7], yk[8] = float(q[0]), float(q[1]), float(q[2])
    return tk, yk, up


E.upper_start = pl_upper_start               # the disclosed run-time rebinding (see the module docstring)


def cfg_pl(**kw):
    base = dict(quartics='planck', k_tr=E.MPL_RED, pl_yukawa='free', pl_yuk_L=None, pl_q_ktr=(0.0, 0.0, 0.0),
                mnu_target=MNU_TARGET)
    base.update(kw)
    return E.default_cfg(**base)


# ----------------------------------------------------------------------------------------------------------------
# 2. the P and Q driver
# ----------------------------------------------------------------------------------------------------------------
def couplings_at_mR(tr):
    """PS couplings at mu = m_R (on the PS trajectory if m_R >= mu_m, else at the matching scale), as diagnostics()."""
    if tr.x[0] >= tr.tm:
        return np.array(E.ps_state(tr, tr.x[0])[0])
    return np.array(tr.yps_m)


def box_h(gL, gR):
    GL, GR = gL * gL, gR * gR
    return 3.0 / 8.0 * (2 * GL * GL + 2 * GR * GR + (GL + GR) ** 2)


def _finish(tr, c, out):
    """Observables shared by the unified driver (run_point) and the left-right driver (lr_run_point, S3)."""
    tMt = math.log(c['Mt_in'])
    ysm = tr.sm.sol(tMt)
    ainv_t, _ = E.targets_alpha_inv(c)
    out['gauge_res'] = 4 * PI / np.asarray(ysm[:3]) ** 2 - ainv_t
    out['yt_Mt'], out['lam_Mt'] = float(ysm[3]), float(ysm[4])
    out['Mh'], out['Mt'] = E.invert_pole(ysm[4], ysm[3], c['alphas'], c['dlam'], c['dyt'])
    yR = couplings_at_mR(tr)
    out['y_mR'] = [float(v) for v in yR]
    out['n_mR'] = float(yR[4] ** 2 / yR[3] ** 2)
    out['n_cond'], out['n_scale'] = out['n_mR'], 'm_R'
    if tr.v3 is not None and tr.v3['t_N'] > tr.x[0]:
        # W4 removes N at M_N > m_R, so y_nu does not exist at m_R: the Dirac relation is imposed at M_N instead
        ytN = float(E.ps_state(tr, tr.v3['t_N'])[0][3])
        out['n_cond'], out['n_scale'] = float(tr.v3['ynu_MN'] ** 2 / ytN ** 2), 'M_N (W4)'
    yk = tr.segments[0][0].y[:, 0]
    out['y_ktr'] = [float(v) for v in yk]
    bh = box_h(yk[1], yk[2])
    out['betacond'] = float((6 * yk[3] ** 4 + 2 * yk[4] ** 4 - bh) / bh)
    d = E.diagnostics(tr, c)
    out['diag'] = d
    out['mnu'] = float(d['neutrino']['m_nu3_min_eV'])
    return out


def run_point(u, cfg):
    """One complete down-run for u = (ln m_R, ln(Lambda/m_R), alpha_U^-1, y_t(Lambda), y_nu(Lambda), f(Lambda))."""
    c = dict(cfg)
    c['pl_yuk_L'] = (float(u[3]), float(u[4]), float(u[5]))
    tr = E.down_run(np.array(u[:3], float), 0.0, c, t_end=math.log(I['MZ']), dense=True)
    out = dict(tr=tr, cfg=c, u=[float(v) for v in u])
    _finish(tr, c, out)
    out['mR'], out['Lambda'], out['g'] = math.exp(u[0]), math.exp(u[0] + u[1]), math.sqrt(4 * PI / u[2])
    return out


def lr_run_point(v, cfg):
    """S3, left-right parity at m_R instead of unification at Lambda.
    v = (ln m_R, g4(m_R), gL(m_R) = gR(m_R), y_t(m_R), y_nu(m_R), f(m_R)). Gauge and Yukawas run up from m_R to k_tr
    with the quartics frozen at zero; the quartics are set at k_tr; the full PS run comes down to the matching scale;
    tree matching and the SM run follow, exactly as in the unified driver."""
    tR, g4R, gLR, ytR, ynR, fR = [float(q) for q in v]
    c = dict(cfg)
    tk = math.log(c['k_tr'])
    P = E.ps_params(c, True, True); P['freeze_quartics'] = True
    up = E.integrate(E.ps_rhs, tR, tk, [g4R, gLR, gLR, ytR, ynR, fR, 0.0, 0.0, 0.0], args=(P,), dense=False)
    yk = list(up.y[:, -1])
    q = c.get('pl_q_ktr', (0.0, 0.0, 0.0))
    yk[6], yk[7], yk[8] = float(q[0]), float(q[1]), float(q[2])
    tm = tR + math.log(c['match_c'])
    seg = E.integrate(E.ps_rhs, tk, tm, yk, args=(E.ps_params(c, True, True),), dense=True)
    yps = list(seg.y[:, -1])
    g1, g2, g3 = E.match_ps_to_sm(yps, c['v7'], c['content'])
    lam0 = yps[6] - yps[7] ** 2 / yps[8]
    sm = E.integrate(E.sm_rhs, tm, math.log(I['MZ']), [g1, g2, g3, yps[3], lam0], args=(c['sm_loops'], c['qcd4']),
                     dense=True)
    tr = E.Trajectory()
    tr.x, tr.n, tr.mR, tr.tm, tr.up, tr.t_start = np.array([tR, 0.0, 0.0]), None, math.exp(tR), tm, up, tk
    tr.tL = max(tR, tm)
    tr.segments, tr.v3, tr.yps_m = [(seg, True, True)], None, yps
    tr.lam_match, tr.lam_h_match, tr.has_s_match = lam0, yps[6], True
    tr.sm, tr.y_end = sm, sm.y[:, -1]
    out = dict(tr=tr, cfg=c, u=[float(q) for q in v])
    _finish(tr, c, out)
    out['mR'], out['Lambda'], out['g'] = math.exp(tR), float('nan'), float('nan')
    return out


def residual(u, cfg, mode, point_fn=None):
    r = (point_fn or run_point)(u, cfg)
    r4 = (r['Mt'] - cfg['Mt_in']) if mode == 'P' else r['betacond']
    res = np.concatenate([r['gauge_res'], [r4, r['n_cond'] - cfg.get('n_target', 1.0),
                                           math.log(max(r['mnu'], 1e-300) / cfg['mnu_target'])]])
    return res, r


def solve(cfg, mode, guess, tol=1e-8, point_fn=None):
    """Simultaneous solve of the gauge fit (3) and the three conditions of P or Q, in the six unknowns u."""
    def fun(u):
        try:
            return residual(u, cfg, mode, point_fn)[0]
        except Exception:
            return np.full(6, 1.0e3)
    sol = root(fun, np.asarray(guess, float), method='hybr', options=dict(xtol=1e-13, maxfev=1200))
    try:
        res, r = residual(sol.x, cfg, mode, point_fn)
    except Exception as e:
        return dict(u=sol.x, res=np.full(6, np.nan), ok=False, message='final evaluation failed: %s' % e,
                    nfev=int(sol.nfev), point=None)
    return dict(u=sol.x, res=res, ok=bool(np.all(np.isfinite(res)) and np.max(np.abs(res)) < tol),
                message=str(sol.message), nfev=int(sol.nfev), point=r)


def solve_Q(cfg, guess, tol_Mt=1e-6, itmax=30, point_fn=None):
    """Q: M_t is an output; the input couplings at mu = M_t are re-evaluated at the predicted M_t until self-consistent."""
    c = dict(cfg)
    s = None
    for it in range(itmax):
        s = solve(c, 'Q', guess, point_fn=point_fn)
        if not s['ok']:
            s['Mt_iterations'] = it
            return s
        Mt_new = s['point']['Mt']
        if abs(Mt_new - c['Mt_in']) < tol_Mt:
            s['Mt_iterations'] = it
            return s
        c = dict(c); c['Mt_in'] = Mt_new
        guess = s['u']
    s['ok'] = False
    s['message'] = 'M_t self-consistency not reached'
    s['Mt_iterations'] = itmax
    return s


# ----------------------------------------------------------------------------------------------------------------
# 3. Standard Model helpers (controls K-PL1, Q.0 and S2)
# ----------------------------------------------------------------------------------------------------------------
def sm_couplings_at(Mt, Mh, als, MW, mu, loops=2):
    c = E.buttazzo_couplings(Mt, Mh, als, MW)
    y0 = [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']]
    s = E.integrate(E.sm_rhs, math.log(Mt), math.log(mu), y0, args=(loops, False))
    return s.y[:, -1]


def sm_dlam_dt(y, loops=2):
    return E.sm_rhs(0.0, list(y), loops, False)[4]


# ----------------------------------------------------------------------------------------------------------------
# 4. VA machinery: the (4,1,2) quartic tensor and its one-loop beta function on explicit generators
# ----------------------------------------------------------------------------------------------------------------
def gens_412():
    """Real 16x16 generators of SU(4) (15) and SU(2)_R (3) on phi = (x, y), z = vec(X), index 2*alpha + i."""
    t4 = [np.kron(t, np.eye(2)) for t in E.su_gens(4)]
    t2 = [np.kron(np.eye(4), t) for t in E.su_gens(2)]
    return [E.real_form(t) for t in t4], [E.real_form(t) for t in t2]


def quad_form(terms, n):
    """Symmetric B with phi.B.phi = sum c phi_p phi_q over terms (c, p, q)."""
    B = np.zeros((n, n))
    for (c, p, q) in terms:
        B[p, q] += c / 2.0
        B[q, p] += c / 2.0
    return B


def t4_from_forms(B, C):
    """Fourth-derivative tensor of (phi.B.phi)(phi.C.phi), B and C symmetric."""
    e = lambda s, P, Q: np.einsum(s, P, Q)
    return 4.0 * (e('ab,cd->abcd', B, C) + e('ab,cd->abcd', C, B) + e('ac,bd->abcd', B, C)
                  + e('ac,bd->abcd', C, B) + e('ad,bc->abcd', B, C) + e('ad,bc->abcd', C, B))


def invariant_tensors_412():
    """T1 <-> (tr X^+X)^2 and T2 <-> tr((X^+X)^2), both in the normalisation V = lambda_abcd phi^4/4!."""
    n = 16
    Id = np.eye(n)
    T1 = 0.25 * t4_from_forms(Id, Id)                     # (tr X^+X)^2 = (phi.phi)^2/4
    xi = lambda a, i: 2 * a + i
    yi = lambda a, i: 8 + 2 * a + i
    T2 = np.zeros((n,) * 4)
    for i in range(2):
        for j in range(2):
            Re = quad_form([(0.5, xi(a, i), xi(a, j)) for a in range(4)] + [(0.5, yi(a, i), yi(a, j)) for a in range(4)], n)
            Im = quad_form([(0.5, xi(a, i), yi(a, j)) for a in range(4)] + [(-0.5, yi(a, i), xi(a, j)) for a in range(4)], n)
            T2 += t4_from_forms(Re, Re) + t4_from_forms(Im, Im)
    return T1, T2


def X_from_phi(phi):
    z = (phi[:8] + 1j * phi[8:]) / math.sqrt(2.0)
    return z.reshape(4, 2)


def quartic_value(T, phi):
    return float(np.einsum('abcd,a,b,c,d->', T, phi, phi, phi, phi) / 24.0)


def gauge_box(Rlists, couplings):
    """3 A_abcd (the gauge box of the general formula), for generator lists Rlists with couplings."""
    G = np.array([g * R for (Rs, g) in zip(Rlists, couplings) for R in Rs])
    M = np.einsum('Aab,Bbc->ABac', G, G)
    K = M + np.transpose(M, (1, 0, 2, 3))                 # {G_A, G_B}; the sign of theta = -iR cancels in A
    A = (np.einsum('ABab,ABcd->abcd', K, K, optimize=True) + np.einsum('ABac,ABbd->abcd', K, K, optimize=True)
         + np.einsum('ABad,ABbc->abcd', K, K, optimize=True))
    return 3.0 * A


def casimir_matrix(Rlists, couplings):
    """C2 = sum_A g_A^2 theta^A theta^A = -sum_A g_A^2 R^A R^A."""
    return -sum(g * g * R @ R for (Rs, g) in zip(Rlists, couplings) for R in Rs)


def lam2(L):
    """Lambda2_abcd of the general formula (the scalar loop)."""
    return (np.einsum('abef,efcd->abcd', L, L, optimize=True) + np.einsum('acef,efbd->abcd', L, L, optimize=True)
            + np.einsum('adef,efbc->abcd', L, L, optimize=True))


def project(Tlist, B):
    """Least-squares coefficients of B on the tensors Tlist, and the relative residual."""
    M = np.array([[np.vdot(Ti, Tj) for Tj in Tlist] for Ti in Tlist])
    v = np.array([np.vdot(Ti, B) for Ti in Tlist])
    c = np.linalg.solve(M, v)
    resid = B - sum(ci * Ti for ci, Ti in zip(c, Tlist))
    return c, float(np.linalg.norm(resid) / max(np.linalg.norm(B), 1e-300))


def sm_doublet_box(g2, gY):
    """Gauge box of the SM Higgs doublet from the same code, projected on (H^+H)^2."""
    R2 = [E.real_form(t) for t in E.su_gens(2)]
    RY = [E.real_form(0.5 * np.eye(2, dtype=complex))]
    Id = np.eye(4)
    T = 0.25 * t4_from_forms(Id, Id)                      # |H|^4 = (phi.phi)^2/4
    B = gauge_box([R2, RY], [g2, gY])
    return project([T], B)


def va_coefficients():
    """Monomial coefficients of 16 pi^2 beta for (alpha, beta_X): gauge boxes, Casimirs and scalar loops."""
    R4, R2 = gens_412()
    T1, T2 = invariant_tensors_412()
    out = dict()
    boxes = {}
    for (lab, g4, gR) in [('g4^4', 1.0, 0.0), ('gR^4', 0.0, 1.0), ('sum', 1.0, 1.0)]:
        c, rres = project([T1, T2], gauge_box([R4, R2], [g4, gR]))
        boxes[lab] = (c, rres)
    c44, cRR, c11 = boxes['g4^4'][0], boxes['gR^4'][0], boxes['sum'][0]
    out['box'] = dict(alpha=dict(g4_4=c44[0], g4_2gR_2=c11[0] - c44[0] - cRR[0], gR_4=cRR[0]),
                      beta=dict(g4_4=c44[1], g4_2gR_2=c11[1] - c44[1] - cRR[1], gR_4=cRR[1]),
                      proj_residual=max(v[1] for v in boxes.values()))
    C4 = casimir_matrix([R4, R2], [1.0, 0.0])
    CR = casimir_matrix([R4, R2], [0.0, 1.0])
    out['casimir'] = dict(c4=float(np.mean(np.diag(C4))), cR=float(np.mean(np.diag(CR))),
                          offdiag=float(max(np.max(np.abs(C4 - np.mean(np.diag(C4)) * np.eye(16))),
                                            np.max(np.abs(CR - np.mean(np.diag(CR)) * np.eye(16))))))
    L11, r11 = project([T1, T2], lam2(T1))
    L22, r22 = project([T1, T2], lam2(T2))
    Ls, rs = project([T1, T2], lam2(T1 + T2))
    L12 = Ls - L11 - L22
    out['scalar'] = dict(alpha=dict(aa=L11[0], ab=L12[0], bb=L22[0]), beta=dict(aa=L11[1], ab=L12[1], bb=L22[1]),
                         proj_residual=max(r11, r22, rs))
    return out, (R4, R2, T1, T2)
