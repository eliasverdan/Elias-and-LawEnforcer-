"""Referee HSL, dynamics (UNSCORED; not part of PROTOCOL_HSL). Usage: ref_dyn.py X TAG SPEC [SPEC ...]
SPEC = case:scen:noise:seed, case in A (xi_t 0, xi_d 1/6), D (1/6, 1/6); scen S1 or S2a (as PROTOCOL_HSL Q2);
noise in
  all    Starobinsky noise on all 18 components (the protocol's model);
  trip   noise on the two triplet coordinates only, doublets get only the initial seed (HSL's suggested follow-up);
  d5off  noise on all components, but the doublet noise is switched off while the field is in the D5/mirror
         neighbourhood (|A| >= 0.5), where the light doublet is exactly conformal (m_eff^2 = 2 H^2) in case A.
Integrator: the referee's own BAOAB Langevin splitting (exact Ornstein-Uhlenbeck step for friction 3H + noise),
DT = 0.1. Noise temperature kT = 3 H^4 / (8 pi^2) per component (overdamped limit: H/2pi per e-fold; Starobinsky's
3H^4/(8 pi^2 m^2) variance). Start: N(0, (H/2pi)^2) on all 18 components, zero velocity."""
from ref_common import *
from scipy.optimize import minimize

x = float(sys.argv[1]); TAG = sys.argv[2]; SPECS = sys.argv[3:]
P, tun = setup(x)
y_fv = P.y_fv.copy(); s0 = float(y_fv[0]); V_fv = P.V(y_fv, 'F'); yl = P.y_light.copy()
CASES = dict(A=(0.0, 1 / 6), D=(1 / 6, 1 / 6), C=(1 / 12, 1 / 6))
DT = 0.1


def sched(scen):
    if scen == 'S1':
        def s(t, N):
            Nc = min(N, 30.0); H = 0.7 - 0.6 * Nc / 30.0; Hd = -0.02 * H if N < 30 else 0.0
            return H, 6 * (2 * H * H + Hd), True, N >= 30.0
        return s, 0.7
    Hi = 0.5 if scen == 'S2a' else 0.354; t1 = 40.0 / Hi

    def s(t, N):
        if t < t1:
            return Hi, 12 * Hi * Hi, True, False
        H = Hi / (1 + 1.5 * Hi * (t - t1)); return H, 3 * H * H, False, t >= t1 + 60.0
    return s, Hi


def classify_frozen_def(y):
    """PROTOCOL_HSL s.1 endpoint classes, quench = L-BFGS on V_F (same options as the protocol's SYM classify)."""
    r = minimize(lambda z: P.V_and_grad(z, 'F'), y, jac=True, method='L-BFGS-B',
                 options=dict(maxiter=600, gtol=1e-10, ftol=1e-15))
    q = r.x; A = (q[0] ** 2 - q[1] ** 2) / s0 ** 2; d = float(np.linalg.norm(q[2:])); ratio = P.V(q, 'F') / V_fv
    if np.linalg.norm(q) <= 0.05 * s0: c = 'origin'
    elif A >= 0.5 and d <= 0.25 * s0: c = 'D5'
    elif A <= -0.5 and d <= 0.25 * s0: c = 'mirror'
    elif abs(A) <= 0.1 and d >= 0.5 * s0 and ratio >= 3.3: c = 'doublet'
    else: c = 'other'
    return dict(cls=c, A=float(A), d=d, ratio=float(ratio))


def run(case, scen, noise, seed):
    xt, xd = CASES[case]; f = VR(P, xt, xd); sc, Hs = sched(scen)
    rng = np.random.default_rng(seed)
    y = rng.normal(size=DIM) * Hs / (2 * math.pi); v = np.zeros(DIM)
    t = 0.0; N = 0.0; H, R, nz, done = sc(t, N); V, g = f(y, R)
    ev = dict(reach=None, dbl=None); left = False; trk = []; k = 0
    while not done:
        v -= 0.5 * DT * g; y = y + 0.5 * DT * v                       # B, A
        Hm, _, nzm, _ = sc(t + 0.5 * DT, N + 0.5 * H * DT)              # O at the midpoint
        c = math.exp(-3 * Hm * DT); kT = 3 * Hm ** 4 / (8 * math.pi ** 2)
        mask = np.ones(DIM)
        A_now = (y[0] ** 2 - y[1] ** 2) / s0 ** 2
        if noise == 'trip': mask[2:] = 0.0
        if noise == 'd5off' and abs(A_now) >= 0.5: mask[2:] = 0.0
        amp = math.sqrt((1 - c * c) * kT) if nzm else 0.0
        v = c * v + amp * mask * rng.normal(size=DIM)
        y = y + 0.5 * DT * v                                            # A
        N += Hm * DT; t += DT
        H, R, nz, done = sc(t, N); V, g = f(y, R)
        v -= 0.5 * DT * g                                               # B
        if not np.all(np.isfinite(y)): break
        A = (y[0] ** 2 - y[1] ** 2) / s0 ** 2; d = float(np.linalg.norm(y[2:]))
        if ev['reach'] is None and abs(A) >= 0.5 and d <= 0.25 * s0: ev['reach'] = (round(N, 2), round(H, 3))
        if ev['dbl'] is None and d > 0.5 * s0: ev['dbl'] = (round(N, 2), round(H, 3))
        if ev['reach'] is not None and (abs(A) < 0.25 or d > 0.5 * s0): left = True
        if k % 50 == 0:
            trk.append((round(t, 2), round(N, 2), round(H, 3), round(A, 3), round(d, 4), round(abs(y[2:] @ yl[2:]), 5),
                        round(math.hypot(y[0], y[1]), 3)))
        k += 1
    lres = float(abs(y[2:] @ yl[2:])); dperp = float(np.linalg.norm(y[2:] - (y[2:] @ yl[2:]) * yl[2:]))
    cf = classify_frozen_def(y)
    res = dict(x=x, case=case, scen=scen, noise=noise, seed=seed, N_end=N, H_end=H, A_raw=float((y[0] ** 2 - y[1] ** 2) / s0 ** 2),
               d_raw=float(np.linalg.norm(y[2:])), light_resid=lres, d_perp=dperp, reached=ev['reach'], dbl=ev['dbl'],
               stayed=ev['reach'] is not None and not left, y_end=y.tolist(), track=trk, **{'q_' + kk: vv for kk, vv in cf.items()})
    log(f'RUN x{x:g} {case} {scen} noise={noise} seed={seed}: reached D5/mirror nbhd {ev["reach"]} stayed {res["stayed"]}; '
        f'doublets>0.5s0 {ev["dbl"]}; raw end A {res["A_raw"]:+.3f} |d| {res["d_raw"]:.4f} (light {lres:.2e}, rest {dperp:.2e}); '
        f'frozen-definition quench -> {cf["cls"]} (A {cf["A"]:+.3f} |d| {cf["d"]:.3e} V/Vfv {cf["ratio"]:.4f})')
    return res


allr = []
for sp in SPECS:
    case, scen, noise, seed = sp.split(':')
    t1 = time.time(); r = run(case, scen, noise, int(seed)); r['sec'] = round(time.time() - t1, 1); allr.append(r)
    jdump(f'ref_dyn_{TAG}.json', allr)
log('done')
