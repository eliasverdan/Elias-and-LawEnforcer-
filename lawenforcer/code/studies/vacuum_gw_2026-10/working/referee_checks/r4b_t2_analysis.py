"""Referee r4b: analysis of the referee's T2 flows (r4a's saved tensors at the code's t_D5).

Per kappa (whichever r4a files exist):
  1. crossing: R(D5) at the end point and the Newton estimate of t_D5 (from r4a);
  2. the D5 ray with the referee's own spectrum (r_indep): B, D, the GW radius and depth, against the stored values;
  3. the GW identity at the crossing: the instantaneous dQ_D5/dt (beta contraction) against 2B (own spectrum);
  4. the bidoublet at the GW point: eigenvalues of the run portal K_phi(QD5) (a negative one would make phi = 0 unstable);
  5. the largest positive H mass term at mu0-like normalisation m^2 T that the GW minimum survives (m^2 rho^2 added on
     the ray: local minimum exists iff m^2 < max_rho[-dV1/drho / (2 rho)], computed numerically) and the analytic
     2 B rho*^2 / e;
  6. the colour-rank-4 decuplet C4 = I4 x uu^T ray: its own GW radius and depth against D5's (own spectrum), and the logs
     ln(rho_C4/mu*);
  7. kappa_ref only: an arena probe with the code's PotT2 and the referee's starts (100 Gaussian at log-uniform radii
     0.1-3 rho*, 40 targeted) and fixed-radius spheres c = 0.5, 1, 2;
  8. upper-edge points: the radial grid end (0.98/YM, the code's) and the run-yM end 0.98/yM(t), the bounded refinement,
     and G8 with the code's 54 starts if the refined point is a GW point.
Usage: python r4b_t2_analysis.py kappa[,kappa...] [arena]
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import time
import json
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
sys.path.insert(0, str(HERE))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
from scipy.optimize import minimize, minimize_scalar, brentq  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402
import r_indep as I  # noqa: E402

KAPS = [float(x) for x in sys.argv[1].split(',')]
DO_ARENA = len(sys.argv) > 2 and sys.argv[2] == 'arena'
T0 = time.time()
RUN = json.loads((W/'gw_run1.json').read_text(encoding='utf-8'))
REF = pathlib.Path(os.environ.get('REF_SCRATCH', str(_REPO / "scratch/gw_referee")))
OPT = dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50)
CPR = EC.cfg_params('R')
q5 = EC.QD5
named = EC.named_points()
qC4 = EC.q_of_H(named['C4_decuplet'])


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def Rv(q, L):
    qq = np.kron(q, q)
    return float(qq @ (L @ qq))/24/float(q @ q)**2


def haar(n, rng):
    Z = (rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)))/np.sqrt(2)
    Q, R = np.linalg.qr(Z)
    return Q*(np.diag(R)/np.abs(np.diag(R)))


def unit(q):
    return q*np.sqrt(2)/np.linalg.norm(q)


out = {}
for kap in KAPS:
    f = REF/f'T2ref_{kap:.6f}.json'
    if not f.exists():
        log(f'kappa {kap}: no r4a files; skipped')
        continue
    meta = json.loads(f.read_text(encoding='utf-8'))
    L = np.load(REF/f'T2ref_{kap:.6f}_LH.npy')
    LP = np.load(REF/f'T2ref_{kap:.6f}_LP.npy')
    g = np.array(meta['g'])
    yM = meta['yM']
    t = meta['t_end']
    mu = float(np.exp(t))
    code = RUN['T2'][f'{kap:.6f}']
    res = dict(kappa=kap, t=t, R_end=meta['R_D5_end'], t_newton=meta['t_newton'], dt_newton_minus_code=meta['dt_newton_minus_code'])
    log(f'kappa {kap}: referee flow ({meta["N"]} uniform steps, h = {meta["h"]:.4f}) to t = {t:.9f}: R(D5) = {meta["R_D5_end"]:+.3e}; '
        f'Newton crossing {meta["t_newton"]:.9f} (code {code["t_D5"]:.9f}; diff {meta["dt_newton_minus_code"]:+.2e}); '
        f'g {np.round(g, 8).tolist()} vs code {np.round(code["g_at_t"], 8).tolist()}; yM {yM:.8f} vs code {code["yM_at_t"]:.8f}')
    # 2. own spectrum on the D5 ray
    Q, Bc, Dc, parts = I.ray_coeffs(q5, L, g[0], g[2], yM, LP)
    rho, lr2 = I.gw_radius(Q, Bc, Dc, mu)
    Vgw = rho**4*(Q + Dc + Bc*lr2)
    an = code.get('analytic', {})
    log(f'  D5 ray (own spectrum): Q {Q:+.2e}, B {Bc:.8e} (code {an.get("B", float("nan")):.8e}), D {Dc:.8e} (code '
        f'{an.get("D", float("nan")):.8e}); rho* {rho:.8f} (code {code["radial"]["rho"]:.8f}); V {Vgw:+.6e} (code '
        f'{code["radial"]["V"]:+.6e}); rho*/mu* {rho/mu:.5f}; M_N = yM rho* = {yM*rho:.5f} mu0')
    log('    B by piece: ' + ', '.join(f'{k} {v["B"]:+.5e} ({v["n_massive"]} massive, {v["n_neg"]} negative)' for k, v in parts.items()))
    res.update(B=Bc, D=Dc, rho=rho, V=Vgw, parts=parts)
    # 3. the identity
    dQ = 4*meta['dRdt']['D5']
    log(f'  GW identity at the crossing: dQ_D5/dt (instantaneous, beta) {dQ:.8f} vs 2B {2*Bc:.8f}; rel diff {(dQ - 2*Bc)/(2*Bc):+.2e}')
    res['dQdt'] = dQ
    # 4. the bidoublet portal along D5 at the GW point
    kphi = np.linalg.eigvalsh((LP @ np.kron(q5, q5)).reshape(8, 8)/2)
    log(f'  bidoublet: eig K_phi(QD5) at the crossing (unit Takagi value) {np.round(kphi, 6).tolist()}; masses^2 at rho*: '
        f'{np.round(kphi*rho**2, 8).tolist()} (tree: 4 x 0 and 4 x 1/(2b) = {1/(2*I.B):.5f})')
    res['kphi'] = kphi.tolist()
    # 5. tolerable positive mass term m^2 T (T = rho^2 on the D5 ray)
    def dV1(r):
        return 4*r**3*(Q + Dc + Bc*np.log(r*r/mu**2)) + 2*Bc*r**3
    xs = np.exp(np.linspace(np.log(1e-3*rho), np.log(5*rho), 4000))
    crit = float(np.max(-dV1(xs)/(2*xs)))
    log(f'  largest m^2 (V += m^2 rho^2) keeping a local minimum on the D5 ray: {crit:.4e} mu0^2 (2 B rho*^2/e = '
        f'{2*Bc*rho**2/np.e:.4e}); m = {np.sqrt(crit):.4e} mu0 = {np.sqrt(crit)*9.766e14:.3e} GeV')
    res['m2_crit'] = crit
    # 6. the C4 decuplet ray
    Qc, Bcc, Dcc, pc = I.ray_coeffs(qC4, L, g[0], g[2], yM, LP)
    if Bcc > 0:
        rc, lrc = I.gw_radius(Qc, Bcc, Dcc, mu)
        Vc = rc**4*(Qc + Dcc + Bcc*lrc)
        log(f'  C4 ray: Q {Qc:+.4e}, B {Bcc:.5e}, D {Dcc:.5e}: radial min rho {rc:.6e} (rho_C4/mu* {rc/mu:.4f}, '
            f'ln {np.log(rc/mu):+.3f}), V {Vc:+.5e}; (V_C4 - V_D5)/|V_D5| = {(Vc - Vgw)/abs(Vgw):+.4f}; R_C4 {Rv(qC4, L):+.4e}; '
            f'largest |ln(m^2/mu*^2)| on the C4 ray at its min: '
            f'{max(abs(np.log(abs(k)*rc*rc/mu**2)) for k in np.concatenate([I.h_m2(qC4, L), I.vec_m2(I.H_of(qC4), g[0], g[2]), I.ferm_m2(I.H_of(qC4), yM)]) if abs(k) > 1e-12):.2f}')
        res.update(C4=dict(Q=Qc, B=Bcc, D=Dcc, rho=rc, V=Vc, gap=(Vc - Vgw)/abs(Vgw)))
    # 7./8. arena and edge
    pot = GC.PotT2(L, LP, t, g, yM)
    if Bcc > 0:
        vcc = pot(rc*qC4)[0]
        log(f'  C4 ray check with the code PotT2 at the referee radius: V {vcc:+.6e} (own {Vc:+.6e})')
    if kap > 1.1005:
        for lab, end in (('0.98/YM (code)', 0.98/EC.YM), ('0.98/yM(t) (run)', 0.98/yM)):
            xs = np.linspace(np.log(1e-3*mu), np.log(end), 200)
            vals = np.array([pot(np.exp(x)*q5)[0] for x in xs])
            i = int(np.argmin(vals))
            rr = minimize_scalar(lambda x: pot(np.exp(x)*q5)[0], bounds=(xs[max(i - 1, 0)], xs[min(i + 1, 199)]),
                                 method='bounded', options=dict(xatol=1e-13))
            rref = float(np.exp(rr.x))
            dVend = float(pot(end*q5)[1] @ q5)
            dV = lambda r_: float(pot(r_*q5)[1] @ q5)
            d2 = (dV(rref*(1 + 1e-4)) - dV(rref*(1 - 1e-4)))/(2e-4*rref)
            Vr = float(pot(rref*q5)[0])
            inter = rref < end*(1 - 1e-9)
            log(f'  edge [{lab}]: end rho {end:.6f}; grid argmin {i}; dV/drho at end {dVend:+.3e}; refined rho {rref:.6f} '
                f'(interior {inter}); V {Vr:+.5e}; d2 {d2:+.4e}; run Majorana mass yM(t) rho {yM*rref:.4f}')
            res[f'edge {lab}'] = dict(i=i, dVend=dVend, rho=rref, interior=inter, V=Vr, d2=d2)
            if lab.startswith('0.98/YM') and inter and Vr < 0 and d2 > 0:
                ar = GC.arena(pot, rref, Vr)
                log(f'    G8 at the refined point (code starts): {ar["n_D5"]}/{ar["n"]} on D5, bad {ar["n_bad"]}, GLOBAL {ar["GLOBAL"]}')
                res['arena_refined'] = dict(n_D5=ar['n_D5'], n_bad=ar['n_bad'], GLOBAL=ar['GLOBAL'])
    if DO_ARENA:
        scale = abs(Vgw)
        rng = np.random.default_rng(5150)
        starts = []
        for i in range(100):
            starts.append(('gauss', float(np.exp(rng.uniform(np.log(0.1), np.log(3.0)))), unit(rng.normal(size=72))))
        eps = np.array([[0, 1], [-1, 0]], complex)
        for i in range(40):
            k = i % 5
            if k == 0:
                U = haar(8, rng); H = U @ U.T; nm = 'spread'
            elif k == 1:
                V_ = haar(4, rng); H = np.kron(V_ @ V_.T, np.diag([1.0, 0.0])); nm = 'C4_rot'
            elif k == 2:
                X = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4)); H = np.kron(X - X.T, eps); nm = 'sextet'
            elif k == 3:
                v = rng.normal(size=8) + 1j*rng.normal(size=8); H = np.outer(v, v); nm = 'rank1'
            else:
                kk = 2 + (i//5) % 7
                Vv = rng.normal(size=(8, kk)) + 1j*rng.normal(size=(8, kk)); H = Vv @ Vv.T; nm = f'rank{kk}'
            starts.append((nm, float(rng.uniform(0.3, 2.0)), unit(EC.q_of_H(H))))

        def fun(q):
            V, gg = pot(q)
            return V/scale, gg/scale
        rows = []
        for nm, rad, u in starts:
            r_ = minimize(fun, rad*rho*u, jac=True, method='L-BFGS-B', options=OPT)
            cl = EC.classify(r_.x, CPR)
            rows.append(dict(start=nm, V=float(r_.fun*scale), D5=cl['D5_orbit'], wall=cl['wall'], sigma=cl['sigma_ratios'][:4],
                             colour=cl['colour_marg'], weak=cl['weak_marg']))
        nD5 = sum(x['D5'] for x in rows)
        bad = [x for x in rows if x['V'] < Vgw - 1e-9*scale and ((not x['D5']) or x['wall'])]
        non = [x for x in rows if not x['D5']]
        bn = min(non, key=lambda x: x['V']) if non else None
        log(f'  arena probe ({len(rows)} referee starts, code PotT2): {nD5} on D5, bad {len(bad)}; best non-D5 '
            + ('none' if bn is None else f'{bn["start"]} dV/|V*| {(bn["V"] - Vgw)/scale:+.4e} sigma {bn["sigma"]} colour {bn["colour"]} weak {bn["weak"]} wall {bn["wall"]}'))
        res['arena_probe'] = dict(n=len(rows), n_D5=nD5, n_bad=len(bad), best=bn)
        for c in (0.5, 1.0, 2.0):
            R_ = c*rho*np.sqrt(2)
            Vray = pot(c*rho*q5)[0]
            best = None
            for nm, u in [('gauss', unit(rng.normal(size=72))) for _ in range(6)] + [(s[0], s[2]) for s in starts[100:104]]:
                def fs(x):
                    n = np.linalg.norm(x)
                    qq = R_*x/n
                    V, gg = pot(qq)
                    return V/scale, (R_/n)*(gg - (gg @ x)*x/n**2)/scale
                r_ = minimize(fs, u, jac=True, method='L-BFGS-B', options=OPT)
                qq = R_*r_.x/np.linalg.norm(r_.x)
                V = pot(qq)[0]
                if best is None or V < best[0]:
                    best = (V, nm, EC.classify(qq, CPR)['D5_orbit'])
            log(f'  sphere c={c}: V(D5 ray) {Vray:+.6e}, sphere min {best[0]:+.6e} [{best[1]}], (min - ray)/|V*| '
                f'{(best[0] - Vray)/scale:+.3e}, on D5 orbit {best[2]}')
    out[str(kap)] = res
    del L, LP
(HERE/'r4b_t2_analysis_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
log('done')
