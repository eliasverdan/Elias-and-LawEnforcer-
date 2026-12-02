"""Referee check 2, continued: the Yukawa-dominated corner. With the gauge couplings switched off the quartic system
has an infrared-stable zero with a potential that is positive on my direction set (found by ref_solve.py reach2).
Here: for each (pattern, f_max, y3), find the infrared-stable zeros at g = 0, then switch the gauge couplings on,
g = t x (W1's values at m_R), t from 0 to 1, following each zero by Newton continuation. Reported: the t at which
the branch is lost (fold) or stops being infrared-stable in E, and what the zero looks like if it reaches t = 1.
Also: how far the one-loop Landau pole of the Yukawa couplings is from m_R at that point.
Usage: python ref_cont.py <D|S> """
import sys, json, time, math
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp
from scipy.linalg import null_space
from ref_lib import Ref, G0, fam_of, MR, K16
sys.stdout.reconfigure(encoding='utf-8')
r = Ref(); K = r.K; n = r.n; w = r.w; t0 = time.time()
P = lambda *a: print(*a, flush=True)
D = np.load('ref_scan_dirs.npz', allow_pickle=True); Pm = D['Pm']; kind = D['kind']
PT = np.array(w.Pm).T; QE = null_space(PT - np.eye(K), rcond=1e-9); dimE = QE.shape[1]
GW = np.einsum('mkl,mi,kj,lh->ijh', r.Gs, QE, QE, QE, optimize=True)


def system(g, fam):
    s, d = r.sd(g, fam); DW = QE.T @ (d[:, None] * QE); sW = QE.T @ s
    FW = lambda x: 0.5 * np.einsum('ijh,j,h->i', GW, x, x) + DW @ x + sW
    JW = lambda x: np.einsum('ijh,h->ij', GW, x) + DW
    return FW, JW, s, d


def unstable(c, d, full=False):
    J = np.einsum('mkl,l->mk', r.Gs, c) + np.diag(d)
    ev = np.linalg.eigvals(J if full else QE.T @ J @ QE); tol = 1e-8 * np.abs(ev).max()
    return int((ev.real <= tol).sum()), float(ev.real.min())


def newton(FW, JW, x, iters=30):
    for _ in range(iters):
        f = FW(x)
        if np.linalg.norm(f) < 1e-12 * (1 + np.linalg.norm(x)): return x, True
        try: x = x - np.linalg.solve(JW(x), f)
        except np.linalg.LinAlgError: return x, False
        if not np.isfinite(x).all() or np.linalg.norm(x) > 1e6: return x, False
    return x, np.linalg.norm(FW(x)) < 1e-9 * (1 + np.linalg.norm(x))


def pole(fm, pat, y3):
    """e-folds above m_R at which a Yukawa coupling passes sqrt(4 pi) (one loop, W1's beta_gy); None if not below 2.435e18 GeV."""
    fam0 = fam_of(fm, pat, y3); nf = 3
    def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in ('f', 'y')])
    def unpack(v): return {'4': v[0], 'L': v[1], 'R': v[2]}, [{'f': v[3 + 2 * i], 'y': v[4 + 2 * i]} for i in range(nf)]
    def rhs(t, v):
        g, fam = unpack(v); dg, dfam, _ = w.beta_gy(g, fam); return pack(dg, dfam)
    ev = lambda t, v: np.abs(v[3:]).max() - math.sqrt(4 * math.pi)
    ev.terminal = True
    if max(fm, y3) >= math.sqrt(4 * math.pi): return 0.0
    sol = solve_ivp(rhs, (0.0, math.log(2.435e18 / MR)), pack(dict(G0), fam0), method='RK45', rtol=1e-7, atol=1e-10, events=ev)
    return float(sol.t[-1]) if sol.status == 1 else None


pat = sys.argv[1]
grid = [(f, y) for f in (1.0, 1.5, 2.0, 2.5, 3.0, 3.5) for y in (0.65, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5)] if pat == 'D' else \
       [(f, y) for f in (1.5, 2.5, 3.5) for y in (0.65, 1.0, 2.0, 3.0, 3.5)]
out = []
rng = np.random.default_rng(606)
zero_g = {'4': 0.0, 'L': 0.0, 'R': 0.0}
for fm, y3 in grid:
    fam = fam_of(fm, pat, y3)
    FW, JW, s, d = system(zero_g, fam); ns = np.linalg.norm(s)
    zs = []
    for k in range(120):
        v = rng.normal(size=dimE); v /= np.linalg.norm(v); x0 = max(fm, y3) ** 2 * 10 ** rng.uniform(-2.0, 1.0) * v
        sol = least_squares(FW, x0, jac=JW, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
        x, ok = newton(FW, JW, sol.x, 8)
        if ok and np.linalg.norm(FW(x)) <= 1e-10 * (ns + np.linalg.norm(x)) and not any(np.linalg.norm(x - z) <= 1e-6 * (np.linalg.norm(x) + np.linalg.norm(z)) for z in zs):
            zs.append(x)
    st = [z for z in zs if unstable(QE @ z, d)[0] == 0]
    rec = dict(pat=pat, f=fm, y=y3, zeros_g0=len(zs), stable_g0=len(st), branches=[])
    line = f'{pat} f {fm} y3 {y3}: at g = 0, {len(zs)} zeros in E, {len(st)} infrared-stable'
    for z in st:
        x = z.copy(); tlast = 0.0; why = 'reached t = 1'; tstab = None
        for t in np.linspace(0.0, 1.0, 201)[1:]:
            g = {a: float(t) * v for a, v in G0.items()}
            FWt, JWt, s_t, d_t = system(g, fam)
            xn, ok = newton(FWt, JWt, x)
            if not ok or np.linalg.norm(xn - x) > 0.5 * (np.linalg.norm(x) + 1e-12):
                why = 'branch lost (fold)'; break
            x = xn; tlast = float(t)
            nu, lo = unstable(QE @ x, d_t)
            if nu > 0 and tstab is None: tstab = float(t)
        c = QE @ x; g = {a: tlast * v for a, v in G0.items()}; _, _, s_t, d_t = system(g, fam)
        V = Pm @ c; nuE, loE = unstable(c, d_t); nuF, loF = unstable(c, d_t, True)
        br = dict(t_last=tlast, why=why, t_first_unstable=tstab, c=c.tolist(), cnorm=float(np.linalg.norm(c)), nuE=nuE, nuF=nuF, minRe=loE,
                  Vmin=float(V.min()), Vmin_kind=str(kind[int(np.argmin(V))]), Vmax=float(V.max()))
        rec['branches'].append(br)
        line += (f'; branch: {why} (last t {tlast:.3f}; first unstable in E at t {tstab}); at the last point |c| {br["cnorm"]:.2f}, unstable in E/F {nuE}/{nuF}, '
                 f'lowest Re eigenvalue {loE:+.3f}, V on my directions from {br["Vmin"]:+.4f} ({br["Vmin_kind"]}) to {br["Vmax"]:+.4f}')
    pl = pole(fm, pat, y3); rec['pole_efolds'] = pl
    line += f'; Yukawa above sqrt(4 pi) after ' + ('more than 10.9 e-folds (not below 2.435e18 GeV)' if pl is None else f'{pl:.2f} e-folds')
    P(line); out.append(rec)
json.dump(out, open(f'ref_cont_{pat}.json', 'w'))
P('sec', round(time.time() - t0, 1))
