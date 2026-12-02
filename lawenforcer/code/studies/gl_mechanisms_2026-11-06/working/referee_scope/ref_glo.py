"""Referee check of GL-O (6 Nov 2026). Own code; W1's engine is imported read-only only for the RG flow (run_up,
run_down), the 37-invariant basis (val/grad/hess), the generators t_A and the Yukawa structures. Nothing of GL-O's
scope/ code is imported. GL-O's JSON outputs are read only for comparison at the end.

R1  own GW point: mu* (first zero of lambda_D5 below Lambda_b), A, B from own spectra (scalar Hessian eigenvalues,
    own vector mass matrix from the generators, fermion singular values), v = mu* exp(-A/2B - 1/4), M_WR.
R2  own (lambda_D5, K, Lam_h) on the (n, n_h) plane at m_R, mu*, v by a 5-term fit (a^4, a^3 b, a^2 b^2, a b^3, b^4).
R3  own tree matching with the GW heavy spectrum: D3 from finite differences (eps = 0.37) of W1's FastV gradient,
    own heavy subspace (complement of the Goldstones t_A n and of the Phi block), M2 = V_4''(n; mu*) + 8 B n n^T.
R4  two-field GW potential with the declared H_u mass (units v = 1):
      V = B a^4 (ln a^2 - 1/2) + K a^2 b^2 + Lam_h b^4 - K b^2:
    valley quartic (min over a at small b) and global minimum (grid + polish).
R5  two-field FULL one-loop potential at a fixed scale mu (couplings at mu; all 128 scalar, 21 vector, 3x16 Weyl masses
    as functions of (a, b), the declared H_u mass inside the scalar mass matrix), the H_u mass tuned to zero at the
    one-loop vacuum: valley quartic and global minimum, mu in {mu*, v, m_R}. (Selected points only.)
R6  128-field tree potential at mu (mu*, v) plus the declared H_u mass: multistart L-BFGS global minimum, its content,
    and its Hessian (negative modes). (Selected points only.)
Usage: python ref_glo.py   (from working/referee_scope/; writes ref_glo_output.json)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
W1DIR = NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'
SCOPE = NOTES / 'gl_mechanisms_2026-11-06' / 'scope'
sys.path.insert(0, str(W1DIR))
from w1_rg import W1, FastV          # noqa: E402  (read-only)

PI = math.pi
MR = 4.518000e13
G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
Y3 = 0.458480
PATS = {'S': (0.0, 0.0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
TOP = 2.435e18
KCW = 1.0 / (64 * PI * PI)

t00 = time.time()
w = W1(); C = w.C; Bs = w.M.B
o = C.off['P']
UP = np.array([o + 0, o + 2, o + 4, o + 6]); DN = np.array([o + 1, o + 3, o + 5, o + 7])
# own D5 vector: H_R = e e^T with e the (colour 3, SU(2)_R index 0) slot, i.e. the nu^c nu^c entry
e = np.zeros(8); e[2 * 3 + 0] = 1.0
n = C.assemble({'R': np.outer(e, e).reshape(4, 2, 4, 2).astype(complex)}); n /= np.linalg.norm(n)
nh = np.zeros(C.n); nh[o + 0] = 1.0
# checks of the D5 vector: Takagi rank one in Delta_R, stabiliser dimension 12
U = C.t @ n
sv = np.linalg.svd(U, compute_uv=False)
print(f'own D5: |n| = 1, stabiliser dim = {int((sv < 1e-10).sum())}, Goldstones = {int((sv > 1e-10).sum())}', flush=True)
HessN = np.array(Bs.hess(n)); HessH = np.array(Bs.hess(nh)); HessX = np.array(Bs.hess(n + nh)) - HessN - HessH
valN = Bs.val(n)
Mf_n = w.M.ys['f'](n); My_h = w.M.ys['y'](nh)
print(f'basis Hessians ready ({time.time() - t00:.1f} s); |M_y(n)| = {np.abs(w.M.ys["y"](n)).max():.1e}, '
      f'|M_f(n_h)| = {np.abs(w.M.ys["f"](nh)).max():.1e}', flush=True)

# Goldstones and heavy subspace (own)
Ug, sg, Vg = np.linalg.svd(U, full_matrices=False)
Gs = Vg[sg > 1e-10].T                           # 128 x 9
Eph = np.zeros((C.n, 8)); Eph[o:o + 8, :] = np.eye(8)
Q, _ = np.linalg.qr(np.concatenate([Gs, Eph], axis=1))
Pc = np.eye(C.n) - Q @ Q.T
wv, Vv = np.linalg.eigh(Pc); QH = Vv[:, wv > 0.5]
print(f'heavy subspace dim {QH.shape[1]}', flush=True)


def gdict(v):
    g, fam = w.unpack(v)
    return g, fam


def vec_m2(phi, g):
    gv = np.array([[g['4'], g['L'], g['R']][f] for f in C.factor])
    Uu = (C.t @ phi) * gv[:, None]
    return Uu @ Uu.T


def spectra_D5(c, g, fam):
    ms = np.linalg.eigvalsh(np.tensordot(c, HessN, axes=1))
    mv = np.linalg.eigvalsh(vec_m2(n, g))
    mf = []
    for cp in fam:
        MF = cp['f'] * Mf_n
        mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
    return ms, mv, np.array(mf)


def AB(c, g, fam):
    A = Bv = 0.0
    for m2, mult, cst in zip(spectra_D5(c, g, fam), (1.0, 3.0, -2.0), (1.5, 5.0 / 6.0, 1.5)):
        m2 = m2[np.abs(m2) > 1e-14]
        Bv += mult * np.sum(m2 ** 2); A += mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    return KCW * A, KCW * Bv


def plane_fit(c):
    pts = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2), (2, -1), (0.5, 1.5)]
    A = []; y = []
    for a, b in pts:
        A.append([a ** 4, a ** 3 * b, a * a * b * b, a * b ** 3, b ** 4]); y.append(float(c @ Bs.val(a * n + b * nh)))
    s, res, *_ = np.linalg.lstsq(np.array(A, float), np.array(y), rcond=None)
    return dict(lamD5=s[0], odd31=s[1], K=s[2], odd13=s[3], Lam_h=s[4])


def gw_point(su, sd, Lb):
    ts = np.linspace(math.log(Lb), math.log(MR), 2001)
    lam = np.array([sd.sol(t) @ valN for t in ts])
    k = np.where(lam <= 0)[0]
    if not len(k):
        return None
    k = k[0]
    tstar = brentq(lambda t: sd.sol(t) @ valN, ts[k], ts[k - 1], xtol=1e-13)
    cs = sd.sol(tstar); g, fam = gdict(su.sol(tstar))
    A, Bv = AB(cs, g, fam)
    v = math.exp(tstar) * math.exp(-A / (2 * Bv) - 0.25)
    gv, _ = gdict(su.sol(math.log(v)))
    mv = np.sqrt(np.linalg.eigvalsh(vec_m2(v * n, g)))
    return dict(tstar=tstar, mustar=math.exp(tstar), A=A, B=Bv, v=v, cs=cs, g=g, fam=fam,
                vec_masses_over_v=(mv / v).tolist(), MWR_diag=math.sqrt(vec_m2(v * n, g)[18, 18]))


def tree_match(c_m, cs, Bv, scalon_factor=1.0):
    """own tree matching: D3 by finite differences of FastV's gradient (exact for a cubic gradient)."""
    fv = FastV(w, c_m)
    eps = 0.37
    Gp = fv.val_grad((n + eps * nh)[None, :])[1][0]; Gm_ = fv.val_grad((n - eps * nh)[None, :])[1][0]
    G0_ = fv.val_grad(n[None, :])[1][0]
    D3 = (Gp + Gm_ - 2 * G0_) / eps ** 2
    Vpp = np.tensordot(cs, HessN, axes=1)
    M2 = QH.T @ Vpp @ QH
    nH = QH.T @ n
    M2 = M2 + scalon_factor * 8.0 * Bv * np.outer(nH, nH)
    dH = QH.T @ D3
    T_all = 0.125 * dH @ np.linalg.solve(M2, dH)
    ds = dH @ nH
    T_s = 0.125 * ds * ds / (nH @ M2 @ nH)
    pf = plane_fit(c_m)
    return dict(Lam_h=pf['Lam_h'], K=pf['K'], K_from_D3=ds / 4, T_all=T_all, T_s=T_s, T_t=T_all - T_s,
                lam_match=4 * (pf['Lam_h'] - T_all), lam_T4=4 * (pf['Lam_h'] - (T_all - T_s)),
                D3_goldstone=float(np.linalg.norm(Gs.T @ D3)), D3_phi=float(np.linalg.norm(D3[o:o + 8])),
                M2_min=float(np.linalg.eigvalsh(M2).min()))


# ---------------- two-field GW potential (R4) ----------------
def twofield_gw(Bv, K, Lh):
    V = lambda a, b: Bv * a ** 4 * (math.log(a * a) - 0.5) + K * a * a * b * b + Lh * b ** 4 - K * b * b if a > 0 else Lh * b ** 4 - K * b * b
    bs = np.array([0.01, 0.02, 0.03, 0.04])
    vals = []
    for b in bs:
        r = minimize_scalar(lambda a: V(a, b), bounds=(0.3, 1.5), method='bounded', options=dict(xatol=1e-13))
        vals.append(r.fun - V(1.0, 0.0))
    c4, c2 = np.polyfit(bs ** 2, np.array(vals) / bs ** 2, 1)
    best = None
    for a in np.linspace(0.0, 2.0, 201):
        for b in np.linspace(0.0, 3.0, 301):
            val = V(a, b)
            if best is None or val < best[0]:
                best = (val, a, b)
    r = minimize(lambda x: V(abs(x[0]), x[1]), [best[1] + 1e-3, best[2]], method='Nelder-Mead',
                 options=dict(xatol=1e-12, fatol=1e-15, maxiter=20000))
    return dict(valley_b4=c4, valley_b2=c2, formula=Lh - K * K / (4 * Bv), glob_a=abs(r.x[0]), glob_b=abs(r.x[1]),
                glob_V=r.fun, V_D5=V(1.0, 0.0), pure_b_depth=-K * K / (4 * Lh))


# ---------------- full one-loop two-field potential at fixed scale (R5) ----------------
class FullCW:
    def __init__(self, c, g, fam, mu_over_v, md2):
        self.c = c; self.g = g; self.fam = fam; self.L = math.log(mu_over_v ** 2); self.md2 = md2
        self.Hn = np.tensordot(c, HessN, axes=1); self.Hh = np.tensordot(c, HessH, axes=1)
        self.Hx = np.tensordot(c, HessX, axes=1)
        gv = np.array([[g['4'], g['L'], g['R']][f] for f in C.factor])
        self.Un = (C.t @ n) * gv[:, None]; self.Uh = (C.t @ nh) * gv[:, None]
        pf = plane_fit(c); self.lam = pf['lamD5']; self.K = pf['K']; self.Lh = pf['Lam_h']

    def V(self, a, b):
        Vt = self.lam * a ** 4 + self.K * a * a * b * b + self.Lh * b ** 4 - 0.5 * self.md2 * b * b
        Ms = a * a * self.Hn + a * b * self.Hx + b * b * self.Hh
        Ms[UP, UP] -= self.md2
        ms = np.linalg.eigvalsh(Ms)
        Uu = a * self.Un + b * self.Uh
        mv = np.linalg.eigvalsh(Uu @ Uu.T)
        mf = []
        for cp in self.fam:
            MF = cp['f'] * a * Mf_n + cp['y'] * b * My_h
            mf.append(np.linalg.svd(MF, compute_uv=False) ** 2)
        mf = np.concatenate(mf)

        def part(m2, cst):
            m2 = m2[np.abs(m2) > 1e-16]
            return np.sum(m2 ** 2 * (np.log(np.abs(m2)) - self.L - cst))
        return Vt + KCW * (part(ms, 1.5) + 3 * part(mv, 5.0 / 6.0) - 2 * part(mf, 1.5))


def full_cw_analysis(c, g, fam, mu_over_v, K_tree_v):
    # iterate the tuning: md2 such that d2V/db2 = 0 at the one-loop vacuum (a0, 0)
    md2 = 2 * K_tree_v
    for it in range(6):
        F = FullCW(c, g, fam, mu_over_v, md2)
        r = minimize_scalar(lambda a: F.V(a, 0.0), bounds=(0.3, 3.0), method='bounded', options=dict(xatol=1e-10))
        a0 = r.x
        hb = 1e-3
        d2 = (F.V(a0, hb) + F.V(a0, -hb) - 2 * F.V(a0, 0.0)) / hb ** 2
        md2 = md2 + d2
        if abs(d2) < 1e-9:
            break
    F = FullCW(c, g, fam, mu_over_v, md2)
    r = minimize_scalar(lambda a: F.V(a, 0.0), bounds=(0.3, 3.0), method='bounded', options=dict(xatol=1e-11))
    a0 = r.x; V0 = r.fun
    # radial curvature at the one-loop vacuum (scalon mass^2 / v^2)
    ha = 1e-3
    ms2 = (F.V(a0 + ha, 0) + F.V(a0 - ha, 0) - 2 * V0) / ha ** 2
    bs = np.array([0.02, 0.04, 0.06, 0.08])
    vals = []
    for b in bs:
        rr = minimize_scalar(lambda a: F.V(a, b), bounds=(0.5 * a0, 1.3 * a0), method='bounded', options=dict(xatol=1e-11))
        vals.append(rr.fun - V0)
    c4, c2 = np.polyfit(bs ** 2, np.array(vals) / bs ** 2, 1)
    # global minimum on a coarse grid, then polish
    best = None
    for a in np.linspace(0.0, 2.0, 21):
        for b in np.linspace(0.0, 2.4, 25):
            val = F.V(a, b)
            if best is None or val < best[0]:
                best = (val, a, b)
    rr = minimize(lambda x: F.V(abs(x[0]), abs(x[1])), [best[1] + 1e-3, best[2] + 1e-3], method='Nelder-Mead',
                  options=dict(xatol=1e-8, fatol=1e-12, maxiter=4000))
    return dict(mu_over_v=mu_over_v, md2=md2, a0=a0, V_D5=V0, scalon_m2=ms2, valley_b4=c4, valley_b2=c2,
                glob_a=abs(rr.x[0]), glob_b=abs(rr.x[1]), glob_V=rr.fun, lamD5_mu=F.lam, K_mu=F.K, Lam_h_mu=F.Lh)


# ---------------- 128-field tree minimisation with the declared mass (R6) ----------------
def tree128(c, md2, seed=7, nrand=14, down_mass=0.0):
    fv = FastV(w, c)

    def f(x):
        V, G = fv.val_grad(x[None, :]); V = V[0]; G = G[0].copy()
        V -= 0.5 * md2 * np.sum(x[UP] ** 2); G[UP] -= md2 * x[UP]
        if down_mass:
            V += 0.5 * down_mass * np.sum(x[DN] ** 2); G[DN] += down_mass * x[DN]
        return V, G
    rng = np.random.default_rng(seed)
    pf = plane_fit(c)
    bstar = math.sqrt(max(md2, 0) / (4 * pf['Lam_h']))
    starts = [bstar * nh, bstar * nh + 0.05 * rng.normal(size=C.n), 0.7 * n + 0.7 * nh, 0.3 * n + bstar * nh]
    for k in range(nrand):
        x = rng.normal(size=C.n); x *= rng.uniform(0.3, 2.0) / np.linalg.norm(x); starts.append(x)
    for k in range(8):
        x = np.zeros(C.n); x[o:o + 8] = rng.normal(size=8); x *= rng.uniform(0.5, 2.0) / np.linalg.norm(x); starts.append(x)
    res = []
    for s in starts:
        r = minimize(f, s, jac=True, method='L-BFGS-B', options=dict(maxiter=20000, gtol=1e-12, ftol=1e-15))
        res.append((r.fun, r.x))
    res.sort(key=lambda z: z[0])
    Vb, xb = res[0]
    blocks = dict(R=float(np.linalg.norm(xb[0:60])), L=float(np.linalg.norm(xb[60:120])),
                  P_up=float(np.linalg.norm(xb[UP])), P_dn=float(np.linalg.norm(xb[DN])))
    Hm = np.tensordot(c, np.array(Bs.hess(xb)), axes=1)
    Hm[UP, UP] -= md2
    if down_mass:
        Hm[DN, DN] += down_mass
    ev = np.linalg.eigvalsh(Hm)
    scale = max(1.0, np.abs(ev).max())
    return dict(V_min=Vb, blocks=blocks, n_neg=int((ev < -1e-8 * scale).sum()), n_zero=int((np.abs(ev) <= 1e-8 * scale).sum()),
                ev_min=float(ev.min()), pure_up_depth=-md2 * md2 / (16 * pf['Lam_h']),
                all_minima=[float(z[0]) for z in res[:8]], n_starts=len(starts))


POINTS = [('I', 1.0, 0.4, 'D'), ('I', 1.0, 0.5, 'D'), ('I', 1.0, 0.5681, 'S'), ('I', 1.0, 0.5681, 'H'), ('I', 1.0, 0.5681, 'D'),
          ('S', 30.0, 0.4, 'D'), ('S', 30.0, 0.5, 'D'), ('S', 30.0, 0.5681, 'S'), ('S', 30.0, 0.5681, 'H'), ('S', 30.0, 0.5681, 'D')]
HEAVY = {('I', 1.0, 0.5681, 'D'), ('I', 1.0, 0.4, 'D'), ('S', 30.0, 0.5681, 'D'), ('S', 30.0, 0.5681, 'S')}
LB = 1.0e16
glo = json.load(open(SCOPE / 'glo_run_output.json'))
glo_rec = {(r['cls'], r['lambdaN'], r['fmax'], r['pattern']): r for r in glo['records']}

out = []
upruns = {}
for (cls, lN, fm, pat) in POINTS:
    t0 = time.time()
    if (fm, pat) not in upruns:
        fam0 = [{'f': fm * PATS[pat][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
        upruns[(fm, pat)] = w.run_up(MR, G0, fam0, TOP)
    su = upruns[(fm, pat)]
    sd = w.run_down(su, lN * w.cN, LB, MR)
    gw = gw_point(su, sd, LB)
    cs, Bv, v = gw['cs'], gw['B'], gw['v']
    c_mR = sd.sol(math.log(MR)); c_v = sd.sol(math.log(v))
    pf = {k: plane_fit(cc) for k, cc in (('mR', c_mR), ('mustar', cs), ('v', c_v))}
    tm = tree_match(c_mR, cs, Bv)
    tm_s = tree_match(cs, cs, Bv)
    rec = dict(cls=cls, lambdaN=lN, fmax=fm, pattern=pat, mustar=gw['mustar'], A=gw['A'], B=Bv, v=v,
               MWR=gw['MWR_diag'], vec_masses_over_v=gw['vec_masses_over_v'][:12], plane=pf, match_mR=tm, match_mustar=tm_s)
    # two-field GW (P2-like) at mu* and with m_R couplings
    rec['twofield_mustar'] = twofield_gw(Bv, pf['mustar']['K'], pf['mustar']['Lam_h'])
    rec['twofield_mR'] = twofield_gw(Bv, pf['mR']['K'], pf['mR']['Lam_h'])
    g_ = glo_rec[(cls, lN, fm, pat)]
    rec['glo'] = dict(mustar=g_['mustar'], B=g_['B'], v=g_['v'], MWR=g_['MWR'], Lam_h=g_['match_mR']['Lam_h'],
                      K=g_['match_mR']['K'], T_s=g_['match_mR']['T_s'], T_t=g_['match_mR']['T_t'],
                      lam_match=g_['match_mR']['lam_match'], lam_T4=g_['match_mR']['lam_T4'])
    print(f"[{cls} lN {lN:g} f {fm:g} {pat}] mu* {gw['mustar']:.4e} (GL-O {g_['mustar']:.4e}) B {Bv:.6f} ({g_['B']:.6f}) "
          f"v {v:.4e} ({g_['v']:.4e}) M_WR {gw['MWR_diag']:.4e} ({g_['MWR']:.4e}); lightest vector/v {gw['vec_masses_over_v'][9]:.4f}",
          flush=True)
    print(f"   m_R plane: lamD5 {pf['mR']['lamD5']:+.6f} K {pf['mR']['K']:+.6f} Lam_h {pf['mR']['Lam_h']:+.6f} "
          f"(odd terms {pf['mR']['odd31']:+.1e}, {pf['mR']['odd13']:+.1e}); K/(2 Lam_h) {pf['mR']['K'] / (2 * pf['mR']['Lam_h']):.3f}; "
          f"K at mu* {pf['mustar']['K']:+.5f}, at v {pf['v']['K']:+.5f}", flush=True)
    print(f"   own tree match at m_R: T_s {tm['T_s']:.5f} (GL-O {g_['match_mR']['T_s']:.5f}) T_t {tm['T_t']:.2e} "
          f"({g_['match_mR']['T_t']:.2e}) lam_match {tm['lam_match']:+.5f} ({g_['match_mR']['lam_match']:+.5f}) "
          f"lam_T4 {tm['lam_T4']:+.5f} ({g_['match_mR']['lam_T4']:+.5f}); D3 Goldstone/Phi parts {tm['D3_goldstone']:.1e}/{tm['D3_phi']:.1e}; "
          f"K(D3) {tm['K_from_D3']:+.6f}; stability needs K^2 < 4 B Lam_h: K_max {2 * math.sqrt(Bv * pf['mR']['Lam_h']):.4f}", flush=True)
    tf = rec['twofield_mustar']
    print(f"   two-field GW (mu* couplings): valley b^4 {tf['valley_b4']:+.5f} vs Lam_h - K^2/4B {tf['formula']:+.5f}; "
          f"global min a {tf['glob_a']:.3f} b {tf['glob_b']:.3f} V {tf['glob_V']:+.5f} (D5 {tf['V_D5']:+.5f}; pure-b "
          f"{tf['pure_b_depth']:+.5f}); ratio {tf['glob_V'] / tf['V_D5']:.1f}", flush=True)
    if (cls, lN, fm, pat) in HEAVY:
        rec['fullcw'] = []
        for mu_lab, mu in (('mu*', gw['mustar']), ('v', v), ('m_R', MR)):
            c_mu = sd.sol(math.log(mu)); g_mu, fam_mu = gdict(su.sol(math.log(mu)))
            Kv = plane_fit(c_mu)['K']
            fc = full_cw_analysis(c_mu, g_mu, fam_mu, mu / v, Kv)
            fc['mu_label'] = mu_lab
            rec['fullcw'].append(fc)
            print(f"   full one-loop 2D at mu = {mu_lab} ({mu:.3e}): one-loop vacuum a0 {fc['a0']:.4f} v, V_D5 {fc['V_D5']:+.5f}, "
                  f"scalon m^2 {fc['scalon_m2']:.5f} v^2 (8B = {8 * Bv:.5f}); tuned md2 {fc['md2']:.5f} (2K = {2 * Kv:.5f}); "
                  f"valley b^4 {fc['valley_b4']:+.5f} (b^2 resid {fc['valley_b2']:+.1e}); global min a {fc['glob_a']:.3f} "
                  f"b {fc['glob_b']:.3f} V {fc['glob_V']:+.5f} ({fc['glob_V'] / fc['V_D5']:.1f} x D5)", flush=True)
        rec['tree128'] = []
        for mu_lab, mu in (('mu*', gw['mustar']), ('v', v)):
            c_mu = sd.sol(math.log(mu)); Kv = plane_fit(c_mu)['K']
            t1 = tree128(c_mu, 2 * Kv)
            t2 = tree128(c_mu, 2 * Kv, down_mass=2 * Kv)
            t1['mu_label'] = mu_lab; t2['mu_label'] = mu_lab + ' (+down mass)'
            rec['tree128'] += [t1, t2]
            for tt in (t1, t2):
                print(f"   128-field tree at mu = {tt['mu_label']}: V_min {tt['V_min']:+.5f} v^4 (pure-up {tt['pure_up_depth']:+.5f}; "
                      f"GW D5 {-Bv / 2:+.5f}); blocks {', '.join(f'{k} {val:.3f}' for k, val in tt['blocks'].items())}; "
                      f"Hessian negatives {tt['n_neg']}, zeros {tt['n_zero']}, min ev {tt['ev_min']:+.2e}; "
                      f"lowest minima {', '.join(f'{x:+.5f}' for x in tt['all_minima'][:5])}", flush=True)
    print(f'   ({time.time() - t0:.1f} s)', flush=True)
    for key in ('cs',):
        pass
    out.append(rec)


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    return x


json.dump(clean(out), open(HERE / 'ref_glo_output.json', 'w'), indent=1)
print(f'done in {time.time() - t00:.0f} s', flush=True)
