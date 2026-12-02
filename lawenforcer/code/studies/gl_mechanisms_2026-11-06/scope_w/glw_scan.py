"""Test GL-W scan (protocol working/GLW_PROTOCOL.txt). Machinery copied verbatim from the referee's ref_item8.py.
Original docstring: Referee item 8 (information only; cannot change GL-O's frozen verdict). Is the instability specific to putting the
bidoublet inside the shape-neutral norm (premise B1)?

Boundary conditions at Lambda_b = 1e16 GeV (A = Tr R^dag R + Tr L^dag L, P = Tr Phi^dag Phi; W1's norm is (A + P)^2):
  N   : lambda_N (A + P)^2                 (W1's B1; control, reproduces GL-O)
  X0  : lambda_N A^2                       (bidoublet quartic and portal zero at Lambda_b: gauge loops generate both)
  X01 : lambda_N [A^2 + 0.1 (2AP + P^2)]   (bidoublet terms at 10 % of the norm)
  XP  : lambda_N [A^2 + P^2]               (bidoublet quartic at the norm value, portal zero)
For each: W1's down-run (engine read-only), own GW point (mu*, B, v), (lambda_D5, K, Lam_h) at m_R by a plane fit,
the stability ratio K^2/(4 B Lam_h), the two-field matched SM quartic 4 (Lam_h - K^2/4B), M_h by own two-loop SM
running when an electroweak vacuum exists, and whether D5 still goes flat first: min over mu in [mu*, Lambda_b] of Lam_h,
and a multistart minimisation of V_4(mu*) on the unit sphere (FastV, L-BFGS on the radial-penalty objective).
Usage: python ref_item8.py (from working/referee_scope/)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.integrate import solve_ivp
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
sys.path.insert(0, str(NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'))
from w1_rg import W1, FastV          # noqa: E402

PI = math.pi; KCW = 1 / (64 * PI * PI)
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480; LB = 1.0e16
PATS = {'S': (0.0, 0.0, 1.0), 'D': (1.0, 1.0, 1.0)}
t00 = time.time()
w = W1(); C = w.C; Bs = w.M.B
o = C.off['P']
e = np.zeros(8); e[6] = 1.0
n = C.assemble({'R': np.outer(e, e).reshape(4, 2, 4, 2).astype(complex)}); n /= np.linalg.norm(n)
nh = np.zeros(C.n); nh[o] = 1.0
HessN = np.array(Bs.hess(n)); valN = Bs.val(n); valH = Bs.val(nh); Mf_n = w.M.ys['f'](n)
A2 = w.expand(lambda p: (p[:o] @ p[:o]) ** 2 / 4.0)
P2 = w.expand(lambda p: (p[o:] @ p[o:]) ** 2 / 4.0)
AP = w.expand(lambda p: (p[:o] @ p[:o]) * (p[o:] @ p[o:]) / 4.0)
print(f'expansion check: |A2 + 2AP + P2 - cN| = {np.abs(A2 + 2 * AP + P2 - w.cN).max():.1e}', flush=True)


def vec_m2(phi, g):
    gv = np.array([[g['4'], g['L'], g['R']][f] for f in C.factor])
    U = (C.t @ phi) * gv[:, None]
    return U @ U.T


def plane(c):
    pts = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1)]
    M = np.array([[a ** 4, a * a * b * b, b ** 4] for a, b in pts], float)
    y = np.array([c @ Bs.val(a * n + b * nh) for a, b in pts])
    s, *_ = np.linalg.lstsq(M, y, rcond=None)
    return s


def gw(su, sd):
    ts = np.linspace(math.log(LB), math.log(MR), 2001)
    lam = np.array([sd.sol(t) @ valN for t in ts])
    k = np.where(lam <= 0)[0]
    if not len(k):
        return None
    k = k[0]
    tstar = brentq(lambda t: sd.sol(t) @ valN, ts[k], ts[k - 1], xtol=1e-13)
    cs = sd.sol(tstar); g, fam = w.unpack(su.sol(tstar))
    ks = np.linalg.eigvalsh(np.tensordot(cs, HessN, axes=1)); kv = np.linalg.eigvalsh(vec_m2(n, g))
    kf = np.concatenate([np.linalg.svd(cp['f'] * Mf_n, compute_uv=False) ** 2 for cp in fam])
    A = Bv = 0.0
    for m2, mult, cst in ((ks, 1.0, 1.5), (kv, 3.0, 5 / 6), (kf, -2.0, 1.5)):
        m2 = m2[np.abs(m2) > 1e-14]
        Bv += mult * np.sum(m2 ** 2); A += mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    A *= KCW; Bv *= KCW
    v = math.exp(tstar) * math.exp(-A / (2 * Bv) - 0.25)
    return dict(tstar=tstar, mustar=math.exp(tstar), B=Bv, v=v, cs=cs, MWR=math.sqrt(vec_m2(v * n, g)[18, 18]))


def sphere_min(c, nstart=12, seed=3):
    fv = FastV(w, c)
    rng = np.random.default_rng(seed)

    def obj(p):
        r = math.sqrt(p @ p); q = p / r
        V, G = fv.val_grad(q[None, :]); V = V[0]; G = G[0]
        gp = (G - (G @ q) * q) / r
        return V + (r * r - 1) ** 2, gp + 4 * (r * r - 1) * p
    starts = [n, nh, (n + nh) / math.sqrt(2), (n + 0.3 * nh)] + [rng.normal(size=C.n) for _ in range(nstart)]
    best = None
    for s in starts:
        s = s / np.linalg.norm(s)
        r = minimize(obj, s, jac=True, method='L-BFGS-B', options=dict(maxiter=5000, gtol=1e-10, ftol=1e-14))
        q = r.x / np.linalg.norm(r.x)
        val = float(fv.val_grad(q[None, :])[0][0])
        if best is None or val < best[0]:
            best = (val, q)
    q = best[1]
    return dict(Vmin=best[0], normR=float(np.linalg.norm(q[:60])), normL=float(np.linalg.norm(q[60:120])),
                normP=float(np.linalg.norm(q[120:])))


# ---- own two-loop SM (as ref_sm.py) ----
k1 = 1 / (16 * PI * PI)


def beta(t, y):
    g1, g2, g3, yt, lam = y
    g12, g22, g32, yt2 = g1 * g1, g2 * g2, g3 * g3, yt * yt; gp2 = 0.6 * g12; k2 = k1 * k1
    b1 = k1 * 41 / 10 * g1 ** 3 + k2 * g1 ** 3 * (199 / 50 * g12 + 27 / 10 * g22 + 44 / 5 * g32 - 17 / 10 * yt2)
    b2 = -k1 * 19 / 6 * g2 ** 3 + k2 * g2 ** 3 * (9 / 10 * g12 + 35 / 6 * g22 + 12 * g32 - 3 / 2 * yt2)
    b3 = -k1 * 7 * g3 ** 3 + k2 * g3 ** 3 * (11 / 10 * g12 + 9 / 2 * g22 - 26 * g32 - 2 * yt2)
    byt = k1 * yt * (4.5 * yt2 - 8 * g32 - 2.25 * g22 - 17 / 12 * gp2) + k2 * yt * (
        -12 * yt2 ** 2 + yt2 * (131 / 16 * gp2 + 225 / 16 * g22 + 36 * g32 - 12 * lam) + 6 * lam ** 2 + 1187 / 216 * gp2 ** 2
        - 3 / 4 * gp2 * g22 + 19 / 9 * gp2 * g32 - 23 / 4 * g22 ** 2 + 9 * g22 * g32 - 108 * g32 ** 2)
    bl = k1 * (24 * lam ** 2 - 6 * yt2 ** 2 + 12 * lam * yt2 - 9 * lam * g22 - 3 * lam * gp2 + 3 / 8 * (2 * g22 ** 2 + (g22 + gp2) ** 2)) \
        + k2 * (-312 * lam ** 3 - 144 * lam ** 2 * yt2 + 36 * lam ** 2 * (3 * g22 + gp2) - 3 * lam * yt2 ** 2 + 80 * lam * g32 * yt2
                + lam * yt2 * (45 / 2 * g22 + 85 / 6 * gp2) + lam * (-73 / 8 * g22 ** 2 + 39 / 4 * g22 * gp2 + 629 / 24 * gp2 ** 2)
                + 30 * yt2 ** 3 - 32 * g32 * yt2 ** 2 - 8 / 3 * gp2 * yt2 ** 2 + yt2 * (-9 / 4 * g22 ** 2 + 21 / 2 * g22 * gp2 - 19 / 4 * gp2 ** 2)
                + 305 / 16 * g22 ** 3 - 289 / 48 * g22 ** 2 * gp2 - 559 / 48 * g22 * gp2 ** 2 - 379 / 48 * gp2 ** 3)
    return [b1, b2, b3, byt, bl]


def init(lam, Mt=172.57, als=0.1180, MW=80.3692):
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    return [math.sqrt(5 / 3) * gY, g2, g3, yt, lam]


def lam_mR(lMt):
    s = solve_ivp(beta, (math.log(172.57), math.log(MR)), init(lMt), method='DOP853', rtol=1e-11, atol=1e-14)
    return s.y[4, -1]


def Mh_of(lm):
    if lam_mR(1e-4) > lm:
        return None
    l = brentq(lambda x: lam_mR(x) - lm, 1e-4, 0.4, xtol=1e-12)
    return 125.15 + (l - 0.12604 + 0.00004 * (172.57 - 173.34)) / 0.00206


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    return x



import hashlib
_b = (HERE.parent / 'working' / 'GLW_PROTOCOL.txt').read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest() == '08d327f640d091810daccf230620aace8e7be2f4ca3a61bdcf4bd2b39f42405d'
CASESET = [(0.5681, 'D', 1.0), (0.5681, 'D', 30.0), (0.5681, 'S', 1.0)]
LPS = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1]; SS = [0.0, 0.5, 1.0]
ci = int(sys.argv[1]); fm, pat, lN = CASESET[ci]
fam0 = [{'f': fm * PATS[pat][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
su = w.run_up(MR, G0, fam0, 2.435e18)
out = []
for lP in LPS:
    for s in SS:
        kap = s * math.sqrt(lN * lP)
        c0 = lN * A2 + lP * P2 + 2 * kap * AP
        sd = w.run_down(su, c0, LB, MR)
        r = gw(su, sd)
        if r is None:
            print(f'{pat} lN {lN:g} lP {lP:g} s {s}: no GW point', flush=True); out.append(dict(lP=lP, s=s, gw=False)); continue
        lD, K, Lh = plane(sd.sol(math.log(MR)))
        ts = np.linspace(r['tstar'], math.log(LB), 120)
        Lh_min = min(float(sd.sol(t) @ valH) for t in ts)
        lam_match = 4 * (Lh - K * K / (4 * r['B']))
        Mh = Mh_of(lam_match) if lam_match > 0 else None
        sm = sphere_min(r['cs'])
        order = (sm['Vmin'] >= -1e-9) and (sm['normR'] ** 2 + sm['normL'] ** 2 >= 0.99 ** 2) and (Lh_min > 0)
        ok = bool(order and Mh is not None)
        rec = dict(lP=lP, s=s, gw=True, mustar=r['mustar'], B=r['B'], MWR=r['MWR'], K=K, Lam_h=Lh, Lh_min=Lh_min,
                   lam_match=lam_match, Mh=Mh, sphere=sm, order=bool(order), admissible=ok)
        out.append(rec)
        print(f"{pat} lN {lN:g} lP {lP:<7g} s {s}: MWR {r['MWR']:.3e} K {K:+.5f} Lam_h {Lh:+.5f} Lh_min {Lh_min:+.5f} "
              f"lam_m {lam_match:+.5f} Mh {('%.1f' % Mh) if Mh else '-'} | sphere {sm['Vmin']:+.2e} dec {math.hypot(sm['normR'], sm['normL']):.3f} "
              f"| ORDER {order} ADMISSIBLE {ok}", flush=True)
json.dump(clean(out), open(HERE / f'glw_scan_case{ci}.json', 'w'), indent=1)
print(f'done in {time.time() - t00:.0f} s', flush=True)
