"""Referee check of GL-I (6 Nov 2026). Own code; W1's engine imported read-only for the flow and the basis.

G1  Algebra (SymPy): V/(B v^4) = x^2 (ln x - 1/2) + m x, x = phi^2/v^2, m = 6 xi H^2/(B v^2): the broken stationary
    point exists iff m < 2/e; it is the global minimum iff m < e^(-1/2). Also the tree-level double well's H < M_s/2.
G2  Conversions: V^(1/4)(r), H(Lambda_b); r at the BK18 / PR4 / P-ACT bounds; LiteBIRD 3 and 5 sigma; Starobinsky and
    R6 scalaron; the T_max coefficient (3/8)^(2/5) (40/pi^2)^(1/8) g*^(-1/8).
G3  Own GW points along Lambda_b with W1's flow continued below m_R (as GL-I does): v, B, M_WR on a fine grid;
    Lambda_b,crit at xi = 1/6 for the global and the existence criterion; overlap with the band; r there; xi_max(1e16).
G4  Restoration temperature from the one-loop thermal potential with the full J_B, J_F functions (no high-T
    expansion, no daisies), masses along D5 at mu*; against GL-I's high-T and free-energy values; the perturbative-
    reheating bound T_RH < (T_c/c)^2/sqrt(H Mbar).
Usage: python ref_gli.py (from working/referee_scope/; writes ref_gli_output.json)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
import sympy as sp
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'))
from w1_rg import W1          # noqa: E402

PI = math.pi; MPL = 2.435e18; AS = 2.1e-9
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
BAND = (0.6 * MR, 1.7 * MR)
PATS = {'S': (0.0, 0.0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
KCW = 1 / (64 * PI * PI)
out = {}

# ---------------- G1 ----------------
x, m = sp.symbols('x m', positive=True)
V = x ** 2 * (sp.log(x) - sp.Rational(1, 2)) + m * x
dV = sp.diff(V, x)                                  # 2 x ln x + m
xmin_of_g = sp.solve(sp.diff(2 * x * sp.log(x), x), x)[0]
m_exist = sp.simplify(-(2 * x * sp.log(x)).subs(x, xmin_of_g))
# global: V(x+) = 0 with dV = 0 -> eliminate m = -2 x ln x: V = -x^2 (ln x + 1/2)
xg = sp.exp(-sp.Rational(1, 2)); m_glob = sp.simplify(-(2 * x * sp.log(x)).subs(x, xg))
print(f'G1 dV/dx = {sp.simplify(dV)}; existence iff m < {m_exist} = {float(m_exist):.6f}; global iff m < {m_glob} = {float(m_glob):.6f}')
print(f'   at xi = 1/6 (m = H^2/(B v^2)): global iff H < {math.exp(-0.25):.4f} sqrt(B) v = {math.exp(-0.25) / math.sqrt(8):.4f} M_s; '
      f'existence iff H < {math.sqrt(2 / math.e):.4f} sqrt(B) v = {math.sqrt(2 / math.e) / math.sqrt(8):.4f} M_s (M_s = sqrt(8B) v)')
print('   tree double well (lam/4)(phi^2 - w^2)^2 + H^2 phi^2: broken minimum iff 2 H^2 < lam w^2 = M_s^2/2, i.e. H < M_s/2')
# numeric check of the algebra
for mm in (0.5, 0.6, 0.6065, 0.61, 0.7, 0.73, 0.74):
    f = lambda xx: xx * xx * (math.log(xx) - 0.5) + mm * xx
    r = minimize_scalar(f, bounds=(0.37, 3), method='bounded', options=dict(xatol=1e-12))
    d = 2 * r.x * math.log(r.x) + mm
    print(f'   m = {mm}: local min x = {r.x:.4f}, V = {r.fun:+.5f}, dV = {d:+.1e} -> {"global" if r.fun < 0 and abs(d) < 1e-6 else ("metastable" if abs(d) < 1e-6 else "none")}')

# ---------------- G2 ----------------
def V14(r):
    return (1.5 * PI * PI * AS * r * MPL ** 4) ** 0.25
def r_of(L):
    return L ** 4 / (1.5 * PI * PI * AS * MPL ** 4)
def H_of(L):
    return L * L / (math.sqrt(3) * MPL)
print(f'\nG2 V^(1/4) = {V14(0.01):.5e} (r/0.01)^(1/4) GeV; H(1e16) = {H_of(1e16):.4e} GeV; r(0.4e16) = {r_of(0.4e16):.3e}, '
      f'r(1.5e16) = {r_of(1.5e16):.3e}')
for nm, rb in (('BK18 0.036', 0.036), ('PR4+BK18 0.032', 0.032), ('P-ACT-LB-BK18 0.038', 0.038), ('5 sigma 5e-3', 5e-3),
               ('3 sigma 3e-3', 3e-3)):
    print(f'   {nm}: Lambda_b = {V14(rb):.4e}')
for N in (50, 60):
    print(f'   N = {N}: Starobinsky 12/N^2 -> {V14(12 / N ** 2):.3e}; scalaron 8/N^2 -> {V14(8 / N ** 2):.3e}')
for gs in (106.75, 200.0, 302.0):
    print(f'   T_max coefficient at g* = {gs}: {(3 / 8) ** 0.4 * (40 / PI ** 2) ** 0.125 * gs ** -0.125:.4f}')

# ---------------- G3 ----------------
t00 = time.time()
w = W1(); C = w.C; Bs = w.M.B
e = np.zeros(8); e[6] = 1.0
n = C.assemble({'R': np.outer(e, e).reshape(4, 2, 4, 2).astype(complex)}); n /= np.linalg.norm(n)
HessN = np.array(Bs.hess(n)); valN = Bs.val(n); Mf_n = w.M.ys['f'](n)


def vec_m2(phi, g):
    gv = np.array([[g['4'], g['L'], g['R']][f] for f in C.factor])
    U = (C.t @ phi) * gv[:, None]
    return U @ U.T


def kappas(c, g, fam):
    ks = np.linalg.eigvalsh(np.tensordot(c, HessN, axes=1))
    kv = np.linalg.eigvalsh(vec_m2(n, g))
    kf = np.concatenate([np.linalg.svd(cp['f'] * Mf_n, compute_uv=False) ** 2 for cp in fam])
    return ks, kv, kf


def gw(su, sd, Lb, mlow):
    ts = np.linspace(math.log(Lb), math.log(mlow), 3001)
    lam = np.array([sd.sol(t) @ valN for t in ts])
    k = np.where(lam <= 0)[0]
    if not len(k):
        return None
    k = k[0]
    tstar = brentq(lambda t: sd.sol(t) @ valN, ts[k], ts[k - 1], xtol=1e-13)
    cs = sd.sol(tstar); g, fam = w.unpack(su.sol(tstar))
    ks, kv, kf = kappas(cs, g, fam)
    A = Bv = 0.0
    for m2, mult, cst in ((ks, 1.0, 1.5), (kv, 3.0, 5 / 6), (kf, -2.0, 1.5)):
        m2 = m2[np.abs(m2) > 1e-14]
        Bv += mult * np.sum(m2 ** 2); A += mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    A *= KCW; Bv *= KCW
    v = math.exp(tstar) * math.exp(-A / (2 * Bv) - 0.25)
    MWR = math.sqrt(vec_m2(v * n, g)[18, 18])
    return dict(mustar=math.exp(tstar), B=Bv, v=v, MWR=MWR, ks=ks, kv=kv, kf=kf, fam=fam)


mlow = 5.0e12
rows = {}
for (fm, pat) in ((0.5681, 'D'), (0.5681, 'S')):
    fam0 = [{'f': fm * PATS[pat][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
    sdn = w.run_up(MR, G0, fam0, mlow)
    gl, faml = w.unpack(sdn.y[:, -1])
    su = w.run_up(mlow, gl, faml, 2.435e18)
    for lN in (30.0, 1.0):
        key = f'{pat}_{lN:g}'; rows[key] = []
        for Lb in np.geomspace(3e15, 2e16, 25):
            sd = w.run_down(su, lN * w.cN, Lb, mlow)
            r = gw(su, sd, Lb, mlow)
            if r is None:
                continue
            H = H_of(Lb)
            rows[key].append(dict(Lb=Lb, v=r['v'], B=r['B'], MWR=r['MWR'], mustar=r['mustar'], H=H,
                                  m_xi16=H * H / (r['B'] * r['v'] ** 2), r=r_of(Lb), res=r))
        R = rows[key]
        Lbs = np.array([q['Lb'] for q in R]); mm = np.array([q['m_xi16'] for q in R]); MW = np.array([q['MWR'] for q in R])
        def cross(target):
            f = np.log(mm) - math.log(target)
            k = np.where(np.diff(np.sign(f)) != 0)[0]
            if not len(k):
                return None
            k = k[0]
            return float(np.exp(np.interp(0, [f[k], f[k + 1]], [np.log(Lbs[k]), np.log(Lbs[k + 1])])))
        Lg, Le = cross(math.exp(-0.5)), cross(2 / math.e)
        lo = float(np.exp(np.interp(math.log(BAND[0]), np.log(MW), np.log(Lbs))))
        hi = float(np.exp(np.interp(math.log(BAND[1]), np.log(MW), np.log(Lbs))))
        k16 = int(np.argmin(np.abs(Lbs - 1e16)))
        xi_max16 = math.exp(-0.5) * R[k16]['B'] * R[k16]['v'] ** 2 / (6 * R[k16]['H'] ** 2)
        out[key] = dict(Lb_crit_global=Lg, Lb_crit_exist=Le, band_Lb=(lo, hi), r_crit_global=r_of(Lg) if Lg else None,
                        r_crit_exist=r_of(Le) if Le else None, ratio_Lb_MWR=[float(q['Lb'] / q['MWR']) for q in R],
                        xi_max_at_Lb=float(R[k16]['Lb']), xi_max=xi_max16)
        print(f'G3 {key}: in-band Lambda_b {lo:.3e}-{hi:.3e}; xi=1/6 global criterion fails above {Lg:.3e} (r {r_of(Lg):.2e}), '
              f'existence fails above {Le:.3e} (r {r_of(Le):.2e}); Lambda_b/M_WR {min(out[key]["ratio_Lb_MWR"]):.0f}-'
              f'{max(out[key]["ratio_Lb_MWR"]):.0f}; xi_max at {R[k16]["Lb"]:.2e}: {xi_max16:.4f}', flush=True)


# ---------------- G4 ----------------
def JB(y):
    return quad(lambda t: t * t * math.log1p(-math.exp(-math.sqrt(t * t + y))), 0, np.inf, limit=200)[0]


def JF(y):
    return quad(lambda t: t * t * math.log1p(math.exp(-math.sqrt(t * t + y))), 0, np.inf, limit=200)[0]


ygrid = np.concatenate([[0.0], np.geomspace(1e-6, 900.0, 600)])
JBt = np.array([JB(y) for y in ygrid]); JFt = np.array([JF(y) for y in ygrid])
print(f'\nG4 J_B(0) = {JBt[0]:.6f} (expect {-PI ** 4 / 45:.6f}); J_F(0) = {JFt[0]:.6f} (expect {7 * PI ** 4 / 360:.6f})', flush=True)


def Jb(y):
    return np.where(y > 900, 0.0, np.interp(y, ygrid, JBt))


def Jf(y):
    return np.where(y > 900, 0.0, np.interp(y, ygrid, JFt))


def thermal_Tc(res, Bv, v):
    ks = np.clip(res['ks'], 0, None); kv = np.clip(res['kv'], 0, None); kf = res['kf']
    # radial direction: put the scalon's one-loop curvature 8B in place of its zero tree entry
    ks = ks.copy(); ks[np.argmin(np.abs(ks))] = 8 * Bv

    def dV(phi, T):
        yb = ks * phi ** 2 / T ** 2; yv = kv * phi ** 2 / T ** 2; yf = kf * phi ** 2 / T ** 2
        th = (np.sum(Jb(yb) - JBt[0]) + 3 * np.sum(Jb(yv) - JBt[0]) - 2 * np.sum(Jf(yf) - JFt[0])) * T ** 4 / (2 * PI * PI)
        return Bv * phi ** 4 * (math.log(phi * phi / v / v) - 0.5) + th

    def deepest(T):
        phis = np.linspace(0.05 * v, 1.6 * v, 160)
        vals = [dV(p, T) for p in phis]
        k = int(np.argmin(vals))
        r = minimize_scalar(lambda p: dV(p, T), bounds=(phis[max(k - 1, 0)], phis[min(k + 1, len(phis) - 1)]), method='bounded')
        return r.fun
    Tc = brentq(lambda T: deepest(T), 0.01 * v, 0.5 * v, xtol=1e-4 * v)
    cT = (np.sum(ks) + 3 * np.sum(kv) + np.sum(kf)) / 24
    Tc_highT = v * math.sqrt(math.exp(-0.5) * Bv / cT)
    g_heavy = int((ks > 1e-6).sum()) + 3 * int((kv > 1e-6).sum()) + 7 / 8 * 2 * int((kf > 1e-6).sum())
    Tc_FE = v * (45 * Bv / (PI * PI * g_heavy)) ** 0.25
    return Tc, Tc_highT, Tc_FE, g_heavy, cT


out['G4'] = {}
for key in ('D_30', 'S_30', 'D_1', 'S_1'):
    R = rows[key]
    k16 = int(np.argmin(np.abs(np.array([q['Lb'] for q in R]) - 1e16)))
    q = R[k16]
    Tc, TcH, TcF, gh, cT = thermal_Tc(q['res'], q['B'], q['v'])
    c = 0.449
    TRH = lambda T: (T / c) ** 2 / math.sqrt(q['H'] * MPL)
    MN = sorted(np.sqrt(q['res']['kf']) * q['v'])[-3:]
    out['G4'][key] = dict(Lb=q['Lb'], v=q['v'], Tc_full=Tc, Tc_highT=TcH, Tc_FE=TcF, g_heavy=gh, cT=cT, TRH_full=TRH(Tc),
                          TRH_highT=TRH(TcH), TRH_FE=TRH(TcF), M_N=[float(x_) for x_ in MN], Tg=q['MWR'] / 13)
    print(f'G4 {key} at Lambda_b {q["Lb"]:.3e}: v {q["v"]:.3e}; T_c full one-loop {Tc:.3e} ({Tc / q["v"]:.4f} v), high-T {TcH:.3e} '
          f'({TcH / q["v"]:.4f} v, c_T {cT:.3f}), free energy {TcF:.3e} ({TcF / q["v"]:.4f} v, g_heavy {gh:.1f}); '
          f'T_RH max (c = 0.449, H = {q["H"]:.2e}): full {TRH(Tc):.2e}, high-T {TRH(TcH):.2e}, FE {TRH(TcF):.2e}; '
          f'heaviest nu_R {MN[-1]:.2e}; T_g {q["MWR"] / 13:.2e}', flush=True)


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items() if k not in ('res',)}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return o


out['rows'] = {k: [{kk: vv for kk, vv in q.items() if kk != 'res'} for q in R] for k, R in rows.items()}
json.dump(clean(out), open(HERE / 'ref_gli_output.json', 'w'), indent=1)
print(f'done in {time.time() - t00:.0f} s', flush=True)
