"""Second-method checks of the W1 Gildener-Weinberg scale (reported below the marker of W1_PROTOCOL.txt; cannot change
a verdict). Written 5-6 Nov 2026 after the K3 scan, before these checks were run.

Method 1 (protocol, k3_scan.py): mu* where lambda_D5 = c . B(n_D5) vanishes; v = mu* exp(-A/2B - 1/4); M_WR from
the vector mass matrix at v n_D5.

Check (a), engine against direct masses. Along D5 the one-loop functional gives
  16 pi^2 d lambda/dt = 1/2 tr V''(n)^2 + 3/2 tr M_V(n)^4 - tr (M_F M_F^dag)^2 + 4 gamma_R lambda,
with V''(n) the Hessian of the fitted quartic at the unit D5 point, M_V and M_F the vector and fermion mass matrices
there. The engine computes the left side from fitted structure constants (Gm, T, F of w1_fit.npz); the right side is
computed here directly from eigenvalues and singular values. Compared at 25 scales between m_R and Lambda_b.

Method 2, renormalisation-scale variation. At scale mu, with every coupling run to mu by the same RGEs,
  V(phi; mu)/phi^4 = lambda(mu) + A(mu) + 2 B(mu) (ln phi - ln mu),
whose minimum is phi_min = mu exp(-(lambda + A)/2B - 1/4) (exact, since every mass scales as phi along the ray).
At mu = mu* this is method 1. Elsewhere the spread of M_WR(mu) measures the higher-order (two-loop) uncertainty that a
one-loop computation cannot fix. mu runs over [max(m_R, mu* e^-0.5), mu* e^1].
Cases: Lambda_b = 1e16; (f_max, pattern) in {(1e-5, H), (0.5681, S), (0.5681, H), (0.5681, D)}; lambda_N = 1 and the
band-edge lambda_N of k3_scan_output.json."""
import sys, math, json, pathlib
import numpy as np
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
from w1_rg import W1, special_starts
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480; BAND = (0.6 * MR, 1.7 * MR)
PI = math.pi; K16 = 16 * PI * PI
w = W1(); C = w.C; sp = special_starts(w); nD5 = sp['D5_R']
H_D5 = np.array(w.M.B.hess(nD5)); vD5 = w.M.B.val(nD5)
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}

def spectra(c, g, fam):
    Vpp = np.tensordot(c, H_D5, axes=1); ms = np.linalg.eigvalsh(Vpp)
    MV = np.linalg.eigvalsh(C.mass2(nD5, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = cp['f'] * w.M.ys['f'](nD5) + cp['y'] * w.M.ys['y'](nD5)
        mf += list(np.linalg.svd(MF, compute_uv=False)**2)
    return ms, MV, np.array(mf)

def AB(c, g, fam):
    A = B = 0.0
    for m2, n, cst in zip(spectra(c, g, fam), (1.0, 3.0, -2.0), (1.5, 5 / 6, 1.5)):
        m2 = m2[np.abs(m2) > 1e-14]
        B += n * np.sum(m2**2); A += n * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
    return A / (64 * PI * PI), B / (64 * PI * PI)

def gammaR(g, fam):
    y2 = sum(w.Y2[('R', s)] * sum(cp[s]**2 for cp in fam) for s in ('f', 'y'))
    c2 = sum(w.C2[('R', f)] * g[f]**2 for f in ('4', 'L', 'R'))
    return y2 - 3.0 * c2

def direct_beta(c, g, fam):
    ms, MV, mf = spectra(c, g, fam)
    lam = c @ vD5
    return (0.5 * np.sum(ms**2) + 1.5 * np.sum(MV**2) - np.sum(mf**2) + 4 * gammaR(g, fam) * lam) / K16

def MWR_at(phi, g):
    M2 = C.mass2(phi * nD5, {0: g['4'], 1: g['L'], 2: g['R']})
    return math.sqrt(M2[18, 18])

k3 = json.load(open(HERE / 'k3_scan_output.json'))
edge = {(r['fmax'], r['pattern']): r['lambdaN_band_upper_edge'] for r in k3 if r['Lb'] == 1.0e16}
out = []
Lb = 1.0e16
for fm, pat in ((1e-5, 'H'), (0.5681, 'S'), (0.5681, 'H'), (0.5681, 'D')):
    mult = PATS[pat]
    fam0 = [{'f': fm * mult[i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
    su = w.run_up(MR, G0, fam0, 2.435e18)
    for lN in sorted({1.0, edge[(fm, pat)]}):
        sd = w.run_down(su, lN * w.cN, Lb, MR)
        # check (a)
        rel = []
        for t in np.linspace(math.log(MR), math.log(Lb), 25):
            c = sd.sol(t); g, fam = w.unpack(su.sol(t))
            lhs = vD5 @ w.beta_c(c, g, fam); rhs = direct_beta(c, g, fam)
            rel.append(abs(lhs - rhs) / max(abs(lhs), abs(rhs), 1e-30))
        # method 1
        vals = np.array([sd.y[:, k] @ vD5 for k in range(len(sd.t))]); k = np.where(vals <= 0)[0][0]
        tstar = brentq(lambda t: sd.sol(t) @ vD5, sd.t[k], sd.t[k - 1], xtol=1e-12)
        cs = sd.sol(tstar); g, fam = w.unpack(su.sol(tstar)); A, B = AB(cs, g, fam)
        v1 = math.exp(tstar - A / (2 * B) - 0.25); M1 = MWR_at(v1, g)
        dl = vD5 @ w.beta_c(cs, g, fam)
        # method 2
        scan = []
        for tmu in np.linspace(max(math.log(MR), tstar - 0.5), tstar + 1.0, 7):
            c = sd.sol(tmu); g2, fam2 = w.unpack(su.sol(tmu)); lam = c @ vD5; A2, B2 = AB(c, g2, fam2)
            phi = math.exp(tmu - (lam + A2) / (2 * B2) - 0.25)
            scan.append(dict(mu=math.exp(tmu), lam=lam, phi_min=phi, MWR=MWR_at(phi, g2)))
        Ms = [s['MWR'] for s in scan]
        rec = dict(fmax=fm, pattern=pat, Lb=Lb, lambdaN=lN, check_a_max_rel=max(rel), mustar=math.exp(tstar), A=A, B=B,
                   dlam_dt_engine=dl, two_B=2 * B, v_method1=v1, MWR_method1=M1, scale_scan=scan,
                   MWR_min=min(Ms), MWR_max=max(Ms), in_band_all_mu=all(BAND[0] <= m <= BAND[1] for m in Ms))
        out.append(rec)
        print(f'f {fm:g} {pat} lambda_N {lN:.4f}: check (a) max rel {max(rel):.2e}; d lambda/dt {dl:.6e} vs 2B {2 * B:.6e}; '
              f'M_WR method 1 {M1:.4e}; scale scan {min(Ms):.4e} .. {max(Ms):.4e} '
              f'({(max(Ms) - min(Ms)) / M1 * 100:.1f} %); in band for every mu: {rec["in_band_all_mu"]}', flush=True)
json.dump(out, open(HERE / 'gw_check_output.json', 'w'), indent=1, default=float)
print('done')
