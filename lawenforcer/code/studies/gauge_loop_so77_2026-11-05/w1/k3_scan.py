"""W1 K3 analysis (protocol s.2: lambda_N* with M_WR = m_R and the lambda_N interval giving M_WR in the band).
M_WR(lambda_N) along the D5 direction for Lambda_b in {1e16, 3e16} and the grid's f patterns at f_max in {1e-5, 0.3,
0.5681}; lambda_N on a fine log grid from 0.3 to 30 (beyond the natural range [0.01, 1], for the edges). At the band
edges and at lambda_N = 1 the D5-flat-first condition is checked by the same multistart as the grid (D3 settings).
Also records the one-loop rate (n+8) lambda_N / (8 pi^2) of the total-norm coupling as a perturbativity indicator."""
import sys, json, math, hashlib, pathlib
import numpy as np
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'W1_PROTOCOL.txt'
b = PROTO.read_bytes(); mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(b[:b.index(mk) + len(mk)]).hexdigest() == '0c14bb491369996035e2adc192debf132a3f2e1264a4ea92ed2694d210afd75a'
from w1_rg import W1, orbit_info, is_D5, special_starts
from fastv2 import FastV2, sphere_min_lbfgs
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
BAND = (0.6 * MR, 1.7 * MR)
w = W1(); C = w.C; sp = special_starts(w); nD5 = sp['D5_R']
H_D5 = np.array(w.M.B.hess(nD5)); vD5 = w.M.B.val(nD5)
rng = np.random.default_rng(77)
PI = math.pi
def cw_AB(c, g, fam):
    Vpp = np.tensordot(c, H_D5, axes=1); ms = np.linalg.eigvalsh(Vpp)
    MV = np.linalg.eigvalsh(C.mass2(nD5, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = cp['f'] * w.M.ys['f'](nD5) + cp['y'] * w.M.ys['y'](nD5)
        mf += list(np.linalg.svd(MF, compute_uv=False)**2)
    mf = np.array(mf)
    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-14]
        return mult * np.sum(m2**2), mult * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
    bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
    K = 1 / (64 * PI * PI)
    return K * (aS + aV + aF), K * (bS + bV + bF), float(ms.min())
def gw(su, Lb, lN):
    sd = w.run_down(su, lN * w.cN, Lb, MR)
    vals = np.array([sd.y[:, k] @ vD5 for k in range(len(sd.t))])
    neg = np.where(vals <= 0)[0]
    if not len(neg):
        return None
    k = neg[0]
    ts = sd.t
    tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ vD5, ts[k], ts[k - 1], xtol=1e-12)
    cs = sd.sol(tstar); g, fam = w.unpack(su.sol(tstar))
    A, B, msmin = cw_AB(cs, g, fam)
    if B <= 0:
        return dict(mustar=math.exp(tstar), B=B)
    v = math.exp(tstar) * math.exp(-A / (2 * B) - 0.25)
    M2 = C.mass2(v * nD5, {0: g['4'], 1: g['L'], 2: g['R']})
    return dict(mustar=math.exp(tstar), A=A, B=B, v=v, MWR=math.sqrt(M2[18, 18]), cs=cs, scalar_min=msmin)
def flat_first(cs):
    fv = FastV2(w, cs)
    S = np.array(list(sp.values()) + [rng.normal(size=C.n) for _ in range(16)])
    pol = sphere_min_lbfgs(fv, S, gtol=1e-10, ftol=1e-14)
    info = orbit_info(w, pol[0][1])
    return dict(minV=float(pol[0][0]), isD5=is_D5(info), info={k: v for k, v in info.items() if k in ('normR', 'normL', 'normP', 'stab', 'rankR', 'rankL')})
out = []
lgrid = np.exp(np.linspace(math.log(0.3), math.log(30.0), 23))
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
for fm, pat in ((1e-5, 'H'), (0.3, 'H'), (0.5681, 'S'), (0.5681, 'H'), (0.5681, 'D')):
        mult = PATS[pat]
        fam0 = [{'f': fm * mult[i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
        su = w.run_up(MR, G0, fam0, 2.435e18)
        for Lb in (1.0e16, 3.0e16):
            curve = []
            for lN in lgrid:
                r = gw(su, Lb, float(lN))
                curve.append((float(lN), None if r is None else r.get('MWR'), None if r is None else r['mustar']))
            # lambda_N* and band edges by bisection on ln M_WR (M_WR decreasing in lambda_N)
            def lnM(l):
                r = gw(su, Lb, l); return math.log(r['MWR']) if r and 'MWR' in r else float('nan')
            res = dict(fmax=fm, pattern=pat, Lb=Lb, curve=curve)
            for name, target in (('lambdaN_star', MR), ('lambdaN_band_upper_edge', BAND[1]), ('lambdaN_band_lower_edge', BAND[0])):
                xs = [c for c in curve if c[1] is not None]
                br = [(xs[i][0], xs[i + 1][0]) for i in range(len(xs) - 1) if (xs[i][1] - target) * (xs[i + 1][1] - target) <= 0]
                if br:
                    l = brentq(lambda l: lnM(l) - math.log(target), br[0][0], br[0][1], xtol=1e-3)
                    res[name] = l
                else:
                    res[name] = None
            # checks at lambda_N = 1 and at the band edges
            for name, l in (('at_lambdaN_1', 1.0), ('at_upper_edge', res['lambdaN_band_upper_edge']), ('at_star', res['lambdaN_star'])):
                if l is None:
                    continue
                r = gw(su, Lb, l)
                ff = flat_first(r['cs']) if r and 'cs' in r else None
                res[name] = dict(lambdaN=l, MWR=r.get('MWR') if r else None, mustar=r['mustar'] if r else None,
                                 B=r['B'] if r else None, flat=ff, rate_at_Lb=(128 + 8) * l / (8 * PI * PI))
            out.append(res)
            print(f"f {fm:.0e} {pat} Lb {Lb:.0e}: M_WR(lambda_N=1) = {res.get('at_lambdaN_1', {}).get('MWR', float('nan')):.3e}; "
                  f"lambda_N* = {res['lambdaN_star']}, band upper edge at lambda_N = {res['lambdaN_band_upper_edge']}, "
                  f"lower edge at {res['lambdaN_band_lower_edge']}; D5 flat first at lambda_N = 1: "
                  f"{(res.get('at_lambdaN_1') or {}).get('flat', {}).get('isD5') if res.get('at_lambdaN_1') else None}", flush=True)
json.dump(out, open('k3_scan_output.json', 'w'), indent=1, default=lambda o: None)
print('done')
