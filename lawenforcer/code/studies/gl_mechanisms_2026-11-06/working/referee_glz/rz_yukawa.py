"""Priorities 3, 4 and 7 (Yukawa side only; no quartics):
 (a) Z-1: f(m_R) from f(Lambda_b) = infinity and from F_UV = 100, with frozen gauge couplings (and no Dirac couplings:
     the hand estimate) and with the gauge running (class-N step) and the fits' y_3, s_3; patterns D and S; the QFPs;
     the approach rate 2G/16pi^2;
 (b) the Z-F pole ratio: one-loop algebra (q, exponents) and the numerical convergence of the literal equal start
     F_UV (1, 1, -1) to the pole-ratio trajectory as F_UV grows (exponent of the deviation in F_UV);
 (c) Z-A consistency: max |y_3|, |s_3| below Lambda_f for S F(0.7), S F(0.8) at the BLOWS-UP-FIRST onsets;
 (d) Z-5: y_t^max along the Z-F grid, the exact three-Yukawa composition with my own solver (scipy root on the three
     equations, not GL-Z's closed form), and the post-hoc y_t^max(2.4e18)."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, json, pathlib, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import brentq, root
import rz_common as R
import rz_point as P


class FrozenGauge:
    def g2(self, t):
        return np.array(R.G0) ** 2


class Ctx0:                                  # trajectories only: no quartic engine needed
    def __init__(self, gauge):
        self.gauge = gauge


GRID = list(np.logspace(14, math.log10(2.4e18), 41))
out = {}
t0 = time.time()
# ------------------------------------------------------------------ (a)
G = R.E4 * R.G0[0] ** 2 + R.ELR * (R.G0[1] ** 2 + R.G0[2] ** 2)
out['G'] = G; out['QFP_D'] = math.sqrt(G / 5.25); out['QFP_S'] = math.sqrt(G / 4.25); out['rate'] = 2 * G / R.K16
print(f"(a) G = {G:.5f}; QFP D {out['QFP_D']:.5f}, one family {out['QFP_S']:.5f}; approach rate 2G/16pi^2 = "
      f"{out['rate']:.5f} per e-fold", flush=True)
nofit = dict(y=1e-300, s=-1e-300)
fitF = {x: R.gr.fit_F(x) for x in (0.5, 0.7, 0.8)}; fitF['p0.5'] = R.gr.fit_Fp(0.5)
rows = []
for Lb in (2e15, 1e16, 1e17, 2.4e18):
    row = dict(Lb=Lb)
    for gname, gauge in (('frozen', FrozenGauge()), ('running', R.Gauge())):
        c = Ctx0(gauge)
        for pat in ('D', 'S'):
            for FUV, lab in ((1e4, "inf"), (100.0, "100")):
                for fl, fit in (('nofit', nofit), ('F0.5', fitF[0.5])):
                    if gname == 'frozen' and fl == 'F0.5':
                        continue
                    tr = P.traj_ZA(c, Lb, pat, fit, FUV)
                    row[f'{gname}|{pat}|{lab}|{fl}'] = float(tr.info['f3_mR'])
    rows.append(row)
    print('   ', {k: (round(v, 4) if isinstance(v, float) and k != 'Lb' else v) for k, v in row.items()}, flush=True)
out['f_mR'] = rows
# closed form check of the frozen, no-Dirac numbers
for row in rows:
    eps = math.log(row['Lb'] / R.MR); d = 1 - math.exp(-2 * G * eps / R.K16)
    row['closed_D'] = math.sqrt(G / 5.25 / d); row['closed_S'] = math.sqrt(G / 4.25 / d)
print('   closed form (frozen, no Dirac, f(Lambda_b) = inf):', [(r['Lb'], round(r['closed_D'], 4), round(r['closed_S'], 4))
                                                            for r in rows], flush=True)
# ------------------------------------------------------------------ (b)
Arow = R.A_ROW; T = R.T_X
M = np.array([Arow + T[i] * np.eye(3)[i] for i in range(3)])
q = np.linalg.solve(M, 0.5 * np.ones(3))
ev = np.linalg.eigvals(-2 * np.diag(q) @ M)
out['pole'] = dict(q=q.tolist(), ratio=(q / q[1]).tolist(), exponents=sorted(ev.real.tolist()))
print(f'(b) pole q = {q}, f^2:y^2:s^2 = {q / q[1]}, exponents in ln eps {sorted(ev.real)}', flush=True)
gauge = R.Gauge(); c = Ctx0(gauge)
Lb = 1e16
ref = P.traj_ZF(c, Lb, 1e7)                    # pole ratio at a huge F_UV (the limit)
Yr = ref.Y(R.TR)[2]
conv = []
for FUV in (4 * math.pi, 30.0, 100.0, 300.0, 1000.0, 1e4, 1e5):
    tr = P.traj_ZF(c, Lb, FUV, ratios=(1.0, 1.0, 1.0))
    Ye = tr.Y(R.TR)[2]
    trp = P.traj_ZF(c, Lb, FUV)
    Yp = trp.Y(R.TR)[2]
    conv.append(dict(F_UV=FUV, equal=Ye.tolist(), pole=Yp.tolist(), dev_equal=float(np.abs(Ye / Yr - 1).max()),
                     dev_pole=float(np.abs(Yp / Yr - 1).max())))
    print(f'    F_UV {FUV:9.3g}: equal start (f3, y3, s3)(m_R) = {np.round(Ye, 5)}; pole-ratio start {np.round(Yp, 5)}; '
          f'max rel deviation from the limit: equal {conv[-1]["dev_equal"]:.4f}, pole {conv[-1]["dev_pole"]:.2e}', flush=True)
for a, b in zip(conv[2:-1], conv[3:]):
    sl = math.log(b['dev_equal'] / a['dev_equal']) / math.log(b['F_UV'] / a['F_UV'])
    print(f'    slope d ln(dev)/d ln F_UV between {a["F_UV"]:g} and {b["F_UV"]:g}: {sl:+.4f}', flush=True)
out['ZF_convergence'] = dict(Lb=Lb, limit=Yr.tolist(), rows=conv)
# ------------------------------------------------------------------ (c)
cons = []
for fl in (0.7, 0.8):
    for Lb in GRID[::2] + [GRID[-1]]:
        tr = P.traj_ZA(c, Lb, 'S', fitF[fl], 100.0)
        tb = math.log(Lb)
        f3 = lambda t: tr.Y(t)[2, 0]
        tf = brentq(lambda t: f3(t) - R.SQ4PI, R.TR, tb, xtol=1e-12) if f3(R.TR) < R.SQ4PI < f3(tb) else tb
        ts = np.linspace(R.TR, tf, 600)
        my = max(abs(tr.Y(t)[2, 1]) for t in ts); ms = max(abs(tr.Y(t)[2, 2]) for t in ts)
        cons.append(dict(fit=fl, Lb=Lb, Lambda_f=math.exp(tf), max_y3=my, max_s3=ms, consistent=bool(my < R.SQ4PI and ms < R.SQ4PI),
                         y3_top=float(tr.Y(tb)[2, 1]), s3_top=float(tr.Y(tb)[2, 2])))
    bad = [x['Lb'] for x in cons if x['fit'] == fl and not x['consistent']]
    print(f'(c) S F({fl}): inconsistent (y_3 or |s_3| >= sqrt(4pi) below Lambda_f) at {len(bad)} of the points checked; '
          f'lowest {min(bad) if bad else None:}', flush=True)
out['consistency'] = cons


# ------------------------------------------------------------------ (d)
def my_composition(y, s):
    """solve y_b, y_tau, y_t exactly for (b, th_u, th_d) with scipy root; also the max over unit compositions."""
    ytmax = math.hypot(y, R.KQ * s)

    def eqs(v):
        b, tu, td = v
        return [math.cos(b) * (y * math.cos(tu) + R.KQ * s * math.sin(tu)) - R.YT,
                math.sin(b) * (y * math.cos(td) + R.KQ * s * math.sin(td)) - R.YB,
                math.sin(b) * (y * math.cos(td) + R.KL * s * math.sin(td)) - R.YTAU]
    best = None
    for b0 in (0.005, 0.01, 0.02):
        for td0 in np.linspace(-3, 3, 13):
            for tu0 in np.linspace(-3, 3, 7):
                r = root(eqs, [b0, tu0, td0], method='hybr', tol=1e-14)
                if r.success and max(abs(x) for x in eqs(r.x)) < 1e-12:
                    best = r.x; break
            if best is not None:
                break
        if best is not None:
            break
    return ytmax, best


zf = []
for Lb in GRID:
    tr = P.traj_ZF(c, Lb, 100.0)
    Ym = tr.Y(R.TR)[2]
    ytmax, sol = my_composition(Ym[1], Ym[2])
    zf.append(dict(Lb=Lb, f3=float(Ym[0]), y3=float(Ym[1]), s3=float(Ym[2]), yt_max=ytmax,
                   exact=(None if sol is None else [float(x) for x in sol])))
print('(d) Z-F grid (F_UV 100): Lambda_b, y3(m_R), s3(m_R), y_t^max, exact composition (b, th_u, th_d):', flush=True)
for z in zf[::4] + [zf[-1]]:
    print(f"    {z['Lb']:.4e}: f3 {z['f3']:.5f} y3 {z['y3']:.5f} s3 {z['s3']:.5f} yt_max {z['yt_max']:.5f} exact {z['exact']}",
          flush=True)
lnL = [math.log(z['Lb']) for z in zf]
slope = (math.log(zf[-1]['yt_max']) - math.log(zf[-2]['yt_max'])) / (lnL[-1] - lnL[-2])
print(f'    d ln y_t^max / d ln Lambda_b at the top of the grid: {slope:+.5f}; y_t^max(2.4e18) = {zf[-1]["yt_max"]:.6f} '
      f'vs needed {R.YT}', flush=True)
for Lb in (2.435e18,):
    tr = P.traj_ZF(c, Lb, 100.0); Ym = tr.Y(R.TR)[2]
    print(f'    at M_Pl reduced 2.435e18 (Test M): y_t^max {math.hypot(Ym[1], R.KQ * Ym[2]):.6f}', flush=True)
for FUV in (1e3, 1e6):
    tr = P.traj_ZF(c, 2.4e18, FUV); Ym = tr.Y(R.TR)[2]
    print(f'    at 2.4e18 with F_UV {FUV:g}: y_t^max {math.hypot(Ym[1], R.KQ * Ym[2]):.6f}', flush=True)
out['ZF_top'] = zf
json.dump(out, open(HERE / 'rz_yukawa_output.json', 'w'), indent=1, default=float)
print(f'done in {time.time() - t0:.0f} s', flush=True)
