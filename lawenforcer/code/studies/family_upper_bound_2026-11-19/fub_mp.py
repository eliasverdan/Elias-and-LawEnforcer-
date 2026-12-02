"""Scoping FUB, case A: Test MP's premise (the gauge-loop start is where g_4 = g_L) at N families.

Usage: py -3.11 fub_mp.py N  > out/fub_mp_N<N>_run1_output.txt     (appends to out/fub_mp_N<N>.jsonl)

Engine: GL-W's glw_lib (imported read-only), as Test MP used it (meeting_point_run_2026-11-16/working/mp_run.py).
SM side at N families: family_number_scan_2026-11-11/working/fns_sm.py (imported read-only; refereed there).
Nothing outside this folder is written. Module attributes are set in this process only.

Where N enters (as in fns_eng.py, adapted to glw_lib):
  1. one-loop gauge coefficients above m_R: W.S.b[a] = b_a(3) - (4/3)(N - 3) (engine sign 16 pi^2 dg/dt = -b g^3).
  2. two-loop gauge coefficients: twoloop.GaugeData(..., nfam = N) (Gauge2L rebuilt here with nfam = N).
  3. the matching data: m_R(N), g_4, g_L = g_R, y_t, y_b, y_tau at m_R(N) from fns_sm.point(N) (two-loop SM side,
     added family threshold at M_Z, as in Scoping FNS).
  4. the family slots stay three. N > 3: the added families have zero Yukawa and Majorana couplings (inert in the
     Yukawa and quartic beta functions and in the one-loop potential). N = 2: slot 1 has f = 0.
The point of the premise: Lambda_b is no longer a free number, so the band condition 0.6 <= M_WR/m_R(N) <= 1.7
cannot be repaired by moving Lambda_b (which is how Scoping FNS closed N = 2 and N = 4).

PRE-REGISTRATION (written 19 Nov 2026 before the first run; from the FNS tables and Test MP only)
  P1. Control N = 3 reproduces Test MP: mu_meet 1.0756e15 (1L), 1.0033e15 (2L); M_WR/m_R 0.746-0.756 for (0.5681, D)
      with F:0.7 / F':0.5, 0.80-0.81 for S, 0.83 for H; D5 first.
  P2. The one-loop meeting scale is N-independent up to the change of the matching data (within 10 %). The two-loop
      one rises with N: about 0.83e15, 1.00e15, 1.23e15, 1.65e15 GeV for N = 2, 3, 4, 5 (my estimate from FNS Table 2).
  P3. M_WR/m_R(N), estimated from FNS's "factor 1.4-1.5 per family at a fixed boundary" and "factor 1.6-1.8 per half
      e-fold of Lambda_b":   N = 2: 0.40-0.55 (OUT, below);  N = 3: 0.71-0.83 (IN);  N = 4: 1.1-1.5 (IN);
      N = 5: 1.7-3.0 (OUT, above; marginal at the one-loop start).
  P4. D5 is first at every N where the point is admissible (80 %).
  P5. Expected outcome for the squeeze: N = 4 PASSES (65 %). So under the meeting-point premise the band would allow
      N in {3, 4}: a lower bound N >= 3 and an upper bound N <= 4, both resting on the band's tolerance. Not a squeeze.
  What would change my mind: N = 4 OUT at both starts for all cases.
"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent
sys.path.insert(0, str(NOTES / 'gl_mechanisms_2026-11-06' / 'glw'))
sys.path.insert(0, str(NOTES / 'family_number_scan_2026-11-11' / 'working'))
import numpy as np
from scipy.optimize import brentq
import glw_lib as L
import fns_sm as FS
TL = L.TL

N = int(sys.argv[1])
CASES = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
FITS = ['F:0.7', "F':0.5"]
LTOP = 3e16
fout = HERE / 'out' / ('fub_mp_N%d.jsonl' % N)
done = set()
if fout.exists():
    for l in open(fout, encoding='utf-8'):
        q = json.loads(l); done.add((tuple(q['case']), q['fit'], q['which']))

T0 = time.time()
print('GL-W frozen prefix', L.assert_frozen(L.FROZEN), flush=True)
W = L.GLW('sigma')
b3 = dict(W.S.b)
G2_3 = L.Gauge2L(W)


class Gauge2LN:
    """glw_lib.Gauge2L with nfam = N (same lines, one argument changed)."""

    def __init__(self, glw, nfam):
        S = glw.S; C = glw.C
        tF = np.array([G for _, G in S.M.fg])
        self.gd = TL.GaugeData(C.t, C.factor, tF, {0: 4.0, 1: 2.0, 2: 2.0}, nfam=nfam)
        b, Bm, _ = TL.gauge_two_loop_coeffs(self.gd, [np.zeros_like(S.M.Ya['f'])])
        self.b = np.array([b[f] for f in self.gd.factors]); self.Bm = Bm
        self.Y4u = {}
        for s in S.names:
            _, _, y4 = TL.gauge_two_loop_coeffs(self.gd, [S.M.Ya[s]])
            self.Y4u[s] = np.array([y4[f] for f in self.gd.factors])


c3 = Gauge2LN(W, 3)
print('control: Gauge2LN(3) equals Gauge2L: b %.1e, Bm %.1e' % (np.abs(c3.b - G2_3.b).max(),
                                                               np.abs(c3.Bm - G2_3.Bm).max()), flush=True)
G2 = Gauge2LN(W, N)
for k in ('4', 'L', 'R'):
    W.S.b[k] = b3[k] - 4.0 / 3.0 * (N - 3)
print('N = %d; one-loop b (engine sign) %s; two-loop routine one-loop b %s (factors %s)'
      % (N, W.S.b, G2.b, G2.gd.factors), flush=True)
pt = FS.point(N)
assert pt['ok'], pt
mR = pt['mR']; g0 = pt['g0']
print('matching data: m_R(N) %.6e, g0 %s, y_t %.6f, y_b %.6f, y_tau %.6f' % (mR, g0, pt['yt'], pt['yb'], pt['ytau']),
      flush=True)
if N == 3:
    assert abs(mR - L.MR) < 1e-6 * L.MR and abs(g0['4'] - L.G0['4']) < 1e-9, 'N = 3 control of the matching data'
# family patterns for N < 3: the lightest slot(s) get f = 0
if N == 2:
    for p_ in ('D', 'H'):
        L.PATS[p_ + '2'] = (0.0,) + tuple(L.PATS[p_][1:])
    L.PATS['S2'] = L.PATS['S']


def meet(sol):
    if getattr(sol, 'sol', None) is not None:
        f = lambda t: sol.sol(t)[0] - sol.sol(t)[1]
    else:
        tt = np.asarray(sol.t); d = np.asarray(sol.y[0]) - np.asarray(sol.y[1])
        f = lambda t: float(np.interp(t, tt, d))
    ts = np.linspace(math.log(mR), min(math.log(LTOP), float(sol.t[-1])), 400)
    v = [f(t) for t in ts]
    for a, b, va, vb in zip(ts[:-1], ts[1:], v[:-1], v[1:]):
        if va * vb < 0:
            return math.exp(brentq(f, a, b, xtol=1e-12))
    return None


for (fm, pat0) in CASES:
    pat = pat0 + '2' if N == 2 else pat0
    for flab in FITS:
        fit = L.fit_by_label(flab, pt['yt'], pt['yb'], pt['ytau'])
        t0 = time.time()
        su, info = W.up(fm, pat, fit, LTOP, g0=g0, mR=mR)
        m1 = meet(su)
        s2 = L.run_up_2L(W, G2, fm, pat, fit, LTOP, g0=g0, mR=mR)
        m2 = meet(s2)
        print(f'combo ({fm}, {pat}) {flab}: fit y {fit["y"]:.5f} s {fit["s"]:.5f}; mu_meet 1L {m1}, 2L {m2}; '
              f'up-run t_ok {math.exp(info["t_ok"]):.3e} ({time.time() - t0:.0f} s)', flush=True)
        for which, Lb in (('meet_1L', m1), ('meet_2L', m2)):
            if Lb is None or ((fm, pat0), flab, which) in done:
                continue
            t1 = time.time()
            rec = dict(N=N, case=[fm, pat0], fit=flab, which=which, Lb=Lb, mR=mR, admissible=bool(W.admissible(info, Lb)))
            r = W.point(su, Lb, 1e4, mmatch=mR)
            MWR = r['MWR']
            rec.update(crossing=r['crossing'], MWR=MWR, k=(MWR / mR if MWR else None),
                       Lb_over_MWR=(Lb / MWR if MWR else None), B=r['B'], v=r['v'], mustar=r.get('mustar'),
                       lam_D5_at_eval=float(r['c'] @ W.vD5), t_eval_GeV=math.exp(r['t_eval']))
            ff = L.flat_first(W, r['c'])
            rec['flat_first'] = ff
            try:
                smin, smin_nd = W.sph_mins(r['c'])
                rec.update(sph_min=smin, sph_min_nondoublet=smin_nd)
            except Exception as e:
                rec['sph_mins_error'] = repr(e)
            isd5 = bool(ff.get('D5_up_to_doublets', False))
            rec['order_word'] = 'D5-FIRST' if isd5 else 'OTHER-FIRST'
            x = rec['k']
            rec['scale_word'] = 'IN-BAND' if (x is not None and 0.6 <= x <= 1.7) else 'OUT'
            rec['sec'] = round(time.time() - t1, 1)
            with open(fout, 'a', encoding='utf-8') as fh:
                fh.write(json.dumps(L.jclean(rec)) + '\n')
            print(f"  {which} Lb {Lb:.4e}: crossing {r['crossing']}, M_WR/m_R(N) {x}, Lb/M_WR {rec['Lb_over_MWR']}, "
                  f"B {r['B']:.4e}, lam_D5 {rec['lam_D5_at_eval']:.4e}, minV {ff['minV']:.3e}, "
                  f"D5 strict {ff.get('isD5_strict')}, up to doublets {ff.get('D5_up_to_doublets')} -> "
                  f"{rec['order_word']}, {rec['scale_word']} ({rec['sec']} s)", flush=True)
print(f'done in {time.time() - T0:.0f} s', flush=True)
