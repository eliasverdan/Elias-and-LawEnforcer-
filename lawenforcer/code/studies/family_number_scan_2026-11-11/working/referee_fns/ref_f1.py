"""Referee of scoping FNS, item 2: F1 from scratch. No import from the scoping or from the engine.
Gauge coefficients are DERIVED here from the field content with the general one- and two-loop formulas
  dg_i/dt = g_i^3/(16 pi^2) [ b_i + sum_j b_ij g_j^2/(16 pi^2) - (Yukawa) ],
  b_i  = -11/3 C2(G_i) + 2/3 sum_Weyl T_i(R) + 1/3 sum_complex-scalar T_i(R),
  b_ii = -34/3 C2(G)^2 + sum_Weyl T_i [10/3 C2(G) + 2 C2_i(R)] + sum_cplx T_i [2/3 C2(G) + 4 C2_i(R)],
  b_ij = sum_Weyl 2 T_i(R) C2_j(R) + sum_cplx 4 T_i(R) C2_j(R)      (Machacek-Vaughn / Jones),
with T_i(R) summed with the multiplicity of the other factors. (The scoping and the engine use the opposite sign
for the one-loop coefficient: b_engine = -b_i.)
Data: MS-bar couplings at M_t = 172.57 GeV, typed here from Buttazzo et al. 1307.3536 eq. (60)-(64) as numbers.
Output: ref_f1_out.txt (printed)."""
import math, json, pathlib, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi; K = 16 * PI * PI
HERE = pathlib.Path(__file__).resolve().parent

# ------------------------------------------------------------------ group data
SU = {  # (N, rep) -> (dim, T, C2)
    (4, '1'): (1, 0.0, 0.0), (4, '4'): (4, 0.5, 15 / 8), (4, '10'): (10, 3.0, 9 / 2), (4, '15'): (15, 4.0, 4.0),
    (3, '1'): (1, 0.0, 0.0), (3, '3'): (3, 0.5, 4 / 3),
    (2, '1'): (1, 0.0, 0.0), (2, '2'): (2, 0.5, 3 / 4), (2, '3'): (3, 2.0, 2.0)}
C2G = {4: 4.0, 3: 3.0, 2: 2.0}


def coeffs(groups, weyl, cplx):
    """groups: list of ('SU', N) or ('U1',); fields: list of (reps per group; for U1 the GUT-normalised charge^2
    (3/5) Y^2 enters as T = C2 = (3/5) Y^2), with a multiplicity."""
    n = len(groups)

    def dat(f, i):
        g = groups[i]
        if g[0] == 'U1':
            q2 = 0.6 * f[i] ** 2
            return 1, q2, q2
        return SU[(g[1], f[i])]
    b = np.zeros(n); B = np.zeros((n, n))
    for i, g in enumerate(groups):
        cg = 0.0 if g[0] == 'U1' else C2G[g[1]]
        b[i] = -11 / 3 * cg; B[i, i] = -34 / 3 * cg * cg
        for fields, k1, kg, kc in ((weyl, 2 / 3, 10 / 3, 2.0), (cplx, 1 / 3, 2 / 3, 4.0)):
            for f, mult in fields:
                d = [dat(f, j) for j in range(n)]
                Ti = d[i][1] * mult * np.prod([d[j][0] for j in range(n) if j != i])
                b[i] += k1 * Ti
                for j in range(n):
                    B[i, j] += kc * Ti * d[j][2] + (kg * cg * Ti if j == i else 0.0)
    return b, B


def ps(N):
    G = [('SU', 4), ('SU', 2), ('SU', 2)]
    weyl = [(('4', '2', '1'), N), (('4', '1', '2'), N)]
    cplx = [(('10', '1', '3'), 1), (('10', '3', '1'), 1), (('1', '2', '2'), 1), (('15', '2', '2'), 1)]
    return coeffs(G, weyl, cplx)


def sm(N):
    G = [('U1',), ('SU', 2), ('SU', 3)]
    weyl = [((1 / 6, '2', '3'), N), ((-2 / 3, '1', '3'), N), ((1 / 3, '1', '3'), N), ((-1 / 2, '2', '1'), N),
            ((1.0, '1', '1'), N)]
    cplx = [((1 / 2, '2', '1'), 1)]
    return coeffs(G, weyl, cplx)


print('1. Coefficients derived from the content (standard sign: dg/dt = +b g^3/16pi^2)')
b3, B3 = sm(3)
print('   SM N = 3: b =', np.round(b3, 5).tolist(), ' expected (41/10, -19/6, -7) =', [4.1, round(-19 / 6, 5), -7.0])
print('   SM N = 3: b_ij =', np.round(B3, 4).tolist())
print('      expected [[199/50, 27/10, 44/5], [9/10, 35/6, 12], [11/10, 9/2, -26]]')
d = sm(4)[1] - sm(3)[1]
print('   SM per family: db =', np.round(sm(4)[0] - b3, 5).tolist(), ' db_ij =', np.round(d, 5).tolist())
print('      scoping (fns_sm.b2_sm): [[19/15, 3/5, 44/15], [1/5, 49/3, 4], [11/30, 3/2, 76/3]] =',
      np.round(np.array([[19 / 15, 3 / 5, 44 / 15], [1 / 5, 49 / 3, 4], [11 / 30, 3 / 2, 76 / 3]]), 5).tolist())
bp3, Bp3 = ps(3)
print('   PS N = 3 (Delta_R, Delta_L, Phi, Sigma(15,2,2), all complex): b =', np.round(bp3, 5).tolist(),
      ' (engine sign: ', np.round(-bp3, 5).tolist(), ')')
print('   PS N = 3: b_ij =', np.round(Bp3, 4).tolist())
print('   PS per family: db =', np.round(ps(4)[0] - bp3, 5).tolist(), ' db_ij =', np.round(ps(4)[1] - Bp3, 4).tolist())
print('   PS b(N) = (%.4f - 4N/3 ... ) check: b_4(N=0) = %.4f, b_L(N=0) = %.4f (engine sign: 10/3, -14/3 -> %.4f, %.4f)'
      % (ps(0)[0][0], ps(0)[0][0], ps(0)[0][1], -ps(0)[0][0], -ps(0)[0][1]))
st = json.loads((HERE.parent / 'out' / 'f1_twoloop_run1.json').read_text(encoding='utf-8'))
worst = 0.0; worstb = 0.0
for r in st:
    if r.get('ok'):
        b, B = ps(r['N'])
        worst = max(worst, float(np.abs(np.array(r['Bm']) - B).max()))
        worstb = max(worstb, float(np.abs(np.array(r['b']) + b).max()))
print('   stored engine coefficients (out/f1_twoloop_run1.json, N = 1..8) minus mine: one loop %.1e, two loop %.1e'
      % (worstb, worst))
print('   asymptotic freedom above m_R: SU(4) for N <', (-ps(0)[0][0]) / (4 / 3), '; SU(2): b_L(N=0) =',
      round(ps(0)[0][1], 4), '> 0, never')

# ------------------------------------------------------------------ data and SM running
MT = 172.57; MZ = 91.188
YT0 = 0.93690 + 0.00556 * (MT - 173.34) - 0.00042 * (0.1180 - 0.1184) / 0.0007
G2_0 = 0.64779 + 0.00004 * (MT - 173.34) + 0.00011 * (80.3692 - 80.384) / 0.014
GY_0 = 0.35830 + 0.00011 * (MT - 173.34) - 0.00020 * (80.3692 - 80.384) / 0.014
G3_0 = 1.1666 + 0.00314 * (0.1180 - 0.1184) / 0.0007 - 0.00046 * (MT - 173.34)
CT = np.array([17 / 10, 3 / 2, 2.0])      # top-Yukawa term of the two-loop gauge betas


def start(N, thr=MZ):
    g = np.array([math.sqrt(5 / 3) * GY_0, G2_0, G3_0])
    ai = 4 * PI / g ** 2 - (N - 3) * (2 / (3 * PI)) * math.log(MT / thr)
    if ai.min() <= 0:
        return None
    return np.concatenate([np.sqrt(4 * PI / ai), [YT0]])


def rhs_sm(t, y, N, loops, yt2l):
    b, B = sm(N); g = y[:3]; yt = y[3]; g2 = g * g
    dg = b * g ** 3 / K
    if loops == 2:
        dg = dg + g ** 3 * (B @ g2 - CT * yt * yt) / K ** 2
    gp2 = 0.6 * g2[0]; q2 = g2[1]; s2 = g2[2]; y2 = yt * yt
    dy = yt * (4.5 * y2 - 17 / 20 * g2[0] - 9 / 4 * q2 - 8 * s2) / K
    if yt2l:           # two-loop y_t, gauge and y_t terms (lambda terms dropped: < 1e-3 of the total), n_g = N
        dy += yt * (-12 * y2 * y2 + y2 * (131 / 16 * gp2 + 225 / 16 * q2 + 36 * s2)
                    + (1 / 8 + 145 * N / 81) * gp2 ** 2 - 3 / 4 * gp2 * q2 + 19 / 9 * gp2 * s2 - (35 / 4 - N) * q2 ** 2
                    + 9 * q2 * s2 - (404 / 3 - 80 * N / 9) * s2 ** 2) / K ** 2
    return np.array([*dg, dy])


def ev_blow(t, y, *a):
    return math.sqrt(4 * PI) - np.abs(y[:3]).max()


ev_blow.terminal = True


def sm_run(N, loops=2, yt2l=False, thr=MZ, top=1e19):
    y0 = start(N, thr)
    if y0 is None:
        return None
    return solve_ivp(rhs_sm, (math.log(MT), math.log(top)), y0, args=(N, loops, yt2l), method='DOP853', rtol=1e-11,
                     atol=1e-13, dense_output=True, events=ev_blow)


def match(N, loops=2, yt2l=False, thr=MZ):
    s = sm_run(N, loops, yt2l, thr)
    if s is None:
        return None
    tp = float(s.t_events[0][0]) if len(s.t_events[0]) else None
    which = None if tp is None else int(np.argmax(np.abs(s.sol(tp)[:3])))
    f = lambda t: 1 / s.sol(t)[0] ** 2 - 0.6 / s.sol(t)[1] ** 2 - 0.4 / s.sol(t)[2] ** 2
    ts = np.linspace(math.log(1e9), min(s.t[-1], math.log(1e18)), 600); fv = [f(t) for t in ts]
    tR = None
    for a, b_, fa, fb in zip(ts[:-1], ts[1:], fv[:-1], fv[1:]):
        if fa * fb < 0:
            tR = brentq(f, a, b_, xtol=1e-13); break
    out = dict(pole=None if tp is None else math.exp(tp), which=which, mR=None)
    if tR is not None:
        g = s.sol(tR)
        out.update(mR=math.exp(tR), g1=g[0], g2=g[1], g3=g[2], yt=g[3])
    return out


print()
print('2. One loop, from the data at M_t (my inputs), thresholds of added/removed families at M_Z')
m3 = match(3, 1)
print('   one-loop matching scale: ' + '  '.join('N=%d %.4e' % (N, match(N, 1)['mR']) for N in range(1, 10)))
per = (2 / (3 * PI)) * math.log(1.5e15 / MZ)
print('   shift of every 1/alpha per added family at 1.5e15 GeV: -(2/3pi) ln(1.5e15/M_Z) = -%.3f ; at 2.5e15: -%.3f'
      % (per, (2 / (3 * PI)) * math.log(2.5e15 / MZ)))
print('   one loop above m_R(1 loop) with g4 = g3, gL = gR = g2 there; scale where a coupling reaches alpha = 1:')
for N in range(1, 11):
    m = match(N, 1)
    if m is None or m['mR'] is None:
        print('   N %2d: no matching point (%s)' % (N, m)); continue
    b, _ = ps(N)
    a4 = 4 * PI / m['g3'] ** 2; aL = 4 * PI / m['g2'] ** 2
    res = []
    for nm, ai, bb in (('4', a4, b[0]), ('L', aL, b[1])):
        at15 = ai - bb / (2 * PI) * math.log(1.5e15 / m['mR'])
        mu1 = None if bb <= 0 else m['mR'] * math.exp((ai - 1) * 2 * PI / bb)
        res.append((nm, ai, at15, mu1))
    print('   N %2d: 1/a4(mR) %6.2f 1/aL(mR) %6.2f | at 1.5e15: %6.2f %6.2f | alpha=1 at: SU(4) %s, SU(2) %s'
          % (N, res[0][1], res[1][1], res[0][2], res[1][2],
             'never' if res[0][3] is None else '%.2e' % res[0][3], 'never' if res[1][3] is None else '%.2e' % res[1][3]))

print()
print('3. Two loops (SM two-loop gauge + one-loop y_t to m_R(N); above m_R two-loop gauge, no Yukawa terms)')


def ps_run(N, g0, mR, loops, top=1e19):
    b, B = ps(N)

    def rhs(t, g):
        d = b * g ** 3 / K
        if loops == 2:
            d = d + g ** 3 * (B @ (g * g)) / K ** 2
        return d
    return solve_ivp(rhs, (math.log(mR), math.log(top)), g0, method='DOP853', rtol=1e-10, atol=1e-13,
                     dense_output=True, events=ev_blow)


rows = {}
for N in range(1, 11):
    m = match(N, 2)
    m2 = match(N, 2, yt2l=True)
    if m is None or m['mR'] is None:
        print('   N %2d: no matching scale; SM coupling g%d reaches alpha = 1 at %.3e GeV' % (
            N, (m['which'] + 1) if m else 0, m['pole'] if m else float('nan')))
        m1 = sm_run(N, 1)
        p1 = float(m1.t_events[0][0]) if len(m1.t_events[0]) else None
        bN, BN = sm(N); g = start(N)
        r3 = (BN[2] @ (g[:3] ** 2)) / K / bN[2]
        print('         at ONE loop the same SM run reaches alpha = 1 at %s; two-loop/one-loop term of beta_3 at M_t: %.2f'
              ' (b_3 = %.3f)' % ('none below 1e19' if p1 is None else '%.3e' % math.exp(p1), r3, bN[2]))
        continue
    g0 = np.array([m['g3'], m['g2'], m['g2']])
    out = []
    for loops in (1, 2):
        s = ps_run(N, g0, m['mR'], loops)
        tp = float(s.t_events[0][0]) if len(s.t_events[0]) else None
        a15 = None if (tp is not None and tp <= math.log(1.5e15)) else (4 * PI / s.sol(math.log(1.5e15)) ** 2)[:2]
        out.append((tp, a15))
    b, B = ps(N)
    r4 = abs((B[0] @ (g0 * g0)) / K / b[0]); rL = abs((B[1] @ (g0 * g0)) / K / b[1])
    rows[N] = dict(mR=m['mR'], g4=m['g3'], gL=m['g2'], yt=m['yt'], yt2=m2['yt'], mR2=m2['mR'])
    f = lambda x: 'none<1e19' if x is None else '%.2e' % math.exp(x)
    fa = lambda a: 'pole below' if a is None else '%.2f %.2f' % (a[0], a[1])
    print('   N %2d: m_R %.4e g4 %.4f gL %.4f | above m_R, alpha=1 at: 1 loop %s, 2 loop %s | 1/a(1.5e15) 2 loop: %s'
          ' | 2-loop/1-loop term at m_R: SU(4) %.2f SU(2) %.2f' % (N, m['mR'], m['g3'], m['g2'], f(out[0][0]),
                                                                  f(out[1][0]), fa(out[1][1]), r4, rL))
print('   m_R(N+1)/m_R(N):', '  '.join('%d->%d %+.1f%%' % (N, N + 1, 100 * (rows[N + 1]['mR'] / rows[N]['mR'] - 1))
                                        for N in range(1, 8) if N + 1 in rows))

print()
print('4. y_t at m_R(N): ratio to N = 3 (top mass held: y_t(M_t) = %.5f for every N)' % YT0)
for N in sorted(rows):
    r = rows[N]
    print('   N %d: y_t(m_R) one-loop beta %.5f (ratio %.4f); two-loop beta %.5f (ratio %.4f) -> x 0.45848 = %.4f ;'
          ' scoping Table 2: %s' % (N, r['yt'], r['yt'] / rows[3]['yt'], r['yt2'], r['yt2'] / rows[3]['yt2'],
                                    0.45848 * r['yt2'] / rows[3]['yt2'],
                                    {1: 0.5689, 2: 0.5157, 3: 0.4585, 4: 0.3962, 5: 0.3272, 6: 0.2489, 7: 0.1565,
                                     8: 0.0364}.get(N)))
print('   per family (two-loop beta):', '  '.join('%d->%d %+.1f%%' % (N, N + 1, 100 * (rows[N + 1]['yt2'] / rows[N]['yt2'] - 1))
                                                    for N in range(1, 8) if N + 1 in rows))

print()
print('5. The threshold convention. Added/removed families switched at thr instead of M_Z (one-loop shift at M_t):')
for thr, nm in ((MZ, 'M_Z'), (MT, 'M_t (no shift)'), (1000.0, '1 TeV')):
    line = []
    for N in (1, 2, 4, 5):
        m = match(N, 2, yt2l=True, thr=thr)
        line.append('N=%d m_R %.4e g4 %.5f gL %.5f yt %.5f' % (N, m['mR'], m['g3'], m['g2'],
                                                               0.45848 * m['yt'] / rows[3]['yt2']))
    print('   thr = %-15s ' % nm + ' | '.join(line))
