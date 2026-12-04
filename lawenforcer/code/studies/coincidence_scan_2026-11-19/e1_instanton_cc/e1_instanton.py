"""E1 check, steps 2-3: one-instanton scales with measure and zero-mode closure, against rho_Lambda.
Reads e1_couplings.json (two-loop record running). Usage: py -3.11 e1_instanton.py > e1_instanton_output.txt
Everything marked ESTIMATE is an order-of-magnitude factor with the band stated; nothing here is a full instanton
calculation in the Pati-Salam content."""
import sys, math, json, pathlib
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
D = json.load(open(HERE / 'e1_couplings.json'))
MR = D['MR']; LN10 = math.log(10); PI = math.pi

# ---- rho_Lambda [L, memory]: h = 0.674, Omega_Lambda = 0.685, rho_crit = 8.0992e-47 h^2 GeV^4
h, OL = 0.674, 0.685
rhoL = OL * 8.0992e-47 * h * h; LR = math.log10(rhoL)
Mbar = 2.435e18
print('rho_Lambda = %.3e GeV^4 = 10^%.2f ; rho^(1/4) = %.3f meV  [L inputs h = 0.674, Omega_L = 0.685]'
      % (rhoL, LR, rhoL ** 0.25 * 1e12))

# ---- 't Hooft / Bernard one-instanton density constant [L]: dn = C_N x^(2N) e^(-x) d^4z drho/rho^5, x = 2 pi/alpha
def CN(N): return 0.466 * math.exp(-1.679 * N) / (math.factorial(N - 1) * math.factorial(N - 2))
NC = {'4': 4, 'L': 2, 'R': 2}; IDX = {'4': 0, 'L': 1, 'R': 2}
print("C_2 = %.4e, C_4 = %.4e  [L: Bernard's pure-gauge Pauli-Villars constant; matter changes it by O(1) per"
      " multiplet: band 10^+-2 assumed]" % (CN(2), CN(4)))

# ---- closure factors (log10), ESTIMATES [I]
# SU(4): 12 zero modes (6 psi, 6 psi^c), closed by six Yukawa vertices -> det of the 6x6 Yukawa (family x doublet)
#   ~ y_t y_c y_u y_b y_s y_d at m_R. [L, rough running masses at ~1e14 GeV over 174 GeV]
yuk = [0.458, 1.4e-3, 2.9e-6, 6.3e-3, 1.3e-4, 6.3e-6]
LYUK = sum(math.log10(y) for y in yuk)
LLOOP6 = -9.0       # six scalar lines from the instanton to the closing vertices: ~ pi^2/5 (1/4 pi^2)^6 ; band +-3
LPQ3 = -1.5         # three PQ-charged quartic couplings of order 0.3 each (band 0 .. -6)
K4 = LYUK + LLOOP6 + LPQ3
print('closure SU(4): log10 det(Yukawa) = %.1f, loops %.1f, PQ-charged quartics^3 %.1f -> log10 K_4 = %.1f (band +-5)'
      % (LYUK, LLOOP6, LPQ3, K4))
# SU(2)_L, SU(2)_R single instanton: Delta X = +-12, and X is an exact classical symmetry of the declared benchmark
#   (the 38 X-charged quartics are zero, v_R leaves X + gauge unbroken): K = 0 EXACTLY.
# conditional variants (NOT the declared benchmark):
#   (i) an X = 12 sextic c6 Delta_L^6 / M^2 (allowed by the gauged Z_3): K = (f1 f2 f3)^2 c6 (Lb/M)^2 x loops
#   (ii) the declared zeros lifted: three X = 4 quartics eps^3: K = (f1 f2 f3)^2 eps^3 x loops (three more lines)
PATS = {'D': (1.0, 1.0, 1.0), 'S': (0.0, 0.0, 1.0), 'H': (0.01, 0.1, 1.0)}
def lf6(fm, pat):
    p = [fm * q for q in PATS[pat]]
    return -math.inf if min(p) == 0 else 2 * sum(math.log10(q) for q in p)
EPS = 0.048         # [R] Check XV exact threshold for the X = 8 terms, used here as the largest tolerated size


def interp(ts, xs, t): return float(np.interp(t, ts, xs))


def analyse(key, rec):
    tag, fm, pat, flab = key.split('|'); fm = float(fm)
    ts = np.array(rec['dense_t']); X = np.array(rec['dense_x2']); b = rec['b']
    print('\n' + '=' * 118)
    print('RUN %s   (two-loop meeting scale %.4e, one-loop %.4e)' % (key, rec['meet2'], rec['meet1']))
    mus = np.exp(ts)
    res = {}
    for f in ('L', 'R', '4'):
        x = X[:, IDX[f]]; N = NC[f]
        bare = 4 * np.log10(mus) - x / LN10
        dens = math.log10(CN(N)) + 2 * N * np.log10(x) - x / LN10           # log10 of C x^2N e^-x
        # running integral  I(Lb) = int_{m_R}^{Lb} dmu mu^3 C x^2N e^-x  (drho/rho^5 = mu^3 dmu), trapezoid in ln mu
        integrand = np.exp((4 * np.log10(mus) + dens) * LN10)
        I = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(ts))])
        res[f] = (bare, dens, I)
    # SM part of the SU(2)_L integral below m_R (own two-loop table: x = 269.59 at m_R, slope 3.13), for comparison
    tt = np.linspace(math.log(91.19), math.log(MR), 400); xs = 269.59 - 3.13 * (math.log(MR) - tt)
    ISM = np.trapz(np.exp(4 * tt + math.log(CN(2)) + 4 * np.log(xs) - xs), tt)
    print('SU(2)_L: SM part of the size integral (M_Z..m_R, measure included): 10^%.1f GeV^4 ; at the electroweak'
          ' scale alone v^4 e^-x: 10^%.1f' % (math.log10(ISM), 4 * math.log10(246.0) - 185.87 / LN10))
    LBS = [('meet 2L', rec['meet2']), ('meet 1L', rec['meet1']), ('Lb^sc low', 1.28e15), ('Lb^sc high', 1.45e15),
           ('W2/B1 1.5e15', 1.5e15), ('GL-W low', 1.52e15), ('GL-W high', 2.52e15), ('old B2 1e16', 1e16)]
    print('%-13s %-10s | fac | 2pi/a  |(a) bare |(b) measure, integrated | b_eff  | (c) with closure         | miss vs rho_L'
          % ('boundary', 'Lb [GeV]'))
    for name, Lb in LBS:
        t = math.log(Lb)
        for f in ('L', 'R', '4'):
            bare, dens, I = res[f]
            x = interp(ts, X[:, IDX[f]], t); a = interp(ts, bare, t)
            Ib = interp(ts, I, t); lb = math.log10(Ib) if Ib > 0 else -math.inf
            # local slope b_eff = d x/d ln mu
            be = (interp(ts, X[:, IDX[f]], t + 0.01) - interp(ts, X[:, IDX[f]], t - 0.01)) / 0.02
            if f == '4':
                c = lb + K4; cs = '10^%.1f (band +-5)' % c; miss = '%+.1f' % (c - LR)
            else:
                cs = '0 exactly (X)        '; miss = 'no contribution'
            print('%-13s %.4e | %s   | %6.2f | %7.2f | %7.2f  [(a) %+5.2f]  | %+6.2f | %-24s | %s'
                  % (name, Lb, f, x, a, lb, lb - a, be, cs, miss))
        # L + R pair of the same orientation (X-neutral): bare only
        xL = interp(ts, X[:, 1], t); xR = interp(ts, X[:, 2], t)
        print('%-13s %.4e | L+R pair: bare Lb^4 e^-(xL+xR) = 10^%.1f ; with both measures ~10^%.1f (before closure)'
              % (name, Lb, 4 * math.log10(Lb) - (xL + xR) / LN10,
                 4 * math.log10(Lb) - (xL + xR) / LN10 + 2 * math.log10(CN(2)) + 4 * math.log10(xL * xR)))
        if tag == 'sigma':
            bare, dens, I = res['L']; lb = math.log10(interp(ts, I, t))
            l6 = lf6(fm, pat)
            c1 = lb + l6 + 2 * math.log10(Lb / Mbar) + LLOOP6
            c2 = lb + l6 + 3 * math.log10(EPS) + LLOOP6 - 3.0
            print('%-13s %.4e | L conditional (NOT the benchmark): (f1f2f3)^2 = 10^%.1f ; (i) sextic c6 = 1 at Mbar:'
                  ' 10^%.1f (miss %+.1f) ; (ii) eps^3, eps = %.3f: 10^%.1f (miss %+.1f) ; bands +-4'
                  % (name, Lb, l6, c1, c1 - LR, EPS, c2, c2 - LR))
    # look-elsewhere: where does each version equal rho_Lambda?
    print('scales at which a version equals rho_Lambda (two-loop couplings):')
    for f in ('L', '4'):
        bare, dens, I = res[f]
        for lab, arr in (('(a) bare mu^4 e^-x', bare), ('(b) integrated with measure', np.log10(np.maximum(I, 1e-300)))):
            d = arr - LR; hit = None
            for i in range(len(d) - 1):
                if d[i] * d[i + 1] < 0:
                    hit = math.exp(ts[i] + (ts[i + 1] - ts[i]) * (-d[i]) / (d[i + 1] - d[i])); break
            rng = '(range over [m_R, 3e16]: 10^%.1f .. 10^%.1f)' % (arr[1], arr[-1])
            print('   SU(%s) %-28s : %s  %s' % ('2)_L' if f == 'L' else '4)  ', lab,
                                                  ('mu = %.3e GeV = %.2f x two-loop meeting scale' % (hit, hit / rec['meet2']))
                                                  if hit else 'no crossing', rng))
    # one-loop bare crossing for comparison with the scan
    xL1 = lambda mu: 2 * PI * 4 * PI / D['G0']['L'] ** 2 + b['L'] * math.log(mu / MR)
    lo, hi = MR, 3e16
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if 4 * math.log10(mid) - xL1(mid) / LN10 < LR: lo = mid
        else: hi = mid
    print('   SU(2)_L (a) bare with ONE-loop coupling: mu = %.3e GeV (the scan quoted 8.3e14) ; at the 2L meeting scale'
          ' one loop gives 10^%.2f, two loop 10^%.2f' % (lo, 4 * math.log10(rec['meet2']) - xL1(rec['meet2']) / LN10,
                                                        interp(ts, res['L'][0], math.log(rec['meet2']))))
    # sensitivity
    tm = math.log(rec['meet2']); x1 = xL1(rec['meet2']); x2 = interp(ts, X[:, 1], tm)
    print('sensitivity: d log10(L^4)/d(2pi/alpha) = %.4f ; per unit of 1/alpha = %.3f ; one- vs two-loop at the meeting'
          ' scale: 2pi/alpha_L %.2f vs %.2f -> %.2f orders' % (-1 / LN10, -2 * PI / LN10, x1, x2, (x1 - x2) / LN10))
    db = 3.13 - b['L']
    print('   threshold band: the SU(2)_L slope changes by %.2f at m_R (SM +3.13 -> %.2f); scalar masses spread over a'
          ' factor e (10) shift 2pi/alpha by up to %.1f (%.1f) = %.1f (%.1f) orders'
          % (db, b['L'], db, db * LN10, db / LN10, db))
    be = b['L']
    print('   boundary-scale power: Lb^(4 - b_L) with b_L(one loop) = %.2f -> d log10/d log10 Lb = %.2f ; a factor 2 in'
          ' the cutoff = %.1f orders' % (be, 4 - be, (4 - be) * math.log10(2)))


for key, rec in D['runs'].items():
    if 'dense_t' not in rec: continue
    tag, fm, pat, flab = key.split('|')
    if tag == 'sigma' and flab != 'F:0.8': continue        # the three fits differ in the 4th digit of 2 pi/alpha
    analyse(key, rec)

# spread over fits at the meeting scale
print('\nspread of 2pi/alpha_L(two loop) at 1.0033e15 over the nine Sigma runs:')
v = []
for key, rec in D['runs'].items():
    if key.startswith('sigma'):
        for row in rec['grid']:
            if abs(row['mu'] - 1.0033e15) < 1 and 'x2' in row: v.append(row['x2'][1])
print('   min %.2f max %.2f -> %.2f orders' % (min(v), max(v), (max(v) - min(v)) / LN10))
