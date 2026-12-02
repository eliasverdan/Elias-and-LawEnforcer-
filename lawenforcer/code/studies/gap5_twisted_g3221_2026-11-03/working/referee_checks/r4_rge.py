"""Referee check R4: an independent two-loop solver for a3/k3 = aL/k = at/kt (own coefficients, own vectorised RK4),
the one-loop exact solution from the LR-phase RG invariants, the prefilter's completeness, roots, and the window's
robustness. Nothing is imported from g5_scan.py; only its printed output is parsed for comparison.
Run: python -B r4_rge.py > r4_rge_output.txt"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import math, pathlib, re, itertools, time
from fractions import Fraction as Fr
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
OUTFILE = HERE.parent / 'g5_scan_output.txt'
t0 = time.time()

# ---------------------------------------------------------------- inputs: the record's SM inputs (same formulas)
Mt, als, MW = 172.57, 0.1180, 80.3692
yt0 = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
g2_0 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
gY0 = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
g3_0 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
g1_0 = math.sqrt(5 / 3) * gY0
A10, A20, A30 = (4 * math.pi / g ** 2 for g in (g1_0, g2_0, g3_0))
print('inputs at M_t: 1/a1 %.4f 1/a2 %.4f 1/a3 %.4f yt %.5f' % (A10, A20, A30, yt0))

# ---------------------------------------------------------------- coefficients, derived here by hand (see referee.txt)
# SM (GUT-normalised U(1)): textbook values (Machacek-Vaughn; e.g. Arason et al. PRD 46 (1992) 3945)
bSM = np.array([41 / 10, -19 / 6, -7.0])
BSM = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
dSM = np.array([17 / 10, 3 / 2, 2.0])
# G_3221 = SU(3) x SU(2)L x SU(2)R x U(1), T15 = sqrt(3/8)(B-L); 3 families of Q_L, Q_R, L_L, L_R (Weyl) and complex
# Phi(1,2,2)_0 + Delta_L(1,3,1)_2 + Delta_R(1,1,3)_2. Hand derivation (MV, kappa = 1/2 for Weyl fermions):
#   b = (-7, -7/3, -7/3, 7);  B rows (SU3, L, R, U1):
bLR = np.array([-7.0, -7 / 3, -7 / 3, 7.0])
BLR = np.array([[-26, 9 / 2, 9 / 2, 1 / 2], [12, 80 / 3, 3, 27 / 2], [12, 3, 80 / 3, 27 / 2], [4, 81 / 2, 81 / 2, 115 / 2]])
# explicit re-derivation from the multiplets (an independent enumeration; must equal the hand matrix)
def lr_coeffs():
    # multiplet: (kind, mult, [(group, dim, T, C2)] for SU3, SU2L, SU2R, plus U1 charge q)
    def su2(j2):
        j = j2 / 2
        return (j2 + 1, j * (j + 1) * (2 * j + 1) / 3, j * (j + 1))
    def su3(r):
        return {1: (1, 0, 0), 3: (3, 0.5, 4 / 3)}[r]
    q = lambda bl: math.sqrt(3 / 8) * bl
    ms = [('F', 3, su3(3), su2(1), su2(0), q(1 / 3)), ('F', 3, su3(3), su2(0), su2(1), q(-1 / 3)),
          ('F', 3, su3(1), su2(1), su2(0), q(-1)), ('F', 3, su3(1), su2(0), su2(1), q(1)),
          ('S', 1, su3(1), su2(1), su2(1), 0.0), ('S', 1, su3(1), su2(2), su2(0), q(2)), ('S', 1, su3(1), su2(0), su2(2), q(2))]
    CG = [3, 2, 2, 0]
    b = np.array([-11 / 3 * c for c in CG], float)
    B = np.diag([-34 / 3 * c * c for c in CG]).astype(float)
    for kind, mult, r3, rL, rR, qq in ms:
        dims = [r3[0], rL[0], rR[0], 1]
        Ts = [r3[1], rL[1], rR[1], qq * qq]
        C2s = [r3[2], rL[2], rR[2], qq * qq]
        for a in range(4):
            S2 = Ts[a] * np.prod([dims[c] for c in range(4) if c != a])
            if kind == 'F':
                b[a] += mult * 2 / 3 * S2
                B[a, a] += mult * (2 * C2s[a] + 10 / 3 * CG[a]) * S2
                for c in range(4):
                    if c != a:
                        B[a, c] += mult * 2 * C2s[c] * S2
            else:
                b[a] += mult * 1 / 3 * S2
                B[a, a] += mult * (4 * C2s[a] + 2 / 3 * CG[a]) * S2
                for c in range(4):
                    if c != a:
                        B[a, c] += mult * 4 * C2s[c] * S2
    return b, B
bchk, Bchk = lr_coeffs()
print('LR b = %s ; enumeration agrees with the hand values: b %s, B %s' %
      (np.round(bLR, 4), np.allclose(bchk, bLR), np.allclose(Bchk, BLR)))
dLR_top = np.array([2.0, 1.5, 1.5, 0.5])     # top-only (the engine's estimate)
dLR_full = np.array([4.0, 3.0, 3.0, 1.0])    # full bidoublet coupling y Qbar_L Phi Q_R (t and b), for sensitivity
K1 = 1 / (16 * math.pi ** 2)

def sm_rhs(Y):          # Y: (..., 4) = g1, g2, g3, yt
    g = Y[..., :3]; yt = Y[..., 3:4]; G2 = g * g
    dg = g * G2 * (K1 * bSM + K1 * K1 * (G2 @ BSM.T - dSM * yt * yt))
    dyt = K1 * yt * (4.5 * yt * yt - 17 / 20 * G2[..., 0:1] - 9 / 4 * G2[..., 1:2] - 8 * G2[..., 2:3])
    return np.concatenate([dg, dyt], axis=-1)
def lr_rhs(Y, dLR):     # Y: (..., 5) = g3, gL, gR, gt, yt
    g = Y[..., :4]; yt = Y[..., 4:5]; G2 = g * g
    dg = g * G2 * (K1 * bLR + K1 * K1 * (G2 @ BLR.T - dLR * yt * yt))
    dyt = K1 * yt * (4.5 * yt * yt - 8 * G2[..., 0:1] - 9 / 4 * G2[..., 1:2] - 9 / 4 * G2[..., 2:3] - 1 / 4 * G2[..., 3:4])
    return np.concatenate([dg, dyt], axis=-1)
def rk4(f, Y, h, *args):
    k1 = f(Y, *args); k2 = f(Y + 0.5 * h * k1, *args); k3 = f(Y + 0.5 * h * k2, *args); k4 = f(Y + h * k3, *args)
    return Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

LMAX = math.log(1e21)
def paths(mR, N1=2000, N2=4000, dLR=dLR_top, loops=2):
    """Vectorised: SM from M_t to each mR (N1 equal steps each), match, LR from mR to 1e21 (N2 steps). Returns L and the
    alpha^-1 paths (M, N2+1) for SU3, SU2L, U1~. loops=1 drops all two-loop terms."""
    global bSM, BSM, dSM, BLR
    save = (BSM.copy(), dSM.copy(), BLR.copy())
    if loops == 1:
        BSM = BSM * 0; dSM = dSM * 0; BLR = BLR * 0; dLR = dLR * 0
    mR = np.atleast_1d(np.asarray(mR, float))
    lm = np.log(mR)
    h1 = ((lm - math.log(Mt)) / N1)[:, None]
    Y = np.tile([g1_0, g2_0, g3_0, yt0], (len(mR), 1))
    for _ in range(N1):
        Y = rk4(lambda y: sm_rhs(y) * 1.0, Y, h1)
    a1, a2 = 4 * math.pi / Y[:, 0] ** 2, 4 * math.pi / Y[:, 1] ** 2
    at = 2.5 * a1 - 1.5 * a2
    Z = np.stack([Y[:, 2], Y[:, 1], Y[:, 1], np.sqrt(4 * math.pi / at), Y[:, 3]], axis=1)
    h2 = ((LMAX - lm) / N2)[:, None]
    L = lm[:, None] + h2 * np.arange(N2 + 1)[None, :]
    P = np.empty((len(mR), N2 + 1, 3))
    P[:, 0] = 4 * math.pi / Z[:, [0, 1, 3]] ** 2
    for n in range(N2):
        Z = rk4(lr_rhs, Z, h2, dLR)
        P[:, n + 1] = 4 * math.pi / Z[:, [0, 1, 3]] ** 2
    BSM, dSM, BLR = save
    return L, P

KAP, MNU, VEV = 5.27e17, 0.05e-9, 246.22

# ---------------------------------------------------------------- controls KG-2 and KG-3 with this code
L, P = paths([1.698e6])
f = P[0, :, 0] - P[0, :, 2]
i = np.nonzero(np.diff(np.sign(f)))[0][0]
w = f[i] / (f[i] - f[i + 1])
Lc = L[0, i] + w * (L[0, i + 1] - L[0, i])
a3c = P[0, i, 0] + w * (P[0, i + 1, 0] - P[0, i, 0]); aLc = P[0, i, 1] + w * (P[0, i + 1, 1] - P[0, i, 1])
print('KG-2 (own code): m_R 1.698e6 -> a3 = at at mu %.4e, 1/a3 %.3f, 1/aL %.3f  (record 5.018e17, 49.339, 43.847)'
      % (math.exp(Lc), a3c, aLc))

# ---------------------------------------------------------------- level sets and readings (exact, as in r2_partA.py)
def cond_K(kt): return (Fr(3, 2) * kt) % 1 == Fr(1, 2)
def cond_Q(kt, k): return (Fr(3, 2) * kt + Fr(k, 2)) % 1 == 0
def cond_R(k3, kt): return (Fr(k3, 3) + Fr(2, 3) * kt) % 1 == 0
def maxfloor(k3, k, kt):
    hu = lambda bl: Fr(3, 8) * bl * bl / kt
    return max(hu(2) + Fr(2, k + 2), Fr(3, 2 * (k + 2)), Fr(4, 3) / (k3 + 3) + Fr(3, 4 * (k + 2)) + hu(Fr(1, 3)),
               Fr(3, 4 * (k + 2)) + hu(-1))
SETS = []
for k3, k, m in itertools.product(range(1, 25), range(2, 25), range(42)):
    kt = Fr(2 * m + 1, 3)
    if cond_K(kt) and maxfloor(k3, k, kt) <= 1:
        SETS.append((k3, k, kt, cond_Q(kt, k) and cond_R(k3, kt), cond_Q(kt, k)))
NS = len(SETS)
K3 = np.array([s[0] for s in SETS], float); KK = np.array([s[1] for s in SETS], float)
KT = np.array([float(s[2]) for s in SETS]); STRICT = np.array([s[3] for s in SETS]); NOR = np.array([s[4] for s in SETS])
print('level sets (noQR = all):', NS, ' strict', STRICT.sum(), ' noR', NOR.sum())

# ---------------------------------------------------------------- one loop, exact, from the LR-phase invariants
# In the LR phase (b = -7, -7/3, -7/3, 7) I1 = a3 + at and I2 = a3 - 3 aL do not run. With a_i = k_i A at mu:
#   I1(mR) = (k3 + kt) A,  I2(mR) = (k3 - 3k) A, so (k3 + kt) I2(y) = (k3 - 3k) I1(y), linear in y = ln(mR/Mt).
p = 1 / (2 * math.pi)
I10, I20 = A30 + 2.5 * A10 - 1.5 * A20, A30 - 3 * A20
with np.errstate(all='ignore'):
    yy = (I20 * (K3 + KT) - I10 * (K3 - 3 * KK)) / (p * (2.5 * (K3 + KT) - 8 * (K3 - 3 * KK)))
    Aone = (I20 - 2.5 * p * yy) / (K3 - 3 * KK)
    xx = (K3 * Aone - A30) / (7 * p)
    mu1, mR1 = Mt * np.exp(np.clip(xx, -700, 700)), Mt * np.exp(np.clip(yy, -700, 700))
    gs1 = np.sqrt(4 * math.pi / Aone)
    mism1 = np.log10(mu1 / (KAP * gs1))
pre = (mR1 >= 1e2) & (mR1 < mu1) & (mu1 <= 1e21) & (np.abs(mism1) <= 1.0)
print('one loop: prefilter passes %d of %d sets (script: 511 of 21648)' % (pre.sum(), NS))
j333 = [i for i, s in enumerate(SETS) if s[:3] == (3, 3, Fr(3))][0]
print('one loop (3;3,3;3): mu %.4e m_R %.4e (script KG-6: 5.683e15, 1.386e10)' % (mu1[j333], mR1[j333]))
# the exact one-loop family through the three-coupling point: kt = 3k - 2k3 has I1 + I2 = 3aL - 2a3 - at = 0
fam = [(s[0], s[1], s[2]) for s in SETS if s[2] == 3 * s[1] - 2 * s[0]]
print('sets with kt = 3k - 2k3 (one-loop m_R pinned to the three-coupling value 1.39e10):', len(fam),
      'e.g.', [('%d;%d;%s' % (a, b, c)) for a, b, c in fam[:6]])

# ---------------------------------------------------------------- two loops: coarse grid of mR, interpolation
NG = 520
mRg = np.exp(np.linspace(math.log(1e2), math.log(1e19), NG))
Lg, Pg = paths(mRg)
print('two-loop paths computed (%d starting points), %.0f s' % (NG, time.time() - t0))
R3 = K3 / KK; RT = KT / KK
G = np.full((NS, NG), np.nan); LU = np.full((NS, NG), np.nan); AU = np.full((NS, NG), np.nan)
for j in range(NG):
    rho3 = Pg[j, :, 0] / Pg[j, :, 1]; rhot = Pg[j, :, 2] / Pg[j, :, 1]
    if np.any(np.diff(rho3) <= 0):
        raise SystemExit('rho3 not monotonic on path %d' % j)
    ok = (R3 > rho3[0]) & (R3 < rho3[-1])
    Ls = np.interp(R3[ok], rho3, Lg[j])
    G[ok, j] = np.interp(Ls, Lg[j], rhot) - RT[ok]
    LU[ok, j] = Ls
    AU[ok, j] = np.interp(Ls, Lg[j], Pg[j, :, 1])
sols = []        # (set index, mR, mu, aL)
nroots = np.zeros(NS, int)
with np.errstate(invalid='ignore'):
    sc = ~np.isnan(G[:, :-1]) & ~np.isnan(G[:, 1:]) & (G[:, :-1] * G[:, 1:] <= 0)
lmg = np.log(mRg)
for i, j in zip(*np.nonzero(sc)):
    g = G[i]
    w = g[j] / (g[j] - g[j + 1]) if g[j] != g[j + 1] else 0.0
    lmr = lmg[j] + w * (lmg[j + 1] - lmg[j])
    Lu = LU[i, j] + w * (LU[i, j + 1] - LU[i, j]); aL = AU[i, j] + w * (AU[i, j + 1] - AU[i, j])
    if Lu <= lmr:
        continue
    sols.append((i, math.exp(lmr), math.exp(Lu), aL))
    nroots[i] += 1
print('two loops: %d solutions over all %d sets; sets with > 1 root: %d' % (len(sols), NS, (nroots > 1).sum()))

def row(i, mR, mu, aL):
    k3, k, kt = SETS[i][:3]
    gs = math.sqrt(4 * math.pi * k / aL); Ms = KAP * gs
    return dict(i=i, k3=k3, k=k, kt=kt, mR=mR, mu=mu, aL=aL, gs=gs, Ms=Ms, mism=math.log10(mu / Ms),
                ynu=math.sqrt(2 * MNU * mR) / VEV, strict=SETS[i][3], noR=SETS[i][4])
R = [row(*s) for s in sols]

# ---------------------------------------------------------------- compare with the script's printed rows
pat = re.compile(r'\(\s*(\d+);\s*(\d+),\s*\d+; kt\s+([\d/]+)\) \[([a-zA-Z,\s]+)\] mu (\S+)\s+M_s (\S+)\s+(\S+)\s+g_s (\S+)'
                 r'\s+m_R (\S+)\s+y_nu (\S+)\s+hmax (\S+)')
script = {}
for line in OUTFILE.read_text().splitlines():
    m = pat.search(line)
    if m:
        k3, k, kt = int(m.group(1)), int(m.group(2)), Fr(m.group(3))
        script[(k3, k, kt)] = dict(mu=float(m.group(5)), mism=float(m.group(7)), gs=float(m.group(8)), mR=float(m.group(9)))
mine = {(r['k3'], r['k'], r['kt']): r for r in R}
common = [key for key in script if key in mine]
dmu = max(abs(math.log10(mine[key]['mu'] / script[key]['mu'])) for key in common)
dmr = max(abs(math.log10(mine[key]['mR'] / script[key]['mR'])) for key in common)
dgs = max(abs(mine[key]['gs'] / script[key]['gs'] - 1) for key in common)
print('script rows parsed: %d; matched by this code: %d; max |dlog10 mu| %.4f, max |dlog10 mR| %.4f, max |dgs/gs| %.2e'
      % (len(script), len(common), dmu, dmr, dgs))
missing = [key for key in script if key not in mine]
print('script rows with no solution here:', missing)
pre_keys = {(SETS[i][0], SETS[i][1], SETS[i][2]) for i in range(NS) if pre[i]}
nosol = sorted(pre_keys - set(script))
print('prefiltered sets with no printed two-loop solution: %d' % len(nosol))
for key in nosol:
    i = [n for n, s in enumerate(SETS) if s[:3] == key][0]
    print('   %-14s one loop: mu %.2e mR %.2e mism %+.2f; two-loop roots here: %d %s' % (
        '(%d;%d,%d;%s)' % (key[0], key[1], key[1], key[2]), mu1[i], mR1[i], mism1[i], nroots[i],
        ['mR %.2e mu %.2e' % (r['mR'], r['mu']) for r in R if r['i'] == i]))

# ---------------------------------------------------------------- the prefilter's completeness and its margin
def inwin(r, tol=0.3, gmax=1.5, mrmin=1e4):
    return abs(r['mism']) <= tol and r['gs'] <= gmax and r['mR'] >= mrmin
lost = [r for r in R if inwin(r) and not pre[r['i']]]
print('\nwindow points (any reading) that the one-loop prefilter drops: %d %s' % (len(lost), [(r['k3'], r['k'], str(r['kt'])) for r in lost]))
for tol, gmax in ((0.5, 1.5), (0.5, 2.0), (1.0, 2.6)):
    lost = [r for r in R if inwin(r, tol, gmax, 1e4) and not pre[r['i']]]
    print('   ... with tolerance %.1f and g_s <= %.1f: %d dropped %s' % (tol, gmax, len(lost),
          [(r['k3'], r['k'], str(r['kt']), round(r['mism'], 2)) for r in lost][:8]))
sh = [(mism1[r['i']] - r['mism'], r['mism'], r) for r in R if abs(r['mism']) <= 0.5]
d = np.array([s[0] for s in sh])
print('one-loop minus two-loop log10(mu/M_s) over two-loop solutions with |mism| <= 0.5: min %.3f max %.3f mean %.3f'
      % (d.min(), d.max(), d.mean()))
worst = max(sh, key=lambda s: s[0])
print('   largest shift at (%d;%d,%d; kt %s): one loop %+.3f, two loops %+.3f' % (worst[2]['k3'], worst[2]['k'], worst[2]['k'],
      worst[2]['kt'], mism1[worst[2]['i']], worst[2]['mism']))
dmrs = np.array([math.log10(r['mR'] / mR1[r['i']]) for r in R if r['mR'] >= 1e4 and abs(r['mism']) <= 0.5])
print('two-loop minus one-loop log10 m_R for those with m_R >= 1e4: min %.3f max %.3f' % (dmrs.min(), dmrs.max()))

# ---------------------------------------------------------------- windows by reading and robustness
def window(tol=0.3, gmax=1.5, mrmin=1e4, reading='strict'):
    sel = {'strict': lambda r: r['strict'], 'noR': lambda r: r['noR'], 'noQR': lambda r: True}[reading]
    return sorted([r for r in R if sel(r) and inwin(r, tol, gmax, mrmin)], key=lambda r: r['gs'])
fmt = lambda r: '(%d;%d,%d; kt %s) mism %+.3f g_s %.3f m_R %.2e y_nu %.1e' % (r['k3'], r['k'], r['k'], r['kt'], r['mism'], r['gs'], r['mR'], r['ynu'])
print('\nwindows at the pre-registered values (tol 0.3, g_s <= 1.5, m_R >= 1e4):')
for rd in ('strict', 'noR', 'noQR'):
    print('  %-6s: %s' % (rd, '; '.join(fmt(r) for r in window(reading=rd)) or 'EMPTY'))
print('strict window under other tolerances and caps (m_R >= 1e4):')
for gmax in (1.5, 1.55, 1.6, 1.7, 1.75, 1.8, 2.0, 2.5):
    for tol in (0.3, 0.35, 0.4, 0.5, 0.7, 1.0):
        wl = window(tol, gmax)
        print('  g_s <= %.2f tol %.2f: %2d  %s' % (gmax, tol, len(wl), '; '.join('(%d;%d,%d;%s)' % (r['k3'], r['k'], r['k'], r['kt']) for r in wl[:4])))
print('strict solutions with g_s <= 1.5 (any mismatch, any m_R):')
for r in sorted([r for r in R if r['strict'] and r['gs'] <= 1.5], key=lambda r: abs(r['mism'])):
    print('   ' + fmt(r))
print('strict solutions with g_s <= 1.8 and |mism| <= 1:')
for r in sorted([r for r in R if r['strict'] and r['gs'] <= 1.8 and abs(r['mism']) <= 1], key=lambda r: r['gs']):
    print('   ' + fmt(r))
print('m_R floor: strict window at tol 0.3, g_s <= 1.5 with m_R >= 1e2:', [fmt(r) for r in window(0.3, 1.5, 1e2)])
print('sets with no two-loop solution in 1e2-1e19 among the k = 7, k3 = 8 strict sets:',
      [str(s[2]) for i, s in enumerate(SETS) if s[0] == 8 and s[1] == 7 and s[3] and nroots[i] == 0])
for key in ((8, 7, Fr(5)), (8, 7, Fr(11)), (8, 7, Fr(7)), (9, 7, Fr(9)), (7, 7, Fr(7)), (6, 5, Fr(3)), (6, 5, Fr(9)),
            (4, 3, Fr(1)), (4, 3, Fr(7))):
    rr = [r for r in R if (r['k3'], r['k'], r['kt']) == key]
    i = [n for n, s in enumerate(SETS) if s[:3] == key]
    i = i[0] if i else None
    print('   (%d;%d,%d; kt %s): %s; one loop: %s' % (key[0], key[1], key[1], key[2],
          (fmt(rr[0]) if rr else 'no two-loop root in 1e2-1e19'),
          ('mu %.2e mR %.2e mism %+.2f gs %.2f' % (mu1[i], mR1[i], mism1[i], gs1[i]) if i is not None else 'not a Part-A set')))
print('elapsed %.0f s' % (time.time() - t0))
np.save(HERE / 'r4_sols.npy', np.array([[r['k3'], r['k'], float(r['kt']), r['mR'], r['mu'], r['aL'], r['gs'], r['mism'],
                                         r['strict'], r['noR']] for r in R]))
