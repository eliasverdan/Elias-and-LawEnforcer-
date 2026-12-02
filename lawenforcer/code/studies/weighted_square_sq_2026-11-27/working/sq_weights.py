"""Scoping SQ: structural weight sets against the light-Higgs band (look-elsewhere control) and the U(1) enumeration.
Band (brief; one-at-a-time flag band, coordinator correction 27 Nov): w_F in [0.45, 0.65], w_S in [0.84, 1.20], same sign.
NEAR ("needs a re-fit") = both coordinates within a factor 1.15 of the band and the right sign (GL-SQ's perfect-square
point w_F = 0.41, w_S = 0.95 is NEAR by this rule).
Run: py -3.11 sq_weights.py > sq_weights_output.txt
"""
import math, itertools
import numpy as np

FLO, FHI, SLO, SHI = 0.45, 0.65, 0.84, 1.20
NEARF = 1.15


def grade(wF, wS):
    if not (np.isfinite(wF) and np.isfinite(wS)) or wF <= 0 or wS <= 0:
        return 'MISS(sign/zero)'
    inF = FLO <= wF <= FHI; inS = SLO <= wS <= SHI
    if inF and inS:
        return 'HIT'
    nF = FLO / NEARF <= wF <= FHI * NEARF; nS = SLO / NEARF <= wS <= SHI * NEARF
    if nF and nS:
        return 'NEAR'
    return 'MISS' + ('' if not (inF or inS) else ('(S only)' if inS else '(F only)'))


print('=== 1. U(1) charges commuting with PS, fixed by the record\'s Yukawas ===')
print('fermion phases a (psi = (4,2,1)), b (psi^c = (4bar,1,2)); Yukawas f psi^c psi^c Delta_R, parity image on Delta_L,')
print('y psi Phi psi^c, s psi Sigma psi^c (K1: y = 0.5265, s = 0.00608 both nonzero) => |q_R| = 2|b|, |q_L| = 2|a|,')
print('|q_Phi| = |q_Sigma| = |a + b|.  A common triplet weight needs |a| = |b|:')
for a, b, nm in [(1, 1, 'a = b (W1 PQ / 16-number type)'), (1, -1, 'a = -b (fermion number X)')]:
    q = (abs(2 * b), abs(2 * a), abs(a + b), abs(a + b))
    print('   %-34s |q| (R, L, Phi, Sigma) = %s -> weights (w_F, w_S) = (%.2f, %.2f)' % (nm, q, q[2] / q[0], q[3] / q[0]))
grid = np.linspace(-2, 2, 81)
ratios = set()
for a in grid:
    for b in grid:
        if abs(a + b) > 1e-12:
            ratios.add(1.0)   # |q_Sigma| / |q_Phi| is identically 1
print('   scan over a, b in [-2, 2]: |q_Sigma/q_Phi| takes the values', sorted(ratios), '(band needs 1.29-2.67)')
print('   Theorem: any such U(1) has w_S/w_F = 1 (D-term weights q, vector-mass weights q^2 alike) -> outside the band.')

# per-multiplet structural quantities (per triplet unless 'pair')
C2_SU4 = {'A': 4.5, 'F': 0.0, 'S': 4.0}
C2_SU2 = {'A': 2.0, 'F': 1.5, 'S': 1.5}
dim = {'A': 30, 'F': 4, 'S': 60}
# Dynkin index of the multiplet under each factor, multiplicity-weighted (T(4)=1/2, T(10)=3, T(15)=4, T(2)=1/2, T(3)=2)
I_SU4 = {'A': 3 * 3, 'F': 0, 'S': 4 * 4}
I_SU2R = {'A': 2 * 10, 'F': 0.5 * 2, 'S': 0.5 * 30}        # Delta_R under SU(2)_R
I_SU2L = {'A': 0, 'F': 0.5 * 2, 'S': 0.5 * 30}
I_SU2both = {k: I_SU2R[k] + I_SU2L[k] for k in 'AFS'}
I_tot = {k: I_SU4[k] + I_SU2R[k] + I_SU2L[k] for k in 'AFS'}
sets = {}
sets['U1 X fermion number (q)'] = {'A': 2, 'F': 0, 'S': 0}
sets['U1 PQ / 16-number (q)'] = {'A': 1, 'F': 1, 'S': 1}
sets['U1 form sign (-1)^b (q)'] = {'A': 1, 'F': -1, 'S': -1}
sets['U1 form sign RF-rotated (q)'] = {'A': 1, 'F': 1, 'S': 1}
base = {
    'D1 dim per triplet': dim,
    'D2 dim, both triplets': {'A': 60, 'F': 4, 'S': 60},
    'I1 Dynkin summed, per triplet': I_tot,
    'I2 Dynkin summed, both triplets': {'A': 2 * I_tot['A'], 'F': I_tot['F'], 'S': I_tot['S']},
    'I3 Dynkin SU(4)': I_SU4,
    'I4 Dynkin SU(2)_R (Delta_R)': I_SU2R,
    'I5 Dynkin SU(2)_L+SU(2)_R': I_SU2both,
    'K1 Casimir summed': {k: C2_SU4[k] + C2_SU2[k] for k in 'AFS'},
    'K2 Casimir SU(4)': C2_SU4,
    'K3 Casimir SU(2)s': C2_SU2,
    'B1 beta-coeff summed (T/3)': {k: I_tot[k] / 3 for k in 'AFS'},
    'S1 SO(10) dim (10 | 126)': {'A': 126, 'F': 10, 'S': 126},
    'S2 SO(10) Dynkin (10 | 126)': {'A': 35, 'F': 1, 'S': 35},
    'S3 SO(10) Casimir (10 | 126)': {'A': 12.5, 'F': 4.5, 'S': 12.5},
    'F1 Clebsch canonical (Tr X)': {'A': 1, 'F': 1, 'S': 1},
    'F2 Fierz conv. A (10:126 = 1:2)': {'A': 2, 'F': 1, 'S': 2},
    'F3 Fierz conv. B (10:126 = 1:4)': {'A': 4, 'F': 1, 'S': 4},
}
EXPS = [1.0, 0.5, -0.5, -1.0]
rows = []
print('\n=== 2. weight sets (w_i = (Q_i/Q_A)^k) ===')
print('%-36s %5s %9s %9s  %s' % ('set', 'k', 'w_F', 'w_S', 'grade'))
for nm, q in sets.items():
    for k in (1.0, 2.0):
        wF = np.sign(q['F'] / q['A']) * abs(q['F'] / q['A']) ** k if q['F'] != 0 else 0.0
        wS = np.sign(q['S'] / q['A']) * abs(q['S'] / q['A']) ** k if q['S'] != 0 else 0.0
        if k == 2.0:      # vector-mass weights q^2 are positive
            wF, wS = abs(wF), abs(wS)
        g = grade(wF, wS); rows.append((nm, k, wF, wS, g))
        print('%-36s %5.1f %9.4f %9.4f  %s' % (nm, k, wF, wS, g))
for nm, q in base.items():
    for k in EXPS:
        with np.errstate(divide='ignore'):
            rF = q['F'] / q['A']; rS = q['S'] / q['A']
            wF = rF ** k if rF > 0 else (0.0 if k > 0 else np.inf)
            wS = rS ** k if rS > 0 else (0.0 if k > 0 else np.inf)
        g = grade(wF, wS); rows.append((nm, k, wF, wS, g))
        print('%-36s %5.1f %9.4f %9.4f  %s' % (nm, k, wF, wS, g))
# control: inverse Yukawa traces at K1 (third family; declared numbers, NOT structural)
f3, y, s = 0.403, 0.5265, 0.00608
for k in (1.0, 0.5):
    wF = (f3 ** 2 / y ** 2) ** k; wS = (f3 ** 2 / s ** 2) ** k
    print('%-36s %5.1f %9.4f %9.4f  %s' % ('Y1 CONTROL inverse Yukawa^2 (K1)', k, wF, wS, grade(wF, wS)))
n = len(rows)
cnt = {}
for r in rows:
    key = r[4].split('(')[0]
    cnt[key] = cnt.get(key, 0) + 1
sonly = sum(1 for r in rows if 'S only' in r[4]); fonly = sum(1 for r in rows if 'F only' in r[4])
print('\nTOTAL sets:', n, ' grades:', cnt, ' (S-only in band: %d, F-only: %d)' % (sonly, fonly))
print('HITS:', [(r[0], r[1]) for r in rows if r[4] == 'HIT'])
print('NEAR:', [(r[0], r[1]) for r in rows if r[4] == 'NEAR'])

print('\n=== 3. backgrounds ===')
pF = math.log(FHI / FLO) / math.log(100); pS = math.log(SHI / SLO) / math.log(100)
print('log-uniform positive weights on [0.1,10]^2: P(HIT) = %.4f (F %.4f x S %.4f)' % (pF * pS, pF, pS))
pFn = math.log(FHI * NEARF / (FLO / NEARF)) / math.log(100); pSn = math.log(SHI * NEARF / (SLO / NEARF)) / math.log(100)
print('   P(HIT or NEAR) = %.4f' % (pFn * pSn))
pool = sorted({abs(v) for q in list(base.values()) for v in q.values() if v != 0})
print('pool of per-multiplet numbers (%d):' % len(pool), pool)
rng = np.random.default_rng(7)
N = 400000
QA = rng.choice(pool, N); QF = rng.choice(pool, N); QS = rng.choice(pool, N); K = rng.choice(EXPS, N)
wF = (QF / QA) ** K; wS = (QS / QA) ** K
hit = (wF >= FLO) & (wF <= FHI) & (wS >= SLO) & (wS <= SHI)
near = (wF >= FLO / NEARF) & (wF <= FHI * NEARF) & (wS >= SLO / NEARF) & (wS <= SHI * NEARF)
print('pool shuffle (Q_A, Q_F, Q_S independent, k random): P(HIT) = %.4f, P(HIT or NEAR) = %.4f, P(w_S in band) = %.4f'
      % (hit.mean(), near.mean(), ((wS >= SLO) & (wS <= SHI)).mean()))
# shuffle with Q_A = Q_S forced (Delta and Sigma in one irrep, as in the 126-type sets)
wS1 = np.ones(N); hit1 = (wF >= FLO) & (wF <= FHI)
print('pool shuffle with w_S = 1 forced: P(w_F in band) = %.4f' % hit1.mean())
nstruct = sum(1 for r in rows)
nh = sum(1 for r in rows if r[4] == 'HIT'); nn = sum(1 for r in rows if r[4] == 'NEAR')
print('\nobserved: %d HIT, %d NEAR out of %d sets = %.3f, %.3f' % (nh, nn, nstruct, nh / nstruct, nn / nstruct))
# binomial tail against the pool background
from math import comb
p0 = hit.mean()
tail = sum(comb(nstruct, j) * p0 ** j * (1 - p0) ** (nstruct - j) for j in range(nh, nstruct + 1))
print('P(>= %d hits | pool background %.4f, %d sets) = %.3f' % (nh, p0, nstruct, tail))
p1 = pF * pS
tail1 = sum(comb(nstruct, j) * p1 ** j * (1 - p1) ** (nstruct - j) for j in range(nh, nstruct + 1))
print('P(>= %d hits | log-uniform background %.4f) = %.3f' % (nh, p1, tail1))
