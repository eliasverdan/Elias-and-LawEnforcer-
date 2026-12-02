# Referee R2: anomaly conditions field by field, the unbroken subgroup at D5, operator charges, and the
# normaliser check for the boosts in an explicit Cl(10) representation. Small; numpy single thread.
import os
os.environ['OMP_NUM_THREADS'] = '1'; os.environ['OPENBLAS_NUM_THREADS'] = '1'; os.environ['MKL_NUM_THREADS'] = '1'
from fractions import Fraction as Fr
import itertools
import numpy as np

# ---------------------------------------------------------------- (a) the 16 left-handed Weyl fields of one family
# name, colour mult (3 or 1), SU(2)_L mult, T3R, B-L, B, L, X.   X = 3B + L.
W = []
for T3L in (Fr(1, 2), Fr(-1, 2)):
    W.append(dict(n='Q', c=3, T3L=T3L, T3R=Fr(0), B=Fr(1, 3), L=Fr(0), PS='L'))
    W.append(dict(n='L', c=1, T3L=T3L, T3R=Fr(0), B=Fr(0), L=Fr(1), PS='L'))
for nm, T3R in (('u^c', Fr(-1, 2)), ('d^c', Fr(1, 2))):
    W.append(dict(n=nm, c=3, T3L=Fr(0), T3R=T3R, B=Fr(-1, 3), L=Fr(0), PS='R'))
for nm, T3R in (('nu^c', Fr(-1, 2)), ('e^c', Fr(1, 2))):
    W.append(dict(n=nm, c=1, T3L=Fr(0), T3R=T3R, B=Fr(0), L=Fr(-1), PS='R'))
for f in W:
    f['X'] = 3 * f['B'] + f['L']; f['BL'] = f['B'] - f['L']; f['Y'] = f['T3R'] + f['BL'] / 2
    f['Q'] = f['T3L'] + f['Y']
assert sum(f['c'] for f in W) == 16
print('(a) FIELDS: name, colour mult, T3L, T3R, B-L, X, Y, Q')
for f in W:
    print('   %-5s %d  %5s %5s %5s  %+d  %5s %5s' % (f['n'], f['c'], f['T3L'], f['T3R'], f['BL'], f['X'], f['Y'], f['Q']))
assert all(f['X'] == (1 if f['PS'] == 'L' else -1) for f in W)
# hypercharge anomaly sanity (the table is the Standard Model plus nu^c)
assert sum(f['c'] * f['Y'] for f in W) == 0 and sum(f['c'] * f['Y'] ** 3 for f in W) == 0

# perturbative U(1)_X coefficients, with index 1 per fundamental / doublet
su4 = sum(f['X'] for f in W if f['c'] == 1) and None
A_su4 = 2 * (+1) + 2 * (-1)                     # 2 quartets X=+1, 2 antiquartets X=-1
A_L = sum(f['c'] * f['X'] for f in W if f['PS'] == 'L') // 2      # doublets: 4 of X=+1
A_R = sum(f['c'] * f['X'] for f in W if f['PS'] == 'R') // 2      # doublets: 4 of X=-1
A_g = sum(f['c'] * f['X'] for f in W); A_3 = sum(f['c'] * f['X'] ** 3 for f in W)
# also B-L mixed with X (B-L is a gauge generator inside SU(4)): X (B-L)^2 and X^2 (B-L)
A_xbb = sum(f['c'] * f['X'] * f['BL'] ** 2 for f in W); A_xxb = sum(f['c'] * f['X'] ** 2 * f['BL'] for f in W)
print('    U(1)_X per family: SU(4)^2 %d  SU(2)_L^2 %d  SU(2)_R^2 %d  grav %d  X^3 %d  X(B-L)^2 %s  X^2(B-L) %s'
      % (A_su4, A_L, A_R, A_g, A_3, A_xbb, A_xxb))

def gem_odd(n, ch):   # GEM (4.7a,b) [ar5iv numbering (112a,b)]
    a = sum(m * (Fr(s) ** 3 - Fr(n * n + 3, 4) * s) for m, s in ch); b = sum(m * s for m, s in ch)
    return a % (6 * n) == 0 and b % n == 0
def hsieh(n, ch):     # Hsieh (1.2)/(2.2): (n^2+3n+2) sum s^3 = 0 mod 6n ; 2 sum s = 0 mod n  (left-handed, s mod n)
    s3 = sum(m * (s % n) ** 3 for m, s in ch); s1 = sum(m * (s % n) for m, s in ch)
    return ((n * n + 3 * n + 2) * s3) % (6 * n) == 0 and (2 * s1) % n == 0
print('    Z_n in U(1)_X, N_gen families; pure conditions by GEM (n odd) and by Hsieh (all n); mixed = n | 4N')
print('    representative independence: charges taken as +-1 and as (1, n-1)')
for N in (1, 2, 3, 4, 5, 6):
    row = []
    for n in (2, 3, 4, 5, 6, 9, 12):
        ch1 = [(8 * N, 1), (8 * N, -1)]; ch2 = [(8 * N, 1), (8 * N, n - 1)]
        h = hsieh(n, ch1); assert h == hsieh(n, ch2)
        if n % 2:
            g = gem_odd(n, ch1); assert g == gem_odd(n, ch2) == h, (n, N)
        mixed = (4 * N) % n == 0
        row.append('n=%d pure %s mixed %s' % (n, 'ok' if h else 'NO', 'ok' if mixed else 'NO'))
    print('    N=%d: ' % N + '; '.join(row))
# a deliberately chiral control: 16 fields of charge +1 only (should fail the mod 9 test unless N*16 = 0 mod 9)
assert not gem_odd(3, [(16, 1)]) and gem_odd(3, [(9, 1)]) and not hsieh(3, [(16, 1)]) and hsieh(3, [(9, 1)])
print('    control: Z_3 with k fields of charge 1 passes iff 9 | k: GEM and Hsieh agree for k = 1..27:',
      all(gem_odd(3, [(k, 1)]) == hsieh(3, [(k, 1)]) == (k % 9 == 0) for k in range(1, 28)))
# horizontal SU(N_gen): psi_L in N, psi^c in Nbar. Its centre generator acts as exp(2 pi i X / N) on the fermions.
print('    embedding: SU(N)_H with psi_L ~ N (8 copies), psi^c ~ Nbar (8 copies): cubic 8 - 8 = %d;' % (8 - 8))
print('    mixed SU(N)_H - G^2 = 0 (traceless); SU(N)_H^2 - U(1): none gauged. Centre element = exp(2 pi i X/N) on fermions.')
print('    Witten: SU(2)_L doublets 4 N_gen, SU(2)_R doublets 4 N_gen: even for all N_gen.')

# ---------------------------------------------------------------- (b) the vacuum
print()
print('(b) VACUUM. D5 condensate: neutral component of Delta_R, X = +2, B-L = -2, T3R = +1 (Y = 0, Q = 0).')
vev = dict(X=2, BL=-2, T3R=1, T3L=0)
sol = []
M = 36
for a in range(3):
    for p in range(M):          # exp(2 pi i p/M (B-L)) ; (B-L) in SU(4) requires nothing more (it is a generator)
        for q in range(M):      # exp(2 pi i q/M T3R)
            ph = Fr(a, 3) * vev['X'] + Fr(p, M) * vev['BL'] + Fr(q, M) * vev['T3R']
            if ph.denominator == 1: sol.append((a, p, q))
print('    elements exp(2 pi i [a X/3 + p (B-L)/36 + q T3R/36]) fixing the vev: %d of %d;' % (len(sol), 3 * M * M))
print('    with a = 1:', [(a, p, q) for a, p, q in sol if a == 1][:6], '...  (a=1,p=12,q=0) is g\' = exp(2 pi i 4B/3)')
assert (1, 12, 0) in sol
# is g' equal to an element of G_SM = SU(3) x SU(2) x U(1)_Y on all fermions? It is a scalar on each irreducible
# multiplet, so a G_SM element equal to it must be central: (omega^c, (-1)^b, exp(i t Y)).
def gprime(f): return (Fr(1, 3) * f['X'] + Fr(1, 3) * f['BL']) % 1
found = []
for c in range(3):
    for b in range(2):
        for k in range(36):     # t = 2 pi k/36 * 6 ... scan t/(2 pi) = k/36 in units where 6Y is an integer
            for t in [Fr(k, 36) * 6]:
                ok = True
                for f in W:
                    tri = (1 if f['n'] == 'Q' else -1 if f['c'] == 3 else 0)
                    dbl = 1 if f['PS'] == 'L' else 0
                    ph = (Fr(c, 3) * tri + Fr(b, 2) * dbl + t * f['Y']) % 1
                    if ph != gprime(f): ok = False; break
                if ok: found.append((c, b, k))
print('    central elements of G_SM equal to g\' on all 16 fields:', found if found else 'NONE  -> g\' is a new Z_3')
# g'^3 is the colour centre:
print('    g\'^3 phases:', sorted(set(str((3 * gprime(f)) % 1) + ('q' if f['c'] == 3 else 'l') for f in W)))
# normalise by hypercharge to cube roots of unity: phase = 4B/3 - (4/9) 6Y
tri = {}
for f in W:
    ph = (Fr(4, 3) * f['B'] - Fr(4, 9) * 6 * f['Y'])
    s = ph * 3; assert s.denominator == 1; s = int(s) % 3; tri[f['n']] = s - 3 if s == 2 else s
print('    Z_3 charges after a hypercharge rotation:', tri, ' GEM Table 1 triality: Q 0, U -1, D 1, L -1, E -1')
tot = sum(f['c'] * tri[f['n']] for f in W)
print('    sum per family %+d (nu^c contributes %d); mixed SU(2)_L %+d; SU(3) %+d' %
      (tot, tri['nu^c'], sum(f['c'] * tri[f['n']] for f in W if f['PS'] == 'L') // 2,
       tri['Q'] * 2 + tri['u^c'] + tri['d^c']))
# other vevs: Phi, Sigma neutral components (X=0, B=0) and Delta_L neutral (X=+2, B-L=-2, B=0): 4B = X + (B-L) = 0.
print('    electroweak vevs: Phi, Sigma (X = 0, B-L = 0), Delta_L^0 (X = +2, B-L = -2): 4B = 0 for all: g\' unbroken.')

# ---------------------------------------------------------------- (c) operators
print()
print('(c) OPERATORS under the unbroken g\' (phase 4 Delta B/3) and under the unbroken-phase rule X = 0 mod 12:')
ops = [('p -> e+ pi0  (QQQL, u^c u^c d^c e^c)', 1, 1), ('p -> K+ nubar / B-L violating (Delta B=1, Delta L=-1)', 1, -1),
       ('n-nbar (Delta B = 2)', 2, 0), ('dinucleon -> leptons (Delta B = 2, Delta L = 2)', 2, 2),
       ('Majorana mass / 0nubb (Delta L = 2)', 0, 2), ('sphaleron (Delta B = Delta L = 3)', 3, 3),
       ('Delta B = 3, Delta L = 1 (triple-nucleon decay, B-L violating)', 3, 1), ('Delta L = 1 (after D5? needs fermion parity)', 0, 1)]
for nm, dB, dL in ops:
    X = 3 * dB + dL
    print('    %-62s X = %2d  4dB mod 3 = %d  %s ; fermion parity %s' %
          (nm, X, (4 * dB) % 3, 'allowed' if (4 * dB) % 3 == 0 else 'FORBIDDEN', 'ok' if (dB * 3 + dL) % 2 == 0 else 'odd'))

# ---------------------------------------------------------------- (d) boosts: explicit Cl(10)
print()
print('(d) BOOSTS. Explicit Cl(10) on C^32, the 16 = +1 chirality.')
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
def kron(*a):
    out = np.eye(1)
    for x in a: out = np.kron(out, x)
    return out
G = []
for k in range(5):
    G.append(kron(*([s3] * k + [s1] + [s0] * (4 - k))))
    G.append(kron(*([s3] * k + [s2] + [s0] * (4 - k))))
for i in range(10):
    for j in range(10):
        assert np.allclose(G[i] @ G[j] + G[j] @ G[i], 2 * (i == j) * np.eye(32))
chi = (-1j) ** 5 * np.linalg.multi_dot(G)          # overall chirality, +-1
assert np.allclose(chi @ chi, np.eye(32))
ev, U = np.linalg.eigh(chi); P = U[:, ev > 0]      # 32 x 16
chi6 = (-1j) ** 3 * np.linalg.multi_dot(G[:6])     # chirality of the so(6) factor
X16 = P.conj().T @ chi6 @ P
assert np.allclose(X16 @ X16, np.eye(16)) and abs(np.trace(X16)) < 1e-12
def gen(i, j): return P.conj().T @ (G[i] @ G[j] - G[j] @ G[i]) @ P / 4
gens = {(i, j): gen(i, j) for i in range(10) for j in range(i + 1, 10)}
ps = [k for k in gens if (k[1] < 6) or (k[0] >= 6)]; boost = [k for k in gens if k[0] < 6 <= k[1]]
print('    generators: PS %d (15+6), boosts %d; X commutes with PS: %s; X anticommutes with boosts: %s' %
      (len(ps), len(boost), all(np.allclose(X16 @ gens[k], gens[k] @ X16) for k in ps),
       all(np.allclose(X16 @ gens[k], -gens[k] @ X16) for k in boost)))
# X is +1 on (4,2,1) and -1 on (4bar,1,2) (up to an overall sign): check with the SU(2)_L Casimir
def su2cas(sign):   # so(4) = su(2) + su(2): self-dual / anti-self-dual combos of indices 6..9
    J = [(gens[(6, 7)] + sign * gens[(8, 9)]) / 1, (gens[(6, 8)] - sign * gens[(7, 9)]) / 1, (gens[(6, 9)] + sign * gens[(7, 8)]) / 1]
    return -sum(j @ j for j in J)
for sign in (1, -1):
    C = su2cas(sign); Pp = (np.eye(16) + X16) / 2
    print('    so(4) factor %+d: Casimir trace on X=+1 half %.3f, on X=-1 half %.3f' %
          (sign, np.trace(C @ Pp).real, np.trace(C @ (np.eye(16) - Pp)).real))
basis = np.array([gens[k].reshape(-1) for k in gens])          # 45 x 256 complex
A = np.concatenate([basis.real, basis.imag], axis=1).T          # real least squares
def resid(a, extra=None):
    g = np.diag(np.ones(16)) * np.cos(a) + 1j * np.sin(a) * X16  # exp(i a X), X^2 = 1
    if extra is not None: g = extra @ g
    worst = 0.0
    for k in boost:
        T = g @ gens[k] @ np.linalg.inv(g)
        b = np.concatenate([T.reshape(-1).real, T.reshape(-1).imag])
        x, *_ = np.linalg.lstsq(A, b, rcond=None)
        worst = max(worst, np.linalg.norm(A @ x - b) / np.linalg.norm(b))
    return worst
for lab, a in (('2 pi/3 (the Z_3)', 2 * np.pi / 3), ('4 pi/3', 4 * np.pi / 3), ('pi/2 (SU(4) centre)', np.pi / 2), ('pi', np.pi),
               ('2 pi/12', np.pi / 6), ('2 pi/6', np.pi / 3), ('0.3', 0.3)):
    print('    exp(i a X), a = %-20s: distance of Ad(g)(boost) from the real span of so(10): %.3e' % (lab, resid(a)))
# twist by a random PS element: the residual cannot change (Ad(h) preserves the span); verify numerically
rng = np.random.default_rng(1)
H = sum(rng.normal() * gens[k] for k in ps)
w, V = np.linalg.eig(H); h = V @ np.diag(np.exp(w)) @ np.linalg.inv(V)
print('    twisted by a random Pati-Salam element h: a = 2 pi/3 residual %.3e ; a = pi/2 residual %.3e' %
      (resid(2 * np.pi / 3, h), resid(np.pi / 2, h)))
# so(6,4): boosts multiplied by i. Same linear test with the real span of {PS, i*boost}
basis2 = np.array([(gens[k] if k in ps else 1j * gens[k]).reshape(-1) for k in gens])
A = np.concatenate([basis2.real, basis2.imag], axis=1).T
gens_c = dict(gens)
for k in boost: gens[k] = 1j * gens_c[k]
print('    so(6,4) real form: a = 2 pi/3 residual %.3e ; a = pi/2 residual %.3e' % (resid(2 * np.pi / 3), resid(np.pi / 2)))
