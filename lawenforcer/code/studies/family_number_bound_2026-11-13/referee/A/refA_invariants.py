# Referee A, script 1. Independent count of Pati-Salam invariants of the scalar content, by a method different from
# the authors' (they use Newton power sums + Weyl ALTERNATING sum on exact weight multisets). Here: Weyl INTEGRATION
# formula, i.e. the Haar integral of the character of Sym^k(V) reduced to the maximal torus with the measure
# |Delta|^2/|W|, evaluated by an equispaced quadrature that is exact for trigonometric polynomials of the degree met.
# Characters are evaluated numerically from closed forms (h2, |p1|^2-1, 2cos, 1+2cos2), no weight lists.
# Fields: R = Delta_R (10,1,3), L = Delta_L (10,3,1), P = Phi (1,2,2), S = Sigma (15,2,2), each complex.
# Torus charges (A,B): R (0,-2), L (2,0), P (1,1), S (1,1).  X = A - B.
import numpy as np, itertools, sys
from math import pi

def grid(M):
    return 2 * pi * np.arange(M) / M

M4, M2, MG = 17, 13, 17          # exactness: SU(4) |freq| <= 2k+6 = 16 (k=5); SU(2) <= 2k+2 = 12; grading |A|,|B| <= 8

th = grid(M4)
T1, T2, T3 = np.meshgrid(th, th, th, indexing='ij')
Z = np.stack([np.exp(1j * T1), np.exp(1j * T2), np.exp(1j * T3), np.exp(-1j * (T1 + T2 + T3))]).reshape(4, -1)
W4 = np.ones(Z.shape[1])
for i in range(4):
    for j in range(i + 1, 4):
        W4 = W4 * np.abs(Z[i] - Z[j]) ** 2
W4 = W4 / 24.0 / M4 ** 3
ph = grid(M2)
w2 = 2 * np.sin(ph) ** 2 / M2            # (1/2)|e^{i phi} - e^{-i phi}|^2 / M

def chi4(k):   # (chi_10, chi_15) at g^k on all SU(4) grid points
    p1 = (Z ** k).sum(0); p2 = (Z ** (2 * k)).sum(0)
    return (p1 * p1 + p2) / 2, np.abs(p1) ** 2 - 1, p1
def chi2(k):   # (chi_2, chi_3) at g^k on SU(2) grid
    return 2 * np.cos(k * ph), 1 + 2 * np.cos(2 * k * ph)

# controls of the quadrature: orthonormality of 10, 15, 4 and 2, 3
c10, c15, c4 = chi4(1)
print('quadrature controls: <10,10> %.12f  <15,15> %.12f  <4,4> %.12f  <10,1> %.2e  <15,1> %.2e' % (
    (W4 * np.abs(c10) ** 2).sum(), (W4 * c15 ** 2).sum(), (W4 * np.abs(c4) ** 2).sum(), abs((W4 * c10).sum()),
    abs((W4 * c15).sum())))
d2, d3 = chi2(1)
print('                     <2,2> %.12f  <3,3> %.12f  <2x2,1> %.12f' % ((w2 * d2 * d2).sum(), (w2 * d3 * d3).sum(),
                                                                         (w2 * d2 * d2).sum()))

def pk_all(k, a, b, content='RLPS'):
    """power sum p_k of the full (real) scalar space at torus point; arrays broadcast as [su4, L, R, a, b]."""
    x10, x15, _ = chi4(k)
    x10 = x10[:, None, None, None, None]; x15 = x15[:, None, None, None, None]
    c2, c3 = chi2(k)
    L2 = c2[None, :, None, None, None]; L3 = c3[None, :, None, None, None]
    R2 = c2[None, None, :, None, None]; R3 = c3[None, None, :, None, None]
    ea = np.exp(1j * k * a)[None, None, None, :, None]; eb = np.exp(1j * k * b)[None, None, None, None, :]
    tot = 0
    if 'R' in content: tot = tot + x10 * R3 * eb ** (-2)
    if 'L' in content: tot = tot + x10 * L3 * ea ** 2
    if 'P' in content: tot = tot + L2 * R2 * ea * eb
    if 'S' in content: tot = tot + x15 * L2 * R2 * ea * eb
    return tot + np.conj(tot)        # field + conjugate field

def sym_char(k, p):
    if k == 2: return (p[1] ** 2 + p[2]) / 2
    if k == 3: return (p[1] ** 3 + 3 * p[1] * p[2] + 2 * p[3]) / 6
    if k == 4: return (p[1] ** 4 + 6 * p[1] ** 2 * p[2] + 3 * p[2] ** 2 + 8 * p[1] * p[3] + 6 * p[4]) / 24
    if k == 5: return (p[1] ** 5 + 10 * p[1] ** 3 * p[2] + 15 * p[1] * p[2] ** 2 + 20 * p[1] ** 2 * p[3]
                       + 20 * p[2] * p[3] + 30 * p[1] * p[4] + 24 * p[5]) / 120

def count(k, content, graded):
    g = grid(MG) if graded else np.array([0.0])
    acc = np.zeros((len(g), len(g)), dtype=complex)
    n4 = Z.shape[1]
    step = 64 if graded else 1024
    for s in range(0, n4, step):
        sl = slice(s, min(n4, s + step))
        global_Z = Z
        # restrict SU(4) points by temporarily slicing
        p = {}
        for j in range(1, k + 1):
            x10 = (((Z[:, sl] ** j).sum(0)) ** 2 + (Z[:, sl] ** (2 * j)).sum(0)) / 2
            x15 = np.abs((Z[:, sl] ** j).sum(0)) ** 2 - 1
            x10 = x10[:, None, None, None, None]; x15 = x15[:, None, None, None, None]
            c2, c3 = chi2(j)
            L2 = c2[None, :, None, None, None]; L3 = c3[None, :, None, None, None]
            R2 = c2[None, None, :, None, None]; R3 = c3[None, None, :, None, None]
            ea = np.exp(1j * j * g)[None, None, None, :, None]; eb = np.exp(1j * j * g)[None, None, None, None, :]
            tot = 0
            if 'R' in content: tot = tot + x10 * R3 * eb ** (-2)
            if 'L' in content: tot = tot + x10 * L3 * ea ** 2
            if 'P' in content: tot = tot + L2 * R2 * ea * eb
            if 'S' in content: tot = tot + x15 * L2 * R2 * ea * eb
            p[j] = tot + np.conj(tot)
        h = sym_char(k, p)
        wt = W4[sl][:, None, None, None, None] * w2[None, :, None, None, None] * w2[None, None, :, None, None]
        acc += (h * wt).sum(axis=(0, 1, 2))
    if not graded:
        return acc[0, 0]
    # Fourier coefficients in (a,b): coefficient of e^{i(A a + B b)}
    out = {}
    for A in range(-8, 9):
        for B in range(-8, 9):
            c = (acc * np.exp(-1j * A * g)[:, None] * np.exp(-1j * B * g)[None, :]).sum() / MG ** 2
            if abs(c) > 1e-6:
                out[(A, B)] = c
    return out

print()
for content in ('RLP', 'RLPS'):
    for k in (2, 3, 5):
        c = count(k, content, False)
        print('content %-4s degree %d: number of invariants = %.9f %+.1ej' % (content, k, c.real, c.imag))
print()
for content in ('RLP', 'RLPS'):
    out = count(4, content, True)
    tot = sum(v.real for v in out.values())
    maxdev = max(abs(v - round(v.real)) for v in out.values())
    nX0 = sum(round(v.real) for (A, B), v in out.items() if A == B)
    n00 = round(out.get((0, 0), 0).real)
    print('content %-4s degree 4 graded by (A,B): total %.6f ; max deviation from integers %.1e' % (content, tot, maxdev))
    print('   X-neutral (A=B): %d ; (0,0): %d ; X-charged: %d ; PQ-charged X-neutral: %d' % (
        nX0, n00, round(tot) - nX0, nX0 - n00))
    byX = {}
    for (A, B), v in out.items():
        byX[A - B] = byX.get(A - B, 0) + round(v.real)
    print('   by X:', dict(sorted(byX.items())))
    for (A, B), v in sorted(out.items(), key=lambda t: (abs(t[0][0] - t[0][1]), t[0])):
        print('      (%+d,%+d): %3d   X=%+d' % (A, B, round(v.real), A - B))
    if content == 'RLPS':
        import json
        json.dump({'%d,%d' % k: int(round(v.real)) for k, v in out.items()},
                  open(__file__.replace('refA_invariants.py', 'refA_quartic_charges.json'), 'w'))
print()

# --- boost-scalar-scalar singlets: (6,2,2) x A x B -------------------------------------------------------------------
x10, x15, p1 = chi4(1)
p2 = (Z ** 2).sum(0)
x6 = (p1 * p1 - p2) / 2                       # antisymmetric square of the 4 (real)
c2, c3 = chi2(1)
def trip(f4, fL, fR):
    return f4[:, None, None] * fL[None, :, None] * fR[None, None, :]
one4 = np.ones_like(x10); o2 = np.ones_like(c2)
F = {'R': (trip(x10, o2, c3), (0, -2)), 'L': (trip(x10, c3, o2), (2, 0)), 'P': (trip(one4, c2, c2), (1, 1)),
     'S': (trip(x15, c2, c2), (1, 1))}
names = []
for n in 'RLPS':
    names.append((n, F[n][0], F[n][1]))
    names.append((n + '*', np.conj(F[n][0]), (-F[n][1][0], -F[n][1][1])))
boost = trip(x6, c2, c2)
wt = W4[:, None, None] * w2[None, :, None] * w2[None, None, :]
print('BOOST (6,2,2) x A x B singlets (A <= B in the list of 8 fields); control <6,6> = %.9f' % (W4 * np.abs(x6) ** 2).sum())
tot = 0
for i in range(8):
    for j in range(i, 8):
        na, fa, qa = names[i]; nb, fb, qb = names[j]
        n = (wt * boost * fa * fb).sum()
        if abs(n) > 1e-6:
            tot += round(n.real)
            print('   (6,2,2) x %-2s x %-2s : %.6f   (A,B) = (%+d,%+d)  X = %+d' % (na, nb, n.real, qa[0] + qb[0], qa[1] + qb[1],
                                                                              qa[0] + qb[0] - qa[1] - qb[1]))
print('   total', tot)
# also the fermion bilinear x boost and (6,2,2) x scalar singlets (should be none) for completeness
for i in range(8):
    n = (wt * boost * names[i][1]).sum()
    if abs(n) > 1e-6: print('   (6,2,2) x %s : %.6f' % (names[i][0], n.real))
print()

# --- the central element z = (i in SU(4)) x (-1 in SU(2)_L): acts as -1 on every scalar, -i on both fermion multiplets
print('CENTRAL ELEMENT z = (i 1_4, -1_L, +1_R):')
quad = {'R (10,1,3)': (2, 0, 2), 'L (10,3,1)': (2, 2, 0), 'P (1,2,2)': (0, 1, 1), 'S (15,2,2)': (0, 1, 1),
        'psi_L (4,2,1)': (1, 1, 0), 'psi^c (4bar,1,2)': (-1, 0, 1), 'gauge fields': (0, 0, 0)}
for n, (q4, jl, jr) in quad.items():
    zval = (1j) ** q4 * (-1) ** jl
    print('   %-18s quadrality %+d, 2j_L %d : z = %s' % (n, q4, jl, {1: '+1', -1: '-1', 1j: '+i', -1j: '-i'}[complex(zval)]))
print('   => an operator with n_s scalars, n_psi undotted fermions, n_bar dotted: z = (-1)^n_s (-i)^n_psi (+i)^n_bar.')
print('   Enumerate (n_s, n_psi, n_bar, n_D, n_F) with Lorentz parity n_psi + n_D even, n_bar + n_D even:')
odd = []
for ns, npsi, nbar, nD, nF in itertools.product(range(8), range(6), range(6), range(5), range(3)):
    if (npsi + nD) % 2 or (nbar + nD) % 2: continue
    zval = (-1) ** ns * (-1j) ** npsi * (1j) ** nbar
    if abs(zval - 1) > 1e-9: continue
    d2 = 2 * ns + 3 * (npsi + nbar) + 2 * nD + 4 * nF        # twice the dimension
    if d2 % 4 != 0:
        odd.append((d2 / 2, ns, npsi, nbar, nD, nF))
print('   z-invariant Lorentz-allowed field contents with ODD (or half-odd) dimension:', len(odd))
