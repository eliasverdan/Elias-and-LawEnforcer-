"""Fourth batch (29 Sep 2026): the global form of the gauge group (spin-Pati-Salam), Section 5.2 of the restatement.

Checks (A23):
 1. The elements (a, z, s_L, s_R) of the centres of Spin(1,3) x SU(4) x SU(2)_L x SU(2)_R acting trivially on one family
    (2,(4,2,1)) + (2,(4bar,1,2)) + conjugates are exactly four, and in Spin(1,3) x Spin(6) x Spin(4) they are the
    triples (a, b, d) with abd = 1.
 2. c = -1_4 equals exp(3 pi i (B-L)) on the 4 of SU(4).
 3. In a model of the finite Hilbert space (particles C^4 (x) C^4, antiparticles C^4 (x) C^4, the quaternions acting on
    the first factor of the particles, M_4(C) on the first factor of the antiparticles, J = swap + complex conjugation),
    Ad(u) = pi(u) J pi(u) J^-1 for u = (1, 1, -1_4) is -1 on all of H_F.
 4. Admissibility of fields under G_F: (-1_Lor, c) acts trivially iff (-1)^(2s) (-1)^q = 1 (q = SU(4) quadrality).
 5. No element of the centre of SU(3) x SU(2) x U(1)_Y acts as -1 on every SM Weyl fermion (with or without nu^c).
 6. w2(Sym^2 E) = w1(E)^2 for a rank-4 bundle (splitting principle, symmetric-polynomial identity mod 2).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
import cmath
import math
import itertools

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

ok_all = True


def report(name, ok, detail=''):
    global ok_all
    ok_all &= bool(ok)
    print('%-70s %s %s' % (name, 'OK' if ok else 'FAIL', detail))


# 1. kernel of the action on one family
sols = []
for a, sL, sR in itertools.product((1, -1), repeat=3):
    for z in (1, -1, 1j, -1j):
        # (2,(4,2,1)): a z s_L ; (2,(4bar,1,2)): a conj(z) s_R ; conjugates give the complex conjugates
        if abs(a * z * sL - 1) < 1e-12 and abs(a * np.conj(z) * sR - 1) < 1e-12:
            sols.append((a, z, sL, sR))
expected = {(1, 1, 1, 1), (1, -1, -1, -1), (-1, -1, 1, 1), (-1, 1, -1, -1)}
got = {(a, int(np.real(z)), sL, sR) for a, z, sL, sR in sols if abs(np.imag(z)) < 1e-12}
report('1a. trivially acting centre elements are exactly four', len(sols) == 4 and got == expected, str(sorted(got)))
K = {(a, zz, sL) for a, zz, sL, sR in got if sL == sR}
report('1b. as (a, b, d) in Spin(1,3) x Spin(6) x Spin(4): K = {abd = 1}',
       K == {t for t in itertools.product((1, -1), repeat=3) if t[0] * t[1] * t[2] == 1}, str(sorted(K)))

# 2. c = exp(3 pi i (B-L)) on the 4
ph = [cmath.exp(3j * math.pi * bl) for bl in (1 / 3, 1 / 3, 1 / 3, -1.0)]
report('2. exp(3 pi i (B-L)) = -1 on quarks (B-L = 1/3) and leptons (B-L = -1)', all(abs(p + 1) < 1e-12 for p in ph))

# 3. Ad(u) on a model of H_F
n = 16


def pi_rep(qL, qR, m):
    """Left action on H_F = particles (C^4_slots (x) C^4_colour) + antiparticles (C^4_colour (x) C^4_slots)."""
    Q = np.zeros((4, 4), complex)
    Q[0:2, 0:2] = qL
    Q[2:4, 2:4] = qR
    return np.block([[np.kron(Q, np.eye(4)), np.zeros((n, n))], [np.zeros((n, n)), np.kron(m, np.eye(4))]])


S = np.zeros((2 * n, 2 * n))
for i in range(4):
    for j in range(4):
        S[n + 4 * j + i, 4 * i + j] = 1.0       # particle (slot i, colour j) <-> antiparticle (colour j, slot i)
        S[4 * i + j, n + 4 * j + i] = 1.0


def J(v):
    return S @ np.conj(v)


piu = pi_rep(np.eye(2), np.eye(2), -np.eye(4))
rng = np.random.default_rng(29)
v = rng.standard_normal(2 * n) + 1j * rng.standard_normal(2 * n)
Jinv = J                                          # J^2 = 1 here
adu_v = piu @ J(piu @ Jinv(v))                    # pi(u) J pi(u) J^-1 v (J antilinear, J^-1 = J here)
report('3. Ad(u) = -1 on H_F for u = (1, 1, -1_4)', np.allclose(adu_v, -v, atol=1e-12))

# 4. admissibility
FIELDS = [('fermion (4,2,1)', 1, 1), ('fermion (4bar,1,2)', 3, 1), ('gauge (15,1,1)', 0, 2), ('gauge (1,3,1)', 0, 2),
          ('gauge (1,1,3)', 0, 2), ('bidoublet (1,2,2)', 0, 0), ('(15,2,2)', 0, 0), ('Delta_R (10,1,3)', 2, 0),
          ('Delta_L (10,3,1)', 2, 0), ('(6,1,1)', 2, 0), ('Sigma (15,1,1)', 0, 0), ('T_R (1,1,3)', 0, 0),
          ('scalar (4bar,1,2)', 3, 0), ('scalar (4,2,1)', 1, 0)]
adm = {name: ((-1) ** two_s) * ((-1) ** q) == 1 for name, q, two_s in FIELDS}
exp_adm = {name: not name.startswith('scalar') for name, _, _ in FIELDS}
report('4. admissible: fermions, gauge fields, the menu, the extensions; not a (4bar,1,2) or (4,2,1) scalar',
       adm == exp_adm)

# 5. no SM centre element acts as -1 on every SM Weyl fermion (e^c forces theta = pi mod 2 pi, so the grid is exact)
OMEGA = cmath.exp(2j * math.pi / 3)
reps = dict(Q=(1, 1, 1), uc=(-1, 0, -4), dc=(-1, 0, 2), L=(0, 1, -3), ec=(0, 0, 6), nuc=(0, 0, 0))
found = []
for with_nu in (False, True):
    names = [k for k in reps if with_nu or k != 'nuc']
    for a in range(3):
        for s in (1, -1):
            for k in range(144):
                th = 12 * math.pi * k / 144
                if all(abs(OMEGA ** (a * t) * s ** tj * cmath.exp(1j * th * y6 / 6) + 1) < 1e-9
                       for t, tj, y6 in (reps[x] for x in names)):
                    found.append((with_nu, a, s, k))
report('5. no element of Z(SU(3) x SU(2) x U(1)_Y) is -1 on every SM fermion', not found)

# 6. w2(Sym^2 E) = w1(E)^2 for rank 4 (integer identity e2(y) = 3 e1^2 + 2 e2 for y_ij = x_i + x_j, i < j)
x = sp.symbols('x1:5')
ys = [x[i] + x[j] for i in range(4) for j in range(i + 1, 4)]
e2y = sp.expand(sum(ys[a] * ys[b] for a in range(len(ys)) for b in range(a + 1, len(ys))))
e1 = sum(x)
e2 = sum(x[i] * x[j] for i in range(4) for j in range(i + 1, 4))
diff = sp.expand(e2y - 3 * e1 ** 2 - 2 * e2)
report('6. e2(x_i + x_j) = 3 e1^2 + 2 e2, so w2(Sym^2 E) = w1(E)^2 mod 2', diff == 0)

# 7. pi_1 of the vacuum manifold: endpoints, in the cover SU(4) x SU(2)_L x SU(2)_R, of paths in G_SM that close in
#    G_PS (kernel <(-1,-1,-1)>) or in G_B = G_PS/<c> (kernel <(-1,-1,-1), (-1,1,1)>).  A path in G_SM is a hypercharge
#    path exp(i theta Y), theta = 2 pi n (Y = T_3R + (B-L)/2), times an SU(3) path ending at omega^k 1_3 and an SU(2)_L
#    path ending at +-1.  Its endpoint is (SU(4) part, SU(2)_L part, SU(2)_R part).
BL = np.array([1 / 3, 1 / 3, 1 / 3, -1.0])
ker_PS = {(1, 1, 1), (-1, -1, -1)}
ker_B = ker_PS | {(-1, 1, 1), (1, -1, -1)}
reach = set()
for n_ in range(-6, 7):
    th = 2 * math.pi * n_
    g4 = np.exp(1j * th * BL / 2)
    gR = np.array([np.exp(1j * th / 2), np.exp(-1j * th / 2)])
    for k in range(3):
        g4k = g4 * np.array([cmath.exp(2j * math.pi * k / 3)] * 3 + [1.0])
        for lam in (1, -1):
            if np.allclose(g4k, g4k[0]) and np.allclose(gR, gR[0]) and abs(abs(g4k[0]) - 1) < 1e-12:
                e4, eR = g4k[0], gR[0]
                if min(abs(e4 - 1), abs(e4 + 1)) < 1e-9 and min(abs(eR - 1), abs(eR + 1)) < 1e-9:
                    reach.add((int(round(e4.real)), lam, int(round(eR.real))))
closed_PS = reach & ker_PS
closed_B = reach & ker_B
report('7a. G_SM loops reach the nontrivial class of pi_1(G_PS) = Z2 (no strings in the product theory)',
       (-1, -1, -1) in closed_PS, str(sorted(closed_PS)))
report('7b. in G_B = G_PS/<c> they reach only {1, [(-1,-1,-1)]}: pi_1(G_B/G_SM) = Z2 (Z2 strings in G_F)',
       closed_B == {(1, 1, 1), (-1, -1, -1)}, str(sorted(closed_B)))

print('ALL OK' if ok_all else 'SOME CHECK FAILED')
