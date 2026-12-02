"""Lead A, A2: explicit variants.  Run: py -3.11 a2_variants.py > out_a2.txt
Hand classification (REPORT_A section 2) says: with V = (2,16) and H >= Pati-Salam, V is one or two G-irreducibles;
each irreducible is (defining rep of SU(2d), d in {1,2,4,8,16}) (x) (spectator rep), su(2)_grav acting as 2 (x) 1_d.
EXPECTATIONS (written before the first run).  [dim H; exact PS?; V = (2,16)?; adjoint J content (multiplets)]
 P1  SU(2)_g x PS (trivial product)                      : 21, exact, yes; J=1: 1
 P2  SO(4)xSO(4)xSU(4) = SU(2)_ga x SU(2)_L x SU(2)_gb x SU(2)_R x SU(4)_c, diag grav: 21, exact, yes; J=1: 2
 P3  SU(4)_a x SU(2)_gb x SU(2)_R x SU(4)_c (hybrid)      : 21, exact, yes; J=1: 2 + 3 = 5
 P4  SU(4)^3 (the lead)                                  : 21, exact, yes; J=1: 8
 P5  SU(8) x SU(2)_L x SU(2)_R, V = (8,2,1)+(8bar,1,2), su(2)_g in su(8), 8 = 2 (x) 4: 21 (15 inside su(8)), exact,
     yes; J=1: 1 + 15 = 16.  COLOUR NOT A SPECTATOR.  Cubic anomaly of SU(8) on V: 0.
 P6  SU(8)_a x SU(8)_b x SU(2)_L x SU(2)_R, V = (8,1,2,1)+(1,8bar,1,2): 36 = su(4)+su(4)+su(2)+su(2) > PS; yes
 P7  SU(16)_a x SU(16)_b, V = (16,1)+(1,16bar): 126 = su(8)+su(8) > PS; yes; J=1: 1 + 63 + 63 = 127
 P8  SU(32), V = 32: 255 = su(16) > PS; yes; J=1: 1 + 255 = 256.  Simple G.
 N1  SU(4)_a x SU(4)_b, colour a global multiplicity index: H = su(2)+su(2), dim 6: colour not gauged: FAILS (i)
 N2  Sp(4)xSp(4)xSU(4), su(2) = tau (x) 1 in each sp(4): all doublets but H = u(1)+u(1)+su(4), dim 17, centre 2: FAILS
 N3  Sp(4)xSp(4)xSU(4), su(2) = long-root su(2): V not all doublets: FAILS
 N4  SU(4)^3 with the cyclic Z_3 completion V3 = (4,4bar,1)+(1,4,4bar)+(4bar,1,4), grav diagonal in a,b: not all
     doublets (first block is spin 0 + 1): FAILS.  Same with grav diagonal in a,b,c.
 N5  SU(8) x SU(4)_c, V = (8,4), 8 = 2 (x) (2_L + 2_R): H = su(4)'+su(4)_c (30); V = (4,2,1)+(4,1,2), not the 16: FAILS
 N6  a <-> b exchange: sigma(g_a,g_b,g_c) = (g_b,g_a,conj g_c) is an automorphism of (G, V, su(2)_grav) for P4,
     implemented on V by the block swap; it maps L3 <-> R3 and colour weights to their negatives.
"""
import numpy as np
from common import *

su2, su4, su8 = su_basis(2), su_basis(4), su_basis(8)


def report(name, M, tg, cart=None, target=None, adj=True):
    ok = np.allclose(tg[0] @ tg[1] - tg[1] @ tg[0], tg[2])
    dbl = np.allclose(sum(t @ t for t in tg), -0.75 * np.eye(M.dim))
    cen, comps, z = M.centraliser(tg)
    line = "%s\n   dim V %d, dim g %d; su(2) closes %s; all doublets %s; dim H %d, by factor %s, centre %d" % (
        name, M.dim, M.gdim(), ok, dbl, len(cen), dict(zip([f[0] for f in M.factors], comps)), z)
    if cart is not None and dbl:
        line += "; PS Cartan in H %s; V weights == target: %s" % (
            all(M.in_centraliser(X, tg) for X in cart), M.weights(tg, cart) == target)
    print(line)
    if adj:
        print("   adjoint {J: (states, multiplets)}:", M.adjoint_spins(tg))
    return cen


T16 = w16()
# P1
F = [("g", 2, su2), ("L", 2, su2), ("R", 2, su2), ("c", 4, su4)]
M = Model(F, [[(0, 0), (1, 0), (3, 0)], [(0, 0), (2, 0), (3, 1)]])
tg = [M.el([(0, t)]) for t in tau]
report("P1 SU(2)_g x PS", M, tg, [M.el([(1, tau[2])]), M.el([(2, tau[2])])] + [M.el([(3, -1j * h)]) for h in HC], T16)
# P2
F = [("ga", 2, su2), ("L", 2, su2), ("gb", 2, su2), ("R", 2, su2), ("c", 4, su4)]
M = Model(F, [[(0, 0), (1, 0), (4, 0)], [(2, 0), (3, 0), (4, 1)]])
tg = [M.el([(0, t), (2, t)]) for t in tau]
report("P2 SO(4)xSO(4)xSU(4)", M, tg, [M.el([(1, tau[2])]), M.el([(3, tau[2])])] + [M.el([(4, -1j * h)]) for h in HC], T16)
# P3
F = [("a", 4, su4), ("gb", 2, su2), ("R", 2, su2), ("c", 4, su4)]
M = Model(F, [[(0, 0), (3, 0)], [(1, 0), (2, 0), (3, 1)]])
tg = [M.el([(0, np.kron(t, I2)), (1, t)]) for t in tau]
report("P3 SU(4)_a x SU(2)_gb x SU(2)_R x SU(4)_c", M, tg,
       [M.el([(0, np.kron(I2, tau[2]))]), M.el([(2, tau[2])])] + [M.el([(3, -1j * h)]) for h in HC], T16)
# P4
F = [("a", 4, su4), ("b", 4, su4), ("c", 4, su4)]
M4 = Model(F, [[(0, 0), (2, 0)], [(1, 0), (2, 1)]])
tg4 = [M4.el([(0, np.kron(t, I2)), (1, np.kron(t, I2))]) for t in tau]
c4 = [M4.el([(0, np.kron(I2, tau[2]))]), M4.el([(1, np.kron(I2, tau[2]))])] + [M4.el([(2, -1j * h)]) for h in HC]
report("P4 SU(4)^3", M4, tg4, c4, T16)
# P5
F = [("E", 8, su8), ("L", 2, su2), ("R", 2, su2)]
M = Model(F, [[(0, 0), (1, 0)], [(0, 1), (2, 0)]])
tg = [M.el([(0, np.kron(t, I4))]) for t in tau]
report("P5 SU(8) x SU(2)_L x SU(2)_R, V = (8,2,1)+(8bar,1,2)", M, tg,
       [M.el([(1, tau[2])]), M.el([(2, tau[2])])] + [M.el([(0, np.kron(I2, -1j * h))]) for h in HC], T16)
Q8 = np.diag([1, 1, 1, 1, 1, 1, 1, -7]).astype(complex)
X = 1j * M.el([(0, -1j * Q8)])
print("   tr_V Q^3, Q = diag(1^7,-7) in su(8): %.6f ; SU(2)_L, SU(2)_R Weyl doublets: 4 each (even)" % np.trace(X @ X @ X).real)
# P6
F = [("Ea", 8, su8), ("Eb", 8, su8), ("L", 2, su2), ("R", 2, su2)]
M = Model(F, [[(0, 0), (2, 0)], [(1, 1), (3, 0)]])
tg = [M.el([(0, np.kron(t, I4)), (1, np.kron(t, I4))]) for t in tau]
report("P6 SU(8)_a x SU(8)_b x SU(2)_L x SU(2)_R", M, tg,
       [M.el([(2, tau[2])]), M.el([(3, tau[2])])] + [M.el([(0, np.kron(I2, -1j * h)), (1, np.kron(I2, -1j * h))]) for h in HC], T16)
# P7
su16 = su_basis(16)
F = [("Fa", 16, su16), ("Fb", 16, su16)]
M = Model(F, [[(0, 0)], [(1, 1)]])
tg = [M.el([(0, np.kron(t, np.eye(8))), (1, np.kron(t, np.eye(8)))]) for t in tau]
cart = [M.el([(0, np.kron(I2, np.kron(I4, tau[2])))]), M.el([(1, np.kron(I2, np.kron(I4, tau[2])))])] + \
       [M.el([(0, np.kron(I2, np.kron(-1j * h, I2))), (1, np.kron(I2, np.kron(-1j * h, I2)))]) for h in HC]
report("P7 SU(16)_a x SU(16)_b, V = (16,1)+(1,16bar)", M, tg, cart, T16)
# P8
su32 = su_basis(32)
F = [("S", 32, su32)]
M = Model(F, [[(0, 0)]])
tg = [M.el([(0, np.kron(t, np.eye(16)))]) for t in tau]
Z8 = np.zeros((8, 8), dtype=complex)


def on16(A, Bm):
    return np.kron(I2, np.block([[A, Z8], [Z8, Bm]]))


cart = [M.el([(0, on16(np.kron(I4, tau[2]), Z8))]), M.el([(0, on16(Z8, np.kron(I4, tau[2])))])] + \
       [M.el([(0, on16(np.kron(-1j * h, I2), np.kron(1j * h, I2)))]) for h in HC]
report("P8 SU(32), V = 32", M, tg, cart, T16)

print("\nNEGATIVE VARIANTS")
F = [("a", 4, su4), ("b", 4, su4), ("mult", 4, [])]
M = Model(F, [[(0, 0), (2, 0)], [(1, 0), (2, 1)]])
tg = [M.el([(0, np.kron(t, I2)), (1, np.kron(t, I2))]) for t in tau]
report("N1 SU(4)_a x SU(4)_b, colour a multiplicity index", M, tg)
sp4 = sp4_basis()
F = [("spa", 4, sp4), ("spb", 4, sp4), ("c", 4, su4)]
M = Model(F, [[(0, 0), (2, 0)], [(1, 0), (2, 1)]])
print("   (sp(4) basis: dim %d)" % np.linalg.matrix_rank(np.array([np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in sp4])))
tg = [M.el([(0, np.kron(t, I2)), (1, np.kron(t, I2))]) for t in tau]
report("N2 Sp(4)xSp(4)xSU(4), su(2) = tau (x) 1", M, tg)
P = np.diag([1.0, 0.0])
tg = [M.el([(0, np.kron(t, P)), (1, np.kron(t, P))]) for t in tau]
report("N3 Sp(4)xSp(4)xSU(4), long-root su(2)", M, tg, adj=False)
ev = np.round(np.linalg.eigvalsh(-sum(t @ t for t in tg)), 6)
print("   su(2) Casimir j(j+1) values on V:", {float(v): int((ev == v).sum()) for v in sorted(set(ev))})
F = [("a", 4, su4), ("b", 4, su4), ("c", 4, su4)]
M = Model(F, [[(0, 0), (1, 1)], [(1, 0), (2, 1)], [(2, 0), (0, 1)]])
for nm, tg in (("a,b", [M.el([(0, np.kron(t, I2)), (1, np.kron(t, I2))]) for t in tau]),
               ("a,b,c", [M.el([(0, np.kron(t, I2)), (1, np.kron(t, I2)), (2, np.kron(t, I2))]) for t in tau])):
    ev = np.round(np.linalg.eigvalsh(-sum(t @ t for t in tg)), 6)
    print("N4 Z_3 completion (dim %d), grav diagonal in %s: Casimir j(j+1) on V: %s" % (
        M.dim, nm, {float(v): int((ev == v).sum()) for v in sorted(set(ev))}))
F = [("E", 8, su8), ("c", 4, su4)]
M = Model(F, [[(0, 0), (1, 0)]])
tg = [M.el([(0, np.kron(t, I4))]) for t in tau]
cart = [M.el([(0, np.kron(I2, np.kron(np.diag([1.0, 0]), tau[2])))]), M.el([(0, np.kron(I2, np.kron(np.diag([0, 1.0]), tau[2])))])] + \
       [M.el([(1, -1j * h)]) for h in HC]
report("N5 SU(8) x SU(4)_c, V = (8,4)", M, tg, cart, wother(1, 1), adj=False)
print("   (target here is (4,2,1)+(4,1,2); == the 16: %s)" % (M.weights(tg, cart) == T16))

print("\nN6 exchange automorphism on P4")
Z16 = np.zeros((16, 16))
S = np.block([[Z16, np.eye(16)], [np.eye(16), Z16]])
okg = True
for X in su4:
    okg &= np.allclose(S @ M4.el([(0, X)]) @ S, M4.el([(1, X)]))
    okg &= np.allclose(S @ M4.el([(2, X)]) @ S, M4.el([(2, X.conj())]))
print("   S rep_a(X) S = rep_b(X), S rep_c(X) S = rep_c(conj X):", okg, "; S t_i S = t_i:", all(np.allclose(S @ t @ S, t) for t in tg4),
      "; S L3 S = R3:", np.allclose(S @ c4[0] @ S, c4[1]), "; colour Cartan -> minus:", all(np.allclose(S @ c @ S, -c) for c in c4[2:]))
print("   S is linear and commutes with su(2)_grav: it is a charge-conjugation-type (L<->R, 4<->4bar) map on left-handed"
      " fields, not a spatial parity (which would conjugate the spinor index).")
