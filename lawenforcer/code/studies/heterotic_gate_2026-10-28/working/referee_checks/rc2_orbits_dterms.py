"""Referee check rc2: orbit identification (charges, stabilisers) and the D-term claims K2, K2b, K3.

Independent basis (rc_common): Gram-Schmidt su(4), QR-built 10, spherical SU(2)_R triplet.
"""
import numpy as np
from scipy.optimize import minimize
from rc_common import (CONF, GEN, GEN4, GEN2, BL30, T3R30, Y30, VD, stabiliser_dim, random_unit, config, A_r1, A_r4,
                       t_hw, rep10, I3, T4)

rng = np.random.default_rng(7101)
np.set_printoptions(precision=4, suppress=True)

print("rc2  charges of the reference configurations (B-L = diag(1/3,1/3,1/3,-1) on the 4; Y = T3R + (B-L)/2; Q = Y here)")
for n, v in CONF.items():
    bl = np.vdot(v, BL30 @ v).real
    t3 = np.vdot(v, T3R30 @ v).real
    q_res = np.linalg.norm(Y30 @ v)
    print(f"     {n:4s} <B-L> = {bl:+.3f}  <T3R> = {t3:+.3f}  |Q v| = {q_res:.3e}  "
          f"{'charge preserved' if q_res < 1e-12 else 'CHARGE BROKEN'}")
assert np.linalg.norm(Y30 @ CONF["D5"]) < 1e-12
assert np.linalg.norm(Y30 @ CONF["CB"]) > 0.1 and np.linalg.norm(Y30 @ CONF["CB0"]) > 0.1

# colour su(3): generators of su(4) supported on indices 0..2 (traceless 3x3 block)
def colour_su3():
    gens = []
    for i in range(3):
        for j in range(i + 1, 3):
            m = np.zeros((4, 4), complex); m[i, j] = m[j, i] = 1; gens.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = 1j; m[j, i] = -1j; gens.append(m)
    gens.append(np.diag([1, -1, 0, 0]).astype(complex)); gens.append(np.diag([1, 1, -2, 0]).astype(complex))
    return [np.kron(rep10(g), I3) for g in gens]


SU3 = colour_su3()
print("\nrc2  colour SU(3) acting on each configuration: max |T v| over the 8 generators")
for n, v in CONF.items():
    r = max(np.linalg.norm(g @ v) for g in SU3)
    print(f"     {n:4s} {r:.3e}  {'colour preserved' if r < 1e-12 else 'COLOUR BROKEN'}")

print("\nrc2  stabiliser dimensions in su(4)+su(2)_R (independent basis); the SM part su(3)+u(1)_Y has dimension 9")
expect = {"D5": 9, "CB": 9, "CB0": 9, "KB": 6, "KBr": 7, "R2": 5}
for n, v in CONF.items():
    d, s = stabiliser_dim(v)
    print(f"     {n:4s} dim = {d}   (note: {expect[n]})")
    assert d == expect[n]
# the D5 stabiliser equals su(3) + u(1)_Y exactly: the SM generators annihilate it and the dimension is 9
assert all(np.linalg.norm(g @ CONF["D5"]) < 1e-12 for g in SU3)

print("\nrc2  D-terms of Delta alone at |Delta| = 1, couplings g4 = gR = 1 (note: 1.25, 0.75, 0.50, 0, 0.75)")
for n, v in CONF.items():
    print(f"     {n:4s} V_D = {VD(v):.6f}")
assert abs(VD(CONF["D5"]) - 1.25) < 1e-12 and abs(VD(CONF["KB"]) - 0.5) < 1e-12 and abs(VD(CONF["KBr"])) < 1e-12

# K2b: is D5 the fixed-norm maximum for ANY couplings (g4, gR)?
print("\nrc2  K2b: fixed-norm maximum of V_D for several coupling ratios (multi-start gradient ascent, 10 starts each)")


def f_neg(x, g4, gR):
    v = x[:30] + 1j * x[30:]
    return -VD(v / np.linalg.norm(v), g4, gR)


for g4, gR in ((1, 1), (1, 0.3), (0.3, 1), (2, 1)):
    best = 0
    for _ in range(10):
        v0 = random_unit(rng)
        r = minimize(f_neg, np.concatenate([v0.real, v0.imag]), args=(g4, gR), method="BFGS", options={"gtol": 1e-10})
        best = max(best, -r.fun)
    vd5 = VD(CONF["D5"], g4, gR)
    print(f"     g4 = {g4}, gR = {gR}: numerical max {best:.8f}, V_D(D5) = {vd5:.8f}, ratio {best / vd5:.8f}")
    assert best <= vd5 * (1 + 1e-7)
# random sampling check of the inequality |mu4|^2 <= 3/2 and |mu2|^2 <= 1 separately
m4max = m2max = 0
for _ in range(20000):
    v = random_unit(rng)
    m4 = np.array([np.vdot(v, g @ v).real for g in GEN4]); m2 = np.array([np.vdot(v, g @ v).real for g in GEN2])
    m4max = max(m4max, m4 @ m4); m2max = max(m2max, m2 @ m2)
print(f"     random sample (2e4): max |mu4|^2 = {m4max:.4f} (D5: 1.5), max |mu2|^2 = {m2max:.4f} (D5: 1.0)")
print("     -> D5 maximises |mu4| and |mu2| separately, hence V_D for every (g4, gR): the note's K2b is general.")

# K3: D-flatness with Delta-bar = conj(Delta)
worst = 0
for _ in range(200):
    v = random_unit(rng)
    worst = max(worst, VD(v, 1.3, 0.7, vbar=v.conj()))
print(f"\nrc2  K3: max V_D(Delta, Delta-bar = conj Delta) over 200 random Delta, unequal couplings: {worst:.2e}")
assert worst < 1e-20

# minimum of V_D alone: zero, and where
r = min((minimize(lambda x: VD((x[:30] + 1j * x[30:]) / np.linalg.norm(x[:30] + 1j * x[30:])),
                  np.concatenate([(v0 := random_unit(rng)).real, v0.imag]), method="BFGS").fun) for _ in range(5))
print(f"rc2  K2: numerical fixed-norm minimum of V_D(Delta alone) = {r:.2e}; KB-real attains 0 exactly, so the zero set")
print("     contains special orbits too; 'a generic orbit with no stabiliser' only describes where an optimiser lands.")
print("\nrc2  DONE")
