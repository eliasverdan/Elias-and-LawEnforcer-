# rc4_o8_rotation_connection.py  (referee OC, 20 Nov 2026).  Run: py -3.11 rc4_o8_rotation_connection.py > rc4_output.txt
# Item O8: the rotation part r of the Levi-Civita connection in an observer-adapted frame.
# Hand derivation (before the run): write the frame connection omega = r + b (b = boost part, b_mu = boost with
# velocity nabla_mu u).  Since [r,r], [b,b] lie in so(3) and [r,b] in the boosts, the so(3) part of F(omega) = R gives
#     F(r) = R_rot - [b ^ b]_rot,   i.e. on flat spacetime  F(r)_{mu nu} = -[b_mu, b_nu],
# and in coordinates (acting on vectors orthogonal to u)  F(r)(X,Y) = (nabla_X u) (x) (nabla_Y u)^flat - (X <-> Y).
# So F(r) vanishes on flat spacetime iff nabla u has rank <= 1 at each point, not only for constant u.
# PREDICTIONS (written before the first run):
#  Q1 flat, generic and static rotational fields: F(r) = -[b,b] to rounding; |F(r)| quadratic in the amplitude (ratio 4).
#  Q2 frame independence: boost frame and Gram-Schmidt frame give the same |F(r)| (Frobenius) up to rounding.
#  Q3 the coordinate formula above holds with this sign (or the opposite: the script prints both).
#  Q4 COUNTEREXAMPLES to "zero only for constant u": collinear boost with non-constant rapidity phi(t,x,y,z); a field
#     depending on t only with rotating direction; the Rindler congruence: F(r) = 0 to rounding although du != 0.
#  Q5 curved jet: F(r) = R_rot - [b,b] to rounding.
import itertools
import numpy as np
from rc_common import *


def boost_frame(u):
    gam, v = u[0], u[1:]
    L = np.zeros((4, 4), dtype=u.dtype)
    L[0, 0] = gam
    L[0, 1:] = v
    L[1:, 0] = v
    L[1:, 1:] = np.eye(4 - 1) + np.outer(v, v) / (1 + gam)
    return L                                       # columns e_a, eta-orthonormal, e_0 = u


def frame_connection(Efun, Gfun, x):
    """omega_mu = E^-1 (d_mu E + Gamma_mu E) at real x; derivatives of E by complex step."""
    E = Efun(x.astype(complex)).real
    dE = d_complex(Efun, x)
    G = Gfun(x)
    Ei = np.linalg.inv(E)
    return np.array([Ei @ (dE[m] + G[m] @ E) for m in range(4)])


def split(om):
    r = np.zeros_like(om)
    r[:, 1:, 1:] = om[:, 1:, 1:]
    return r, om - r


def Fr_flat(ufun, frame='boost', x=np.array([0.3, -0.2, 0.5, 0.1])):
    if frame == 'boost':
        Efun = lambda y: boost_frame(ufun(y))
    else:
        Efun = lambda y: tetrad(ETA * (1 + 0 * y[0]), ufun(y))
    Gz = lambda y: [np.zeros((4, 4))] * 4
    # r is computed exactly (complex step) at real points; its own derivative by 4th-order central differences.
    def r_at(y):
        return split(frame_connection(Efun, Gz, y))[0]
    h = 1e-3
    om = frame_connection(Efun, Gz, x)
    r, b = split(om)
    dr = []
    for m in range(4):
        e = np.zeros(4)
        e[m] = h
        dr.append((-r_at(x + 2 * e) + 8 * r_at(x + e) - 8 * r_at(x - e) + r_at(x - 2 * e)) / (12 * h))
    Fr = {(m, n): dr[m][n] - dr[n][m] + r[m] @ r[n] - r[n] @ r[m] for m, n in itertools.combinations(range(4), 2)}
    bb = {(m, n): -(b[m] @ b[n] - b[n] @ b[m]) for m, n in itertools.combinations(range(4), 2)}
    E = Efun(x.astype(complex)).real
    return Fr, bb, E, om


def u_from_U(Ufun):
    return lambda y: Ufun(y) / np.sqrt(Ufun(y) @ ETA @ Ufun(y))


def generic(eps):
    def U(xp):
        t, x, y, z = xp
        return np.array([1.0 + 0 * t, eps * (0.3 * x + 0.2 * t * y - 0.1 * z ** 2 + 0.25 * t),
                         eps * (-0.2 * t + 0.15 * x * z + 0.3 * y), eps * (0.1 * y ** 2 - 0.25 * t * x + 0.2 * z - 0.15 * x)])
    return u_from_U(U)


def static_rot(eps):
    def U(xp):
        t, x, y, z = xp
        return np.array([1.0 + 0 * t, eps * (0.3 * y * y - 0.2 * z), eps * 0.25 * x * z, eps * (-0.1 * x * x + 0.2 * y)])
    return u_from_U(U)


def collinear(xp):
    t, x, y, z = xp
    ph = 0.3 * t + 0.2 * x * y - 0.1 * z ** 2 + 0.25 * x
    return np.array([np.cosh(ph), np.sinh(ph), 0 * ph, 0 * ph])


def t_only(xp):
    t = xp[0]
    ph, th = 0.4 + 0.3 * t + 0.2 * t * t, 0.5 * t - 0.3 * t ** 3
    return np.array([np.cosh(ph), np.sinh(ph) * np.cos(th), np.sinh(ph) * np.sin(th), 0 * t])


def rindler(xp):
    t, x = xp[0], xp[1]
    rr = np.sqrt(x * x - t * t)
    return np.array([x / rr, t / rr, 0 * t, 0 * t])


def fro(D):
    return max(np.linalg.norm(M) for M in D.values())


print("=== Q1/Q2: flat spacetime, F(r) vs -[b,b]; amplitude scaling; frame independence ===")
for name, fam in [("generic", generic), ("static rotational", static_rot)]:
    vals = []
    for eps in [0.2, 0.1, 0.05]:
        Fr, bb, E, om = Fr_flat(fam(eps))
        Fr2, _, _, _ = Fr_flat(fam(eps), frame='gs')
        dev = max(np.abs(Fr[k] - bb[k]).max() for k in Fr) / fro(Fr)
        vals.append((eps, fro(Fr), fro(Fr2), dev))
    for (eps, f1, f2, dev) in vals:
        print(f"  {name:18s} eps={eps:.3f}: max_mn |F(r)_mn| (boost frame) = {f1:.6e}, (Gram-Schmidt frame) = {f2:.6e};"
              f" |F(r) + [b,b]|/|F(r)| = {dev:.1e}")
    print(f"     ratios per halving: {vals[0][1] / vals[1][1]:.3f}, {vals[1][1] / vals[2][1]:.3f}")

print("\n=== Q3: coordinate form on flat spacetime (acting on vectors), generic field eps = 0.2 ===")
uf = generic(0.2)
xq = np.array([0.3, -0.2, 0.5, 0.1])
Fr, bb, E, om = Fr_flat(uf)
du = d_complex(uf, xq)                                     # du[m] = d_m u
Ei = np.linalg.inv(E)
dev_p, dev_m = 0.0, 0.0
for (m, n) in Fr:
    Fc = E @ Fr[(m, n)] @ Ei
    form = np.outer(du[m], ETA @ du[n]) - np.outer(du[n], ETA @ du[m])
    # compare on vectors orthogonal to u: project
    u0 = uf(xq)
    P = np.eye(4) - np.outer(u0, ETA @ u0)
    dev_p = max(dev_p, np.abs(P @ (Fc - form) @ P).max())
    dev_m = max(dev_m, np.abs(P @ (Fc + form) @ P).max())
print(f"  |F(r) - [(nabla_mu u)(x)(nabla_nu u)^flat - (mu<->nu)]| = {dev_p:.1e};  with the opposite sign: {dev_m:.1e}")

print("\n=== Q4: non-constant observer fields with flat rotation connection (counterexamples to 'zero only for constant u') ===")
for name, ufun in [("collinear boost, phi(t,x,y,z)", collinear), ("depends on t only, rotating", t_only),
                   ("Rindler congruence", rindler)]:
    xq2 = np.array([0.1, 0.9, -0.2, 0.3]) if name.startswith("Rindler") else xq
    Fr, bb, E, om = Fr_flat(ufun, x=xq2)
    Fr2, _, _, _ = Fr_flat(ufun, frame='gs', x=xq2)
    du = d_complex(ufun, xq2)
    print(f"  {name:32s}: |du| = {np.abs(du).max():.3f}; rank(du) = {np.linalg.matrix_rank(du, tol=1e-9)};"
          f" max|F(r)| = {fro(Fr):.1e} (boost frame), {fro(Fr2):.1e} (Gram-Schmidt)")
Fr, bb, E, om = Fr_flat(lambda y: np.array([1.0 + 0 * y[0], 0 * y[0], 0 * y[0], 0 * y[0]]))
print(f"  constant u: max|F(r)| = {fro(Fr):.1e}")

print("\n=== Q5: curved jet: F(r) = R_rot - [b,b] ===")
rng = np.random.default_rng(4)
Fd = random_fields(rng, 0.3)
xq = np.array([0.05, -0.03, 0.04, 0.02])
Efun = lambda y: tetrad(Fd.g(y), Fd.u_du(y)[0])
Gfun = lambda y: lc(Fd.g(y), Fd.dg(y))


def om_at(y):
    return frame_connection(Efun, Gfun, y)


h = 1e-3
om = om_at(xq)
r, b = split(om)
dr = []
for m in range(4):
    e = np.zeros(4)
    e[m] = h
    rr_ = lambda y: split(om_at(y))[0]
    dr.append((-rr_(xq + 2 * e) + 8 * rr_(xq + e) - 8 * rr_(xq - e) + rr_(xq - 2 * e)) / (12 * h))
G = Gfun(xq)
dG = d_complex(lambda y: np.array(lc(Fd.g(y), Fd.dg(y))), xq)
E = Efun(xq.astype(complex)).real
Ei = np.linalg.inv(E)
worst, scale = 0.0, 0.0
for m, n in itertools.combinations(range(4), 2):
    Fr_mn = dr[m][n] - dr[n][m] + r[m] @ r[n] - r[n] @ r[m]
    Rmn = dG[m][n] - dG[n][m] + G[m] @ G[n] - G[n] @ G[m]
    Rf = Ei @ Rmn @ E
    Rrot = np.zeros((4, 4))
    Rrot[1:, 1:] = Rf[1:, 1:]
    pred = Rrot - (b[m] @ b[n] - b[n] @ b[m])
    worst = max(worst, np.abs(Fr_mn - pred).max())
    scale = max(scale, np.abs(Fr_mn).max())
print(f"  max |F(r) - (R_rot - [b,b])| = {worst:.1e}  (max |F(r)| = {scale:.3f}; 4th-order differences, h = 1e-3)")
