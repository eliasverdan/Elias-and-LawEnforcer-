"""Test TS-N1: the direction gauge loops prefer on the 20 light scalars of the two-step line.
Protocol: TSN1_PROTOCOL.txt (frozen before this script was run). numpy only.
Usage: python tsn1_direction.py > tsn1_direction_run1_output.txt
"""
import hashlib
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(20261112)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
T = [s1 / 2, s2 / 2, s3 / 2]


# ---------- implementation 1: complex matrices ----------
def variations(phi, dl, dr, g, gB):
    """delta_A (Phi, Delta_L, Delta_R) without the factor i, for A = L1..L3, R1..R3, B."""
    out = []
    z = np.zeros((2, 2), dtype=complex)
    for t in T:                                   # SU(2)_L
        out.append((g * t @ phi, g * (t @ dl - dl @ t), z))
    for t in T:                                   # SU(2)_R: Phi -> Phi U_R^dagger
        out.append((-g * phi @ t, z, g * (t @ dr - dr @ t)))
    out.append((z, gB * dl, gB * dr))             # (B-L)/2 = 1 on the triplets, 0 on Phi
    return out


def mass2(phi, dl, dr, g, gB):
    v = variations(phi, dl, dr, g, gB)
    n = len(v)
    m = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            m[a, b] = 2 * sum(np.vdot(v[a][k], v[b][k]) for k in range(3)).real
    return m


# ---------- implementation 2: real 20-dimensional representation ----------
def to_fields(x):
    """x: real 20-vector -> (Phi, Delta_L, Delta_R). Phi: 4 complex entries; each triplet: 3 complex (sigma basis)."""
    c = x[:10] + 1j * x[10:]
    phi = c[:4].reshape(2, 2)
    dl = (c[4] * s1 + c[5] * s2 + c[6] * s3) / math.sqrt(2)
    dr = (c[7] * s1 + c[8] * s2 + c[9] * s3) / math.sqrt(2)
    return phi, dl, dr


def from_fields(phi, dl, dr):
    c = np.zeros(10, dtype=complex)
    c[:4] = phi.reshape(4)
    for k, s in enumerate((s1, s2, s3)):
        c[4 + k] = np.trace(s @ dl) / math.sqrt(2)
        c[7 + k] = np.trace(s @ dr) / math.sqrt(2)
    return np.concatenate([c.real, c.imag])


def real_generators(g, gB):
    """7 real antisymmetric 20x20 matrices G_A with (G_A x) = coordinates of i * delta_A(fields(x))."""
    gens = []
    basis = np.eye(20)
    for a in range(7):
        ga = np.zeros((20, 20))
        for j in range(20):
            f = to_fields(basis[j])
            v = variations(*f, g, gB)[a]
            ga[:, j] = from_fields(1j * v[0], 1j * v[1], 1j * v[2])
        gens.append(ga)
    return gens


def mass2_real(x, gens):
    w = [ga @ x for ga in gens]
    return np.array([[2 * wa @ wb for wb in w] for wa in w])


def trm4_x(x, g, gB):
    m = mass2(*to_fields(x), g, gB)
    return float(np.trace(m @ m))


def grad_fd(x, g, gB, h=1e-6):
    gr = np.zeros(20)
    for j in range(20):
        e = np.zeros(20); e[j] = h
        gr[j] = (trm4_x(x + e, g, gB) - trm4_x(x - e, g, gB)) / (2 * h)
    return gr


def f_and_grad(x, G):
    """tr M^4 and its gradient from the real representation: M_AB = 2 w_A.w_B, w_A = G_A x, G_A antisymmetric."""
    w = G @ x                                     # (7, 20)
    m = 2 * w @ w.T
    f = float(np.sum(m * m))
    gr = -8 * np.einsum("ab,aij,bj->i", m, G, w)  # d/dx sum_AB M_AB^2, using G_A^T = -G_A
    return f, gr


def ascend(x, g, gB, iters=4000, G=None):
    """Ascent on the sphere with the analytic gradient of the real representation (implementation 2). The value at
    the end is recomputed with implementation 1 by the caller's checks (trm4_x)."""
    x = x / np.linalg.norm(x)
    f = trm4_x(x, g, gB)
    step = 0.05
    for _ in range(iters):
        fr, gr = f_and_grad(x, G)
        gr = gr - (gr @ x) * x                    # tangent to the sphere
        gn = np.linalg.norm(gr)
        if gn < 1e-9 * max(f, 1e-30):
            break
        while step > 1e-12:
            y = x + step * gr / gn
            y = y / np.linalg.norm(y)
            fy = trm4_x(y, g, gB)
            if fy > f:
                x, f = y, fy
                step = min(step * 1.5, 0.3)
                break
            step *= 0.5
        else:
            break
    return x, f


def describe(x, g, gB):
    phi, dl, dr = to_fields(x)
    nphi = np.vdot(phi, phi).real
    nl = np.vdot(dl, dl).real
    nr = np.vdot(dr, dr).real
    d = dr if nr >= nl else dl
    nd = max(nl, nr)
    inv = abs(np.trace(d @ d)) / nd if nd > 1e-12 else float("nan")
    ev = np.linalg.eigvalsh(mass2(phi, dl, dr, g, gB))
    massless = int(np.sum(ev < 1e-9 * max(ev.max(), 1e-30)))
    return nphi, nl, nr, inv, massless


def named_points():
    z = np.zeros((2, 2), dtype=complex)
    e21 = np.array([[0, 0], [1, 0]], dtype=complex)
    e11 = np.array([[1, 0], [0, 0]], dtype=complex)
    return {"NEUTRAL (Delta_R = e21)": (z, z, e21), "NEUTRAL' (Delta_L = e21)": (z, e21, z),
            "CB (Delta_R = s3/rt2)": (z, z, s3 / math.sqrt(2)), "PHI (Phi = e11)": (e11, z, z),
            "PHI diag (Phi = 1/rt2)": (np.eye(2, dtype=complex) / math.sqrt(2), z, z),
            "LR mix (both NEUTRAL, /rt2)": (z, e21 / math.sqrt(2), e21 / math.sqrt(2))}


def sm_couplings(mu):
    """One-loop SM running from M_t = 172.57 GeV; returns g2, g' and gB for (B-L)/2 with gR = g2."""
    g1, g2 = 0.46273, 0.64764
    t = math.log(mu / 172.57)
    a1 = 4 * math.pi / g1 ** 2 - (41 / 10) / (2 * math.pi) * t
    a2 = 4 * math.pi / g2 ** 2 - (-19 / 6) / (2 * math.pi) * t
    aY = (5 / 3) * a1
    aB = aY - a2
    return math.sqrt(4 * math.pi / a2), math.sqrt(4 * math.pi / aY), math.sqrt(4 * math.pi / aB)


def run_set(label, g, gB, nstart=300):
    print("\n=== %s : g = %.5f, gB = %.5f, 4 gB^2 - g^2 = %+.5f ===" % (label, g, gB, 4 * gB ** 2 - g ** 2))
    gens = real_generators(g, gB)
    anti = max(np.abs(ga + ga.T).max() for ga in gens)
    worst = 0.0
    vals = {}
    for name, f in named_points().items():
        m = mass2(*f, g, gB)
        x = from_fields(*f)
        m2 = mass2_real(x, gens)
        worst = max(worst, np.abs(m - m2).max())
        vals[name] = float(np.trace(m @ m))
        print("  %-30s tr M^2 = %.10f  tr M^4 = %.10f  (real rep %.10f)" %
              (name, np.trace(m), vals[name], np.trace(m2 @ m2)))
    for _ in range(20):                           # the two implementations on random points
        x = rng.normal(size=20); x /= np.linalg.norm(x)
        worst = max(worst, np.abs(mass2(*to_fields(x), g, gB) - mass2_real(x, gens)).max())
    cf_n = 2 * g ** 4 + 4 * (g ** 2 + gB ** 2) ** 2
    cf_c = 8 * g ** 4 + 4 * gB ** 4
    print("  closed forms: NEUTRAL %.10f (dev %.1e)  CB %.10f (dev %.1e)  difference %.10f vs 2g^2(4gB^2-g^2) %.10f" %
          (cf_n, abs(cf_n - vals["NEUTRAL (Delta_R = e21)"]), cf_c, abs(cf_c - vals["CB (Delta_R = s3/rt2)"]),
           vals["NEUTRAL (Delta_R = e21)"] - vals["CB (Delta_R = s3/rt2)"], 2 * g ** 2 * (4 * gB ** 2 - g ** 2)))
    print("  generators antisymmetric to %.1e; implementations agree to %.1e" % (anti, worst))
    G = np.array(gens)
    x0 = rng.normal(size=20); x0 /= np.linalg.norm(x0)
    fa, ga = f_and_grad(x0, G)
    print("  analytic gradient against finite differences: %.1e ; value against implementation 1: %.1e" %
          (np.abs(ga - grad_fd(x0, g, gB)).max(), abs(fa - trm4_x(x0, g, gB))))
    best, recs = -1.0, []
    for _ in range(nstart):
        x, f = ascend(rng.normal(size=20), g, gB, G=G)
        recs.append((f, describe(x, g, gB)))
        best = max(best, f)
    top = [r for r in recs if abs(r[0] - best) <= 1e-8 * best]
    ok = all(r[1][0] < 1e-6 and min(r[1][1], r[1][2]) < 1e-6 and r[1][3] < 1e-5 for r in top)
    print("  maximum found %.10f ; reached by %d of %d starts ; equals NEUTRAL closed form to %.1e relative" %
          (best, len(top), nstart, abs(best - cf_n) / cf_n))
    print("  at the maximisers: max |Phi|^2 = %.1e, max smaller-triplet norm^2 = %.1e, max |tr D^2|/tr D^dag D = %.1e,"
          " massless vectors = %s" % (max(r[1][0] for r in top), max(min(r[1][1], r[1][2]) for r in top),
                                      max(r[1][3] for r in top), sorted(set(r[1][4] for r in top))))
    others = sorted(set(round(r[0] / best, 6) for r in recs if abs(r[0] - best) > 1e-8 * best), reverse=True)[:6]
    print("  other stationary values reached (fraction of the maximum):", others)
    return abs(best - cf_n) <= 1e-8 * cf_n and ok, worst, best, cf_n, cf_c


def main():
    proto = os.path.join(HERE, "TSN1_PROTOCOL.txt")
    print("protocol sha256 (whole file at run time):", hashlib.sha256(open(proto, "rb").read()).hexdigest())
    print("python", sys.version.split()[0], "numpy", np.__version__)
    results = []
    print("\n##### (c) controls #####")
    c1 = run_set("control g = gB = 1", 1.0, 1.0)
    c2 = run_set("control tie gB^2 = g^2/4", 1.0, 0.5)
    c3 = run_set("control reversal gB^2 = g^2/8", 1.0, math.sqrt(1 / 8))
    print("\n##### (a) couplings at mu = m_R (one-loop SM running) #####")
    for mR in (1e6, 1e8, 1e10, 3.236e10, 1e12, 1e13, 3.162e13, 4.518e13):
        g2, gp, gB = sm_couplings(mR)
        print("\nm_R = %.3e: g2 = %.5f, g' = %.5f" % (mR, g2, gp))
        results.append(("a m_R=%.3e" % mR,) + run_set("(a) m_R = %.3e GeV" % mR, g2, gB))
    print("\n##### (b) couplings at mu = M_C on the record's two-loop line #####")
    line = [(1.0e6, 6.701e17, 49.662, 0.5352), (1.0e8, 5.421e16, 46.857, 0.5366), (1.0e10, 4.392e15, 44.052, 0.5381),
            (3.162e10, 2.344e15, 43.351, 0.5385), (1.0e12, 3.575e14, 41.250, 0.5396), (1.0e13, 1.023e14, 39.852, 0.5403),
            (3.162e13, 5.481e13, 39.154, 0.5406)]
    for mR, mC, a4inv, gL in line:
        g4sq = 4 * math.pi / a4inv
        gB = math.sqrt(1.5 * g4sq)
        results.append(("b m_R=%.3e" % mR,) + run_set("(b) M_C = %.3e GeV (m_R = %.3e)" % (mC, mR), gL, gB))
    print("\n##### summary #####")
    for r in results:
        print("  %-18s NEUTRAL is the maximum: %s   (max %.8f, NEUTRAL %.8f, CB %.8f)" % (r[0], r[1], r[3], r[4], r[5]))
    print("controls: g=gB=1 neutral max:", c1[0], "; tie: NEUTRAL - CB = %.2e" % (c2[3] - c2[4]),
          "; reversal: maximum %.8f against NEUTRAL %.8f and CB %.8f" % (c3[2], c3[3], c3[4]))
    print("implementations agree to %.1e over all sets" % max([r[2] for r in results] + [c1[1], c2[1], c3[1]]))


if __name__ == "__main__":
    main()
