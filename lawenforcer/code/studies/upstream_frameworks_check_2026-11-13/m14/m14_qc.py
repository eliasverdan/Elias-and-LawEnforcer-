"""Test M14, Q-c (M14_PROTOCOL.txt P9): one-loop pair weight on commuting backgrounds, N = 2.
Bosons and ghosts by exact matrix identities; fermion Pfaffian exponent by constancy of log|det| - 2 k log|x^2|.
Output: m14_qc_output.txt."""
import sys

import numpy as np

from m14_common import (K_of, charge_conjugations, chirality, clifford_residual, halves, signature_gammas, uN_basis)

sys.stdout.reconfigure(newline="\n")
SEED = 20261113
N = 2
T, lab = uN_basis(N)
off = [i for i, l in enumerate(lab) if l == "o"]
dia = [i for i, l in enumerate(lab) if l == "d"]
nT = len(T)


def vec(M):
    return np.concatenate([M.real.ravel(), M.imag.ravel()])


def boson_blocks(xs, eta):
    """xs: list of D diagonal background matrices. Returns the Hessian of S_B, the gauge-fixing Hessian and the ghost
    operator, all on the off-diagonal modes (coordinates (A, a), a in off)."""
    D = len(xs)
    no = len(off)
    H = np.zeros((D * no, D * no))
    for A in range(D):
        for B in range(D):
            L = np.zeros((2 * N * N, D * no))
            for j, a in enumerate(off):
                L[:, B * no + j] += vec(xs[A] @ T[a] - T[a] @ xs[A])
                L[:, A * no + j] += vec(T[a] @ xs[B] - xs[B] @ T[a])
            H += 0.5 * eta[A] * eta[B] * (L.T @ L)
    Lg = np.zeros((2 * N * N, D * no))
    for A in range(D):
        for j, a in enumerate(off):
            Lg[:, A * no + j] += eta[A] * vec(xs[A] @ T[a] - T[a] @ xs[A])
    Hgf = Lg.T @ Lg                                 # from S_gf = (1/2) || sum_A eta_AA [x^A, a^A] ||^2
    # ghost operator M_gh c = sum_A eta_AA [x^A, [x^A, c]] on off-diagonal c, as a real matrix in the T basis
    Mgh = np.zeros((no, no))
    for j, a in enumerate(off):
        c = sum(eta[A] * (xs[A] @ (xs[A] @ T[a] - T[a] @ xs[A]) - (xs[A] @ T[a] - T[a] @ xs[A]) @ xs[A]) for A in range(D))
        for i, b in enumerate(off):
            Mgh[i, j] = np.real(np.trace(T[b] @ c)) / np.real(np.trace(T[b] @ T[b]))
    return H, Hgf, Mgh


def run(p, q, rng, nsamp=8, fermion_modes=("single",)):
    D = p + q
    Gam, eta, _ = signature_gammas(p, q)
    assert clifford_residual(Gam, eta) == 0.0
    Gs, _ = chirality(Gam)
    ip, im = halves(Gs)
    C = charge_conjugations(Gam)[1]["C"]
    dh = len(ip)
    print(f"({p},{q})  D = {D}, Weyl half dimension {dh}")
    recs = []
    samples = []
    while len(samples) < nsamp:
        x1 = rng.integers(-4, 5, D)
        x2 = rng.integers(-4, 5, D)
        x = x1 - x2
        x2n = int(np.sum(eta * x * x))
        if x2n == 0:
            continue
        if q > 0 and p > 0:
            want_neg = (len(samples) % 2 == 1)      # alternate signs of x^2 when the form is indefinite
            if (x2n < 0) != want_neg:
                continue
        samples.append((x1, x2, x, x2n))
    okB = okG = okGh = okSq = True
    for x1, x2, x, x2n in samples:
        xs = [np.diag([x1[A], x2[A]]).astype(complex) for A in range(D)]
        H, Hgf, Mgh = boson_blocks(xs, eta)
        xl = eta * x                                 # lower index
        I2_ = np.eye(len(off))
        expH = 2 * np.kron(x2n * np.diag(eta) - np.outer(xl, xl), I2_)
        expHgf = 2 * np.kron(x2n * np.diag(eta), I2_)
        okB &= bool(np.array_equal(H, expH))
        okG &= bool(np.array_equal(H + Hgf, expHgf))
        okGh &= bool(np.array_equal(Mgh, x2n * I2_))
        gx = sum(xl[A] * Gam[A] * eta[A] * eta[A] for A in range(D))      # Gamma_A x^A
        gx = sum(x[A] * Gam[A] for A in range(D))
        okSq &= bool(np.array_equal(gx @ gx, x2n * np.eye(Gam[0].shape[0])))
        # determinants (floating point) of the bosonic operators, as exponents
        lb = np.linalg.slogdet(H + Hgf)[1]
        lgh = np.linalg.slogdet(Mgh)[1]
        # fermions
        Ks = [K_of(xs[A], T) for A in range(D)]
        Q = sum(np.kron(Ks[A][np.ix_(off, off)], (C @ Gam[A])[np.ix_(ip, ip)]) for A in range(D))
        Qd = sum(np.kron(Ks[A][np.ix_(dia, off)], (C @ Gam[A])[np.ix_(ip, ip)]) for A in range(D))
        row = dict(x2=x2n, lb=lb, lgh=lgh, mix=float(np.max(np.abs(Qd))))
        Qa = (Q - Q.T) / 2
        row["anti"] = float(np.max(np.abs(Qa)))
        row["lf_single"] = np.linalg.slogdet(Qa)[1] if row["anti"] > 0 else None
        Q2 = np.kron(np.array([[0, 1], [-1, 0]]), Q)
        Q2a = (Q2 - Q2.T) / 2
        row["anti2"] = float(np.max(np.abs(Q2a)))
        row["lf_double"] = np.linalg.slogdet(Q2a)[1] if row["anti2"] > 0 else None
        recs.append(row)
    print(f"  exact identities over {nsamp} random integer x (x^2 values {[r['x2'] for r in recs]}):")
    print(f"    H(S_B) = 2 (x^2 eta_AB - x_A x_B) (x) 1_2 : {okB} ; H + H_gf = 2 x^2 eta_AB (x) 1_2 : {okG} ; "
          f"ghost operator = x^2 1_2 : {okGh} ; (Gamma.x)^2 = x^2 : {okSq}")
    L = np.array([np.log(abs(r["x2"])) for r in recs])

    def spread(vals, k):
        v = np.array(vals) - k * L
        return float(np.max(v) - np.min(v))

    # bosons: det(H+Hgf) over 2D real modes = (2 x^2)^(2D) up to sign -> det^(-1/2) = |x^2|^(-D)
    sb = spread([r["lb"] for r in recs], 2 * D)
    sg = spread([r["lgh"] for r in recs], 2)
    print(f"    log|det(H + H_gf)| - {2 * D} log|x^2| constant to {sb:.2e}  -> bosons |x^2|^(-{D})  [det^(-1/2), 2D real modes]")
    print(f"    log|det(ghost)|    - 2 log|x^2| constant to {sg:.2e}  -> ghosts |x^2|^(+2)  [complex c, cbar: det^(+1) of a "
          f"2x2 real operator = (x^2)^2]")
    out = dict(D=D, bos=-(D - 2))
    print(f"    bosons + ghosts: exponent -(D-2) = {-(D - 2)}")
    print(f"    fermion bilinear: max|Q[diagonal, off-diagonal]| = {max(r['mix'] for r in recs):.1f} "
          f"(diagonal fermions do not mix with off-diagonal ones at this order)")
    a1 = max(r["anti"] for r in recs)
    if a1 > 0:
        kF = dh // 2
        s1_ = spread([r["lf_single"] for r in recs], 2 * kF)
        print(f"    single spinor: antisymmetric part of Q non-zero (max {a1:.1f}); size {2 * dh}; "
              f"log|det| - {2 * kF} log|x^2| constant to {s1_:.2e} -> |Pf| = const |x^2|^{kF}")
        # alternative exponents must fail
        alt = spread([r["lf_single"] for r in recs], 2 * kF + 2)
        print(f"       (discrimination: with exponent {kF + 1} instead the spread is {alt:.2e})")
        out["kF_single"] = kF if s1_ < 1e-6 else None
    else:
        print(f"    single spinor: antisymmetric part of Q is zero for every x (max {a1:.1f}) -> no fermion factor (S_F = 0)")
        out["kF_single"] = 0
    a2 = max(r["anti2"] for r in recs)
    if a2 > 0:
        kF2 = dh
        s2_ = spread([r["lf_double"] for r in recs], 2 * kF2)
        alt = spread([r["lf_double"] for r in recs], 2 * kF2 + 2)
        print(f"    doubled spinor (eps_IJ): antisymmetric part non-zero (max {a2:.1f}); size {4 * dh}; "
              f"log|det| - {2 * kF2} log|x^2| constant to {s2_:.2e} -> |Pf| = const |x^2|^{kF2}")
        print(f"       (discrimination: with exponent {kF2 + 1} instead the spread is {alt:.2e})")
        out["kF_double"] = kF2 if s2_ < 1e-6 else None
    else:
        print(f"    doubled spinor (eps_IJ): antisymmetric part zero (max {a2:.1f}) -> no fermion factor")
        out["kF_double"] = 0
    w1 = out["bos"] + out["kF_single"]
    w2 = out["bos"] + out["kF_double"]
    print(f"    NET exponent w of |x^2| per pair: bosons only {out['bos']:+d} ; with one spinor {w1:+d} ; "
          f"with the doubled spinor {w2:+d}")
    out["w1"], out["w2"] = w1, w2
    return out


print("=" * 118)
print(f"Q-c  one-loop pair weight |x^2|^w on X^A = diag(x_1^A, x_2^A), x = x_1 - x_2 ; seed {SEED}")
print("=" * 118)
rng = np.random.default_rng(SEED)
res = {}
for p, q in ((10, 0), (9, 1), (5, 5), (5, 1), (6, 0), (7, 7), (11, 3)):
    res[(p, q)] = run(p, q, rng)

print("=" * 118)
print("Controls and summary")
print("=" * 118)
c4 = all(res[k]["kF_single"] == 8 and res[k]["w1"] == 0 for k in ((10, 0), (9, 1)))
print(f"  CTRL-4 IKKT: (10,0) and (9,1), one 16: fermion exponent +8, net -8 + 8 = 0 : {'PASS' if c4 else 'FAIL'}")
if not c4:
    print("  A CONTROL FAILED - STOP")
    sys.exit(1)
print("  (p,q)   D   bosons+ghosts   one spinor: k_F, net   doubled spinor: k_F, net")
for (p, q), r in res.items():
    print(f"  ({p:2d},{q:2d})  {r['D']:2d}   {r['bos']:+4d}            {r['kF_single']:+4d}, {r['w1']:+4d}"
          f"             {r['kF_double']:+4d}, {r['w2']:+4d}")
r = res[(7, 7)]
print(f"  (7,7): bosons + ghosts {r['bos']:+d}; single Majorana-Weyl 64: no fermion factor, net {r['w1']:+d}; "
      f"doubled 64 (declared extra): fermions {r['kF_double']:+d}, net {r['w2']:+d}")
