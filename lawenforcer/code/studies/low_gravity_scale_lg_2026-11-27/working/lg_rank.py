"""Scoping LG, T2(a) supplement: is the gravity-induced quartic rank one in the per-multiplet norms?

The Einstein-frame kinetic metric K_ij = delta_ij/Omega^2 + 6 xi_i xi_j phi_i phi_j/Omega^4 (M = 1) depends on the
background through TWO combinations: X = sum xi_i phi_i^2 (in Omega^2 = 1 + X) and Y = sum xi_i^2 phi_i^2 (in det K).
[C] verify det K = Omega^(-2n) (1 + 6 Y/Omega^2) symbolically (n = 3).
Any regulator that is not field-space covariant (a Jordan-frame cutoff, a measure term ~ Lambda^4 ln det K, the
Jordan-frame constant C/Omega^4) gives a quartic of the form a X^2 + 2 b X Y + c Y^2, i.e. in the multiplet norms
N_i (per real component normalised to the multiplet norm) Q_ij = a xi_i xi_j + b (xi_i xi_j^2 + xi_i^2 xi_j) + c xi_i^2 xi_j^2.
Rank one iff b^2 = a c (or one term dominates). The benchmark needs rank one (portals sAF = sAS = sFS = 1, good to 1.5-2.3 %).
Illustration: the coefficients from ln det K + Omega^-4 at quartic order, (N/2 + 3 C-term ...) are regulator-dependent; we
scan (a, b, c) = (1, beta, gamma) and report the portal deviations 1 - s_ij for xi fitted to the benchmark's diagonal.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import math
import numpy as np
import sympy as sp

out = []
def p(s=""):
    print(s); out.append(str(s))

n = 3
ph = sp.symbols("p1:4", real=True)
xi = sp.symbols("x1:4", real=True)
Om2 = 1 + sum(xi[i] * ph[i]**2 for i in range(n))
K = sp.Matrix(n, n, lambda i, j: sp.KroneckerDelta(i, j) / Om2 + 6 * xi[i] * xi[j] * ph[i] * ph[j] / Om2**2)
Y = sum(xi[i]**2 * ph[i]**2 for i in range(n))
diff = sp.simplify(K.det() - Om2**(-n) * (1 + 6 * Y / Om2))
p("[C] det K - Omega^(-2n)(1 + 6Y/Omega^2) = %s  (Omega^(-2n) = Om2^(-n))" % diff)
# quartic part of ln det K and of Omega^-4 in terms of X, Y (one real field per multiplet suffices for the structure)
Xs, Ys, t = sp.symbols("X Y t", real=True)
NN = sp.symbols("N", positive=True)
lndet = -NN * sp.log(1 + t * Xs) + sp.log(1 + 6 * t * Ys / (1 + t * Xs))
q_lndet = sp.expand(sp.series(lndet, t, 0, 3).removeO().coeff(t, 2))
q_om4 = sp.expand(sp.series((1 + t * Xs)**-2, t, 0, 3).removeO().coeff(t, 2))
p("[C] quartic (order phi^4) part of ln det K: %s ; of Omega^-4: %s" % (q_lndet, q_om4))
p("    -> generic regulator: Q = a X^2 + 2b XY + c Y^2 with a, b, c regulator- and species-dependent; X and Y independent")
p("       unless all xi_i are equal (then Y = xi X and Q is the single norm squared: pF = pS = lambda_N, RF-b', FAILS).")
p()
target = {"F": 0.3, "S": 0.9}   # pF, pS relative to lambda_N = 1 (A)

def Qmat(xv, a, b, c):
    xv = np.asarray(xv, float)
    return a * np.outer(xv, xv) + b * (np.outer(xv, xv**2) + np.outer(xv**2, xv)) + c * np.outer(xv**2, xv**2)

def fit_and_portals(a, b, c, s):
    # find xi = (s, s rF, s rS) with Q_FF/Q_AA = 0.3, Q_SS/Q_AA = 0.9 by 1-D root solves (diagonal entries are separable)
    def diag(x):
        return a * x**2 + 2 * b * x**3 + c * x**4
    QA = diag(s)
    res = {}
    for k, tgt in target.items():
        # scan for a root of diag(x) - tgt*QA with x of the same sign as s, |x| <= |s|*3
        xs = np.linspace(0, 3 * s, 30001)[1:]
        f = diag(xs) - tgt * QA
        idx = np.where(np.sign(f[:-1]) != np.sign(f[1:]))[0]
        if len(idx) == 0:
            return None
        i = idx[0]
        x0, x1 = xs[i], xs[i + 1]
        for _ in range(80):
            xm = 0.5 * (x0 + x1)
            if np.sign(diag(xm) - tgt * QA) == np.sign(diag(x0) - tgt * QA):
                x0 = xm
            else:
                x1 = xm
        res[k] = 0.5 * (x0 + x1)
    xv = [s, res["F"], res["S"]]
    Q = Qmat(xv, a, b, c)
    if np.any(np.diag(Q) <= 0):
        return None
    sp_ = {}
    for (i, j, lab) in ((0, 1, "AF"), (0, 2, "AS"), (1, 2, "FS")):
        sp_[lab] = Q[i, j] / math.sqrt(Q[i, i] * Q[j, j])
    return xv, sp_

p("Portal deviations 1 - s_ij for xi fitted to (lambda_N, pF, pS) = (1, 0.3, 0.9) [C]; benchmark needs |1 - s| <~ 0.015-0.023:")
p("   a      b      c     | xi scale s | xi_A, xi_F, xi_S          | 1-s_AF    1-s_AS    1-s_FS")
for (a, b, c) in ((1, 0, 0), (0, 0, 1), (1, 0, -3), (1, -0.5, 1), (1, 0.5, 0.5), (130, -3, -18), (1, 0, 1), (1, 1, 1)):
    for s in (0.5, 1.0, 3.0, 12.6, -1.14, -12.6):
        r = fit_and_portals(a, b, c, s)
        if r is None:
            p("  %5.1f %6.2f %6.1f | %+6.2f     | no fit with positive diagonal" % (a, b, c, s))
            continue
        xv, spv = r
        p("  %5.1f %6.2f %6.1f | %+6.2f     | %+7.3f %+7.3f %+7.3f     | %+.2e %+.2e %+.2e"
          % (a, b, c, s, xv[0], xv[1], xv[2], 1 - spv["AF"], 1 - spv["AS"], 1 - spv["FS"]))
p()
p("Reading: pure X^2 (a only) or pure Y^2 (c only) is rank one -> portals exactly 1 (the benchmark's perfect square).")
p("Mixed regulators give portals off 1 by amounts that depend on (a, b, c) and on the xi scale: rank one is a limit,")
p("not a property of gravity. The values of a, b, c are regulator-dependent (zero in a field-space-covariant scheme).")

with open(os.path.join(os.path.dirname(__file__), "lg_rank_output.txt"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(out) + "\n")
