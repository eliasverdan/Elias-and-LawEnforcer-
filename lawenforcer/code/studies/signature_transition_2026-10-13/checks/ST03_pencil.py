"""ST03 - Result 3: item (3) fixes the conformal rotation; the transition becomes a pencil.

Claims checked (brief, Result 3):
 (a) G(k.xi, k.eta) = 1/2 (k.k)(xi.eta) holds for every complex symmetric g (holomorphic), so the
     null gauge planes N_k = {k (.) xi} of complex null k are totally null all along the path;
 (b) 'conformal norm phase = shift norm phase' (coordinate-real shifts) gives chi = (pi - theta)/2
     (mod pi): chi = pi/2 at theta = 0 (Gibbons-Hawking-Perry), chi = 0 at theta = pi (geometric);
 (c) on that contour F_theta = cos(theta/2) E + i sin(theta/2) L EXACTLY, E = (10,0), L = (6,4);
 (d) J = E^-1 L is an involution with eigenspaces of dimension 6 and 4;
 (e) real stabilisers of the contour form: dim 45 at 0, 21 inside, 45 at pi.
Cross-checks against the record (not in the brief):
 (f) at theta = pi, J = R_n (observer polarisation: V- = shifts + conformal, V+ = static + ell,
     ell ~ diag(1, 1/3, 1/3, 1/3)), and E = Q_E = G(R_n ., .) (18 Sep Q1);
 (g) Test G (24 Sep) covariant path: F_theta / e^{i theta/2} = Q_E on V+  (+)  e^{-i theta} Q_E on V-;
 (h) stabiliser comparison: the geometric slice (45 / 13 / 45) and the tetrad-real contour
     (45 throughout) -- the 21 in the interior belongs to this representative, not to the path.
"""
import math

import numpy as np
import sympy as sp

from st_common import (Recorder, banner, F_on, pencil_slice, frame_slice, geometric_slice,
                       g_theta, gram, inertia, real_stabiliser_dim, chi_item3, sqrt_det_g,
                       V_PLUS, V_MINUS, shift_modes, conformal_mode)

banner("ST03  Result 3: the item-(3) contour and the pencil")
rec = Recorder("ST03_pencil")

# (a) holomorphic item-(3) identity, generic symmetric inverse metric M = g^-1 (symbols)
M = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"m{min(i, j)}{max(i, j)}"))
k = sp.Matrix(4, 1, sp.symbols("k0:4"))
xi = sp.Matrix(4, 1, sp.symbols("x0:4"))
eta = sp.Matrix(4, 1, sp.symbols("y0:4"))


def sym2(a, b):
    return (a * b.T + b * a.T) / 2


def GM(h1, h2):
    return (M * h1 * M * h2).trace() - sp.Rational(1, 2) * (M * h1).trace() * (M * h2).trace()


lhs = sp.expand(GM(sym2(k, xi), sym2(k, eta)))
rhs = sp.expand(sp.Rational(1, 2) * (k.T * M * k)[0] * (xi.T * M * eta)[0])
rec.add("ST03.a", "G(k.xi, k.eta) = 1/2 (k.k)(xi.eta) identically in g^-1 (polynomial => "
        "holomorphic): complex null k give totally null gauge planes all along the path",
        "proved", sp.simplify(lhs - rhs) == 0, "difference expands to 0", "exact")

# complex null covectors of g_theta exist for every theta: k0 = +- i e^{i theta/2} |k|
th = 1.1
kk = np.array([1j * np.exp(0.5j * th), 0.6, 0.0, 0.8])
gi = np.linalg.inv(g_theta(th))
rec.add("ST03.a2", "complex null covector of g_theta: k0 = i e^{i theta/2}|k| gives k.k = 0",
        "proved", abs(kk @ gi @ kk) < 1e-14, f"|k.k| = {abs(kk @ gi @ kk):.1e}", "1e-14")

# (b) phase matching -> chi(theta)
ok_b = True
maxdev = 0.0
for t in np.linspace(0, math.pi, 61):
    sh = shift_modes()[0]
    f_sh = sqrt_det_g(t) * gram(g_theta(t), [sh])[0, 0]
    # solve arg F(c_chi) = arg F(shift) for chi in [0, pi): F(c_chi) = e^{2 i chi} F(c_0)
    f_c0 = sqrt_det_g(t) * gram(g_theta(t), [conformal_mode(t, 0.0)])[0, 0]
    chi = (0.5 * (np.angle(f_sh) - np.angle(f_c0))) % math.pi
    dev = abs(((chi - chi_item3(t) + math.pi / 2) % math.pi) - math.pi / 2)
    maxdev = max(maxdev, dev)
    ok_b &= dev < 1e-12
rec.add("ST03.b1", "phase matching gives chi = (pi - theta)/2 mod pi on 61 points", "proved",
        ok_b, f"max dev {maxdev:.1e}", "1e-12")
c0 = conformal_mode(0.0, chi_item3(0.0))
rec.add("ST03.b2", "theta = 0: conformal line = i * identity (GHP rotation)", "proved",
        np.allclose(c0, 0.5j * np.eye(4)), str(np.round(np.diag(c0), 6)), "1e-15")
gam_pi = pencil_slice(math.pi)
rec.add("ST03.b3", "theta = pi: every contour basis vector is real -> contour = Sym^2(R^4)",
        "proved", max(np.max(np.abs(b.imag)) for b in gam_pi) < 1e-15,
        f"max |Im| = {max(np.max(np.abs(b.imag)) for b in gam_pi):.1e}", "1e-15")

# (c) exact pencil identity with sympy (symbolic theta)
t = sp.symbols("theta", real=True)
gs = sp.diag(sp.exp(sp.I * t), 1, 1, 1)
gsi = gs.inv()


def Gs(h1, h2):
    return (gsi * h1 * gsi * h2).trace() - sp.Rational(1, 2) * (gsi * h1).trace() * (gsi * h2).trace()


def Es(i, j):
    m = sp.zeros(4, 4)
    m[i, j] = m[j, i] = 1 / sp.sqrt(2) if i != j else 1
    return m


stat = [Es(1, 2), Es(1, 3), Es(2, 3), sp.diag(0, 1, -1, 0) / sp.sqrt(2), sp.diag(0, 1, 1, -2) / sp.sqrt(6)]
shif = [Es(0, 1), Es(0, 2), Es(0, 3)]
ell = sp.diag(3 * sp.exp(sp.I * t), -1, -1, -1) / sp.sqrt(12)
chi = (sp.pi - t) / 2
conf = sp.exp(sp.I * chi) * gs / 2
basis = stat + shif + [ell, conf]
w = sp.exp(sp.I * t / 2)
Fs = sp.Matrix(10, 10, lambda a, b: sp.simplify(w * Gs(basis[a], basis[b])))
Emat = sp.eye(10)
Lmat = sp.diag(*[1 if a in V_PLUS else -1 for a in range(10)])
diff = (Fs - (sp.cos(t / 2) * Emat + sp.I * sp.sin(t / 2) * Lmat)).applyfunc(
    lambda z: sp.simplify(sp.expand_complex(sp.expand(z.rewrite(sp.exp)))))
exact_ok = diff == sp.zeros(10, 10)
num_ok = True
for tv in np.linspace(0, math.pi, 37):
    Fn = F_on(pencil_slice(tv), tv)
    target = math.cos(tv / 2) * np.eye(10) + 1j * math.sin(tv / 2) * np.diag(
        [1.0 if a in V_PLUS else -1.0 for a in range(10)])
    num_ok &= np.max(np.abs(Fn - target)) < 1e-13
rec.add("ST03.c", "F_theta = cos(theta/2) E + i sin(theta/2) L on the contour, E = 1 (10,0), "
        "L = diag(+1 on static+ell, -1 on shifts+conformal) (6,4)", "proved",
        exact_ok and num_ok, f"sympy diff zero: {exact_ok}; 37-point numeric < 1e-13: {num_ok}", "exact")
rec.add("ST03.c2", "corollary: Re F = cos(theta/2) E > 0 on [0, pi), Im F = sin(theta/2) L is (6,4) "
        "on (0, pi]", "proved", exact_ok, "follows from (c)", "exact")

# (d) J = E^-1 L involution
L_num = np.diag([1.0 if a in V_PLUS else -1.0 for a in range(10)])
J = np.linalg.inv(np.eye(10)) @ L_num
ev = np.linalg.eigvalsh(J)
rec.add("ST03.d", "J = E^-1 L squares to 1, eigenvalue multiplicities (+1: 6, -1: 4)", "proved",
        np.allclose(J @ J, np.eye(10)) and int(np.sum(ev > 0)) == 6 and int(np.sum(ev < 0)) == 4,
        f"+1 x{int(np.sum(ev > 0))}, -1 x{int(np.sum(ev < 0))}", "exact")

# (e) stabilisers of the pencil contour form
dims = {}
for tv in [0.0, 0.3, 1.0, math.pi / 2, 2.5, math.pi]:
    dims[round(tv, 4)] = real_stabiliser_dim(F_on(pencil_slice(tv), tv))
rec.add("ST03.e", "real stabiliser of the contour form: 45 at 0, 21 in the interior, 45 at pi",
        "verified", dims[0.0] == 45 and dims[round(math.pi, 4)] == 45 and
        all(v == 21 for kk_, v in dims.items() if 0 < kk_ < 3.14), str(dims), "SVD rank, tol 1e-9")

# (f) record cross-check at theta = pi: J = R_n, E = Q_E
Gl = gram(g_theta(math.pi), pencil_slice(math.pi)).real      # geometric Lorentzian G on this basis
ellp = np.real(pencil_slice(math.pi)[8])
ell_ratio = np.diag(ellp) / np.diag(ellp)[0]
QE = Gl @ L_num                                              # G(R_n ., .) in the G-orthonormal basis
rec.add("ST03.f", "theta = pi: contour basis is G-orthonormal with signs L, so J = R_n "
        "(V- = shifts + conformal) and E = G(R_n.,.) = Q_E is positive; ell ~ diag(1,1/3,1/3,1/3)",
        "verified", np.allclose(Gl, L_num, atol=1e-13) and inertia(QE)[:2] == (10, 0)
        and np.allclose(ell_ratio, [1, 1 / 3, 1 / 3, 1 / 3]),
        f"ell ratios {np.round(ell_ratio, 6).tolist()}", "1e-13")

# (g) Test G covariant path: F/e^{i theta/2} = Q_E (+) e^{-i theta} Q_E
okg = True
for tv in np.linspace(0, math.pi, 25):
    Fn = F_on(pencil_slice(tv), tv) / sqrt_det_g(tv)
    target = np.diag([1.0 if a in V_PLUS else np.exp(-1j * tv) for a in range(10)])
    okg &= np.max(np.abs(Fn - target)) < 1e-13
rec.add("ST03.g", "F_theta / e^{i theta/2} = Q_E on V+ (+) e^{-i theta} Q_E on V-: the record's "
        "covariant path 1 (+) e^{-i s} of Test G.1 (24 Sep), read from the Euclidean end", "verified",
        okg, "25 points", "1e-13")

# (h) stabiliser comparison
geo = {round(tv, 4): real_stabiliser_dim(sqrt_det_g(tv) * gram(g_theta(tv), geometric_slice()))
       for tv in [0.0, 0.7, math.pi / 2, 2.4, math.pi]}
fr = {round(tv, 4): real_stabiliser_dim(F_on(frame_slice(tv), tv))
      for tv in [0.0, 0.7, math.pi / 2, 2.4]}
rec.add("ST03.h1", "geometric slice: stabiliser 45 (SO(9,1)) at 0, 13 (SO(5)xSO(3), the ADM group) "
        "inside, 45 (SO(6,4)) at pi", "verified",
        geo[0.0] == 45 and geo[round(math.pi, 4)] == 45 and
        all(v == 13 for kk_, v in geo.items() if 0 < kk_ < 3.14), str(geo), "SVD rank")
rec.add("ST03.h2", "tetrad-real contour (frame components real, conformal x i): stabiliser 45 "
        "(SO(10)) at every theta in [0, pi) -- the interior '21' is representative-dependent",
        "verified", all(v == 45 for v in fr.values()), str(fr), "SVD rank")
rec.finish()
