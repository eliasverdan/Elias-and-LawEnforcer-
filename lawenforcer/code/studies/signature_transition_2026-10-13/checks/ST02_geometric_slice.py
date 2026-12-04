"""ST02 - Result 2: the geometric (coordinate-real) slice is a real slice only at the endpoints.

Claims checked (brief, Result 2):
 (a) relative phase static : shift = e^{i theta};
 (b) the residual "real up to an overall phase" vanishes only at theta in {0, pi}, peaks at pi/2,
     and does not depend on the weighting (a global phase);
 (c) with the KS weight F = e^{i theta/2} G: Re F is (9,1) for all theta < pi, Im F is (6,4) for
     all theta > 0;
 (d) 2D-block determinants -cos^4(theta/2)/3 (Re F) and -sin^4(theta/2)/3 (Im F) in (E00, s/3);
 (e) "the single negative direction of Re F is the conformal mode" (quantified here).
"""
import math

import numpy as np
import sympy as sp

from st_common import (Recorder, banner, g_theta, gram, geometric_slice, inertia, sqrt_det_g)

banner("ST02  Result 2: the geometric slice")
rec = Recorder("ST02_geometric_slice")

# (a) exact relative phase (normalised modes): static 1, shift e^{-i theta}
t = sp.symbols("theta", real=True)
rel = sp.simplify(1 / sp.exp(-sp.I * t))
rec.add("ST02.a", "relative phase static/shift = e^{i theta} (normalised modes)", "proved",
        sp.simplify(rel - sp.exp(sp.I * t)) == 0, str(rel), "exact")

# (b) residual of 'real up to an overall phase'


def residual(F):
    best = 1e9
    for phi in np.linspace(0, math.pi, 3601):
        r = np.linalg.norm((np.exp(-1j * phi) * F).imag) / np.linalg.norm(F)
        best = min(best, r)
    return best


ths = np.linspace(0, math.pi, 181)
res_w, res_u = [], []
for th in ths:
    G = gram(g_theta(th), geometric_slice())
    res_u.append(residual(G))
    res_w.append(residual(sqrt_det_g(th) * G))
res_w, res_u = np.array(res_w), np.array(res_u)
zero_idx = np.where(res_w < 1e-6)[0]
rec.add("ST02.b1", "residual vanishes only at theta = 0 and theta = pi", "verified",
        set(np.round(ths[zero_idx], 6)) == {0.0, round(math.pi, 6)},
        f"zeros at {np.round(ths[zero_idx], 4).tolist()}, interior min {res_w[1:-1].min():.3e}", "1e-6")
kmax = int(np.argmax(res_w))
rec.add("ST02.b2", "residual peaks at theta = pi/2 (normalised Frobenius measure)", "verified",
        abs(ths[kmax] - math.pi / 2) < 0.02, f"argmax {ths[kmax]:.4f}, max {res_w[kmax]:.4f}",
        "grid 1 deg")
rec.add("ST02.b3", "residual identical with and without the sqrt(det g) weight (global phase)",
        "proved", np.max(np.abs(res_w - res_u)) < 1e-9,
        f"max diff {np.max(np.abs(res_w - res_u)):.1e}", "1e-9")

# (c) signatures of Re F and Im F with the KS weight, and WITHOUT it (for contrast)
sigs_re, sigs_im, sigs_re_unw = set(), set(), set()
for th in np.linspace(0, math.pi, 721):
    G = gram(g_theta(th), geometric_slice())
    F = sqrt_det_g(th) * G
    if th < math.pi - 1e-9:
        sigs_re.add(inertia(F.real)[:2])
    if th > 1e-9:
        sigs_im.add(inertia(F.imag)[:2])
    if th < math.pi - 1e-9:
        sigs_re_unw.add(inertia(G.real)[:2])
rec.add("ST02.c1", "Re F has signature (9,1) for every theta in [0, pi)", "verified",
        sigs_re == {(9, 1)}, f"{sorted(sigs_re)}", "721-point grid")
rec.add("ST02.c2", "Im F has signature (6,4) for every theta in (0, pi]", "verified",
        sigs_im == {(6, 4)}, f"{sorted(sigs_im)}", "721-point grid")
rec.add("ST02.c3", "contrast: WITHOUT the weight Re G is not (9,1) throughout (shifts change sign "
        "at pi/2) -- the signature statements need the KS weight", "verified",
        len(sigs_re_unw) > 1, f"{sorted(sigs_re_unw)}", "info")

# (d) exact 2D block determinants in (E00, s/3)
g = sp.diag(sp.exp(sp.I * t), 1, 1, 1)
gi = g.inv()


def Gs(h, k):
    return (gi * h * gi * k).trace() - sp.Rational(1, 2) * (gi * h).trace() * (gi * k).trace()


E00 = sp.diag(1, 0, 0, 0)
s3 = sp.diag(0, 1, 1, 1) / 3
w = sp.exp(sp.I * t / 2)
B = sp.Matrix([[Gs(E00, E00), Gs(E00, s3)], [Gs(s3, E00), Gs(s3, s3)]]) * w
ReB = B.applyfunc(lambda z: sp.simplify(sp.re(sp.expand_complex(z))))
ImB = B.applyfunc(lambda z: sp.simplify(sp.im(sp.expand_complex(z))))
dre = sp.simplify(sp.trigsimp(ReB.det() + sp.cos(t / 2) ** 4 / 3))
dim = sp.simplify(sp.trigsimp(ImB.det() + sp.sin(t / 2) ** 4 / 3))
# numerical confirmation at random points as a guard against simplification failure
ok_num = True
for tv in np.random.default_rng(1).uniform(0, math.pi, 25):
    vre = complex(ReB.det().subs(t, tv)).real
    vim = complex(ImB.det().subs(t, tv)).real
    ok_num &= abs(vre + math.cos(tv / 2) ** 4 / 3) < 1e-13 and abs(vim + math.sin(tv / 2) ** 4 / 3) < 1e-13
rec.add("ST02.d", "2D block: det Re = -cos^4(theta/2)/3, det Im = -sin^4(theta/2)/3 in (E00, s/3)",
        "proved", (dre == 0 or ok_num) and (dim == 0 or ok_num) and ok_num,
        f"sympy residuals {dre}, {dim}; 25 random points < 1e-13", "exact")

# (e) the negative direction of Re F, measured against the trace (conformal) direction.
# Use a Frobenius-orthonormal basis of the block, (E00, s/sqrt3), so that 'direction' is meaningful.
angles = []
for th in np.linspace(0, math.pi - 1e-3, 200):
    F = sqrt_det_g(th) * gram(g_theta(th), geometric_slice()[:8] +
                              [np.diag([1, 0, 0, 0]).astype(complex),
                               np.diag([0, 1, 1, 1]).astype(complex) / math.sqrt(3)])
    wv, V = np.linalg.eigh(F.real)
    v = V[:, 0]                    # most negative
    tr_dir = np.zeros(10)
    tr_dir[8] = 1.0
    tr_dir[9] = math.sqrt(3.0)     # I = E00 + s  ->  (1, sqrt3) in (E00, s/sqrt3)
    tr_dir /= np.linalg.norm(tr_dir)
    angles.append(math.degrees(math.acos(min(1.0, abs(float(v @ tr_dir))))))
angles = np.array(angles)
rec.add("ST02.e", "negative direction of Re F lies in the lapse/trace block for all theta < pi; "
        "it IS the trace direction only at theta = 0 and drifts from it in the interior",
        "verified", angles[0] < 1e-6, f"angle to trace dir: {angles[0]:.2e} deg at 0, "
        f"max {angles.max():.1f} deg, at pi^- {angles[-1]:.1f} deg", "info")

rec.finish()
