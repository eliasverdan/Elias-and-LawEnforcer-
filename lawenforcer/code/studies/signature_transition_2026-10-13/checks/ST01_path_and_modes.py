"""ST01 - Result 1: transition by rotation, not degeneration.

Claims checked (brief, Result 1):
 (a) g_theta = diag(e^{i theta},1,1,1) is Euclidean at 0, Lorentzian at pi, |det g| = 1 on
     the whole path (det g = 0 never touched);
 (b) it is KSW-allowable for theta < pi: sum |arg lambda_i| = theta < pi; the endpoint pi is
     on the boundary;
 (c) fibre mode structure on the coordinate-real slice: 5 static modes with coefficient 1,
     3 shifts with coefficient e^{-i theta} (2 e^{-i theta} for the unnormalised E0i+Ei0),
     and a 2D lapse/trace block;
 (d) endpoint signatures of G on the real slice: (9,1) at theta = 0, (6,4) at theta = pi.
Exact parts are done with sympy; the rest numerically.
"""
import math

import numpy as np
import sympy as sp

from st_common import (Recorder, banner, g_theta, gram, geometric_slice, inertia,
                       static_modes, shift_modes, G_form)

banner("ST01  Result 1: the KSW path and the fibre mode structure")
rec = Recorder("ST01_path_and_modes")

# (a) |det g| = 1, det never zero
th = np.linspace(0, math.pi, 2001)
dets = np.array([np.linalg.det(g_theta(t)) for t in th])
rec.add("ST01.a", "|det g_theta| = 1 on [0, pi] (det g = 0 never touched)", "proved",
        np.max(np.abs(np.abs(dets) - 1)) < 1e-14,
        f"max ||det|-1| = {np.max(np.abs(np.abs(dets) - 1)):.1e}", "1e-14")

# (b) KSW allowability of the base path: sum |arg lambda| = theta
sums = np.array([np.sum(np.abs(np.angle(np.diag(g_theta(t))))) for t in th])
rec.add("ST01.b", "sum_i |arg lambda_i(g_theta)| = theta (< pi for theta < pi; = pi at the "
        "Lorentzian end, on the KSW boundary)", "proved",
        np.max(np.abs(sums - th)) < 1e-12, f"max dev {np.max(np.abs(sums - th)):.1e}", "1e-12")

# (c) exact mode coefficients with sympy
t = sp.symbols("theta", real=True)
g = sp.diag(sp.exp(sp.I * t), 1, 1, 1)
gi = g.inv()


def Gs(h, k):
    return sp.simplify((gi * h * gi * k).trace() - sp.Rational(1, 2) * (gi * h).trace() * (gi * k).trace())


def E(i, j):
    m = sp.zeros(4, 4)
    m[i, j] = 1
    m[j, i] = 1
    return m


static_ok = all(sp.simplify(Gs(E(i, j), E(i, j)) - 2) == 0 for (i, j) in [(1, 2), (1, 3), (2, 3)])
d1 = sp.diag(0, 1, -1, 0)
d2 = sp.diag(0, 1, 1, -2)
static_ok &= sp.simplify(Gs(d1, d1) - 2) == 0 and sp.simplify(Gs(d2, d2) - 6) == 0
shift_vals = [sp.simplify(Gs(E(0, i), E(0, i))) for i in (1, 2, 3)]
shift_ok = all(sp.simplify(v - 2 * sp.exp(-sp.I * t)) == 0 for v in shift_vals)
rec.add("ST01.c1", "static modes (3 spatial off-diagonal, 2 traceless diagonal) have G = |h|^2 "
        "(coefficient 1 when normalised), theta-independent", "proved", static_ok,
        "G(E12+E21) = 2, G(d1)=2 (|d1|^2=2), G(d2)=6 (|d2|^2=6)", "exact")
rec.add("ST01.c2", "shifts E0i+Ei0 have G = 2 e^{-i theta}", "proved", shift_ok,
        str(shift_vals[0]), "exact")

# 2D block (E00, s), s = spatial trace
E00 = sp.diag(1, 0, 0, 0)
s = sp.diag(0, 1, 1, 1)
blk = sp.Matrix([[Gs(E00, E00), Gs(E00, s)], [Gs(s, E00), Gs(s, s)]])
blk_expected = sp.Matrix([[sp.exp(-2 * sp.I * t) / 2, -sp.Rational(3, 2) * sp.exp(-sp.I * t)],
                          [-sp.Rational(3, 2) * sp.exp(-sp.I * t), -sp.Rational(3, 2)]])
rec.add("ST01.c3", "lapse/trace block in (E00, s): [[e^{-2it}/2, -3e^{-it}/2],[-3e^{-it}/2, -3/2]], "
        "det = -3 e^{-2 i theta}", "proved",
        sp.simplify(blk - blk_expected) == sp.zeros(2, 2) and
        sp.simplify(blk.det() + 3 * sp.exp(-2 * sp.I * t)) == 0, str(sp.simplify(blk.det())), "exact")

# cross terms vanish between the three blocks
basis_sym = [E(1, 2), E(1, 3), E(2, 3), d1, d2, E(0, 1), E(0, 2), E(0, 3), E00, s]
offblock = []
groups = [range(0, 5), range(5, 8), range(8, 10)]
for a in range(10):
    for b in range(10):
        ga = [k for k, gr in enumerate(groups) if a in gr][0]
        gb = [k for k, gr in enumerate(groups) if b in gr][0]
        if ga != gb:
            offblock.append(sp.simplify(Gs(basis_sym[a], basis_sym[b])))
rec.add("ST01.c4", "G is block diagonal: static (5) + shifts (3) + lapse/trace (2), all theta",
        "proved", all(v == 0 for v in offblock), f"{len(offblock)} cross terms all 0", "exact")
# static modes mutually orthogonal and shifts too
inner = [sp.simplify(Gs(basis_sym[a], basis_sym[b])) for a in range(5) for b in range(5) if a != b]
inner += [sp.simplify(Gs(basis_sym[a], basis_sym[b])) for a in range(5, 8) for b in range(5, 8) if a != b]
rec.add("ST01.c5", "static and shift modes are mutually G-orthogonal", "proved",
        all(v == 0 for v in inner), f"{len(inner)} terms", "exact")

# (d) endpoint signatures on the real slice
G0 = gram(g_theta(0.0), geometric_slice())
Gpi = gram(g_theta(math.pi), geometric_slice())
i0 = inertia(G0.real)
ipi = inertia(Gpi.real)
rec.add("ST01.d1", "theta = 0: G on Sym^2(R^4) has signature (9,1)", "verified",
        i0[:2] == (9, 1) and np.max(np.abs(G0.imag)) < 1e-14, f"{i0}", "imag < 1e-14")
rec.add("ST01.d2", "theta = pi: G on Sym^2(R^4) has signature (6,4)", "verified",
        ipi[:2] == (6, 4) and np.max(np.abs(Gpi.imag)) < 1e-14, f"{ipi}", "imag < 1e-14")

# control: the record's table (monolith prop:gauge-signature): (2,2) base gives (5,5)
g22 = np.diag([-1.0, -1.0, 1.0, 1.0]).astype(complex)
i22 = inertia(gram(g22, geometric_slice()).real)
rec.add("ST01.ctrl", "control: split (2,2) base gives (5,5) (record, script 268)", "verified",
        i22[:2] == (5, 5), f"{i22}", "exact counts")

rec.finish()
