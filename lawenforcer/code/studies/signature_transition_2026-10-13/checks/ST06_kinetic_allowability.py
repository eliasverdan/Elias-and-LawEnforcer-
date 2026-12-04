"""ST06 - Work-plan item 4 (first part): does the contour survive the derivative factor?

The brief's Results 2-5 use the weighted fibre form F = sqrt(g) G alone.  The gauge-fixed graviton
action that the fibre form comes from carries a momentum factor:
    S_E = 1/2 sum_k  c(k) F(h(k), h(-k)),   c(k) = g^{ab} k_a k_b = e^{-i theta} k0^2 + |k|^2,
(de Donder gauge; checked symbolically in (a)).  For real k, c(k) sweeps the phases [-theta, 0], so
the Gaussian converges on a contour Gamma iff  Re F|Gamma > 0  AND  Re(e^{-i theta} F|Gamma) > 0.
Checks:
 (a) Fierz-Pauli + de Donder gauge fixing = -1/2 c(k) G_g(h,h) for complex symmetric g (holomorphic);
     gauge invariance of the Fierz-Pauli symbol under h -> h + k (.) xi;
 (b) the item-(3) pencil contour violates the second condition for theta > pi/3 (on V-: cos(3 theta/2));
     explicit violating (k, h) at theta = 2;
 (c) the tetrad-real contour (frame components real, conformal x i) satisfies both for all theta < pi;
     it sits at the CENTRE of the per-line window (theta - pi/2, pi/2) of allowed F-phases;
 (d) the full-kinetic window shrinks to F-phase pi/2 at theta -> pi: the convergent contour's
     Lorentzian end is V+ (+) i V- (F/i positive, (10,0)), NOT the geometric slice;
 (e) KO bookkeeping: contour (10,0) -> KO 6 at both ends; geometry KO 0 (Euclid), KO 6 (Lorentz);
     for spacetime dimension n the Lorentzian agreement holds iff n = 0 mod 4 (n = 4 is special);
 (f) the a4 Weyl^2 term (symbol c(k)^2 on spin-2 modes): no local contour exists for theta >= pi/2
     (linearised Weyl^2 checked symbolically on the mode h12);
 (g) the spectral trace with the heat-kernel cutoff, Tr exp(-t D^2) on a flat complex torus, converges
     only for theta < pi/2 (where it matches the continued a0 term); it diverges for theta > pi/2.
"""
import math

import numpy as np
import sympy as sp

from st_common import (Recorder, banner, F_on, pencil_slice, frame_slice, geometric_slice, g_theta,
                       gram, sqrt_det_g, is_pos_def, inertia, V_PLUS, V_MINUS, G_form)

banner("ST06  item 4: the derivative factor and the convergent contour")
rec = Recorder("ST06_kinetic_allowability")
rng = np.random.default_rng(7)

# ---------------------------------------------------------------- (a) symbol identities


def fp_symbol(g, k, h1, h2):
    """Symmetric bilinear Fierz-Pauli symbol B(h1, h2) for one plane wave (covariant components)."""
    gi = np.linalg.inv(g)
    k2 = k @ gi @ k
    hh = np.trace(gi @ h1 @ gi @ h2)
    kh1 = h1 @ gi @ k
    kh2 = h2 @ gi @ k
    t1, t2 = np.trace(gi @ h1), np.trace(gi @ h2)
    kkh1 = k @ gi @ h1 @ gi @ k
    kkh2 = k @ gi @ h2 @ gi @ k
    return (-0.5 * k2 * hh + kh1 @ gi @ kh2 - 0.5 * (kkh1 * t2 + kkh2 * t1) + 0.5 * k2 * t1 * t2)


def gf_symbol(g, k, h1, h2):
    gi = np.linalg.inv(g)
    v1 = h1 @ gi @ k - 0.5 * k * np.trace(gi @ h1)
    v2 = h2 @ gi @ k - 0.5 * k * np.trace(gi @ h2)
    return -(v1 @ gi @ v2)


def rand_csym(n=4):
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return a + a.T


dev_dd, dev_gauge = 0.0, 0.0
for _ in range(200):
    g = rand_csym() + 6 * np.eye(4)
    k = rng.normal(size=4) + 1j * rng.normal(size=4)
    h1, h2 = rand_csym(), rand_csym()
    lhs = fp_symbol(g, k, h1, h2) + gf_symbol(g, k, h1, h2)
    rhs = -0.5 * (k @ np.linalg.inv(g) @ k) * G_form(g, h1, h2)
    dev_dd = max(dev_dd, abs(lhs - rhs) / max(1, abs(rhs)))
    xi = rng.normal(size=4) + 1j * rng.normal(size=4)
    kxi = np.outer(k, xi) + np.outer(xi, k)
    dev_gauge = max(dev_gauge, abs(fp_symbol(g, k, kxi, h1)) / max(1, abs(fp_symbol(g, k, h1, h1))))
rec.add("ST06.a1", "Fierz-Pauli + de Donder = -1/2 (g^ab k_a k_b) G_g(h,h) for random complex g, k, h",
        "proved", dev_dd < 1e-12, f"max rel dev {dev_dd:.1e}",
        "1e-12; polynomial identity at 200 random complex points (Schwartz-Zippel)")
rec.add("ST06.a2", "Fierz-Pauli symbol is gauge invariant: B(k (.) xi, h) = 0 (complex g, k)", "proved",
        dev_gauge < 1e-11, f"max rel {dev_gauge:.1e}", "1e-11 (round-off on O(10^2) entries); Schwartz-Zippel")

# ---------------------------------------------------------------- (b), (c) allowability with c(k)


def kinetic_ok(F, theta):
    a, _ = is_pos_def(F.real, 1e-13)
    b, _ = is_pos_def((np.exp(-1j * theta) * F).real, 1e-13)
    return a and b


ths = np.linspace(0, math.pi - 1e-6, 1801)
pen = np.array([kinetic_ok(F_on(pencil_slice(t), t), t) for t in ths])
first_fail = ths[np.argmin(pen)] if not pen.all() else None
rec.add("ST06.b1", "pencil (item-(3)) contour: full-kinetic allowability fails exactly for theta > pi/3",
        "proved", first_fail is not None and abs(first_fail - math.pi / 3) < 2e-3 and not pen[ths > math.pi / 3 + 2e-3].any(),
        f"first failure at theta = {first_fail:.4f} (pi/3 = {math.pi / 3:.4f}); "
        f"analytic: Re(e^(-i t)F) on V- = cos(3t/2)", "grid 1.7e-3")

# explicit violating mode at theta = 2: a shift mode with timelike momentum
t = 2.0
F = F_on(pencil_slice(t), t)
v = np.zeros(10)
v[5] = 1.0                                   # h01 (coordinate-real shift)
k0, k3 = 1.0, 0.05
c = np.exp(-1j * t) * k0 ** 2 + k3 ** 2
val = (c * (v @ F @ v)).real
rec.add("ST06.b2", "explicit divergence at theta = 2 on the pencil contour: shift h01, k = (1,0,0,0.05) "
        "gives Re[c(k) F(h,h)] < 0", "verified", val < 0, f"Re = {val:.4f}", "< 0")
v = np.zeros(10)
v[9] = 1.0                                   # the rotated conformal line (trace sector, not near-pure-gauge)
val3 = (c * (v @ F @ v)).real
rec.add("ST06.b3", "the pencil also diverges in the trace (conformal) sector, not only in the near-pure-gauge "
        "shift direction: conformal line, k = (1,0,0,0.05), theta = 2", "verified", val3 < 0,
        f"Re = {val3:.4f}", "< 0")

frm = np.array([kinetic_ok(F_on(frame_slice(t), t), t) for t in ths])
rec.add("ST06.c1", "tetrad-real contour (+ GHP i on the conformal line): convergent with the momentum factor "
        "for every theta in [0, pi), in Feynman-de Donder gauge (see h1 for other gauges)", "proved", bool(frm.all()), f"{int(frm.sum())}/{len(ths)} grid points",
        "Re(e^{i psi} F) > 0 for psi in {0, -theta}")
# random sampling of k for both contours as a direct check
viol = {"pencil": 0, "frame": 0}
for t in [0.5, 1.2, 2.0, 2.8]:
    for name, sl in (("pencil", pencil_slice(t)), ("frame", frame_slice(t))):
        F = F_on(sl, t)
        for _ in range(400):
            kk = rng.normal(size=4)
            c = np.exp(-1j * t) * kk[0] ** 2 + kk[1:] @ kk[1:]
            x = rng.normal(size=10)
            viol[name] += int((c * (x @ F @ x)).real <= 0)
rec.add("ST06.c2", "random (k, h) sampling at theta in {0.5,1.2,2.0,2.8}: frame contour never "
        "violates; pencil contour does (for theta > pi/3)", "verified",
        viol["frame"] == 0 and viol["pencil"] > 0, str(viol), "1600 samples each")

# window centre: per line, allowed F-phase interval is (theta - pi/2, pi/2); frame phase = theta/2
cen_dev = 0.0
for t in np.linspace(0, math.pi - 1e-3, 100):
    F = F_on(frame_slice(t), t)
    ph = np.angle(np.diag(F))
    cen_dev = max(cen_dev, float(np.max(np.abs(ph - t / 2))))
    assert np.allclose(F, np.diag(np.diag(F)), atol=1e-12)
rec.add("ST06.c3", "every frame-contour line has F-phase theta/2 = centre of the window (theta - pi/2, pi/2): "
        "the tetrad contour is central (Feynman-de Donder gauge; its whole O(F,C)-orbit is equally central)", "proved",
        cen_dev < 1e-12, f"max |phase - theta/2| = {cen_dev:.1e}", "1e-12")

# ---------------------------------------------------------------- (d) Lorentzian end of the contour
fpi = frame_slice(math.pi)
kinds = []
for a, b in enumerate(fpi):
    re, im = np.max(np.abs(b.real)), np.max(np.abs(b.imag))
    kinds.append("real" if im < 1e-12 else ("imag" if re < 1e-12 else "mixed"))
want = ["real" if a in V_PLUS else "imag" for a in range(10)]
Fpi = F_on(fpi, math.pi)
rec.add("ST06.d", "theta = pi: the tetrad contour is V+ (real) (+) i V- (shifts and conformal "
        "imaginary), F/i = +1 (10,0): the Feynman-gauge contour, not the geometric slice", "proved",
        kinds == want and np.allclose(Fpi / 1j, np.eye(10), atol=1e-12), str(kinds), "1e-12")
# ---------------------------------------------------------------- (d2) what a limit slice can be
# Theorem (referee 13 Oct, sec. 1.3): if Gamma(theta) converges (Re F > 0, Re(e^{-i th}F) > 0) and
# Gamma(theta_j) -> Gamma_pi in the Grassmannian, then on Gamma_pi: Re F = 0 and F/i >= 0 (semidefinite).
# Checked on concrete families, with F evaluated in an ORTHONORMAL real basis of each plane.
SYM = []
for i_ in range(4):
    for j_ in range(i_, 4):
        m_ = np.zeros((4, 4), dtype=complex)
        m_[i_, j_] = m_[j_, i_] = 1.0
        SYM.append(m_)


def coords(mat):
    """coordinates of a complex symmetric 4x4 matrix in the basis SYM (10 complex numbers)."""
    return np.array([mat[i_, j_] for i_ in range(4) for j_ in range(i_, 4)])


def plane_F(basis, theta):
    """orthonormalise the real 10-plane spanned by `basis` inside C^10 = R^20 and return F on it."""
    Z = np.array([coords(b) for b in basis]).T            # 10 x 10 complex, columns = vectors
    R20 = np.vstack([Z.real, Z.imag])
    Q, _ = np.linalg.qr(R20)
    Zq = Q[:10] + 1j * Q[10:]
    Gc = gram(g_theta(theta), SYM, weight=sqrt_det_g(theta))
    return Zq.T @ Gc @ Zq, Q


def rotate(basis, s_, i1, i2):
    """complex orthogonal rotation exp(i s X), X = E_{i1 i2} - E_{i2 i1}, applied to a basis whose Gram
    is proportional to the identity (tetrad contour): the Gram is unchanged."""
    X = np.zeros((10, 10))
    X[i1, i2], X[i2, i1] = 1.0, -1.0
    w, V = np.linalg.eig(1j * s_ * X)
    R = (V @ np.diag(np.exp(w)) @ np.linalg.inv(V))
    return [sum(R[b_, a_] * basis[b_] for b_ in range(10)) for a_ in range(10)]


def family_end(make, th_end=math.pi - 1e-7):
    Fq, Q = plane_F(make(th_end), th_end)
    re_norm = float(np.max(np.abs(Fq.real)))
    w = np.linalg.eigvalsh(0.5 * (Fq.imag + Fq.imag.T))
    return re_norm, float(w.min()), Q


fams = {
    "tetrad": lambda t: frame_slice(t),
    "tetrad, rotated h12-h01 (s = 0.7)": lambda t: rotate(frame_slice(t), 0.7, 0, 5),
    "tetrad, SO(3)-covariant ell-conformal boost (s = 1)": lambda t: rotate(frame_slice(t), 1.0, 8, 9),
}
ends, okd2 = {}, True
for name, mk in fams.items():
    # convergence along the family (orthonormal basis, so a genuine plane test)
    for t in (0.5, 1.5, 2.5, 3.0):
        Fq, _ = plane_F(mk(t), t)
        okd2 &= kinetic_ok(Fq, t)
    re_n, wmin, Q = family_end(mk)
    ends[name] = (re_n, wmin, Q)
    okd2 &= re_n < 1e-5 and wmin > -1e-6
# planes differ: principal-angle distance between end planes
dist = {}
names = list(ends)
for a_ in range(len(names)):
    for b_ in range(a_ + 1, len(names)):
        Qa, Qb = ends[names[a_]][2], ends[names[b_]][2]
        sv = np.linalg.svd(Qa.T @ Qb, compute_uv=False)
        dist[f"{a_}-{b_}"] = round(float(np.sqrt(max(0.0, len(sv) - np.sum(sv ** 2)))), 3)
rec.add("ST06.d2", "every convergent family tested ends on a plane with Re F = 0 and F/i >= 0; the end plane "
        "is NOT unique (complex-orthogonal rotations and the SO(3)-covariant ell-conformal boost converge and "
        "end elsewhere)", "verified", okd2 and min(dist.values()) > 0.05,
        "; ".join(f"{n}: |Re F| {e[0]:.1e}, min eig F/i {e[1]:.3f}" for n, e in ends.items())
        + f"; Grassmann distances {dist}", "1e-5")
# degenerate limit: rotation parameter s(theta) = -ln(pi - theta) -> infinity
degen = []
okdeg = True
for t in (3.0, 3.1, 3.14, 3.1415):
    Fq, _ = plane_F(rotate(frame_slice(t), -math.log(math.pi - t), 0, 5), t)
    degen.append(float(np.linalg.eigvalsh(0.5 * (Fq.imag + Fq.imag.T)).min()))
    if t <= 3.1:
        okdeg &= kinetic_ok(Fq, t)
rec.add("ST06.d3", "limits can be degenerate: a convergent family with s(theta) = -ln(pi - theta) has smallest "
        "eigenvalue of F/i -> 0 on its planes, so 'positive definite' is not forced (only semidefinite)",
        "verified", degen[-1] < 1e-3 * degen[0] and degen[-1] >= -1e-9 and okdeg,
        f"min eig F/i at theta = 3.0, 3.1, 3.14, 3.1415: {[f'{d:.2e}' for d in degen]}", "decreasing to 0")
# the geometric slice is never a limit: F/i on Sym^2(R^4) at theta = pi has inertia (6,4)
Fg, _ = plane_F(geometric_slice(), math.pi)
rec.add("ST06.d4", "the geometric Lorentzian slice is never a limit of convergent families: on it F/i has inertia "
        "(6,4), not >= 0", "proved", inertia(Fg.imag)[:2] == (6, 4) and np.max(np.abs(Fg.real)) < 1e-12,
        f"inertia of F/i: {inertia(Fg.imag)}", "exact")

# ---------------------------------------------------------------- (e) KO bookkeeping, dimension n


def ko(p, q):
    return (q - p) % 8


rows = []
agree_n = []
for n in range(3, 13):          # n = 2 excluded: G_{-1/2} is degenerate (conformal mode null)
    N = n * (n + 1) // 2
    # Lorentzian fibre inertia (numerical for n <= 6, formula otherwise)
    if n <= 6:
        gL = np.diag([-1.0] + [1.0] * (n - 1)).astype(complex)
        basis = []
        for i in range(n):
            for j in range(i, n):
                m = np.zeros((n, n), dtype=complex)
                m[i, j] = m[j, i] = 1.0
                basis.append(m)
        Gm = np.array([[G_form(gL, a, b) for b in basis] for a in basis]).real
        pL, qL, _ = inertia(Gm)
        assert (pL, qL) == (N - n, n)
    agree = ko(N - n, n) == ko(N, 0)
    rows.append(f"n={n}: geo-L {ko(N - n, n)}, contour {ko(N, 0)}, geo-E {ko(N - 1, 1)}")
    if agree:
        agree_n.append(n)
rec.add("ST06.e1", "n = 4: contour (10,0) KO 6 at both ends; geometry KO 0 (Euclid) -> KO 6 (Lorentz): "
        "the KO classes agree only at the Lorentzian end", "proved",
        ko(10, 0) == 6 and ko(9, 1) == 0 and ko(6, 4) == 6, "(10,0):6 (9,1):0 (6,4):6", "exact")
rec.add("ST06.e2", "general n (n >= 3; fibre inertia (N-n, n), N = n(n+1)/2, checked numerically 3 <= n <= 6): "
        "Lorentzian geometry and the positive contour agree on KO iff n = 0 mod 4; the Euclidean "
        "geometry never agrees", "proved", agree_n == [4, 8, 12],
        f"agree for n in {agree_n}; " + "; ".join(rows[:4]) + " ...", "exact mod 8")

# ---------------------------------------------------------------- (f) Weyl^2: symbolic + obstruction
th_s, K0, K3, a = sp.symbols("theta k0 k3 a", real=True)
gs = sp.diag(sp.exp(sp.I * th_s), 1, 1, 1)
gsi = gs.inv()
kv = [K0, 0, 0, K3]
hmode = sp.zeros(4, 4)
hmode[1, 2] = hmode[2, 1] = a


def riem_lin(h):
    """linearised Riemann R_{mnrs} for h e^{ik.x} (second derivatives -> -k k)."""
    R = {}
    for m in range(4):
        for n_ in range(4):
            for r in range(4):
                for s_ in range(4):
                    R[(m, n_, r, s_)] = -sp.Rational(1, 2) * (kv[n_] * kv[r] * h[m, s_] + kv[m] * kv[s_] * h[n_, r]
                                                         - kv[m] * kv[r] * h[n_, s_] - kv[n_] * kv[s_] * h[m, r])
    return R


R = riem_lin(hmode)
Ric = sp.zeros(4, 4)
for m in range(4):
    for s_ in range(4):
        Ric[m, s_] = sp.expand(sum(gsi[n_, r] * R[(n_, m, r, s_)] for n_ in range(4) for r in range(4)))
Rs = sp.expand(sum(gsi[m, s_] * Ric[m, s_] for m in range(4) for s_ in range(4)))
C = {}
for (m, n_, r, s_), val in R.items():
    C[(m, n_, r, s_)] = (val - sp.Rational(1, 2) * (gs[m, r] * Ric[n_, s_] - gs[m, s_] * Ric[n_, r]
                                                   - gs[n_, r] * Ric[m, s_] + gs[n_, s_] * Ric[m, r])
                         + Rs / 6 * (gs[m, r] * gs[n_, s_] - gs[m, s_] * gs[n_, r]))
# C^2 with all indices raised (g is diagonal)
dg = [gsi[i, i] for i in range(4)]
C2 = sp.expand(sum(C[idx] ** 2 * dg[idx[0]] * dg[idx[1]] * dg[idx[2]] * dg[idx[3]] for idx in C))
ck = sp.exp(-sp.I * th_s) * K0 ** 2 + K3 ** 2
ratio = sp.simplify(C2 / (ck ** 2 * a ** 2))
num_ratio = complex(ratio.subs({th_s: 0.7, K0: 0.3, K3: 1.1, a: 1.0}))
rec.add("ST06.f1", "linearised Weyl^2 on the spin-2 mode h12, k in the (0,3) plane, complex g_theta: "
        "C_abcd C^abcd = const * c(k)^2 * h12^2 (constant independent of theta, k)", "proved",
        sp.simplify(sp.diff(ratio, th_s)) == 0 and sp.simplify(sp.diff(ratio, K0)) == 0,
        f"C^2 / (c(k)^2 a^2) = {ratio}", "exact")

# obstruction: for theta >= pi/2 pick k1 with c(k1) = -i sin(theta) k0^2 (c^2 < 0) and k2 = (0,0,0,1)
obstr = []
for t in [1.4, math.pi / 2, 1.9, 2.6, 3.1]:
    if math.cos(t) <= 1e-12:
        k3sq = -math.cos(t)
        c1 = np.exp(-1j * t) + k3sq
        c2 = 1.0
        obstr.append((round(t, 3), round(float((c1 ** 2).real), 4), c2 ** 2,
                      bool(abs((c1 ** 2).imag) < 1e-12 and (c1 ** 2).real < 0)))
    else:
        obstr.append((round(t, 3), "c(k)^2 sector", "< pi wide", None))
ok_f = all(o[3] for o in obstr if o[3] is not None)
rec.add("ST06.f2", "theta >= pi/2: c(k1)^2 < 0 and c(k2)^2 > 0 on the SAME spin-2 polarisation h12, so "
        "no local contour makes the Weyl^2 Gaussian converge (Re[c^2 F] cannot have one sign)", "proved",
        ok_f, str(obstr), "exact")
# theta < pi/2: a common contour exists for EH + Weyl^2: F-phase theta (needs (2 theta - pi/2, pi/2))
okw = True
for t in np.linspace(0, math.pi / 2 - 1e-3, 100):
    phase = t
    okw &= (2 * t - math.pi / 2 < phase < math.pi / 2) and (t - math.pi / 2 < phase < math.pi / 2)
rec.add("ST06.f3", "theta < pi/2: a common local contour for the EH (c) and Weyl^2 (c^2) symbols exists "
        "(all F-phases = theta)", "proved", okw, "windows (2t - pi/2, pi/2) and (t - pi/2, pi/2) overlap",
        "analytic")

# ---------------------------------------------------------------- (g) heat trace on a complex torus


def heat_trace(theta, tt, Lbox=2 * math.pi, nmax=60):
    n = np.arange(-nmax, nmax + 1)
    q = (2 * math.pi / Lbox) * n
    s0 = np.sum(np.exp(-tt * np.exp(-1j * theta) * q ** 2))
    s1 = np.sum(np.exp(-tt * q ** 2))
    return s0 * s1 ** 3


def a0_term(theta, tt, Lbox=2 * math.pi):
    return Lbox ** 4 * sqrt_det_g(theta) / (4 * math.pi * tt) ** 2


tt = 0.02
cmp_ok = True
for th in [0.0, 0.5, 1.0, 1.4]:
    ht = heat_trace(th, tt)
    cmp_ok &= abs(ht / a0_term(th, tt) - 1) < 1e-6
grow = [abs(heat_trace(2.0, tt, nmax=m)) for m in (10, 20, 40)]
slope = (math.log(grow[2]) - math.log(grow[1])) / (40 ** 2 - 20 ** 2)      # q_n = n for L = 2 pi
slope_pred = tt * abs(math.cos(2.0))
rec.add("ST06.g1", "theta < pi/2: Tr exp(-t D^2) on the flat complex torus equals the continued a0 term "
        "sqrt(det g) V / (4 pi t)^2 (t = 0.02, rel 1e-6)", "verified", cmp_ok, "theta in {0, .5, 1, 1.4}", "1e-6")
rec.add("ST06.g2", "theta > pi/2: the lattice sum diverges (terms grow like exp(t |cos theta| q^2)): the "
        "heat-kernel spectral action is not defined AS A TRACE on the second half of the KSW path (its "
        "analytic continuation in theta exists)", "proved",
        abs(slope / slope_pred - 1) < 0.15 and math.cos(2.0) < 0,
        f"|partial sums| nmax 10/20/40: {grow[0]:.2e} / {grow[1]:.2e} / {grow[2]:.2e}; ln-growth per q^2 "
        f"{slope:.5f} vs t|cos theta| = {slope_pred:.5f}", "15% (Gaussian prefactor corrections)")

# ---------------------------------------------------------------- (h) gauge dependence (referee M2)
# General covariant gauge: S_E(k; h) = -sqrt(g) [ FP(h,h) + (1/alpha) GF_beta(h,h) ],
# GF_beta = -(v.v), v = h g^-1 k - beta k tr(g^-1 h); (alpha, beta) = (1, 1/2) is Feynman-de Donder.
rng_h = np.random.default_rng(11)
KS = rng_h.normal(size=(300, 4))
KS /= np.linalg.norm(KS, axis=1)[:, None]


def worst_eig(basis, theta, alpha, beta):
    g = g_theta(theta)
    gi = np.linalg.inv(g)
    B = np.array(basis)                                   # (10, 4, 4)
    hh = np.einsum("ij,ajk,kl,bli->ab", gi, B, gi, B)
    tr = np.einsum("ij,aji->a", gi, B)
    gk = KS @ gi.T                                        # (m, 4): g^-1 k
    k2 = np.einsum("mi,mi->m", KS, gk)
    w = np.einsum("aij,mj->mai", B, gk)                   # (m, 10, 4): h g^-1 k
    W = np.einsum("mai,ij,mbj->mab", w, gi, w)
    kkh = np.einsum("mi,aij,mj->ma", gk, B, gk)
    fp = (-0.5 * k2[:, None, None] * hh[None] + W
          - 0.5 * (kkh[:, :, None] * tr[None, None, :] + kkh[:, None, :] * tr[None, :, None])
          + 0.5 * k2[:, None, None] * tr[None, :, None] * tr[None, None, :])
    gf = -(W - beta * (kkh[:, :, None] * tr[None, None, :] + kkh[:, None, :] * tr[None, :, None])
           + beta ** 2 * k2[:, None, None] * tr[None, :, None] * tr[None, None, :])
    M = -sqrt_det_g(theta) * (fp + gf / alpha)
    Mr = 0.5 * (M.real + np.transpose(M.real, (0, 2, 1)))
    return float(np.min(np.linalg.eigvalsh(Mr)[:, 0]))


gauges = [(a_, b_) for a_ in (0.25, 0.5, 1.0, 2.0, 4.0) for b_ in (0.0, 0.25, 0.5, 0.75, 1.0)]
phases = (0.0, -0.5, 0.5, -1.0)                           # gauge-parameter phase, in units of theta
dd = worst_eig(frame_slice(2.0), 2.0, 1.0, 0.5)
tet_other = {}
for (a_, b_) in [(0.5, 0.5), (2.0, 0.5), (1.0, 0.0), (1.0, 1.0)]:
    tet_other[(a_, b_)] = worst_eig(frame_slice(2.0), 2.0, a_, b_)
rec.add("ST06.h1", "gauge dependence: the tetrad contour converges at theta = 2 in Feynman-de Donder gauge "
        "(alpha, beta) = (1, 1/2) but NOT in nearby covariant gauges", "verified",
        dd > 0 and all(v_ < 0 for v_ in tet_other.values()),
        f"worst Re-eig: de Donder {dd:+.3f}; " + ", ".join(f"{k_}: {v_:+.3f}" for k_, v_ in tet_other.items()),
        "300 momentum directions")
best = {}
for t in (1.3, 2.0, 2.8):
    b_best = -1e9
    for (a_, b_) in gauges:
        for ph in phases:
            b_best = max(b_best, worst_eig(pencil_slice(t), t, a_ * np.exp(1j * ph * t), b_))
    best[t] = b_best
rec.add("ST06.h2", "the pencil's divergence is gauge-robust: no covariant gauge in the scan (25 real (alpha, beta) "
        "x 4 phases of alpha) makes it converge at theta = 1.3, 2.0, 2.8", "verified",
        all(v_ < 0 for v_ in best.values()),
        "best worst-eig over the scan: " + ", ".join(f"theta={k_}: {v_:+.3f}" for k_, v_ in best.items()),
        "300 momentum directions")
rec.finish()
