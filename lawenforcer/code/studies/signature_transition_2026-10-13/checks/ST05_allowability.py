"""ST05 - Result 5 and work-plan item 2: convergent contours, windows, uniqueness.

Fibre level only (the weighted fibre form F; no derivative factor -- see ST06 for that).
Claims checked (brief, Result 5):
 (a) in the SO(3)-covariant phase-line ansatz each line's rotation angle is confined to an open
     window of width pi/2 (so the convergent set of the ansatz is a product of intervals: contractible);
 (b) at theta = 0 the conformal window is (pi/4, 3pi/4): convergence alone forces the GHP class, and
     item (3) (chi = pi/2) is its centre;
 (c) item (3) + the two-phase (6,4) pencil condition select the Result-3 contour within the ansatz.
Item 2 (beyond the ansatz):
 (d) every convergent real 10-plane is a graph Gamma_Y = (1 + iY) Gamma_0 over a slice Gamma_0 on which
     F is real positive, and Re(F|Gamma_Y) > 0  <=>  ||Y||_op < 1: the convergent set is an open
     convex ball (contractible) -- no ansatz needed;
 (e) the Gaussian fibre integral is the same on every convergent slice (Cauchy), to 1e-10;
 (f) paths with the geometric Lorentzian endpoint form a convex (contractible) set;
 (g) fibre-level convergence does NOT select the Lorentzian-end real form: limits of convergent
     contours at theta -> pi realise F/i of every signature (p, 10-p);
 (h) the stabiliser is representative-dependent: 45 (real-positive slice), 21 (pencil), 0 (generic).
"""
import math

import numpy as np

from st_common import (Recorder, banner, F_on, pencil_slice, frame_slice, g_theta, gram, sqrt_det_g,
                       is_pos_def, inertia, real_stabiliser_dim, chi_item3, V_PLUS, V_MINUS,
                       conformal_mode, ell_mode, static_modes, shift_modes)

banner("ST05  Result 5 + item 2: convergent contours")
rec = Recorder("ST05_allowability")
rng = np.random.default_rng(20261013)

# ---------------------------------------------------------------- (a) windows in the ansatz


def line_window(theta, vec):
    """allowed rotation angles alpha in [0, pi) for the line e^{i alpha} R vec (fibre level)."""
    f0 = sqrt_det_g(theta) * gram(g_theta(theta), [vec])[0, 0]
    al = np.linspace(0, math.pi, 36001)[:-1]
    ok = np.cos(np.angle(f0) + 2 * al) > 0
    return al, ok


widths = []
for th in [0.0, 0.4, 1.2, 2.0, 2.9]:
    for vec in [static_modes()[0], shift_modes()[0], ell_mode(th), conformal_mode(th, 0.0)]:
        al, ok = line_window(th, vec)
        widths.append(ok.mean() * math.pi)
rec.add("ST05.a", "each SO(3) phase line has an open convergent window of width pi/2 (fibre level)",
        "proved", max(abs(w - math.pi / 2) for w in widths) < 1e-3,
        f"widths in [{min(widths):.5f}, {max(widths):.5f}] (pi/2 = {math.pi / 2:.5f})", "grid 5e-3 deg")

# (b) conformal window at theta = 0
al, ok = line_window(0.0, conformal_mode(0.0, 0.0))
lo, hi = al[ok].min(), al[ok].max()
rec.add("ST05.b", "theta = 0: conformal window (pi/4, 3pi/4); item (3) chi = pi/2 is its centre",
        "proved", abs(lo - math.pi / 4) < 1e-3 and abs(hi - 3 * math.pi / 4) < 1e-3,
        f"window ({lo:.4f}, {hi:.4f})", "1e-3")

# (b2) item-(3) chi stays inside the conformal window for theta < pi; centre only at 0
inside, offc = True, []
for th in np.linspace(0, math.pi - 1e-3, 300):
    al, ok = line_window(th, conformal_mode(th, 0.0))
    chi = chi_item3(th)
    j = int(round(chi / math.pi * 36000)) % 36000
    inside &= bool(ok[j])
    c = 0.5 * (al[ok].min() + al[ok].max())
    offc.append(abs(c - chi))
rec.add("ST05.b2", "chi(theta) = (pi - theta)/2 lies inside the window for all theta < pi (boundary at "
        "pi); it is the window centre only at theta = 0 (centre = pi/2 - theta/4)", "verified",
        inside and offc[0] < 1e-4 and max(offc) > 0.3,
        f"inside: {inside}; |centre - chi| from {offc[0]:.1e} to {max(offc):.3f}", "grid")

# (c) selection inside the ansatz: static & shifts geometric, two-phase (6,4) pencil + item (3)
th = 1.1
opts = {}
for name, (pl, pc) in {"ell+, conf-": (+1, -1), "ell-, conf+": (-1, +1),
                       "ell+, conf+": (+1, +1), "ell-, conf-": (-1, -1)}.items():
    mult = (5 + (pl > 0) + (pc > 0), 3 + (pl < 0) + (pc < 0))
    # angle that gives the conformal line phase pc*theta/2
    f0 = sqrt_det_g(th) * gram(g_theta(th), [conformal_mode(th, 0.0)])[0, 0]
    chi = ((pc * th / 2 - np.angle(f0)) / 2) % math.pi
    opts[name] = (mult, round(chi, 6))
sel = [k for k, (m, c) in opts.items() if m == (6, 4)]
item3 = [k for k in sel if k.endswith("conf-")]
rec.add("ST05.c", "with static/shifts geometric, the two-phase (6,4) pencil leaves two options "
        "(ell with static & conformal with shifts, or the swap); item (3) keeps exactly the first, "
        "chi = (pi - theta)/2", "proved",
        len(sel) == 2 and item3 == ["ell+, conf-"] and abs(opts["ell+, conf-"][1] - chi_item3(th)) < 1e-6,
        str(opts), "exact (chi printed to 1e-6)")

# ---------------------------------------------------------------- (d) beyond the ansatz


def positive_slice(theta):
    """Gamma_0: rotate the pencil contour's V+ by e^{-i theta/4}, V- by e^{+i theta/4} -> F = E = 1."""
    b = pencil_slice(theta)
    return [np.exp(-0.25j * theta) * b[a] if a in V_PLUS else np.exp(0.25j * theta) * b[a] for a in range(10)]


def graph_slice(theta, Y):
    b0 = positive_slice(theta)
    B = np.eye(10) + 1j * Y
    return [sum(B[c, a] * b0[c] for c in range(10)) for a in range(10)]


th = 1.7
F0 = F_on(positive_slice(th), th)
rec.add("ST05.d0", "Gamma_0 = e^{-i theta/4} V+ (+) e^{i theta/4} V- carries F = 1 (real positive)",
        "proved", np.max(np.abs(F0 - np.eye(10))) < 1e-13, f"|F - 1| = {np.max(np.abs(F0 - np.eye(10))):.1e}", "1e-13")

agree, n = 0, 0
for _ in range(1500):
    Y = rng.normal(size=(10, 10))
    Y *= rng.uniform(0.7, 1.3) / np.linalg.norm(Y, 2)
    FY = F_on(graph_slice(th, Y), th)
    pos, _ = is_pos_def(FY.real, tol=1e-12)
    nrm = np.linalg.norm(Y, 2)
    if abs(nrm - 1) > 1e-9:
        n += 1
        agree += (pos == (nrm < 1))
rec.add("ST05.d1", "Re(F|Gamma_Y) > 0 <=> ||Y||_op < 1 (Re F|Gamma_Y = 1 - Y^T Y): the convergent set is "
        "the open operator-norm unit ball, convex", "proved", agree == n,
        f"{agree}/{n} random Y near the boundary agree", "exact identity")

# transversality, tested WITHOUT building graphs: random real 10-planes spanned by z_a = x_a + i y_a in the
# complex coordinates of Gamma_0 (x, y independent Gaussian), kept when Re F > 0; the lemma predicts X
# invertible and ||Y X^-1|| < 1 for every kept plane.  Adversarial control: planes containing i*Gamma_0
# directions (a zero column in X) are never Re-positive.
b0 = positive_slice(th)


def span_slice(Z):
    return [sum(Z[c, a] * b0[c] for c in range(10)) for a in range(10)]


kept, worst, tried = 0, 0.0, 0
while kept < 300 and tried < 200000:
    tried += 1
    Xr = rng.normal(size=(10, 10))
    Yr_ = rng.normal(size=(10, 10)) * rng.uniform(0.05, 0.6)
    Fz = (Xr + 1j * Yr_).T @ (Xr + 1j * Yr_)            # F on the plane (F|Gamma_0 = 1)
    if is_pos_def(Fz.real, 1e-12)[0]:
        kept += 1
        worst = max(worst, float(np.linalg.norm(Yr_ @ np.linalg.inv(Xr), 2)))
adv_ok = True
for _ in range(200):
    Xr = rng.normal(size=(10, 10))
    Xr[:, rng.integers(10)] = 0.0                        # one direction purely in i*Gamma_0
    Yr_ = rng.normal(size=(10, 10))
    Fz = (Xr + 1j * Yr_).T @ (Xr + 1j * Yr_)
    adv_ok &= not is_pos_def(Fz.real, 1e-12)[0]
# one concrete check that the abstract Gram equals F on the actual slice
Zc = np.eye(10) + 0.3j * rng.normal(size=(10, 10)) / 10
same = np.max(np.abs(F_on(span_slice(Zc), th) - Zc.T @ Zc))
rec.add("ST05.d2", "transversality (non-circular test): 300 random Re-positive planes z = x + iy (x, y independent) "
        "all have X invertible and ||Y X^-1|| < 1; 200 planes meeting i Gamma_0 are never Re-positive", "proved",
        kept == 300 and worst < 1 and adv_ok and same < 1e-12,
        f"kept {kept}/{tried} sampled planes, max ||Y X^-1|| = {worst:.3f}; adversarial all excluded: {adv_ok}; "
        f"Gram check {same:.1e}", "exact lemma; sampling illustrates")

# (e) Gaussian integral independent of the convergent slice (holomorphic volume form)


def gauss_Z(theta, Y, steps=200):
    """Z = pi^5 det(1+iY) / sqrt(det F|Gamma_Y), branch continued along t Y, t in [0,1]."""
    prev = 1.0 + 0j
    for t in np.linspace(0, 1, steps + 1):
        d = np.linalg.det(F_on(graph_slice(theta, t * Y), theta))
        r = np.sqrt(d + 0j)
        if abs(r - prev) > abs(-r - prev):
            r = -r
        prev = r
    return math.pi ** 5 * np.linalg.det(np.eye(10) + 1j * Y) / prev


Zs = []
for _ in range(25):
    Y = rng.normal(size=(10, 10))
    Y *= rng.uniform(0.1, 0.97) / np.linalg.norm(Y, 2)
    Zs.append(gauss_Z(th, Y))
Zs = np.array(Zs)
leb = [math.pi ** 5 / np.sqrt(np.linalg.det(np.eye(10) + 1j * (0.5 * k_ / 3) * np.ones((10, 10)) / 10) ** 2 + 0j)
       for k_ in range(3)]
rec.add("ST05.e", "with the HOLOMORPHIC volume form dz_1..dz_10 restricted to the slice, the Gaussian is identical "
        "on 25 random convergent slices (an identity: det F|Gamma_Y = det(1+iY)^2); with Lebesgue measure in the "
        "graph coordinate it is pi^5/det(1+iY), not invariant", "proved",
        np.max(np.abs(Zs - math.pi ** 5)) / math.pi ** 5 < 1e-10 and len(set(np.round(leb, 6))) > 1,
        f"holomorphic: max rel dev {np.max(np.abs(Zs - math.pi ** 5)) / math.pi ** 5:.1e}; Lebesgue values vary: "
        f"{[f'{abs(x):.4f}' for x in leb]}", "1e-10")

# (f) convex combinations of two convergent contour paths with the geometric Lorentzian endpoint


def pencil_Y(theta):
    """graph coordinate of the pencil contour over Gamma_0: V+ rotated by e^{i theta/4}, V- by
    e^{-i theta/4}  ->  Y = tan(theta/4) on V+, -tan(theta/4) on V-."""
    d = np.array([math.tan(theta / 4) if a in V_PLUS else -math.tan(theta / 4) for a in range(10)])
    return np.diag(d)


okf = True
Q = np.linalg.qr(rng.normal(size=(10, 10)))[0]
for th in np.linspace(0.05, math.pi - 1e-4, 80):
    Y1 = pencil_Y(th)
    # second path: rotate the pencil graph by an orthogonal Q and shrink (stays in the ball), same limit
    s = math.sin(th) ** 2
    Y2 = (1 - 0.5 * s) * Y1 + 0.5 * s * (Q @ Y1 @ Q.T)
    for lam in (0.25, 0.5, 0.75):
        Y = (1 - lam) * Y1 + lam * Y2
        okf &= np.linalg.norm(Y, 2) < 1 - 1e-12
lim = np.linalg.norm(pencil_Y(math.pi), 2)
rec.add("ST05.f", "paths with the geometric Lorentzian endpoint: convex combinations stay convergent "
        "for theta < pi and share the endpoint (||Y|| -> 1 on the boundary): contractible", "proved",
        okf and abs(lim - 1) < 1e-12, f"||Y_pencil(pi)|| = {lim:.12f}", "1e-12")

# (g) fibre-level convergence does not select the Lorentzian-end signature: ACTUAL slices built by
# rotating 10 - p of the tetrad lines by e^{-i theta/2} (their F-phase becomes -theta/2)
reach, okg = set(), True
for p_ in range(11):
    for thv in list(np.linspace(0.05, math.pi - 1e-3, 25)) + [math.pi]:
        base = frame_slice(thv)
        sl = [base[a] if a < p_ else np.exp(-0.5j * thv) * base[a] for a in range(10)]
        Fs = F_on(sl, thv)
        if thv < math.pi:
            okg &= is_pos_def(Fs.real, 1e-12)[0]
    reach.add(inertia((Fs / 1j).real)[:2])
    okg &= np.max(np.abs(Fs.real)) < 1e-12
rec.add("ST05.g", "fibre level: rotating 10 - p tetrad lines gives Re-positive slices for theta < pi whose theta = pi "
        "limit has F/i of inertia (p, 10 - p), for every p: the geometric (6,4) endpoint is an INPUT", "proved",
        okg and len(reach) == 11, f"reached: {sorted(reach)}", "1e-12")

# (h) stabilisers are representative-dependent
st_pos = real_stabiliser_dim(F_on(positive_slice(1.7), 1.7))
st_pen = real_stabiliser_dim(F_on(pencil_slice(1.7), 1.7))
Yr = rng.normal(size=(10, 10))
Yr *= 0.5 / np.linalg.norm(Yr, 2)
st_rand = real_stabiliser_dim(F_on(graph_slice(1.7, Yr), 1.7))
rec.add("ST05.h", "stabiliser of a convergent slice depends on the representative: 45 (real "
        "positive slice), 21 (pencil), 0 (generic) at theta = 1.7", "verified",
        (st_pos, st_pen, st_rand) == (45, 21, 0), f"{(st_pos, st_pen, st_rand)}", "SVD rank")
rec.finish()
