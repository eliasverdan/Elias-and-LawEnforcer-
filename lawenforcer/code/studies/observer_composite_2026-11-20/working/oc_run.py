# oc_run.py  (Scoping OC, 20 Nov 2026, main session).  Run: py -3.11 oc_run.py > oc_run_output.txt
# Tests the observer-built composite of DISPOSITIONS_FH rider R3 (protocol: ../PROTOCOL_OC.txt).
#
# EXPECTED (written before the first run; = protocol predictions Z1-Z5 plus the side check O8):
#  A1  closed-form fibre Christoffel = Koszul/finite-difference Christoffel (rel. err < 1e-8) for all (s, lam) tried.
#  A2  closed formula of the pulled-back connection = definition, on curved jets, rel. err < 1e-7.
#  A3  nabla + Omega preserves u on curved jets (rounding level).
#  A4  D preserves the observer's polarisation (D R_pol = 0) on curved jets, every s, lam < -1/4 tried.
#  B   about (eta, d_t): F_lin from the hand formula = complex-step linearisation (rel. err < 1e-6); for h = 0 its
#      nonzero components are: rotation part in (0i) only (= -d_i of the curl term), T part in (0i) (d_0 of the symmetric
#      gradient) and in (ik) (derivatives of the curl); zero for a static curl-free v; (R_lin + d Omega_lin) has no boost
#      part.  Nonlinear F(eps)/eps -> F_lin for the four sample fields of rf4 (ratio -> 1, defect O(eps)).
#  C   values of F_lin span 6 or more, Lie closure exactly 9 = so(3) on V_+ (rotation image) + so(V_-); block ranks 3, 6.
#  D   on curved jets the full F is k_u-valued and lies in the same 9-dimensional algebra; closure 9.
#  E   polarisation preservation only at c = 2 among c in {0, 0.5, 1.5, 2, 3, -1}  (c = 0 gives D = nabla, which is not
#      polarisation-preserving for non-constant u).
#  O8  S8 Prop. scope:prop:vertical discussion says "On flat spacetime the connection is trivial" for the observer's
#      so(3) connection: for a NON-constant u on flat spacetime its curvature is nonzero and quadratic in the amplitude
#      of the perturbation of u (zero only for constant u).
# RUN 2 (after run 1, output kept as oc_run_output_run1.txt): in section B the hand-vs-complex-step error and the
# residual outside the 9 were normalised per (mu,nu) component, so components that vanish identically (the (ik) components
# of a gradient field; every component of a static gradient field) gave noise/noise = O(1). Run 2 normalises by the
# largest |F_lin| over all six components (functions relg, decompose_global). No other change.
import itertools
import numpy as np
from oc_common import *

np.set_printoptions(precision=5, suppress=True, linewidth=160)
rng = np.random.default_rng(20261120)


def rel(a, b):
    na = max(np.abs(a).max(), np.abs(b).max())
    return np.abs(a - b).max() / na if na > 0 else 0.0


def rand_sym(scale):
    M = rng.normal(size=(4, 4)) * scale
    return 0.5 * (M + M.T)


def curved_fields(amp=0.25):
    A = [rand_sym(amp) for _ in range(4)]
    C = [[rand_sym(amp * 0.5) for _ in range(4)] for _ in range(4)]
    a = rng.normal(size=(4, 4)) * amp
    b = rng.normal(size=(4, 4, 4)) * amp * 0.5
    a[0, :] = 0.0
    b[0] = 0.0

    def gfun(x):
        out = ETA.astype(complex) if np.iscomplexobj(x) else ETA.copy()
        out = out + sum(A[m] * x[m] for m in range(4))
        out = out + 0.5 * sum(C[m][n] * x[m] * x[n] for m in range(4) for n in range(4))
        return out

    def Ufun(x):
        U = np.array([1.0, 0.1, -0.2, 0.15]) + a @ x + 0.5 * np.einsum('imn,m,n->i', b, x, x)
        return U
    return make_fields(gfun, Ufun)


x0 = np.array([0.05, -0.03, 0.04, 0.02])
SL = [(0.0, -0.5), (0.5, -0.5), (1.0, -1.3), (0.3, -0.7)]

print("=== A1: fibre Christoffel, closed form vs Koszul + finite differences ===")
for (s, lam) in SL:
    g = ETA + rand_sym(0.2)
    Gam = christoffel_fibre_numeric(g, lam, s)
    errs = []
    for _ in range(3):
        h, k = rand_sym(1.0), rand_sym(1.0)
        num = mat(np.einsum('abc,b,c->a', Gam, vec(h), vec(k)))
        clo = christoffel_fibre_closed(g, h, k, lam, s)
        errs.append(rel(num, clo))
    print(f"  s={s}, lam={lam}: max rel. err = {max(errs):.2e}")

print("\n=== A2-A4: the pulled-back connection on curved jets (c = 2) ===")
for trial in range(2):
    gfun, ufun, wfun = curved_fields()
    g0 = gfun(x0)
    print(f"  jet {trial}: eig(g) = {np.round(np.linalg.eigvalsh(g0), 3)}, g(u,u) = {ufun(x0) @ g0 @ ufun(x0):.12f}")
    for (s, lam) in SL:
        Nd = connection_definition(x0, gfun, wfun, lam, s)
        Nc = connection_closed(x0, gfun, wfun, lam, s)
        # A3: u-preservation of nabla + Omega
        g = gfun(x0)
        gi = np.linalg.inv(g)
        dg = fd1(gfun, x0)
        G = lc_christoffel(g, dg)
        gbf = lambda y: gfun(y) - 2.0 * np.outer(wfun(y), wfun(y))
        Gb = lc_christoffel(gbf(x0), fd1(gbf, x0))
        du = fd1(ufun, x0)
        upres = []
        for m in range(4):
            S = Gb[m] - G[m]
            Om = 0.5 * (S - gi @ S.T @ g)
            upres.append(np.abs(du[m] + G[m] @ ufun(x0) + Om @ ufun(x0)).max())
        # A4: polarisation preservation
        Rf = lambda y: Rpol(gfun(y), ufun(y), lam)
        dR = fd1(Rf, x0)
        R0 = Rf(x0)
        pp = max(np.abs(dR[m] + Nc[m] @ R0 - R0 @ Nc[m]).max() for m in range(4))
        ppd = max(np.abs(dR[m] + Nd[m] @ R0 - R0 @ Nd[m]).max() for m in range(4))
        print(f"    s={s}, lam={lam}: |N_def - N_closed|/|N| = {rel(Nd, Nc):.2e};  |(nabla+Omega)u| = {max(upres):.1e};"
              f"  |D R_pol| = {pp:.1e} (closed), {ppd:.1e} (definition);  |dR_pol| = {np.abs(dR).max():.2f}")

# ------------------------------------------------------------------------------------------------------------------
print("\n=== B: linearised field strength about (eta, d_t) ===")
u0 = np.array([1.0, 0, 0, 0])
w0 = ETA @ u0
rot, Jp, Jm, T = reference_algebra(-0.5)
B0 = pol_basis(ETA, u0, -0.5)
B0i = np.linalg.inv(B0)


def lin_fields(Hfun, Vfun, eps):
    def gfun(x):
        return ETA + eps * Hfun(x)

    def Ufun(x):
        return u0 + eps * Vfun(x)
    return make_fields(gfun, Ufun)


def F_lin_complex(Hfun, Vfun, lam, s, x=x0, delta=1e-20):
    gfun, ufun, wfun = lin_fields(Hfun, Vfun, 1j * delta)
    xc = x.astype(complex)
    Nf = lambda y: connection_closed(y, gfun, wfun, lam, s)
    F = curvature(Nf, xc)
    return {k: v.imag / delta for k, v in F.items()}


def F_nonlinear(Hfun, Vfun, eps, lam, s, x=x0):
    gfun, ufun, wfun = lin_fields(Hfun, Vfun, eps)
    Nf = lambda y: connection_closed(y, gfun, wfun, lam, s)
    return curvature(Nf, x), gfun(x), ufun(x)


def F_lin_hand(Hfun, Vfun, lam, s, x=x0, d=1e-3):
    """hand closed formula: N_lin = rho(Gamma_lin(h) + Omega_lin) + 2t ((w0 (.) beta_mu) ^ eta), with
    B_ab = d_a dw_b - Gamma^0_ab(h), dw = (h00/2, h0i - v^i); S from B; beta_mu = nabla-bar_mu w (linear); then d N_lin."""
    t = s / (2 * (1 + 4 * lam))

    def Nlin(y):
        h = Hfun(y)
        dh = fd1(Hfun, y, d)              # dh[m] = d_m h
        v = Vfun(y)
        dv = fd1(Vfun, y, d)              # dv[m, i] = d_m V^i
        # linearised Christoffels of eta + h: Gamma^c_{m a} = 1/2 eta^{cc} (d_m h_ac + d_a h_mc - d_c h_ma)
        Gam = np.zeros((4, 4, 4))
        for c, m, a in itertools.product(range(4), repeat=3):
            Gam[c, m, a] = 0.5 * ETA[c, c] * (dh[m][a, c] + dh[a][m, c] - dh[c][m, a])
        # dw_b and its gradient
        ddw = np.zeros((4, 4))            # ddw[a, b] = d_a dw_b
        for a in range(4):
            ddw[a, 0] = 0.5 * dh[a][0, 0]
            for i in range(1, 4):
                ddw[a, i] = dh[a][0, i] - dv[a, i]
        B = ddw - Gam[0, :, :]           # B_ab = d_a dw_b - Gamma^0_{ab} (w_0 = 1)
        # S^c_{ab} = delta^{c0}(B_ab + B_ba) + delta_b^0 (B_ac - B_ca) + delta_a^0 (B_bc - B_cb)
        S = np.zeros((4, 4, 4))
        for c, a, b in itertools.product(range(4), repeat=3):
            val = 0.0
            if c == 0:
                val += B[a, b] + B[b, a]
            if b == 0:
                val += B[a, c] - B[c, a]
            if a == 0:
                val += B[b, c] - B[c, b]
            S[c, a, b] = val
        Ns = []
        for m in range(4):
            Sm = S[:, m, :]
            Om = 0.5 * (Sm - ETA @ Sm.T @ ETA)
            beta = B[m] - Sm[0, :]          # nabla-bar_m w_a = B_ma - S^0_{ma} (first order)
            hb = 2.0 * (np.outer(w0, beta) + np.outer(beta, w0))
            Ns.append(rho(Gam[:, m, :]) + rho(Om) + t * wedge(hb, ETA, ETA, lam))
        return np.array(Ns)

    dN = fd1(Nlin, x, d)
    return {(m, n): dN[m][n] - dN[n][m] for m, n in itertools.combinations(range(4), 2)}


# the four sample fields of rf4 (rapidity vector phi; u = (cosh r, sinh r n) ~ (1, phi) at first order)
def phi_field(kind):
    def f(xp):
        if kind == "generic":
            return np.array([0.3 * xp[1] + 0.2 * xp[0] * xp[2] - 0.1 * xp[3] ** 2 + 0.25 * xp[0],
                             -0.2 * xp[0] + 0.15 * xp[1] * xp[3] + 0.3 * xp[2],
                             0.1 * xp[2] ** 2 - 0.25 * xp[0] * xp[1] + 0.2 * xp[3] - 0.15 * xp[1]])
        x, y, z, t = xp[1], xp[2], xp[3], xp[0]
        if kind == "static gradient":
            return np.array([0.4 * x * y + 0.15 * z, 0.2 * x * x - 0.1 * z * z, -0.2 * y * z + 0.15 * x + 0.15 * z * z])
        if kind == "static rotational":
            return np.array([0.3 * y * y - 0.2 * z, 0.25 * x * z, -0.1 * x * x + 0.2 * y])
        if kind == "time-dependent gradient":
            return (1 + 0.5 * t + 0.3 * t * t) * np.array([0.4 * x * y + 0.15 * z, 0.2 * x * x - 0.1 * z * z,
                                                           -0.2 * y * z + 0.15 * x + 0.15 * z * z])
    return f


def Vfrom(kind):
    f = phi_field(kind)
    return lambda xp: np.r_[0.0, f(xp)]


Hzero = lambda xp: np.zeros((4, 4))
xp0 = np.array([0.3, -0.2, 0.5, 0.1])


def decompose(F):
    """adapted-basis components: J+ (3), J- (3), T (3); residual outside these 9"""
    Fa = B0i @ F @ B0
    gens = Jp + Jm + T
    A = np.array([gg.ravel() for gg in gens]).T
    coef, *_ = np.linalg.lstsq(A, Fa.ravel(), rcond=None)
    res = np.linalg.norm(Fa.ravel() - A @ coef) / max(np.linalg.norm(Fa), 1e-300)
    return coef, res


def relg(Fa, Fb):
    """RUN 2: error over all six components, relative to the largest |F| over all components"""
    n = max(max(np.abs(Fa[k]).max() for k in Fa), max(np.abs(Fb[k]).max() for k in Fb))
    if n < 1e-9:
        return 0.0, n
    return max(np.abs(Fa[k] - Fb[k]).max() for k in Fa) / n, n


def decompose_global(Fdict):
    """RUN 2: residual outside the 9, relative to the largest adapted-basis |F| over all components"""
    gens = Jp + Jm + T
    A = np.array([gg.ravel() for gg in gens]).T
    nmax = max(np.linalg.norm(B0i @ F @ B0) for F in Fdict.values())
    out, resmax = {}, 0.0
    for k, F in Fdict.items():
        Fa = B0i @ F @ B0
        coef, *_ = np.linalg.lstsq(A, Fa.ravel(), rcond=None)
        out[k] = coef
        resmax = max(resmax, np.linalg.norm(Fa.ravel() - A @ coef))
    return out, (resmax / nmax if nmax > 1e-9 else 0.0), nmax


lam, s = -0.5, 0.5
print(f"  (lam, s) = ({lam}, {s}); t = {s / (2 * (1 + 4 * lam))}")
for kind in ["generic", "static rotational", "time-dependent gradient", "static gradient"]:
    V = Vfrom(kind)
    Fc = F_lin_complex(Hzero, V, lam, s, x=xp0)
    Fh = F_lin_hand(Hzero, V, lam, s, x=xp0)
    err, _ = relg(Fc, Fh)
    nF = max(np.abs(Fc[k]).max() for k in Fc)
    coefs, res, _ = decompose_global(Fc)
    comps = {k: (coefs[k], 0.0) for k in Fc}
    nz = {k: (np.abs(c[0][:3]).max().round(4), np.abs(c[0][3:6]).max().round(4), np.abs(c[0][6:]).max().round(4))
          for k, c in comps.items()}
    print(f"  {kind:24s}: |F_lin| = {nF:.4f};  hand vs complex-step rel. err = {err:.1e};  residual outside 9 = {res:.1e}")
    print(f"      per (mu,nu): (|J+|, |J-|, |T|) = {nz}")
    # nonlinear scaling
    rs = []
    for eps in [0.05, 0.025, 0.0125]:
        Fn, _, _ = F_nonlinear(Hzero, V, eps, lam, s, x=xp0)
        rs.append(max(np.abs(Fn[k] / eps - Fc[k]).max() for k in Fn) / max(nF, 1e-300))
    print(f"      |F(eps)/eps - F_lin| / |F_lin| at eps = 0.05, 0.025, 0.0125: {np.round(rs, 6)}")

print("\n  explicit check of the flat-space formula for h = 0 (generic field), components in the observer's frame:")
# hand formula in words: rotation part (0i) = -d_i (curl-type) ; T part (0i) = d_0(d_i v^j + d_j v^i), (ik) = d_j(d_i v^k - d_k v^i)
V = Vfrom("generic")
d2 = np.zeros((4, 4, 4))   # d2[m, n, i] = d_m d_n v^i
for m in range(4):
    dm = lambda y, m=m: fd1(V, y)[m]
    d2[m] = fd1(dm, xp0)
Fc = F_lin_complex(Hzero, V, lam, s, x=xp0)
t = s / (2 * (1 + 4 * lam))
# reference T coefficient normalisation: wedge((w0 (.) e^j), eta) in the adapted basis
Tcoef = []
for j in range(1, 4):
    ej = np.zeros(4)
    ej[j] = 1.0
    X = wedge(np.outer(w0, ej) + np.outer(ej, w0), ETA, ETA, lam)
    c, r = decompose(X)
    Tcoef.append(c[6:])
Tcoef = np.array(Tcoef)
print("    wedge(w0 (.) e^j, eta) in units of T_k (rows j):\n", np.round(Tcoef, 6))
maxdev = 0.0
for (m, n) in itertools.combinations(range(4), 2):
    db = np.zeros(4)
    # d beta_{mn}^j, beta_0^j = -d_0 v^j, beta_i^j = + d_j v^i
    for j in range(1, 4):
        def beta(mu, j=j):
            return -d2[:, 0, j] if mu == 0 else d2[:, j, mu]   # returns d_x of beta_mu^j as a vector over x-index
        db[j] = beta(n)[m] - beta(m)[n]
    Tpred = 2 * t * (db[1:] @ Tcoef)
    c, r = decompose(Fc[(m, n)])
    maxdev = max(maxdev, np.abs(c[6:] - Tpred).max())
print(f"    T components: |complex-step - formula d beta| max = {maxdev:.1e}")

print("\n  metric perturbation h (random quadratic), v = 0, and both together:")
Hc = [rand_sym(0.3) for _ in range(4)]
Hq = [[rand_sym(0.2) for _ in range(4)] for _ in range(4)]
Hfun = lambda xp: sum(Hc[m] * xp[m] for m in range(4)) + 0.5 * sum(Hq[m][n] * xp[m] * xp[n] for m in range(4) for n in range(4))
Vrand_a = rng.normal(size=(4, 4)) * 0.3
Vrand_b = rng.normal(size=(4, 4, 4)) * 0.2
Vrand_a[0] = 0
Vrand_b[0] = 0
Vrand = lambda xp: Vrand_a @ xp + 0.5 * np.einsum('imn,m,n->i', Vrand_b, xp, xp)
Vzero = lambda xp: np.zeros(4)
for name, Hf, Vf in [("h only", Hfun, Vzero), ("h and v", Hfun, Vrand)]:
    for (s_, lam_) in [(0.0, -0.5), (0.5, -0.5), (1.0, -1.3)]:
        Fc = F_lin_complex(Hf, Vf, lam_, s_, x=xp0)
        Fh = F_lin_hand(Hf, Vf, lam_, s_, x=xp0)
        err, _ = relg(Fc, Fh)
        res = decompose_global(Fc)[1] if lam_ == -0.5 else float('nan')
        print(f"    {name:8s} s={s_}, lam={lam_}: hand vs complex-step rel. err = {err:.1e}; residual outside 9 "
              f"(lam=-1/2 basis) = {res:.1e}; |F_lin| = {max(np.abs(Fc[k]).max() for k in Fc):.3f}")
# the rotation part: is (R_lin + d Omega_lin) boost-free?  F_lin at s = 0 is rho of it.
Fc0 = F_lin_complex(Hfun, Vrand, -0.5, 0.0, x=xp0)
rotres = max(residual_outside(B0i @ Fc0[k] @ B0, rot) for k in Fc0)
print(f"  s = 0: F_lin = rho(R_lin + d Omega_lin); residual outside the rotation image = {rotres:.1e}")

# ------------------------------------------------------------------------------------------------------------------
print("\n=== C: algebra generated on flat spacetime (values of F_lin over random jets; lam = -1/2, s = 1/2) ===")
vals = []
for trial in range(4):
    a = rng.normal(size=(4, 4)) * 0.3
    b = rng.normal(size=(4, 4, 4)) * 0.3
    a[0] = 0
    b[0] = 0
    Vf = lambda xp, a=a, b=b: a @ xp + 0.5 * np.einsum('imn,m,n->i', b, xp, xp)
    Fc = F_lin_complex(Hzero, Vf, -0.5, 0.5, x=xp0)
    vals += [B0i @ F @ B0 for F in Fc.values()]
sp = span(vals)
cl = lie_closure(vals)
print(f"  v only: span of values = {len(sp)}; Lie closure = {len(cl)}; V_+ block rank = {len(span([c[:6, :6] for c in cl]))};"
      f" V_- block rank = {len(span([c[6:, 6:] for c in cl]))}; mixed = {max(np.abs(c[:6, 6:]).max() for c in cl):.1e}")
print(f"  closure inside so(3)_+ + so(V_-): residual = {max(residual_outside(c, Jp + Jm + T) for c in cl):.1e}")
vals_h = []
for trial in range(3):
    Hc_ = [rand_sym(0.3) for _ in range(4)]
    Hq_ = [[rand_sym(0.2) for _ in range(4)] for _ in range(4)]
    Hf = lambda xp, Hc_=Hc_, Hq_=Hq_: sum(Hc_[m] * xp[m] for m in range(4)) + 0.5 * sum(
        Hq_[m][n] * xp[m] * xp[n] for m in range(4) for n in range(4))
    Fc = F_lin_complex(Hf, Vzero, -0.5, 0.5, x=xp0)
    vals_h += [B0i @ F @ B0 for F in Fc.values()]
cl_h = lie_closure(vals + vals_h)
print(f"  v and h: Lie closure = {len(cl_h)}; inside so(3)_+ + so(V_-): residual = "
      f"{max(residual_outside(c, Jp + Jm + T) for c in cl_h):.1e}")

# ------------------------------------------------------------------------------------------------------------------
print("\n=== D: curved jets, full nonlinear curvature (lam = -1/2, s = 1/2) ===")
allF = []
for trial in range(3):
    gfun, ufun, wfun = curved_fields(0.3)
    Nf = lambda y: connection_closed(y, gfun, wfun, -0.5, 0.5)
    F = curvature(Nf, x0)
    g0, uu = gfun(x0), ufun(x0)
    R0 = Rpol(g0, uu)
    comm = max(np.abs(Fm @ R0 - R0 @ Fm).max() / max(np.abs(Fm).max(), 1e-300) for Fm in F.values())
    # transport to the reference adapted basis: B(x0)^-1 F B(x0) has the same block meaning
    Fa = [adapted(Fm, g0, uu) for Fm in F.values()]
    res = max(residual_outside(X, Jp + Jm + T) for X in Fa)
    print(f"  jet {trial}: |[F, R_pol]|/|F| = {comm:.1e}; residual outside so(3)_+ + so(V_-) = {res:.1e}; |F| = "
          f"{max(np.abs(X).max() for X in Fa):.3f}")
    allF += Fa
clD = lie_closure(allF)
print(f"  Lie closure of all curved values: {len(clD)}; residual outside the 9 = "
      f"{max(residual_outside(c, Jp + Jm + T) for c in clD):.1e}")

# ------------------------------------------------------------------------------------------------------------------
print("\n=== E: other background metrics nabla-bar = LC(g - c w w): is the pull-back polarisation-preserving? ===")
gfun, ufun, wfun = curved_fields(0.25)
Rf = lambda y: Rpol(gfun(y), ufun(y), -0.5)
dR = fd1(Rf, x0)
R0 = Rf(x0)
Gam_f = christoffel_fibre_numeric(gfun(x0), -0.5, 0.5)
for c in [0.0, 0.5, 1.5, 2.0, 3.0, -1.0]:
    Nd = connection_definition(x0, gfun, wfun, -0.5, 0.5, c=c, Gam_fibre=Gam_f)
    pp = max(np.abs(dR[m] + Nd[m] @ R0 - R0 @ Nd[m]).max() for m in range(4))
    print(f"  c = {c:+.1f}: |D R_pol| = {pp:.2e}  (|d R_pol| = {np.abs(dR).max():.2f})")

# ------------------------------------------------------------------------------------------------------------------
print("\n=== O8: the observer's so(3) connection on FLAT spacetime with a non-constant u ===")


def rot_connection_curv(eps, kind="generic", x=xp0):
    f = phi_field(kind)

    def ufun_(y):
        ph = eps * f(y)
        r = np.linalg.norm(ph)
        n = ph / r if r > 0 else np.zeros(3)
        return np.r_[np.cosh(r), np.sinh(r) * n]

    def omega(y):
        Et = tetrad(ETA, ufun_(y))
        dEt = fd1(lambda z: tetrad(ETA, ufun_(z)), y)
        Eti = np.linalg.inv(Et)
        out = []
        for m in range(4):
            wm = Eti @ dEt[m]                 # frame connection (flat, Cartesian), in so(1,3) wrt eta
            R = np.zeros((4, 4))
            R[1:, 1:] = wm[1:, 1:]            # its rotation part
            out.append(R)
        return np.array(out)
    om = omega(x)
    dom = fd1(omega, x)
    Fr = [dom[m][n] - dom[n][m] + om[m] @ om[n] - om[n] @ om[m] for m, n in itertools.combinations(range(4), 2)]
    return max(np.abs(X).max() for X in Fr)


for kind in ["generic", "static rotational"]:
    vals8 = [rot_connection_curv(e, kind) for e in [0.2, 0.1, 0.05]]
    print(f"  {kind:18s}: |F_rot| at eps = 0.2, 0.1, 0.05: {np.round(vals8, 8)}; ratios per halving "
          f"{np.round(vals8[0] / vals8[1], 3)}, {np.round(vals8[1] / vals8[2], 3)}")
print("  constant u (eps = 0): |F_rot| =", rot_connection_curv(0.0))
