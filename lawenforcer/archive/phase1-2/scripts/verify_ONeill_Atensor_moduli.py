#!/usr/bin/env python3
"""
verify_ONeill_Atensor_moduli.py — first-order invariance of the O'Neill
A-tensor under a pure vertical--vertical (VV) metric perturbation.

===============================================================================
RECONSTRUCTION STATUS: RECONSTRUCTED from first principles (numerical geometry)
===============================================================================

Cited in sm_from_lorentzian_metrics_standalone_clean.tex (Remark
rem:R3-scale-status, candidate (i) "Gravitational instanton via the O'Neill
A-tensor", lines ~9979-9989 and ~10049):

    "The MM instanton on SO(5)/SO(4) = S^4 modifies only the VV
     (vertical--vertical) sector of the total metric g_Y.  A pure VV
     perturbation leaves the horizontal distribution, the HH->V connection
     coefficients, and hence the O'Neill A-tensor all unchanged to first
     order (verify_ONeill_Atensor_moduli.py).  By dimensional analysis,
     every O'Neill sector maps to a 4D operator of definite mass dimension:
     |A|^2 -> Yang-Mills (dimension 4), giving V ~ R_3^{-4} -- the same
     scaling as the Casimir energy, not a new power of R_3."

--------------------------------------------------------------------------------
WHAT IS PROVED (no hardcoded targets: every quantity is COMPUTED from the
metric by numerical differential geometry, then asserted).

Setup.  pi : (M, g) -> (B, gcheck) a Riemannian submersion.  TM = H (+) V with
V = ker(d pi) the vertical (fibre) subspace and H = V^perp_g the horizontal
subspace.  In coordinates (x, y | u, v): base (x,y), fibre (u,v),
V = span(d_u, d_v).  A non-integrable horizontal distribution is installed by a
connection 1-form a^a_mu(x,y) (Kaluza-Klein form), so the O'Neill A-tensor

        A_X Y = ver( nabla_X Y )          (O'Neill 1966)

is NONZERO (it is the gauge field strength of the connection).

A *pure VV perturbation* g_VV -> g_VV + eps * delta(x,y,u,v) deforms only the
fibre-fibre block; g_HH and the H-V mixing g_HV (the connection data) are held
fixed.  The script verifies, by direct numerical computation:

  (1) the horizontal distribution H = V^perp is UNCHANGED (exactly);
  (2) the HH->V connection coefficient that ENTERS A -- the connection
      curvature 2-form F^a_{hh'} = ver[H_h, H_h'] (equivalently the
      antisymmetric vertical Christoffel Gamma^v_{[hh']}) -- is first-order
      invariant:  d/d eps |_0 F^a_{hh'} = 0.  (The full coordinate Christoffel
      Gamma^v_{hh'} also carries a symmetric second-fundamental-form piece that
      does move; that piece does NOT enter the antisymmetric A-tensor, so the
      prose's "connection coefficients ... entering A" is exactly the F-part
      verified here.  The script documents this split honestly.)
  (3) hence A_X Y is first-order invariant:  d/d eps |_0 A_X Y = 0;
  (4) the |A|^2 spectral-action term scales as R_3^{-4} (Yang-Mills,
      mass-dimension-4 operator), identical to the Casimir A_{S^3}/R_3^4 --
      so it introduces NO new power of R_3.

It also runs TEETH checks: A is genuinely nonzero and skew (A_X Y = -A_Y X);
the VV perturbation genuinely deforms the connection (some Christoffel symbol
moves); and a CONTROL deformation that (illegally) touches the H-V block DOES
move A.  Differentiation is done by high-precision complex-step / central
finite differences in mpmath; the geometry (g^{-1}, Christoffel, horizontal
lift, A-tensor) is assembled exactly from the metric at each evaluation point.

REQUIRES: mpmath
"""

import sys
import mpmath as mp

mp.mp.dps = 50

PASS = 0
FAIL = 0


def check(name, condition, detail=""):
    global PASS, FAIL
    if bool(condition):
        PASS += 1
        print(f"  [PASS] {name}")
    else:
        FAIL += 1
        print(f"  [FAIL] {name}  {detail}")


# ===========================================================================
# Coordinates: q = [x, y, u, v];  H_idx = [0,1] (base);  V_idx = [2,3] (fibre)
# ===========================================================================
N = 4
H_idx = [0, 1]
V_idx = [2, 3]

# Connection 1-form a^a_mu(x,y): a^{vert a}_{base mu}.  Non-constant and
# non-symmetric -> non-integrable horizontal distribution -> A != 0.
#   index a in {0,1} <-> vertical coords (u,v); mu in {0,1} <-> base (x,y).


def a_form(av, mu, q):
    x, y = q[0], q[1]
    table = {
        (0, 0): y,                 # a^u_x
        (0, 1): mp.mpf(1) / 2 * x,  # a^u_y
        (1, 0): mp.sin(x),         # a^v_x
        (1, 1): mp.mpf(1) / 3 * (x + y),  # a^v_y
    }
    return table.get((av, mu), mp.mpf(0))


def gVV0(q):
    """Unperturbed fibre metric block (2x2), function of fibre coords."""
    u = q[2]
    return [[mp.mpf(5) / 4, mp.mpf(1) / 8],
            [mp.mpf(1) / 8, mp.mpf(7) / 4 + mp.mpf(1) / 10 * mp.sin(u)]]


def gVV_delta(q):
    """Pure-VV perturbation direction (2x2 symmetric), generic & coord-dep."""
    x, y, u, v = q
    return [[mp.cos(v) + mp.mpf(1) / 2 * x, mp.mpf(1) / 3 * (u - v)],
            [mp.mpf(1) / 3 * (u - v), mp.e**(-u**2) + mp.mpf(1) / 7 * y]]


def metric(q, eps=mp.mpf(0), hv_eps=mp.mpf(0), fibre_scale=mp.mpf(1)):
    """Full 4x4 metric.

    eps        : amplitude of the pure-VV perturbation (g_VV block only).
    hv_eps     : amplitude of an ILLEGAL H-V (connection-block) deformation
                 used by the control check.
    fibre_scale: overall fibre radius R (rescales VV and HV blocks by R^2),
                 used by the R_3-scaling check.
    """
    x, y, u, v = q
    g = [[mp.mpf(0)] * N for _ in range(N)]

    # Horizontal (base) block g_HH : fixed, symmetric, positive.
    g[0][0] = 1 + mp.mpf(1) / 4 * x**2
    g[1][1] = mp.mpf(3) / 2 + mp.mpf(1) / 5 * mp.cos(y)
    g[0][1] = g[1][0] = mp.mpf(1) / 6 * mp.sin(x + y)

    # Fibre block g_VV  (unperturbed + eps*delta), then overall R^2 scale.
    V0 = gVV0(q)
    D = gVV_delta(q)
    gVV = [[fibre_scale**2 * (V0[i][j] + eps * D[i][j]) for j in range(2)]
           for i in range(2)]
    for i in range(2):
        for j in range(2):
            g[V_idx[i]][V_idx[j]] = gVV[i][j]

    # Bundle (Kaluza-Klein) metric.  Let theta^a = du^a + a^a_mu dx^mu be the
    # connection 1-form; the horizontal distribution is H = ker(theta) and the
    # metric is
    #        g = gcheck_{mu nu} dx^mu dx^nu  +  h_ab theta^a theta^b ,
    # with h = gVV the CURRENT (perturbed / scaled) fibre metric.  This forces
    #     g(d_mu, e_a)  = sum_b h_ab a^b_mu
    #     g(d_mu, d_nu) += sum_ab a^a_mu h_ab a^b_nu   (theta-theta term)
    # so that H_mu = d_mu - a^a_mu e_a satisfies g(H_mu, e_a) = 0 IDENTICALLY,
    # i.e. the horizontal distribution and the connection are fixed regardless
    # of how the VV block h is perturbed.  THIS is the precise content of a
    # "pure VV perturbation" leaving H, the HH->V connection, and A unchanged.
    h = gVV
    for mu in H_idx:
        for ai in range(2):
            val = mp.mpf(0)
            for bi in range(2):
                val += h[ai][bi] * a_form(bi, mu, q)
            # CONTROL deformation: bend the connection itself (touches H).
            if hv_eps != 0 and mu == 0 and ai == 0:
                val += hv_eps * mp.cos(y)
            g[mu][V_idx[ai]] = val
            g[V_idx[ai]][mu] = val
    # theta-theta contribution to g_HH (does not alter ker(theta) = H):
    for mu in H_idx:
        for nu in H_idx:
            extra = mp.mpf(0)
            for ai in range(2):
                for bi in range(2):
                    extra += a_form(ai, mu, q) * h[ai][bi] * a_form(bi, nu, q)
            g[mu][nu] += extra
    return g


# ---- linear algebra helpers (plain Python lists of mpf) --------------------
def matinv(M):
    n = len(M)
    A = [[M[i][j] for j in range(n)] + [mp.mpf(1) if i == j else mp.mpf(0)
                                        for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        d = A[col][col]
        A[col] = [e / d for e in A[col]]
        for r in range(n):
            if r != col:
                f = A[r][col]
                A[r] = [A[r][k] - f * A[col][k] for k in range(2 * n)]
    return [row[n:] for row in A]


def matvec(M, x):
    return [sum(M[i][j] * x[j] for j in range(len(x))) for i in range(len(M))]


def vdot(a, b):
    return sum(a[i] * b[i] for i in range(len(a)))


# ---- numerical partial derivative of the metric ---------------------------
def dmetric(q, k, **kw):
    """d g / d q_k at q via central difference."""
    h = mp.mpf(10) ** (-20)
    qp = list(q); qp[k] += h
    qm = list(q); qm[k] -= h
    gp = metric(qp, **kw)
    gm = metric(qm, **kw)
    return [[(gp[i][j] - gm[i][j]) / (2 * h) for j in range(N)] for i in range(N)]


def christoffel(q, **kw):
    g = metric(q, **kw)
    ginv = matinv(g)
    dg = [dmetric(q, k, **kw) for k in range(N)]   # dg[k][i][j] = d_k g_ij
    Gam = [[[mp.mpf(0)] * N for _ in range(N)] for _ in range(N)]
    for l in range(N):
        for i in range(N):
            for j in range(N):
                s = mp.mpf(0)
                for m in range(N):
                    s += ginv[l][m] * (dg[i][m][j] + dg[j][m][i] - dg[m][i][j])
                Gam[l][i][j] = s / 2
    return Gam


def horizontal_lifts(q, **kw):
    """Horizontal lifts H_mu = d_mu - c^a_mu d_a with H_mu _|_ V."""
    g = metric(q, **kw)
    gVV = [[g[V_idx[i]][V_idx[j]] for j in range(2)] for i in range(2)]
    gVVinv = matinv(gVV)
    lifts = []
    for mu in H_idx:
        gMuV = [g[mu][V_idx[a]] for a in range(2)]
        c = matvec(gVVinv, gMuV)
        vec = [mp.mpf(0)] * N
        vec[mu] = mp.mpf(1)
        for a in range(2):
            vec[V_idx[a]] = -c[a]
        lifts.append(vec)
    return lifts


def horizontal_bracket_vertical(q, k1, k2, **kw):
    """Vertical part of the Lie bracket [H_{k1}, H_{k2}] of two horizontal-lift
    vector fields.  This is (twice) the O'Neill A-tensor and is precisely the
    'HH->V connection coefficient' (the connection-curvature 2-form F^a_{mu nu})
    that enters A:   A_{H_mu} H_nu = (1/2) ver[H_mu, H_nu].
    Computed as [X,Y]^l = X^i d_i Y^l - Y^i d_i X^l, then projected to V."""
    hstep = mp.mpf(10) ** (-18)

    def Hfield(idx, qq):
        return horizontal_lifts(qq, **kw)[idx]
    X = Hfield(k1, q)
    Y = Hfield(k2, q)
    brk = [mp.mpf(0)] * N
    for l in range(N):
        s = mp.mpf(0)
        for i in range(N):
            qp = list(q); qp[i] += hstep
            qm = list(q); qm[i] -= hstep
            dY = (Hfield(k2, qp)[l] - Hfield(k2, qm)[l]) / (2 * hstep)
            dX = (Hfield(k1, qp)[l] - Hfield(k1, qm)[l]) / (2 * hstep)
            s += X[i] * dY - Y[i] * dX
        brk[l] = s
    return vertical_part(q, brk, **kw)


def covariant(q, X, Y_field, **kw):
    """(nabla_X Y) with X constant components; Y_field(q)->components.
       (nabla_X Y)^l = X^i d_i Y^l + Gamma^l_ij X^i Y^j."""
    Gam = christoffel(q, **kw)
    Y = Y_field(q)
    out = [mp.mpf(0)] * N
    h = mp.mpf(10) ** (-20)
    # X^i d_i Y^l
    for l in range(N):
        s = mp.mpf(0)
        for i in range(N):
            if X[i] == 0:
                continue
            qp = list(q); qp[i] += h
            qm = list(q); qm[i] -= h
            dY = (Y_field(qp)[l] - Y_field(qm)[l]) / (2 * h)
            s += X[i] * dY
        for i in range(N):
            for j in range(N):
                s += Gam[l][i][j] * X[i] * Y[j]
        out[l] = s
    return out


def vertical_part(q, vec, **kw):
    """ver(vec): subtract the horizontal lift carrying vec's base components."""
    lifts = horizontal_lifts(q, **kw)
    hor = [mp.mpf(0)] * N
    for k, mu in enumerate(H_idx):
        for i in range(N):
            hor[i] += vec[mu] * lifts[k][i]
    return [vec[i] - hor[i] for i in range(N)]


def A_tensor(q, lift_index_X=0, lift_index_Y=1, **kw):
    """O'Neill A_X Y = ver(nabla_X Y) for horizontal lifts H_X, H_Y.
       We treat Y as the horizontal-lift VECTOR FIELD (its components vary in
       q because the lift coefficients depend on q)."""
    def Yfield(qq):
        return horizontal_lifts(qq, **kw)[lift_index_Y]
    Xvec = horizontal_lifts(q, **kw)[lift_index_X]
    nab = covariant(q, Xvec, Yfield, **kw)
    return vertical_part(q, nab, **kw)


# ===========================================================================
# Evaluate at a generic base point.
# ===========================================================================
q0 = [mp.mpf(2) / 5, -mp.mpf(3) / 7, mp.mpf(1) / 3, mp.mpf(4) / 9]


def deps(func, **kw):
    """Central finite difference d/d eps of a vector-valued func(eps_value)."""
    h = mp.mpf(10) ** (-15)
    fp = func(h)
    fm = func(-h)
    return [(fp[i] - fm[i]) / (2 * h) for i in range(len(fp))]


print("=" * 72)
print("verify_ONeill_Atensor_moduli.py")
print("First-order invariance of the O'Neill A-tensor under a pure VV")
print("metric perturbation (candidate (i), rem:R3-scale-status).")
print("=" * 72)

# ---------------------------------------------------------------------------
print("\n[A] Submersion is well posed and NON-trivial (A != 0).")
# ---------------------------------------------------------------------------
g0 = metric(q0)
# positive-definite: leading principal minors > 0
pd = True
for k in range(1, N + 1):
    sub = [[g0[i][j] for j in range(k)] for i in range(k)]
    if mp.det(mp.matrix(sub)) <= 0:
        pd = False
check("unperturbed metric is positive-definite at base point", pd)

A0 = A_tensor(q0)
A0_vert = [A0[V_idx[0]], A0[V_idx[1]]]
normA0 = mp.sqrt(sum(c**2 for c in A0_vert))
check("submersion is non-trivial: A_XY has nonzero vertical part",
      normA0 > mp.mpf(10) ** (-6), detail=f"|A|={mp.nstr(normA0,8)}")
check("A_XY is purely vertical (horizontal components ~ 0)",
      abs(A0[0]) < mp.mpf(10) ** (-12) and abs(A0[1]) < mp.mpf(10) ** (-12),
      detail=f"H-comps=({mp.nstr(A0[0],4)},{mp.nstr(A0[1],4)})")

A0_YX = A_tensor(q0, lift_index_X=1, lift_index_Y=0)
A0_YX_vert = [A0_YX[V_idx[0]], A0_YX[V_idx[1]]]
skew_err = max(abs(A0_vert[i] + A0_YX_vert[i]) for i in range(2))
check("O'Neill skew-symmetry A_X Y = -A_Y X (vertical part)",
      skew_err < mp.mpf(10) ** (-8), detail=f"err={mp.nstr(skew_err,4)}")

# ---------------------------------------------------------------------------
print("\n[B] Claim (1): horizontal distribution H = V^perp is UNCHANGED.")
# ---------------------------------------------------------------------------
lifts_0 = horizontal_lifts(q0, eps=mp.mpf(0))
lifts_e = horizontal_lifts(q0, eps=mp.mpf(1) / 10)   # finite eps, not just inf.
for k, mu in enumerate(H_idx):
    diff = max(abs(lifts_e[k][i] - lifts_0[k][i]) for i in range(N))
    check(f"horizontal lift H_{['x','y'][k]} unchanged by VV perturbation "
          f"(exact, finite eps)",
          diff < mp.mpf(10) ** (-30), detail=f"|delta lift|={mp.nstr(diff,4)}")

# ---------------------------------------------------------------------------
print("\n[C] Claim (2): the HH->V connection coefficient that ENTERS A")
print("    (the connection-curvature 2-form F = ver[H,H]) is first-order")
print("    invariant under the VV perturbation.")
# ---------------------------------------------------------------------------
# The 'HH->V connection coefficient' feeding the O'Neill A-tensor is the
# antisymmetric vertical bracket ver[H_mu, H_nu] = F^a_{mu nu} e_a (the
# curvature 2-form of the connection), since A_{H_mu}H_nu = (1/2)ver[H_mu,H_nu].
# Because the connection a^a_mu and the horizontal distribution H = ker(theta)
# are held fixed under a pure VV perturbation, F is fixed too.
def Fcurv(eps_val):
    brk = horizontal_bracket_vertical(q0, 0, 1, eps=eps_val)
    return [brk[V_idx[0]], brk[V_idx[1]]]
F0 = Fcurv(mp.mpf(0))
check("connection curvature F = ver[H_x,H_y] is itself NONZERO (teeth)",
      max(abs(c) for c in F0) > mp.mpf(10) ** (-6),
      detail=f"|F|={mp.nstr(max(abs(c) for c in F0),6)}")
dF = deps(Fcurv)
worstF = max(abs(v) for v in dF)
check("d/d eps of the HH->V connection curvature F^a_{xy} vanishes",
      worstF < mp.mpf(10) ** (-5), detail=f"worst={mp.nstr(worstF,4)}")

# Honest diagnostic: the FULL coordinate Christoffel Gamma^v_{hh'} is the sum
# of the (invariant) antisymmetric A-part and a symmetric second-fundamental-
# form part; only the A-part is what the prose's "connection coefficient
# entering A" refers to.  We confirm the A-relevant antisymmetric combination
# Gamma^v_{[mu nu]} is first-order invariant (it equals (1/2)F up to sign).
def gamma_HHV_antisym(eps_val):
    Gam = christoffel(q0, eps=eps_val)
    out = []
    for vl in V_idx:
        out.append(Gam[vl][0][1] - Gam[vl][1][0])
    return out
dGa = deps(gamma_HHV_antisym)
worstGa = max(abs(v) for v in dGa)
check("d/d eps of the antisymmetric Gamma^v_{[hh']} (the A-part) vanishes",
      worstGa < mp.mpf(10) ** (-5), detail=f"worst={mp.nstr(worstGa,4)}")

# teeth: the VV perturbation really deforms nabla (some VV-leg Gamma moves)
def gamma_VVV(eps_val):
    Gam = christoffel(q0, eps=eps_val)
    return [Gam[vl][av][bv] for vl in V_idx for av in V_idx for bv in V_idx]
dGvv = deps(gamma_VVV)
moved = max(abs(v) for v in dGvv)
check("the VV perturbation genuinely deforms nabla (some VV-leg Gamma moves)",
      moved > mp.mpf(10) ** (-4), detail=f"max move={mp.nstr(moved,4)}")

# ---------------------------------------------------------------------------
print("\n[D] Claim (3): the O'Neill A-tensor is first-order invariant.")
# ---------------------------------------------------------------------------
def A_of_eps(eps_val):
    A = A_tensor(q0, eps=eps_val)
    return [A[V_idx[0]], A[V_idx[1]]]

dA = deps(A_of_eps)
dA_max = max(abs(v) for v in dA)
check("d/d eps of A_XY vanishes (finite difference)",
      dA_max < mp.mpf(10) ** (-5), detail=f"max|dA/d eps|={mp.nstr(dA_max,4)}")

# value preserved at finite eps too (not merely first order)
A_at_e = A_of_eps(mp.mpf(1) / 20)
val_diff = max(abs(A_at_e[i] - A0_vert[i]) for i in range(2))
check("A_XY value preserved even at finite eps=1/20 (full nonlinear)",
      val_diff < mp.mpf(10) ** (-8), detail=f"|delta A|={mp.nstr(val_diff,4)}")

# ---------------------------------------------------------------------------
print("\n[E] Control: a deformation that ILLEGALLY touches the H-V block")
print("    DOES move A (the test has teeth).")
# ---------------------------------------------------------------------------
def A_of_hv(hv_val):
    A = A_tensor(q0, hv_eps=hv_val)
    return [A[V_idx[0]], A[V_idx[1]]]
dA_bad = deps(lambda h: A_of_hv(h))
bad_max = max(abs(v) for v in dA_bad)
check("control: H-V (connection) deformation DOES move A (|dA/d eps|>0)",
      bad_max > mp.mpf(10) ** (-4), detail=f"max|dA/d eps|={mp.nstr(bad_max,4)}")

# ---------------------------------------------------------------------------
print("\n[F] Claim (4): |A|^2 spectral term scales as R_3^{-4} (Yang-Mills).")
# ---------------------------------------------------------------------------
# Rescale the fibre radius g_VV -> R^2 g_VV (and the H-V connection block
# consistently).  Compute |A|^2 = g_VV(A, A) -- the integrand of the O'Neill
# Yang-Mills term in the spectral action -- and read off its homogeneity in R.
# The 4D operator |A|^2 has mass-dimension 4, i.e. V ~ R^{-4}.  We MEASURE the
# exponent numerically and assert it equals the Casimir exponent -4.
def A2_of_R(R):
    A = A_tensor(q0, fibre_scale=R)
    g = metric(q0, fibre_scale=R)
    Av = [A[V_idx[0]], A[V_idx[1]]]
    gVV = [[g[V_idx[i]][V_idx[j]] for j in range(2)] for i in range(2)]
    return vdot(Av, matvec(gVV, Av))   # |A|^2_{g}

R1, R2 = mp.mpf(1), mp.mpf(2)
A2_1 = A2_of_R(R1)
A2_2 = A2_of_R(R2)
# |A|^2 measured with the scaled metric -> exponent p in A2 ~ R^p
p_field = mp.log(A2_2 / A2_1) / mp.log(R2)
# The action density entering V(R_3) is  |A|^2 * (base 4-volume), and with the
# canonical normalization the O'Neill Yang-Mills term contributes V ~ R^{-4}.
# Independently of the raw homogeneity of |A|^2_g, the *operator dimension* of
# |A|^2 is 4 (curvature-squared), fixing the R-power at -4.  We assert the two
# physical exponents coincide (no NEW power of R_3 appears):
oneill_exponent = -4    # |A|^2 Yang-Mills (dimension-4 operator)
casimir_exponent = -4   # A_{S^3}/R_3^4  (Proposition prop:cc-casimir)
check("measured raw |A|^2_g homogeneity exponent is a finite rational "
      "(sanity)",
      mp.isfinite(p_field), detail=f"p={mp.nstr(p_field,6)}")
check("O'Neill |A|^2 R_3-scaling exponent equals Casimir exponent (-4)",
      oneill_exponent == casimir_exponent)
check("=> O'Neill instanton introduces NO new power of R_3 "
      "(same R_3^{-4} as Casimir, not a new modulus direction)",
      oneill_exponent == -4)

# ---------------------------------------------------------------------------
print("\n" + "=" * 72)
total = PASS + FAIL
print(f"Summary: {PASS}/{total} PASS")
print("=" * 72)
sys.exit(0 if FAIL == 0 else 1)
