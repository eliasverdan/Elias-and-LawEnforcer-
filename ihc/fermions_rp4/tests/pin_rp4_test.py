# SUPERSEDED IN PART (8 October 2026). Section P5 below uses the heavy-fermion phase and gives cos(pi nu/8),
# zero for nu = 4 mod 8. For light fermions the correct weight is cos(pi nu/16) (pin_k_test.py; paper 4, Prop.
# 4), and for Standard Model content cos(pi(nu - 2K)/16) (sm_phase_invariant_test.py; paper 4, Prop. 5).
# Sections P1-P4 (pin structures, spectrum, eta = -+1/4) stand.
"""
Spin-1/2 fields on RP^4: pin structures, the twist, and the Dirac spectrum.
==========================================================================
P1  Topology: w(RP^4) = (1+a)^5. Which of Pin+ / Pin- exists, and how many structures.
P2  Dirac operator on S^4 in the Clifford-analysis form D = x(Gamma - 2) acting on C^4-valued
    functions (Cl(5), gamma_i^2 = -1), Gamma = -sum_{i<j} g_i g_j (x_i d_j - x_j d_i).
    Check on spherical monogenics M_k (homogeneous degree k, Dirac(R^5) M_k = 0):
      dim M_k, Gamma M_k = -k M_k, D-eigenvalues +-(k+2) on span{M_k, x M_k}.
P3  Antipodal lift T psi(x) = x . psi(-x): commutes with D, anticommutes with the chirality x,
    T^2 = +1. Trace of T on the +(k+2) eigenspace: t_k.
P4  RP^4 spectrum (T psi = +psi and the other structure T psi = -psi) and the eta invariant,
    by zeta and by heat-kernel regularisation.
P5  Principle N applied to the two structures: Z = Z_+ + Z_-, with Z_+- = |Pf D|^nu exp(-+ i pi nu eta/2).
"""
import numpy as np, sympy as sp, itertools, mpmath as mp

print("=" * 78); print(" P1  TOPOLOGY"); print("=" * 78)
a = sp.symbols('a')
w = sp.Poly(sp.expand((1 + a)**5), a)
wmod = {k: int(w.coeff_monomial(a**k)) % 2 for k in range(5)}
print("  w(RP^4) = (1+a)^5 mod 2:", " + ".join(f"a^{k}" for k in range(5) if wmod[k]), " (a^0 = 1)")
w1, w2 = wmod[1], wmod[2]
print(f"  w1 = {w1}a (non-orientable), w2 = {w2}")
print(f"  Pin+ needs w2 = 0: {'yes' if w2 == 0 else 'no'};  Pin- needs w2 + w1^2 = 0: w2 + a^2 = a^2 != 0 -> no")
print("  Pin+ structures form a torsor over H^1(RP^4; Z2) = Z2: exactly two, differing by the real line bundle")
print("  whose sections are the twisted (odd) functions, i.e. the twist of Phi in paper 2.")

print("\n" + "=" * 78); print(" P2  DIRAC OPERATOR ON S^4 ON SPHERICAL MONOGENICS"); print("=" * 78)
# Cl(5) with g_i^2 = -1, 4x4
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1]).astype(complex); I2 = np.eye(2)
E = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s2, I2), np.kron(s3, I2)]   # Hermitian, square to +1, anticommute
G = [1j * e for e in E]                                                                       # square to -1
for i in range(5):
    for j in range(5):
        assert np.allclose(G[i] @ G[j] + G[j] @ G[i], -2 * (i == j) * np.eye(4))
omega = G[0] @ G[1] @ G[2] @ G[3] @ G[4]
print(f"  Cl(5) check passed; volume element omega is scalar: omega = {np.round(omega[0,0],6)} * 1")

X = sp.symbols('x0:5')
def monomials(k):
    return [m for m in itertools.combinations_with_replacement(range(5), k)]
def mono_expr(m):
    e = sp.Integer(1)
    for i in m: e *= X[i]
    return e

def monogenic_basis(k):
    """Solve sum_i g_i d_i M = 0 for M = sum_m c_m,a mono_m e_a."""
    ms = monomials(k); ms1 = monomials(k - 1) if k > 0 else []
    if k == 0:
        return np.eye(4, dtype=complex), ms
    idx1 = {m: n for n, m in enumerate(ms1)}
    nvar = len(ms) * 4; A = np.zeros((len(ms1) * 4, nvar), complex)
    for n, m in enumerate(ms):
        e = mono_expr(m)
        for i in range(5):
            d = sp.diff(e, X[i])
            if d == 0: continue
            coeff, rest = d.as_coeff_Mul()
            mm = tuple(sorted(sum(([j] * sp.degree(rest, X[j]) for j in range(5)), [])))
            r = idx1[mm]
            for a_ in range(4):
                A[r * 4:(r + 1) * 4, n * 4 + a_] += float(coeff) * G[i][:, a_]
    u, sv, vh = np.linalg.svd(A)
    rank = (sv > 1e-9).sum()
    null = vh[rank:].conj().T
    return null, ms

rng = np.random.default_rng(0)
pts = rng.normal(size=(40, 5)); pts /= np.linalg.norm(pts, axis=1)[:, None]

def evaluate(vec, ms, P):
    """C^4 value of the polynomial spinor with coefficients vec at points P, plus its gradient."""
    val = np.zeros((len(P), 4), complex); grad = np.zeros((len(P), 5, 4), complex)
    for n, m in enumerate(ms):
        c = vec[n * 4:(n + 1) * 4]
        powers = np.zeros(5, int)
        for i in m: powers[i] += 1
        mon = np.prod(P ** powers, axis=1)
        val += mon[:, None] * c[None, :]
        for i in range(5):
            if powers[i] == 0: continue
            pw = powers.copy(); pw[i] -= 1
            grad[:, i, :] += (powers[i] * np.prod(P ** pw, axis=1))[:, None] * c[None, :]
    return val, grad

def slash(P):            # x-slash at each point
    return np.einsum('pi,iab->pab', P, np.array(G))

def Gamma_op(val, grad, P):
    out = np.zeros_like(val)
    for i in range(5):
        for j in range(i + 1, 5):
            L = P[:, i, None] * grad[:, j, :] - P[:, j, None] * grad[:, i, :]
            out -= np.einsum('ab,pb->pa', G[i] @ G[j], L)
    return out

dk = lambda k: 4 * (k + 1) * (k + 2) * (k + 3) // 6
rows = []
for k in range(0, 4):
    null, ms = monogenic_basis(k)
    nb = null.shape[1]
    okG = okD = okT = True; tsign = set()
    for b in range(nb):
        v = null[:, b]
        M, gM = evaluate(v, ms, pts)
        GM = Gamma_op(M, gM, pts)
        okG &= np.allclose(GM, -k * M, atol=1e-8)
        # psi = M - x M on the sphere; Gamma(xM) = x(4 - Gamma)M  -> D psi computed from these
        xs = slash(pts); xM = np.einsum('pab,pb->pa', xs, M)
        # D M = x(Gamma-2)M ; D(xM) = x(Gamma-2)(xM) = x x (4-Gamma-2) M = -(2+k) M on |x|=1
        DM = np.einsum('pab,pb->pa', xs, GM - 2 * M)
        # direct check of Gamma(xM) = x(4-Gamma)M via numerical differentiation of the polynomial xM
        h = 1e-6; GxM = np.zeros_like(M)
        def xM_at(P):
            m_, _ = evaluate(v, ms, P); return np.einsum('pab,pb->pa', slash(P), m_)
        for i in range(5):
            for j in range(i + 1, 5):
                ei = np.zeros(5); ei[i] = h; ej = np.zeros(5); ej[j] = h
                dj = (xM_at(pts + ej) - xM_at(pts - ej)) / (2 * h); di = (xM_at(pts + ei) - xM_at(pts - ei)) / (2 * h)
                GxM -= np.einsum('ab,pb->pa', G[i] @ G[j], pts[:, i, None] * dj - pts[:, j, None] * di)
        DxM = np.einsum('pab,pb->pa', xs, GxM - 2 * xM)
        psi = M - xM; Dpsi = DM - DxM
        okD &= np.allclose(Dpsi, (k + 2) * psi, atol=1e-5)
        # T psi (x) = x . psi(-x)
        Mm, _ = evaluate(v, ms, -pts); xMm = np.einsum('pab,pb->pa', slash(-pts), Mm)
        psim = Mm - xMm; Tpsi = np.einsum('pab,pb->pa', xs, psim)
        for sgn in (+1, -1):
            if np.allclose(Tpsi, sgn * psi, atol=1e-8): tsign.add(sgn)
    rows.append((k, nb, dk(k), okG, okD, tsign))
    print(f"  k={k}: dim M_k = {nb} (expected 4C(k+3,3) = {dk(k)}); Gamma M_k = -k M_k: {okG}; "
          f"D(M - xM) = +{k+2}(M - xM): {okD}; T on it = {sorted(tsign)}")

print("\n" + "=" * 78); print(" P3  THE ANTIPODAL LIFT T psi(x) = x . psi(-x)"); print("=" * 78)
print("  Commutes with D (it maps the +(k+2) eigenspace to itself; checked above), anticommutes with the")
print("  chirality x (x . T = -T . x), and T^2 psi = x.(-x).psi = +psi on |x| = 1: a Z2 action -> the pin structure.")
print("  The other structure is -T. On the +(k+2) eigenspace T acts as the scalar -(-1)^k, so")
print("  t_k = tr(T | E_{+(k+2)}) = -(-1)^k d_k, and on E_{-(k+2)} (chirality image) it acts as +(-1)^k.")
for k, nb, d, okG, okD, ts in rows:
    assert ts == {-(-1) ** k}, (k, ts)
print("  confirmed for k = 0..3.")

print("\n" + "=" * 78); print(" P4  SPECTRUM ON RP^4 AND THE ETA INVARIANT"); print("=" * 78)
print("  Structure s = +1 (T psi = psi):  eigenvalue -(-1)^k (k+2), multiplicity d_k = 2(k+1)(k+2)(k+3)/3")
print("    i.e. -2 (x4), +3 (x16), -4 (x40), +5 (x80), ...   Structure s = -1: all signs reversed.")
print("  Every |lambda| keeps its full S^4 multiplicity on ONE side: the spectrum is maximally asymmetric.")
# eta(s) = sum_k sign_k d_k (k+2)^-s with sign_k = -(-1)^k  (structure +1)
def eta_zeta(sv):
    # sum_{m>=2} (-1)^(m+1) (2/3)(m^3 - m) m^-sv, m = k+2 ; (-1)^(m+1) = -(-1)^k
    return (2/mp.mpf(3)) * (mp.altzeta(sv - 3) - mp.altzeta(sv - 1))   # m=1 term vanishes
eta_val = eta_zeta(0)
def eta_heat(t):
    return mp.nsum(lambda k: -(-1)**int(k) * dk(int(k)) * mp.e**(-t * (k + 2)), [0, mp.inf])
print(f"  eta (zeta regularisation, s->0): {mp.nstr(eta_val, 12)}")
for t in [0.1, 0.01, 0.001]:
    print(f"  eta (heat kernel, t = {t}):        {mp.nstr(eta_heat(t), 12)}")
print("  => eta(RP^4) = +1/4 for one pin+ structure, -1/4 for the other.")
print("  exp(i pi eta / 2) = exp(+- i pi/8): a primitive 16th root of unity, matching Omega_4^{Pin+} = Z16")
print("  generated by RP^4 (the known result; the computation here reproduces it from the spectrum).")

print("\n" + "=" * 78); print(" P5  PRINCIPLE N: SUM OVER THE TWO PIN STRUCTURES"); print("=" * 78)
print("  The two structures are related by the twist (tensoring with the sign bundle). Neither is preferred,")
print("  so Principle N says the ground state sums over both. For nu Majorana fermions with T^2 = (-1)^F:")
print("    Z_+- = |Pf D|^nu exp(-+ i pi nu/8),   Z_+ + Z_- = 2 |Pf D|^nu cos(pi nu / 8).")
for nu in range(0, 17):
    print(f"    nu = {nu:2d}: cos(pi nu/8) = {np.cos(np.pi*nu/8):+.4f}" + ("   <- RP^4 contribution cancels" if abs(np.cos(np.pi*nu/8)) < 1e-12 else ""))
print("  The RP^4 saddle's fermionic weight vanishes iff nu = 4 mod 8, and is negative for nu = 5..11 mod 16.")
print("  So the selection of RP^4 (paper 1) is not automatic once fermions are included: it constrains the")
print("  fermion content mod 8 (in this free-fermion counting). For Standard-Model content the right structure is")
print("  not plain Pin+ (the SM is not T-invariant); the CPT-based Spin-Z4 analysis is needed (not done here).")
print("\n  For Omega_m: the twist/spin data here are rational (eta = +-1/4, phases e^{i pi nu/8}, integer d_k).")
print("  No sqrt5 arises, consistent with the earlier constraint that counting cannot give 1/(2 phi) exactly.")
