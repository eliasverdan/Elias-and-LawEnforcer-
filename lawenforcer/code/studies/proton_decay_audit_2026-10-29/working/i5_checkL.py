"""i5_checkL.py -- proton-decay audit (29 Oct 2026), link 5: Check L's three lemmas, re-derived independently.

L2a  Lorentz-invariant bilinear forms on V = Sym^2(R^{1,3}) from FINITE random Lorentz transformations (not the
     algebra, as in the record), symmetric and antisymmetric; plus the (j_L, j_R) count in the comments of NOTE.md.
L2b  inventory: PS multiplets that are elementary in the soldered theory (sigma -> Phi = 1 + 54, the 126, the 10, and
     the trace image T = sigma(g) of the two-composite variant), with their delta(b_L - b_4).
L3a  one-loop gauge Coleman-Weinberg Hessian on the WHOLE 20' (20-dim) and (1,3,3) (9-dim) subspaces at
     Phi0 = diag(a 1_6, -b 1_4), with a Hermitian generator basis; eigenvalues vs 12 and 18 g^2 M_X^2/(16 pi^2).
L3b  scale dependence: m^2_20'(mu) = 12 g^2 M_X^2/(16 pi^2) (1 + 3 ln(M_X^2/mu^2)); the zero at mu = e^(1/6) M_X; the
     Wilsonian size of the gauge-loop contribution between Mbar_Pl and M_X.
L1'  the requirement redone with the audit's rate (i3: lattice W0, Fierz factor, X', computed A): r_max for the three
     record cases, and the mass^2 cancellation for the 20' (record: 1 in 90).
"""
import itertools
import math
import pathlib
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "record_copies"))
import audit_common as A  # noqa: E402
import pt_engine as E  # noqa: E402

sys.stdout.reconfigure(newline="\n")
PI = math.pi
rng = np.random.default_rng(29102026)

# ---------------------------------------------------------------------------------------------- L2a
print("=" * 110)
print("L2a  Lorentz-invariant bilinear forms on V = Sym^2(R^{1,3}), from finite Lorentz transformations")
eta = np.diag([1.0, -1.0, -1.0, -1.0])
bV = []
for i in range(4):
    for j in range(i, 4):
        m = np.zeros((4, 4)); m[i, j] = m[j, i] = 1.0
        bV.append(m)
P = np.array([m.ravel() for m in bV]).T            # 16 x 10 embedding of V (not orthonormal: fine for invariance)
Pinv = np.linalg.pinv(P)


def rho(L):
    """action on covariant symmetric tensors h -> L^-T h L^-1, as a 10 x 10 matrix in the basis bV."""
    Li = np.linalg.inv(L)
    return np.array([Pinv @ (Li.T @ m @ Li).ravel() for m in bV]).T


def random_lorentz():
    X = rng.normal(size=(4, 4))
    gen = X - eta @ X.T @ eta                       # X eta + eta X^T = 0  <=>  X in so(1,3) (with this eta)
    gen = 0.5 * (gen @ np.eye(4))
    L = expm(gen)
    assert np.allclose(L.T @ eta @ L, eta, atol=1e-10)
    return L


Ls = [random_lorentz() for _ in range(6)]
R = [rho(L) for L in Ls]


def inv_dim(sym):
    basis = []
    for i in range(10):
        for j in range(i, 10):
            if not sym and i == j:
                continue
            Am = np.zeros((10, 10)); Am[i, j] = 1.0; Am[j, i] = 1.0 if sym else -1.0
            basis.append(Am)
    rows = np.vstack([np.array([(Rk.T @ Am @ Rk - Am).ravel() for Am in basis]).T for Rk in R])
    sv = np.linalg.svd(rows, compute_uv=False)
    return len(basis) - int(np.sum(sv > 1e-8 * sv[0])), sv
ds, svs = inv_dim(True)
da, sva = inv_dim(False)
print(f"  6 random finite Lorentz transformations: invariant symmetric forms {ds}, antisymmetric {da}")
print("  (representation count: V = (0,0)+(1,1); Lambda^2 V = (1,1)+(1,0)+(0,1)+(2,1)+(1,2): no singlet)")
assert ds == 2 and da == 0

# ---------------------------------------------------------------------------------------------- L2b
print("=" * 110)
print("L2b  elementary PS multiplets of the soldered theory (record NOTE section 2.1) and delta(b_L - b_4)")
INV = [("Phi (1+54) from sigma", [("1", "1", "1", 0.5), ("20p", "1", "1", 0.5), ("1", "3", "3", 0.5)]),
       ("126 (complex)", [("6", "1", "1", 1), ("10", "3", "1", 1), ("10", "1", "3", 1), ("15", "2", "2", 1)]),
       ("10 (real) / complex", [("6", "1", "1", 0.5), ("1", "2", "2", 0.5)]),
       ("T = sigma(g) (two-composite variant only; real 10)", [("6", "1", "1", 0.5), ("1", "2", "2", 0.5)])]
b0, _ = A.coeffs([], [])
for name, parts in INV:
    for p in parts:
        b, _ = A.coeffs([], [p])
        print(f"  {name:50s} {str(p[:3]):18s} {'real' if p[3] == 0.5 else 'cplx'}: "
              f"delta(b_L - b_4) = {str((b[1] - b0[1]) - (b[0] - b0[0])):>6s}")
print("  no (15,1,1) and no (10,1,1) anywhere: the only light colour multiplet with a large M_U lever is the 20'")

# ---------------------------------------------------------------------------------------------- L3a
print("=" * 110)
print("L3a  one-loop gauge CW Hessian on the full 20' and (1,3,3) subspaces (Landau gauge, MS-bar, mu = M_X)")
gens = []
for i, j in itertools.combinations(range(10), 2):
    T = np.zeros((10, 10), complex); T[i, j] = 1j / math.sqrt(2); T[j, i] = -1j / math.sqrt(2)   # Hermitian
    gens.append(T)


def vcw(Phi, g, mu2):
    C = [T @ Phi - Phi @ T for T in gens]
    M2 = g * g * np.real(np.array([[np.trace(Ci.conj().T @ Cj) for Cj in C] for Ci in C]))
    m2 = np.linalg.eigvalsh(M2)
    m2 = m2[m2 > 1e-12 * m2.max()]
    return 3 / (64 * PI ** 2) * np.sum(m2 ** 2 * (np.log(m2 / mu2) - 5 / 6))


a_, b_, g = 0.8, 1.7, 0.55
Phi0 = np.diag([a_] * 6 + [-b_] * 4).astype(complex)
MX2 = g * g * (a_ + b_) ** 2


def sub_basis(lo, n):
    """orthonormal (Frobenius) basis of traceless symmetric n x n matrices embedded at block offset lo."""
    out = []
    for i in range(n):
        for j in range(i, n):
            m = np.zeros((10, 10))
            if i == j:
                continue
            m[lo + i, lo + j] = m[lo + j, lo + i] = 1 / math.sqrt(2)
            out.append(m)
    diag = []
    for k in range(1, n):
        m = np.zeros((10, 10))
        for i in range(k):
            m[lo + i, lo + i] = 1.0
        m[lo + k, lo + k] = -k
        out.append(m / np.linalg.norm(m))
    return out


def hessian(basis, mu2, h=2e-3):
    n = len(basis)
    Hm = np.zeros((n, n))
    v0 = vcw(Phi0, g, mu2)
    for i in range(n):
        for j in range(i, n):
            if i == j:
                Hm[i, i] = (vcw(Phi0 + h * basis[i], g, mu2) - 2 * v0 + vcw(Phi0 - h * basis[i], g, mu2)) / h ** 2
            else:
                pp = vcw(Phi0 + h * (basis[i] + basis[j]), g, mu2)
                mm = vcw(Phi0 - h * (basis[i] + basis[j]), g, mu2)
                pm = vcw(Phi0 + h * (basis[i] - basis[j]), g, mu2)
                mp = vcw(Phi0 - h * (basis[i] - basis[j]), g, mu2)
                Hm[i, j] = Hm[j, i] = (pp + mm - pm - mp) / (4 * h * h)
    return np.linalg.eigvalsh(Hm)


B20 = sub_basis(0, 6)
B133 = sub_basis(6, 4)
e20 = hessian(B20, MX2)
e133 = hessian(B133, MX2)
print(f"  20' : {len(B20)} directions, eigenvalues / (g^2 M_X^2/16pi^2) in [{e20.min() / (g * g * MX2 / (16 * PI ** 2)):.5f}, "
      f"{e20.max() / (g * g * MX2 / (16 * PI ** 2)):.5f}] (record: 12)")
print(f"  (1,3,3): {len(B133)} directions, eigenvalues / (g^2 M_X^2/16pi^2) in "
      f"[{e133.min() / (g * g * MX2 / (16 * PI ** 2)):.5f}, {e133.max() / (g * g * MX2 / (16 * PI ** 2)):.5f}] (record: 18)")

print("=" * 110)
print("L3b  scale dependence of the gauge-loop 20' mass^2 (in units 12 g^2 M_X^2/16pi^2)")
for fac in (0.5, 1.0, math.exp(1 / 6), 2.0):
    e = hessian(B20[:1], MX2 * fac ** 2)[0] / (12 * g * g * MX2 / (16 * PI ** 2))      # mu = fac * M_X
    print(f"  mu = {fac:6.4f} M_X: {e:+.4f}  (analytic 1 + 3 ln(M_X^2/mu^2) = {1 + 3 * math.log(1 / fac ** 2):+.4f})")
L = 2 * math.log(2.435e18 / 5.06e15)
print(f"  Wilsonian: with the tree quartics fixed at mu = Mbar_Pl, ln(M_X^2/mu^2) = {-L:.2f} and |1 + 3 ln| = "
      f"{abs(1 - 3 * L):.1f} times the record's floor in mass^2 (sign negative), i.e. |m_20'| ~ "
      f"{math.sqrt(abs(1 - 3 * L)) * math.sqrt(12) / (4 * PI):.3f} g M_X")

# ---------------------------------------------------------------------------------------------- L1' with the audit rate
print("=" * 110)
print("L1'  requirement with the audit rate (lattice W0 2022 and 2017; Fierz factor; X'; computed A factors)")
HBAR, YR = 6.582119569e-25, 3.15576e7
MP, MPI0, VUD, MZ = 0.938272, 0.134977, 0.97367, 91.1876
I = E.INPUTS
cp = E.buttazzo_couplings(I["Mt"], I["Mh"], I["alphas"], I["MW"])
y0 = [cp["g1"], cp["g2"], cp["g3"], cp["yt"], cp["lam"]]
t0 = math.log(I["Mt"])
up = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=2), (t0, math.log(1e17)), y0, method="DOP853", rtol=1e-11,
               atol=1e-13, dense_output=True)
dn = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=2), (t0, math.log(MZ)), y0, method="DOP853", rtol=1e-11,
               atol=1e-13, dense_output=True)
smg = (lambda t: up.sol(t) if t >= t0 else dn.sol(t))
tR = brentq(lambda t: 1 / smg(t)[0] ** 2 - 0.6 / smg(t)[1] ** 2 - 0.4 / smg(t)[2] ** 2, math.log(1e11),
            math.log(1e16), xtol=1e-12)
mR = math.exp(tR)
yR = smg(tR)
Ii = [quad(lambda t: smg(t)[i] ** 2 / (4 * PI), math.log(MZ), tR, limit=200)[0] for i in range(3)]
ASD = {"ec": math.exp((2.3 * Ii[0] + 4.5 * Ii[1] + 4 * Ii[2]) / (4 * PI)),
       "e": math.exp((1.1 * Ii[0] + 4.5 * Ii[1] + 4 * Ii[2]) / (4 * PI))}
A_L = 1.2418                                   # i3 (one-loop gamma, two-loop alpha_s)


def cross_steps(base, extras):
    pend = sorted((math.log(m), rep) for rep, m in extras)
    active = list(base)
    while pend and pend[0][0] <= tR + 1e-12:
        active.append(pend.pop(0)[1])
    y, t, i4, iL = [yR[2], yR[1], yR[1], yR[3]], tR, 0.0, 0.0

    def ev(t, y, *a):
        return y[0] - y[1]
    ev.terminal = True
    while True:
        t_next = pend[0][0] if pend else math.log(2.435e18)
        b, B = A.as_float(*A.coeffs(A.FERMIONS_PS, active))
        s = solve_ivp(A.ps_rhs_indep, (t, t_next), y, args=(b, B, 2, True), method="DOP853", rtol=1e-11, atol=1e-13,
                      events=[ev], dense_output=True)
        tend = s.t_events[0][0] if s.t_events[0].size else s.t[-1]
        i4 += quad(lambda u: s.sol(u)[0] ** 2 / (4 * PI), t, tend, limit=200)[0]
        iL += quad(lambda u: s.sol(u)[1] ** 2 / (4 * PI), t, tend, limit=200)[0]
        if s.t_events[0].size:
            gU = s.y_events[0][0][0]
            aps = math.exp((7.5 * i4 + 9.0 * iL) / (4 * PI))
            return math.exp(tend), gU * gU / (4 * PI), aps
        y, t = list(s.y[:, -1]), t_next
        active.append(pend.pop(0)[1])


def mstar(aU, aps, w0):
    g2M2 = 4 * PI * aU / 1e32
    br = (ASD["ec"] * (1 + VUD ** 2)) ** 2 + (ASD["e"] * (1 + VUD ** 2)) ** 2
    G = MP / (32 * PI) * (1 - (MPI0 / MP) ** 2) ** 2 * A_L ** 2 * w0 ** 2 * g2M2 ** 2 * aps ** 2 * br
    return 1e16 * (2.4e34 / (HBAR / G / YR)) ** 0.25


R15 = ("15", "1", "1", 0.5)
R20 = ("20p", "1", "1", 0.5)
CASES = {"(a) both at r m_R": lambda r: [(R15, r * mR), (R20, r * mR)],
         "(b1) 20' at m_R, 15 at r m_R": lambda r: [(R15, r * mR), (R20, mR)],
         "(b2) 15 at m_R, 20' at r m_R": lambda r: [(R15, mR), (R20, r * mR)]}
for wlab, w0 in (("2022", 0.159 / math.sqrt(2)), ("2017", 0.131)):
    print(f"  W0 {wlab} = {w0:.4f} GeV^2")
    for cname, f in CASES.items():
        def ratio(lnr):
            MU, aU, aps = cross_steps(A.BASE["K2"], f(math.exp(lnr)))
            return MU / mstar(aU, aps, w0)
        r1 = ratio(0.0)
        if r1 > 1:
            rmax = math.exp(brentq(lambda x: ratio(x) - 1, 0.0, math.log(100.0), xtol=1e-10))
            extra = f"r_max = {rmax:.3f} (record {'1.57' if cname.startswith('(a)') else ('4.04' if 'b1' in cname else '1.95')})"
            if "b2" in cname:
                MU, aU, aps = cross_steps(A.BASE["K2"], f(rmax))
                m_nat = math.sqrt(12) / (4 * PI) * math.sqrt(4 * PI * aU) * MU
                extra += f"; natural m_20' >= {m_nat:.3e}, required <= {rmax * mR:.3e}: 1 in {(m_nat / (rmax * mR)) ** 2:.0f}"
        else:
            extra = "no MARGINAL edge: EXCLUDED already at r = 1"
        print(f"    {cname:30s}: M_U/M_* at r = 1 is {r1:.3f}; {extra}")
MU, aU, aps = cross_steps(A.BASE["K2"], [(R20, mR)])
print(f"  soldered theory's own best case K2 + X3 (20' at m_R, no 15): M_U/M_* = {MU / mstar(aU, aps, 0.159 / math.sqrt(2)):.3f} "
      f"(2022), {MU / mstar(aU, aps, 0.131):.3f} (2017); record 0.663")
