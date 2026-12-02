"""i4_thresholds_dim5.py -- proton-decay audit (29 Oct 2026), links 2 and 3: thresholds and dimension-5 operators.

T1  vector masses at m_R from the (10,1,3) vev (explicit generators): M_LQ / M_WR and M_Z' / M_WR.
T2  one-loop thresholds at m_R (MS-bar, leading log, Hall's formula): every scalar component of the K1 / K2 multiplets
    at m_R gets a mass log-uniform in [m_R/kappa, kappa m_R] (kappa = 2, 3); the second Higgs doublet likewise; vectors at
    their T1 masses with the MS-bar constant.  The matching scale mu_R = M_WR is re-solved from the parity condition,
    the PS couplings are re-matched, and M_U is re-found (two-loop PS running).  2000 draws per case.
T3  one-loop thresholds at the 54 scale (matching at mu = M_X, the (6,2,2) vector mass): the 54's real (20',1,1) and
    (1,3,3) at r M_X, r in [0.2, 5] (natural box; L3's one-loop floors are 0.165 and 0.20), and for K1 the 126's
    (15,2,2) and the two (6,1,1) at r in [1/5, 5]; vector constant included.  Extremes and log-uniform draws.
D1  dimension-5 operator (c / M) Tr(F Phi F), Phi = 1 + 54 at Phi0 = diag(a 1_6, -b 1_4): 1/g4^2 = (1 + c a/M)/g^2,
    1/gL^2 = 1/gR^2 = (1 - c b/M)/g^2, so 1/alpha_4 - 1/alpha_L = c (a+b)/(alpha_U M) = c M_X/(g alpha_U M) at mu = M_X
    (M_X = g (a+b) with canonically normalised generators, as in the record's L3).  Required c for M_X = M_* (audit,
    2022 W0), for M = Mbar_Pl and M = M_Pl.
"""
import itertools
import math
import pathlib
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "record_copies"))
import audit_common as A  # noqa: E402
import pt_engine as E  # noqa: E402

sys.stdout.reconfigure(newline="\n")
PI = math.pi
rng = np.random.default_rng(20261029)

# ---------------------------------------------------------------------------------------------- T1 vector masses
print("=" * 110)
print("T1  vector masses from <(10,1,3)> (nu^c nu^c direction), explicit generators")


def su_n_gens(n):
    gens = []
    for i, j in itertools.combinations(range(n), 2):
        m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; gens.append(m)
        m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        gens.append(m / math.sqrt(2 * k * (k + 1)))
    return gens


g4s = su_n_gens(4)
# symmetric tensor rep 10 = Sym^2(4): orthonormal basis e_a e_b (a<b, /sqrt2) and e_a e_a
basis10 = []
for a in range(4):
    for b in range(a, 4):
        m = np.zeros((4, 4)); m[a, b] = m[b, a] = 1.0
        basis10.append(m / np.linalg.norm(m))


def rep10(T):
    R = np.zeros((10, 10), complex)
    for j, Bj in enumerate(basis10):
        img = T @ Bj + Bj @ T.T
        for i, Bi in enumerate(basis10):
            R[i, j] = np.sum(Bi * img)
    return R


T4_10 = [rep10(T) for T in g4s]
s = 1 / math.sqrt(2)
J = [np.array([[0, s, 0], [s, 0, s], [0, s, 0]], complex), np.array([[0, -1j * s, 0], [1j * s, 0, -1j * s], [0, 1j * s, 0]]),
     np.diag([1.0, 0.0, -1.0]).astype(complex)]                  # spin-1, basis T3R = +1, 0, -1
v = np.kron(np.eye(10)[[i for i, Bi in enumerate(basis10) if Bi[3, 3] == 1][0]], np.array([1, 0, 0]))  # nu^c nu^c, T3R = +1
gens = [np.kron(T, np.eye(3)) for T in T4_10] + [np.kron(np.eye(10), Jk) for Jk in J]
cpl = E.buttazzo_couplings(E.INPUTS["Mt"], E.INPUTS["Mh"], E.INPUTS["alphas"], E.INPUTS["MW"])
up = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=2), (math.log(E.INPUTS["Mt"]), math.log(1e17)),
               [cpl["g1"], cpl["g2"], cpl["g3"], cpl["yt"], cpl["lam"]], method="DOP853", rtol=1e-11, atol=1e-13,
               dense_output=True)
fpar = (lambda t: 1 / up.sol(t)[0] ** 2 - 0.6 / up.sol(t)[1] ** 2 - 0.4 / up.sol(t)[2] ** 2)
tR0 = brentq(fpar, math.log(1e11), math.log(1e16), xtol=1e-12)
g1R, g2R, g3R, ytR, _ = up.sol(tR0)
gvec = [g3R] * 15 + [g2R] * 3
M2 = np.array([[2 * gvec[a] * gvec[b] * np.real(v.conj() @ gens[a] @ gens[b] @ v) for b in range(18)] for a in range(18)])
M2 = (M2 + M2.T) / 2
ev_, evec = np.linalg.eigh(M2)
nz = sorted(set(np.round(ev_[ev_ > 1e-10], 10)))
print(f"  at m_R: g4 = {g3R:.5f}, gR = {g2R:.5f}; nonzero vector mass^2 (units v^2): {[round(x, 6) for x in nz]}, "
      f"multiplicities {[int(np.sum(np.abs(ev_ - x) < 1e-8)) for x in nz]}")
# identify by multiplicity: W_R (2), LQ (6), Z' (1)
mult = {x: int(np.sum(np.abs(ev_ - x) < 1e-8)) for x in nz}
MWR2 = [x for x in nz if mult[x] == 2][0]
MLQ2 = [x for x in nz if mult[x] == 6][0]
MZP2 = [x for x in nz if mult[x] == 1][0]
rLQ, rZP = math.sqrt(MLQ2 / MWR2), math.sqrt(MZP2 / MWR2)
print(f"  M_LQ/M_WR = {rLQ:.4f} (analytic g4/gR = {g3R / g2R:.4f}), M_Z'/M_WR = {rZP:.4f} "
      f"(analytic sqrt(3 g4^2/gR^2 + 2) = {math.sqrt(3 * (g3R / g2R) ** 2 + 2):.4f})")

# ---------------------------------------------------------------------------------------------- helpers
W_T = {"LQ": np.array([8 / 5, 0.0, 1.0]), "WR": np.array([6 / 5, 0.0, 0.0])}   # T_i of the real vector reps (b1,b2,b3 order)


def ps_cross(t0, g4, gL, yt, scalars, delta=0.0):
    b, B = A.as_float(*A.coeffs(A.FERMIONS_PS, scalars))

    def ev(t, y, *a):
        return (4 * PI / y[0] ** 2 - 4 * PI / y[1] ** 2) - delta
    ev.terminal = True
    sol = solve_ivp(A.ps_rhs_indep, (t0, math.log(2.435e18)), [g4, gL, gL, yt], args=(b, B, 2, True),
                    method="DOP853", rtol=1e-10, atol=1e-12, events=[ev], dense_output=True)
    if not sol.t_events[0].size:
        return None
    return dict(MU=math.exp(sol.t_events[0][0]), g=sol.y_events[0][0][0], sol=sol, tU=sol.t_events[0][0])


def heavy_components(content):
    """Scalar SM components at m_R (Goldstones and the light SM doublet removed)."""
    comps = []
    for (r4, rL, rR, n) in A.BASE[content]:
        cs = A.sm_components(r4, rL, rR, float(n))
        if (r4, rL, rR) == ("10", "1", "3"):
            # eaten: (1,1)_-1, (3,1)_2/3, Im (1,1)_0 ; physical Re (1,1)_0 = half a complex singlet (no gauge charge)
            cs = [c for c in cs if not ((c["r3"] == "1" and abs(c["Y"] + 1) < 1e-9) or (c["r3"] == "3" and abs(c["Y"] - 2 / 3) < 1e-9))]
        if (r4, rL, rR) == ("1", "2", "2"):
            cs = cs[1:]                     # one complex doublet is the SM Higgs (stays in the SM running)
        comps += cs
    return comps


def threshold_run(content, logm):
    """logm: ln(M_S/mu_R) per heavy scalar component; vectors at T1 masses.  Returns M_U."""
    comps = heavy_components(content)
    D = np.zeros(3)                         # Delta(1/alpha_i), i = 1, 2, 3 (SM, GUT-normalised)
    for c, lm in zip(comps, logm):
        D += -A.comp_b(c) / (2 * PI) * lm
    for key, r in (("LQ", rLQ), ("WR", 1.0)):
        D += -W_T[key] / (12 * PI) * (1 - 21 * math.log(r))
    # matching scale mu_R from 1/a1 - D1 = 0.6 (1/a2 - D2) + 0.4 (1/a3 - D3)

    def f(t):
        a = 4 * PI / up.sol(t)[:3] ** 2
        return (a[0] - D[0]) - 0.6 * (a[1] - D[1]) - 0.4 * (a[2] - D[2])
    tR = brentq(f, math.log(1e11), math.log(1e16), xtol=1e-12)
    a = 4 * PI / up.sol(tR)[:3] ** 2
    g4 = math.sqrt(4 * PI / (a[2] - D[2]))
    gL = math.sqrt(4 * PI / (a[1] - D[1]))
    r = ps_cross(tR, g4, gL, up.sol(tR)[3], A.BASE[content])
    return math.exp(tR), r["MU"]


print("=" * 110)
print("T2  thresholds at m_R: spread of m_R and M_U (2000 draws, log-uniform component masses)")
for content in ("K1", "K2"):
    n = len(heavy_components(content))
    mr0, mu0 = threshold_run(content, np.zeros(n))
    print(f"  {content}: {n} heavy scalar components; all at mu_R (vectors at T1 masses): m_R = {mr0:.3e}, "
          f"M_U = {mu0:.3e}")
    for kappa in (2.0, 3.0):
        out = []
        for _ in range(2000):
            lm = rng.uniform(-math.log(kappa), math.log(kappa), n)
            out.append(threshold_run(content, lm))
        out = np.array(out)
        q = np.quantile(out[:, 1] / mu0, [0.05, 0.5, 0.95])
        qr = np.quantile(out[:, 0] / mr0, [0.05, 0.5, 0.95])
        print(f"    kappa = {kappa}: m_R/m_R0 5-50-95 % = {qr[0]:.3f} {qr[1]:.3f} {qr[2]:.3f};  M_U/M_U0 = "
              f"{q[0]:.3f} {q[1]:.3f} {q[2]:.3f};  max {np.max(out[:, 1] / mu0):.3f}")
    # most favourable corner: each component at the end of the box that raises M_U (sign by finite difference)
    best = np.zeros(n)
    for k in range(n):
        e = np.zeros(n); e[k] = math.log(3.0)
        best[k] = math.log(3.0) if threshold_run(content, e)[1] > mu0 else -math.log(3.0)
    print(f"    most favourable corner of the kappa = 3 box: M_U/M_U0 = {threshold_run(content, best)[1] / mu0:.3f}")

# ---------------------------------------------------------------------------------------------- T3 GUT thresholds
print("=" * 110)
print("T3  thresholds at the 54 scale (matching at M_X): Delta_4L = -(1/2pi) sum (b4 - bL)_S ln r_S + vector constant")
VEC_CONST = -(4.0 - 6.0) / (12 * PI)      # Delta_4 - Delta_L from -T_i(V)/(12 pi), T_4 = 4, T_L = 6 for the (6,2,2)
DB = {"20p": 4 / 3, "133": -1.0, "15_22": 1 / 3, "6": 1 / 3}  # (b4 - bL) of the real 20', real (1,3,3), cplx (15,2,2), cplx (6,1,1)


def gut_run(content, logr):
    d = VEC_CONST - sum(DB[k] * logr.get(k, 0.0) for k in DB) / (2 * PI)
    return ps_cross(tR0, g3R, g2R, ytR, A.BASE[content], delta=d), d


for content in ("K1", "K2"):
    base = gut_run(content, {})[0]["MU"]
    heavy = ["20p", "133"] + (["15_22", "6", "6"] if content == "K1" else [])
    lo, hi = math.log(0.2), math.log(5.0)
    if content == "K1":      # the 126's (15,2,2) and the two (6,1,1) are heavy (at the 54 scale) in K1
        fav = {"20p": lo, "133": hi, "15_22": lo, "6": 2 * lo}
        unf = {"20p": hi, "133": lo, "15_22": hi, "6": 2 * hi}
    else:                    # in K2 they sit at m_R already
        fav = {"20p": lo, "133": hi}
        unf = {"20p": hi, "133": lo}
    rf, df = gut_run(content, fav)
    ru, du = gut_run(content, unf)
    samp = []
    for _ in range(2000):
        lr = {"20p": rng.uniform(lo, hi), "133": rng.uniform(lo, hi)}
        if content == "K1":
            lr["15_22"] = rng.uniform(lo, hi)
            lr["6"] = rng.uniform(lo, hi) + rng.uniform(lo, hi)
        samp.append(gut_run(content, lr)[0]["MU"] / base)
    q = np.quantile(samp, [0.05, 0.5, 0.95])
    print(f"  {content}: all heavy states at M_X (vector constant only): M_X = {base:.3e}")
    print(f"    favourable corner (20' at M_X/5, (1,3,3) at 5 M_X{', 126/10 pieces at M_X/5' if content == 'K1' else ''}): "
          f"Delta_4L = {df:+.3f}, M_X = {rf['MU']:.3e} (x {rf['MU'] / base:.2f})")
    print(f"    unfavourable corner: Delta_4L = {du:+.3f}, M_X = {ru['MU']:.3e} (x {ru['MU'] / base:.2f})")
    print(f"    log-uniform draws: M_X/M_X0 5-50-95 % = {q[0]:.3f} {q[1]:.3f} {q[2]:.3f}")
# record-style 'vector constant' alone vs step function
r0 = ps_cross(tR0, g3R, g2R, ytR, A.BASE["K2"])["MU"]
print(f"  vector MS-bar constant alone moves K2's M_X from {r0:.4e} to {gut_run('K2', {})[0]['MU']:.4e} "
      f"(x {gut_run('K2', {})[0]['MU'] / r0:.3f})")

# ---------------------------------------------------------------------------------------------- D1 dimension five
print("=" * 110)
print("D1  dimension-5 Tr(F Phi F): coefficient c needed for M_X = M_* (audit, 2022 W0; from i3 for each content)")
MSTAR = {"K0": 5.123e15, "K1": 5.347e15, "K2": 5.645e15, "K3": 5.577e15, "K2+X3": 5.861e15, "K1+X3": 5.438e15}
for content, ms in MSTAR.items():
    sc = A.contents()[content]
    b, B = A.as_float(*A.coeffs(A.FERMIONS_PS, sc))
    sol = solve_ivp(A.ps_rhs_indep, (tR0, math.log(2.435e18)), [g3R, g2R, g2R, ytR], args=(b, B, 2, True),
                    method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
    t = math.log(ms)
    g4, gL = sol.sol(t)[0], sol.sol(t)[1]
    d = 4 * PI / g4 ** 2 - 4 * PI / gL ** 2          # needed 1/alpha_4 - 1/alpha_L at mu = M_*
    gbar = math.sqrt(2 / (1 / g4 ** 2 + 1 / gL ** 2))
    aU = gbar ** 2 / (4 * PI)
    cbar = d * gbar * aU * 2.435e18 / ms
    cpl_ = d * gbar * aU * 1.22e19 / ms
    print(f"  {content:6s}: needs 1/a4 - 1/aL = {d:+.3f} at M_* = {ms:.3e};  c = {cbar:6.2f} (M = Mbar_Pl), "
          f"{cpl_:6.1f} (M = M_Pl);  one unit of c (Mbar_Pl) moves ln M_X by about "
          f"{(ms / (gbar * aU * 2.435e18)) / ((b[1] - b[0]) / (2 * PI)):.3f} (one-loop slope)")
print("  sign: c > 0 (SU(4) block weakened relative to SU(2)s at M_X) raises M_X; c < 0 lowers it.")
