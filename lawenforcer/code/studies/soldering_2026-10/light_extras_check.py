"""Check L of NOTE.md section 6 (9 Oct 2026): can the (15,1,1) and (20',1,1) extras be light?

L1 requirement: M_U / M_* against the extras' masses (two-loop Pati-Salam running; each extra enters as a step
   function at its mass, no threshold corrections). The B-check engine is reused unchanged:
   ../fourteen_directions_2026-10/so10_unification_check.py is executed for its definitions (print silenced), so its
   couplings at m_R, coefficient formula, RGEs and proton-decay formula are the ones of section B2 of that note.
L2 supply: Lorentz-invariant bilinear forms on V = Sym^2(R^4), symmetric and antisymmetric.
L3 natural size: one-loop gauge Coleman-Weinberg Hessian along the 20' and (1,3,3) at Phi0 = diag(a 1_6, -b 1_4).
"""
import hashlib
import itertools
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
SO10 = HERE.parent / "fourteen_directions_2026-10" / "so10_unification_check.py"
src = SO10.read_text(encoding="utf-8")
cut = src.index('print("B   results')
RECONF = 'sys.stdout.reconfigure(newline="\\n")'
assert src[:cut].count(RECONF) == 1
ns = {"__file__": str(SO10), "__name__": "so10_unification_check_definitions", "print": lambda *a, **k: None}
exec(compile(src[:cut].replace(RECONF, "pass"), str(SO10), "exec"), ns)
sys.stdout.reconfigure(newline="\n")

E, np = ns["E"], ns["np"]
solve_ivp, brentq = ns["solve_ivp"], ns["brentq"]
coeffs, ps_rhs, crossing = ns["coeffs"], ns["ps_rhs"], ns["crossing"]
tau_years, M_star = ns["tau_years"], ns["M_star"]
BASE, EXTRA = ns["BASE"], ns["EXTRA"]
tR, mR, g2R, g3R, ytR = ns["tR"], ns["mR"], ns["g2R"], ns["g3R"], ns["ytR"]
PI = math.pi
SCRIPTS = HERE.parents[1] / "scripts"
print("so10_unification_check.py sha256", hashlib.sha256(SO10.read_bytes()).hexdigest())
print("pt_engine.py sha256             ", hashlib.sha256((SCRIPTS / "pt_engine.py").read_bytes()).hexdigest())
print(f"m_R = {mR:.6e} GeV; at m_R: g4 = g3 = {g3R:.6f}, gL = gR = g2 = {g2R:.6f}, y_t = {ytR:.6f}")

R15 = ("15", "1", "1", 0.5)       # real (15,1,1)
R20 = ("20p", "1", "1", 0.5)      # real (20',1,1), from the 54
R133 = ("1", "3", "3", 0.5)       # real (1,3,3), from the 54


def crossing_thr(base, extras, loops=2):
    """g4 = gL crossing with extras entering above their masses: extras = [(rep, mass), ...]."""
    t_end = math.log(E.MPL_RED)
    pend = sorted((math.log(m), rep) for rep, m in extras)
    active = list(base)
    while pend and pend[0][0] <= tR + 1e-12:
        active.append(pend.pop(0)[1])

    def ev_cross(t, y, *a):
        return y[0] - y[1]
    ev_cross.terminal = True

    def ev_np(t, y, *a):
        return math.sqrt(4 * PI) - max(abs(y[0]), abs(y[1]), abs(y[2]))
    ev_np.terminal = True
    y, t = [g3R, g2R, g2R, ytR], tR
    while True:
        t_next = min(pend[0][0], t_end) if pend else t_end
        b, B = coeffs(E.FERMIONS_PS, active)
        sol = solve_ivp(ps_rhs, (t, t_next), y, args=(b, B, loops), method="DOP853", rtol=1e-11, atol=1e-13,
                        events=[ev_cross, ev_np])
        if sol.t_events[0].size:
            gU = sol.y_events[0][0][0]
            return dict(MU=math.exp(sol.t_events[0][0]), aU=gU * gU / (4 * PI), status="ok")
        if sol.t_events[1].size:
            return dict(MU=float("nan"), aU=float("nan"), status="NONPERTURBATIVE")
        if not pend or t_next >= t_end:
            return dict(MU=float("nan"), aU=float("nan"), status="no crossing")
        y, t = list(sol.y[:, -1]), t_next
        active.append(pend.pop(0)[1])


def summary(res):
    if res["status"] != "ok":
        return res["status"], float("nan"), float("nan"), float("nan")
    ms = M_star(res["aU"])
    return "ok", res["MU"] / ms, ms, tau_years(res["MU"], res["aU"])


def lab(ratio):
    return "CLEARS" if ratio >= 2 else ("MARGINAL" if ratio >= 1 else "EXCLUDED")


print("=" * 118)
print("controls: r = 1 against section B2 of the 14-direction note (M_U two-loop: K2 1.35e15, K2+X3 3.32e15, "
      "K2+X5 1.69e15, K2+X6 6.20e15)")
for name, ext in (("K2", []), ("K2+X3", [R20]), ("K2+X5", [R20, R133]), ("K2+X6", [R15, R20])):
    r_thr = crossing_thr(BASE["K2"], [(rep, mR) for rep in ext])
    r_ref = crossing(BASE["K2"] + ext)
    st, ratio, ms, tau = summary(r_thr)
    print(f"  {name:6s}: step-function engine M_U = {r_thr['MU']:.4e} (B-engine {r_ref['MU']:.4e}, rel diff "
          f"{abs(r_thr['MU'] / r_ref['MU'] - 1):.1e}); 1/alpha_U = {1 / r_thr['aU']:.2f}; M_U/M_* = {ratio:.3f}; "
          f"tau_p = {tau:.2e} yr; {lab(ratio)}")
    assert abs(r_thr["MU"] / r_ref["MU"] - 1) < 1e-6

print("=" * 118)
print("L1  requirement: K2 + real (15,1,1) + real (20',1,1), masses as multiples r of m_R")
CASES = {
    "(a) both at r m_R": lambda r: [(R15, r * mR), (R20, r * mR)],
    "(b1) 20' at m_R, 15 at r m_R": lambda r: [(R15, r * mR), (R20, mR)],
    "(b2) 15 at m_R, 20' at r m_R": lambda r: [(R15, mR), (R20, r * mR)],
}
RGRID = (1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 5.0, 10.0, 30.0, 100.0)
rmax = {}
for cname, f in CASES.items():
    print(f"  {cname}")
    for r in RGRID:
        st, ratio, ms, tau = summary(crossing_thr(BASE["K2"], f(r)))
        print(f"      r = {r:7.2f}: M_U/M_* = {ratio:.3f}, tau_p = {tau:.2e} yr  {lab(ratio)}")

    def g(lnr):
        return summary(crossing_thr(BASE["K2"], f(math.exp(lnr))))[1] - 1.0
    g0, g1 = g(0.0), g(math.log(100.0))
    if g0 > 0 > g1:
        rmax[cname] = math.exp(brentq(g, 0.0, math.log(100.0), xtol=1e-10))
        res = crossing_thr(BASE["K2"], f(rmax[cname]))
        print(f"      MARGINAL edge: r_max = {rmax[cname]:.4f} (extra mass {rmax[cname] * mR:.3e} GeV; "
              f"M_U there {res['MU']:.3e} GeV; M_U / (r_max m_R) = {res['MU'] / (rmax[cname] * mR):.1f})")
    else:
        rmax[cname] = float("nan")
        print(f"      no MARGINAL edge in [1, 100]: M_U/M_* - 1 = {g0:+.3f} at r = 1, {g1:+.3f} at r = 100")
print("  the soldered theory alone supplies at most the 20' (the 15 is not in it, L2): best case K2 + X3 above")

print("=" * 118)
print("L2  supply: Lorentz-invariant bilinear forms on V = Sym^2(R^4)")
eta4 = np.diag([1.0, -1.0, -1.0, -1.0])
basis = []
for i in range(4):
    for j in range(i, 4):
        Eb = np.zeros((4, 4)); Eb[i, j] = Eb[j, i] = 1.0
        if i != j:
            Eb /= np.sqrt(2)
        basis.append(Eb)


def vec(h):
    return np.array([np.sum(bb * h) for bb in basis])


def drho(l):
    return np.array([vec(l @ bb + bb @ l.T) for bb in basis]).T


lor = []
for (i, j) in itertools.combinations(range(4), 2):
    for s in (1.0, -1.0):
        l = np.zeros((4, 4)); l[i, j] = 1.0; l[j, i] = s
        if np.allclose(l @ eta4 + eta4 @ l.T, 0):
            lor.append(l)
D = [drho(l) for l in lor]


def invariant_dim(mats):
    rows = []
    for Dl in D:
        rows.append(np.array([(Dl.T @ A + A @ Dl).ravel() for A in mats]).T)
    M = np.vstack(rows)
    return len(mats) - np.linalg.matrix_rank(M, tol=1e-9), M


sym, asym = [], []
for i in range(10):
    for j in range(i, 10):
        A = np.zeros((10, 10)); A[i, j] = A[j, i] = 1.0
        sym.append(A)
        if i != j:
            A = np.zeros((10, 10)); A[i, j], A[j, i] = 1.0, -1.0
            asym.append(A)
ds, _ = invariant_dim(sym)
da, _ = invariant_dim(asym)
print(f"  {len(lor)} Lorentz generators; invariant symmetric forms: {ds} (tr(hk) and tr h tr k); "
      f"invariant antisymmetric forms: {da}")
print("  => quadratic Lorentz-scalar composites of sigma are symmetric (1 + 54); none is in the 45, so no (15,1,1)")
print("  (polynomials in the single symmetric matrix Phi are symmetric and commute with Phi: no 45 from Phi either)")

print("=" * 118)
print("L3  natural size: one-loop gauge Coleman-Weinberg masses of the 20' and (1,3,3) when the tree potential is flat")
Tn = []
for i, j in itertools.combinations(range(10), 2):
    T = np.zeros((10, 10)); T[i, j], T[j, i] = 1 / np.sqrt(2), -1 / np.sqrt(2)
    Tn.append(T)


def Vcw(Phi, g, mu2):
    C = [T @ Phi - Phi @ T for T in Tn]
    M2 = g * g * np.array([[np.sum(Ci * Cj) for Cj in C] for Ci in C])
    m2 = np.linalg.eigvalsh(M2)
    m2 = m2[m2 > 1e-14 * max(1.0, m2.max())]
    return 3 / (64 * PI ** 2) * np.sum(m2 ** 2 * (np.log(m2 / mu2) - 5.0 / 6.0))


a_, b_, gg = 1.0, 1.5, 0.6
Phi0 = np.diag([a_] * 6 + [-b_] * 4)
MX2 = gg * gg * (a_ + b_) ** 2
dirs = {}
d = np.zeros((10, 10)); d[0, 0], d[1, 1] = 1 / np.sqrt(2), -1 / np.sqrt(2); dirs["20' (diagonal)"] = d
d = np.zeros((10, 10)); d[0, 1] = d[1, 0] = 1 / np.sqrt(2); dirs["20' (off-diagonal)"] = d
d = np.zeros((10, 10)); d[6, 6], d[7, 7] = 1 / np.sqrt(2), -1 / np.sqrt(2); dirs["(1,3,3) (diagonal)"] = d
d = np.zeros((10, 10)); d[6, 7] = d[7, 6] = 1 / np.sqrt(2); dirs["(1,3,3) (off-diagonal)"] = d
analytic = {"20'": 12 * gg * gg * MX2 / (16 * PI ** 2), "(1,3,3)": 18 * gg * gg * MX2 / (16 * PI ** 2)}
for name, dd in dirs.items():
    vals = []
    for h in (1e-3, 5e-4):
        vals.append((Vcw(Phi0 + h * dd, gg, MX2) - 2 * Vcw(Phi0, gg, MX2) + Vcw(Phi0 - h * dd, gg, MX2)) / h ** 2)
    key = "20'" if name.startswith("20'") else "(1,3,3)"
    print(f"  {name:22s}: m^2 = {vals[0]:.6e} (h = 1e-3), {vals[1]:.6e} (h = 5e-4); analytic {analytic[key]:.6e}; "
          f"m / M_X = {math.sqrt(vals[1] / MX2):.4f}")
c20 = math.sqrt(12) / (4 * PI)
print(f"  m_20' = sqrt(12)/(4 pi) g M_X = {c20:.4f} g M_X;  m_(1,3,3) = sqrt(18)/(4 pi) g M_X = {math.sqrt(18) / (4 * PI):.4f} g M_X")

print("=" * 118)
print("L3b tuning needed for the 20' (case (b2): 15 at m_R, 20' at r m_R, at the MARGINAL edge)")
rb2 = rmax["(b2) 15 at m_R, 20' at r m_R"]
if rb2 == rb2:
    res = crossing_thr(BASE["K2"], CASES["(b2) 15 at m_R, 20' at r m_R"](rb2))
    gU = math.sqrt(4 * PI * res["aU"])
    m_nat = c20 * gU * res["MU"]
    m_req = rb2 * mR
    tune = (m_nat / m_req) ** 2
    print(f"  g_U = {gU:.4f}, M_U = {res['MU']:.3e} GeV: natural m_20' >= {m_nat:.3e} GeV; required <= {m_req:.3e} GeV; "
          f"mass^2 cancellation needed: 1 in {tune:.0f}")
else:
    tune = float("inf")
    print("  no MARGINAL edge for case (b2): the 20' cannot be heavy enough to be natural at any r >= 1")

print("=" * 118)
supplied = da > 0
grade20 = "NATURAL" if tune <= 10 else "TUNED"
overall = "UNSUPPLIED" if not supplied else grade20
print(f"VERDICT: (15,1,1) {'SUPPLIED' if supplied else 'UNSUPPLIED'}; (20',1,1) {grade20}; overall {overall}; "
      f"route {'OPEN' if overall == 'NATURAL' else 'CLOSED'}")
