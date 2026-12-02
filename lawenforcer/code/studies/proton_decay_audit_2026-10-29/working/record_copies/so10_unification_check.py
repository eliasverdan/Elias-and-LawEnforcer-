"""Section B of NOTE.md (9 Oct 2026): the SO(10) unification scale M_U (g4 = gL = gR) for bundle-consistent
Pati-Salam content, against the proton-decay bound.

Uses scripts/pt_engine.py unchanged (its SM two-loop RGEs, Buttazzo inputs and general PS coefficient formula); its
protocol start-up is not called, because this check is not part of that protocol. The coefficient formula is copied
here with one added representation, (20',1,1), and control c1 checks the copy against the engine.
"""
import hashlib
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE  # AUDIT COPY: the adapted pt_engine.py sits next to this copy
sys.path.insert(0, str(SCRIPTS))
import pt_engine as E  # noqa: E402  (puts scripts/_deps on sys.path)
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

sys.stdout.reconfigure(newline="\n")
PI = math.pi
K1 = 1.0 / (16 * PI * PI)
print("pt_engine sha256", hashlib.sha256((SCRIPTS / "pt_engine.py").read_bytes()).hexdigest())

# ------------------------------------------------------------------------------------------------------------------
# coefficient formula (copy of E.ps_gauge_coeffs) with an extended SU(4) table
# ------------------------------------------------------------------------------------------------------------------
SU4X = dict(E.SU4R)
SU4X["20p"] = (20, 8.0, 6.0)          # (dim, Dynkin index T, Casimir C2) of the 20' = [0,2,0]
SU2X = dict(E.SU2R)
CG = E.CG_PS


def coeffs(fermions, scalars):
    b = np.array([-11.0 / 3.0 * c for c in CG])
    bab = np.diag([-34.0 / 3.0 * c * c for c in CG])
    for kind, lst in (("F", fermions), ("S", scalars)):
        for (r4, rL, rR, mult) in lst:
            data = (SU4X[r4], SU2X[rL], SU2X[rR])
            dims = [d[0] for d in data]
            S2 = [data[a][1] * np.prod([dims[c] for c in range(3) if c != a]) for a in range(3)]
            C2 = [d[2] for d in data]
            for a in range(3):
                if kind == "F":
                    b[a] += mult * 2.0 / 3.0 * S2[a]
                    bab[a, a] += mult * (2 * C2[a] + 10.0 / 3.0 * CG[a]) * S2[a]
                else:
                    b[a] += mult * 1.0 / 3.0 * S2[a]
                    bab[a, a] += mult * (4 * C2[a] + 2.0 / 3.0 * CG[a]) * S2[a]
                for c in range(3):
                    if c != a:
                        bab[a, c] += mult * (2.0 if kind == "F" else 4.0) * C2[c] * S2[a]
    return b, bab


print("=" * 118)
print("c1  coefficient formula: copy vs engine; MENU-LR value")
for name, c in E.CONTENTS.items():
    b0, B0 = E.ps_gauge_coeffs(E.FERMIONS_PS, c["scalars"])
    b1, B1 = coeffs(E.FERMIONS_PS, c["scalars"])
    print(f"  engine content {name:9s}: max |b diff| {np.max(np.abs(b0 - b1)):.1e}, max |bab diff| {np.max(np.abs(B0 - B1)):.1e}")
    assert np.max(np.abs(b0 - b1)) < 1e-12 and np.max(np.abs(B0 - B1)) < 1e-12

H = ("1", "2", "2", 1)
S15 = ("15", "2", "2", 1)
T_R = ("10", "1", "3", 1)
T_L = ("10", "3", "1", 1)
SIX2 = ("6", "1", "1", 2)
BASE = {
    "K0": [],
    "K1": [H, T_R, T_L],
    "K2": [H, S15, T_R, T_L, SIX2],
    "K3": [H, T_R, T_L, S15],
}
EXTRA = {
    "X1": [("15", "1", "1", 0.5)],
    "X2": [("15", "1", "1", 1)],
    "X3": [("20p", "1", "1", 0.5)],
    "X4": [("1", "3", "3", 0.5)],
    "X5": [("20p", "1", "1", 0.5), ("1", "3", "3", 0.5)],
    "X6": [("15", "1", "1", 0.5), ("20p", "1", "1", 0.5)],
}
bK2, _ = coeffs(E.FERMIONS_PS, BASE["K2"])
print(f"  K2 one-loop b = {np.round(bK2, 6)}  (expected 4/3, 26/3, 26/3 = {4/3:.6f}, {26/3:.6f}, {26/3:.6f})")
assert np.allclose(bK2, [4 / 3, 26 / 3, 26 / 3], atol=1e-12)

# ------------------------------------------------------------------------------------------------------------------
# SM run and m_R
# ------------------------------------------------------------------------------------------------------------------
print("=" * 118)
print("c2  SM two-loop running from M_t; m_R from the parity matching 1/g1^2 = (3/5)/g2^2 + (2/5)/g3^2")
I = E.INPUTS
cp = E.buttazzo_couplings(I["Mt"], I["Mh"], I["alphas"], I["MW"])
y0 = [cp["g1"], cp["g2"], cp["g3"], cp["yt"], cp["lam"]]
t0 = math.log(I["Mt"])
sm = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=2), (t0, math.log(1e17)), y0, method="DOP853",
               rtol=1e-11, atol=1e-13, dense_output=True)


def match_f(t):
    g1, g2, g3 = sm.sol(t)[:3]
    return 1 / g1 ** 2 - (0.6 / g2 ** 2 + 0.4 / g3 ** 2)


tR = brentq(match_f, math.log(1e11), math.log(1e16), xtol=1e-12)
mR = math.exp(tR)
g1R, g2R, g3R, ytR, lamR = sm.sol(tR)
print(f"  m_R = {mR:.6e} GeV (recorded 4.5179895e13; ratio {mR / 4.5179895474961922e13:.4f})")
print(f"  at m_R: 1/alpha_1 = {4 * PI / g1R ** 2:.4f}, 1/alpha_2 = {4 * PI / g2R ** 2:.4f}, "
      f"1/alpha_3 = {4 * PI / g3R ** 2:.4f}, y_t = {ytR:.4f}")
assert abs(mR / 4.5179895474961922e13 - 1) < 0.05


# ------------------------------------------------------------------------------------------------------------------
# PS run: crossing g4 = gL
# ------------------------------------------------------------------------------------------------------------------
def ps_rhs(t, y, b, B, loops):
    g = y[:3]
    yt = y[3]
    G = g * g
    T = yt * yt
    out = []
    for a in range(3):
        two = K1 * K1 * (sum(B[a][c] * G[c] for c in range(3)) - E.PS_YUK2[0] * T) if loops >= 2 else 0.0
        out.append(g[a] * G[a] * (K1 * b[a] + two))
    gq = 45.0 / 4.0 * G[0] + 9.0 / 4.0 * G[1] + 9.0 / 4.0 * G[2]
    out.append(K1 * yt * (4.5 * T - gq) if loops >= 2 else 0.0)
    return out


def crossing(scalars, loops=2):
    b, B = coeffs(E.FERMIONS_PS, scalars)
    y0p = [g3R, g2R, g2R, ytR]

    def ev_cross(t, y, *a):
        return y[0] - y[1]
    ev_cross.terminal = True

    def ev_np(t, y, *a):
        return math.sqrt(4 * PI) - max(abs(y[0]), abs(y[1]), abs(y[2]))
    ev_np.terminal = True
    sol = solve_ivp(ps_rhs, (tR, math.log(E.MPL_RED)), y0p, args=(b, B, loops), method="DOP853", rtol=1e-11,
                    atol=1e-13, events=[ev_cross, ev_np])
    if sol.t_events[0].size:
        tU = sol.t_events[0][0]
        gU = sol.y_events[0][0][0]
        return dict(b=b, MU=math.exp(tU), aU=gU * gU / (4 * PI), status="ok", gR_U=sol.y_events[0][0][2])
    if sol.t_events[1].size:
        return dict(b=b, MU=float("nan"), aU=float("nan"), status="NONPERTURBATIVE", gR_U=float("nan"))
    return dict(b=b, MU=float("nan"), aU=float("nan"), status="no crossing below Mbar_Pl", gR_U=float("nan"))


def MU_one_loop_analytic(b):
    d = 4 * PI / g2R ** 2 - 4 * PI / g3R ** 2     # 1/alpha_L - 1/alpha_4 at m_R
    return mR * math.exp(2 * PI * d / (b[1] - b[0]))


print("=" * 118)
print("c3  one-loop integration vs one-loop analytic M_U")
for name in ("K0", "K2"):
    r1 = crossing(BASE[name], loops=1)
    an = MU_one_loop_analytic(r1["b"])
    print(f"  {name}: integrated {r1['MU']:.8e}, analytic {an:.8e}, rel diff {abs(r1['MU'] / an - 1):.1e}")
    assert abs(r1["MU"] / an - 1) < 1e-6


# ------------------------------------------------------------------------------------------------------------------
# proton decay bound (7 Oct formula)
# ------------------------------------------------------------------------------------------------------------------
def tau_years(MX, aU):
    mp, fpi, alphaH, AR, DF, Vud = 0.938, 0.130, 0.0144, 2.5, 1.267, 0.974
    k = 4 * PI * aU / (2 * MX ** 2)
    Gam = mp / (32 * PI * fpi ** 2) * alphaH ** 2 * AR ** 2 * (1 + DF) ** 2 * k ** 2 * (1 + (1 + Vud ** 2) ** 2)
    return 6.582e-25 / Gam / 3.156e7


def M_star(aU, bound=2.4e34):
    return 1e16 * (bound / tau_years(1e16, aU)) ** 0.25


def label(r):
    if r["status"] != "ok":
        return r["status"]
    ms = M_star(r["aU"])
    if r["MU"] >= 2 * ms:
        return "CLEARS"
    if r["MU"] >= ms:
        return "MARGINAL"
    return "EXCLUDED"


print("=" * 118)
print("B   results (two loops; all listed states at m_R)")
print(f"  {'content':10s} {'b4':>8s} {'bL':>8s} {'bL-b4':>7s} {'M_U 1-loop':>11s} {'M_U 2-loop':>11s} {'1/a_U':>7s} "
      f"{'M_*':>10s} {'M_U/M_*':>8s} {'tau_p [yr]':>10s}  label")
rows = []
for name, sc in list(BASE.items()) + [(f"{k}+{x}", BASE[k] + EXTRA[x]) for k in ("K1", "K2") for x in EXTRA]:
    r = crossing(sc, loops=2)
    an = MU_one_loop_analytic(r["b"]) if r["b"][1] > r["b"][0] else float("nan")
    lab = label(r)
    ms = M_star(r["aU"]) if r["status"] == "ok" else float("nan")
    tau = tau_years(r["MU"], r["aU"]) if r["status"] == "ok" else float("nan")
    rows.append((name, lab, r, ms))
    print(f"  {name:10s} {r['b'][0]:8.4f} {r['b'][1]:8.4f} {r['b'][1] - r['b'][0]:7.4f} {an:11.3e} {r['MU']:11.3e} "
          f"{1 / r['aU'] if r['aU'] == r['aU'] else float('nan'):7.2f} {ms:10.3e} {r['MU'] / ms if ms == ms else float('nan'):8.3f} "
          f"{tau:10.2e}  {lab}")

base_pass = [n for n, lab, _, _ in rows if n in BASE and lab in ("CLEARS", "MARGINAL")]
extra_pass = [n for n, lab, _, _ in rows if n not in BASE and lab in ("CLEARS", "MARGINAL")]
verdict = "SURVIVES" if base_pass else ("SURVIVES-WITH-EXTRAS" if extra_pass else "KILLED")
print("=" * 118)
print(f"VERDICT: {verdict}")
print(f"  base contents passing: {base_pass or 'none'}")
print(f"  contents with extras passing: {extra_pass or 'none'}")
