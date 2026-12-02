"""Bidoublet-loop tilt of eta_eff on the rank-one orbit (18 Oct 2026).

Frozen protocol: BT_FROZEN.txt (same folder), including its pre-run corrections C1-C3.

Q1  structure from the record's operator D_E(phi, H) and density (RS l.1149-1156, l.1621-1634):
    Q1a phi-Hessian eigenvalues 2 (Lambda^2/pi^2)[4 F'(0) + Delta x_r^2], each 4 times, for four cutoffs f;
    Q1b any kernel k(lambda_a, lambda_b): the phi form is tr[(alpha + beta rho_B) phi^dag phi];
    Q1c Tr_F D_F(phi, 0)^2 = 16 |phi|^2;  Q1d full LR menu isospectral at D5 and E, and the B0 restriction.
Q2  eta_phi = 4 [V(E) - V(D5)] / w^4 on a 96-point grid for 15 regulators; V(delta) profiles at 12 points.
Q3  magnitudes at the record points; leading-log slope.  Q4 flip scales.  Q5 variants V2, V4.  Q6 gauge comparison.
Lambda = 1 throughout.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import json
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import mpmath as mp

DPS = 30

# ----------------------------------------------------------------------------------------------------------------
# regulators (module level, so worker processes can import them)
# ----------------------------------------------------------------------------------------------------------------
QUAD_REGS = {
    # name: (class, kind, spec)
    "P1": ("P", "mom", "hard"),
    "P2a": ("P", "mom", "exp"),
    "P2b": ("P", "mom", "rat3"),
    "P2c": ("P", "mom", "gauss"),
    "P3a": ("P", "pt", "theta"),
    "P3b": ("P", "pt", "lin"),
    "P3c": ("P", "pt", "cube"),
    "P5": ("P", "mom", "hd"),
    "N1": ("N", "pt", "neg"),
    "N2": ("N", "mom", "osc"),
}
CLOSED_REGS = {"P4": "P", "S1a": "S", "S1b": "S", "S1c": "S", "S2": "S"}
REG_ORDER = ["P1", "P2a", "P2b", "P2c", "P3a", "P3b", "P3c", "P4", "P5", "S1a", "S1b", "S1c", "S2", "N1", "N2"]
REG_CLASS = {**{k: v[0] for k, v in QUAD_REGS.items()}, **CLOSED_REGS}


ONE_CUT = 230  # 1 - e^{-X} is exactly 1 at the working precision for X > 230 (e^{-230} ~ 1e-100)


def _one_minus_expneg(X):
    return mp.mpf(1) if X > ONE_CUT else -mp.expm1(-X)


def _R(spec, u):
    if spec in ("hard", "hd"):
        return mp.mpf(1)
    if spec == "exp":
        return mp.e ** (-u)
    if spec == "rat3":
        return (1 + u) ** -3
    if spec == "gauss":
        return mp.e ** (-u * u)
    if spec == "osc":
        return (1 - u) * mp.e ** (-u)
    raise ValueError(spec)


def _rho(spec, s):
    if spec == "theta":
        return mp.mpf(1)
    if spec == "lin":
        return _one_minus_expneg(s)
    if spec == "cube":
        return _one_minus_expneg(s) ** 3
    if spec == "neg":
        return 1 - 2 * mp.e ** (-(s - 1))
    raise ValueError(spec)


# Finite limits in log variables (BT_FROZEN, note after run 2). Momentum forms, t = ln u: the lower limit is 46 below
# the smallest scale (neglected part ~ e^{-92}); the upper limits leave tails below 1e-38 relative (e^{-u} with
# u <= 1150, e^{-u^2} with u <= 34, power tails u^{-4} and u^{-5} cut at t = 30 and 23). Proper time, t = ln s: the
# lower limits are 0 (theta-type rho) or -90 / -32 (rho ~ s, s^3); the upper limit is S* = 230/(sigma min(x^2, y^2)),
# beyond which the s-integrand is exactly s^{-3} e^{-s a}, whose integral E_3(S* a)/S*^2 is added.
MOM_THI = {"hard": 0.0, "exp": float(np.log(1150.0)), "osc": float(np.log(1150.0)), "gauss": float(np.log(34.0)),
           "rat3": 30.0, "hd": 23.0}
PT_TLO = {"lin": -90.0, "cube": -32.0, "theta": 0.0, "neg": 0.0}


def _grid(lo, hi, marks, step=2.3):
    pts = [lo, hi] + list(np.arange(lo, hi, step)) + [m for m in marks if lo < m < hi]
    return sorted(set(round(float(t), 12) for t in pts))


def D_quad(name, a, sig, x2, dps=DPS):
    """D(delta) = g(a + sig x2) + g(a + sig y2) - g(a + sig) - g(a) for a quadrature regulator; returns (value, err)."""
    cls, kind, spec = QUAD_REGS[name]
    with mp.workdps(dps):
        a = mp.mpf(a)
        sig = mp.mpf(sig)
        x2 = mp.mpf(x2)
        y2 = 1 - x2
        pref = 1 / (32 * mp.pi ** 2)
        tail = mp.mpf(0)
        if kind == "mom":
            c = sig ** 2 * x2 * y2

            def F(t):
                u = mp.e ** t
                P = u + u ** 3 if spec == "hd" else u
                return u * u * _R(spec, u) * mp.log1p(c / ((P + a + sig) * (P + a)))

            scales = [x for x in (a, a + sig, sig * x2, sig * y2, sig, mp.mpf(1)) if x > 0]
            marks = [float(mp.log(x)) for x in scales]
            ivals = _grid(min(marks) - 46.0, MOM_THI[spec], marks)
        else:
            def F(t):
                s = mp.e ** t
                return (s ** -2 * _rho(spec, s) * mp.e ** (-s * a) * _one_minus_expneg(s * sig * x2)
                        * _one_minus_expneg(s * sig * y2))

            inv = [1 / x for x in (a, a + sig, sig * x2, sig * y2, sig) if x > 0] + [mp.mpf(1)]
            marks = [float(mp.log(x)) for x in inv]
            if spec == "neg":
                marks.append(float(mp.log(1 + mp.log(2))))
            if spec in ("theta", "neg") and a > 0:
                marks += [float(mp.log(1 + k / a)) for k in (0.1, 0.3, 1, 2, 4, 7, 10, 20, 40, 70, 100, 200, 400)]
            S_star = ONE_CUT / (sig * min(x2, y2))
            if S_star < 240:
                raise ValueError("S* < 240: rho is not yet 1 in the analytic tail")
            tail = mp.expint(3, S_star * a) / S_star ** 2  # int_{S*}^inf ds s^{-3} e^{-s a}; E_3(0) = 1/2
            ivals = _grid(PT_TLO[spec], float(mp.log(S_star)), marks)
        val, err = mp.quad(F, ivals, error=True, maxdegree=8)
        return pref * (val + tail), pref * err


def _worker_init():
    mp.mp.dps = DPS


def task(args):
    name, a, sig, x2, tag = args
    val, err = D_quad(name, a, sig, x2)
    flag = []
    if abs(err) > 1e-3 * abs(val):
        flag.append("err")
        val, err = D_quad(name, a, sig, x2, dps=45)
    if QUAD_REGS[name][0] == "P" and not val > 0:
        flag.append("nonpos")
        val, err = D_quad(name, a, sig, x2, dps=60)
    return tag, name, str(val), str(err), flag


# closed forms (mpmath, dps 50)
def g_MS(x, mu0sq):
    x = mp.mpf(x)
    if x == 0:
        return mp.mpf(0)
    return x ** 2 * (mp.log(x / mu0sq) - mp.mpf(3) / 2) / (64 * mp.pi ** 2)


def g_PV(x):
    return g_MS(x, 1) - 2 * g_MS(mp.mpf(x) + 1, 1) + g_MS(mp.mpf(x) + 2, 1)


def g_S2(x):
    x = mp.mpf(x)
    xl = x ** 2 / 2 * mp.log(x) if x > 0 else mp.mpf(0)
    return (-(1 - x) ** 2 / 4 + x * (1 - x) / 2 + xl) / (32 * mp.pi ** 2)


def g_P1(x):
    x = mp.mpf(x)
    xl = x ** 2 / 2 * mp.log(x) if x > 0 else mp.mpf(0)
    return ((1 - x ** 2) / 2 * mp.log(1 + x) + xl - mp.mpf(1) / 4 + x / 2) / (32 * mp.pi ** 2)


def g_P3a(x):
    return -mp.expint(3, mp.mpf(x)) / (32 * mp.pi ** 2)


CLOSED_G = {
    "P4": g_PV,
    "S1a": lambda x: g_MS(x, mp.mpf(1) / 4),
    "S1b": lambda x: g_MS(x, 1),
    "S1c": lambda x: g_MS(x, 4),
    "S2": g_S2,
}


def D_closed(g, a, sig, x2):
    with mp.workdps(50):
        a = mp.mpf(a)
        sig = mp.mpf(sig)
        x2 = mp.mpf(x2)
        y2 = 1 - x2
        return g(a + sig * x2) + g(a + sig * y2) - g(a + sig) - g(a)


# ----------------------------------------------------------------------------------------------------------------
# Q1: the record's operator
# ----------------------------------------------------------------------------------------------------------------
def idx16(c, w):
    return 4 * c + w


LROWS = [idx16(c, l) for c in range(4) for l in range(2)]
RCOLS = [idx16(c, 2 + r) for c in range(4) for r in range(2)]


def T_embed():
    T = np.zeros((16, 8), dtype=complex)
    for c in range(4):
        for r in range(2):
            T[idx16(c, 2 + r), 2 * c + r] = 1.0
    return T


TEMB = T_embed()


def A_from_LR(B):
    A = np.zeros((16, 16), dtype=complex)
    A[np.ix_(LROWS, RCOLS)] = B
    return A + A.conj().T


def B_from_phi(phi):
    return np.kron(np.eye(4), phi)


def D_E(B, H):
    A = A_from_LR(B)
    M = TEMB @ H @ TEMB.T
    D = np.zeros((32, 32), dtype=complex)
    D[:16, :16] = A
    D[:16, 16:] = M
    D[16:, :16] = M.conj().T
    D[16:, 16:] = A.conj()
    return D


def bump(v):
    v = np.asarray(v, dtype=float)
    out = np.zeros_like(v)
    m = (v >= 0) & (v < 1)
    out[m] = np.exp(-1.0 / (1 - v[m] ** 2))
    return out


_GL = {n: np.polynomial.legendre.leggauss(n) for n in (400, 800)}


def _gl_int(fun, lo, hi, n=400):
    x, wts = _GL[n]
    xs = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
    return 0.5 * (hi - lo) * np.sum(wts * fun(xs))


def bump_Fp(m, n=400):
    m = np.asarray(m, dtype=float)
    out = np.array([-_gl_int(bump, mm, 1.0, n) if mm < 1 else 0.0 for mm in m.ravel()])
    return out.reshape(m.shape)


def bump_F(m, n=400):
    m = np.asarray(m, dtype=float)
    out = np.array([_gl_int(lambda v, mm=mm: (v - mm) * bump(v), mm, 1.0, n) if mm < 1 else 0.0 for mm in m.ravel()])
    return out.reshape(m.shape)


CUTOFFS = {
    "heat": dict(F=lambda m: np.exp(-m), Fp=lambda m: -np.exp(-m), f=lambda m: np.exp(-m)),
    "rational": dict(F=lambda m: (1 + m) ** -2 / 6, Fp=lambda m: -(1 + m) ** -3 / 3, f=lambda m: (1 + m) ** -4),
    "bump": dict(F=bump_F, Fp=bump_Fp, f=bump),
    "truncated": dict(F=lambda m: 1 - m + m ** 2 / 2, Fp=lambda m: -1 + m, f=lambda m: np.ones_like(np.asarray(m, float))),
}


def phi_basis():
    out = []
    for a_ in range(2):
        for b_ in range(2):
            for z in (1.0, 1j):
                P = np.zeros((2, 2), complex)
                P[a_, b_] = z
                out.append(P)
    return out


PB = phi_basis()


def divided_kernel(lam, g1f, g2f):
    L1, L2 = np.meshgrid(lam, lam, indexing="ij")
    G1, G2 = np.meshgrid(g1f(lam), g1f(lam), indexing="ij")
    with np.errstate(divide="ignore", invalid="ignore"):
        K = (G1 - G2) / (L1 - L2)
    close = np.abs(L1 - L2) < 1e-7
    K[close] = g2f(((L1 + L2) / 2)[close])
    return K


def form_matrix(H, K):
    D0 = D_E(np.zeros((8, 8), complex), H)
    lam, V = np.linalg.eigh(D0)
    KK = K(lam)
    Bs = [V.conj().T @ D_E(B_from_phi(P), np.zeros((8, 8), complex)) @ V for P in PB]
    Q = np.zeros((8, 8))
    for i in range(8):
        for j in range(i, 8):
            Q[i, j] = Q[j, i] = np.real(np.sum(KK * Bs[i] * Bs[j].conj()))
    return Q


def hessian_density(H, cut):
    Fp, f = cut["Fp"], cut["f"]

    def K(lam):
        g1f = lambda x: 2 * x * Fp(x ** 2)
        g2f = lambda x: 2 * Fp(x ** 2) + 4 * x ** 2 * f(x ** 2)
        return divided_kernel(lam, g1f, g2f)

    return form_matrix(H, K) / (4 * np.pi ** 2)


def density(B, H, cut):
    lam = np.linalg.eigvalsh(D_E(B, H))
    return np.sum(cut["F"](lam ** 2)) / (4 * np.pi ** 2)


def schmidt_weights(h):
    sv = np.linalg.svd((h / np.linalg.norm(h)).reshape(4, 2), compute_uv=False)
    return np.sort(sv ** 2)[::-1]


def rhoB_of(h):
    hm = (h / np.linalg.norm(h)).reshape(4, 2)
    return hm.T @ hm.conj()


def Qmodel_mats(rhoB):
    Q1 = np.zeros((8, 8))
    Qr = np.zeros((8, 8))
    for i in range(8):
        for j in range(8):
            Q1[i, j] = np.real(np.trace(PB[i].conj().T @ PB[j]))
            Qr[i, j] = np.real(np.trace(rhoB @ PB[i].conj().T @ PB[j]))
    return Q1, Qr


def run_Q1(rng, check, OUT):
    print("\n=== Q1: structure from the record's operator ===", flush=True)
    res = {}
    # Q1a
    worst = {}
    for cname, cut in CUTOFFS.items():
        errs = []
        for wl in (0.05, 0.3):
            for _ in range(6):
                h = rng.normal(size=8) + 1j * rng.normal(size=8)
                h *= np.sqrt(wl) / np.linalg.norm(h)
                H = np.outer(h, h)
                Hs = hessian_density(H, cut)
                x2s = schmidt_weights(h)
                Fp0 = float(np.atleast_1d(cut["Fp"](np.array([0.0])))[0])
                Fpw = float(np.atleast_1d(cut["Fp"](np.array([wl ** 2])))[0])
                Delta = Fpw - Fp0
                pred = np.sort(np.repeat([2 / np.pi ** 2 * (4 * Fp0 + Delta * x2) for x2 in x2s], 4))
                ev = np.sort(np.linalg.eigvalsh(Hs))
                errs.append(np.max(np.abs(ev - pred)) / np.max(np.abs(pred)))
        worst[cname] = max(errs)
        check(f"Q1a [{cname}] phi-Hessian = 2(1/pi^2)[4F'(0) + Delta x_r^2] x4 (12 random rank-one H)",
              max(errs) < 1e-9, f"max relative error {max(errs):.2e}")
    res["Q1a_max_rel_err"] = worst
    # finite-difference check (heat kernel)
    h = rng.normal(size=8) + 1j * rng.normal(size=8)
    h *= np.sqrt(0.3) / np.linalg.norm(h)
    H = np.outer(h, h)
    Hs = hessian_density(H, CUTOFFS["heat"])
    eps = 1e-4
    B0 = B_from_phi(PB[0])
    fd = (density(eps * B0, H, CUTOFFS["heat"]) - 2 * density(0 * B0, H, CUTOFFS["heat"])
          + density(-eps * B0, H, CUTOFFS["heat"])) / eps ** 2
    check("Q1a finite difference of one diagonal entry (heat kernel)", abs(fd - Hs[0, 0]) < 1e-6 * abs(Hs[0, 0]),
          f"{Hs[0, 0]:.10f} vs {fd:.10f}")
    res["Q1a_fd"] = [Hs[0, 0], fd]
    # Q1b arbitrary kernels
    rb = []
    for trial in range(5):
        c = rng.normal(size=(4, 4))
        cg = rng.normal(size=2)

        def K(lam, c=c, cg=cg):
            X, Y = np.meshgrid(lam, lam, indexing="ij")
            out = np.zeros_like(X)
            for m_ in range(4):
                for n_ in range(4):
                    out += c[m_, n_] * (X ** m_ * Y ** n_ + X ** n_ * Y ** m_)
            out += cg[0] * (np.exp(-(X - 0.3) ** 2 - (Y + 0.1) ** 2) + np.exp(-(Y - 0.3) ** 2 - (X + 0.1) ** 2))
            out += cg[1] * np.cos(X + 2 * Y) * np.cos(Y + 2 * X)
            return out

        h = rng.normal(size=8) + 1j * rng.normal(size=8)
        h *= np.sqrt(0.4) / np.linalg.norm(h)
        Q = form_matrix(np.outer(h, h), K)
        Q1m, Qrm = Qmodel_mats(rhoB_of(h))
        Amat = np.stack([Q1m.ravel(), Qrm.ravel()], axis=1)
        coef, *_ = np.linalg.lstsq(Amat, Q.ravel(), rcond=None)
        resid = np.linalg.norm(Q.ravel() - Amat @ coef) / np.linalg.norm(Q.ravel())
        rb.append(resid)
    check("Q1b any kernel k: phi form = tr[(alpha + beta rho_B) phi^dag phi] (5 kernels)", max(rb) < 1e-10,
          f"max relative residual {max(rb):.2e}")
    res["Q1b_resid"] = rb
    # Q1c
    rc = []
    for _ in range(10):
        phi = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        D = D_E(B_from_phi(phi), np.zeros((8, 8), complex))
        rc.append(abs(np.real(np.trace(D @ D)) - 16 * np.sum(np.abs(phi) ** 2)) / (16 * np.sum(np.abs(phi) ** 2)))
    check("Q1c Tr_F D_F(phi,0)^2 = 16 |phi|^2 (10 random phi)", max(rc) < 1e-13, f"max relative error {max(rc):.2e}")
    # Q1d full LR menu and the B0 restriction (heat kernel, f0 = 1)
    w = 1.479 / 9.766
    hD = np.zeros(8, complex); hD[6] = 1.0
    hE = np.zeros(8, complex); hE[0] = 1.0; hE[3] = 1.0; hE /= np.sqrt(2)
    Fp = CUTOFFS["heat"]["Fp"]
    s_w = -np.expm1(-w ** 2) / 2

    def Fp_of_G(hh):
        G = w ** 2 * np.outer(hh, hh.conj())
        g, U = np.linalg.eigh(G)
        return U @ np.diag(Fp(g)) @ U.conj().T

    def full_op(hh):
        FpG = Fp_of_G(hh)
        Mop = np.zeros((64, 64), complex)
        for k in range(64):
            E = np.zeros((8, 8), complex); E.flat[k] = 1.0
            Mop[:, k] = (2.0 * E @ FpG).ravel()
        return Mop

    MD, ME = full_op(hD), full_op(hE)
    herm = max(np.max(np.abs(MD - MD.conj().T)), np.max(np.abs(ME - ME.conj().T)))
    sD, sE = np.sort(np.linalg.eigvalsh(MD)), np.sort(np.linalg.eigvalsh(ME))
    check("Q1d full (1,2,2)+(15,2,2) menu: canonical mass operator isospectral at D5 and E", np.max(np.abs(sD - sE)) < 1e-12
          and herm < 1e-14, f"max difference {np.max(np.abs(sD - sE)):.2e}; Hermiticity {herm:.1e}")
    # B0 restriction: orthonormal colour-universal basis (1/2) 1_4 x e_lr
    basis = []
    for l in range(2):
        for r in range(2):
            e = np.zeros((2, 2), complex); e[l, r] = 1.0
            basis.append(0.5 * np.kron(np.eye(4), e).ravel())
    Bm = np.stack(basis, axis=1)
    errs = []
    for hh, x2s in ((hD, [1.0, 0.0]), (hE, [0.5, 0.5])):
        Mop = full_op(hh)
        R4 = Bm.conj().T @ Mop @ Bm
        ev = np.sort(np.linalg.eigvalsh(R4))
        pred = np.sort(np.repeat([2.0 * Fp(0.0) + s_w * x2 for x2 in x2s], 2))
        errs.append(np.max(np.abs(ev - pred)))
    check("Q1d B0 restriction: canonical masses = 2F'(0)/f0 + s(w) x_r^2 (D5 and E), s = (1 - e^{-w^2})/2",
          max(errs) < 1e-12, f"max error {max(errs):.2e}; s(w) = {s_w:.8f} at w = {w:.6f}")
    res["s_TestM"] = s_w
    OUT["Q1"] = res


# ----------------------------------------------------------------------------------------------------------------
# Q5 helpers (closed-form g at dps 50)
# ----------------------------------------------------------------------------------------------------------------
G_FOR_VAR = {"P1": g_P1, "P3a": g_P3a, "S1b": lambda x: g_MS(x, 1)}


def V_of_masses(g, m2s, dof):
    with mp.workdps(50):
        return mp.fsum(dof * g(mp.mpf(repr(float(x))) if not isinstance(x, mp.mpf) else x) for x in m2s)


def v2_masses(hh, a1, a15, s):
    P = np.outer(hh, hh.conj())
    Mop = np.zeros((64, 64), complex)
    for k in range(64):
        E = np.zeros((8, 8), complex); E.flat[k] = 1.0
        trc = sum(E[2 * c:2 * c + 2, 2 * c:2 * c + 2] for c in range(4))
        Pi1 = 0.25 * np.kron(np.eye(4), trc)
        Mop[:, k] = (a1 * Pi1 + a15 * (E - Pi1) + 4 * s * E @ P).ravel()
    herm = np.max(np.abs(Mop - Mop.conj().T))
    return np.linalg.eigvalsh(Mop), herm, Mop


def v4_massmatrix(a, sig, eps, x2):
    y2 = 1 - x2
    rho = np.diag([x2, y2])

    def Q(phi):
        return (a * np.sum(np.abs(phi) ** 2) + sig * np.real(np.trace(rho @ phi.conj().T @ phi))
                + 2 * eps * sig * np.real(np.linalg.det(phi)))

    M = np.zeros((8, 8))
    for i in range(8):
        M[i, i] = Q(PB[i])
    for i in range(8):
        for j in range(i + 1, 8):
            M[i, j] = M[j, i] = (Q(PB[i] + PB[j]) - Q(PB[i]) - Q(PB[j])) / 2
    return M


# ----------------------------------------------------------------------------------------------------------------
def main():
    t0 = time.time()
    rng = np.random.default_rng(20261018)
    CHECKS = []
    OUT = {"meta": {"protocol": "BT_FROZEN.txt (18 Oct 2026, with pre-run corrections C1-C3)", "dps": DPS,
                    "numpy": np.__version__, "mpmath": mp.__version__}}

    def check(name, ok, detail=""):
        CHECKS.append((name, bool(ok)))
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)

    mp.mp.dps = DPS
    run_Q1(rng, check, OUT)
    q1_ok = all(ok for n, ok in CHECKS if n.startswith("Q1a") or n.startswith("Q1b") or n.startswith("Q1c"))

    # sanity of closed forms against quadrature (numerics only)
    print("\n=== numerics cross-checks ===", flush=True)
    with mp.workdps(30):
        for (a, sig) in ((0.0, 1e-3), (0.01, 0.02), (0.3, 0.1)):
            vq, _ = D_quad("P1", a, sig, 0.5)
            vc = D_closed(g_P1, a, sig, 0.5)
            vq3, _ = D_quad("P3a", a, sig, 0.5)
            vc3 = D_closed(g_P3a, a, sig, 0.5)
            check(f"closed form vs quadrature, P1 and P3a at (a, sigma) = ({a}, {sig})",
                  abs(vq - vc) < 1e-12 * abs(vc) and abs(vq3 - vc3) < 1e-12 * abs(vc3),
                  f"P1 {mp.nstr(vq, 12)} vs {mp.nstr(vc, 12)}; P3a {mp.nstr(vq3, 12)} vs {mp.nstr(vc3, 12)}")
        check("E_3(0) = 1/2 (mpmath expint)", abs(mp.expint(3, 0) - mp.mpf(1) / 2) < 1e-25, mp.nstr(mp.expint(3, 0), 10))
        mm = np.array([0.0, 0.0025, 0.09])
        dgl = max(np.max(np.abs(bump_Fp(mm, 400) - bump_Fp(mm, 800))), np.max(np.abs(bump_F(mm, 400) - bump_F(mm, 800))))
        check("bump cutoff: Gauss-Legendre 400 vs 800 nodes for F and F'", dgl < 1e-13, f"max difference {dgl:.1e}")

    # ---------------- Q2 grid ----------------
    print("\n=== Q2: tilt on the 96-point grid ===", flush=True)
    W_LIST = [1e-3, 1 / 57, 1.479 / 9.766, 0.4]
    RD_LIST = [0.1, 1.0, 10.0]
    A_LIST = [0.0, 0.01, 0.1, 1.0, 10.0, 100.0, 1e3, 1e5]
    points = []
    for w in W_LIST:
        s_w = -np.expm1(-w ** 2) / 2
        for rd in RD_LIST:
            sig = rd * s_w
            for ao in A_LIST:
                a = ao * sig
                points.append(dict(w=w, rd=rd, a_over=ao, sigma=sig, a=a, m_max=float(np.sqrt(a + sig))))
    tasks = []
    for ip, p in enumerate(points):
        for name in QUAD_REGS:
            tasks.append((name, p["a"], p["sigma"], 0.5, ("grid", ip)))
    # profiles
    DEL = [0.025 * k for k in range(1, 11)]
    prof_pts = [ip for ip, p in enumerate(points) if p["rd"] == 1.0 and p["a_over"] in (0.0, 1.0, 100.0)]
    for ip in prof_pts:
        p = points[ip]
        for k, d in enumerate(DEL):
            x2 = (1 + np.sqrt(max(1 - 4 * d, 0.0))) / 2
            for name in QUAD_REGS:
                tasks.append((name, p["a"], p["sigma"], x2, ("prof", ip, k)))
    # leading-log scan
    LL_W = [1e-6, 1e-5, 1e-4, 1e-3, 1e-2]
    for iw, w in enumerate(LL_W):
        s_w = -np.expm1(-w ** 2) / 2
        for name in QUAD_REGS:
            if QUAD_REGS[name][0] == "P":
                tasks.append((name, 0.0, s_w, 0.5, ("ll", iw)))
    print(f"{len(tasks)} quadrature tasks", flush=True)
    results = {}
    flags = []
    with ProcessPoolExecutor(max_workers=8, initializer=_worker_init) as ex:
        for n_done, (tag, name, val, err, flag) in enumerate(ex.map(task, tasks, chunksize=4), 1):
            results[(tag, name)] = (mp.mpf(val), mp.mpf(err))
            if flag:
                flags.append((tag, name, flag))
            if n_done % 400 == 0:
                print(f"  ... {n_done}/{len(tasks)} done ({time.time() - t0:.0f} s)", flush=True)
    print(f"quadratures done in {time.time() - t0:.0f} s; flags: {len(flags)}", flush=True)
    for fl in flags:
        print("  FLAG", fl, flush=True)

    def D_value(name, ip=None, a=None, sig=None, x2=0.5, tag=None):
        if name in QUAD_REGS:
            return results[(tag, name)][0]
        if name == "S2" and a + sig >= 1:
            return None
        return D_closed(CLOSED_G[name], a, sig, x2)

    eta = {name: [] for name in REG_ORDER}
    for ip, p in enumerate(points):
        for name in REG_ORDER:
            Dv = D_value(name, a=p["a"], sig=p["sigma"], tag=("grid", ip))
            eta[name].append(None if Dv is None else 16 * Dv / mp.mpf(p["w"]) ** 4)

    # table at the record points
    def fmt(x):
        return "   n/a    " if x is None else f"{float(x): .3e}"

    print("\neta_phi = 4[V(E) - V(D5)]/w^4 at r_d = 1 (rows a/sigma; columns regulators)", flush=True)
    for w in W_LIST:
        print(f"\n w/Lambda = {w:.6g}, sigma = s(w) = {-np.expm1(-w ** 2) / 2:.4e}", flush=True)
        print("  a/sigma  m_max  " + " ".join(f"{n:>10s}" for n in REG_ORDER), flush=True)
        for ip, p in enumerate(points):
            if p["w"] == w and p["rd"] == 1.0:
                print(f"  {p['a_over']:7.0e} {p['m_max']:6.3f} " + " ".join(fmt(eta[n][ip]) for n in REG_ORDER), flush=True)

    # decision rule
    print("\n=== decision rule ===", flush=True)
    viol = {"a": [], "b": [], "c": []}
    for ip, p in enumerate(points):
        for name in REG_ORDER:
            e = eta[name][ip]
            cls = REG_CLASS[name]
            if cls == "P" and not (e is not None and e > 0):
                viol["a"].append((name, ip))
            if cls == "S" and p["m_max"] <= 0.25 and not (e is not None and e > 0):
                viol["b"].append((name, ip))
            if cls == "N" and p["m_max"] <= 0.1 and not (e is not None and e > 0):
                viol["c"].append((name, ip))
    n_eft = sum(1 for p in points if p["m_max"] <= 0.25)
    n_seft = sum(1 for p in points if p["m_max"] <= 0.1)
    check("(a) class P: eta_phi > 0 at all 96 points (9 regulators)", not viol["a"], f"violations {viol['a']}")
    check(f"(b) class S: eta_phi > 0 at all {n_eft} EFT points (m_max <= Lambda/4)", not viol["b"],
          f"violations {viol['b']}")
    check(f"(c) class N: eta_phi > 0 at all {n_seft} strict EFT points (m_max <= Lambda/10)", not viol["c"],
          f"violations {viol['c']}")
    check("(d) Q1a-c pass", q1_ok, "")
    if viol["a"]:
        verdict = "STOPPED: class-P failure (bug presumed; see protocol)"
    elif not q1_ok:
        verdict = "STRUCTURE-FAILED"
    elif viol["b"] or viol["c"]:
        verdict = "REGULATOR-DEPENDENT"
    else:
        verdict = "REGULATOR-INDEPENDENT"
    print(f"\nVERDICT (frozen rule): {verdict}", flush=True)

    # sign outside the EFT ranges (reported)
    print("\nnon-positive eta_phi anywhere on the grid (reported, not deciding):", flush=True)
    for name in REG_ORDER:
        bad = [(points[ip]["m_max"], points[ip]["w"], points[ip]["rd"], points[ip]["a_over"])
               for ip in range(len(points)) if eta[name][ip] is not None and not eta[name][ip] > 0]
        if bad:
            mm = min(b[0] for b in bad)
            print(f"  {name}: {len(bad)} points; smallest m_max/Lambda = {mm:.3f}", flush=True)
    # profiles: monotone?
    print("\nV(delta) - V(0) = 4 D(delta) profiles (class P monotone increasing expected):", flush=True)
    mono = {}
    for name in QUAD_REGS:
        okm = True
        for ip in prof_pts:
            vals = [mp.mpf(0)] + [results[(("prof", ip, k), name)][0] for k in range(len(DEL))]
            inc = all(vals[k + 1] > vals[k] for k in range(len(vals) - 1))
            okm = okm and inc
            if not inc:
                print(f"  {name} at point {ip} (w={points[ip]['w']:.4g}, a/sigma={points[ip]['a_over']}): NOT monotone",
                      flush=True)
        mono[name] = okm
    for name in ("P4", "S1a", "S1b", "S1c", "S2"):
        okm = True
        for ip in prof_pts:
            p = points[ip]
            if name == "S2" and p["a"] + p["sigma"] >= 1:
                continue
            vals = [mp.mpf(0)] + [D_closed(CLOSED_G[name], p["a"], p["sigma"], (1 + np.sqrt(max(1 - 4 * d, 0.0))) / 2)
                                  for d in DEL]
            inc = all(vals[k + 1] > vals[k] for k in range(len(vals) - 1))
            okm = okm and inc
            if not inc:
                print(f"  {name} at point {ip} (w={p['w']:.4g}, a/sigma={p['a_over']}): NOT monotone", flush=True)
        mono[name] = okm
    check("profiles: V(delta) strictly increasing on [0, 1/4] for every class-P regulator at the 12 profile points",
          all(mono[n] for n in REG_ORDER if REG_CLASS[n] == "P"), str({k: v for k, v in mono.items()}))

    # ---------------- Q3 ----------------
    print("\n=== Q3: magnitudes and the universal log ===", flush=True)
    rec = {"TestM": (1.479 / 9.766, 0.53513 ** 2), "P2": (1 / 57, 0.28)}
    q3 = {}
    for key, (w, g2) in rec.items():
        b = 1 / (8 * g2)
        row = {}
        for ao in (0.0, 1.0):
            ip = next(i for i, p in enumerate(points) if p["w"] == w and p["rd"] == 1.0 and p["a_over"] == ao)
            vals = {n: float(eta[n][ip]) for n in REG_ORDER if eta[n][ip] is not None}
            pv = [vals[n] for n in REG_ORDER if REG_CLASS[n] == "P"]
            row[ao] = dict(eta=vals, b=b, class_P_min=min(pv), class_P_max=max(pv))
            print(f"  {key}: w/Lambda = {w:.5f}, b = 1/(8 g^2) = {b:.4f}, a/sigma = {ao}: class-P eta_phi in "
                  f"[{min(pv):.4e}, {max(pv):.4e}], eta_phi/b in [{min(pv) / b:.4f}, {max(pv) / b:.4f}]; "
                  f"S1b {vals['S1b']:.4e}", flush=True)
        q3[key] = row
    # leading log
    ll = {}
    for name in QUAD_REGS:
        if QUAD_REGS[name][0] != "P":
            continue
        Ls, ys = [], []
        for iw, w in enumerate(LL_W):
            s_w = -np.expm1(-w ** 2) / 2
            Dv = results[(("ll", iw), name)][0]
            Ls.append(float(mp.log(1 / mp.mpf(s_w))))
            ys.append(float(32 * mp.pi ** 2 * 16 * Dv / mp.mpf(w) ** 4))
        slope, icpt = np.polyfit(Ls, ys, 1)
        ll[name] = (slope, icpt)
    Ls, ys = [], []
    for w in LL_W:
        s_w = -np.expm1(-w ** 2) / 2
        Dv = D_closed(g_PV, 0.0, s_w, 0.5)
        Ls.append(float(mp.log(1 / mp.mpf(s_w))))
        ys.append(float(32 * mp.pi ** 2 * 16 * Dv / mp.mpf(w) ** 4))
    ll["P4"] = tuple(np.polyfit(Ls, ys, 1))
    for name, (sl, ic) in ll.items():
        print(f"  {name}: 32 pi^2 eta_phi = {sl:.6f} L + {ic:+.4f}   (L = ln(Lambda^2/sigma), a = 0)", flush=True)
    check("Q3 universal log: slope 1 for every class-P regulator (|slope - 1| < 1e-3)",
          all(abs(sl - 1) < 1e-3 for sl, ic in ll.values()), "")
    OUT["Q3"] = {"record_points": q3, "leading_log": {k: list(v) for k, v in ll.items()}}

    # ---------------- Q4 ----------------
    print("\n=== Q4: flip scales ===", flush=True)
    with mp.workdps(40):
        fS1 = lambda sg: D_closed(lambda x: g_MS(x, 1), 0.0, sg, 0.5)
        root = mp.findroot(fS1, 2.2)
        pred = mp.e ** mp.mpf(1.5) / 2
    check("Q4 S1 at a = 0: sign flip at sigma = (e^{3/2}/2) mu0^2", abs(root - pred) < 1e-20,
          f"numerical {mp.nstr(root, 15)}, predicted {mp.nstr(pred, 15)} (m_max = {mp.nstr(mp.sqrt(root), 6)} mu0)")
    OUT["Q4"] = {"S1_flip_sigma_over_mu0sq": str(root)}

    # ---------------- Q5 ----------------
    print("\n=== Q5: variants ===", flush=True)
    w = 1.479 / 9.766
    s_w = -np.expm1(-w ** 2) / 2
    sig = s_w
    hD = np.zeros(8, complex); hD[6] = 1.0
    hE = np.zeros(8, complex); hE[0] = 1.0; hE[3] = 1.0; hE /= np.sqrt(2)
    v2 = []
    print(" V2 (declared (15,2,2)): eta_phi for P1, P3a, S1b; tr(M^2)(D5) - tr(M^2)(E)", flush=True)
    for a1o in (1.0, 10.0):
        for rat in (0.25, 0.5, 1.0, 2.0, 4.0, 100.0):
            a1 = a1o * sig
            a15 = rat * a1
            mD, hd1, MD = v2_masses(hD, a1, a15, s_w)
            mE, hd2, ME = v2_masses(hE, a1, a15, s_w)
            dtr = float(np.real(np.trace(MD @ MD) - np.trace(ME @ ME)))
            row = dict(a1_over_sigma=a1o, a15_over_a1=rat, dtrM2=dtr, minm2=float(min(mD.min(), mE.min())))
            for gname, gf in G_FOR_VAR.items():
                VD = V_of_masses(gf, mD, 2)
                VE = V_of_masses(gf, mE, 2)
                row[gname] = float(4 * (VE - VD) / mp.mpf(w) ** 4)
            v2.append(row)
            print(f"  a1 = {a1o:4.0f} sigma, a15/a1 = {rat:6.2f}: P1 {row['P1']: .4e}  P3a {row['P3a']: .4e}  "
                  f"S1b {row['S1b']: .4e}   dtr(M^2) {dtr: .1e}   min m^2 {row['minm2']:.3e}", flush=True)
    check("V2 tr(M^2) equal at D5 and E for every (a1, a15) (no log-divergent tilt) [C2]",
          all(abs(r["dtrM2"]) < 1e-12 for r in v2), "")
    ref_scale = max(abs(r["P1"]) for r in v2)
    check("V2 control a15 = a1: U(8)-invariant spectrum, eta_phi = 0 (P1, P3a, S1b)",
          all(abs(r[g]) < 1e-8 * ref_scale for r in v2 if r["a15_over_a1"] == 1.0 for g in G_FOR_VAR),
          str([(r["a1_over_sigma"], r["P1"]) for r in v2 if r["a15_over_a1"] == 1.0]))
    # B0-limit control: V2 restricted to the colour-universal block reproduces B0 (a15 large is not exact; use the
    # identity directly): B0 at a = sigma from the closed forms
    ipB0 = next(i for i, p in enumerate(points) if p["w"] == w and p["rd"] == 1.0 and p["a_over"] == 1.0)
    print(f"  (B0 at a = sigma for comparison: P1 {float(eta['P1'][ipB0]): .4e}, S1b {float(eta['S1b'][ipB0]): .4e})",
          flush=True)
    OUT["V2"] = v2
    # V4
    rc = []
    for _ in range(10):
        phi = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        s2 = np.array([[0, -1j], [1j, 0]])
        pt = s2 @ phi.conj() @ s2
        rc.append(np.max(np.abs(pt.conj().T @ phi - np.linalg.det(phi) * np.eye(2))))
    check("V4 premise: phitilde^dag phi = det(phi) 1_2 (10 random phi) [C1]", max(rc) < 1e-12, f"max error {max(rc):.1e}")
    v4 = []
    print(" V4 (declared PQ-breaking mass 2 eps sigma Re det phi), a = sigma:", flush=True)
    for eps in (0.0, 0.1, 0.25, 0.5):
        prof_min = []
        for d in [0.0] + DEL:
            x2 = (1 + np.sqrt(max(1 - 4 * d, 0.0))) / 2
            prof_min.append(np.linalg.eigvalsh(v4_massmatrix(sig, sig, eps, x2)).min())
        mD = np.linalg.eigvalsh(v4_massmatrix(sig, sig, eps, 1.0))
        mE = np.linalg.eigvalsh(v4_massmatrix(sig, sig, eps, 0.5))
        row = dict(eps=eps, min_m2_on_orbit=float(min(prof_min)))
        if min(prof_min) < 0:
            row["dropped"] = True
            print(f"  eps = {eps}: dropped (negative mass^2 {min(prof_min):.3e})", flush=True)
        else:
            for gname, gf in G_FOR_VAR.items():
                VD = V_of_masses(gf, mD, 1)
                VE = V_of_masses(gf, mE, 1)
                row[gname] = float(4 * (VE - VD) / mp.mpf(w) ** 4)
            print(f"  eps = {eps}: P1 {row['P1']: .4e}  P3a {row['P3a']: .4e}  S1b {row['S1b']: .4e}  "
                  f"(min m^2 on orbit {min(prof_min):.3e})", flush=True)
        v4.append(row)
    e0 = v4[0]
    check("V4 control eps = 0 reproduces B0 at a = sigma (P1, S1b)",
          abs(e0["P1"] - float(eta["P1"][ipB0])) < 1e-9 * abs(e0["P1"])
          and abs(e0["S1b"] - float(eta["S1b"][ipB0])) < 1e-9 * abs(e0["S1b"]),
          f"P1 {e0['P1']:.10e} vs {float(eta['P1'][ipB0]):.10e}")
    OUT["V4"] = v4

    # ---------------- Q6 ----------------
    print("\n=== Q6: the record's gauge cutoff tilt for comparison ===", flush=True)
    q6 = {}
    for key, (w, g2) in rec.items():
        eg = -3 / (32 * np.pi ** 2 * w ** 2)
        ip0 = next(i for i, p in enumerate(points) if p["w"] == w and p["rd"] == 1.0 and p["a_over"] == 0.0)
        ip1 = next(i for i, p in enumerate(points) if p["w"] == w and p["rd"] == 1.0 and p["a_over"] == 1.0)
        e0v, e1v = float(eta["P1"][ip0]), float(eta["P1"][ip1])
        q6[key] = dict(eta_gauge_cutoff=eg, eta_phi_P1_a0=e0v, eta_phi_P1_a1=e1v, ratio_a0=abs(eg) / e0v,
                       ratio_a1=abs(eg) / e1v, b=1 / (8 * g2))
        print(f"  {key}: eta_gauge,cutoff = -3/(32 pi^2 w^2) = {eg:.4e} ({eg * 8 * g2:.3f} b);  eta_phi(P1) = {e0v:.4e} "
              f"(a = 0), {e1v:.4e} (a = sigma);  |gauge|/phi = {abs(eg) / e0v:.1f}, {abs(eg) / e1v:.1f}", flush=True)
    OUT["Q6"] = q6

    # ---------------- output ----------------
    OUT["points"] = points
    OUT["eta"] = {n: [None if v is None else str(v) for v in vs] for n, vs in eta.items()}
    OUT["flags"] = [list(map(str, f)) for f in flags]
    OUT["verdict"] = verdict
    OUT["checks"] = CHECKS
    run_id = sys.argv[1] if len(sys.argv) > 1 else "1"
    with open(str(_REPO / "code/studies/bidoublet_tilt_2026-10/working")
              + "\\bt_tilt_run" + run_id + ".json", "w") as fh:
        json.dump(OUT, fh, indent=1, default=str)
    npass = sum(ok for _, ok in CHECKS)
    print(f"\n{npass}/{len(CHECKS)} checks passed; verdict {verdict}; total {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
