"""jl_common.py -- shared code for the frozen tests J (an adjoint carrier of J) and LR (left-right parity).

Protocol: RESULTS_2026-09-24_adjoint_parity_tests.md (frozen at creation on 24 Sep 2026, prefix sha256 4efe6ac1...4477).
Every script that imports this module calls startup(__file__) first. It recomputes the sha256 of the frozen prefix,
prints it and aborts on mismatch; it also checks the engine's sha256 (control K-J0).

IMPORTED CODE (protocol rule 3).
- pt_engine.py (the committed 24 Sep engine) is imported unchanged; its own start-up check is not called.
- pl_common.py's VA machinery is imported unchanged; pl_common.startup() is not called.
- fst_check2 / fst_check3 / cl_onefamily (finite geometry) are imported unchanged, lazily (finite_objects()).
- One run-time rebinding, this process only (J.4 and LR.3): E.CONTENTS['composite'] is replaced by a copy with a new
  scalar list and recomputed (b, bab), and restored afterwards (swap_content). K-J6 checks the swap is exact when the
  list is unchanged.

CONVENTIONS (protocol section 1).
- X in M_{4x2}(C), X -> U X W_R^+ ; t = tr X^+X, q = tr (X^+X)^2.
- A = diag(a), a = BD a' with BD an orthonormal basis of traceless diagonals; T = diag(tau, -tau).
- Variable vectors: J and cone: z = (a'(3), tau, Re X (8), Im X (8)), 20 reals.
  LR: z = (a'(3), tau_L, tau_R, Re X_L, Im X_L, Re X_R, Im X_R), 37 reals.
- Gradients are with respect to the real variables; for the X block dV/dRe X = 2 Re G, dV/dIm X = 2 Im G with
  G = dV/dXbar (Wirtinger).
"""
import sys, pathlib, hashlib, math, json, time, contextlib
HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import pt_engine as E                      # puts scripts/_deps on sys.path
import pl_common as PLC                    # VA machinery only; PLC.startup() is NOT called
import numpy as np
import scipy
from scipy.optimize import minimize, brentq

ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-24_adjoint_parity_tests.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '4efe6ac132c2a08f3800810e9e017e9132b23387cb03b2dcb8583c4232044477'
ENGINE_SHA = '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777'
PI = math.pi
MPL_RED = 2.435e18
A_NSTAR = 1.9785                           # A's central n* (protocol 0.4); re-fitted in K-J6
L1_ALPHA_PROTO = -0.036282190629557357     # protocol 0.4 (Q/full of results/pl_VA_run.json)
L1_BETA_PROTO = 0.13914007923961502


# ----------------------------------------------------------------------------------------------------------------
# 0. start-up
# ----------------------------------------------------------------------------------------------------------------
def protocol_hash():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def startup(script_file):
    h = protocol_hash()
    print('protocol', PROTO.name, flush=True)
    print('frozen_prefix_sha256 =', h, flush=True)
    if h != EXPECTED_SHA:
        print('ABORT: frozen prefix hash differs from', EXPECTED_SHA, flush=True)
        sys.exit(2)
    print('frozen_prefix_check = PASS', flush=True)
    es = sha_file(E.__file__)
    print('engine_sha256 =', es, '->', 'PASS' if es == ENGINE_SHA else 'FAIL (differs from %s)' % ENGINE_SHA, flush=True)
    if es != ENGINE_SHA:
        sys.exit(3)
    for f in (script_file, __file__, PLC.__file__):
        p = pathlib.Path(f).resolve()
        print('source_sha256', p.name, '=', sha_file(p), flush=True)
    print('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__, flush=True)


def save_json(name, obj):
    (RESULTS / name).write_text(json.dumps(obj, indent=1, default=E.json_default), encoding='utf-8')


def lock_L1():
    d = json.loads((RESULTS / 'pl_VA_run.json').read_text(encoding='utf-8'))
    a, b = d['Q']['full']['alpha_mR'], d['Q']['full']['beta_mR']
    assert abs(a - L1_ALPHA_PROTO) < 1e-15 and abs(b - L1_BETA_PROTO) < 1e-15, 'L1 differs from the protocol literal'
    return a, b


def lock_L2(lam0):
    return -0.5 * lam0, 1.5 * lam0


def lock_L2p(lam0):
    return -1.0 * lam0, 2.0 * lam0


# ----------------------------------------------------------------------------------------------------------------
# 1. generators, bases, unpacking
# ----------------------------------------------------------------------------------------------------------------
SU4 = E.su_gens(4)                         # 15 Hermitian, tr(T^a T^b) = delta/2
SU2 = E.su_gens(2)
BD = np.array([[1, -1, 0, 0], [1, 1, -2, 0], [1, 1, 1, -3]], float).T
BD = BD / np.linalg.norm(BD, axis=0)       # 4x3, orthonormal traceless-diagonal basis
SIG = np.array([1.0, -1.0])
A31 = np.array([1, 1, 1, -3], float) / math.sqrt(12.0)   # unit (3,1)-orbit direction (tr A^2 = 1), lepton = index 3
A22 = np.array([1, 1, -1, -1], float) / 2.0              # unit (2,2)-orbit direction


def unpack_J(z):
    a = BD @ z[:3]
    return a, z[3], (z[4:12] + 1j * z[12:20]).reshape(4, 2)


def pack_J(a, tau, X):
    X = np.asarray(X, complex)
    return np.concatenate([BD.T @ np.asarray(a, float), [tau], X.real.ravel(), X.imag.ravel()])


def unpack_LR(z):
    a = BD @ z[:3]
    XL = (z[5:13] + 1j * z[13:21]).reshape(4, 2)
    XR = (z[21:29] + 1j * z[29:37]).reshape(4, 2)
    return a, z[3], z[4], XL, XR


def pack_LR(a, tL, tR, XL, XR):
    XL = np.asarray(XL, complex); XR = np.asarray(XR, complex)
    return np.concatenate([BD.T @ np.asarray(a, float), [tL, tR], XL.real.ravel(), XL.imag.ravel(),
                           XR.real.ravel(), XR.imag.ravel()])


def e(i, n):
    v = np.zeros(n); v[i] = 1.0
    return v


def Xprod(ci, si, amp=1.0):
    """amp * e_ci (x) e_si as a 4x2 matrix."""
    X = np.zeros((4, 2), complex); X[ci, si] = amp
    return X


# ----------------------------------------------------------------------------------------------------------------
# 2. parameters
# ----------------------------------------------------------------------------------------------------------------
PKEYS = ('mX2', 'alpha', 'beta', 'mA2', 'a3', 'lA1', 'lA2', 'mT2', 'lT', 'muA', 'muT', 'kA', 'kpA', 'kT', 'kAT', 'kATX')
LRKEYS = ('rho', 'rhop', 'rhopp', 'lTT', 'kTx')


def params(**kw):
    p = dict(mX2=-1.0, alpha=0.0, beta=0.0, mA2=1.0, a3=0.0, lA1=0.5, lA2=0.0, mT2=1.0, lT=0.5, muA=0.0, muT=0.0,
             kA=0.0, kpA=0.0, kT=0.0, kAT=0.0, kATX=0.0, rho=0.0, rhop=0.0, rhopp=0.0, lTT=0.0, kTx=0.0,
             m2c=1.0, b=1.0, gam=0.0)
    for k in kw:
        if k not in p:
            raise KeyError(k)
    p.update(kw)
    return p


def quartic_only(p):
    """The quartic part of the J/LR potential (for boundedness): quadratic and cubic couplings set to zero."""
    q = dict(p)
    for k in ('mX2', 'mA2', 'mT2', 'a3', 'muA', 'muT'):
        q[k] = 0.0
    return q


# ----------------------------------------------------------------------------------------------------------------
# 3. potentials with analytic gradients
# ----------------------------------------------------------------------------------------------------------------
def _VA(a, p):
    s2 = a @ a
    V = p['mA2'] * s2 + p['a3'] * np.sum(a ** 3) + p['lA1'] * s2 * s2 + p['lA2'] * np.sum(a ** 4)
    g = 2 * p['mA2'] * a + 3 * p['a3'] * a ** 2 + 4 * p['lA1'] * s2 * a + 4 * p['lA2'] * a ** 3
    return V, g


def _side(a, tau, X, p):
    """One side's X and T terms of V_J (everything except the A self-potential). Returns V, dV/da, dV/dtau, G_X."""
    absX2 = X.real ** 2 + X.imag ** 2
    t = absX2.sum()
    P = X.conj().T @ X
    q = float(np.real(np.trace(P @ P)))
    s2 = a @ a
    tv = tau * SIG
    W = (p['muA'] * a[:, None] + p['muT'] * tv[None, :] + p['kpA'] * (a ** 2)[:, None]
         + p['kATX'] * a[:, None] * tv[None, :])
    V = (p['mX2'] * t + p['alpha'] * t * t + p['beta'] * q + 2 * p['mT2'] * tau ** 2 + 4 * p['lT'] * tau ** 4
         + float(np.sum(W * absX2)) + p['kA'] * t * s2 + 2 * p['kT'] * t * tau ** 2 + 2 * p['kAT'] * s2 * tau ** 2)
    coefX = p['mX2'] + 2 * p['alpha'] * t + p['kA'] * s2 + 2 * p['kT'] * tau ** 2
    GX = coefX * X + 2 * p['beta'] * (X @ P) + W * X
    ga = (((p['muA'] + 2 * p['kpA'] * a[:, None] + p['kATX'] * tv[None, :]) * absX2).sum(1)
          + 2 * p['kA'] * t * a + 4 * p['kAT'] * tau ** 2 * a)
    gtau = (4 * p['mT2'] * tau + 16 * p['lT'] * tau ** 3
            + float(np.sum((p['muT'] * SIG[None, :] + p['kATX'] * a[:, None] * SIG[None, :]) * absX2))
            + 4 * p['kT'] * t * tau + 4 * p['kAT'] * s2 * tau)
    return V, ga, gtau, GX, t, X @ X.conj().T


def vj(z, p):
    a, tau, X = unpack_J(z)
    VA, gA = _VA(a, p)
    Vs, ga, gtau, GX, _, _ = _side(a, tau, X, p)
    g = np.concatenate([BD.T @ (gA + ga), [gtau], 2 * GX.real.ravel(), 2 * GX.imag.ravel()])
    return VA + Vs, g


def adj2(M):
    return np.array([[M[1, 1], -M[0, 1]], [-M[1, 0], M[0, 0]]])


def vlr(z, p):
    a, tL, tR, XL, XR = unpack_LR(z)
    VA, gA = _VA(a, p)
    VL, gaL, gtL, GL, t_L, RL = _side(a, tL, XL, p)
    VR, gaR, gtR, GR, t_R, RR = _side(a, tR, XR, p)
    M = XL.conj().T @ XR
    detM = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
    V = (VA + VL + VR + p['rho'] * t_L * t_R + p['rhop'] * float(np.real(np.trace(RL @ RR)))
         + 2 * p['rhopp'] * float(np.real(detM)) + 4 * p['lTT'] * tL ** 2 * tR ** 2
         + p['kTx'] * (2 * tR ** 2 * t_L + 2 * tL ** 2 * t_R))
    aM = adj2(M)
    GL = GL + p['rho'] * t_R * XL + p['rhop'] * (RR @ XL) + p['rhopp'] * (XR @ aM) + 2 * p['kTx'] * tR ** 2 * XL
    GR = GR + p['rho'] * t_L * XR + p['rhop'] * (RL @ XR) + p['rhopp'] * (XL @ aM.conj().T) + 2 * p['kTx'] * tL ** 2 * XR
    gtL = gtL + 8 * p['lTT'] * tL * tR ** 2 + 4 * p['kTx'] * tL * t_R
    gtR = gtR + 8 * p['lTT'] * tR * tL ** 2 + 4 * p['kTx'] * tR * t_L
    g = np.concatenate([BD.T @ (gA + gaL + gaR), [gtL, gtR], 2 * GL.real.ravel(), 2 * GL.imag.ravel(),
                        2 * GR.real.ravel(), 2 * GR.imag.ravel()])
    return V, g


def composite(X):
    """H[(I,a),(J,b)] = X[J,a] X[I,b] (scripts/coupled_running.py); index (I,a) -> 2I + a."""
    return np.einsum('Ja,Ib->IaJb', X, X).reshape(8, 8)


def cone_bilinears(H):
    HH = H @ H.conj().T
    HH4 = HH.reshape(4, 2, 4, 2)
    C = np.einsum('iaja->ij', HH4)
    B = np.einsum('iaib->ab', HH4)
    return HH, C, B


def vcone(z, p):
    """V_cone of protocol 1.4 (the adjoint self-potential and the cubic portals; no quartic portals)."""
    a, tau, X = unpack_J(z)
    H = composite(X)
    HH, C, B = cone_bilinears(H)
    HtH = H.conj().T @ H
    trHH = float(np.real(np.trace(HH)))
    tr2 = float(np.real(np.trace(HtH @ HtH)))
    VA, gA = _VA(a, p)
    VT = 2 * p['mT2'] * tau ** 2 + 4 * p['lT'] * tau ** 4
    d = (p['muA'] * a[:, None] + p['muT'] * tau * SIG[None, :]).ravel()
    V = (-p['m2c'] * trHH + p['b'] * tr2 + p['gam'] * trHH ** 2 + VA + VT
         + 2 * float(np.real(np.sum(d * np.diag(HH)))))
    GH = -p['m2c'] * H + 2 * p['b'] * (H @ HtH) + 2 * p['gam'] * trHH * H + 2 * d[:, None] * H
    G4 = GH.reshape(4, 2, 4, 2)
    Xc = X.conj()
    GX = np.einsum('ickb,ib->kc', G4, Xc) + np.einsum('kajc,ja->kc', G4, Xc)
    ga = gA + 2 * p['muA'] * np.real(np.diag(C))
    gtau = 4 * p['mT2'] * tau + 16 * p['lT'] * tau ** 3 + 2 * p['muT'] * float(np.real(B[0, 0] - B[1, 1]))
    g = np.concatenate([BD.T @ ga, [gtau], 2 * GX.real.ravel(), 2 * GX.imag.ravel()])
    return V, g


def fd_grad(fun, z, p, h=1e-6):
    g = np.zeros_like(z)
    for k in range(len(z)):
        zp = z.copy(); zm = z.copy(); zp[k] += h; zm[k] -= h
        g[k] = (fun(zp, p)[0] - fun(zm, p)[0]) / (2 * h)
    return g


# ----------------------------------------------------------------------------------------------------------------
# 4. stabiliser and classification
# ----------------------------------------------------------------------------------------------------------------
def _flat(*Ms):
    return np.concatenate([np.concatenate([np.asarray(M, complex).real.ravel(), np.asarray(M, complex).imag.ravel()])
                           for M in Ms])


def stab_dim(A, TL, TR, XL, XR, rtol=1e-5, return_sv=False):
    """Dimension of the stabiliser of (A, T_L, T_R, X_L, X_R) in su(4)+su(2)_L+su(2)_R (dim 21)."""
    Z4, Z2, Z42 = np.zeros((4, 4)), np.zeros((2, 2)), np.zeros((4, 2))
    rows = []
    for G in SU4:
        rows.append(_flat(1j * (G @ A - A @ G), Z2, Z2, 1j * G @ XL, 1j * G @ XR))
    for G in SU2:
        rows.append(_flat(Z4, 1j * (G @ TL - TL @ G), Z2, -1j * XL @ G, Z42))
    for G in SU2:
        rows.append(_flat(Z4, Z2, 1j * (G @ TR - TR @ G), Z42, -1j * XR @ G))
    s = np.linalg.svd(np.array(rows), compute_uv=False)
    thr = rtol * max(1.0, s[0])
    rank = int(np.sum(s > thr))
    if return_sv:
        return 21 - rank, s
    return 21 - rank


def sv2(X):
    s = np.linalg.svd(X, compute_uv=False)
    return s[0], s[1]


def orbit_of(a, rtol=1e-5):
    """Orbit type of a traceless diagonal adjoint vacuum: '0', '31', '22' or 'other'. (3,1): three equal
    eigenvalues (two adjacent small gaps in the sorted list); (2,2): two equal pairs (outer gaps small, middle not)."""
    a = np.asarray(a, float)
    sc = max(float(np.max(np.abs(a))), 1e-300)
    if sc < 1e-9:
        return '0'
    ev = np.sort(a)
    g = np.diff(ev) < rtol * sc
    if (g[0] and g[1]) or (g[1] and g[2]):
        return '31'
    if g[0] and g[2] and not g[1]:
        return '22'
    return 'other'


def classify_J(a, tau, X, tscale=1.0):
    A = np.diag(a).astype(complex); T = np.diag([tau, -tau]).astype(complex)
    t = float(np.sum(np.abs(X) ** 2))
    if t < 1e-10 * max(1.0, tscale):
        d = stab_dim(A, np.zeros((2, 2)), T, np.zeros((4, 2)), np.zeros((4, 2)))
        return dict(cls='NONE', d=d, t=t, r=0.0)
    s1, s2 = sv2(X)
    r = s2 / s1
    rank1 = r < 1e-5
    Xc = X
    if rank1:                                    # remove the numerically-zero second singular direction
        U, S, Vh = np.linalg.svd(X)
        Xc = S[0] * np.outer(U[:, 0], Vh[0])
    d = stab_dim(A, np.zeros((2, 2)), T, np.zeros((4, 2)), Xc)
    if rank1 and d == 12:
        c = 'SM'
    elif not rank1:
        c = 'SPREAD'
    elif d < 12:
        c = 'ANTI'
    else:
        c = 'OTHER'
    return dict(cls=c, d=d, t=t, r=float(r))


def classify_LR(a, tL, tR, XL, XR, tscale=1.0):
    A = np.diag(a).astype(complex)
    TL = np.diag([tL, -tL]).astype(complex); TR = np.diag([tR, -tR]).astype(complex)
    tl = float(np.sum(np.abs(XL) ** 2)); trr = float(np.sum(np.abs(XR) ** 2))
    tmax = max(1.0, tl, trr, tscale)
    zl, zr = tl < 1e-10 * tmax, trr < 1e-10 * tmax
    def clean(X):
        U, S, Vh = np.linalg.svd(X)
        return (S[0] * np.outer(U[:, 0], Vh[0]), S[1] / S[0]) if S[0] > 0 else (X, 0.0)
    XLc, rl = (np.zeros((4, 2), complex), 0.0) if zl else clean(XL)
    XRc, rr = (np.zeros((4, 2), complex), 0.0) if zr else clean(XR)
    Tzero = lambda x: abs(x) < 1e-5 * max(1.0, abs(tL), abs(tR))
    if zl and zr:
        d = stab_dim(A, TL, TR, XL * 0, XR * 0)
        return dict(cls='NONE', d=d, tL=tl, tR=trr)
    if not zl and not zr:
        d = stab_dim(A, TL, TR, XL, XR)
        return dict(cls='TWO-SIDED', d=d, tL=tl, tR=trr, rL=float(rl), rR=float(rr))
    # one-sided
    side = 'R' if zl else 'L'
    rX = rr if side == 'R' else rl
    Toth = tL if side == 'R' else tR
    if rX >= 1e-5:
        d = stab_dim(A, TL, TR, XL if side == 'L' else XL * 0, XR if side == 'R' else XR * 0)
        return dict(cls='SPREAD', side=side, d=d, tL=tl, tR=trr)
    TLc = TL if not (side == 'R' and Tzero(tL)) else TL * 0
    TRc = TR if not (side == 'L' and Tzero(tR)) else TR * 0
    d = stab_dim(A, TLc, TRc, XLc, XRc)
    if not Tzero(Toth):
        c = 'OTHER-T'                            # the triplet of the empty side condenses
    elif d == 12:
        c = 'SM'
    elif d < 12:
        c = 'ANTI'
    else:
        c = 'OTHER'
    return dict(cls=c, side=side, d=d, tL=tl, tR=trr, Toth=float(Toth))


# ----------------------------------------------------------------------------------------------------------------
# 5. minimiser, seeds
# ----------------------------------------------------------------------------------------------------------------
LBFGS = dict(maxiter=20000, maxfun=60000, ftol=1e-15, gtol=1e-10, maxcor=30)


def local_min(fun, z0, p):
    r = minimize(fun, z0, args=(p,), jac=True, method='L-BFGS-B', options=LBFGS)
    r2 = minimize(fun, r.x, args=(p,), jac=True, method='L-BFGS-B', options=LBFGS)   # polish
    return float(r2.fun), r2.x


def lin_resp_A(X, p):
    """Diagonal linear response of A to the colour bilinear (valid for diagonal XX^+)."""
    r = np.real(np.diag(X @ X.conj().T))
    if p['mA2'] > 0:
        return -p['muA'] * (r - r.mean()) / (2 * p['mA2'])
    den = 2 * (p['lA1'] + 7 * p['lA2'] / 12.0)
    v = math.sqrt(max(-p['mA2'], 0) / den) if den > 0 else 1.0
    # orient the (3,1) direction along the most-populated colour k, with the sign that lowers the portal energy:
    # a_k = -3 s v/sqrt12, so mu_A a_k r_k < 0 for s = sign(mu_A)
    k = int(np.argmax(r))
    base = np.ones(4) / math.sqrt(12.0); base[k] = -3 / math.sqrt(12.0)
    s = 1.0 if p['muA'] >= 0 else -1.0
    return s * v * base


def lin_resp_T(X, p):
    P = X.conj().T @ X
    dP = float(np.real(P[0, 0] - P[1, 1]))
    if p['mT2'] > 0:
        return -p['muT'] * dP / (4 * p['mT2'])
    v = math.sqrt(-p['mT2'] / (4 * p['lT'])) if p['lT'] > 0 else 1.0
    return -v * np.sign(p['muT'] * dP) if p['muT'] * dP != 0 else v


def cA_cT(p):
    cA = p['muA'] ** 2 / (4 * p['mA2']) if p['mA2'] > 0 else 0.0
    cT = p['muT'] ** 2 / (4 * p['mT2']) if p['mT2'] > 0 else 0.0
    return cA, cT


def t_scales(p):
    lam0 = max(p['alpha'] + p['beta'], 1e-3)
    cA, cT = cA_cT(p)
    lsm = max(p['alpha'] + p['beta'] - 0.75 * cA - 0.5 * cT, 0.05 * lam0)
    lsp = max(p['alpha'] + 0.5 * p['beta'] - 0.25 * cA, 0.05 * lam0)
    return -p['mX2'] / (2 * lsm), -p['mX2'] / (2 * lsp)


def seeds_J(p, rng, nrand=8):
    tsm, tsp = t_scales(p)
    out = []
    for fac in (1.0, 9.0, 0.1):
        X = Xprod(3, 0, math.sqrt(tsm * fac))
        out.append(pack_J(lin_resp_A(X, p), lin_resp_T(X, p), X))
    Xs = np.zeros((4, 2), complex); Xs[0, 0] = Xs[1, 1] = math.sqrt(tsp / 2)
    out.append(pack_J(lin_resp_A(Xs, p), lin_resp_T(Xs, p), Xs))
    # anti-aligned: X along colour 0 with an own-VEV A pointing its unique eigenvector at colour 3
    den = 2 * (p['lA1'] + 7 * p['lA2'] / 12.0)
    vA = math.sqrt(max(-p['mA2'], 0.25) / den) if den > 0 else 1.0
    Xa = Xprod(0, 0, math.sqrt(tsm))
    for sA in (1.0, -1.0):
        out.append(pack_J(sA * vA * A31, lin_resp_T(Xa, p), Xa))
    # X = 0 with the adjoint on its orbits
    den2 = 2 * (p['lA1'] + p['lA2'] / 4.0)
    v22 = math.sqrt(max(-p['mA2'], 0.25) / den2) if den2 > 0 else 1.0
    tT = math.sqrt(max(-p['mT2'], 0.25) / (4 * max(p['lT'], 1e-3)))
    out.append(pack_J(vA * A31, tT, np.zeros((4, 2))))
    out.append(pack_J(v22 * A22, tT, np.zeros((4, 2))))
    sa = max(vA, abs(p['muA']) * tsm / (2 * abs(p['mA2']) + 1.0))
    st = max(tT, abs(p['muT']) * tsm / (4 * abs(p['mT2']) + 1.0))
    for _ in range(nrand):
        X = (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))) * math.sqrt(tsm * rng.uniform(0.3, 3.0) / 16)
        out.append(pack_J(BD @ rng.normal(scale=sa, size=3), rng.normal(scale=st), X))
    return out


def seeds_LR(p, rng, nrand=8):
    tsm, tsp = t_scales(p)
    lam = max(p['alpha'] + p['beta'], 1e-3)
    out = []
    Z = np.zeros((4, 2), complex)
    X = Xprod(3, 0, math.sqrt(tsm))
    out.append(pack_LR(lin_resp_A(X, p), 0.0, lin_resp_T(X, p), Z, X))           # R-side SM
    out.append(pack_LR(lin_resp_A(X, p), lin_resp_T(X, p), 0.0, X, Z))           # L-side SM (mirror)
    t2 = tsm / 2
    Xp = Xprod(3, 0, math.sqrt(t2))
    aa = lin_resp_A(Xp, p) * 2
    out.append(pack_LR(aa, lin_resp_T(Xp, p), lin_resp_T(Xp, p), Xp, Xp))       # two-sided, parallel colours
    Xo = Xprod(0, 0, math.sqrt(t2))
    out.append(pack_LR(lin_resp_A(Xp, p) + lin_resp_A(Xo, p), lin_resp_T(Xo, p), lin_resp_T(Xp, p), Xo, Xp))
    Xs = np.zeros((4, 2), complex); Xs[0, 0] = Xs[1, 1] = math.sqrt(tsp / 2)
    out.append(pack_LR(lin_resp_A(Xs, p), 0.0, lin_resp_T(Xs, p), Z, Xs))        # R-side spread
    tT = math.sqrt(max(-p['mT2'], 0.25) / (4 * max(p['lT'], 1e-3)))
    out.append(pack_LR(np.zeros(4), tT, tT, Z, Z))
    pert = (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))) * 1e-2 * math.sqrt(tsm)
    out.append(pack_LR(lin_resp_A(X, p), 0.01, lin_resp_T(X, p), pert, X))
    for _ in range(nrand):
        XL = (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))) * math.sqrt(tsm * rng.uniform(0.1, 2.0) / 16)
        XR = (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))) * math.sqrt(tsm * rng.uniform(0.1, 2.0) / 16)
        out.append(pack_LR(BD @ rng.normal(scale=0.5, size=3), rng.normal(scale=0.5), rng.normal(scale=0.5), XL, XR))
    return out


def seeds_cone(p, rng, nrand=6):
    out = []
    zsm = 1.0 / (2 * max(p['b'] + p['gam'], 1e-3))
    for fac in (1.0, 9.0, 0.2):
        X = Xprod(3, 0, (zsm * fac) ** 0.5)
        out.append(pack_J(np.zeros(4), 0.0, X))
    Xs = np.zeros((4, 2), complex); Xs[0, 0] = Xs[1, 1] = (2.0 / (2 * p['b'])) ** 0.5 / 2 ** 0.5
    out.append(pack_J(np.zeros(4), 0.0, Xs))
    Xm = np.zeros((4, 2), complex); Xm[3, 0] = 0.8; Xm[0, 1] = 0.4
    out.append(pack_J(np.zeros(4), 0.0, Xm))
    out.append(pack_J(0.5 * A31, 0.3, Xprod(0, 0, 0.7)))
    for _ in range(nrand):
        X = (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))) * 0.35
        out.append(pack_J(BD @ rng.normal(scale=0.3, size=3), rng.normal(scale=0.3), X))
    return out


def solve_point(kind, p, rng, nrand=8, extra_seeds=()):
    """Multistart minimisation. kind in {'J', 'LR', 'cone'}. Returns a dict with the vacuum, its class and the
    SM/non-SM gap."""
    if kind == 'J':
        fun, seeds, unpack, cls = vj, seeds_J(p, rng, nrand), unpack_J, classify_J
    elif kind == 'LR':
        fun, seeds, unpack, cls = vlr, seeds_LR(p, rng, nrand), unpack_LR, classify_LR
    else:
        fun, seeds, unpack, cls = vcone, seeds_cone(p, rng, nrand), unpack_J, classify_J
    seeds = list(seeds) + list(extra_seeds)
    res = []
    tsm = t_scales(p)[0] if kind != 'cone' else 1.0
    for z0 in seeds:
        V, z = local_min(fun, z0, p)
        c = cls(*unpack(z), tscale=tsm)
        res.append((V, z, c))
    res.sort(key=lambda r: r[0])
    V0, z0, c0 = res[0]
    Vsm = min([r[0] for r in res if r[2]['cls'] == 'SM'], default=float('inf'))
    Vno = min([r[0] for r in res if r[2]['cls'] != 'SM'], default=float('inf'))
    gap = Vsm - Vno
    amb = bool(np.isfinite(gap) and abs(gap) < 1e-9 * max(1.0, abs(V0)))
    return dict(V=V0, z=z0, cls=c0['cls'], info=c0, gap=float(gap) if np.isfinite(gap) else None, ambiguous=amb)


# ----------------------------------------------------------------------------------------------------------------
# 6. boundedness (random box)
# ----------------------------------------------------------------------------------------------------------------
def quartic_min_on_sphere(fun, p, rng, dim, nstart=16):
    """min over directions of V4(u)/|u|^4, with V4 = fun at quartic_only(p)."""
    q = quartic_only(p)
    def f(u, q):
        V, g = fun(u, q)
        n2 = u @ u
        return V / n2 ** 2, g / n2 ** 2 - 4 * V * u / n2 ** 3
    best = float('inf')
    for _ in range(nstart):
        u0 = rng.normal(size=dim)
        r = minimize(f, u0, args=(q,), jac=True, method='L-BFGS-B', options=dict(maxiter=5000, ftol=1e-15, gtol=1e-12))
        best = min(best, float(r.fun))
    return best


# ----------------------------------------------------------------------------------------------------------------
# 7. one-loop machinery for the adjoint (J.1) on explicit real generators
# ----------------------------------------------------------------------------------------------------------------
def adjoint_real_gens(n):
    """Real antisymmetric generators R^b (d x d) of the adjoint of SU(n): delta phi = theta^b R^b phi, from
    dA = i theta^b [T^b, A] with A = phi^c T^c."""
    T = E.su_gens(n)
    d = len(T)
    f = np.zeros((d, d, d))
    for a in range(d):
        for b in range(d):
            cm = T[a] @ T[b] - T[b] @ T[a]
            for c in range(d):
                f[a, b, c] = float(np.real(-2j * np.trace(cm @ T[c])))
    R = []
    for b in range(d):
        M = np.zeros((d, d))
        for dd in range(d):
            for c in range(d):
                M[dd, c] = -f[b, c, dd]
        R.append(M)
    return T, R, f


def adjoint_invariants(T):
    d = len(T)
    Id = np.eye(d)
    T1 = 0.25 * PLC.t4_from_forms(Id, Id)                   # (tr A^2)^2 = (phi.phi)^2/4
    t4 = np.einsum('aij,bjk,ckl,dli->abcd', np.array(T), np.array(T), np.array(T), np.array(T)).real
    import itertools
    T2 = np.zeros_like(t4)
    for perm in itertools.permutations(range(4)):
        T2 += np.transpose(t4, perm)
    return T1, T2


def adjoint_beta_coeffs(n=4):
    """16 pi^2 beta for (l1, l2) of V = l1 (trA^2)^2 + l2 trA^4 (n = 4) or V = l1 (trA^2)^2 (n = 2):
    gauge box coefficients (of g^4), scalar-loop quadratic coefficients, and the leg Casimir."""
    T, R, f = adjoint_real_gens(n)
    T1, T2 = adjoint_invariants(T)
    basis = [T1, T2] if n > 2 else [T1]
    box, rb = PLC.project(basis, PLC.gauge_box([R], [1.0]))
    C2 = PLC.casimir_matrix([R], [1.0])
    c2 = float(np.mean(np.diag(C2))); c2off = float(np.max(np.abs(C2 - c2 * np.eye(len(T)))))
    sc = {}
    L11, r11 = PLC.project(basis, PLC.lam2(T1))
    sc['11'] = L11
    res = [rb, r11]
    if n > 2:
        L22, r22 = PLC.project(basis, PLC.lam2(T2))
        Ls, rs = PLC.project(basis, PLC.lam2(T1 + T2))
        sc['22'] = L22; sc['12'] = Ls - L11 - L22
        res += [r22, rs]
    return dict(box=box, C2=c2, C2_offdiag=c2off, scalar=sc, proj_residual=max(res), T=T, R=R, T1=T1, T2=T2)


def adjoint_beta(l, g, co):
    """16 pi^2 d(l1, l2)/dt at gauge coupling g (n = 4 adjoint)."""
    l1, l2 = l
    s = co['scalar']
    b1 = co['box'][0] * g ** 4 + s['11'][0] * l1 * l1 + s['12'][0] * l1 * l2 + s['22'][0] * l2 * l2 - 12 * co['C2'] * g * g * l1
    b2 = co['box'][1] * g ** 4 + s['11'][1] * l1 * l1 + s['12'][1] * l1 * l2 + s['22'][1] * l2 * l2 - 12 * co['C2'] * g * g * l2
    return np.array([b1, b2])


# ----------------------------------------------------------------------------------------------------------------
# 8. engine content swap (J.4, LR.3)
# ----------------------------------------------------------------------------------------------------------------
SC_COMPOSITE = [('1', '2', '2', 1), ('4', '1', '2', 1)]
SC_J = SC_COMPOSITE + [('15', '1', '1', 0.5), ('1', '1', '3', 0.5)]
SC_LR0 = SC_COMPOSITE + [('4', '2', '1', 1)]
SC_LR = SC_COMPOSITE + [('4', '2', '1', 1), ('15', '1', '1', 0.5), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]


@contextlib.contextmanager
def swap_content(scalars):
    orig = E.CONTENTS['composite']
    new = dict(orig)
    new['scalars'] = list(scalars)
    new['b'], new['bab'] = E.ps_gauge_coeffs(E.FERMIONS_PS, new['scalars'])
    E.CONTENTS['composite'] = new
    try:
        yield new
    finally:
        E.CONTENTS['composite'] = orig


def fit_pipeline(cfg, log=print, ngrid=(1.0, 1.5, 2.0, 2.5, 3.0), target=None):
    """A's pipeline (protocol J.4): coarse n scan, bracketing brentq for M_h = target, full evaluation at n*."""
    target = E.INPUTS['Mh'] if target is None else target
    rows, guess = [], None
    for n in ngrid:
        try:
            r = E.evaluate(float(n), cfg, guess)
            guess = r['x']
            rows.append(r)
            log('  scan n=%.3f  m_R=%.4e  Lambda=%.4e  g=%.5f  M_h=%.3f  M_t=%.3f' % (n, r['mR'], r['Lambda'], r['g'],
                                                                                       r['Mh'], r['Mt']))
        except Exception as ex:                  # record and continue
            log('  scan n=%.3f  FAILED: %s' % (n, ex))
    br = None
    for i in range(len(rows) - 1):
        if (rows[i]['Mh'] - target) * (rows[i + 1]['Mh'] - target) < 0:
            br = (rows[i]['n'], rows[i + 1]['n'], rows[i]['x'])
            break
    if br is not None:
        roots, _ = E.fit_n(cfg, bracket=br, log=lambda *a: None)
        root = roots[0]
        root['n_status'] = 'fitted'
    else:
        root = E.evaluate(A_NSTAR, cfg, guess, full=True)
        root['n_status'] = 'no root in [1, 3]: evaluated at n = %.4f' % A_NSTAR
    return root, rows


# ----------------------------------------------------------------------------------------------------------------
# 9. finite geometry (LR.1, J.3a)
# ----------------------------------------------------------------------------------------------------------------
_FIN = {}


class _CLHelpers:
    """Verbatim re-implementation of the cl_onefamily.py helpers used here (its lines 13-18, 28-37, 40, 47-50, 54, 60,
    75). DEVIATION (recorded in the results): cl_onefamily cannot be imported on this machine, because its
    module-level bidoublet computation (line 61, not used by LR.1 or J.3) runs a full-matrices SVD of a
    30720 x 272 matrix and raises MemoryError (jl_controls run 1)."""
    def __init__(self, F3):
        self.F3 = F3
        self.N = F3.N

    @staticmethod
    def vec(M):
        return np.concatenate([M.real.ravel(), M.imag.ravel()])

    @staticmethod
    def unvec(v, n):
        return v[:n * n].reshape(n, n) + 1j * v[n * n:].reshape(n, n)

    def real_basis(self, mats, n, tol=1e-8):
        if not mats:
            return []
        A = np.array([self.vec(m) for m in mats]); u, s, vt = np.linalg.svd(A, full_matrices=False)
        k = int(np.sum(s > tol * max(1.0, s[0]))); return [self.unvec(b, n) for b in vt[:k]]

    def menu_general(self, Cc, beta):
        F3, N = self.F3, self.N
        idx16 = np.where(np.abs(np.diag(F3.P16)) > 0.5)[0]; idx16b = np.where(np.abs(np.diag(F3.P16b)) > 0.5)[0]
        Ci = np.linalg.inv(Cc); gens = []
        for i in idx16:
            for j in idx16b:
                for (r, c) in ((i, j), (j, i)):
                    Em = np.zeros((N, N), complex); Em[r, c] = 1.0
                    for Y in (Em, 1j * Em):
                        Z = (Y + beta @ Y.conj().T @ beta) / 2; Z = (Z + Cc @ np.conj(Z) @ Ci) / 2; gens.append(Z)
        return self.real_basis(gens, N)

    @staticmethod
    def proj_real(D, W):
        return sum(np.real(np.vdot(w, D)) * w for w in W) if W else 0 * D


def finite_objects():
    if not _FIN:
        import fst_check2 as F2
        import fst_check3 as F3
        CL = _CLHelpers(F3)
        I8, I4 = np.eye(8), np.eye(4)
        g4, g6, chi4 = F3.g4, F3.g6, F3.chi4
        so6_8 = [0.5 * g6[a] @ g6[b] for a in range(6) for b in range(a + 1, 6)]
        eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
        def M4(a, b): return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]
        qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]; qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
        chi4L = (np.eye(4) + chi4) / 2
        qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
        so6_S = [np.kron(x, I4) for x in so6_8]
        W66 = CL.menu_general(F3.C, F3.chi_m)
        D_maj1 = CL.proj_real(F3.D_maj, W66); D_maj1 = D_maj1 / (np.linalg.norm(D_maj1) / np.sqrt(2))
        _FIN.update(dict(F2=F2, F3=F3, CL=CL, Gam=F2.Gam, N=F3.N, C=F3.C, chi=F3.chi, chi_m=F3.chi_m,
                         so6=so6_S, suL=[np.kron(I8, q) for q in qL], suR=[np.kron(I8, q) for q in qR],
                         W66=W66, D_maj=D_maj1, P16=F3.P16, P16b=F3.P16b))
        _FIN['WE'] = CL.menu_general(F3.C, np.eye(F3.N))
    return _FIN


def span_residual(W, M):
    """relative residual of M outside the real span of the (orthonormal, vec-real) basis W."""
    CL = finite_objects()['CL']
    v = CL.vec(M)
    A = np.array([CL.vec(w) for w in W]).T
    c, *_ = np.linalg.lstsq(A, v, rcond=None)
    return float(np.linalg.norm(A @ c - v) / max(np.linalg.norm(v), 1e-300))


def casimir_on_menu(W, gens):
    """Matrix of D -> sum_G [G,[G,D]] on the real span of W (orthonormal in the vec-real inner product)."""
    CL = finite_objects()['CL']
    A = np.array([CL.vec(w) for w in W]).T
    cols = []
    for w in W:
        acc = np.zeros_like(w)
        for G in gens:
            acc = acc + G @ (G @ w - w @ G) - (G @ w - w @ G) @ G
        cols.append(CL.vec(acc))
    M = A.T @ np.array(cols).T
    return 0.5 * (M + M.T)
