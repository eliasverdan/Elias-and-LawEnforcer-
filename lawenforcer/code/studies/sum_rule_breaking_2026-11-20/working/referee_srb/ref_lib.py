"""ref_lib.py -- helpers for the referee checks of Test SRB.  Written by the referee; independent of the compute agent's
srb_lib.py / srb_ma_lib.py (nothing is imported from them).

What is reused (read-only): spectral_route_2026-09/scripts/pt_engine.py (sha256 726a5fa3...7777): its SM RGEs, its PS
ps_rhs / down_run / gauge_fit for Test A's reduced model, the Buttazzo inversion.  Everything else here is new:
 - group theory from explicit matrices (SU(N) generators, reps 4, 6, 10, 15 of SU(4), 2, 3 of SU(2)); Dynkin indices and
   Casimirs computed, not tabulated; my own one- and two-loop gauge coefficients;
 - my own content swap (E.CONTENTS[name]['b'], ['bab'] replaced by my coefficients);
 - my own n-scan / root finding and my own self-consistent pole read-out (mu = M_t);
 - a general one-loop RG for real scalars + Weyl fermions (Machacek-Vaughn / Luo-Wang-Xiao), my own field construction.
"""
import sys, pathlib, math, hashlib, json, itertools, time
import numpy as np
import scipy, scipy.integrate, scipy.optimize, scipy.linalg
from scipy.optimize import brentq, root
from scipy.integrate import solve_ivp

HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[3]
SCRIPTS = SR / 'scripts'
ENGINE_SHA = '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777'
sys.path.insert(0, str(SCRIPTS))
import pt_engine as E                                   # noqa: E402
sys.path[:] = [p for p in sys.path if ('_deps' not in p) and (p != str(SCRIPTS))]
assert E.np is np
PI = math.pi
K1 = 1.0 / (16 * PI * PI)
I = E.INPUTS


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def header(script):
    print('script', pathlib.Path(script).name, 'sha256', sha(script), flush=True)
    print('ref_lib.py sha256', sha(__file__), flush=True)
    s = sha(E.__file__)
    print('pt_engine.py sha256', s, '->', 'PASS' if s == ENGINE_SHA else 'FAIL', flush=True)
    if s != ENGINE_SHA:
        sys.exit(3)
    print('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__, flush=True)
    print('run_started', time.strftime('%Y-%m-%d %H:%M:%S'), flush=True)


def say(*a):
    print(*a, flush=True)


def save(name, obj):
    def d(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        return str(o)
    (HERE / name).write_text(json.dumps(obj, indent=1, default=d), encoding='utf-8')


# ----------------------------------------------------------------------------------------------------------------
# group theory from explicit matrices
# ----------------------------------------------------------------------------------------------------------------
def sun(n):
    """Hermitian generators of SU(n) in the fundamental, Tr(T^a T^b) = delta/2 (my own construction)."""
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), complex); a[i, j] = a[j, i] = 0.5; out.append(a)
            a = np.zeros((n, n), complex); a[i, j] = -0.5j; a[j, i] = 0.5j; out.append(a)
    for k in range(1, n):
        a = np.zeros((n, n), complex)
        for m in range(k):
            a[m, m] = 1.0
        a[k, k] = -k
        a *= 1.0 / math.sqrt(2.0 * k * (k + 1))
        out.append(a)
    return out


def rep_sym2(T, sym=True):
    """Generators on Sym^2 (sym=True) or Lambda^2 of the fundamental, in an orthonormal basis."""
    n = T[0].shape[0]
    basis = []
    for i in range(n):
        for j in range(i, n) if sym else range(i + 1, n):
            v = np.zeros((n, n), complex)
            if i == j:
                v[i, i] = 1.0
            else:
                v[i, j] = 1 / math.sqrt(2); v[j, i] = (1 if sym else -1) / math.sqrt(2)
            basis.append(v.ravel())
    B = np.array(basis).T                                   # n^2 x d
    out = []
    for t in T:
        big = np.kron(t, np.eye(n)) + np.kron(np.eye(n), t)
        out.append(B.conj().T @ big @ B)
    return out


def rep_adj(T):
    n = len(T)
    f = np.zeros((n, n, n))
    for a in range(n):
        for b in range(n):
            c_ = T[a] @ T[b] - T[b] @ T[a]
            for c in range(n):
                f[a, b, c] = (-2j * np.trace(c_ @ T[c])).real
    return [-1j * f[b] for b in range(n)], f


def dynkin_casimir(Tr):
    """T(R) from Tr(T^a T^b) = T(R) delta^{ab}; C2(R) from sum_a T^a T^a = C2 1."""
    G = np.array([[np.trace(a @ b).real for b in Tr] for a in Tr])
    TR = G[0, 0]
    assert np.allclose(G, TR * np.eye(len(Tr)), atol=1e-12)
    C = sum(a @ a for a in Tr)
    C2 = C[0, 0].real
    assert np.allclose(C, C2 * np.eye(C.shape[0]), atol=1e-12)
    return TR, C2


T4 = sun(4); T2 = sun(2)
REPS4 = {'1': [np.zeros((1, 1), complex)] * 15, '4': T4, '4b': [-t.conj() for t in T4], '6': rep_sym2(T4, False),
         '10': rep_sym2(T4, True), '15': rep_adj(T4)[0]}
REPS2 = {'1': [np.zeros((1, 1), complex)] * 3, '2': T2, '3': rep_adj(T2)[0]}


def group_data():
    d4 = {}
    for k, v in REPS4.items():
        d4[k] = (v[0].shape[0],) + ((0.0, 0.0) if k == '1' else dynkin_casimir(v))
    d2 = {}
    for k, v in REPS2.items():
        d2[k] = (v[0].shape[0],) + ((0.0, 0.0) if k == '1' else dynkin_casimir(v))
    return d4, d2


D4, D2 = group_data()
CG = (D4['15'][2], D2['3'][2], D2['3'][2])              # adjoint Casimirs (4, 2, 2), computed


def gauge_coeffs(fermions, scalars):
    """My own one- and two-loop PS coefficients (Weyl fermions, complex scalars; mult 0.5 = real multiplet).
    MV: b = -11/3 C(G) + 2/3 S(F) + 1/3 S(S);  b_aa = -34/3 C(G)^2 + [2 C(F) + 10/3 C(G)] S(F) + [4 C(S) + 2/3 C(G)] S(S);
        b_ab = 2 C_b(F) S_a(F) + 4 C_b(S) S_a(S)."""
    b = np.array([-11.0 / 3.0 * c for c in CG])
    bab = np.diag([-34.0 / 3.0 * c * c for c in CG])
    for kind, lst in (('F', fermions), ('S', scalars)):
        for (r4, rL, rR, m) in lst:
            dat = [D4[r4], D2[rL], D2[rR]]
            dims = [x[0] for x in dat]
            S = [dat[a][1] * np.prod([dims[c] for c in range(3) if c != a]) for a in range(3)]
            C = [x[2] for x in dat]
            for a in range(3):
                if kind == 'F':
                    b[a] += m * 2.0 / 3.0 * S[a]
                    bab[a, a] += m * (2 * C[a] + 10.0 / 3.0 * CG[a]) * S[a]
                else:
                    b[a] += m * 1.0 / 3.0 * S[a]
                    bab[a, a] += m * (4 * C[a] + 2.0 / 3.0 * CG[a]) * S[a]
                for c in range(3):
                    if c != a:
                        bab[a, c] += m * (2.0 if kind == 'F' else 4.0) * C[c] * S[a]
    return b, bab


FERMIONS = [('4', '2', '1', 3), ('4b', '1', '2', 3)]


class content:
    """Run-time replacement of E.CONTENTS[carrier]['b','bab'] by MY coefficients for the given scalar list."""
    def __init__(self, carrier, scalars):
        self.carrier, self.scalars = carrier, scalars

    def __enter__(self):
        self.orig = E.CONTENTS[self.carrier]
        new = dict(self.orig)
        new['scalars'] = list(self.scalars)
        new['b'], new['bab'] = gauge_coeffs(FERMIONS, self.scalars)
        E.CONTENTS[self.carrier] = new
        return new

    def __exit__(self, *a):
        E.CONTENTS[self.carrier] = self.orig


# ----------------------------------------------------------------------------------------------------------------
# my own read-out and n fit on top of the engine's down-run
# ----------------------------------------------------------------------------------------------------------------
def pole_sc(sm_sol, alphas=I['alphas'], lo=120.0, hi=260.0):
    """Pole masses with the couplings read at mu = M_t (self-consistent)."""
    def f(M):
        y = sm_sol(math.log(M))
        return E.invert_pole(y[4], y[3], alphas)[1] - M
    M = brentq(f, lo, hi, xtol=1e-11)
    y = sm_sol(math.log(M))
    return E.invert_pole(y[4], y[3], alphas)


def point(n, cfg, guess=None):
    x, res = E.gauge_fit(n, cfg, guess)
    tr = E.down_run(x, n, cfg, t_end=math.log(I['MZ']), dense=True)
    Mh, Mt = pole_sc(tr.sm.sol, cfg['alphas'])
    return dict(n=n, x=x, Mh=Mh, Mt=Mt, mR=math.exp(x[0]), Lambda=math.exp(x[0] + x[1]), g=math.sqrt(4 * PI / x[2]),
                lam_mR=tr.lam_match, tr=tr)


def fit_n(cfg, grid=None, target=I['Mh']):
    grid = np.linspace(0.0, 3.0, 13) if grid is None else grid
    rows, gx = [], None
    for n in grid:
        p = point(float(n), cfg, gx); gx = p['x']; rows.append(p)
    roots = []
    for a, b in zip(rows[:-1], rows[1:]):
        if (a['Mh'] - target) * (b['Mh'] - target) < 0:
            cache = {'x': a['x']}

            def f(n):
                p = point(n, cfg, cache['x']); cache['x'] = p['x']
                return p['Mh'] - target
            ns = brentq(f, a['n'], b['n'], xtol=1e-9)
            roots.append(point(ns, cfg, cache['x']))
    return roots, rows


# ----------------------------------------------------------------------------------------------------------------
# general one-loop RG (real scalars, Weyl fermions); Test A's scheme: gauge terms from the FULL multiplet generators
# projected on the tracked real directions, scalar and Yukawa loops over the tracked fields only
# ----------------------------------------------------------------------------------------------------------------
def real_form(t):
    """complex generator t (delta z = i t z, z = (x + i y)/sqrt2) -> real antisymmetric R on (x, y)."""
    return np.block([[-t.imag, -t.real], [t.real, -t.imag]])


def sym4(T):
    out = np.zeros_like(T)
    for p in itertools.permutations(range(4)):
        out += T.transpose(p)
    return out / 24.0


class Theory:
    """P: (Nreal_full x ntracked) orthonormal tracked directions; Rs: list of (group index, real generator on the full
    scalar space); FG: list of (group index, Hermitian generator on the 16 Weyl fermions)."""
    def __init__(self, P, Rs, FG):
        self.P = P
        self.nr = P.shape[1]
        self.grp = np.array([gi for gi, _ in Rs])
        R = np.array([r for _, r in Rs])
        # anticommutators {R^A, R^B} projected
        self.ACp = np.einsum('ai,ABab,bj->ABij', P, np.einsum('Aab,Bbc->ABac', R, R) + np.einsum('Bab,Abc->ABac', R, R), P)
        self.C2p = np.array([-(P.T @ (r @ r) @ P) for r in R])
        self.fgrp = np.array([gi for gi, _ in FG])
        self.FG = np.array([t for _, t in FG])

    def beta(self, lam, Y, g):
        gw = g[self.grp] ** 2
        W = np.sqrt(gw)
        AC = self.ACp * (W[:, None, None, None] * W[None, :, None, None])
        A1 = np.einsum('ABab,ABcd->abcd', AC, AC)
        A = A1 + A1.transpose(0, 2, 1, 3) + A1.transpose(0, 3, 2, 1)
        Cs = np.einsum('A,Aab->ab', gw, self.C2p)
        L2 = np.einsum('abef,efcd->abcd', lam, lam)
        L2 = L2 + L2.transpose(0, 2, 1, 3) + L2.transpose(0, 3, 2, 1)
        Yd = np.conj(Y).transpose(0, 2, 1)
        MM = np.einsum('aij,bjk->abik', Y, Yd)
        nr = self.nr
        Tt = np.einsum('abij,cdji->abcd', MM, MM).real
        H = 6.0 * sym4(Tt)
        Y2S = np.einsum('aij,bij->ab', np.conj(Y), Y).real

        def legs(Mx):
            return (np.einsum('ae,ebcd->abcd', Mx, lam) + np.einsum('be,aecd->abcd', Mx, lam)
                    + np.einsum('ce,abed->abcd', Mx, lam) + np.einsum('de,abce->abcd', Mx, lam))
        bl = L2 - 4.0 * H + 3.0 * A + legs(Y2S) - 3.0 * legs(Cs)
        gf = g[self.fgrp] ** 2
        CF = np.einsum('A,Aij,Ajk->ik', gf, self.FG, self.FG)
        Y2F = np.einsum('bij,bjk->ik', Yd, Y)
        bY = (0.5 * (np.einsum('ji,ajk->aik', Y2F, Y) + np.einsum('aij,jk->aik', Y, Y2F))
              + 2.0 * np.einsum('bij,ajk,bkl->ail', Y, Yd, Y) + np.einsum('ba,bij->aij', Y2S, Y)
              - 3.0 * (np.einsum('ji,ajk->aik', CF, Y) + np.einsum('aij,jk->aik', Y, CF)))
        return K1 * bl, K1 * bY


def run_tensor(th, lam0, Y0, gsol, t0, t1, rtol=1e-9, atol=1e-11):
    nr = th.nr; nl = nr ** 4; sh = Y0.shape; ny = Y0.size

    def rhs(t, z):
        lam = z[:nl].reshape(nr, nr, nr, nr)
        Y = (z[nl:nl + ny] + 1j * z[nl + ny:]).reshape(sh)
        bl, bY = th.beta(lam, Y, gsol(t)[:3])
        return np.concatenate([bl.ravel(), bY.real.ravel(), bY.imag.ravel()])
    z0 = np.concatenate([lam0.ravel(), Y0.real.ravel(), Y0.imag.ravel()])
    sol = solve_ivp(rhs, (t0, t1), z0, method='DOP853', rtol=rtol, atol=atol)
    if sol.status < 0:
        raise RuntimeError(sol.message)
    z = sol.y[:, -1]
    return z[:nl].reshape(nr, nr, nr, nr), (z[nl:nl + ny] + 1j * z[nl + ny:]).reshape(sh)


# ----------------------------------------------------------------------------------------------------------------
# one family of Pati-Salam fermions (16 Weyl) and the scalar multiplets (my own index conventions)
#   Weyl index: Q_L (alpha, a) -> 2*alpha + a  [0..7];  R^c (beta, adot) -> 8 + 2*beta + adot  [8..15]
#   alpha, beta = 0,1,2 colour, 3 lepton;  a = SU(2)_L;  adot = 0 up-type (u^c, nu^c), 1 down-type (d^c, e^c)
# ----------------------------------------------------------------------------------------------------------------
I2, I4 = np.eye(2), np.eye(4)


def fermion_generators():
    out = []
    for t in T4:
        m = np.zeros((16, 16), complex); m[:8, :8] = np.kron(t, I2); m[8:, 8:] = np.kron(-t.conj(), I2); out.append((0, m))
    for t in T2:
        m = np.zeros((16, 16), complex); m[:8, :8] = np.kron(I4, t); out.append((1, m))
    for t in T2:
        m = np.zeros((16, 16), complex); m[8:, 8:] = np.kron(I4, -t.conj()); out.append((2, m))
    return out


FGEN = fermion_generators()


def bidoublet_gens():
    """phi_{a adot} (vec index 2a + adot), coupling Q^a R^c_adot phi_{a adot}:  phi -> U_L^* phi U_R^T."""
    g4 = [np.zeros((4, 4), complex) for _ in T4]
    gL = [-np.kron(t.conj(), I2) for t in T2]
    gR = [np.kron(I2, t) for t in T2]
    return g4, gL, gR


def span_gens():
    """F_{alpha beta}^{a adot} (vec index ((alpha*4 + beta)*2 + a)*2 + adot), coupling Q^{alpha a} R^c_{beta adot} F:
    F -> U4^* F U4^T (colour), U_L^* (.) U_R^T (weak).  Contains (1,2,2) (trace part) + (15,2,2)."""
    I16 = np.eye(16)
    g4 = [np.kron(-np.kron(t.conj(), I4) + np.kron(I4, t), np.eye(4)) for t in T4]
    gL = [np.kron(I16, -np.kron(t.conj(), I2)) for t in T2]
    gR = [np.kron(I16, np.kron(I2, t)) for t in T2]
    return g4, gL, gR


def delta_gens():
    """Delta_{alpha adot} (vec index 2 alpha + adot) in (4,1,2): Delta -> U4 Delta U_R^T."""
    g4 = [np.kron(t, I2) for t in T4]
    gL = [np.zeros((8, 8), complex) for _ in T2]
    gR = [np.kron(I4, t) for t in T2]
    return g4, gL, gR


def assemble(blocks):
    """blocks: list of (g4, gL, gR) complex generators per complex multiplet -> list of (group, real generator) on the
    full real space ordered [x_1..x_N, y_1..y_N] with N = total complex dimension."""
    dims = [b[0][0].shape[0] for b in blocks]
    N = sum(dims)
    out = []
    for gi, key in ((0, 0), (1, 1), (2, 2)):
        ng = (15, 3, 3)[gi]
        for A in range(ng):
            t = np.zeros((N, N), complex); o = 0
            for b, d in zip(blocks, dims):
                t[o:o + d, o:o + d] = b[key][A]; o += d
            out.append((gi, real_form(t)))
    return out, N, np.cumsum([0] + dims)


def yuk_matrix(couplings, offset_cplx, N, entries):
    """Real-field Yukawa matrices for one complex component at complex index offset_cplx: entries = list of
    (weyl_i, weyl_j, coefficient c) meaning L contains -c (psi_i psi_j) z + h.c. with z = (x + i y)/sqrt2.
    Returns (Yx, Yy) 16x16 symmetric."""
    Yx = np.zeros((16, 16), complex); Yy = np.zeros((16, 16), complex)
    for (i, j, c) in entries:
        Yx[i, j] += c / math.sqrt(2); Yx[j, i] += c / math.sqrt(2)
        Yy[i, j] += 1j * c / math.sqrt(2); Yy[j, i] += 1j * c / math.sqrt(2)
    return Yx, Yy


def wQ(alpha, a):
    return 2 * alpha + a


def wR(beta, ad):
    return 8 + 2 * beta + ad


def spectral_quartic(Y, g):
    """V4 = [Tr((M M+)^2) + 2 Tr(M+ M R R+) + (1/2) Tr((R R+)^2)]/(4 g^2), M = Dirac (Q_L x R^c) block, R = (R^c, R^c)
    block (Majorana); returns lambda_abcd = d^4 V4 (V = lambda_abcd phi^4/24)."""
    Mb = Y[:, :8, 8:]; Rb = Y[:, 8:, 8:]
    Md = np.conj(Mb).transpose(0, 2, 1); Rd = np.conj(Rb).transpose(0, 2, 1)
    TD = np.einsum('aij,bjk,ckl,dli->abcd', Mb, Md, Mb, Md).real
    TP = np.einsum('aij,bjk,ckl,dli->abcd', Md, Mb, Rb, Rd).real
    TM = np.einsum('aij,bjk,ckl,dli->abcd', Rb, Rd, Rb, Rd).real
    return 24.0 * sym4(TD + 2 * TP + 0.5 * TM) / (4 * g * g)
