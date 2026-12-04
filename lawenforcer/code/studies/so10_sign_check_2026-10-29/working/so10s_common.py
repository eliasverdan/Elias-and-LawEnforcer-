"""so10s_common.py -- start-up helpers and the exact construction for the frozen protocol
RESULTS_2026-10-29_testSO10S_carrier_sign.md (Test SO10S: does SO(10) invariance of the carrier's quartic potential,
imposed where SO(10) breaks to Pati-Salam, fix the sign of eta_eff?).

startup(mode) recomputes the sha256 of the protocol's frozen prefix (up to and including the marker text) and aborts on
mismatch. It prints the sha256 of the modules and the interpreter and library versions, and tees the output to a
numbered log: working/out/so10s_run_runN_output.txt for runs of record, working/dev/ for development checks.

Construction (protocol S1). Everything that decides a number is exact: integer or Gaussian-integer arrays (int64 pairs
with overflow guards) and Python Fractions. Conventions:
  - Lambda^5 C^10 in the basis e_I, I an increasing 5-subset (252); standard Hermitian form; Q2 = sum_I |Sigma_I|^2.
  - L_ab (a<b): L e_b = e_a, L e_a = -e_b, acting as derivations. Each acts on Lambda^5 as a signed partial
    permutation (src, sgn): (X v)[J] = sgn[J] v[src[J]].
  - Two-index objects V (252 x 252) carry the action X V + V X^T, for Sigma (x) Sigma and for Sigma (x) conj(Sigma)
    alike (X is real). Casimir C = sum_g act_g^2; eigenvalue -C2(R).
  - The 126 is the Hodge-star eigenspace containing D5 = (e0+ie1)^(e2+ie3)^(e4+ie5)^(e6+ie7)^(e8+ie9).
  - Cl(10): Gamma_2k = s3^k s1 1^(4-k), Gamma_2k+1 = s3^k s2 1^(4-k); spin generator (1/2) Gamma_a Gamma_b <-> L_ab;
    16 = {s3^(x)5 = +1}; B(psi, chi)_I = psi^T C Gamma_I chi, v_a(psi) = psi^T C Gamma_a psi.
"""
import sys, pathlib, hashlib, itertools, time, platform
from fractions import Fraction as Fr
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
NOTEDIR = HERE.parent
ROOT = NOTEDIR.parent.parent                      # spectral_route_2026-09
OUT = HERE / 'out'
DEV = HERE / 'dev'
PROTOCOL = 'RESULTS_2026-10-29_testSO10S_carrier_sign.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
PREFIX_SHA = '413a63dabd98c92ec1ffa00005f5730ed05b329e390facee166a46837fc3f4ce'
MODULES = ('so10s_common.py', 'so10s_chars.py', 'so10s_run.py')


# ----------------------------------------------------------------------------------------------- start-up and logging
class Tee:
    def __init__(self, path):
        self.f = open(path, 'w', encoding='utf-8', newline='\n')
        self.stdout = sys.stdout

    def write(self, s):
        self.stdout.write(s)
        self.f.write(s)

    def flush(self):
        self.stdout.flush()
        self.f.flush()


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix_hash(path):
    data = pathlib.Path(path).read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def next_run(folder, stem):
    folder.mkdir(exist_ok=True)
    n = 1
    while (folder / f'{stem}_run{n}_output.txt').exists():
        n += 1
    return n


def startup(mode):
    """mode 'run' (a run of record, log in out/) or 'dev' (development checks, log in dev/)."""
    folder = OUT if mode == 'run' else DEV
    stem = 'so10s_run' if mode == 'run' else 'so10s_dev'
    n = next_run(folder, stem)
    log = folder / f'{stem}_run{n}_output.txt'
    sys.stdout = Tee(log)
    say(f'Test SO10S -- {mode} {n} -- log {log.name} -- {time.strftime("%Y-%m-%d %H:%M:%S %z")}')
    h = prefix_hash(ROOT / PROTOCOL)
    say('protocol', PROTOCOL)
    say('frozen_prefix_sha256 =', h)
    if h != PREFIX_SHA:
        say('ABORT: frozen prefix hash differs from', PREFIX_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    for name in MODULES:
        p = HERE / name
        if p.exists():
            say(f'sha256 {name} = {sha_file(p)}')
    import sympy
    say(f'python {platform.python_version()} ({sys.executable}); numpy {np.__version__}; sympy {sympy.__version__}')
    return n


CHECKS = []


def check(name, cond, detail=''):
    CHECKS.append((name, bool(cond)))
    say(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f'  {detail}' if detail else ''))
    return bool(cond)


# ----------------------------------------------------------------------------------------------- Lambda^5 and so(10)
N = 10
SUB5 = list(itertools.combinations(range(N), 5))
IDX5 = {s: i for i, s in enumerate(SUB5)}
D = len(SUB5)                                     # 252
GENS = [(a, b) for a in range(N) for b in range(a + 1, N)]
GIDX = {g: k for k, g in enumerate(GENS)}


def psign(seq):
    a = list(seq)
    s = 1
    for i in range(len(a)):
        for j in range(len(a) - 1 - i):
            if a[j] > a[j + 1]:
                a[j], a[j + 1] = a[j + 1], a[j]
                s = -s
    return s


def _gen_action(a, b):
    src = -np.ones(D, dtype=np.int64)
    sgn = np.zeros(D, dtype=np.int64)
    for i, I in enumerate(SUB5):
        if b in I and a not in I:
            new, c = [a if t == b else t for t in I], 1
        elif a in I and b not in I:
            new, c = [b if t == a else t for t in I], -1
        else:
            continue
        J = IDX5[tuple(sorted(new))]
        assert src[J] == -1
        src[J] = i
        sgn[J] = c * psign(new)
    return np.maximum(src, 0), sgn


GACT = [_gen_action(a, b) for (a, b) in GENS]


def actv(k, v):
    """generator k on a Lambda^5 vector (any dtype)."""
    s, g = GACT[k]
    return g * v[s]


def actM(k, V):
    """generator k on a two-index object: X V + V X^T."""
    s, g = GACT[k]
    return g[:, None] * V[s, :] + V[:, s] * g[None, :]


LIM = 2 ** 60


def _guard(M):
    if M.dtype == np.int64:
        m = int(np.abs(M).max()) if M.size else 0
        if m >= LIM:
            raise OverflowError('int64 guard exceeded')
    return M


def cas2(V, gens=None):
    """Casimir sum_g act_g^2 on a real (int64) two-index object."""
    out = np.zeros_like(V)
    for k in (range(len(GENS)) if gens is None else gens):
        W = actM(k, V)
        out += actM(k, W)
    return _guard(out)


def casv(v, gens=None):
    out = np.zeros_like(v)
    for k in (range(len(GENS)) if gens is None else gens):
        out += actv(k, actv(k, v))
    return _guard(out) if v.dtype == np.int64 else out


# ----------------------------------------------------------------------------------------------- Gaussian-integer helpers
def ri(z):
    """complex128 array with integer entries -> (re, im) int64, exactness asserted."""
    re, im = np.rint(z.real), np.rint(z.imag)
    assert np.all(re == z.real) and np.all(im == z.imag), 'non-integer entries'
    assert np.abs(re).max(initial=0) < 2 ** 52 and np.abs(im).max(initial=0) < 2 ** 52
    return re.astype(np.int64), im.astype(np.int64)


def cas2c(P):
    return cas2(P[0]), cas2(P[1])


def _obj(a):
    return a.astype(object)


def inner(U, V, mask=None):
    """exact <U, V> = sum conj(U) V for (re, im) int64 pairs; returns (Re, Im) as Python ints.
    mask: optional boolean array selecting the entries where U can be non-zero."""
    Ur, Ui = U
    Vr, Vi = V
    if mask is not None:
        Ur, Ui, Vr, Vi = Ur[mask], Ui[mask], Vr[mask], Vi[mask]
    Ur, Ui, Vr, Vi = _obj(Ur), _obj(Ui), _obj(Vr), _obj(Vi)
    return int((Ur * Vr + Ui * Vi).sum()), int((Ur * Vi - Ui * Vr).sum())


def outer(a, b):
    """(re, im) of a (x) b for (re, im) int64 vectors."""
    ar, ai = a
    br, bi = b
    return (_guard(np.outer(ar, br) - np.outer(ai, bi)), _guard(np.outer(ar, bi) + np.outer(ai, br)))


def outer_conj(a, b):
    """(re, im) of a (x) conj(b)."""
    ar, ai = a
    br, bi = b
    return (_guard(np.outer(ar, br) + np.outer(ai, bi)), _guard(np.outer(ai, br) - np.outer(ar, bi)))


def addc(*terms):
    """sum of (coefficient, (re, im)) with integer coefficients."""
    r = sum(c * t[0] for c, t in terms)
    i = sum(c * t[1] for c, t in terms)
    return _guard(r), _guard(i)


def q2(v):
    """exact Q2 of a (re, im) int64 Lambda^5 vector."""
    return int((_obj(v[0]) ** 2 + _obj(v[1]) ** 2).sum())


# ----------------------------------------------------------------------------------------------- Lagrange projectors
CV_SYM2 = {'54': -20, '1050': -36, '4125': -48, '2772': -60}
CV_PH = {'1': 0, '45': -16, '210': -24, '770': -36, '5940': -44, '8910': -56}


def lagrange(cv):
    """coefficients (Fractions, ascending powers) of the projector polynomials for the eigenvalue table cv."""
    out = {}
    for R, c in cv.items():
        poly = [Fr(1)]
        for R2, c2 in cv.items():
            if R2 == R:
                continue
            new = [Fr(0)] * (len(poly) + 1)
            for k, p in enumerate(poly):
                new[k + 1] += p / (c - c2)
                new[k] += -c2 * p / (c - c2)
            poly = new
        out[R] = poly
    return out


LAG_SYM2 = lagrange(CV_SYM2)
LAG_PH = lagrange(CV_PH)


def moments(V, kmax, mask=None):
    """exact real moments m_k = <V, C^k V>, k = 0..kmax (C self-adjoint), and the powers C^j V used."""
    pw = [V]
    for _ in range((kmax + 1) // 2):
        pw.append(cas2c(pw[-1]))
    m = []
    for k in range(kmax + 1):
        a, b = k // 2, k - k // 2
        re, im = inner(pw[a], pw[b], mask if a == 0 else None)
        assert im == 0, 'moment not real'
        m.append(re)
    return m


def proj_values(m, lag):
    return {R: sum(c * m[k] for k, c in enumerate(poly)) for R, poly in lag.items()}


def J_of(sig):
    """the four Sym^2(126) invariants J_R(Sigma) (Fractions) and Q2, for a (re, im) Lambda^5 vector in the 126."""
    V = outer(sig, sig)
    mask = (V[0] != 0) | (V[1] != 0)
    m = moments(V, 3, mask)
    return proj_values(m, LAG_SYM2), q2(sig)


def K_of(sig):
    """the six 126 x 126bar channel invariants K_R'(Sigma) (Fractions) and Q2."""
    W = outer_conj(sig, sig)
    mask = (W[0] != 0) | (W[1] != 0)
    m = moments(W, 5, mask)
    return proj_values(m, LAG_PH), q2(sig)


def powers(V, n):
    """[V, C V, ..., C^n V]."""
    pw = [V]
    for _ in range(n):
        pw.append(cas2c(pw[-1]))
    return pw


def bil(U, pw, lag, mask=None):
    """the bilinear values <U, P_R V> (complex Fractions as (re, im)) from the powers of V."""
    ips = [inner(U, p, mask) for p in pw]
    out = {}
    for R, poly in lag.items():
        re = sum(c * ips[k][0] for k, c in enumerate(poly))
        im = sum(c * ips[k][1] for k, c in enumerate(poly))
        out[R] = (re, im)
    return out


# ----------------------------------------------------------------------------------------------- Hodge star, the 126
STAR_DST = np.zeros(D, dtype=np.int64)
STAR_SGN = np.zeros(D, dtype=np.int64)
for _i, _I in enumerate(SUB5):
    _Ic = tuple(sorted(set(range(N)) - set(_I)))
    STAR_DST[_i] = IDX5[_Ic]
    STAR_SGN[_i] = psign(_I + _Ic)


def star(v):
    out = np.zeros_like(v)
    out[STAR_DST] = STAR_SGN * v
    return out


def form_from_vectors(vecs):
    out = np.zeros(D, complex)
    for I in SUB5:
        out[IDX5[I]] = np.linalg.det(np.array([[v[i] for i in I] for v in vecs]))
    return np.round(out.real) + 1j * np.round(out.imag)


def e(i):
    v = np.zeros(N, complex)
    v[i] = 1
    return v


D5FORM = form_from_vectors([e(0) + 1j * e(1), e(2) + 1j * e(3), e(4) + 1j * e(5), e(6) + 1j * e(7), e(8) + 1j * e(9)])
_sd = star(D5FORM)
LAM = 1j if np.allclose(_sd, 1j * D5FORM) else (-1j if np.allclose(_sd, -1j * D5FORM) else None)
REPS0 = [I for I in SUB5 if 0 in I]               # the 126 basis b_I = e_I + beta_I e_{I^c}, I containing 0


def in126(z):
    return np.allclose(star(z), LAM * z)


def basis126():
    """the 126 basis vectors b_I (complex128 Lambda^5 vectors with entries 1 and +-i)."""
    out = []
    for I in REPS0:
        b = np.zeros(D, complex)
        b[IDX5[I]] = 1
        b = b + (star(b) / LAM)          # star b = LAM b  <=>  b = e_I + star(e_I)/LAM (star^2 = -1, LAM^2 = -1)
        out.append(b)
    return out


# ----------------------------------------------------------------------------------------------- PS Casimirs on Lambda^5
SO6 = [GIDX[(a, b)] for (a, b) in GENS if b <= 5]
SO4 = [GIDX[(a, b)] for (a, b) in GENS if a >= 6]


def thooft(sign):
    """the three doubled su(2) generators 2T_k = L + sign L' (as pairs of generator indices with signs)."""
    return [((GIDX[(6, 7)], 1), (GIDX[(8, 9)], sign)), ((GIDX[(6, 8)], 1), (GIDX[(7, 9)], -sign)),
            ((GIDX[(6, 9)], 1), (GIDX[(7, 8)], sign))]


def act2T(T, v):
    (k1, s1), (k2, s2) = T
    return s1 * actv(k1, v) + s2 * actv(k2, v)


def c6(v):
    return casv(v, SO6)


def c4su2(v, sign):
    """4 x the su(2)_sign Casimir sum_k T_k^2 (eigenvalue -4 j(j+1))."""
    out = np.zeros_like(v)
    for T in thooft(sign):
        out += act2T(T, act2T(T, v))
    return out


# ----------------------------------------------------------------------------------------------- Cl(10), the 16, B
S1M = np.array([[0, 1], [1, 0]], complex)
S2M = np.array([[0, -1j], [1j, 0]], complex)
S3M = np.array([[1, 0], [0, -1]], complex)
I2M = np.eye(2, dtype=complex)


def kron_all(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


GAM = []
for _k in range(5):
    GAM.append(kron_all([S3M] * _k + [S1M] + [I2M] * (4 - _k)))
    GAM.append(kron_all([S3M] * _k + [S2M] + [I2M] * (4 - _k)))


def slot_signs(n):
    return tuple(1 - 2 * ((n >> (4 - k)) & 1) for k in range(5))


SIXTEEN = [n for n in range(32) if np.prod(slot_signs(n)) > 0]


def gprod(idx):
    M = np.eye(32, dtype=complex)
    for a in idx:
        M = M @ GAM[a]
    return M


def choose_C():
    """C from {G1G3G5G7G9, G0G2G4G6G8} with C Gamma_I symmetric on the 16 for every 5-subset I and B non-zero."""
    for cand in ((1, 3, 5, 7, 9), (0, 2, 4, 6, 8)):
        C = gprod(cand)
        ok, nz = True, False
        for I in SUB5:
            M = (C @ gprod(I))[np.ix_(SIXTEEN, SIXTEEN)]
            if not np.allclose(M, M.T):
                ok = False
                break
            nz = nz or np.abs(M).max() > 0
        if ok and nz:
            return cand, C
    return None, None


CCAND, CMAT = choose_C()
CG5 = np.array([CMAT @ gprod(I) for I in SUB5])            # 252 x 32 x 32, monomial
CG1 = np.array([CMAT @ GAM[a] for a in range(N)])          # 10 x 32 x 32


def B(psi, chi):
    """the 5-form bilinear psi^T C Gamma_I chi (complex128, exact for small integer entries)."""
    return np.einsum('a,Iab,b->I', psi, CG5, chi)


def vbil(psi):
    return np.einsum('a,Iab,b->I', psi, CG1, psi)


def basis_spinor(n):
    v = np.zeros(32, complex)
    v[n] = 1
    return v


COL_LABELS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
R_LABELS = [(1, 1), (-1, -1)]


def w_index(c, r):
    s = tuple(c) + tuple(r)
    for n in range(32):
        if slot_signs(n) == s:
            return n
    raise ValueError(s)


EIGHT_R = [(c, r, w_index(c, r)) for c in COL_LABELS for r in R_LABELS]   # 8_R product basis w(c, r)
W1 = w_index((1, 1, 1), (1, 1))
W2 = w_index((1, -1, -1), (-1, -1))
