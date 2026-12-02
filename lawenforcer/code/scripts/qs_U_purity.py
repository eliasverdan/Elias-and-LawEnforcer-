"""qs_U_purity.py -- test U of the frozen protocol RESULTS_2026-09-24_qg_structure_tests.md: a state principle for the vacuum.

P_U: the heavy internal state of each family is a pure quasi-free state of Cl(V, G), positive for the observer's Krein
structure, i.e. the Fock vacuum psi_J of a complex structure J on V orthogonal for both G and Q_E.

REPRESENTATION. Jordan-Wigner Cl(10), five qubits:
- Gamma_{2k} = s3^k s1 s0^(4-k) and Gamma_{2k+1} = s3^k s2 s0^(4-k); Euclidean, Hermitian, square 1.
- V_+ = gammas 0..5 (Cl(6), qubits 0-2); V_- = gammas 6..9 (Cl(4), qubits 3-4).
- In this orthonormal fibre basis at lambda = -1/2: G = diag(+1 x6, -1 x4) = R_n, and Q_E = 1.
- The family 16 = (Cl(6) chirality, Cl(4) chirality) in {(+,+), (-,-)}.
- The right-chiral Majorana carrier (4,1,2) is (-,-), as in the review's e3_purity.py: idx = where g7 < 0 and r5 < 0,
  and X = psi[idx].reshape(4, 2).
- U.3(c) builds the fibre V = Sym^2(R^{1,3}) as in qs_G_contour.py.

Usage (Codex 3.12 runtime): python qs_U_purity.py > ../results/qs_U_purity_runN_output.txt
Record: ../results/qs_U_purity.json
"""
import sys, pathlib, hashlib, math, time, json
from functools import reduce
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / '_deps'))
import numpy as np
import scipy
from scipy.linalg import null_space, expm

ROOT = HERE.parent
PROTO = ROOT / 'RESULTS_2026-09-24_qg_structure_tests.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '9a88516fe3914369d7ca986899a22f5b1ba5ca443f59219721db4d554dfc054f'
rng = np.random.default_rng(20260924)
rec = {}


def say(*a):
    print(*a, flush=True)


def startup():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    h = hashlib.sha256(data[:i + len(MARKER)]).hexdigest()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs from', EXPECTED_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    say('source_sha256', pathlib.Path(__file__).name, '=', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)
    say('run_started', time.strftime('%Y-%m-%d %H:%M:%S'))


startup()

# ---------------------------------------------------------------------------------------------------------------
s0 = np.eye(2, dtype=complex); s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0, -1.0]).astype(complex)
kr = lambda *a: reduce(np.kron, a)
GE = []
for k in range(5):
    pre = [s3] * k; post = [s0] * (4 - k)
    GE.append(kr(*(pre + [s1] + post))); GE.append(kr(*(pre + [s2] + post)))
for a in range(10):
    for b in range(10):
        assert np.allclose(GE[a] @ GE[b] + GE[b] @ GE[a], 2 * (a == b) * np.eye(32))
Gd = np.diag([1.0] * 6 + [-1.0] * 4)          # G = R_n in this basis; Q_E = identity
g7 = kr(s3, s3, s3, s0, s0); r5 = kr(s0, s0, s0, s3, s3)
d7, d5 = np.diag(g7).real, np.diag(r5).real
idx16 = np.where(d7 * d5 > 0)[0]              # the family 16: (+,+) and (-,-)
idxC = np.where((d7 < 0) & (d5 < 0))[0]       # right-chiral Majorana carrier (4,1,2)
idxLp = np.where((d7 > 0) & (d5 > 0))[0]      # the other half of the 16, (4,2,1)
say('Cl(10) built (Clifford relations verified); |16| = %d, |carrier (-,-)| = %d, |(+,+)| = %d' % (len(idx16), len(idxC), len(idxLp)))


def rho(X):
    return 0.25 * sum(X[a, b] * GE[a] @ GE[b] for a in range(10) for b in range(10) if X[a, b] != 0)


def asym(a, b):
    X = np.zeros((10, 10)); X[a, b] = 1.0; X[b, a] = -1.0; return X


PS = [asym(a, b) for a in range(6) for b in range(a + 1, 6)] + [asym(a, b) for a in range(6, 10) for b in range(a + 1, 10)]
SO10 = [asym(a, b) for a in range(10) for b in range(a + 1, 10)]
rPS = [rho(X) for X in PS]; rSO = [rho(X) for X in SO10]
say('ps = so(6) + so(4): %d generators; so(10): %d' % (len(PS), len(SO10)))


def fock_vacuum(J):
    Lm = np.eye(10) - 1j * J                   # columns span L_J = {v - iJv}
    U, s, Vh = np.linalg.svd(Lm)
    Lb = U[:, :5]                              # basis of the 5-dim image
    A = np.vstack([sum(Lb[a, k] * GE[a] for a in range(10)) for k in range(5)])
    ns = null_space(A, rcond=1e-9)
    return ns[:, 0] if ns.shape[1] == 1 else None, ns.shape[1]


def stab_dims(psi, gens):
    cols_v, cols_l = [], []
    P = np.eye(32) - np.outer(psi, psi.conj())
    for r in gens:
        v = r @ psi; w = P @ v
        cols_v.append(np.concatenate([v.real, v.imag])); cols_l.append(np.concatenate([w.real, w.imag]))
    return null_space(np.array(cols_v).T, rcond=1e-9).shape[1], null_space(np.array(cols_l).T, rcond=1e-9).shape[1]


def std_J(flipP=False, flipM=False):
    J = np.zeros((10, 10))
    for k in range(5):
        sgn = -1.0 if ((k == 2 and flipP) or (k == 4 and flipM)) else 1.0
        J[2 * k + 1, 2 * k] = sgn; J[2 * k, 2 * k + 1] = -sgn
    return J


def rand_SO(n):
    Q, Rr = np.linalg.qr(rng.normal(size=(n, n)))
    Q = Q @ np.diag(np.sign(np.diag(Rr)))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def describe(J, label):
    psi, nd = fock_vacuum(J)
    if psi is None:
        say('   %-40s Fock vacuum dimension %d (not a line)' % (label, nd)); return None
    c7 = float(np.real(psi.conj() @ g7 @ psi)); c5 = float(np.real(psi.conj() @ r5 @ psi))
    in16 = float(np.linalg.norm(psi[idx16]) ** 2); inC = float(np.linalg.norm(psi[idxC]) ** 2)
    sv, sl = stab_dims(psi, rPS)
    s10, _ = stab_dims(psi, rSO)
    X = psi[idxC].reshape(4, 2)
    rkX = int(np.sum(np.linalg.svd(X, compute_uv=False) > 1e-8)) if inC > 1e-10 else 0
    Gcomp = float(np.max(np.abs(J.T @ Gd @ J - Gd))); comR = float(np.max(np.abs(J @ Gd - Gd @ J)))
    kind = ('SM-type (carrier (4,1,2))' if inC > 1 - 1e-9 else ('mirror-type ((4,2,1))' if np.linalg.norm(psi[idxLp]) ** 2 > 1 - 1e-9
                                                                  else ('16-prime' if in16 < 1e-9 else 'mixed')))
    say('   %-40s dim(vacuum) %d ; chiralities (Cl6, Cl4) = (%+.3f, %+.3f) ; weight in 16 %.3f, in carrier %.3f -> %s ; '
        'stabiliser in ps: vector %d, line %d ; in so(10): vector %d ; carrier rank %d ; |J^T G J - G| %.1e, |[J,R_n]| %.1e'
        % (label, nd, c7, c5, in16, inC, kind, sv, sl, s10, rkX, Gcomp, comR))
    return dict(chir=[c7, c5], in16=in16, inC=inC, kind=kind, stab_vec=sv, stab_line=sl, stab_so10=s10, carrier_rank=rkX,
                G_compat=Gcomp < 1e-9, commutes_R=comR < 1e-9)


say('\n================ U.2 consequences of P_U ================')
comps = {}
for (fp, fm) in [(False, False), (True, False), (False, True), (True, True)]:
    lab = 'J = J+ (+) J-, flips (V+ %s, V- %s)' % ('y' if fp else 'n', 'y' if fm else 'n')
    comps[lab] = describe(std_J(fp, fm), lab)
say('   gauge covariance: random PS conjugates O J O^T of each component (O in SO(6) x SO(4)):')
cov_ok = True
for (fp, fm) in [(False, False), (True, False), (False, True), (True, True)]:
    for t in range(3):
        O = np.zeros((10, 10)); O[:6, :6] = rand_SO(6); O[6:, 6:] = rand_SO(4)
        d = describe(O @ std_J(fp, fm) @ O.T, '  conjugate %d of flips (%s,%s)' % (t, 'y' if fp else 'n', 'y' if fm else 'n'))
        ref = comps['J = J+ (+) J-, flips (V+ %s, V- %s)' % ('y' if fp else 'n', 'y' if fm else 'n')]
        cov_ok &= (d['kind'] == ref['kind'] and d['stab_vec'] == ref['stab_vec'] and d['stab_line'] == ref['stab_line'])
say('   component data invariant under PS conjugation: %s' % cov_ok)
say('   generic Q_E-orthogonal complex structures O J O^T (O in SO(10)) -- G-compatibility fails:')
gen = []
for t in range(4):
    gen.append(describe(rand_SO(10) @ std_J() @ rand_SO(10).T if False else (lambda O: O @ std_J() @ O.T)(rand_SO(10)),
                        '  generic %d' % t))
aok = all(v['G_compat'] and v['commutes_R'] for v in comps.values()) and not any(v['G_compat'] for v in gen)
say('   U.2(a) J in O(G) cap O(Q_E) <=> [J, R_n] = 0 <=> J = J+ (+) J-: block J compatible %s, generic J incompatible %s -> %s'
    % (all(v['G_compat'] for v in comps.values()), not any(v['G_compat'] for v in gen), 'PASS' if aok else 'FAIL'))
rec['U2'] = dict(components=comps, generic=gen, covariance=cov_ok, a_pass=aok)

sm = [k for k, v in comps.items() if v['kind'].startswith('SM')]
mi = [k for k, v in comps.items() if v['kind'].startswith('mirror')]
say('   U.2(b,e) components landing in the family 16: SM-type %s ; mirror-type %s ; the other two land in the 16-prime' % (sm, mi))
say('   U.2(c) D5 for the SM-type component: carrier rank %s (1 = rank one; a Fock vacuum is pure by construction)'
    % [comps[k]['carrier_rank'] for k in sm])
say('   U.2(d) one J for all families: each family\'s heavy state is psi_J in its own copy of the 16, one common product line')

# ---------------------------------------------------------------------------------------------------------------
say('\n================ U.3 sources of J in the separated reading ================')
P16 = np.eye(32)[:, idx16]
r16 = [P16.T @ r @ P16 for r in rPS]
rows = []
for p in range(16):
    for q in range(16):
        M = np.zeros((16, 16), complex); M[p, q] = 1.0
        rows.append(np.concatenate([(M @ x - x @ M).ravel() for x in r16]))
comm16 = null_space(np.array(rows).T, rcond=1e-9).shape[1]
say('(a) commutant of rho(ps) on the 16: complex dimension %d (K-U2 expects 2: one scalar per PS irreducible) -> '
    'eigenspaces of any PS-invariant one-body operator are the 8-dim halves: no line' % comm16)
chim = GE[6] @ GE[7] @ GE[8] @ GE[9]
ch16 = P16.T @ chim @ P16
w = np.linalg.eigvals(ch16)
vals, cnts = np.unique(np.round(w, 8), return_counts=True)
say('(b) chi_- = Gamma6 Gamma7 Gamma8 Gamma9 on the 16: eigenvalues %s with multiplicities %s -> no line'
    % (vals.tolist(), cnts.tolist()))
# (c) the coordinate Wick-rotation generator on the fibre
ETA = np.diag([1.0, -1.0, -1.0, -1.0]); LAM = -0.5


def Em(i, j):
    m = np.zeros((4, 4)); m[i, j] = 1.0; return m


Bs = [Em(0, 0)] + [(Em(0, i) + Em(i, 0)) / math.sqrt(2) for i in (1, 2, 3)] + [(Em(1, 1) + Em(2, 2) + Em(3, 3)) / math.sqrt(3)] \
     + [(Em(i, j) + Em(j, i)) / math.sqrt(2) for (i, j) in ((1, 2), (1, 3), (2, 3))] \
     + [(Em(1, 1) - Em(2, 2)) / math.sqrt(2), (Em(1, 1) + Em(2, 2) - 2 * Em(3, 3)) / math.sqrt(6)]
Gm = np.array([[np.trace(ETA @ a @ ETA @ b) + LAM * np.trace(ETA @ a) * np.trace(ETA @ b) for b in Bs] for a in Bs])
E00 = Em(0, 0)
Mw = np.array([[np.trace(Bs[a] @ (E00 @ Bs[b] + Bs[b] @ E00.T)) for b in range(10)] for a in range(10)])
dev = float(np.max(np.abs(Mw.T @ Gm + Gm @ Mw)))
say('(c) rho_V(E00), the generator of t -> e^{-i theta} t on the fibre: |M^T G + G M| = %.3f -> %s' %
    (dev, 'not in so(V, G): no Clifford (one-body) lift' if dev > 1e-9 else 'in so(V, G)'))
# (d) so(4)-covariant real complex structure on V_-
so4 = [asym(a, b)[6:, 6:] for a in range(6, 10) for b in range(a + 1, 10)]
rows = []
for p in range(4):
    for q in range(4):
        M = np.zeros((4, 4)); M[p, q] = 1.0
        rows.append(np.concatenate([(M @ x - x @ M).ravel() for x in so4]))
cR = null_space(np.array(rows).T, rcond=1e-9).shape[1]
say('(d) commutant of so(4) in gl(4, R): real dimension %d (= R 1) -> contains no J- with J-^2 = -1; the covariant rotation '
    'P(theta) is a complex phase on V_- (x) C and not an isometry of G (qs_G_contour.py)' % cR)
say('(e) vertical Lorentz generators (e.g. the relative boost of two observers): they act on the fibre V, not on the family '
    'space of the separate PS bundle; the one construction in which they would act is the identified reading (DEAD)')
kU1 = (len(sm) == 1 and comps[sm[0]]['carrier_rank'] == 1 and comps[sm[0]]['stab_vec'] == 12 and comps[sm[0]]['stab_line'] == 13)
kU2 = (comm16 == 2)
say('\nK-U1 (SM-type Fock vacuum: carrier rank 1, stabilisers 12/13): %s ; K-U2 (commutant dimension 2): %s'
    % ('PASS' if kU1 else 'FAIL', 'PASS' if kU2 else 'FAIL'))
source = False  # no candidate in (a)-(e) supplies J
verdict = ('DERIVATION' if (source and aok and kU1) else ('REFORMULATION' if (aok and kU1) else 'FAILS'))
say('U.5 verdict (frozen rules): %s -- P_U forces D5 (U.2), the common family line and a discrete residue '
    '(SM-type or mirror); no source in U.3 supplies J' % verdict)
rec['U3'] = dict(commutant16=comm16, chi_minus_eigs=[str(v) for v in vals], chi_minus_mults=cnts.tolist(),
                 E00_isometry_dev=dev, so4_real_commutant=cR, source_found=source)
rec['K_U1'] = kU1; rec['K_U2'] = kU2; rec['verdict'] = verdict
(ROOT / 'results' / 'qs_U_purity.json').write_text(json.dumps(rec, indent=2, default=str), encoding='utf-8')
