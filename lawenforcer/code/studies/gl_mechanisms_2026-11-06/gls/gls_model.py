"""GL-S model: W1's content plus Sigma (15,2,2), complex, with its own Dirac Yukawa coupling.

Content (W1's fields.py, Content(with_sigma=True)): Delta_R (10,1,3), Delta_L (10,3,1), Phi (1,2,2), Sigma (15,2,2),
all complex; n = 248 real coordinates [x_R, y_R, x_L, y_L, x_P, y_P, x_S, y_S].
Fermions: three families psi_L (4,2,1) + psi^c (4bar,1,2), W1's conventions (ps_model.py).
Yukawas (one family, L = -1/2 psi^T M psi + h.c.):
  Majorana:  -1/2 f [ psi^c^T H_R psi^c + psi_L^T conj(H_L) psi_L ]                (W1)
  Dirac:     -psi_L^T [ y (1_4 (x) conj Phi) + s conj(Sigma) ] psi^c,                 (W1's y; new s = y_15)
             conj(Sigma) as the 8x8 matrix X[(i,al),(j,a)] = conj(Sigma[i,j,al,a]).
  No Phi~ and no Sigma~ coupling: the PQ U(1) with charges Delta_R 0, Delta_L 2, Phi 1, Sigma 1 is exact (W1's choice,
  extended to Sigma). The colour-singlet part of Sigma is Sigma = s15 sqrt2 T_15 (x) E, sqrt2 T_15 = diag(1,1,1,-3)/sqrt12:
  quark coupling s/sqrt12, lepton coupling -3 s/sqrt12.
Quartic basis: the U(1)_X- and U(1)_PQ-neutral PS-invariant real quartics (83 by exact Racah-Speiser count,
gls_count.py), enumerated with W1's contraction code (invariants.py) restricted to PQ-neutral slot types.
W1's code is imported read-only (no bytecode is written: sys.dont_write_bytecode)."""
import sys, pathlib, pickle, hashlib
sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
W1_DIR = HERE.parents[1] / 'gauge_loop_so77_2026-11-05' / 'w1'
if str(W1_DIR) not in sys.path:
    sys.path.insert(0, str(W1_DIR))
from fields import Content, SU4, SU2                                  # noqa: E402  (W1, read-only)
from betacore import Basis, Model, fit_onto, yukawa_beta_matrices     # noqa: E402
from invariants import EPS, types_list, patterns_for, eval_pattern_batch  # noqa: E402

PQ = {'R': 0, 'L': 2, 'P': 1, 'S': 1}
BASIS_FILE = HERE / 'basis_sigma_pq.pkl'
BASIS_FILE_NOSIG = HERE / 'basis_rlp_pq.pkl'

def pq_charge(slots):
    return sum((-1 if cj else 1) * PQ[f] for f, cj in slots)

def build_basis_pq(content, fields, npts=400, seed=1, tol=1e-9, verbose=True):
    """W1's invariants.build_basis restricted to X- and PQ-neutral slot types (same per-type QR rank selection and
    global rank pruning), with enough sample points for the global rank (npts > number of invariants)."""
    import scipy.linalg as sla
    rng = np.random.default_rng(seed)
    tlist = [s for s in types_list(fields) if pq_charge(s) == 0]
    pts = [rng.normal(size=content.n) for _ in range(npts)]
    stacks = {}
    for f in fields:
        T = np.array([content.tensor(p, f) for p in pts])
        stacks[(f, False)] = T; stacks[(f, True)] = T.conj()
    Vtype = {}; gmax = 0.0; npat = 0
    for slots in tlist:
        pats = patterns_for(slots)
        if not pats:
            continue
        npat += len(pats)
        V = np.array([eval_pattern_batch(stacks, tuple(slots), spec, neps) for spec, neps in pats])
        Vtype[tuple(slots)] = (pats, V)
        gmax = max(gmax, np.abs(V).max())
    if verbose:
        print(f'{len(tlist)} X- and PQ-neutral types, {npat} contraction patterns', flush=True)
    basis = []; vals_all = []
    for slots in tlist:
        if tuple(slots) not in Vtype:
            continue
        pats, V = Vtype[tuple(slots)]
        R = np.concatenate([V.real, V.imag], axis=0)
        meta = [(p, 're') for p in pats] + [(p, 'im') for p in pats]
        nrm = np.linalg.norm(R, axis=1)
        ok = nrm > 1e-9 * gmax
        if not ok.any():
            continue
        Rn = R[ok] / nrm[ok, None]
        meta = [m for m, o in zip(meta, ok) if o]
        q, r, piv = sla.qr(Rn.T, pivoting=True, mode='economic')
        d = np.abs(np.diag(r))
        rank = int((d > tol * d[0]).sum())
        for i in piv[:rank]:
            (spec, neps), part = meta[i]
            basis.append((tuple(slots), spec, neps, part))
            v = eval_pattern_batch(stacks, tuple(slots), spec, neps)
            vals_all.append(v.real if part == 're' else v.imag)
        if verbose:
            print(f'  type {"".join(f + ("~" if cj else "") for f, cj in slots):10s}: {len(pats):5d} patterns -> rank {rank}', flush=True)
    V = np.array(vals_all)
    Vn = V / np.linalg.norm(V, axis=1, keepdims=True)
    s = np.linalg.svd(Vn, compute_uv=False)
    grank = int((s > tol * s[0]).sum())
    if verbose:
        print(f'total selected {len(basis)}, global rank {grank}', flush=True)
    if grank < len(basis):
        q, r, piv = sla.qr(Vn.T, pivoting=True, mode='economic')
        keep = sorted(piv[:grank])
        basis = [basis[i] for i in keep]
    return basis

def sha256(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()

def build(with_sigma=True, basis_file=None):
    """the GL-S model (Model of W1's betacore) with Yukawa structures 'f' (Majorana), 'y' (Phi Dirac), 's' (Sigma Dirac;
    only if with_sigma). basis_file: absolute path (default: this folder's PQ-neutral basis)."""
    C = Content(with_sigma=with_sigma)
    bf = pathlib.Path(basis_file) if basis_file else (BASIS_FILE if with_sigma else BASIS_FILE_NOSIG)
    terms = pickle.load(open(bf, 'rb'))
    B = Basis(C, terms, EPS)
    I4 = np.eye(4)
    def M_f(phi):
        HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8)
        M = np.zeros((16, 16), complex)
        M[:8, :8] = HL.conj(); M[8:, 8:] = HR
        return M
    def M_y(phi):
        P = C.tensor(phi, 'P')
        D = np.kron(I4, P.conj())
        M = np.zeros((16, 16), complex)
        M[:8, 8:] = D; M[8:, :8] = D.T
        return M
    def M_s(phi):
        S = C.tensor(phi, 'S')                                   # [i, j, al, a]
        D = S.conj().transpose(0, 2, 1, 3).reshape(8, 8)         # [(i, al), (j, a)]
        M = np.zeros((16, 16), complex)
        M[:8, 8:] = D; M[8:, :8] = D.T
        return M
    I2 = np.eye(2)
    fg = []
    for T in SU4:
        G = np.zeros((16, 16), complex); G[:8, :8] = np.kron(T, I2); G[8:, 8:] = -np.kron(T.conj(), I2); fg.append(('4', G))
    for T in SU2:
        G = np.zeros((16, 16), complex); G[:8, :8] = np.kron(I4, T); fg.append(('L', G))
    for T in SU2:
        G = np.zeros((16, 16), complex); G[8:, 8:] = -np.kron(I4, T.conj()); fg.append(('R', G))
    gs = {name: slice(C.off[name], C.off[name] + 2 * C.nc[name]) for name, _ in C.fields}
    factor_label = {0: '4', 1: 'L', 2: 'R'}
    gf = [factor_label[f] for f in C.factor]
    ys = {'f': M_f, 'y': M_y}
    if with_sigma:
        ys['s'] = M_s
    M = Model(B, C.t, gf, gs, ys, fg, ['4', 'L', 'R'])
    M.C = C
    return M

def fermion_C2(model, g):
    C2 = np.zeros((16, 16), complex)
    for f, G in model.fg:
        C2 += g[f]**2 * G @ G
    return C2

# ---------------- fermion parity (for the parity check of the Yukawa terms) ----------------
def yukawa_gauge_check(model, seed=3):
    """max |delta M + (iG)^T M + M (iG)| over generators and structures: zero iff psi^T M(phi) psi is invariant."""
    rng = np.random.default_rng(seed)
    phi = rng.normal(size=model.n)
    worst = {}
    for s, fn in model.ys.items():
        M0 = fn(phi); w = 0.0
        for A in range(model.t.shape[0]):
            dM = fn(model.t[A] @ phi)
            Gf = model.fg[A][1]
            r = dM + (1j * Gf).T @ M0 + M0 @ (1j * Gf)
            w = max(w, np.abs(r).max())
        worst[s] = w / max(np.abs(M0).max(), 1e-300)
    return worst
