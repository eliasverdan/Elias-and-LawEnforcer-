"""GL-HE machinery (pre-freeze, not decisive): the 191-element U(1)_X-neutral basis = GL-S's 83 PQ-neutral invariants
(gls/basis_sigma_pq.pkl, unchanged, first 83 entries) + the PQ-charged invariants (all X-neutral slot types with
PQ charge != 0, W1's contraction code with GL-S's per-type QR and global rank pruning). Checks: count 191 (Racah-Speiser,
gls_count.py), 108 charged, gauge invariance, list of charged types and their PQ charge.
Usage: python glhe_basis.py -> glhe/basis_191.pkl (+ sha256 printed)"""
import sys, time, pickle, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import scipy.linalg as sla
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'gls'))
import gls_model as gm                      # read-only (GL-S)
from invariants import types_list, patterns_for, eval_pattern_batch   # W1, read-only

t0 = time.time()
C = gm.Content(with_sigma=True)
fields = ['R', 'L', 'P', 'S']
neutral = pickle.load(open(gm.BASIS_FILE, 'rb'))
assert len(neutral) == 83
rng = np.random.default_rng(1)
pts = [rng.normal(size=C.n) for _ in range(500)]
stacks = {}
for f in fields:
    T = np.array([C.tensor(p, f) for p in pts]); stacks[(f, False)] = T; stacks[(f, True)] = T.conj()

def vals(b):
    slots, spec, neps, part = b
    v = eval_pattern_batch(stacks, tuple(slots), spec, neps)
    return v.real if part == 're' else v.imag

tl = [s for s in types_list(fields) if gm.pq_charge(s) != 0]
print(f'{len(tl)} X-neutral PQ-charged slot types', flush=True)
cand = []; gmax = 0.0; Vt = {}
for slots in tl:
    pats = patterns_for(slots)
    if not pats:
        continue
    V = np.array([eval_pattern_batch(stacks, tuple(slots), spec, neps) for spec, neps in pats])
    Vt[tuple(slots)] = (pats, V); gmax = max(gmax, np.abs(V).max())
for slots, (pats, V) in Vt.items():
    R = np.concatenate([V.real, V.imag], axis=0)
    meta = [(p, 're') for p in pats] + [(p, 'im') for p in pats]
    nrm = np.linalg.norm(R, axis=1); ok = nrm > 1e-9 * gmax
    if not ok.any():
        continue
    Rn = R[ok] / nrm[ok, None]; meta = [m for m, o in zip(meta, ok) if o]
    q, r, piv = sla.qr(Rn.T, pivoting=True, mode='economic')
    d = np.abs(np.diag(r)); rank = int((d > 1e-9 * d[0]).sum())
    for i in piv[:rank]:
        (spec, neps), part = meta[i]
        cand.append((tuple(slots), spec, neps, part))
    print(f'  type {"".join(f + ("~" if cj else "") for f, cj in slots):10s} PQ {gm.pq_charge(slots):+d}: '
          f'{len(pats):5d} patterns -> rank {rank}', flush=True)
# global pruning of the charged part, then the joint rank with the neutral 83
Vn_ = np.array([vals(b) for b in neutral]); Vc_ = np.array([vals(b) for b in cand])
nz = lambda V: V / np.linalg.norm(V, axis=1, keepdims=True)
q, r, piv = sla.qr(nz(Vc_).T, pivoting=True, mode='economic')
d = np.abs(np.diag(r)); grank = int((d > 1e-9 * d[0]).sum())
charged = [cand[i] for i in sorted(piv[:grank])]
print(f'charged candidates {len(cand)}, global rank {grank}', flush=True)
basis = list(neutral) + charged
Vall = nz(np.array([vals(b) for b in basis]))
sv = np.linalg.svd(Vall, compute_uv=False)
print(f'total {len(basis)} (Racah-Speiser 191); joint rank {int((sv > 1e-9 * sv[0]).sum())}; '
      f'smallest singular value ratio {sv[-1] / sv[0]:.2e}', flush=True)
assert len(basis) == 191
B = gm.Basis(C, basis, gm.EPS)
from scipy.linalg import expm
worst = 0.0
for _ in range(2):
    phi = rng.normal(size=C.n); v0 = B.val(phi)
    for A in range(C.t.shape[0]):
        v1 = B.val(expm(0.3 * C.t[A]) @ phi)
        worst = max(worst, np.abs(v1 - v0).max() / (np.abs(v0).max() + 1e-300))
print(f'gauge invariance worst relative change {worst:.2e}', flush=True)
fn = HERE / 'basis_191.pkl'
pickle.dump(basis, open(fn, 'wb'))
print(f'saved {fn.name}, sha256 {gm.sha256(fn)}; {time.time() - t0:.0f} s', flush=True)
