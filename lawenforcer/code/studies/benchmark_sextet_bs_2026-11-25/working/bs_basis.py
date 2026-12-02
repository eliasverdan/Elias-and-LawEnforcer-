"""Test BS machinery: the extended quartic basis = the record's 191 (verbatim, same order) + every real PS-invariant
quartic involving the sextet X that is U(1)_X-neutral and sextet-number-neutral, of any PQ charge (W1's contraction
code, per-type pivoted QR, global rank). Validation: Racah-Speiser count (PQ weight dropped), gauge invariance, the
191 on the extended content vs the record basis on W1's content, parity closure of the span.
Usage: py -3.11 -B bs_basis.py  -> basis_bsx.pkl"""
import sys, time, pickle, hashlib, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import scipy.linalg as sla
from scipy.linalg import expm
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bs_model as bm
ff = bm.ff
import fields as w1f                     # W1 (read-only)
w1i = ff.w1i

t0 = time.time()
names = list(bm.NAMES)
# ---- 1. the exact count with the PQ weight dropped
PQ_saved = dict(ff.PQ)
for k in ff.PQ:
    ff.PQ[k] = 0
n_rlps = ff.count(['R', 'L', 'P', 'S']); n_all = ff.count(names)
for k, v in PQ_saved.items():
    ff.PQ[k] = v
print(f'Racah-Speiser (X-neutral, sextet-number-neutral, any PQ): RLPS {n_rlps}, RLPSX {n_all} -> sextet terms '
      f'{n_all - n_rlps}', flush=True)
# ---- 2. the content and the record basis
C = bm.ContentX(names)
CW = w1f.Content(with_sigma=True)
assert C.n == CW.n + 12
dt = np.abs(C.t[:, :CW.n, :CW.n] - CW.t).max()
print(f'generators: extended vs W1 on the first {CW.n} coordinates: max diff {dt:.1e}; X block decoupled from the '
      f'rest: {np.abs(C.t[:, :CW.n, CW.n:]).max():.1e}', flush=True)
rec = pickle.load(open(bm.BASIS_191, 'rb')); assert len(rec) == 191
rng = np.random.default_rng(1)
npts = 600
pts = [rng.normal(size=C.n) for _ in range(npts)]
stacks = {}
for f in names:
    T = np.array([C.tensor(p, f) for p in pts]); stacks[(f, False)] = T; stacks[(f, True)] = T.conj()


def vals(b):
    slots, spec, neps, part = b
    v = w1i.eval_pattern_batch(stacks, tuple(slots), spec, neps)
    return v.real if part == 're' else v.imag


# ---- 3. the sextet candidates
tl = [s for s in w1i.types_list(names) if any(f == 'X' for f, _ in s) and ff.xnum(s) == 0]
print(f'{len(tl)} X-neutral, sextet-number-neutral slot types with X', flush=True)
cand = []; Vt = {}; gmax = 0.0
for slots in tl:
    pats = w1i.patterns_for(slots)
    if not pats:
        continue
    V = np.array([w1i.eval_pattern_batch(stacks, tuple(slots), spec, neps) for spec, neps in pats])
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
    print(f'  type {"".join(f + ("~" if cj else "") for f, cj in slots):10s} PQ {ff.pq_charge(slots):+d}: '
          f'{len(pats):5d} patterns -> rank {rank}', flush=True)
nz = lambda V: V / np.linalg.norm(V, axis=1, keepdims=True)
Vc = nz(np.array([vals(b) for b in cand]))
q, r, piv = sla.qr(Vc.T, pivoting=True, mode='economic')
d = np.abs(np.diag(r)); grank = int((d > 1e-9 * d[0]).sum())
sext = [cand[i] for i in sorted(piv[:grank])]
print(f'sextet candidates {len(cand)}, global rank {grank}', flush=True)
basis = list(rec) + sext
Vall = nz(np.array([vals(b) for b in basis]))
sv = np.linalg.svd(Vall, compute_uv=False)
jr = int((sv > 1e-9 * sv[0]).sum())
print(f'total {len(basis)} (Racah-Speiser {n_all}) -> {"OK" if len(basis) == n_all else "MISMATCH"}; joint rank {jr}; '
      f'smallest singular value ratio {sv[-1] / sv[0]:.2e}', flush=True)
nq = sum(1 for b in sext if ff.pq_charge(b[0]) != 0)
print(f'sextet terms: {len(sext)}, of which PQ-charged {nq}; types '
      f'{sorted(set("".join(f + ("~" if cj else "") for f, cj in b[0]) for b in sext))}', flush=True)
# ---- 4. gauge invariance
B = bm.Basis(C, basis, ff.EPS)
worst = 0.0
for _ in range(2):
    phi = rng.normal(size=C.n); v0 = B.val(phi)
    for A in range(C.t.shape[0]):
        v1 = B.val(expm(0.3 * C.t[A]) @ phi)
        worst = max(worst, np.abs(v1 - v0).max() / (np.abs(v0).max() + 1e-300))
print(f'gauge invariance worst relative change {worst:.2e}', flush=True)
# ---- 5. the record's 191 on the extended content vs on W1's content
BW = bm.Basis(CW, rec, ff.EPS)
wd = 0.0
for _ in range(5):
    phi = rng.normal(size=C.n)
    a = B.val(phi)[:191]; b = BW.val(phi[:CW.n])
    wd = max(wd, np.abs(a - b).max() / np.abs(b).max())
print(f'191 terms: extended content (X set too) vs record basis on W1 content: max relative diff {wd:.2e}', flush=True)
# ---- 6. parity: the span is closed (lstsq residual of V(P phi) on V(phi)), on 2K points
K = len(basis); P2 = [rng.normal(size=C.n) for _ in range(2 * K + 20)]
V = np.array([B.val(p) for p in P2]); VP = np.array([B.val(C.parity(p)) for p in P2])
Pm, *_ = np.linalg.lstsq(V, VP, rcond=None)
pres = np.linalg.norm(V @ Pm - VP) / np.linalg.norm(VP)
print(f'parity closure residual {pres:.1e}; parity map is an involution: '
      f'{np.abs(C.parity(C.parity(P2[0])) - P2[0]).max():.1e}', flush=True)
fn = HERE / 'basis_bsx.pkl'
if fn.exists():
    sys.exit('basis_bsx.pkl exists; not overwritten')
pickle.dump(basis, open(fn, 'wb'))
print(f'saved {fn.name}, sha256 {hashlib.sha256(fn.read_bytes()).hexdigest()}; K = {K}; {time.time() - t0:.0f} s', flush=True)
