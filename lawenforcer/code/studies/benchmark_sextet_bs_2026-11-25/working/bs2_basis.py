"""Test BS, content BS2 (machinery): basis = the record's 191 + every real PS-invariant quartic involving Y or Z that is
U(1)_X-neutral (Y, Z charge 1), any PQ. Validation: Racah-Speiser count, gauge invariance, the 191 vs the record,
parity closure, full-block reconstruction, Yukawa gauge covariance.
Usage: py -3.11 -B bs2_basis.py -> basis_bs2.pkl"""
import sys, time, pickle, hashlib, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import scipy.linalg as sla
from scipy.linalg import expm
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bs2_model as b2
ff = b2.ff; w1i = b2.w1i
import fields as w1f

t0 = time.time()
names = list(b2.NAMES)
n_rlps = b2.count2(['R', 'L', 'P', 'S']); n_all = b2.count2(names)
print(f'Racah-Speiser (X-neutral, any PQ): RLPS {n_rlps}, RLPSYZ {n_all} -> sextet terms {n_all - n_rlps} '
      f'[{time.time() - t0:.0f} s]', flush=True)
C = b2.Content2(names); CW = w1f.Content(with_sigma=True)
print(f'generators vs W1 on the first {CW.n}: {np.abs(C.t[:, :CW.n, :CW.n] - CW.t).max():.1e}; n = {C.n}', flush=True)
rng = np.random.default_rng(2)
phi = rng.normal(size=C.n)
for side in ('R', 'L'):
    H8 = C.full(phi, side); ph2 = C.assemble_full(side, H8)
    print(f'full block {side}: symmetric {np.abs(H8 - H8.T).max():.1e}; reassembled {np.abs(C.full(ph2, side) - H8).max():.1e}',
          flush=True)
rec = pickle.load(open(b2.BASIS_191, 'rb'))
npts = 900
pts = [rng.normal(size=C.n) for _ in range(npts)]
stacks = {}
for f in names:
    T = np.array([C.tensor(p, f) for p in pts]); stacks[(f, False)] = T; stacks[(f, True)] = T.conj()


def vals(b):
    slots, spec, neps, part = b
    v = w1i.eval_pattern_batch(stacks, tuple(slots), spec, neps)
    return v.real if part == 're' else v.imag


tl = [s for s in w1i.types_list(names) if any(f in ('Y', 'Z') for f, _ in s)]
print(f'{len(tl)} X-neutral slot types with Y or Z', flush=True)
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
nz = lambda V: V / np.linalg.norm(V, axis=1, keepdims=True)
Vc = nz(np.array([vals(b) for b in cand]))
q, r, piv = sla.qr(Vc.T, pivoting=True, mode='economic')
d = np.abs(np.diag(r)); grank = int((d > 1e-9 * d[0]).sum())
sext = [cand[i] for i in sorted(piv[:grank])]
print(f'sextet candidates {len(cand)}, global rank {grank}', flush=True)
basis = list(rec) + sext
Vall = nz(np.array([vals(b) for b in basis]))
sv = np.linalg.svd(Vall, compute_uv=False); jr = int((sv > 1e-9 * sv[0]).sum())
print(f'total {len(basis)} (Racah-Speiser {n_all}) -> {"OK" if len(basis) == n_all else "MISMATCH"}; joint rank {jr}; '
      f'smallest sv ratio {sv[-1] / sv[0]:.2e}', flush=True)
nq = sum(1 for b in sext if b2.pq_charge(b[0]) != 0)
lin = sum(1 for b in sext if sum(1 for f, _ in b[0] if f in ('Y', 'Z')) == 1)
print(f'sextet terms {len(sext)}: PQ-charged {nq}; linear in the sextets {lin}', flush=True)
B = b2.Basis(C, basis, ff.EPS)
worst = 0.0
for _ in range(2):
    ph = rng.normal(size=C.n); v0 = B.val(ph)
    for A in range(C.t.shape[0]):
        worst = max(worst, np.abs(B.val(expm(0.3 * C.t[A]) @ ph) - v0).max() / np.abs(v0).max())
print(f'gauge invariance {worst:.2e}', flush=True)
BW = b2.Basis(CW, rec, ff.EPS); ph = rng.normal(size=C.n)
print(f'191 vs record: {np.abs(B.val(ph)[:191] - BW.val(ph[:CW.n])).max() / np.abs(BW.val(ph[:CW.n])).max():.1e}', flush=True)
K = len(basis); P2 = [rng.normal(size=C.n) for _ in range(2 * K + 20)]
V = np.array([B.val(p) for p in P2]); VP = np.array([B.val(C.parity(p)) for p in P2])
Pm, *_ = np.linalg.lstsq(V, VP, rcond=None)
print(f'parity closure {np.linalg.norm(V @ Pm - VP) / np.linalg.norm(VP):.1e}', flush=True)
# Yukawa gauge covariance of M_f with the full blocks
M = None
import types
fgens = []
I2 = np.eye(2); I4 = np.eye(4)
for T in ff.SU4:
    G = np.zeros((16, 16), complex); G[:8, :8] = np.kron(T, I2); G[8:, 8:] = -np.kron(T.conj(), I2); fgens.append(G)
for T in ff.SU2:
    G = np.zeros((16, 16), complex); G[:8, :8] = np.kron(I4, T); fgens.append(G)
for T in ff.SU2:
    G = np.zeros((16, 16), complex); G[8:, 8:] = -np.kron(I4, T.conj()); fgens.append(G)


def Mf(p):
    Mm = np.zeros((16, 16), complex); Mm[:8, :8] = C.full(p, 'L').conj(); Mm[8:, 8:] = C.full(p, 'R'); return Mm


w = 0.0; M0 = Mf(phi)
for A in range(21):
    dM = Mf(C.t[A] @ phi); r_ = dM + (1j * fgens[A]).T @ M0 + M0 @ (1j * fgens[A]); w = max(w, np.abs(r_).max())
print(f'M_f (full block) gauge covariance residual {w / np.abs(M0).max():.1e}', flush=True)
fn = HERE / 'basis_bs2.pkl'
if fn.exists():
    sys.exit('exists')
pickle.dump(basis, open(fn, 'wb'))
print(f'saved {fn.name} sha256 {hashlib.sha256(fn.read_bytes()).hexdigest()}; K = {K}; {time.time() - t0:.0f} s', flush=True)
