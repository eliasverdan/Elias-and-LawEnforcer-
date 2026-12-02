"""Test FG item 4 (optional): numerical check of the record's S3-a statement in its U(1)-invariant form:
every SO(6,4)-invariant, U(1)-invariant real quartic on the 126 that is >= 0 everywhere is lambda Q2^2.
Construction: x in Lambda^5 R^(6,4) (real 252), omega = x - i J x (J = G-Hodge star, J^2 = -1), so omega is in the 126.
Invariants: full G-contractions of (omega, omega, conj omega, conj omega) with pattern (a, b, c) = numbers of index
pairs (12 = 34 = a, 13 = 24 = b, 14 = 23 = c), a + b + c = 5. Rank selection at random points (expected 4, the Weyl
count of fg_struct). Then LP: P = sum_k c_k I_k >= 0 at sampled points (random, null-cone, block-structured),
normalisation P(x_ref) = 1; minimise and maximise each coordinate of c / compare with Q2^2.
Usage: py -3.11 -u fg_lp.py [npts]"""
import sys, itertools, string, time, json
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import linprog

n = 10
g = np.array([1.0] * 6 + [-1.0] * 4)
subsets = list(itertools.combinations(range(n), 5)); idx = {I: k for k, I in enumerate(subsets)}
def psign(seq):
    s = 1; seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
    return s
J = np.zeros((252, 252))
for I in subsets:
    Ic = tuple(sorted(set(range(n)) - set(I)))
    J[idx[Ic], idx[I]] = psign(I + Ic) * np.prod(g[list(I)])
assert np.allclose(J @ J, -np.eye(252))
bcount = np.array([sum(1 for i in I if i >= 6) for I in subsets])
Gf = (-1.0) ** bcount
# dense antisymmetric tensor from coordinates
perms = list(itertools.permutations(range(5)))
psg = [psign(p) for p in perms]
def dense(v):
    T = np.zeros((n,) * 5, dtype=v.dtype)
    for k, I in enumerate(subsets):
        for p, s in zip(perms, psg):
            T[tuple(I[i] for i in p)] = s * v[k]
    return T
letters = string.ascii_letters
def pattern_spec(a, b, c):
    # slots of operand 1: a with 2, b with 3, c with 4; operand 2: a with 1, c with 3, b with 4; operand 3: b with 1,
    # c with 2, a with 4; operand 4: c with 1, b with 2, a with 3
    it = iter(letters)
    L12 = [next(it) for _ in range(a)]; L13 = [next(it) for _ in range(b)]; L14 = [next(it) for _ in range(c)]
    L23 = [next(it) for _ in range(c)]; L24 = [next(it) for _ in range(b)]; L34 = [next(it) for _ in range(a)]
    o1 = L12 + L13 + L14; o2 = L12 + L23 + L24; o3 = L13 + L23 + L34; o4 = L14 + L24 + L34
    # metric: one g per contracted pair, absorbed into operands: all 5 axes of operand 1 (pairs 12, 13, 14), the
    # axes of operand 2 paired with 3 and 4 (positions a..4), the axes of operand 3 paired with 4 (positions b+c..4)
    raise_ax = (tuple(range(5)), tuple(range(a, 5)), tuple(range(b + c, 5)), ())
    return ','.join([''.join(o1), ''.join(o2), ''.join(o3), ''.join(o4)]) + '->', raise_ax
def raised(T, axes):
    for ax in axes:
        shape = [1] * 5; shape[ax] = n
        T = T * g.reshape(shape)
    return T
PATS = [(a, b, c) for a in range(6) for b in range(6) for c in range(6) if a + b + c == 5 and b >= c and a < 5]
SPECS = {p: pattern_spec(*p) for p in PATS}
_paths = {}
def inv_vals(x, pats):
    w = x - 1j * (J @ x); W = dense(w); Wb = W.conj()
    out = []
    for p in pats:
        spec, rax = SPECS[p]
        ops = [raised(T, ax) for T, ax in zip((W, W, Wb, Wb), rax)]
        subs = spec.split('->')[0].split(',')
        # contract first the pair type with the largest multiplicity (two BLAS steps), then the two halves
        a, b, c = p
        pr = {'a': ((0, 1), (2, 3)), 'b': ((0, 2), (1, 3)), 'c': ((0, 3), (1, 2))}[max(('a', a), ('b', b), ('c', c), key=lambda z: z[1])[0]]
        halves = []
        for i, j in pr:
            si, sj = subs[i], subs[j]
            free = ''.join(ch for ch in si + sj if (si + sj).count(ch) == 1)
            halves.append((np.einsum(f'{si},{sj}->{free}', ops[i], ops[j], optimize=True), free))
        (A1, f1), (A2, f2) = halves
        A2 = np.einsum(f'{f2}->{f1}', A2)
        out.append(np.sum(A1 * A2))
    return np.array(out)

rng = np.random.default_rng(11)
t0 = time.time()
X0 = [rng.normal(size=252) for _ in range(16)]
V = np.array([inv_vals(x, PATS) for x in X0])
print(f'{len(PATS)} patterns; one point {(time.time() - t0) / 16:.2f} s; max |Im| relative {np.abs(V.imag).max() / np.abs(V).max():.1e}', flush=True)
Vr = V.real
q2 = np.array([x @ (Gf * x) for x in X0])
s = np.linalg.svd(Vr / np.linalg.norm(Vr, axis=0), compute_uv=False)
rank = int((s > 1e-9 * s[0]).sum())
print(f'rank of the {len(PATS)} pattern invariants at 16 points: {rank}; singular values {np.round(s / s[0], 12)}', flush=True)
import scipy.linalg as sla
_, _, piv = sla.qr(Vr / np.linalg.norm(Vr, axis=0), pivoting=True)
sel = [PATS[i] for i in sorted(piv[:rank])]
Vs = Vr[:, sorted(piv[:rank])]
cq, *_ = np.linalg.lstsq(Vs, q2**2, rcond=None)
print(f'selected {sel}; Q2^2 in span: residual {np.linalg.norm(Vs @ cq - q2**2) / np.linalg.norm(q2**2):.1e}; coefficients {cq}', flush=True)
# sample points
npts = int(sys.argv[1]) if len(sys.argv) > 1 else 400
pts = []
for k in range(npts):
    x = rng.normal(size=252)
    r = k % 4
    if r == 1:                                   # null cone: rescale the + and - parts
        p = x * (Gf > 0); m = x * (Gf < 0); x = p / np.linalg.norm(p) + m / np.linalg.norm(m)
    elif r == 2:                                 # sparse: few blocks
        mask = rng.random(252) < 0.05; x = x * mask
        if not mask.any(): x[rng.integers(252)] = 1
    elif r == 3:                                 # near cone, random weights of blocks
        p = x * (Gf > 0); m = x * (Gf < 0); t = rng.uniform(0.8, 1.25); x = p / np.linalg.norm(p) + t * m / np.linalg.norm(m)
    pts.append(x / np.linalg.norm(x))
A = np.array([inv_vals(x, sel).real for x in pts])
qq = np.array([(x @ (Gf * x))**2 for x in pts])
print(f'{npts} sample points in {time.time() - t0:.0f} s', flush=True)
xref = X0[0]; aref = inv_vals(xref, sel).real; qref = (xref @ (Gf * xref))**2
res = {}
for k in range(rank):
    for sgn in (1, -1):
        cobj = np.zeros(rank); cobj[k] = sgn
        lp = linprog(cobj, A_ub=-A, b_ub=np.zeros(len(pts)), A_eq=aref[None, :], b_eq=[1.0], bounds=[(None, None)] * rank, method='highs')
        res[(k, sgn)] = (lp.status, (sgn * lp.fun) if lp.status == 0 else None, lp.x.tolist() if lp.status == 0 else None)
cq_n = cq / qref
print(f'Q2^2 normalised coefficients: {cq_n}', flush=True)
spread = []
for (k, sgn), (st, val, xx) in res.items():
    print(f'  coordinate {k} {"max" if sgn == -1 else "min"}: status {st}, value {val}', flush=True)
    if st == 0: spread.append(abs(val - cq_n[k]) / (np.abs(cq_n).max()))
print(f'max deviation of the LP extremes from Q2^2 (relative): {max(spread) if spread else None}', flush=True)
json.dump(dict(patterns=[list(p) for p in PATS], rank=rank, selected=[list(p) for p in sel], q2sq_coeff=cq_n.tolist(),
               lp={f'{k},{s}': v for (k, s), v in res.items()}, npts=npts), open('fg_lp_output.json', 'w'), indent=1, default=str)
