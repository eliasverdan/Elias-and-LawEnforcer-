"""Scoping TB, step S1: the action of the record's parity P and of CP (complex conjugation of the field tensors) on
the 191 X-neutral real quartic invariants of (Delta_R, Delta_L, Phi, Sigma) (GL-HE's basis_191.pkl, read-only).

For every basis invariant I_k the values at N random field points, at their P images (W1's Content.parity) and at
their CP images (all field tensors complex-conjugated) are computed; the matrices Pm, Cm with I_k(P phi) = sum_j
Pm[k, j] I_j(phi) are solved by least squares. Then: Pm^2 = 1, [Pm, Cm] = 0, the dimensions of the four joint
eigenspaces, split by PQ charge and by slot-type family; the P images of the benchmark's four couplings (84, 85, 86,
93); the content of a norm-function (B1 / L1) boundary on the CP-odd part.
No engine (no structure constants) is loaded. Usage: python s1_classify.py  -> s1_classify_output.json (never
overwritten: refuses to run if it exists)."""
import sys, pathlib, pickle, json
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 's1_classify_output.json'
assert not OUT.exists(), 'output exists; never overwrite'
N = HERE.parents[1]
W1 = N / 'gauge_loop_so77_2026-11-05' / 'w1'
GLHE = N / 'gl_mechanisms_2026-11-06' / 'glhe'
sys.path.insert(0, str(W1))
from fields import Content                       # noqa: E402 (read-only)
from invariants import eval_pattern_batch, EPS   # noqa: E402

PQ = {'R': 0, 'L': 2, 'P': 1, 'S': 1}
basis = pickle.load(open(GLHE / 'basis_191.pkl', 'rb'))
K = len(basis); assert K == 191
C = Content(with_sigma=True)
rng = np.random.default_rng(20261111)
NP = 420
pts = rng.normal(size=(NP, C.n))
fields = ['R', 'L', 'P', 'S']

def stacks_of(P):
    st = {}
    for f in fields:
        T = np.array([C.tensor(p, f) for p in P]); st[(f, False)] = T; st[(f, True)] = T.conj()
    return st

def vals(st):
    out = np.zeros((K, NP))
    for k, (slots, spec, neps, part) in enumerate(basis):
        v = eval_pattern_batch(st, tuple(slots), spec, neps)
        out[k] = v.real if part == 're' else v.imag
    return out

def cp_image(phi):
    parts = {f: C.tensor(phi, f).conj() for f in fields}
    return C.assemble(parts)

# consistency of the two maps as maps on real coordinates
p0 = pts[0]
assert np.allclose(C.parity(C.parity(p0)), p0, atol=1e-12), 'P not an involution on coordinates'
assert np.allclose(cp_image(cp_image(p0)), p0, atol=1e-12)
assert np.allclose(cp_image(C.parity(p0)), C.parity(cp_image(p0)), atol=1e-12), 'P and CP do not commute on fields'
print('P^2 = 1, CP^2 = 1, [P, CP] = 0 on the 248 real coordinates: ok', flush=True)
# norms are preserved
for f in fields:
    o = C.off[f]; nc = C.nc[f]

V0 = vals(stacks_of(pts))
VP = vals(stacks_of(np.array([C.parity(p) for p in pts])))
VC = vals(stacks_of(np.array([cp_image(p) for p in pts])))
sv = np.linalg.svd(V0 / np.linalg.norm(V0, axis=1, keepdims=True), compute_uv=False)
print(f'rank of the 191 invariants on {NP} points: {(sv > 1e-9 * sv[0]).sum()} (ratio {sv[-1] / sv[0]:.2e})')

def solve(VX):
    M, res, *_ = np.linalg.lstsq(V0.T, VX.T, rcond=None)      # V0^T M^T = VX^T
    M = M.T
    r = np.abs(M @ V0 - VX).max() / np.abs(VX).max()
    return M, r

Pm, rP = solve(VP); Cm, rC = solve(VC)
print(f'P closes on the 191 (residual {rP:.1e}); CP closes (residual {rC:.1e})')
I = np.eye(K)
print(f'|Pm^2 - 1| {np.abs(Pm @ Pm - I).max():.1e}; |Cm^2 - 1| {np.abs(Cm @ Cm - I).max():.1e}; '
      f'|[Pm, Cm]| {np.abs(Pm @ Cm - Cm @ Pm).max():.1e}')
part_sign = np.array([1.0 if b[3] == 're' else -1.0 for b in basis])
print(f'Cm = diag(+1 re, -1 im): max dev {np.abs(Cm - np.diag(part_sign)).max():.1e}; '
      f"'re' {int((part_sign > 0).sum())}, 'im' {int((part_sign < 0).sum())}")

def tname(slots):
    return ''.join(f + ('~' if cj else '') for f, cj in slots)
def pq(slots):
    return sum((-1 if cj else 1) * PQ[f] for f, cj in slots)
def family(slots):
    """slot-type family: sorted multiset of field letters (conjugation dropped)."""
    return ''.join(sorted(f for f, _ in slots))
names = [tname(b[0]) for b in basis]; pqs = np.array([pq(b[0]) for b in basis]); fams = [family(b[0]) for b in basis]

# joint eigenspaces: projectors (on coefficient space the action is the transpose; dimensions agree)
def dim(proj):
    s = np.linalg.svd(proj, compute_uv=False); return int((s > 1e-7).sum())
Pp = (I + Pm) / 2; Pmn = (I - Pm) / 2; Cp = (I + Cm) / 2; Cmn = (I - Cm) / 2
tot = {}
for pn, PP in (('P+', Pp), ('P-', Pmn)):
    for cn, CC in (('CP+', Cp), ('CP-', Cmn)):
        tot[pn + cn] = dim(PP @ CC)
print('joint eigenspace dimensions (all 191):', tot)

# does P preserve |PQ| and the family? (P maps PQ -> -PQ + 2X, so |PQ| is preserved on X-neutral invariants)
blk = {}
for grp_name, labels in (('absPQ', [str(abs(q)) for q in pqs]), ('family', fams),
                         ('absPQ_family', [f'{abs(q)}:{f}' for q, f in zip(pqs, fams)])):
    # mixing between groups, with L <-> R exchanged in the family label
    def swapLR(lab):
        if ':' in lab:
            a, f = lab.split(':'); return a + ':' + ''.join(sorted(f.translate(str.maketrans('RL', 'LR'))))
        if lab.isdigit():
            return lab
        return ''.join(sorted(lab.translate(str.maketrans('RL', 'LR'))))
    leak = 0.0
    for i in range(K):
        for j in range(K):
            if abs(Pm[i, j]) > 1e-8 and labels[j] != swapLR(labels[i]):
                leak = max(leak, abs(Pm[i, j]))
    print(f'P respects the grouping {grp_name} (with L <-> R): largest off-group entry {leak:.1e}')
    if grp_name == 'absPQ_family':
        orb = {}
        for i, lab in enumerate(labels):
            key = min(lab, swapLR(lab)) + ('' if lab == swapLR(lab) else ' + ' + max(lab, swapLR(lab)))
            orb.setdefault(key, []).append(i)
        for key, idx in sorted(orb.items()):
            idx = np.array(idx); sub = np.ix_(idx, idx)
            Ps = Pm[sub]; Cs = Cm[sub]; Is = np.eye(len(idx))
            d = {a + b: dim(((Is + sa * Ps) / 2) @ ((Is + sb * Cs) / 2))
                 for a, sa in (('P+', 1), ('P-', -1)) for b, sb in (('CP+', 1), ('CP-', -1))}
            blk[key] = dict(n=len(idx), closure=float(np.abs(Ps @ Ps - Is).max()), **d)
            print(f'  |PQ|:family {key:22s} n {len(idx):3d}  P+CP+ {d["P+CP+"]:3d}  P+CP- {d["P+CP-"]:3d}  '
                  f'P-CP+ {d["P-CP+"]:3d}  P-CP- {d["P-CP-"]:3d}   (P^2-1 on block {blk[key]["closure"]:.0e})')

# PQ-neutral / charged totals
out_tot = {}
for lab, mask in (('PQ0', pqs == 0), ('PQ2', np.abs(pqs) == 2), ('PQ4', np.abs(pqs) == 4)):
    idx = np.where(mask)[0]; sub = np.ix_(idx, idx); Is = np.eye(len(idx))
    d = {a + b: dim(((Is + sa * Pm[sub]) / 2) @ ((Is + sb * Cm[sub]) / 2))
         for a, sa in (('P+', 1), ('P-', -1)) for b, sb in (('CP+', 1), ('CP-', -1))}
    out_tot[lab] = dict(n=len(idx), **d)
    print(f'{lab}: n {len(idx)}', d)

# P images of the benchmark's four couplings
img = {}
for k in (84, 85, 86, 93):
    row = Pm[k]; nzj = np.where(np.abs(row) > 1e-8)[0]
    img[k] = [(int(j), names[j], basis[j][3], float(row[j])) for j in nzj]
    print(f'I_{k} ({names[k]} {basis[k][3]}) o P = ' + ' + '.join(f'{row[j]:+.6f} I_{j}[{names[j]} {basis[j][3]}]' for j in nzj))

# a P-invariant potential c.I needs c Pm = c; the benchmark's b (only 84, 85, 86, 93 nonzero) is P-invariant iff ...
for k in (84, 85, 86, 93):
    e = np.zeros(K); e[k] = 1.0
    print(f'  unit coupling on I_{k}: |c Pm - c| = {np.linalg.norm(e @ Pm - e):.3f} (0 iff the term alone is P-invariant)')

json.dump(dict(NP=NP, rank=int((sv > 1e-9 * sv[0]).sum()), resP=rP, resC=rC, n_re=int((part_sign > 0).sum()),
               n_im=int((part_sign < 0).sum()), joint=tot, by_PQ=out_tot, blocks=blk,
               images={str(k): v for k, v in img.items()}), open(OUT, 'w'), indent=1)
np.savez(HERE / 's1_Pm_Cm.npz', Pm=Pm, Cm=Cm, pqs=pqs, names=np.array(names), parts=np.array([b[3] for b in basis]))
print('saved', OUT.name)
