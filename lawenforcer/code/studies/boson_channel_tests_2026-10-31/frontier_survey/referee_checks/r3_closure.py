"""Referee check 3 (31 Oct 2026): Lie closures and bracket spans with OWN generators/projectors (ref_model).
Real Lie algebra u(16) realised on Herm(16) with bracket i[X, Y].
Output: r3_closure_output.txt
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ref_model as R

OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)

def chbasis(k):
    w, U = np.linalg.eigh(R.PROJ[k])
    return U[:, w > 0.5].T          # rows: orthonormal 256-vectors

def br(u, v):
    X, Y = R.unvec(u), R.unvec(v)
    return R.vec(1j*(X @ Y - Y @ X))

def orth_add(B, cand, tol=1e-9):
    """B: (k,256) orthonormal rows; add the components of cand orthogonal to B."""
    new = []
    for v in cand:
        if B.shape[0]:
            v = v - B.T @ (B @ v)
        for w in new:
            v = v - w*(w @ v)
        n = np.linalg.norm(v)
        if n > tol:
            v = v/n
            if B.shape[0]: v = v - B.T @ (B @ v)
            for w in new: v = v - w*(w @ v)
            v = v/np.linalg.norm(v); new.append(v)
    return (np.vstack([B] + [np.array(new)]) if new else B), len(new)

def closure(gens):
    B, _ = orth_add(np.zeros((0, 256)), gens)
    frontier = B.copy()
    while True:
        cand = [br(g, f) for g in gens for f in frontier]
        B2, nnew = orth_add(B, cand)
        if nnew == 0:
            return B
        frontier = B2[B.shape[0]:]; B = B2

def content(B):
    """per channel: (dim of projection of span onto channel, dim of intersection span cap channel)."""
    out = {}
    for k in R.CH:
        E = chbasis(k)
        s = np.linalg.svd(E @ B.T, compute_uv=False)
        out[k] = (int(np.sum(s > 1e-8)), int(np.sum(s > 1 - 1e-8)), E.shape[0])
    return out

psv = np.array([R.vec(g) for g in R.PS])
B_ps, _ = orth_add(np.zeros((0, 256)), psv)
pr('R3 REFEREE: Lie closures (own generators on C^16 = (4,2,1)+(4bar,1,2), own Casimir projectors)')
pr('  dim ps =', B_ps.shape[0], ' content (proj dim, intersection dim, channel dim):', content(B_ps))

for ch in ('X10', 'R153', 'X6', 'L153', 'R15', 'R3'):
    gens = list(psv) + list(chbasis(ch))
    B = closure(gens)
    pr(f'  closure(ps + {ch}): dim {B.shape[0]}; content', content(B))

# is closure(ps + R153) = su(4)_L (+) su(2)_L (+) su(8)_R ?
su8R = [R.vec(R.blk(R.Z8, T)) for T in R.su_gens(8)]
su4L = [R.vec(R.blk(np.kron(T, R.I2), R.Z8)) for T in R.T4]
su2L = [R.vec(R.blk(np.kron(R.I4, t), R.Z8)) for t in R.T2]
B_target, _ = orth_add(np.zeros((0, 256)), su8R + su4L + su2L)
B_cl = closure(list(psv) + list(chbasis('R153')))
s = np.linalg.svd(B_target @ B_cl.T, compute_uv=False)
pr(f'  su(4)_L+su(2)_L+su(8)_R: dim {B_target.shape[0]}; principal cosines with closure(ps+R153): min {s.min():.12f}, '
   f'count {len(s)}')

# bracket span i[X, Y], X, Y in (10,2,2)
E10 = chbasis('X10')
cand = [br(E10[i], E10[j]) for i in range(len(E10)) for j in range(i + 1, len(E10))]
Bb, _ = orth_add(np.zeros((0, 256)), cand)
pr(f'  span i[X,Y], X,Y in (10,2,2): dim {Bb.shape[0]}; content', content(Bb))
# which combination of the two (15,1,1)s?
EL, ER = chbasis('L15'), chbasis('R15')
PLR = np.vstack([EL, ER])
sub = Bb @ PLR.T          # components on L15 (+) R15
U, sv, Vt = np.linalg.svd(sub, full_matrices=False)
k = int(np.sum(sv > 1e-8))
V = Vt[:k]                # basis of the projection inside L15 (+) R15 coordinates (30-dim)
# test against diagonal ps-type combination: the su(4) generators of ps lie in L15 (+) R15
ps15 = np.array([R.vec(g) for g in R.G_SU4]) @ PLR.T
ps15 = ps15/np.linalg.norm(ps15, axis=1, keepdims=True)
ov = np.linalg.svd(V @ ps15.T, compute_uv=False)
pr(f'  (15,1,1)-part of the bracket span: dim {k}; principal cosines with the ps su(4) direction (L15+R15 diag): '
   f'min {ov.min():.6f} max {ov.max():.6f}')
# compare with anti-diagonal (L15 - R15) direction built from the same generators
anti = np.array([R.vec(R.blk(np.kron(T, R.I2), np.kron(T.conj(), R.I2))) for T in R.T4]) @ PLR.T
anti = anti/np.linalg.norm(anti, axis=1, keepdims=True)
ov2 = np.linalg.svd(V @ anti.T, compute_uv=False)
pr(f'  principal cosines with the anti-diagonal (L15 - R15) direction: min {ov2.min():.6f} max {ov2.max():.6f}')

# so(10) control: PS-invariant real forms of (6,2,2) via the commutant of the PS action on X6
E6 = chbasis('X6')       # 48 x 256
A = [E6 @ R.superop(lambda X, g=g: 1j*(g @ X - X @ g)) @ E6.T for g in R.PS]   # 48x48 real matrices
# commutant: solve sum_g ||A_g C - C A_g||^2 = 0
n = 48
Kmat = np.vstack([np.kron(Ag, np.eye(n)) - np.kron(np.eye(n), Ag.T) for Ag in A])
w, Vv = np.linalg.eigh(Kmat.T @ Kmat)
comm = [Vv[:, i].reshape(n, n) for i in range(len(w)) if w[i] < 1e-9]
pr(f'  commutant of PS on the 48-dim X6 space: dim {len(comm)} (two copies of a real-type irrep -> 4 expected)')
# a symmetric element of the commutant with distinct eigenvalues gives a PS-invariant 24-dim real form
rs = np.random.default_rng(1)
Cs = sum(rs.standard_normal()*c for c in comm); Cs = (Cs + Cs.T)/2
ev, U = np.linalg.eigh(Cs)
pr('   eigenvalue multiplicities of a generic symmetric commutant element:', np.round(ev[[0, 23, 24, 47]], 6).tolist())
for half in (U[:, :24], U[:, 24:]):
    Vreal = half.T @ E6          # 24 x 256
    B = closure(list(psv) + list(Vreal))
    pr(f'  closure(ps + one PS-invariant real form of (6,2,2)): dim {B.shape[0]}; content', content(B))

with open(os.path.join(HERE, 'r3_closure_output.txt'), 'w', newline='\n') as fh:
    fh.write('\n'.join(OUT) + '\n')
