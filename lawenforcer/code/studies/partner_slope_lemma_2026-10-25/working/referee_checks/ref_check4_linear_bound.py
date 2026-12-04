"""Referee check 4: on the linear arena, the 42 real directions dH supported on colour indices {0,1,2} x isospin
(rows/cols 0..5) never touch the condensate index (3,0) in either sector, because P6 only permutes colour (and isospin)
indices within the pair. So their Hessian is 2[g'(0)|dH|^2 + t yB^2 g'(0)|dH - c P6 dH|^2] (full trace), negative
definite whenever g'(0) < 0, i.e. f2 > 0. Check numerically at E's point that the restricted Hessian is negative
definite and that P6 maps that subspace into itself.
"""
import pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / 'ref_check1.py').read_text(encoding='utf-8')
exec(src.split("# ---------------- 0. fidelity")[0])

o = []
sub = []
for i in range(6):
    for j in range(i, 6):
        for ph in (1, 1j):
            E = np.zeros((8, 8), complex); E[i, j] = ph; E[j, i] = ph; sub.append(E)
SUB = np.array(sub)
leak = max(np.max(abs(p6(E)[6:, :])) + np.max(abs(p6(E)[:, 6:])) for E in sub)
o.append('dim subspace %d; P6 leakage out of rows/cols 0..5: %.1e' % (len(sub), leak))
g = Cut((0.118, -0.971, 3.975, -1.238)); t, yB, c = 1.0, 1.5, 3.0; r = 1.1401745646
E0 = np.zeros((8, 8), complex); E0[6, 6] = 1
def V(v):
    H = np.tensordot(v, SUB, 1) + r*r*E0
    val = np.sum(g.g(np.clip(np.linalg.eigvalsh(H @ H.conj().T), 0, None)))
    MB = yB*(H - c*p6(H)); val += t*np.sum(g.g(np.clip(np.linalg.eigvalsh(MB @ MB.conj().T), 0, None)))
    return val
Hm = hessR(V, np.zeros(len(sub)), 2e-3)
G = 2*np.array([[np.real(np.vdot(a, b)) for b in sub] for a in sub])
lam = geneig(Hm, G)
o.append('restricted Hessian (half-mode V) generalized eigenvalues: max %.5f, min %.5f; all negative: %s' % (lam.max(), lam.min(), bool(lam.max() < 0)))
o.append('distinct: %s' % np.unique(np.round(lam, 4)))
o.append("bound: these are g'(0)[1 + t yB^2 s] with s in spec of (1-cP6)^dag(1-cP6) on the subspace; g'(0) = %.4f" % g.gp(0))
print('\n'.join(o)); (HERE / 'ref_check4_linear_bound.out.txt').write_text('\n'.join(o) + '\n', encoding='utf-8')
