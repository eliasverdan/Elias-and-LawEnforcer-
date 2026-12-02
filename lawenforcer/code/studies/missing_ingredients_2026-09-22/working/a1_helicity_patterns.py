"""A1: all L_z-invariant compatible complex structures commuting with R, with their orientation classes
(Pfaffian signs per block) and tr_C(L_z). Question: which ones make the frame rotation L_z an element of the
SM = s(u(3)+u(2)) (so that the pure spinor, hence the nu_R vacuum line, is invariant under rotations about the axis)?"""
import numpy as np, itertools, io, contextlib
src = open('a1_frame_chain.py', encoding='utf-8').read().split("results = {}")[0]
with contextlib.redirect_stdout(io.StringIO()):
    exec(src)
def pf(A):
    A = np.array(A, float); n = A.shape[0]
    if n == 0: return 1.0
    tot = 0.0
    for j in range(1, n):
        if abs(A[0, j]) < 1e-14: continue
        idx = [k for k in range(n) if k not in (0, j)]
        tot += (-1) ** (j + 1) * A[0, j] * pf(A[np.ix_(idx, idx)])
    return tot
base = Jframe(1, 1)   # positive helicity on every nonzero plane, zero-plane signs +1
planes = {'hel2(V+)': [0, 1], 'hel1(V+)': [2, 3], 'zero(V+)': [4, 5], 'hel1(V-)': [6, 7], 'zero(V-)': [8, 9]}
hel = {'hel2(V+)': 2, 'hel1(V+)': 1, 'zero(V+)': 0, 'hel1(V-)': 1, 'zero(V-)': 0}
rows = []
for signs in itertools.product((1, -1), repeat=5):
    J = base.copy()
    for s, (nm, ix) in zip(signs, planes.items()):
        J[np.ix_(ix, ix)] *= s
    assert np.abs(J @ J + np.eye(10)).max() < 1e-12 and np.abs(J.T @ Gd @ J - Gd).max() < 1e-12
    assert np.abs(comm(J, Lz)).max() < 1e-12 and np.abs(comm(J, R)).max() < 1e-12
    trL = (0.5 * (np.trace(Lz) - 1j * np.trace(J @ Lz))).imag
    rows.append((signs, round(pf(J[:6, :6])), round(pf(J[6:, 6:])), round(trL)))
print('signs on (hel2+, hel1+, zero+, hel1-, zero-) | Pf(J+) Pf(J-) | tr_C(L_z)/i')
for r in rows:
    print(r)
print('\nper orientation class (Pf+,Pf-): which sign patterns give tr_C(L_z) = 0 (frame rotation inside the SM)?')
for cls in itertools.product((1, -1), repeat=2):
    z = [r[0] for r in rows if (r[1], r[2]) == cls and r[3] == 0]
    ph = [r[0] for r in rows if (r[1], r[2]) == cls and r[0][0] == r[0][1] == r[0][3] == 1]
    print(f'  class {cls}: tr=0 patterns {z};  positive-helicity pattern {ph} with tr_C(L_z)/i = {[r[3] for r in rows if r[0] in ph]}')
# decomposition of L_z for a tr=0 pattern: complex eigenvalues on C^3 (V+) and C^2 (V-)
J = base.copy()
for s, (nm, ix) in zip((1, -1, 1, -1, 1), planes.items()):
    J[np.ix_(ix, ix)] *= s
for blk, nm in ((slice(0, 6), 'V+ = C^3'), (slice(6, 10), 'V- = C^2')):
    M, Jb = Lz[blk, blk], J[blk, blk]
    # complex eigenvalues of M on (V,J): eigenvalues of M restricted to +i eigenspace of J
    w, v = np.linalg.eig(Jb); P = v[:, np.isclose(w, 1j)]
    Mc = np.linalg.lstsq(P, M @ P, rcond=None)[0]
    print(f'  L_z as complex operator on {nm} (pattern (+,-,+,-,+)): eigenvalues/i =', np.round(np.sort(np.linalg.eigvals(Mc).imag), 6))
