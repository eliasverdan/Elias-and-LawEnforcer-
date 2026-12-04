"""ref_partA_check.py -- re-run of ref_orbits_more Part A's passing placements (and the misaligned ones) with the
real closure that drops near-zero generators, printing the generator-norm spectrum (own code).
Usage (from referee_s2/): python ref_partA_check.py > ref_partA_check_run1_output.txt
"""
import sys, time
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R

say = lambda *a: print(*a, flush=True)
say('ref_partA_check started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
n = R.N1
rng = np.random.default_rng(4242)          # the same stream as ref_orbits_more, to rebuild the same random cases
c4 = np.eye(4); e2 = np.eye(2)
kronH = lambda cs, ws: np.kron(cs, ws).astype(complex)
outer = lambda v: np.outer(v, v)
crand = lambda shape: rng.normal(size=shape) + 1j * rng.normal(size=shape)
L3 = outer(c4[3])
w = np.array([np.cos(np.pi / 7), np.exp(0.3j) * np.sin(np.pi / 7)])
cases = [('D5 SU(2)_R-rotated', kronH(L3, outer(w))), ('D5 on e_R e_R', kronH(L3, outer(e2[1]))),
         ('D5 colour-mixed 0.3', kronH(outer(np.cos(0.3) * c4[3] + np.sin(0.3) * c4[2]), outer(e2[0]))),
         ('D5 on u_R u_R', kronH(outer(c4[0]), outer(e2[0]))),
         ('CB sigma_1', kronH(L3, np.array([[0, 1], [1, 0]])))]
# rebuild the random aligned rotation exactly as ref_orbits_more did (same rng draws in the same order)
hr = crand((2, 2)); v = crand(8); v, u = crand(8), crand(8); X = crand((8, 8))
U3 = np.linalg.qr(crand((3, 3)))[0]
Uc = np.eye(4, dtype=complex); Uc[:3, :3] = U3; Uc[3, 3] = np.exp(0.4j)
W2 = np.linalg.qr(crand((2, 2)))[0]
G = np.kron(Uc, W2)
cases.append(('D5 under SU(3) x U(1) x U(2)_R', G @ kronH(L3, outer(e2[0])) @ G.T))
U4 = np.linalg.qr(crand((4, 4)))[0]
G2 = np.kron(U4, W2)
cases.append(('D5 under random U(4) x U(2)_R', G2 @ kronH(L3, outer(e2[0])) @ G2.T))
DR = [R.ysm_draw_s2(0), R.ysm_draw_ref(0), R.ysm_draw_ref(1)]
for lab, H in cases:
    H = (H + H.T) / 2
    A = R.commutant_in_A(R.majorana_L(H / np.linalg.norm(H)), R.A_PS)
    res = []
    for yk in DR:
        D = R.D_full(H, 0.7, yk)
        h = R.hodge_ref(D, A)
        nr = np.array(sorted(np.linalg.norm(g) for g in h['gens']))
        nr = nr / nr[-1]
        mid = int(np.sum((nr > 1e-14) & (nr < 1e-6)))
        Qr, inf = R.real_closure_in(h['Q'], h['gens'], n, drop_rel=1e-8)
        res.append('(%d,%d|%d) C:%s R:%s mid-norm gens %d, outside Cl %.1e, gaps %.1e/%.1e' % (
            h['dimClp'], h['dimCl'], Qr.shape[0], 'Y' if h['holds'] else 'n',
            'Y' if (h['holds'] and Qr.shape[0] == 2 * h['dimCl']) else 'n', mid, inf['gens_outside_Cl'],
            inf['acc_min'], inf['rej_max']))
    say('  %-34s dim A_EQ %2d : %s' % (lab, len(A), ' ; '.join(res)))
say('done (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
