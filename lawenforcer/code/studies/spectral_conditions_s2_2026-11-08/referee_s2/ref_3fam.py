"""ref_3fam.py -- the post-hoc real variant of V-EQ for three families (not run by S2): D5 and CB, one draw each of
generic complex 3x3 Pati-Salam Yukawas (referee seed), W1 pattern H for the Majorana family matrix (it drops out of
V-EQ), f = 0.7. Complex Hodge by the centre method; real algebra by closure. Own code.
Usage (from referee_s2/): python ref_3fam.py > ref_3fam_run1_output.txt
"""
import sys, time
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R

T0 = time.time()
say = lambda *a: print(*a, flush=True)
say('ref_3fam started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
n = R.N3
rng = np.random.default_rng(31415)
cg = lambda: rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
p1u, p15u, p1d, p15d = cg(), cg(), cg(), cg()
Ys = (p1u + p15u, p1u - 3 * p15u, p1d + p15d, p1d - 3 * p15d)
F = np.diag([0.01, 0.1, 1.0]).astype(complex)
O = R.orbits14()
P_la3 = np.kron(R.P_lep_anti, np.eye(3))
for name in ('D5', 'CB'):
    t1 = time.time()
    H = O[name]
    A1 = R.commutant_in_A(R.majorana_L(H / np.linalg.norm(H)), R.A_PS)
    A3 = [np.kron(a, np.eye(3)) for a in A1]
    D = R.D_full3(H, 0.7, F, Ys)
    dA = [D @ a - a @ D for a in A3]
    gens = A3 + dA + [x.conj().T for x in dA]
    comm = max(np.linalg.norm((D - R.dirac_E3(*Ys)) @ a - a @ (D - R.dirac_E3(*Ys))) for a in A3)
    Q, gi = R.complex_closure(gens, n)
    dimC, dimCp, comps, ok = R.structure_from_centre(Q, n, np.random.default_rng(7))
    sg = max(np.linalg.norm(g) for g in gens)
    bp = max(np.linalg.norm(g @ R.opp_f(h, R.Jc3) - R.opp_f(h, R.Jc3) @ g) for g in gens for h in gens) / sg ** 2
    say('  %-3s dim A_EQ %d ; |[D_M (x) F, a]| max %.1e ; dim Cl %d, dim Cl\' %d (from the centre; ok %s; comps %s) ; '
        '(b\') residual %.1e ; complex (a): %s ; closure gaps %s (%.0f s)' % (name, len(A1), comm, dimC, dimCp, ok,
                                                                          comps, bp, (bp < 1e-9 and dimC == dimCp and ok),
                                                                          gi, time.time() - t1))
    t1 = time.time()
    Qr, inf = R.real_closure_in(Q, gens, n)
    say('      dim_R Cl_R = %d (2 dim_C Cl = %d) -> real (a): %s ; dist(i P_lep_anti (x) 1_3, Cl_R) = %.1e ; '
        'dist(i 1, Cl_R) = %.1e ; real-closure gaps %s (%.0f s)' % (Qr.shape[0], 2 * dimC,
                                                                   (bp < 1e-9 and dimC == dimCp and ok and Qr.shape[0] == 2 * dimC),
                                                                   R.dist_in_coords(1j * P_la3, Q, Qr),
                                                                   R.dist_in_coords(1j * np.eye(n), Q, Qr), inf,
                                                                   time.time() - t1))
say('\ndone %.0f s ; finished (UTC) %s' % (time.time() - T0, time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
