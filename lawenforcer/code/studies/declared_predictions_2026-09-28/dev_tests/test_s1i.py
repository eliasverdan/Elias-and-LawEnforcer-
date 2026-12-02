"""Dev unit test (not a DIP run): S1(i) span machinery of dip_common in the abstract CC basis (N_f = 3 main data, the
controls inside (i), the K13(a) family rephasing).  Writes nothing outside this folder."""
import sys, pathlib, time, math
SCRIPTS = pathlib.Path(__file__).resolve().parents[3] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
g3 = C.make_geometry('abstract', 3, log=print)
res = C.s1i_main(g3, kinds=('P', 'noP'), log=print)
for kind in ('P', 'noP'):
    r = res[kind]
    D = r['datum']['D']
    Q2 = r['V2']['Q']
    print('(%s) singular values around the V1 cut: %s ; V2 cut: %s' % (kind, r['V1']['sv'][max(0, r['V1']['rank'] - 2):r['V1']['rank'] + 2],
                                                                     r['V2']['sv'][max(0, r['V2']['rank'] - 2):r['V2']['rank'] + 2]))
    for nm, U in (('U_F(0.61)', g3.U_F(0.61)), ('U_PQ(0.37)', g3.U_PQ(0.37)), ('U_fam(1.0) [K13(a)]', g3.U_fam(1.0))):
        t0 = time.time()
        cr = C.covariance_residual(g3, D, Q2, U)
        print('  (%s) %-20s residual %.3e (vector %.2e, subspace %.2e, dD out of menu %.1e, basis out of menu %.1e) -> %s [%.1f s]'
              % (kind, nm, cr['residual'], cr['vector'], cr['subspace'], cr['dD_out_of_menu'], cr['basis_out_of_menu'],
                 C.pq_label(cr['residual']), time.time() - t0))
    t0 = time.time()
    P3 = g3.P
    Qp, qres = g3.conj_basis(P3, Q2)
    print('  (%s) general-path conj_basis with parity P: principal-angle residual %.3e, out-of-menu %.1e [%.1f s]'
          % (kind, C.principal_angle_residual(Q2, Qp), qres, time.time() - t0))
# controls inside (i): N_f = 1, colour-universal D_F, no (15,2,2)
g1 = C.make_geometry('abstract', 1, log=print)
rng = np.random.default_rng(C.SEED_S1I)
for yu, yd, lab in ((0.7, 0.3, 'y_u != +-y_d (expect PQ-CLOSED)'), (0.5, 0.5, 'y_u = y_d (expect PQ-OPEN)')):
    K = C.cc_dirac_block(np.array([[yu]]), np.array([[yd]]))
    D = C.cc_dirac_operator(g1, K=K, MR=C.cc_majorana_block(np.array([[1.3]])))
    sp = C.s1i_spaces(g1, D, rng, log=print, tag=lab)
    cr = C.covariance_residual(g1, D, sp['V2']['Q'], g1.U_PQ(0.37))
    crF = C.covariance_residual(g1, D, sp['V2']['Q'], g1.U_F(0.61))
    print('  N_f = 1 %s: U_PQ residual %.3e -> %s ; U_F residual %.3e' % (lab, cr['residual'], C.pq_label(cr['residual']), crF['residual']))
# three families, Y_u = Y_d = Y: V1 Dirac part = Y (x) H
Y = C._rand_herm(rng, 3)
K = C.cc_dirac_block(Y, Y)
F = C._rand_csym(rng, 3)
D = C.cc_dirac_operator(g3, K=K, MR=C.cc_majorana_block(F))
v1, r1 = g3.v1_coords(D)
i1 = C.span_info(v1)
X = g3.from_coords(i1['Q'].T)
blocks = [g3.block(x, 'pR', 'pL') for x in X]
vec = lambda M: np.concatenate([M.real.ravel(), M.imag.ravel()])
Bm = np.array([vec(b) for b in blocks])
ref = np.array([vec(np.kron(np.kron(np.eye(4), q), Y)) for q in C.QUAT_BASIS])
rB = np.linalg.matrix_rank(Bm, tol=1e-9 * np.abs(Bm).max())
rR = np.linalg.matrix_rank(ref, tol=1e-9)
rU = np.linalg.matrix_rank(np.vstack([Bm, ref]), tol=1e-9 * max(1, np.abs(Bm).max()))
print('Y_u = Y_d control: rank V1 = %d ; rank of V1 Dirac blocks %d, of Y (x) H %d, of the union %d (equal iff V1 Dirac part = Y (x) H)'
      % (i1['rank'], rB, rR, rU))
# Casimir compression on V1 of the (P) datum (PS decomposition helper)
Q1 = res['P']['V1']['Q']
t0 = time.time()
cas = {k: np.linalg.eigvalsh(g3.casimir_compression(g3.gens[k], Q1)) for k in ('su4', 'suL', 'suR')}
print('Casimir compressions on V1(P) (dim %d): %s [%.1f s]' % (Q1.shape[1], {k: sorted(set(np.round(v, 4)))[:12] for k, v in cas.items()},
                                                             time.time() - t0))
print('done in %.0f s' % (time.time() - t00))
