"""Dev unit test (not a DIP run): finite-geometry pieces of dip_common (menus, symmetries, charges, Lorentzian menu,
commutant_dim, S3(d)).  fst_check2 is imported with its cwd in this folder's scratch/ (not results/)."""
import sys, pathlib, time, math
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
C.import_fst_check2(scratch=HERE / 'scratch')
nrm = np.linalg.norm
for name in ('abstract', 'fst'):
    for nf in (1, 2, 3):
        t0 = time.time()
        g = C.make_geometry(name, nf, log=print)
        m = g.build_menu()
        print('  %s nf=%d: dim %d (expect %d), build %.1f s' % (name, nf, m['dim'], 272 * nf * (nf + 1) // 2 + 240 * nf * (nf - 1) // 2,
                                                                time.time() - t0))
    g = C.make_geometry(name, 1)
    J2 = nrm(g.C @ np.conj(g.C) - np.eye(32))
    print('%s K4-type: J^2-1 %.1e ; J gamma + gamma J %.1e ; J chi+ J^-1 + chi+ %.1e ; J chi- J^-1 - chi- %.1e'
          % (name, J2, nrm(g.J(g.gamma) + g.gamma), nrm(g.J(g.chi_p) + g.chi_p), nrm(g.J(g.chi_m) - g.chi_m)))
    rng = np.random.default_rng(5)
    a, b = g.rand_alg(rng), g.rand_alg(rng)
    Jb = g.J(b)
    print('   order zero %.1e ; basis_AF real dim %d' % (nrm(a @ Jb - Jb @ a) / (nrm(a) * nrm(b)),
          np.linalg.matrix_rank(np.array([np.concatenate([x.real.ravel(), x.imag.ravel()]) for x in g.basis_AF]), tol=1e-8)))
    Msym = np.array([np.concatenate([(x + x.conj().T).real.ravel(), (x + x.conj().T).imag.ravel()]) for x in g.basis_AF]).T
    s = np.linalg.svd(Msym, compute_uv=False)
    print('   anti-Hermitian part dim %d' % (len(g.basis_AF) - np.sum(s > 1e-8)))
    bb = 0.47
    print('   U_F = Ad(u): %.1e ; U_F commutes with J %.1e, gamma %.1e, basis_AF max %.1e ; U_PQ with J %.1e'
          % (nrm(g.Ad(g.u_F_alg(bb)) - g.U_F(bb)), nrm(g.J(g.U_F(bb)) - g.U_F(bb)), nrm(g.U_F(bb) @ g.gamma - g.gamma @ g.U_F(bb)),
             max(nrm(g.U_F(bb) @ x - x @ g.U_F(bb)) for x in g.basis_AF), nrm(g.J(g.U_PQ(0.3)) - g.U_PQ(0.3))))
    print('   U_LR(b,b) = U_F %.1e ; U_LR(g,-g) = U_PQ %.1e' % (nrm(g.U_LR(bb, bb) - g.U_F(bb)), nrm(g.U_LR(0.3, -0.3) - g.U_PQ(0.3))))
    P = g.P
    print('   P: [P, J] %.1e (P C - C conj P) ; P gamma P^-1 + gamma %.1e ; [P, chi+] %.1e ; P U_PQ(g) P^-1 - U_PQ(-g) %.1e'
          % (nrm(P @ g.C - g.C @ np.conj(P)), nrm(P @ g.gamma @ np.linalg.inv(P) + g.gamma), nrm(P @ g.chi_p - g.chi_p @ P),
             nrm(P @ g.U_PQ(0.3) @ np.linalg.inv(P) - g.U_PQ(-0.3))))
    D5 = g.d5_block()
    for q in ('F', 'BL', 'PQ', 'T3R'):
        print('   D5 charge %s = %+.4f (res %.1e)' % ((q,) + C.operator_charge(g.charges[q], D5)), end='')
    print('\n   D5 in menu: residual %.1e ; nu_R index %d' % (g.menu_residual(D5), int(np.argmax(np.abs(g.nu_R_vector())))))
    F4B = np.real(np.diag(g.charges['F'] + g.charges['BL']))
    print('   F + (B-L) values on particles:', sorted(set(np.round(F4B[g.cpd > 0], 6))), 'antiparticles', sorted(set(np.round(F4B[g.cpd < 0], 6))))
    for key in ('su4', 'suL', 'suR'):
        C2 = sum(G @ G for G in g.gens[key])
        print('   Casimir %s on H_F: eigenvalues %s ; commutes with gamma %.1e ; J G J^-1 + G %.1e'
              % (key, sorted(set(np.round(np.linalg.eigvalsh(C2), 6))), max(nrm(G @ g.gamma - g.gamma @ G) for G in g.gens[key]),
                 max(nrm(g.J(G) + G) for G in g.gens[key])))
    rng = np.random.default_rng(7)
    D = g.random_menu_element(rng)
    print('   random menu element: odd %.1e herm %.1e Jreal %.1e ; residual %.1e ; UDU^dag residual (U_F, U_PQ) %.1e %.1e'
          % (nrm(g.gamma @ D + D @ g.gamma), nrm(D - D.conj().T), nrm(g.J(D) - D), g.menu_residual(D),
             g.menu_residual(g.U_F(0.7) @ D @ g.U_F(0.7).conj().T), g.menu_residual(g.U_PQ(0.7) @ D @ g.U_PQ(0.7).conj().T)))
    X = rng.normal(size=(32, 32)) + 1j * rng.normal(size=(32, 32)); X = X + X.conj().T
    print('   K11(c)-type: random Hermitian non-menu operator residual %.3f' % g.menu_residual(X))
    print('   P maps menu: residual of P D P^-1 %.1e' % g.menu_residual(P @ D @ np.linalg.inv(P)))
    lc = g.lorentzian_checks()
    print('   Lorentzian menu:', lc, '; residual of gamma D: %.1e ; of D: %.3f' % (g.lorentzian_residual(g.gamma @ D), g.lorentzian_residual(D)))
    # blocks: D1 phases on the abstract/fst sectors
    aL, aR = 0.713, -0.291
    U = g.U_LR(aL, aR)
    D2 = U @ D @ U.conj().T
    for (t, s_, ph) in (('pR', 'pL', aR - aL), ('aR', 'pR', -2 * aR), ('aL', 'pL', -2 * aL)):
        B0, B1 = g.block(D, t, s_), g.block(D2, t, s_)
        r = np.vdot(B0, B1) / np.vdot(B0, B0)
        print('   block %s<-%s phase %+.4f expected %+.4f |r| %.6f' % (t, s_, np.angle(r), (ph + math.pi) % (2 * math.pi) - math.pi, abs(r)))
# family menu (S6-type): nf=2 antisymmetric Dirac direction
g2 = C.make_geometry('fst', 2)
F2 = C._F2
X = 1j * np.kron(F2.I8, F2.g4[3]); P4 = (np.eye(32) + F2.chi_p) / 2
X_LR = F2.PL @ P4 @ X @ P4 @ F2.PR; X_RL = X_LR.conj().T
Y = np.array([[0, 0.3 + 0.4j], [-(0.3 + 0.4j), 0]])
Dp = np.kron(X_LR, Y) + np.kron(X_RL, Y.conj().T); DK4 = Dp + g2.J(Dp)
print('K4 repo (antisymmetric (1,2,2) family direction in the nf=2 menu): residual %.1e' % g2.menu_residual(DK4))
# commutant_dim
rng = np.random.default_rng(924)
cv = lambda n: rng.normal(size=n) + 1j * rng.normal(size=n)
for nf in (2, 3):
    c, r = cv(4), cv(2); z = np.kron(c, r); e = np.eye(nf)
    A = cv(nf * nf).reshape(nf, nf); Fi = A + A.T
    c2, r2 = cv(4), cv(2); z2 = np.kron(c2, r2); zsc = np.kron(c, r2)
    res = [C.commutant_dim(np.kron(np.outer(z, z), Fi), nf)]
    f1 = cv(nf); res.append(C.commutant_dim(np.kron(np.outer(z, z), np.outer(f1, f1)), nf))
    res.append(C.commutant_dim(np.kron(np.outer(z, z), np.outer(e[0], e[0])) + np.kron(np.outer(z2, z2), np.outer(e[1], e[1])), nf))
    res.append(C.commutant_dim(np.kron(np.outer(z, z), np.outer(e[0], e[0])) + np.kron(np.outer(zsc, zsc), np.outer(e[1], e[1])), nf))
    print('commutant_dim nf=%d: product line x F invertible, rank 1, different lines, same colour: %s (expect 24 24 13 23)' % (nf, res))
# S3(d) quick runs
for st, seed in ((C.S3D_EXPECTED_PQ, 20260931), (C.S3D_REAL_BY_HAND, 1), (C.S3D_SIGMA_DECOUPLED, 2), (C.S3D_K11A, 3),
                 (C.S3D_K11D, 4), (C.S3D_K11E, 5)):
    C.s3d_run(st, np.random.default_rng(seed), 2000, log=print)
print('done in %.1f s' % (time.time() - t00))
