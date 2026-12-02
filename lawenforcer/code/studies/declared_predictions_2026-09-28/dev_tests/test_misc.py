"""Dev unit test (not a DIP run): K10 arena, spectral invariants, P on the N_f = 3 menu (general conj path),
import-order guard."""
import sys, pathlib, time, subprocess
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402
g1 = C.make_geometry('abstract', 1)
rng = np.random.default_rng(10)
phi = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
D = C.arena_operator(g1, phi, 1.7)
a = 0.83
Da = C.arena_operator(g1, np.exp(1j * a) * phi, 1.7)
s0, s1 = C.spectral_invariants(D), C.spectral_invariants(Da)
print('K10-type: arena in menu %.1e ; max rel change of invariants %.1e'
      % (g1.menu_residual(D), max(abs(s1[k] / s0[k] - 1) for k in s0)))
U = g1.U_LR(-a, 0.0)
print('   PQ phase = U(-alpha, 0): |U D U^dag - D_alpha| = %.1e' % np.linalg.norm(U @ D @ U.conj().T - Da))
C.import_fst_check2(scratch=HERE / 'scratch', log=lambda *x: None)
for name in ('fst', 'abstract'):
    g3 = C.make_geometry(name, 3)
    t0 = time.time()
    Qp, res = g3.conj_basis(g3.P, np.eye(g3.dim))
    print('%s N_f = 3: P maps the menu into itself: max out-of-menu residual %.1e ; principal angle %.1e [%.1f s]'
          % (name, res, C.principal_angle_residual(np.eye(g3.dim), Qp), time.time() - t0))
r = subprocess.run([sys.executable, '-c', 'import sys; sys.path.insert(0, r"%s"); import numpy; import dip_common' % SCRIPTS],
                   capture_output=True, text=True)
print('numpy-first import guard:', r.stderr.strip().splitlines()[-1][:160])
