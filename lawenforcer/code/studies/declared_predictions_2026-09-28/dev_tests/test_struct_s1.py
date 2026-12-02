"""Dev unit test (not a DIP run): dip_structure S1(a)-(g) for N_f = 1, 2 in both bases, the S1(h) N_f = 2 irrep
tables and field charges, S9.  fst_check2 is imported with its cwd in this folder's scratch/."""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_structure as S  # noqa: E402
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
C.import_fst_check2(scratch=HERE / 'scratch', log=lambda *a: None)
rng = np.random.default_rng(20260928 + 14)
bs, gs = rng.uniform(0, 2 * np.pi, 3), rng.uniform(0, 2 * np.pi, 3)
per = {}
for name in S.BASES:
    for nf in (1, 2):
        g = C.make_geometry(name, nf, log=print)
        per[(name, nf)] = S.s1_geometry(g, rng, bs, gs)
for name in S.BASES:
    rows = S.s1h_irrep_table(C.make_geometry(name, 2))
    S.s1h_print_irrep_table(rows, name, 2)
    S.s1h_field_charges(rows, C.make_geometry(name, 1))
# label logic on the partial set (the (i) entries are mocked as passing)
fake_i = {k: dict(UF_residual=1e-14, decided=True) for k in ('P', 'noP')}
print('S1 label on N_f = 1, 2 (with a mocked passing (i)):', S.s1_label(per, fake_i))
r9 = S.run_s9(S._Ctx())
print('S9:', r9['label'])
print('done in %.0f s' % (time.time() - t00))
