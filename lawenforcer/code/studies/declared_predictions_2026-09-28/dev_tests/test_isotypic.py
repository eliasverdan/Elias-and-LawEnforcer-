"""Dev unit test (not a DIP run): isotypic decomposition of the menu, irrep components, family parts."""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402
C.import_fst_check2(scratch=HERE / 'scratch', log=lambda *a: None)
for name, nf in (('abstract', 1), ('fst', 1), ('fst', 2), ('abstract', 3)):
    g = C.make_geometry(name, nf)
    iso = g.menu_isotypic(log=print)
    D = g.random_menu_element(np.random.default_rng(3))
    comp = g.irrep_components(D)
    print('   components of a random element:', {k: round(v, 3) for k, v in comp.items()})
    if nf > 1:
        S, A = g.family_parts(D)
        print('   family parts: |sym| %.3f |antisym| %.3f ; antisym part in menu %.1e'
              % (np.linalg.norm(S), np.linalg.norm(A), g.menu_residual(A)))
    D5 = g.d5_block(np.eye(nf) if nf == 1 else C._rand_csym(np.random.default_rng(1), nf), hermitian=False)
    print('   D5 block charges F %+.4f (res %.1e) BL %+.4f PQ %+.4f T3R %+.4f'
          % (C.operator_charge(g.charges['F'], D5) + (C.operator_charge(g.charges['BL'], D5)[0],
             C.operator_charge(g.charges['PQ'], D5)[0], C.operator_charge(g.charges['T3R'], D5)[0])))
    print('   D5 (Hermitian) irrep components:',
          {k: round(v, 3) for k, v in g.irrep_components(g.d5_block()).items() if v > 1e-12})
    print('   B-L outside the su4 generators: %.1e ; T3R outside su2_R: %.1e'
          % (g.span_residual(g.charges['BL'], g.gens['su4']), g.span_residual(g.charges['T3R'], g.gens['suR'])))
