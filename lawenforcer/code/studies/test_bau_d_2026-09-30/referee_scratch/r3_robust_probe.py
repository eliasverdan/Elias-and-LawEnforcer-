"""Referee round 3 scratch: the round-2 ROBUST counterexample against the v3 aggregate (common MAJOR pairs), plus a
positive control where both histories share the same direction.  Pure logic."""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / 'scripts'))
import bau_delta_common as D
import bau_delta_controls as C
col_of = C.col_of
def colspec(c_k, p=None, pk=None):
    spec = ''.join('X' if i < c_k else ('P' if i == pk else 'o') for i in range(7))
    return col_of(spec, {pk: p} if pk is not None else {})
H1 = [colspec(5, 4.6e-3, 5), colspec(0, 5.5e-3, 6), colspec(0, 5.5e-3, 6), colspec(2, 2.9e-3, 2),
      colspec(0, 5.5e-3, 6), colspec(0, 2.6e-3, 2), colspec(0, 5.5e-3, 6), colspec(0, 1.0e-3, 1)]
H2 = [colspec(0, 5.5e-3, 6), colspec(0, 1.0e-3, 1), colspec(0, 5.5e-3, 6), colspec(2, 2.9e-3, 2),
      colspec(0, 5.5e-3, 6), colspec(0, 2.6e-3, 2), colspec(5, 4.6e-3, 5), colspec(0, 5.5e-3, 6)]
a = D.aggregate({'H1': H1, 'H2': H2})
print('round-2 counterexample: tiers %s/%s, ROBUST %s, common pairs %s'
      % (a['per']['H1']['tier'], a['per']['H2']['tier'], a['robust'], a['common_pairs']))
b = D.aggregate({'H1': H1, 'H2': H1})
print('same direction in both: ROBUST %s, first common pairs %s' % (b['robust'], b['common_pairs'][:4]))
