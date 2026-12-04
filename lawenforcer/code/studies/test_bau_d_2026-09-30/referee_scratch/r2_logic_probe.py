"""Referee round 2 scratch: probe bau_delta_common's v2 certification (cell_status, candidate, contradicted) and
aggregate (witnesses, tier, ROBUST) on hand-built evidence.  Pure logic; no texture is evaluated."""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / 'scripts'))
import bau_delta_common as D
import bau_delta_controls as C

rec, evi, col_of = C.rec, C.evi, C.col_of
print('R_thr/3 = %.4f, R_thr/10 = %.4f' % (D.R3, D.R10))

def show(name, ev, k):
    s = D.cell_status(ev, k)
    print('%-70s -> candidate %-5s status %-14s excluded %-5s contradicted %-5s reason: %s'
          % (name, D.candidate(ev), s['label'], s['excluded'], D.contradicted(ev), s['reason']))

known_pt = rec(-0.1, 0.05, stage=None, tag='known H2')        # an evaluated recorded point, accepted, R_hi < R_thr/3
# (1) both searches EMPTY; the only accepted points are evaluated recorded points below R_thr/3
show('(1) s1 EMPTY, s2 EMPTY, one accepted recorded point R_hi 0.05, known_same [0.05]',
     evi('EMPTY', 'EMPTY', [known_pt], known=[0.05], nonempty=True), 4)
# (2) s1 EMPTY while the cell is non-empty (the other history accepted points); stage 2 finds accepted points (FAIL)
show('(2) s1 EMPTY (cell non-empty elsewhere), s2 FAIL with accepted points',
     evi('EMPTY', 'FAIL', [rec(-0.1, 0.02, stage=2)], nonempty=True), 1)
show('(2b) same cell before stage 2 (is it a leading candidate?)', evi('EMPTY', None, [], nonempty=True), 1)
# (3) s1 FAIL, s2 EMPTY: stage 2 found no accepted point where stage 1 did
show('(3) s1 FAIL, s2 EMPTY', evi('FAIL', 'EMPTY', [rec(-0.1, 0.03)]), 2)
# (4) other-history recorded point evaluated here beats the searches by 20x but stays below R_thr/3
show('(4) s1 FAIL, s2 FAIL, search best 0.01, evaluated other-history point 0.2 (no known_same)',
     evi('FAIL', 'FAIL', [rec(-0.1, 0.01), rec(-0.1, 0.01, stage=2), rec(-0.1, 0.2, stage=None, tag='seed H1')]), 2)

# ---- ROBUST from the high/low SETS without a common witness PAIR --------------------------------------------------
def colspec(c_k, p=None, pk=None):
    """a column: M_0..M_{c_k-1} excluded; a robust strict pass p in cell pk (or none)."""
    spec = ''.join('X' if i < c_k else ('P' if i == pk else 'o') for i in range(7))
    return col_of(spec, {pk: p} if pk is not None else {})
lo = [b[0] for b in D.M1_BINS]
# H1: D0 edge 4.249 (k*=5), D3 edge 2.0 (k*=2); robust passes D7 1.0 meV (M1), D5 2.6 meV (M2); others neutral
H1 = [colspec(5, 4.6e-3, 5), colspec(0, 5.5e-3, 6), colspec(0, 5.5e-3, 6), colspec(2, 2.9e-3, 2),
      colspec(0, 5.5e-3, 6), colspec(0, 2.6e-3, 2), colspec(0, 5.5e-3, 6), colspec(0, 1.0e-3, 1)]
# H2: D6 edge 4.249, D3 edge 2.0; robust passes D1 1.0 meV, D5 2.6 meV
H2 = [colspec(0, 5.5e-3, 6), colspec(0, 1.0e-3, 1), colspec(0, 5.5e-3, 6), colspec(2, 2.9e-3, 2),
      colspec(0, 5.5e-3, 6), colspec(0, 2.6e-3, 2), colspec(5, 4.6e-3, 5), colspec(0, 5.5e-3, 6)]
a = D.aggregate({'H1': H1, 'H2': H2})
for h in ('H1', 'H2'):
    w = a['per'][h]['wit']
    print('%s: %s/%s  j_hi D%d  j_lo_robust D%d  gap_robust %.2f meV  hi_set %s  lo_set %s'
          % (h, a['per'][h]['label'], a['per'][h]['tier'], w['j_hi'], w['j_lo_robust'], w['gap_robust'] * 1e3,
             w['hi_set'], w['lo_set']))
print('ROBUST (code):', a['robust'])
cH = {h: [c for c, _, _ in a['per'][h]['cols']] for h in ('H1', 'H2')}
pr = {h: [min([x['p_robust'] for x in col if x['p_robust'] is not None], default=math.inf) for col in g]
      for h, g in (('H1', H1), ('H2', H2))}
pairs = [(i, j) for i in range(8) for j in range(8)
         if all(math.isfinite(pr[h][j]) and D.sigma_of(cH[h][i]) - D.sigma_of(pr[h][j]) >= D.GAP_MAJOR for h in cH)]
print('common witness pairs (high bin, low bin) with a >= 1 meV robust gap in BOTH histories:', pairs)
print('pair (D3, D5): H1 c %.3g vs p %.3g ; H2 c %.3g vs p %.3g' % (cH['H1'][3] * 1e3, pr['H1'][5] * 1e3,
                                                                   cH['H2'][3] * 1e3, pr['H2'][5] * 1e3))
