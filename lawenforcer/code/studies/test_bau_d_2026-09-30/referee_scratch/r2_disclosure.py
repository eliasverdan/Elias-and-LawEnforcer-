"""Referee round 2 scratch (recorded JSON only): are the decisive known points that C2 found strict in the other
history the same records as the seeds?  Also: how many known points per cell and history lie outside D_2."""
import sys, pathlib, math
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / 'scripts'))
import bau_delta_common as D
pts = D.recorded_points()
seeds = D.load_seeds(pts)
dk = D.decisive_known(pts)
for key in [('H2', 4, 2), ('H2', 4, 3), ('H2', 4, 5), ('H2', 5, 2), ('H2', 5, 3), ('H2', 5, 6), ('H2', 2, 5), ('H2', 2, 6)]:
    q = dk.get(key)
    s = seeds.get(key)
    same = bool(q and s and q['cls'] == s['cls'] and max(abs(a - b) for a, b in zip(q['u'], s['u'])) < 1e-12)
    print('%s D%d M%d: decisive known m1 %s R_hi %s ; seed m1 %s ; same record: %s'
          % (key[0], key[1], key[2], '%.4g meV' % (q['rec']['ml'] * 1e3) if q else '-',
             '%.3g' % q['rec']['R_hi'] if q else '-', '%.4g meV' % (s['rec']['ml'] * 1e3) if s else '-', same))
n_out = sum(1 for h, j, k, name, e in pts if j != 2)
print('known points outside D_2 (both histories): %d ; decisive ones outside D_2: %d'
      % (n_out, sum(1 for (h, j, k) in dk if j != 2)))
