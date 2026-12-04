"""Referee round 2 scratch: exercise bau_delta_run's phase helpers (boundary_tasks, leading_candidates,
update_nonempty) on fake evidence.  Pure logic; no texture evaluated."""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / 'scripts'))
import bau_delta_common as D
import bau_delta_controls as C
import bau_delta_run as RUN

def fresh():
    return {(h, j, k): dict(s1='THEORY-LIMITED', s2=None, points=[], search_points=[], known_same=[], nonempty=False)
            for h in D.HISTS for j, k in D.cells()}
ev = fresh()
lo3 = D.M1_BINS[3][0]
# a strict stage-1 pass in (H1, D3, M3) on the lower m_1 edge, delta 230 deg
e1 = C.rec(2.0, 5.0, lo3 * (1 - 1e-16), True)
e1.update(u=[0.0, 0.3, 0.4, 0.5, 0.6, 0.7, (230 - 214) / 30.0, 0.2], delta=math.radians(230.0))
ev[('H1', 3, 3)]['points'].append(e1)
# a strict stage-1 pass in (H1, D4, M2) on the lower delta edge (244 deg)
e2 = C.rec(2.0, 5.0, 2.5e-3, True)
e2.update(u=[math.log10(2.5 / 2) / math.log10(1.5), 0.3, 0.4, 0.5, 0.6, 0.7, 0.0, 0.2], delta=math.radians(244.0))
ev[('H1', 4, 2)]['points'].append(e2)
# a corner pass in (H2, D5, M4): u_lm = 0, u_delta = 1 - 1e-12
e3 = C.rec(2.0, 5.0, D.M1_BINS[4][0], True)
e3.update(u=[0.0, 0.3, 0.4, 0.5, 0.6, 0.7, 1 - 1e-12, 0.2], delta=math.radians(304.0 - 3e-11))
ev[('H2', 5, 4)]['points'].append(e3)
for key in [('H1', 3, 2), ('H2', 6, 3), ('H2', 5, 3), ('H2', 6, 4)]:
    ev[key]['s1'] = 'FAIL'
ev[('H1', 4, 1)]['s1'] = 'EMPTY'
tasks = RUN.boundary_tasks(ev)
for t in tasks:
    idx, j2, k2, h, u2, cls, tag, synth = t
    print('boundary task: %s D%d M%d  u_lm %.15f  u_delta %.15f' % (h, j2, k2, u2[0], u2[6]))
# leading candidates: column (H1, D0): M0, M1 FAIL candidates, M2 TL -> prefix [M0, M1]
ev2 = fresh()
for k in (0, 1):
    ev2[('H1', 0, k)].update(s1='FAIL', points=[C.rec(-0.1, 0.02)], search_points=[C.rec(-0.1, 0.02)])
ev2[('H1', 0, 3)].update(s1='FAIL', points=[C.rec(-0.1, 0.02)], search_points=[C.rec(-0.1, 0.02)])
# an EMPTY stage-1 cell that the other history's search shows is non-empty
ev2[('H2', 1, 0)].update(s1='EMPTY')
ev2[('H1', 1, 0)].update(s1='FAIL', points=[C.rec(-0.1, 0.02)], search_points=[C.rec(-0.1, 0.02)])
RUN.update_nonempty(ev2, {})
print('nonempty (H2, D1, M0):', ev2[('H2', 1, 0)]['nonempty'])
print('leading candidates:', RUN.leading_candidates(ev2))
