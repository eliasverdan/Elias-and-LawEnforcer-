"""Referee round 3 scratch: v3 certification, cross-history origin filtering and gate arithmetic on hand-built
evidence.  Pure logic; no texture evaluated."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / 'scripts'))
import bau_delta_common as D
import bau_delta_controls as C
rec, evi = C.rec, C.evi

def show(name, ev, k=2):
    s = D.cell_status(ev, k)
    print('%-66s -> %-14s excluded %-5s overturned %-5s reason: %s' % (name, s['label'], s['excluded'], D.overturned(ev),
                                                                      s['reason']))
# (a) both stages FAIL, but stage 2's best R_hi is 30x stage 1's and just below R_thr/3
show('(a) FAIL/FAIL, stage-1 best 0.01, stage-2 best 0.30 (< R_thr/3)',
     evi('FAIL', 'FAIL', [rec(-0.1, 0.01), rec(-0.1, 0.30, stage=2)]))
# (b) a leading candidate whose stage 2 is SEARCH-LIMITED (all R_hi < R_thr/3, diagnostics fail)
show('(b) FAIL then SEARCH-LIMITED', evi('FAIL', 'SEARCH-LIMITED', [rec(-0.1, 0.02), rec(-0.1, 0.05, stage=2)]))
# (c) cross_tasks: target H1; H2's evidence holds its own search pass, a known point of H1 evaluated in H2 (origin H1),
#     and a boundary point in H2 whose source was an H1 point (origin H1)
ev = C.fake_ev()
ev[('H1', 4, 2)] = evi('FAIL', None, [rec(-0.1, 0.05, origin='H1')])
pts = [rec(2.0, 5.0, 2.6e-3, True, origin='H2', u=[0.1] + [0.5] * 7),
       dict(rec(2.0, 5.0, 2.4e-3, True, stage=None, tag='known H1', origin='H1', u=[0.2] + [0.5] * 7)),
       dict(rec(2.0, 5.0, 2.2e-3, True, stage=None, tag='boundary from H1', origin='H1', u=[0.3] + [0.5] * 7)),
       dict(rec(0.1, 0.9, 2.9e-3, False, stage=None, tag='boundary from H2', origin='H2', u=[0.4] + [0.5] * 7))]
ev[('H2', 4, 2)] = evi('PASS', None, pts)
ct = D.cross_tasks(ev, set())
print('(c) cross tasks into H1 D4 M2 (u_lm of the sources):', sorted((t[3], t[1], t[2], round(t[4][0], 3), t[8]) for t in ct))
# (d) gate arithmetic at the threshold
for n_lead, n_ov, n_last, n_ol in ((5, 1, 5, 1), (10, 2, 4, 1), (10, 2, 3, 1), (4, 1, 2, 0)):
    r, rl = n_ov / n_lead, n_ol / n_last
    print('(d) lead %2d overturned %d (r %.3f), last %d overturned %d (r_last %.3f) -> gate %s'
          % (n_lead, n_ov, r, n_last, n_ol, rl, max(r, rl) > D.GATE))
