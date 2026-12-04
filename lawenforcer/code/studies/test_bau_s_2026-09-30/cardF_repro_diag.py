"""cardF_repro_diag.py -- POST-RUN diagnostic for Test BAU-S card F (30 Sep 2026).  Not part of the frozen protocol and
changes no verdict: card F's frozen counts stand as recorded in results/bau_sign_run_run1.json.

Question: why do 14 of 31 recorded run-1 strict passes (and some BAU-E rows) fail card F's 1e-9 reproduction check?
Card F recomputes the heavy masses with bau_common.heavy_basis_batch (double-precision Takagi of the double-rounded G),
while Test BAU recorded them with heavy_basis_mp (mpmath Takagi, dps 40, of the mpmath G).  At M1/M3 ~ 1e-10 a
double-precision Takagi loses about eps * M3/M1 ~ 1e-6 relative in M1.  This script splits card F's deviation into its
three components (heavy masses, m_1, vt) and recomputes the heavy masses along Test BAU's own mpmath route.
Run with the Codex Python 3.12 interpreter from SR/scripts (it imports the pinned modules read-only)."""
import sys
import json
import pathlib

SR = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(SR / 'scripts'))
sys.path.insert(0, str(SR / 'scripts' / '_deps'))

import bau_sign_common as S          # noqa: E402
B = S.B
np = S.np


def main():
    run1 = json.loads(S.RUN1_JSON.read_text(encoding='utf-8'))
    edge = json.loads(S.EDGE_JSON.read_text(encoding='utf-8'))
    sources = [('run1 ' + h, run1['cards']['T0-P(real)|' + h], h) for h in ('H1', 'H2')]
    for key in sorted(edge['e1'].keys()):
        z, h = key.split('|')
        sources.append(('BAU-E z_tail %s %s' % (z, h), edge['e1'][key], h))
    worst = dict(M_double=0.0, M_mp=0.0, ml=0.0, vt=0.0)
    n_rows = n_fail_double = n_fail_mp = 0
    for label, rec, h in sources:
        print('== %s' % label)
        for e in S.recorded_strict(rec):
            card = B.Card('T0-P(real)', 'R', history=h)
            cls = [c for c in card.classes if c[0] == int(e['cls'])][0]
            p = card.point(np.atleast_2d(e['u']), cls)
            G, ok, vtu, cm = B.reconstruct_mp(p['mh'][0], p['V'][0], card.D, card.spec(p, 0, cls), B.IN['w'], cls[2])
            if not ok:
                print('  cls %2d not reconstructed' % int(e['cls']))
                continue
            Gd = np.array([[complex(G[i, j]) for j in range(3)] for i in range(3)])
            Mrec = np.array(e['M'])
            Md, _, _ = B.heavy_basis_batch(Gd[None], S.dirac(p['V'][0], card.D)[None], B.IN['w'])
            Mm, _, _ = B.heavy_basis_mp(G, p['V'][0], card.D, B.IN['w'])
            dMd = float(np.max(np.abs(Md[0] - Mrec) / Mrec))
            dMm = float(np.max(np.abs(np.array(Mm) - Mrec) / Mrec))
            dml = abs(float(p['ml'][0]) - e['ml']) / e['ml']
            vt_rec = e['sgn'] * e['avt']
            dvt = abs(float(np.real(complex(vtu))) - vt_rec) / abs(vt_rec)
            frozen = max(dMd, dml, dvt)
            alt = max(dMm, dml, dvt)
            n_rows += 1
            n_fail_double += int(not frozen <= S.REPRO_TOL)
            n_fail_mp += int(not alt <= S.REPRO_TOL)
            for k, v in (('M_double', dMd), ('M_mp', dMm), ('ml', dml), ('vt', dvt)):
                worst[k] = max(worst[k], v)
            print('  cls %2d vt %+.2e M1/M3 %.1e | dev M(double) %.1e  M(mpmath) %.1e  m1 %.1e  vt %.1e | card-F dev %.1e'
                  ' -> %s ; with mpmath M %.1e -> %s'
                  % (int(e['cls']), vt_rec, Mrec[0] / Mrec[2], dMd, dMm, dml, dvt, frozen,
                     'ok' if frozen <= S.REPRO_TOL else 'NOT REPRODUCED', alt,
                     'ok' if alt <= S.REPRO_TOL else 'NOT REPRODUCED'))
    print()
    print('rows %d ; failing the 1e-9 check: card F route (double Takagi) %d ; Test BAU route (mpmath Takagi) %d'
          % (n_rows, n_fail_double, n_fail_mp))
    print('worst deviations: ' + ' ; '.join('%s %.2e' % kv for kv in worst.items()))


if __name__ == '__main__':
    main()
