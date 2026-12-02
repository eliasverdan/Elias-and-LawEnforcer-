"""Referee test 5: (a) ISO with over-resolved gauge sets and tied; (b) ALG family; (c) alpha-threshold of the note's V."""
import sys
import numpy as np
import cone_ref_lib as L
from cone_ref_t3_break import iso_space, alg_space

AL = (-0.55, -0.8, -1.05, -1.2, -1.4, -1.6, -1.9)


def short(o, exp):
    return 'can %d ker-eig [%s] Qneg %d | ' % (o['can_ok'], ' '.join('%.3g' % v for v in o['ev'][:4]), o['inertiaQ'][1]) + ' '.join(
        '%.2f:%d%s(G%d)' % (l['alpha'], l['nbad'], '' if l['nbad'] == exp else '!', l['gneg']) for l in o['lms'])


what = sys.argv[1]
if what == 'a':
    for (s, rh, R) in [(0, 1.0, 1.2), (1, 1.0, 4.0), (0, 1.0, 2.0)]:
        g = L.Geom(s, rh, R, nq=300)
        d2 = g.d2I()[1]
        exp = 0 if d2 > 0 else 1
        print('=== %s rh=%.2f R=%.2f I\'\'=%+.3f; format alpha:bad(Gneg on slice), ! = wrong count' % ('AdS' if s else 'flat', rh, R, d2))
        for n in (6, 10):
            for M in (n // 2, n, n + 1, n + 2, n + 3, 3 * n // 2, 2 * n, 3 * n, 4 * n):
                for tied in (False, True):
                    o = L.analyse(iso_space(g, n, M=M), alphas=AL, tied=tied)
                    print('  ISO n=%2d M=%2d %s: %s' % (n, M, 'tied' if tied else 'free', short(o, exp)))
                    sys.stdout.flush()
if what == 'b':
    for (s, rh, R) in [(0, 1.0, 1.2), (1, 1.0, 4.0)]:
        g = L.Geom(s, rh, R, nq=300)
        d2 = g.d2I()[1]
        exp = 0 if d2 > 0 else 1
        print('=== %s rh=%.2f R=%.2f I\'\'=%+.3f' % ('AdS' if s else 'flat', rh, R, d2))
        for N in (6, 10):
            for M in (N - 1, N, N + 1, N + 2, N + 3, N + 5, 2 * N + 4, 3 * N + 6):
                o = L.analyse(alg_space(g, N, M), alphas=AL)
                print('  ALG N=%2d M=%2d: %s' % (N, M, short(o, exp)))
                sys.stdout.flush()
if what == 'c':
    al = np.round(np.arange(-0.52, -2.0, -0.02), 2)
    for (s, rh, R) in [(0, 1.0, 1.2), (0, 1.0, 1.45), (1, 1.0, 4.0), (1, 0.3, 0.45), (0, 1.0, 2.0)]:
        g = L.Geom(s, rh, R, nq=320)
        d2 = g.d2I()[1]
        exp = 0 if d2 > 0 else 1
        print('=== %s rh=%.2f R=%.2f I\'\'=%+.3f: note\'s V; largest alpha (on a 0.02 grid) from which the count is right for all lower alpha / Gneg = N+3+[I\'\'<0]; alphas where the count is right' % ('AdS' if s else 'flat', rh, R, d2))
        for N in (4, 6, 8, 12, 16, 20, 24):
            V, S, Wc = L.product_with_gauge(g, N + 2, N + 2, N - 1)
            o = L.analyse(V, alphas=tuple(al))
            okc = np.array([l['nbad'] == exp for l in o['lms']])
            oki = np.array([l['gneg'] == l['qneg'] for l in o['lms']])
            g1 = np.array([l['gneg'] for l in o['lms']])

            def thr(ok):
                bad = np.where(~ok)[0]
                return al[bad[-1] + 1] if len(bad) and bad[-1] + 1 < len(al) else (al[0] if not len(bad) else np.nan)
            steps = [(al[i], g1[i]) for i in range(len(al)) if i == 0 or g1[i] != g1[i - 1]]
            print('  N=%2d Qneg %d: count right from alpha <= %.2f; index equal from alpha <= %.2f; Gneg steps %s; isolated right counts above threshold: %s' % (
                N, o['inertiaQ'][1], thr(okc), thr(oki), ' '.join('%.2f:%d' % t for t in steps), list(al[okc & (al > thr(okc))])))
            sys.stdout.flush()
