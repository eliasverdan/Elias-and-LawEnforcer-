"""Referee test 6: (a) the note's 108 scan truncations rebuilt with own code, tallied; (b) planes in the ALG family;
(c) boundary in alpha for over-resolved gauge sets; (e) engine normalisation of I''."""
import sys
import os
import numpy as np
import cone_ref_lib as L
from cone_ref_lib import RF
from cone_ref_t3_break import iso_space, alg_space

what = sys.argv[1]
if what == 'a':
    N = 10
    cases = []
    for (rh, R) in ((1.0, 1.2), (1.0, 2.0)):
        for d in ((N - 1, N, N - 1), (N, N, N - 1), (N, N + 1, N - 1), (N - 1, N + 1, N - 1), (N - 2, N, N - 1), (N + 2, N + 2, N - 1)):
            cases.append((0, rh, R, d, False))
    for (rh, R) in ((1.0, 4.0), (0.3, 0.45), (0.3, 1.0)):
        for d in ((N + 1, N + 2, N - 1), (N + 2, N + 2, N - 1), (N, N + 2, N - 1), (N - 1, N + 2, N - 1), (N + 1, N + 3, N - 1)):
            cases.append((1, rh, R, d, False))
    for (s, rh, R) in ((0, 1.0, 1.2), (0, 1.0, 2.0), (1, 1.0, 4.0), (1, 0.3, 0.45), (1, 0.3, 1.0)):
        degs = [(N - 1, N - 1, N - 1), (N, N - 1, N - 1), (N - 1, N, N - 1), (N - 1, N - 1, N), (N, N, N), (N + 1, N, N)] if s == 0 else \
               [(N + 1, N + 1, N - 1), (N + 2, N + 1, N - 1), (N + 2, N + 2, N), (N + 1, N + 2, N + 1), (N + 3, N + 2, N + 1)]
        for d in degs:
            cases.append((s, rh, R, d, True))
    tally = {}
    ntot = nst = 0
    for (s, rh, R, d, bw) in cases:
        g = L.Geom(s, rh, R)
        st = g.d2I()[1] > 0
        for tied in (False, True):
            V, S, Wc = L.product_with_gauge(g, *d, bwall=bw)
            o = L.analyse(V, tied=tied)
            ntot += 1
            if not st:
                continue
            nst += 1
            lg = [l['nbad'] == 0 for l in o['lms']]
            key = ('can' if o['can_ok'] else 'no-can', 'lms-all' if all(lg) else ('lms-0.55' if lg[0] else 'lms-no'))
            tally[key] = tally.get(key, 0) + 1
            if o['can_ok'] or all(lg):
                print('  %s rh=%.1f R=%.2f deg%s %s %s: %s; ker-eig [%s]; bad %s; Gneg %s Qneg %d' % (
                    'AdS' if s else 'flat', rh, R, d, 'b(R)=0' if bw else '', 'tied' if tied else 'free', key,
                    ' '.join('%.3g' % v for v in o['ev']), [l['nbad'] for l in o['lms']], [l['gneg'] for l in o['lms']], o['inertiaQ'][1]))
            sys.stdout.flush()
    print('total %d, stable %d; tally on stable: %s' % (ntot, nst, tally))
if what == 'b':
    from cone_ref_t4_planes import planes
    for (s, rh, R) in [(0, 1.0, 1.2), (0, 1.0, 1.45)]:
        g = L.Geom(s, rh, R)
        for N in (4, 6, 8):
            for alpha in (-0.55, -1.2, -1.9):
                r_ = planes(g, N, N + 3, alpha, space=alg_space(g, N, N + 3))
                tag = 'ALG flat R=%.2f N=%d M=N+3 alpha=%.2f:' % (R, N, alpha)
                if r_['ncplx'] or r_['nbad']:
                    print(tag, '%d complex, %d bad (min Re mu %.4g): LMS plane not built' % (r_['ncplx'], r_['nbad'], r_['mu_min']))
                else:
                    print(tag, 'LMS plane %d rotated, Re Q >= %.3e; canonical Re Q >= %.3e; log(I_LMS/I_can) = %.1e + i pi %.3f' % (
                        r_['lms_rot'], r_['lms_min'], r_.get('can_min', np.nan), r_.get('dlog_re', np.nan), r_.get('dlog_im_over_pi', np.nan)))
                sys.stdout.flush()
if what == 'c':
    al = (-0.55, -0.9, -0.98, -1.02, -1.06, -1.1, -1.15, -1.2, -1.3)
    for (s, rh, R) in [(0, 1.0, 1.2), (1, 0.3, 0.45)]:
        g = L.Geom(s, rh, R, nq=400)
        for (n, M) in ((6, 24), (6, 48), (6, 72), (10, 60)):
            o = L.analyse(iso_space(g, n, M=M), alphas=al)
            ot = L.analyse(iso_space(g, n, M=M), alphas=al, tied=True)
            print('ISO %s rh=%.1f R=%.2f n=%d M=%d: canonical %d; free: %s ; tied: %s' % (
                'AdS' if s else 'flat', rh, R, n, M, o['can_ok'],
                ' '.join('%.2f:%d(G%d,Q%d)' % (l['alpha'], l['nbad'], l['gneg'], l['qneg']) for l in o['lms']),
                ' '.join('%.2f:%d' % (l['alpha'], l['nbad']) for l in ot['lms'])))
            sys.stdout.flush()
if what == 'e':
    HERE = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(HERE, '..'))
    sys.path.insert(0, os.path.join(HERE, '..', '..', 'lms_positive_lambda_2026-10-15'))
    import lms_lambda_positive_checks as eng
    for (s, rh, R) in [(0, 1.0, 1.2), (0, 1.0, 2.0), (1, 0.3, 1.0), (1, 1.0, 4.0)]:
        g = L.Geom(s, rh, R)
        d2 = g.d2I()[1]
        de = eng.d2I(4, s, 'b', rh, R)
        print('%s rh=%.1f R=%.1f: I2(G=1) = %.8f, engine d2I = %.8f, I2/(4 pi d2I_engine) = %.10f; 16/P = %.6f; [(16/P)(1/2) I2] / [32 pi d2I_engine/P] = %.10f' % (
            'AdS' if s else 'flat', rh, R, d2, de, d2 / de / (4 * np.pi), 16 / g.P, (16 / g.P) * 0.5 * d2 / (32 * np.pi * de / g.P)))
