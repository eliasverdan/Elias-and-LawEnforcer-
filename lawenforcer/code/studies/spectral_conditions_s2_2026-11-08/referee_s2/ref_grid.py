"""ref_grid.py -- the reading V-EQ and its real variant on T3A's 121-point grid (real Yukawas; y_u = 1, y_d = 0.37),
f = 0.7: D5 and CB at every point, CB(1/2) at every third point. Own code.
D5's complex count is also the A_SM, f = 0 DS control (T3A's 77 of 121): the generators are the same.
Usage (from referee_s2/): python ref_grid.py > ref_grid_run1_output.txt
"""
import sys, time
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R

T0 = time.time()
say = lambda *a: print(*a, flush=True)
say('ref_grid started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
n = R.N1
O = R.orbits14()
A = {k: R.commutant_in_A(R.majorana_L(O[k] / np.linalg.norm(O[k])), R.A_PS) for k in ('D5', 'CB', 'CB(1/2)')}
G = R.GRID


def ds_rule(ru, rd):
    y = R.yuk_T3A(ru, rd)
    zero = any(abs(x) < 1e-12 for x in y)
    both = abs(abs(y[0]) - abs(y[1])) < 1e-12 and abs(abs(y[2]) - abs(y[3])) < 1e-12
    return (not zero) and (not both)


# The DS control (A_SM, f = 0) has exactly the same generators as V-EQ for D5 at any f, because [D_M(D5), a] = 0 for
# a in A_SM = A_EQ(D5); so D5's complex count below IS the DS control (T3A: 77 of 121).
for name in ('D5', 'CB', 'CB(1/2)'):
    t1 = time.time()
    nC, nR, nRule, dims = 0, 0, 0, {}
    rows = []
    k = 0
    for ru in G:
        row = ''
        for rd in G:
            k += 1
            if name == 'CB(1/2)' and k % 3:
                row += ' '
                continue
            D = R.D_full(O[name], 0.7, R.yuk_T3A(ru, rd))
            h = R.hodge_ref(D, A[name])
            if h['holds'] or name == 'D5':
                Qr, inf = R.real_closure_in(h['Q'], h['gens'], n)
                dR = Qr.shape[0]
            else:
                dR = -1
            real = h['holds'] and dR == 2 * h['dimCl']
            nC += h['holds']
            nR += real
            nRule += (h['holds'] == ds_rule(ru, rd))
            key = (h['dimClp'], h['dimCl'], dR)
            dims[key] = dims.get(key, 0) + 1
            row += 'R' if real else ('C' if h['holds'] else '.')
        rows.append('%+7.4f %s' % (ru, row))
    say('\n%s, V-EQ, f = 0.7: complex (a) at %d, real (a) at %d of the points run ; complex (a) = DDS rule at %d ; '
        '(dim Cl\', dim Cl, dim_R Cl_R) seen %s (%.0f s)' % (name, nC, nR, nRule, dims, time.time() - t1))
    for r_ in rows:
        say('   ' + r_)
say('  (R = real and complex (a) hold; C = only complex (a); . = neither; blank = not run)')
say('\ndone %.0f s ; finished (UTC) %s' % (time.time() - T0, time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
