"""ref_misc.py -- referee checks (own code): K4's analytic point; A_PS residual dims for a few orbits (frozen headline,
one draw); V-EQF (deviation D2): [D, A_EQF] = 0; the A_PS f = 0 grid point r_u = r_d = 0 (K2a).
Usage (from referee_s2/): python ref_misc.py > ref_misc_run1_output.txt
"""
import sys, time
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R

T0 = time.time()
say = lambda *a: print(*a, flush=True)
say('ref_misc started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
n = R.N1
O = R.orbits14()
# K4 / K2a: A_PS, f = 0, r_u = r_d = 0
h = R.hodge_ref(R.D_full(None, 0.0, R.yuk_T3A(0.0, 0.0)), R.A_PS)
say('K4/K2a: A_PS, f = 0, r = 0: dim Cl %d, dim Cl\' %d (direct %d), comps %s, (b\') %.1e, r2 %.1e -> (a) holds %s'
    % (h['dimCl'], h['dimClp'], h['dimClp_direct'], h['comps'], h['bprime'], h['r2'], h['holds']))
h = R.hodge_ref(R.D_full(None, 0.0, R.yuk_T3A(0.2, 0.6)), R.A_PS)
say('        A_PS, f = 0, (0.2, 0.6): dim Cl %d, dim Cl\' %d, (b\') %.1e, r2 %.2e -> (a) holds %s'
    % (h['dimCl'], h['dimClp'], h['bprime'], h['r2'], h['holds']))
# V-EQF: equalizer of the full D_F; does it commute with D?
for name in ('D5', 'CB', 'T(23)', 'E'):
    for k in range(2):
        D = R.D_full(O[name], 0.7, R.ysm_draw_s2(k))
        Af = R.first_order_equalizer(D, R.A_PS, R.A_PS)
        Aeq = R.commutant_in_A(R.majorana_L(O[name] / np.linalg.norm(O[name])), R.A_PS)
        inside = np.linalg.matrix_rank(np.array([R.vr(x) for x in Aeq + Af]), tol=1e-8) == len(Aeq)
        cm = max(np.linalg.norm(D @ a - a @ D) for a in Af) if Af else 0.0
        say('V-EQF %-6s draw %d: dim A_EQF %2d (inside A_EQ: %s); max |[D, a]| over its basis %.1e'
            % (name, k, len(Af), inside, cm))
# frozen headline: A_PS residual dims for a few orbits at S2 draw 0, f = 0.7
for name in ('CB', 'T(23)', 'T(01)'):
    t1 = time.time()
    D = R.D_full(O[name], 0.7, R.ysm_draw_s2(0))
    h = R.hodge_ref(D, R.A_PS)
    say('A_PS %-6s f 0.7 draw 0: (dim Cl\', dim Cl) = (%d, %d) [direct %d]; r1 %.3f r2 %.3f ; (a) %s (%.0f s)'
        % (name, h['dimClp'], h['dimCl'], h['dimClp_direct'], h['r1'], h['r2'], h['holds'], time.time() - t1))
# robustness of the real closure: generators of round-off size are dropped (drop_rel), the rest normalised
say('\nreal-closure robustness (coordinate closure with near-zero generators dropped at two thresholds):')


def locus_real(j):
    r = np.random.default_rng(9000 + j)
    return tuple(r.normal(size=4))


CASES = [('D5', O['D5'], R.ysm_draw_s2(0)), ('CB', O['CB'], R.ysm_draw_s2(0)), ('D5', O['D5'], R.ysm_draw_ref(1)),
         ('CB', O['CB'], R.ysm_draw_ref(1)), ('D5', O['D5'], locus_real(0)), ('CB', O['CB'], locus_real(0)),
         ('D5', O['D5'], locus_real(1)), ('D5', O['D5'], R.yuk_T3A(0.2, 0.6)), ('CB', O['CB'], R.yuk_T3A(0.2, 0.6)),
         ('D5', O['D5'], R.yuk_T3A(-0.5, 2.0)), ('D5', O['D5'], R.yuk_T3A(1.0, 0.6)),
         ('E', O['E'], R.ysm_draw_s2(0)), ('S8', O['S8'], R.ysm_draw_s2(0)),
         ('D5', O['D5'], (0.8 + 0.3j, 1.1 - 0.4j, abs(0.8 + 0.3j) * np.exp(2.0j), 0.5 + 0.7j)),
         ('D5', O['D5'], (0.8 + 0.3j, 1.1 - 0.4j, 0.6 - 0.2j, abs(1.1 - 0.4j) * np.exp(1.0j)))]
for name, H, yk in CASES:
    A = R.commutant_in_A(R.majorana_L(H / np.linalg.norm(H)), R.A_PS)
    D = R.D_full(H, 0.7, yk)
    h = R.hodge_ref(D, A)
    nr = sorted(np.linalg.norm(g) for g in h['gens'])
    gmax = nr[-1]
    small = [x / gmax for x in nr if x / gmax < 1e-6]
    mid = [x / gmax for x in nr if 1e-14 < x / gmax < 1e-6]
    out = []
    for dr in (1e-8, 1e-6):
        Qr, inf = R.real_closure_in(h['Q'], h['gens'], n, drop_rel=dr)
        out.append('drop %.0e: dim_R %d (dropped %d; gaps %.1e / %.1e; gens outside Cl %.1e)' % (
            dr, Qr.shape[0], inf['n_dropped'], inf['acc_min'], inf['rej_max'], inf['gens_outside_Cl']))
    say('  %-3s y = %s: (dim Cl\', dim Cl) (%d, %d), complex (a) %s ; generator norms/max below 1e-6: %d (max %.1e) ; '
        'between 1e-14 and 1e-6: %d ; %s' % (name, np.round(np.array(yk, dtype=complex), 3).tolist(), h['dimClp'],
                                           h['dimCl'], h['holds'], len(small), max(small) if small else 0.0,
                                           len(mid), ' | '.join(out)))
say('done %.0f s ; finished (UTC) %s' % (time.time() - T0, time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
