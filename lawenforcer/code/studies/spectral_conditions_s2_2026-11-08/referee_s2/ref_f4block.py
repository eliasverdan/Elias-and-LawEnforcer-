"""ref_f4block.py -- does F4 (the f = 0 failure of (b) on A_PS) survive every Majorana block? (own code)
Claim checked: for a in the M4 ideal and b in the H_L ideal, [D_M, b] = 0 for every Majorana block (D_M touches only
the right-handed sectors), so the particle/antiparticle block-diagonal part of [[D, a], J [D, b] J^-1] does not depend
on the Majorana block. If it is nonzero at f = 0, (b) fails for every Majorana block, factorised or not.
Usage (from referee_s2/): python ref_f4block.py > ref_f4block_run1_output.txt
"""
import sys, time
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R

say = lambda *a: print(*a, flush=True)
say('ref_f4block started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
n = R.N1
PL4 = (np.eye(4) + R.R2.chi4) / 2
M4id = R.A_PS[:32]
HL = [R.R2.pi_CC(np.zeros((8, 8)), PL4 @ e @ PL4) for e in R.R2.E4]
Mx = np.array([R.vr(x) for x in HL])
u, s, vt = np.linalg.svd(Mx, full_matrices=False)
HL = [R.unvr(v, n) for v in vt[:int(np.sum(s > 1e-10 * s[0]))]]
say('H_L ideal: real dim %d' % len(HL))
O = R.orbits14()
rng = np.random.default_rng(5)
Hrand = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hrand = Hrand + Hrand.T
O['random generic block'] = Hrand
worst_comm = max(np.linalg.norm(R.majorana_L(H / np.linalg.norm(H)) @ b - b @ R.majorana_L(H / np.linalg.norm(H)))
                 for H in O.values() for b in HL)
say('max |[D_M(H), b]| over the 14 orbits + a random block, b in the H_L ideal: %.1e' % worst_comm)


def blockdiag_part(X):
    return R.P_part @ X @ R.P_part + R.P_anti @ X @ R.P_anti


for lab, yk in (('S2 draw 0', R.ysm_draw_s2(0)), ('ref draw 0', R.ysm_draw_ref(0)), ('ref draw 1', R.ysm_draw_ref(1)),
                ('r = 0 (pure (1,2,2))', R.yuk_from_ps(0.8 + 0.3j, 0.0, 0.4 - 0.2j, 0.0))):
    vals = []
    for H in (None, O['D5'], O['CB'], O['S8'], Hrand):
        for f in ((0.0,) if H is None else (0.7, 5.0)):
            D = R.D_full(H, f, yk)
            m = 0.0
            for a in M4id:
                Da = D @ a - a @ D
                for b in HL:
                    Db = D @ b - b @ D
                    X = Da @ R.Jc(Db) - R.Jc(Db) @ Da
                    m = max(m, np.linalg.norm(blockdiag_part(X)))
            vals.append(m)
    say('  %-22s max block-diagonal |[[D,a], J[D,b]J^-1]| (a in M4, b in H_L): f = 0: %.3e ; D5 f 0.7/5: %.3e %.3e ; '
        'CB: %.3e %.3e ; S8: %.3e %.3e ; random block: %.3e %.3e' % ((lab,) + tuple(vals)))
say('done (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
