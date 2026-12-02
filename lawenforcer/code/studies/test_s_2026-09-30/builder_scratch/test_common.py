_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math, time
sys.path.insert(0, str(_REPO / "code/scripts"))
import tss_common as T
import numpy as np
import mpmath as mp
mp.mp.dps = 40

d = T.su4_character_dT()
print('dT', d)
tab = T.content_table(d['adj'], d['fund'])
print('table', tab)
db0 = -22 / 6 * d['adj'][0] + 2 / 6 * 4 * d['fund'][0]
print('db0 from table', db0)
t0 = time.time()
coefs = T.tower_coefs()
zeta = {}
for key, (co, nu0, c0) in coefs.items():
    if key[0] == 's5':
        continue
    zeta[key] = T.zeta_closed(co, nu0, c0)
print('zeta closed done %.1fs' % (time.time() - t0))
for k, v in zeta.items():
    print(k, mp.nstr(v[0], 12), mp.nstr(v[1], 18))
tk, lnmuR, tot = T.t_k_from(zeta, tab, db0)
print('t_K declared = %s ; ln muR = %s ; sum = %s' % (mp.nstr(tk, 15), mp.nstr(lnmuR, 15), mp.nstr(tot, 15)))
tk2, _, _ = T.t_k_from(zeta, tab, -11.0, include=('V', 'A'))
print('t_K pure gauge = %s' % mp.nstr(tk2, 15))
# scalar towers only
print('t_K scalar = %s' % mp.nstr(mp.e ** ((zeta[('s', 0)][1] - zeta[('s', 1)][1]) / 2) / mp.sqrt(3), 15))
# RGE b for LR-chi
ch = T.Chain('tree')
print('b LR-chi', ch.b, 'b3 - bt', ch.b[0] - ch.b[3])
# GT table vs direct
gt0 = T.gt_s3_table(0, 20); gt1 = T.gt_s3_table(1, 20)
ok0 = all(gt0.get(l * (l + 2)) == [T.s3_scalar_mult(l, c) for c in range(3)] for l in range(1, 20))
ok1 = all(gt1.get((k + 1) ** 2) == [T.s3_coexact_mult(k, c) for c in range(3)] for k in range(1, 20))
print('GT agrees scalar', ok0, 'coexact', ok1)
# T3 level-1 forms
m, q, g, Hm, Gx, r = T.xblock_model()
tw = T.X_TWISTED_16
Ht, Gt = Hm[np.ix_(tw, tw)], Gx[np.ix_(tw, tw)]
gv = []
X0 = T.unpack(q)[2]
for Tg in T.lq_generators():
    vec = T.pack(np.zeros((2, 2), complex), np.zeros((4, 4), complex), 1j * Tg @ X0)[24:40]
    gv.append(vec[tw])
Tm = np.array(gv).T
print('Ht T max', np.max(np.abs(Ht @ Tm)), ' G(T, shape) max', np.max(np.abs(Tm.T @ Gt[:, [tw.index(k) for k in T.X_SHAPE_16]])))
print('T^T G T', np.round(Tm.T @ Gt @ Tm, 10))
for lam in (2.0 * 1.0 * T.SIGMA_HI, 2.0):
    for gg in (0.0, 0.5, 2.0):
        for xi in (0.5, 1.0, 2.0):
            M, K, Mv, Mgh = T.level1_forms(Ht, Gt, Tm, lam, gg, xi)
            ev, nn, rr = T.gen_eig(M, K)
            print('lam %.4f g %.2f xi %.1f: scalars %s | vec %s | gh %s' % (lam, gg, xi, np.round(ev, 6), np.round(np.linalg.eigvalsh(Mv), 6), np.round(np.linalg.eigvalsh(Mgh), 6)))
# P_U card synthetic
res = T.pu_card(hol_phase_BL=False)
print('P_U synthetic holds', res['holds'], res['checks'])
print('S-lin synthetic', T.slin_count(np.array([-1, -1, 1, 1], complex))['n_negative'])
