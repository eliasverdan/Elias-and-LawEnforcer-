"""ref_k0.py -- referee checks of the objects and of theorems F2, F3, F5 (own code; no s2_lib).
Usage (from referee_s2/): python ref_k0.py > ref_k0_run1_output.txt
"""
import sys, time
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R

t0 = time.time()
print('ref_k0 started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()), flush=True)
n = R.N1
# ---- 1. objects
l = R.psiR(3, 0)
Dmaj_rec = np.outer(R.Jv(l), l.conj()) + np.outer(l, R.Jv(l).conj())          # fst_check3.majorana_on(l_segre)
H5 = np.outer(R.ev8(3, 0), R.ev8(3, 0))
print('D_M(D5) vs fst_check3 formula: max diff %.1e' % np.max(np.abs(R.majorana_L(H5) - Dmaj_rec)))
# dt_fin's to_menu + beta (re-coded from its text) against dirac_E
def to_menu(Y):
    Z = (Y + R.beta @ Y.conj().T @ R.beta) / 2
    return (Z + R.Jc(Z)) / 2
yk = R.ysm_draw_s2(0)
Y = np.zeros((n, n), complex)
for I in range(4):
    up, dn = (yk[1], yk[3]) if I == 3 else (yk[0], yk[2])
    Y += up * np.outer(R.psiL(I, 0), R.psiR(I, 0).conj()) + dn * np.outer(R.psiL(I, 1), R.psiR(I, 1).conj())
print('dirac_E vs beta . to_menu: max diff %.1e' % np.max(np.abs(R.dirac_E(*yk) - R.beta @ to_menu(Y))))
D = R.D_full(H5, 0.7, yk)
print('D Hermitian %.1e ; [D, J] %.1e ; {D, gamma_F} %.1e' % (np.max(np.abs(D - D.conj().T)),
      np.max(np.abs(R.Jc(D) - D)), np.max(np.abs(D @ R.gF + R.gF @ D))))
Mx = np.array([R.vr(a) for a in R.A_PS])
print('A_PS real dim %d ; order zero max %.1e' % (np.linalg.matrix_rank(Mx, tol=1e-8),
      max(np.linalg.norm(a @ R.Jc(b) - R.Jc(b) @ a) for a in R.A_PS for b in R.A_PS)))
print('J^2 = 1: %.1e ; J gamma_F = -gamma_F J: %.1e' % (np.max(np.abs(R.Cm @ np.conj(R.Cm) - np.eye(n))),
      np.max(np.abs(R.Jc(R.gF) + R.gF))))
# ---- 2. equalizers (K3) and F5
rng1 = np.random.default_rng(1)
yrec = rng1.normal(size=4)
D_dir = sum(1j * yrec[b] * np.kron(R.I8, R.R2.g4[b]) for b in range(4))
O = R.orbits14()
print('\nequalizers: D5 %d (24), E %d (13), fst_check3 D_dir %d (40), dirac_E(T3A r=0) %d (40)' % (
    len(R.first_order_equalizer(R.majorana_L(O['D5']), R.A_PS, R.A_PS)),
    len(R.first_order_equalizer(R.majorana_L(O['E']), R.A_PS, R.A_PS)),
    len(R.first_order_equalizer(D_dir, R.A_PS, R.A_PS)),
    len(R.first_order_equalizer(R.dirac_E(*R.yuk_T3A(0, 0)), R.A_PS, R.A_PS))))
print('\n%-11s %5s %5s %5s %5s %-26s %6s' % ('orbit', 'eqlz', 'comm', 'same', 'stab', 'Takagi', '(6) sh'))
EQ = {}
for k, H in O.items():
    DM = R.majorana_L(H / np.linalg.norm(H))
    eq = R.first_order_equalizer(DM, R.A_PS, R.A_PS)
    cm = R.commutant_in_A(DM, R.A_PS)
    same = np.linalg.matrix_rank(np.array([R.vr(x) for x in eq + cm]), tol=1e-8) == len(eq) == len(cm)
    st = R.stab_dim(DM)
    tk = np.linalg.svd(H, compute_uv=False)
    rk = int(np.sum(tk > 1e-9 * tk[0]))
    ten, six = R.sym_split(H)
    EQ[k] = cm
    print('%-11s %5d %5d %5s %5d %-26s %6.4f' % (k, len(eq), len(cm), same, st, str(np.round(tk[:rk] / tk[0], 3)),
                                               np.linalg.norm(six) ** 2 / np.linalg.norm(H) ** 2))
# ---- 3. F2, F3 numerically: a, b in the M4 ideal
print('\nF2 / F3 checks (random a, b in the M4 ideal; draw 0 and a second Dirac block):')
rng = np.random.default_rng(99)
PR_part = R.proj([R.psiR(I, t) for I in range(4) for t in range(2)])
PR_anti = R.proj([R.Jv(R.psiR(I, t)) for I in range(4) for t in range(2)])
for k, H in O.items():
    worstF2 = 0.0; worstF3 = 0.0; dirac_dep = 0.0; rkmax = 0
    for trial in range(3):
        cm_ = rng.normal(size=32); cm2 = rng.normal(size=32)
        a = sum(c * x for c, x in zip(cm_, R.A_PS[:32])); b = sum(c * x for c, x in zip(cm2, R.A_PS[:32]))
        vals = []
        for yk2 in (R.ysm_draw_s2(0), R.ysm_draw_ref(5)):
            D = R.D_full(H, 0.7, yk2)
            M = PR_anti @ D @ PR_part                          # Majorana block (antiparticle-R <- particle-R)
            alpha = PR_anti @ a @ PR_anti
            bo = R.opp(b)                                      # acts on particles
            beta_ = PR_part @ bo @ PR_part
            Da = D @ a - a @ D
            F2blk = PR_anti @ (Da @ bo - bo @ Da) @ PR_part
            worstF2 = max(worstF2, np.linalg.norm(F2blk - (-alpha @ M @ beta_)) / max(1, np.linalg.norm(F2blk)))
            btil = R.Jc(b)                                     # J b J^-1 (acts on particles)
            beta2 = PR_part @ btil @ PR_part
            Db = D @ b - b @ D
            X = Da @ R.Jc(Db) - R.Jc(Db) @ Da
            F3blk = PR_part @ X @ PR_part
            pred = M.conj().T @ alpha @ M @ beta2 - beta2 @ M.conj().T @ alpha @ M
            worstF3 = max(worstF3, np.linalg.norm(F3blk - pred) / max(1, np.linalg.norm(F3blk)))
            vals.append(F3blk)
        dirac_dep = max(dirac_dep, np.linalg.norm(vals[0] - vals[1]))
    D = R.D_full(H, 0.7, R.ysm_draw_s2(0))
    M = PR_anti @ D @ PR_part
    for c in range(4):
        Pc = R.proj([R.Jv(R.psiR(c, t)) for t in range(2)])
        rkmax = max(rkmax, np.linalg.matrix_rank(M.conj().T @ Pc @ M, tol=1e-10))
    print('  %-11s F2 block = -alpha M beta: %.1e ; F3 block = [M^+ alpha M, beta]: %.1e ; change of F3 block with '
          'the Dirac block: %.1e ; max rank M^+ P_c M = %d ; |M| = %.3f' % (k, worstF2, worstF3, dirac_dep, rkmax,
                                                                            np.linalg.norm(M)))
print('\ndone %.0f s' % (time.time() - t0))
