"""bnl_diag.py -- diagnostics for REPORT_A (outside the frozen rule unless stated):
D-a  absolute one-loop shifts of each N0 colour-singlet doublet (reference MS-bar mu = m, t_R = -4) by piece, the
     N0-common part (mean over all N0 eigenvalues) and the residual (perturbative-control context);
D-b  (15,2,2) fraction |p15(K)|^2 and the broken-SU(4) vector coupling sum_X |[T_X, K]|^2 (X, Z' generators) per doublet,
     octet and (3,2)_{7/6} states: the ordering variable of the vector loop;
D-c  what the brief leaves out: the leading log of the universal tachyonic a2 mass (-mu^2, fixed by the D5 vacuum
     condition with a universal a2 term: mu^2 = d V_tree / d phi_w / phi_w), Delta = (t_R/16pi^2)(-mu^2)
     (sum_e lambda_abee + 2 gamma'_ab), on the same states.
Usage: python bnl_diag.py [tag]"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import bnl_lib as L
import bnl_common as C

tag = sys.argv[1] if len(sys.argv) > 1 else 'run1'
g = C.Dt.G_R
TR = -4.0
YT = C.YT
OUT = {}
t0 = time.time()


def p15(K, nf=3):
    m = 2 * nf
    B = K.reshape(4, m, 4, m).transpose(0, 2, 1, 3).copy()
    avg = sum(B[c, c] for c in range(4)) / 4
    for c in range(4):
        B[c, c] -= avg
    return B.transpose(0, 2, 1, 3).reshape(4 * m, 4 * m)


for arena in ('F', 'V'):
    for Fname, F in C.majorana_matrices():
        for tname, Ynu in C.textures():
            if tname not in ('Ynu=0', 'generic#1', 'T0'):
                continue
            if arena == 'V' and Fname != 'F1_seesaw':
                continue
            Yu, Yd, Ye = C.base_yukawas()
            mats = L.arena_F_mats(Yu, Yd, Ynu, Ye) if arena == 'F' else L.arena_V_mats(Yu, Yd, Ynu, Ye)
            KB = L.orthoK(mats)
            sec = C.sectors(KB)
            mod = L.Model(KB, F, 3, g, math.sqrt(2) * g, math.sqrt(8) * g, phi_w=1.0)
            mod.prepare_loop()
            B = mod.B
            cs, oc, lq = sec['singlet'], sec['octet'], sec['lq76']
            evs, Zs = np.linalg.eigh(cs @ B @ cs.T)
            smax = float(evs.max())
            rel = evs / smax
            sel = (rel <= rel.min() + 1e-3) if arena == 'F' else (rel <= 1e-10)
            N0s = (cs.T @ Zs[:, sel]).T
            m2 = float(mod.MV0[18, 18])
            beta = mod.beta_LL()
            s = L.Scheme('ms', mu2=m2, c=1.5); sV = L.Scheme('ms', mu2=m2, c=5 / 6)
            HS, HV, HF, info = mod.hess_cached(s, sV, 1e-24 * m2)
            f = TR / L.PI16
            pieces = dict(LL_scal_s=f * beta['scal_s'], LL_scal_t=f * beta['scal_t'], LL_vec=f * beta['vec'],
                          LL_ferm=f * beta['ferm'], LL_legs=f * beta['legs'], fin_scal=HS, fin_vec=HV, fin_ferm=HF)
            Ltot = sum(pieces.values())
            Tot = B + Ltot
            lv = C.levels(Tot / smax, KB, N0s, tol=1e-12, rtol=1e-9)
            # D-c: universal tachyonic a2 mass
            Hw = mod.m[L.IW]
            T4 = float(np.real(np.trace((Hw.conj().T @ Hw) @ (Hw.conj().T @ Hw))))
            mu2 = T4 / (2 * g ** 2)                       # V_H = T4 phi^4 /(8 g^2) -> mu^2 = T4/(2 g^2) at phi_w = 1
            Q2s = mod.lambda2_coeff()['scal']
            tad = (TR / L.PI16) * (-mu2) * (Q2s + 2 * mod.gamD)
            G15 = L.gram(np.array([p15(k) for k in KB]))
            # broken-SU(4) coupling: generators that do not annihilate the D5 vev (leptoquark X and B-L)
            H0 = mod.HU[L.IW]
            Xc = np.zeros((len(KB), len(KB)))
            for gi, gen in enumerate(mod.gens):
                if gen[1] != 0:
                    continue
                if np.linalg.norm(L.dM(gen, H0)) < 1e-12:
                    continue
                dk = L.dK(gen, KB)
                Xc += L.gram(dk)
            rows = []
            for x in lv:
                V = x['vecs']
                ex = lambda P: float(np.trace(V @ P @ V.T) / len(V) / smax)
                rows.append(dict(level=round(x['level'], 6), ytt=round(x['ytt'], 4), ybb=round(x['ybb'], 4), ytautau=round(x['ytautau'], 4),
                                 frac15=round(float(np.trace(V @ G15 @ V.T) / len(V)), 4),
                                 X_coupling=round(float(np.trace(V @ Xc @ V.T) / len(V)), 4),
                                 pieces={k: round(ex(P), 6) for k, P in pieces.items()},
                                 a2_tadpole_LL=round(ex(tad), 5)))
            col = {}
            for nm, cc in (('octet', oc), ('lq76', lq)):
                e_tot = np.linalg.eigvalsh(cc @ Tot @ cc.T) / smax
                e_tad = np.linalg.eigvalsh(cc @ (Tot + tad) @ cc.T) / smax
                col[nm] = dict(min_tot=round(float(e_tot.min()), 6), frac15=round(float(np.mean(np.diag(cc @ G15 @ cc.T))), 4),
                               X_coupling_range=[round(float(np.linalg.eigvalsh(cc @ Xc @ cc.T).min()), 4), round(float(np.linalg.eigvalsh(cc @ Xc @ cc.T).max()), 4)],
                               min_with_a2_tadpole=round(float(e_tad.min()), 5))
            # N0 common mode
            allN0 = np.concatenate([np.linalg.eigvalsh(N0s @ Ltot @ N0s.T), np.linalg.eigvalsh(oc @ Ltot @ oc.T), np.linalg.eigvalsh(lq @ Ltot @ lq.T)]) / smax
            lvt = C.levels((Tot + tad) / smax, KB, N0s, tol=1e-12, rtol=1e-9)
            OUT['%s|%s|%s' % (arena, tname, Fname)] = dict(smax=smax, m2=m2, mu2_universal_a2=mu2, mu2_over_smax=mu2 / smax,
                                                         doublets=rows, coloured=col,
                                                         N0_loop_shift_mean=round(float(allN0.mean()), 5),
                                                         N0_loop_shift_residual_max=round(float(np.max(np.abs(allN0 - allN0.mean()))), 5),
                                                         with_a2_tadpole_lowest=[(round(x['level'], 5), round(x['ytt'], 3), round(x['ybb'], 3), round(x['ytautau'], 3)) for x in lvt])
            print(arena, tname, Fname, json.dumps(OUT['%s|%s|%s' % (arena, tname, Fname)], default=float), '%.0f s' % (time.time() - t0), flush=True)
            (HERE / ('bnl_diag_%s.json' % tag)).write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
print('DONE %.0f s' % (time.time() - t0), flush=True)
