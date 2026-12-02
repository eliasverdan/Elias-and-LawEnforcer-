# Referee job g06 (Q9): the engine's own type-II coefficient at K1, recomputed with own formulas at the matching scale.
# phi = n + t r + d: the Delta_L tadpole is (1/2) V'''(n)[r, r, .]_L t^2 = (V''(r) n)_L t^2 (exact for a quartic; the
# builder's read-out takes a second difference of the gradient), d_L = -H_L^-1 T_L. With the engine's Yukawa matrices:
# M_L = f Y_f(d)[nu, nu], M_R = f Y_f(n)[nu^c, nu^c], m_D = (y Y_y(r) + s Y_s(r))[nu, nu^c], rho = M_L M_R / m_D^2,
# c = -rho lam_L / f^4 with lam_L the six-fold Delta_L level; compared with ln(Lb^2 / m_R^2) / (32 pi^2).
# The positions of nu and nu^c in the 16 (6 and 14) are taken from GL-JN's read-out and are checked here only by
# the size of the entries (the largest entries of Y_f(n) and of the Dirac matrix along r).
import math, json, time, importlib
import rg2_lib as RL2
importlib.reload(RL2)
t0 = time.time()
d = RL2.stored('S2_c1_it1.json'); fb = d['final_boundary']; fin = d['final']
RL2.restore(); st = RL2.setting(d['f_in'])
try:
    r = HE.evaluate(R, RL2.boundary(R, fb), fb['y'], fb['s'], want_gw=True)
    S = R.S; C = S.C; n = S.nD5
    tm = math.log(st.mend)
    c = np.asarray(r['c_m']); g, fam = R.hs.unpack(r['su'].sol(tm)); f3 = fam[2]
    li = RL2.light_own(R, c, 1); rdir = li['r']
    sl = slice(C.off['L'], C.off['L'] + 2 * C.nc['L'])
    Hr = np.tensordot(c, np.array(S.M.B.hess(rdir)), axes=1); Hr = 0.5 * (Hr + Hr.T)
    TL = (Hr @ n)[sl]
    HL = li['Vpp'][sl, sl]
    w, U = np.linalg.eigh(HL)
    dL = -np.linalg.solve(HL, TL)
    dd = np.zeros(C.n); dd[sl] = dL
    ys = S.M.ys
    Yn = ys['f'](n); Yd = ys['f'](dd); YD = f3['y'] * ys['y'](rdir) + f3['s'] * ys['s'](rdir)
    iR = [int(x) for x in np.unravel_index(int(np.argmax(np.abs(Yn))), Yn.shape)]
    iD = [int(x) for x in np.unravel_index(int(np.argmax(np.abs(YD))), YD.shape)]
    iL = [int(x) for x in np.unravel_index(int(np.argmax(np.abs(Yd))), Yd.shape)]
    log('largest entry of Y_f(n) at', iR, abs(Yn[iR[0], iR[1]]), '; of Y_f(d) at', iL, abs(Yd[iL[0], iL[1]]),
        '; Dirac entries (0,8) t', abs(YD[0, 8]) * math.sqrt(2), '(6,14) nu', abs(YD[6, 14]) * math.sqrt(2),
        '(1,9) b', abs(YD[1, 9]) * math.sqrt(2), '(7,15) tau', abs(YD[7, 15]) * math.sqrt(2))
    MR_ = f3['f'] * Yn[14, 14]; ML = f3['f'] * Yd[6, 6]; mD = YD[6, 14]
    rho = ML * MR_ / mD ** 2
    lamL = float(w[0])
    c_eng = -rho * lamL / f3['f'] ** 4
    c_LL = math.log(HE.LB ** 2 / st.mend ** 2) / (32 * math.pi ** 2)
    t2 = fin['typeII']['at_mR']
    log(f"own: lam_L {lamL:.10f} (six-fold: {[round(float(x), 8) for x in w[:7]]}), |T_L| {np.linalg.norm(TL):.6e}, share of the "
        f"six-fold level {float(np.linalg.norm(U[:, :6].T @ TL) ** 2 / np.linalg.norm(TL) ** 2):.6f}, rho {rho}, c {c_eng}, "
        f"log {c_LL:.6f}, ratio {float(np.real(c_eng)) / c_LL:.6f}")
    log(f"builder stored: c_eng {t2['c_eng']}, ratio {t2['ratio']}, lamL {t2['lamL_six']}, TL_norm {t2['TL_norm']}")
    RL2.dump(OUT / f'g06_typeII_k1_run{RUN}.json', dict(lamL=lamL, c_eng=[float(np.real(c_eng)), float(np.imag(c_eng))],
                                                       c_LL=c_LL, ratio=float(np.real(c_eng)) / c_LL, stored=t2,
                                                       idx=dict(R=iR, D=iD, L=iL)))
finally:
    RL2.restore()
log(f'g06 done in {time.time() - t0:.0f} s')
