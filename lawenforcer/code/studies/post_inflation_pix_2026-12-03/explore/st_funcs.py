"""PRE-FREEZE function test (disclosed): spread, var_below, thermal_history, trh_ceiling, n_obs on the selftest E 0.42 background."""
import sys, math, pathlib, time
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import pix
MR = pix.sm_setup(); np = pix.np
bg = pix.load_bg('E', 0.42)
t = time.time()
sp = pix.spread(bg, 0.164)
He = sp['H_end']
print('spread sec', round(time.time() - t, 1), 'H_end', He, 'g', sp['g'])
print('P(x) first/last', sp['P'][0], sp['P'][-1], 'tilt', math.log(sp['P'][1] / sp['P'][0]) / math.log(sp['x'][1] / sp['x'][0]))
print('sigma_BD/H_end', math.sqrt(pix.var_below(sp, 1.0)) / He, 'x<0.3', math.sqrt(pix.var_below(sp, 0.3)) / He)
print('S0', math.sqrt(3 / (8 * math.pi ** 2 * 12 * 0.164)))
for m in ('TI', 'TD', 'T0'):
    th = pix.thermal_history(He, 1e10, 3.705 * He, m)
    print(m, 'T_peak', th['T_peak'], 'N_peak', th['N_peak'], 'T_inst_max', th['T_inst_max'], 'T_eff(N=2)', float(np.interp(2, th['N'], th['T'])))
print('ceil', pix.trh_ceiling(He), 'N_obs(1e10)', pix.n_obs(0.42 * MR, He, 1e10), 'N_obs(1e8)', pix.n_obs(0.42 * MR, He, 1e8))
