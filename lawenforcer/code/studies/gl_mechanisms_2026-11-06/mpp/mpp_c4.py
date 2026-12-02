"""Test MPP control C4 (protocol s.4): the s.3 crossing finder, started at GL-W's L_c with lambda_N = 1e4 cN, must
reproduce glw.point's mu* and M_WR to 1e-6 (combo (1e-5, H), F'(0.5)). Also checks GLW('rlp') runs with the fits."""
import sys, json, math
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import mpp_lib as P
print('sha', P.assert_frozen(), flush=True)
W = P.L.GLW('sigma')
d = json.load(open(P.GLM / 'glw' / 'glw_windows.json'))
row = [r for r in d['rows'] if r['case'] == [1e-05, 'H'] and r['fit'] == "F':0.5"][0]
Lc = row['window']['L_c']
su, info = W.up(1e-5, 'H', P.L.fit_by_label("F':0.5"), 3e16)
ref = W.point(su, Lc, 1e4)
sd = P.down(W, su, Ltop=Lc, c0=1e4 * W.S.cN)
r = P.crossing(W, sd, su, math.log(Lc))
d1 = abs(r['mustar'] / ref['mustar'] - 1); d2 = abs(r['MWR'] / ref['MWR'] - 1)
print('C4 mu* rel %.2e  MWR rel %.2e -> %s' % (d1, d2, 'PASS' if max(d1, d2) < 1e-6 else 'FAIL'), flush=True)
W2 = P.L.GLW('rlp')
su2, ok2 = P.up(W2, 0.3, 'H', P.L.fit_by_label('F:0.5'))
print('rlp up-run to Mbar_Pl admissible', ok2, 'K', W2.S.K, flush=True)
