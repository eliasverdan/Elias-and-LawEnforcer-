"""Pre-freeze check (synthetic targets only): can data-like plants be constructed under the revised rule
(log-space masses, ratios within x3, |sin delta_CKM| > 0.3, thetabar = 0)? Uses the protocol's plant seeds 9111, 9211."""
import sys, time, pathlib, multiprocessing as mp
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / 'scripts'))
import ty_common as T
import mf_common as M
import mf_controls as C
import numpy as np
if __name__ == '__main__':
    m = M.ModelMF(**C.PRIMARY)
    with mp.Pool(11) as pool:
        for o, s in (('NO', 9111), ('IO', 9211)):
            t = time.time()
            p = C.plant_fit(pool, m, T.data_at(T.MR, o, 'SK'), s, o)
            if p is None:
                print(o, s, 'NONE constructed in 4 attempts, %.0f s' % (time.time() - t), flush=True)
                continue
            v = p[1]['vals']; mm = m.matrices(p[0])
            print(o, s, 'attempt %d, loose chi2 %.1f, %.0f s' % (p[2], p[3], time.time() - t), flush=True)
            print('   u/t %.1e c/t %.1e d/b %.1e s/b %.1e e/tau %.1e mu/tau %.1e ; s12 %.3f s23 %.4f s13 %.5f dCKM %.2f ; thetabar %.1e ; tau %.3f%+.3fi'
                  % (v[0]/v[2], v[1]/v[2], v[3]/v[5], v[4]/v[5], v[6]/v[8], v[7]/v[8], v[9], v[10], v[11], v[12], mm['thbar'],
                     p[0][m.i_tau], p[0][m.i_tau+1]), flush=True)
