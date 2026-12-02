# Claim (5) where the zero-quartic run hits a one-loop pole above m_R: evaluate at the lowest reliable scales instead.
import numpy as np
import rge
from rge import pattern, MR
for Lb in [2.435e18]:
    for pat, fm in [('D', 0.3), ('D', 0.5681), ('S', 1e-5)]:
        run = rge.Run(Lb, 0.0, pattern(pat, fm), tmin=0.0)
        reached = run.tend <= 1e-9
        ts_list = [0.0] if reached else []
        if not reached:
            # scales at which max|c| = 0.1, 1 (well before the pole)
            tt = np.linspace(run.tb, run.tend, 4000)
            mx = np.array([np.max(np.abs(run.c(t))) for t in tt])
            for thr in (0.3,):
                i = np.argmax(mx > thr); ts_list.append(tt[i])
        for t in ts_list:
            c = run.c(t)
            res = rge.global_search(c, n_random=30, n_each=2, seed=3)
            v, nm, x = res[0]
            print("Lb=%.3e %s f=%g: run %s (ended t=%.3f, mu=%.3e); at mu=%.3e (max|c|=%.2f): min V4 = %.4e D5=%s frac->D5 %.2f %s" % (
                Lb, pat, fm, 'reached m_R' if reached else 'HIT ONE-LOOP POLE ABOVE m_R', run.tend, MR*np.exp(run.tend), MR*np.exp(t), np.max(np.abs(c)), v, rge.is_D5(x),
                np.mean([rge.is_D5(xx) for _, _, xx in res]), '' if rge.is_D5(x) else rge.fmt_desc(x)), flush=True)
print("DONE")
