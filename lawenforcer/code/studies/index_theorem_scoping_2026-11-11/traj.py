"""Trajectories of m = c/b beyond r* for real mu <= 0 (AdS), against m_p = -2f/(p+4f) and -1/3."""
import numpy as np
import ads_beyond as ab
for (s, rh) in [(1, 1.0), (1, 0.3), (1, 0.6), (0, 1.0)]:
    m_, f = ab.setup(s, rh); rs = 1.5 * m_
    print('s=%d rh=%.1f r*=%.3f' % (s, rh, rs))
    for mu in (0.0, -0.3, -3.0, -30.0):
        row = []
        for R in rs * np.array([1.02, 1.1, 1.3, 1.6, 2.0, 3.0, 5.0, 10.0]):
            b, c = ab.solve_bc(mu, s, rh, R)
            fR = f(R); p = R * (2 * s * R + m_ / R ** 2)
            mm = (c / b).real; mp = -2 * fR / (p + 4 * fR)
            W = R * (1 + 3 * mm) / (fR + (p / 2 + 2 * fR) * mm)
            row.append('%9.3g(%6.3f)%s' % (mm, mp, '+' if W > 0 else '-'))
        print('  mu=%6.1f  m(m_p)signW at R/r*=1.02..10: ' % mu + ' '.join(row))
