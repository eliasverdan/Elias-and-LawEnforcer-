"""Indicative estimate for NOTE.md s.1.2 (12 Nov 2026; unregistered, not part of Test HPN).

Question: if the top mass comes through a heavy bidoublet and the light Higgs has a bidoublet share s, the
bidoublet's top Yukawa at v_R is y_t^SM/sqrt(s). Where does it reach sqrt(4 pi)?
One loop: 16 pi^2 dy/dt = y (c y^2 - 8 g3^2 - (9/4)(gL^2 + gR^2)), with the two Yukawa coefficients c = 9/2 and 7 of
BAU-L's indicative running (RESULTS_2026-09-30_testBAU-L, l.361-363). Gauge couplings frozen at v_R, or run at one
loop with b3 = -7, bL = bR = -17/6 (doublets plus one bidoublet). Start values from the record's SM engine at
3.4e10 GeV. Nothing else is modelled; the numbers are orders of magnitude.

usage:  python hpn_note_yukawa_pole.py
"""
import sys, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from scipy.integrate import solve_ivp
import hpn
pe = hpn.pe

MU0 = 3.4e10
K = 16 * math.pi ** 2
OUT = []
def say(s):
    print(s, flush=True)
    OUT.append(s)


def start():
    c = pe.buttazzo_couplings(hpn.MT0, hpn.MH0, hpn.AS0, hpn.MW0)
    s = solve_ivp(pe.sm_rhs, (math.log(hpn.MT0), math.log(MU0)), [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']],
                  args=(2,), **hpn.OPT)
    return float(s.y[1, -1]), float(s.y[2, -1]), float(s.y[3, -1])


def pole(y0, cy, run, g2, g3):
    def rhs(t, v):
        y, a, b = v
        return [y * (cy * y * y - 8 * a * a - 4.5 * b * b) / K,
                (-7 * a ** 3 / K) if run else 0.0,
                (-17.0 / 6.0 * b ** 3 / K) if run else 0.0]
    ev = lambda t, v: v[0] - math.sqrt(4 * math.pi)
    ev.terminal = True
    r = solve_ivp(rhs, (0, 60), [y0, g3, g2], events=ev, rtol=1e-9, atol=1e-12)
    return MU0 * math.exp(r.t_events[0][0]) if len(r.t_events[0]) else None


def main():
    g2, g3, yt = start()
    say('record SM engine at %.1e GeV (two loops): g2 %.4f  g3 %.4f  y_t %.4f' % (MU0, g2, g3, yt))
    for share in (0.02, 0.05, 0.10, 0.25, 0.50):
        y0 = yt / math.sqrt(share)
        cells = []
        for cy in (4.5, 7.0):
            for run in (False, True):
                p = pole(y0, cy, run, g2, g3) if y0 < math.sqrt(4 * math.pi) else MU0
                cells.append('c=%.1f %s %s' % (cy, 'run' if run else 'frozen', 'none below e^60 mu0' if p is None else '%.1e' % p))
        say('bidoublet share %.2f: y0 %.2f ; y = sqrt(4 pi) at (GeV): %s' % (share, y0, ' | '.join(cells)))
    (HERE / 'hpn_note_yukawa_pole_output.txt').write_text('\n'.join(OUT) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
