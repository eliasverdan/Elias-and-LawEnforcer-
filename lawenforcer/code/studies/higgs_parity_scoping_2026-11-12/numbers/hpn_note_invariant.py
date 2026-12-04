"""Check for NOTE.md s.2 and the 12 Nov notes in SPEC J2 and the obstruction audit s.2 (unregistered, not Test HPN).

Statement checked: for a left-right content with 3 b_L - 2 b_3 - b_{B-L} = 0 (one-loop coefficients above m_R, B-L in
the SU(4) normalisation, b_L = b_R), the scale m_R at which g3 = g_{B-L} = g_L = g_R can meet at one higher scale
does not depend on that higher scale or on the rest of the content at one loop. It is the zero of
5/alpha1 - 9/alpha2 + 4/alpha3 in the Standard Model running (alpha1 in the SU(5) normalisation).
Reason: alpha1^-1 = (3/5) alphaR^-1 + (2/5) alpha~^-1 at m_R, so 5/alpha1 - 9/alpha2 + 4/alpha3
= -2 (3/alphaL - 2/alpha3 - 1/alpha~), and the bracket does not run above m_R when the invariant vanishes.

Engines: the record's SM engine (pt_engine.py) through hpn.py; the b-vectors from the record's two-step machinery.

usage:  python hpn_note_invariant.py
"""
import sys, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import hpn
pe = hpn.pe

OUT = []
def say(s):
    print(s, flush=True)
    OUT.append(s)


def combo(mu, loops):
    c = pe.buttazzo_couplings(hpn.MT0, hpn.MH0, hpn.AS0, hpn.MW0)
    y0 = [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']]
    s = solve_ivp(pe.sm_rhs, (math.log(hpn.MT0), math.log(mu)), y0, args=(loops,), **hpn.OPT)
    a = lambda g: 4 * math.pi / g ** 2
    return 5 * a(s.y[0, -1]) - 9 * a(s.y[1, -1]) + 4 * a(s.y[2, -1])


def main():
    say('invariant 3 b_L - 2 b_3 - b_BL of the left-right contents (b ordered b3, bL, bR, b_BL):')
    rows = [('HP doublets, no bidoublet (chi_R + chi_L)', hpn.C_HP['b'])]
    for name, C in hpn.ns['CONTENTS'].items():
        rows.append((name, C['b']))
    for name, b in rows:
        say('  %-70s b = (%.4f, %.4f, %.4f, %.4f)   invariant %+.4f'
            % (name[:70], b[0], b[1], b[2], b[3], 3 * b[1] - 2 * b[0] - b[3]))
    say('')
    say('zero of 5/alpha1 - 9/alpha2 + 4/alpha3 in the Standard Model running (M_t %.2f, M_h %.2f, alpha_s %.4f):'
        % (hpn.MT0, hpn.MH0, hpn.AS0))
    for loops in (1, 2):
        r = brentq(lambda t: combo(math.exp(t), loops), math.log(1e8), math.log(1e13))
        say('  SM running at %d loop(s): mu = %.4e GeV' % (loops, math.exp(r)))
    say('')
    say('three-coupling points from the registered run (hpn_run1_output.txt), for comparison:')
    say('  one loop:  v_R = 1.386e10 GeV for the doublet content and for the record content (M_C 9.434e16, 5.683e15)')
    say('  two loops: v_R = 3.415e10 GeV (doublet content, M_C 3.033e16), 3.236e10 GeV (record content, M_C 2.315e15)')
    (HERE / 'hpn_note_invariant_output.txt').write_text('\n'.join(OUT) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
