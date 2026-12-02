"""Builder scratch (Test S-nu, 13 Oct 2026): the M_WR-dependent leptogenesis INPUTS at the proposed grid points.

Computes, with DIP's own functions (scripts/dip_common.py, imported unchanged; SM two-loop trajectory of pt_engine):
  g_R(M) = g_2^SM(M), y_t^SM(M), s(M) (one-loop Yukawa-ratio running), eta(M) (one-loop SM Weinberg running to M_Z),
  m_D(M) = (r_u s m_t, r_c s m_t, m_t), m_t = y_t 246.22/sqrt2 (DIP's t0_dirac), w = sqrt2 M/g_R (carrier M2), and
  cap = f_max w (f_max held at DIP's B3 value),
first at m_R (to check that DIP's derivation reproduces the frozen Test BAU inputs IN of scripts/bau_common.py), then at
the grid M_k = m_R 1.25^-k, k = 0..7.  Cross-check: g_2 and the one-loop y_t of Test S's chain (tss_common.Chain).

INPUTS ONLY: no leptogenesis, no heavy spectrum, no mu_*, no sigma.  Output: grid_inputs_output.txt (this directory)."""
import sys
import math
import pathlib

SCRIPTS = pathlib.Path(__file__).resolve().parents[3] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_common as D          # noqa: E402  (pt_engine first: numpy from _deps)
import bau_common as B          # noqa: E402
import tss_common as T          # noqa: E402

np = B.np
OUT = pathlib.Path(__file__).resolve().parent / 'grid_inputs_output.txt'
lines = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    lines.append(s)


def rel(a, b):
    return abs(float(a) - float(b)) / abs(float(b))


traj = D.SMTraj(loops=2)
pr = D.parity_root(traj)
say('DIP parity root: tR = %r, exp(tR) = %r ; IN[mR] = %r ; rel %.2e' % (pr['tR'], pr['mR'], B.IN['mR'],
                                                                        rel(pr['mR'], B.IN['mR'])))
say('log(IN[mR]) - tR = %.3e' % (math.log(B.IN['mR']) - pr['tR']))


def derive(M, t=None):
    t = math.log(M) if t is None else t
    g1, g2, g3, yt, lam = [float(v) for v in traj(t)]
    s = D.yt_suppression(traj, t)
    eta = D.eta_factor(traj, t, 'MZ')
    _, mD = D.t0_dirac(dict(yt=yt, s=s), np.eye(3))
    w = D.carrier_w(M, g2, 'M2')
    cap = B.IN['fmax'] * w
    return dict(M=M, g2=g2, yt=yt, s=s, eta=eta, MD=[float(x) for x in mD], w=w, cap=cap)


say('\n== DIP derivation at m_R against the frozen Test BAU inputs (bau_common.IN) ==')
for tag, t in (('t = tR (DIP root)', pr['tR']), ('t = log(IN[mR])', None)):
    d = derive(B.IN['mR'], t)
    say('%s:' % tag)
    say('  w   %r  IN %r  rel %.2e' % (d['w'], B.IN['w'], rel(d['w'], B.IN['w'])))
    say('  eta %r  IN %r  rel %.2e' % (d['eta'], B.IN['eta'], rel(d['eta'], B.IN['eta'])))
    for i in range(3):
        say('  MD[%d] %r  IN %r  rel %.2e' % (i, d['MD'][i], B.IN['MD'][i], rel(d['MD'][i], B.IN['MD'][i])))
    say('  cap = fmax w %r  IN %r  rel %.2e' % (d['cap'], B.IN['cap'], rel(d['cap'], B.IN['cap'])))
    say('  g_R = sqrt2 M/w %r ; bau_common G_R %r ; rel %.2e' % (math.sqrt(2) * B.IN['mR'] / d['w'], B.G_R,
                                                                  rel(math.sqrt(2) * B.IN['mR'] / d['w'], B.G_R)))
say('  fmax * IN[w] = %r vs IN[cap] = %r (rel %.2e)' % (B.IN['fmax'] * B.IN['w'], B.IN['cap'],
                                                          rel(B.IN['fmax'] * B.IN['w'], B.IN['cap'])))

say('\n== grid M_k = m_R 1.25^-k (inputs only) ==')
chain = T.Chain('MSbar', loops=2)
rows = []
for k in range(8):
    M = B.IN['mR'] * 1.25 ** (-k)
    d = derive(M)
    ysm = chain.run_sm(M)
    rows.append(d)
    say('k %d M %r' % (k, M))
    say('   g2 %r (Test S chain %r, rel %.1e) ; yt %r (chain one-loop yt %r, rel %.1e)'
        % (d['g2'], float(ysm[1]), rel(ysm[1], d['g2']), d['yt'], float(ysm[3]), rel(ysm[3], d['yt'])))
    say('   s %r ; eta %r ; MD %r' % (d['s'], d['eta'], d['MD']))
    say('   w %r ; cap %r ; cap/M %.6f ; T_g %r ; T_g/1.4 %r ; H2 scaled T_RH %r'
        % (d['w'], d['cap'], d['cap'] / M, M / 13.0, M / 13.0 / 1.4, 1e12 * M / B.IN['mR']))
    vt_ew = (math.sqrt(2.0) * 174.0) ** 2 / (2 * d['w'])
    sin2p = 1.0 - (d['MD'][2] / (174.0 * math.sqrt(4 * math.pi))) ** 2
    sin2y = 1.0 - (d['MD'][2] / 174.0) ** 2
    say('   vt_EW %r ; sin2 ceil %r ; vt_ceil %r ; sin2 yt1 %r ; vt_yt1 %r'
        % (vt_ew, sin2p, min(vt_ew * (1 - 1e-9), sin2p * vt_ew), sin2y, min(vt_ew * (1 - 1e-9), sin2y * vt_ew)))
say('\nTYPED_GRID (repr) for tsn_common:')
for k, d in enumerate(rows):
    say("    (%d, %r, %r, %r, %r, %r, %r)," % (k, d['M'], d['w'], d['MD'][0], d['MD'][1], d['MD'][2], d['eta']))
OUT.write_text('\n'.join(lines) + '\n', encoding='utf-8')
