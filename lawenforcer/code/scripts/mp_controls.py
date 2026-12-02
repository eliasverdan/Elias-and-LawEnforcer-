"""mp_controls.py -- controls K-M0 ... K-M4 of the frozen protocol RESULTS_2026-09-25_mpp_parity_top_mass.md (section 3).
All must pass before the M verdict counts."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mp_common as M
M.startup(__file__)
import math, json, time
import numpy as np

E, C, J = M.E, M.C, M.J
t0 = time.time()
out, verdicts = {}, {}


def say(*a):
    print(*a, flush=True)


def verdict(name, ok, detail):
    verdicts[name] = dict(ok=bool(ok), detail=detail)
    say('%s: %s  (%s)' % (name, 'PASS' if ok else 'FAIL', detail))


say('\n==== K-M0: hashes ====')
verdict('K-M0', True, 'frozen prefix, engine and pl_common sha256 checked at start-up')

say('\n==== K-M1: the frozen Q central point (composite, n = 1) ====')
qj = json.loads((M.RESULTS / 'pl_Q_run.json').read_text(encoding='utf-8'))
qc = qj['central']
say('  recorded Q central: M_t = %.4f, M_h = %.4f GeV' % (qc['Mt'], qc['Mh']))
u15, Mt15 = M.sibling_guess()
with J.swap_content(M.SC_COMPOSITE):
    state = dict(u=np.array(qc['u'], float), Mt=qc['Mt'], s=None)
    s1 = M.q_at(1.0, {}, state, (u15, Mt15))
d1 = max(abs(s1['point']['Mt'] - qc['Mt']), abs(s1['point']['Mh'] - qc['Mh']))
say('  recomputed: M_t = %.4f, M_h = %.4f GeV ; max deviation %.2e GeV' % (s1['point']['Mt'], s1['point']['Mh'], d1))
verdict('K-M1', d1 < 0.01, 'max deviation %.2e GeV' % d1)

say('\n==== K-M2: the supplementary sibling fit (composite, n fitted) ====')
sib = M.fit('composite', {}, 'sibling', log=say, guess=(u15, Mt15))
d2n, d2t = abs(sib['n'] - 1.46204), abs(sib['Mt'] - 173.2649)
verdict('K-M2', d2n < 1e-4 and d2t < 0.01, 'n* %.6f (dev %.1e), M_t %.4f (dev %.1e GeV)' % (sib['n'], d2n, sib['Mt'], d2t))
out['sibling'] = sib

say('\n==== K-M3: parity and the content swap ====')
cfg = E.default_cfg()
r0 = E.evaluate(1.5, cfg)
with J.swap_content(M.SC_COMPOSITE):
    r1 = E.evaluate(1.5, cfg, r0['x'])
swapdev = max(abs(r0['Mt'] - r1['Mt']), abs(r0['Mh'] - r1['Mh']), abs(r0['mR'] - r1['mR']) / r0['mR'])
with J.swap_content(M.SC_LRT) as nl:
    bL = list(nl['b'])
    babL = np.array(nl['bab'])
bdev = max(abs(bL[0] + 10.0), abs(bL[1] + 2.0), abs(bL[2] + 2.0))
sym2 = float(abs(babL[1, 1] - babL[2, 2]) + abs(babL[1, 0] - babL[2, 0]) + abs(babL[0, 1] - babL[0, 2])
             + abs(babL[1, 2] - babL[2, 1]))
say('  swap with the unchanged list: max deviation %.1e ; LRT one-loop b = %s (dev from (-10,-2,-2) %.1e) ; '
    'two-loop L/R symmetry defect %.1e' % (swapdev, np.round(bL, 12), bdev, sym2))
lrt_state = dict(u=None, Mt=None)
ug, Mtg = M.content_guess('LRT', log=say)
with J.swap_content(M.SC_LRT):
    st = dict(u=ug, Mt=Mtg, s=None)
    sL = M.q_at(1.5, {}, st, (ug, Mtg))
yp = sL['point']['tr'].yps_m
yk = sL['point']['y_ktr']
dLR = max(abs(yp[1] - yp[2]), abs(yk[1] - yk[2]))
say('  LRT at n = 1.5: m_R = %.6e, |gL - gR| at the matching scale %.2e and at k_tr %.2e ; M_t = %.4f, M_h = %.4f'
    % (sL['point']['mR'], abs(yp[1] - yp[2]), abs(yk[1] - yk[2]), sL['point']['Mt'], sL['point']['Mh']))
verdict('K-M3', swapdev < 1e-12 and bdev < 1e-12 and sym2 < 1e-12 and dLR < 1e-12,
        'swap %.1e, b %.1e, two-loop %.1e, |gL-gR| %.1e' % (swapdev, bdev, sym2, dLR))
out['LRT_n1.5'] = dict(u=list(sL['u']), Mt=sL['point']['Mt'], Mh=sL['point']['Mh'], mR=sL['point']['mR'],
                       Lambda=sL['point']['Lambda'], g=sL['point']['g'])

say('\n==== K-M4: the Q identity at k_tr (sibling point) ====')
bc = abs(sib['betacond'])
verdict('K-M4', bc < 1e-8, '|6y_t^4 + 2y_nu^4 - box| / box = %.2e at k_tr' % bc)

say('\nSUMMARY controls: ' + '  '.join('%s %s' % (k, 'PASS' if v['ok'] else 'FAIL') for k, v in verdicts.items()))
say('all controls pass: %s ; time %.0f s' % (all(v['ok'] for v in verdicts.values()), time.time() - t0))
out['verdicts'] = verdicts
M.save_json('mp_controls.json', out)
