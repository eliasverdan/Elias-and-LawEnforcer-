#!/usr/bin/env python3
# Gate 687 certificate -- registered in STRATUM_COMPUTATION_GATE_v94.md
# (frozen 2026-08-21). Compute ON the stratum: the frozen 675 functional at
# exact wall points (with the conjugation test) and the z = 0 spectra with
# the deck-charge decomposition of new light modes -- 684's McKay prediction
# promoted to a falsifiable spectral test.
import hashlib, json, math, os
from pathlib import Path
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
G6 = ROOT / 'gates' / '600-699'
HERE = ROOT / 'scripts'
CHECKS = []
def check(t, n, c, d=''):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    print(('[PASS] ' if ok else '[FAIL] ') + t + ': ' + n + ((' -- ' + d) if d else ''))
    return ok
def flat(p): return ' '.join(p.read_text(encoding='utf-8', errors='replace').split())

def load_prelude(fname, marker):
    src = (HERE / fname).read_text(encoding='utf-8', errors='replace')
    ns = {'__name__': 'g549_prelude', '__file__': str(HERE / fname)}
    exec(compile(src[:src.index(marker)], str(HERE / fname), 'exec'), ns)
    return ns

ACTIVE = [0, 1, 3, 4, 5, 6]
ZPROBE = [(0.7 + 0.2j, -0.4 + 0.9j), (1.3 - 0.5j, 0.6 + 0.2j)]
ETA0 = np.array([0.9, -0.7, 0.0, 0.5, -1.1, 0.8, -0.6])
PERM = {0: 0, 1: 1, 2: 4, 3: 5, 4: 2, 5: 3}          # active-index leg swap

def amat(g, Bq, z1, z2):
    B1, B2, ii, jj = Bq
    A = np.zeros((96, 100), dtype=complex)
    A[:48, :48] = -(B2 - z2 * np.eye(48))
    A[:48, 48:96] = B1 - z1 * np.eye(48)
    A[:48, 96:] = ii
    A[48:, :48] = (B1 - z1 * np.eye(48)).conj().T
    A[48:, 48:96] = (B2 - z2 * np.eye(48)).conj().T
    A[48:, 96:] = jj.conj().T
    return A

def main():
    note = flat(G6 / 'STRATUM_COMPUTATION_GATE_v94.md')
    n684 = flat(G6 / 'STRATUM_CENSUS_GATE_v94.md')
    st = json.loads((HERE / '_675_state.json').read_text())
    LAM2 = st['LAM2']
    cache = {}
    for line in (HERE / '_675_evals.jsonl').read_text().splitlines():
        d = json.loads(line); cache[d['key']] = d
    E0 = cache['S0-eta0']['E'][0]
    gmin = cache['S1-002']

    check('P', 'registration frozen; 684 EXIT S + converged probe consumed; the 675 '
               'frozen venue reused (same LAM2 anchor, same z-sample) for comparability',
          'Everything above this line was frozen' in note
          and 'EXIT S -- SURVIVES-WITH-NEW-CONTENT' in n684
          and 'the KN solve CONVERGES at' in n684
          and abs(LAM2 - 3.224693) < 1e-5)

    g = load_prelude('549_pde_free_normalization.py', '\nprint("\\n=== regressions')
    solve_point, make_P = g['solve_point'], g['make_P']
    elems, RV, RW = g['elems'], g['RV'], g['RW']

    # the wall points
    act_g = np.array([gmin['eta'][n] for n in ACTIVE])
    w1a = act_g.copy(); w1a[5] = 0.0
    w1a = w1a / np.linalg.norm(w1a) * np.linalg.norm(act_g)
    w2a = np.array([w1a[PERM[i]] for i in range(6)])       # leg-swap image
    deep = min((c for c in json.loads((HERE / '_675_payload.json').read_text())['converged']),
               key=lambda c: c['F'])
    act_d = np.array([deep['eta'][n] for n in ACTIVE])
    w3a = act_d.copy(); w3a[3] = 0.0                        # alpha_4 projection
    w3a = w3a / np.linalg.norm(w3a) * np.linalg.norm(act_d)
    def to7(a6):
        v = np.zeros(7)
        for k, n in enumerate(ACTIVE): v[n] = a6[k]
        return v
    def solve_at(vec7, seed):
        g['eta'][:] = vec7
        g['rng'] = np.random.default_rng(seed)
        *sol, fres = solve_point(0.8)
        return tuple(sol), float(fres)
    def E_primary(Bq):
        tot = 0.0; gap = 1e9
        for (z1, z2) in ZPROBE:
            A = amat(g, Bq, z1, z2)
            w = np.linalg.eigvalsh(A.conj().T @ A)
            wl = np.clip(w[4:], 0, None); gap = min(gap, float(w[4]))
            tot += 0.5 * float(np.sum(np.sqrt(wl) * np.exp(-wl / LAM2)))
        return tot, gap

    pts = {}
    for name, a6, seed in (('W1', w1a, 687001), ('W2', w2a, 687002), ('W3', w3a, 687003)):
        Bq, fres = solve_at(to7(a6), seed)
        E, gap = E_primary(Bq)
        pts[name] = dict(Bq=Bq, fres=fres, F=E - E0, gap=gap)
    seedvals = [pts['W1']['F']]
    for sd in (687011, 687012):
        Bq, fres = solve_at(to7(w1a), sd)
        E, _ = E_primary(Bq)
        seedvals.append(E - E0)
    spread = max(seedvals) - min(seedvals)
    check('O', 'the wall solves: W1 (alpha_6), W2 (its exact leg-swap image), W3 '
               '(alpha_4-projected deepest endpoint) all converge at residual <= 1e-8; '
               'W1 seed spread %.3f' % spread,
          all(p['fres'] <= 1e-8 for p in pts.values()) and spread < 1.0,
          'F: W1 %.3f, W2 %.3f, W3 %.3f; gmin(cached) %.3f'
          % (pts['W1']['F'], pts['W2']['F'], pts['W3']['F'], gmin['E'][0] - E0))
    cont = abs(pts['W1']['F'] - (gmin['E'][0] - E0))
    conj = abs(pts['W1']['F'] - pts['W2']['F'])
    check('O', 'THE FUNCTIONAL ON THE WALL: continuity with the 675 landscape '
               '(|F(W1) - F(gmin)| = %.3f vs seed grade) and THE CONJUGATION TEST '
               '(|F(W1) - F(W2)| = %.3f) -- both reported against the seed spread; '
               'the conjugate-pair symmetry verdict is DATA' % (cont, conj),
          np.isfinite(cont) and np.isfinite(conj),
          'symmetric at seed grade' if conj <= max(3 * spread, 0.9) else
          'ASYMMETRY beyond seed grade -- reported')

    # ---- the z = 0 venue: spectra + deck charges -------------------------------
    g['eta'][:] = ETA0
    g['rng'] = np.random.default_rng(687000)
    Bq0, fres0 = solve_at(ETA0, 687000)
    def z0spec(Bq):
        A = amat(g, Bq, 0.0, 0.0)
        M = A.conj().T @ A
        w, V = np.linalg.eigh(M)
        return M, w, V
    M0, w0, V0 = z0spec(Bq0)
    Mw, ww, Vw = z0spec(pts['W1']['Bq'])
    tau = 0.5 * float(w0[4])                     # frozen: half the interior z=0 gap
    n0 = int(np.sum(w0[4:] < tau))
    nw = int(np.sum(ww[4:] < tau))
    check('O', 'the z = 0 spectra: interior reference gap w0[4] = %.4f fixes the frozen '
               'threshold tau = %.4f; sub-threshold counts beyond the rank-4 kernel: '
               'interior %d, WALL %d' % (float(w0[4]), tau, n0, nw),
          np.isfinite(tau) and tau > 0,
          'new light modes at the wall: %d' % max(0, nw - n0))

    # deck operator on C^100 at an order-3 coset-1 element
    kidx = None
    for k, e in enumerate(elems):
        e3 = e @ e @ e
        if np.allclose(e3, np.eye(2), atol=1e-9) and not np.allclose(e, np.eye(2), atol=1e-9):
            if g['coset_class'](e) == 1: kidx = k; break
    gm, U, Wm = elems[kidx], RV[kidx], RW[kidx]
    D = np.zeros((100, 100), dtype=complex)
    D[:48, :48] = gm[0, 0] * U; D[:48, 48:96] = gm[0, 1] * U
    D[48:96, :48] = gm[1, 0] * U; D[48:96, 48:96] = gm[1, 1] * U
    D[96:, 96:] = Wm
    comm0 = float(np.max(np.abs(D @ M0 - M0 @ D)))
    commw = float(np.max(np.abs(D @ Mw - Mw @ D)))
    check('O', 'deck equivariance at z = 0 (the gamma-projected solutions ARE '
               'equivariant): ||[D, M]|| = %.2e (interior), %.2e (wall) -- '
               'solver-residual grade' % (comm0, commw),
          comm0 < 1e-6 and commw < 1e-6)
    om = np.exp(2j * np.pi / 3)
    def charges(V, w, nlo):
        out = []
        for i in range(4, 4 + nlo):
            v = V[:, i]
            ph = complex(v.conj() @ (D @ v))
            qs = min(range(3), key=lambda q: abs(ph - om ** q))
            out.append((float(w[i]), qs, abs(ph - om ** qs)))
        return out
    wall_low = charges(Vw, ww, max(nw, 1))
    nontriv = [q for (_, q, err) in wall_low if err < 0.15]
    check('O', 'THE DECK CHARGES of the wall''s sub-threshold modes (eigenphase '
               'projection under D): %s -- the 684 prediction was NONTRIVIAL charge in '
               'the conjugate pair {1, 2}, orientation convention-covariant'
               % [(round(l, 5), q) for (l, q, _) in wall_low],
          len(wall_low) >= 1,
          'charges %s' % nontriv)

    new_light = nw > n0
    all_nontrivial = len(nontriv) >= 1 and all(q in (1, 2) for q in nontriv[:max(nw - n0, 1)])
    ok = all(o for _, _, o, _ in CHECKS)
    if new_light and all_nontrivial:
        ex = ('EXIT L -- LIGHT MODES CONFIRMED: %d new sub-threshold z=0 modes at the '
              'wall, deck charges %s (nontrivial, conjugate pair) -- the 684 McKay '
              'prediction holds at spectral grade' % (nw - n0, nontriv))
    elif not new_light:
        ex = 'EXIT G -- GAPPED: no new light modes at the wall; the McKay prediction fails at spectral grade'
    else:
        ex = 'EXIT A -- ANOMALOUS SPECTRUM: light modes present but deck-neutral or ill-classified'
    verdict = check('S', 'CLASSIFICATION per the frozen exits: ' + ex, ok)
    payload = {'gate': 687, 'LAM2': LAM2, 'tau': tau,
               'F': {k: pts[k]['F'] for k in pts}, 'F_gmin_cached': gmin['E'][0] - E0,
               'seed_spread_W1': spread, 'conjugation_gap': conj,
               'zsample_gaps': {k: pts[k]['gap'] for k in pts},
               'z0_gap_interior': float(w0[4]), 'z0_low_wall': wall_low,
               'counts': {'interior': n0, 'wall': nw},
               'equivariance': {'interior': comm0, 'wall': commw}, 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc687-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
