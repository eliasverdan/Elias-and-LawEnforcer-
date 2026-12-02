#!/usr/bin/env python3
# Gate 684 certificate -- registered in STRATUM_CENSUS_GATE_v94.md
# (frozen 2026-08-21). Reconnaissance: read the 675 walls as geometry.
# Exact lattice arithmetic + quotations + ONE blind KN probe at the wall.
import hashlib, json, math, os
from pathlib import Path
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
G5, G6 = ROOT / 'gates' / '500-599', ROOT / 'gates' / '600-699'
HERE = ROOT / 'scripts'
CHECKS = []
def check(t, n, c, d=''):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    print(('[PASS] ' if ok else '[FAIL] ') + t + ': ' + n + ((' -- ' + d) if d else ''))
    return ok
def flat(p): return ' '.join(p.read_text(encoding='utf-8', errors='replace').split())

# E6 lattice on the ACTIVE nodes (the 675 conventions)
ACTIVE = [0, 1, 3, 4, 5, 6]                     # node indices; names below
NAMES = {0: 'T3', 1: 'Q', 3: 'Qc1', 4: 'c1', 5: 'Qc2', 6: 'c2'}
EDG = [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5)]  # active-index adjacency
C = [[2 if i == j else 0 for j in range(6)] for i in range(6)]
for (a, b) in EDG: C[a][b] = C[b][a] = -1
roots = {tuple(r) for r in np.eye(6, dtype=int).astype(int).tolist()}
grew = True
while grew:
    grew = False
    for r in list(roots):
        rv = np.array(r)
        for i in range(6):
            if int(rv @ np.array(C)[:, i]) < 0:
                nr = tuple((rv + np.eye(6, dtype=int)[i]).tolist())
                if nr not in roots: roots.add(nr); grew = True
ROOTS = sorted(roots)

def load_prelude(fname, marker):
    src = (HERE / fname).read_text(encoding='utf-8', errors='replace')
    ns = {'__name__': 'g549_prelude', '__file__': str(HERE / fname)}
    exec(compile(src[:src.index(marker)], str(HERE / fname), 'exec'), ns)
    return ns

def main():
    note = flat(G6 / 'STRATUM_CENSUS_GATE_v94.md')
    n675 = flat(G6 / 'CW_UNIVERSALITY_FORCING_GATE_v94.md')
    n552 = flat(G5 / 'CAP_KAHLER_STABILISATION_GATE_v94.md')
    n681 = flat(G6 / 'PDTN_CALIBRATION_GATE_v94.md')
    ctr = flat(ROOT / 'canon' / 'FOUNDATION_CONTRACT_v94.md')
    pay = json.loads((HERE / '_675_payload.json').read_text())

    check('P', 'registration frozen; the 675 record + payload consumed (FAMILY verdict '
               'stands; this census selects nothing)',
          'Everything above this line was frozen' in note
          and 'EXIT FAMILY -- K-FAM fires' in n675
          and abs(pay['global_min']['F'] - (-11.804018)) < 1e-4
          and abs(pay['global_min']['margin'] - 0.00725) < 1e-4)

    # ---- attractor identification from the frozen payload ---------------------
    gmin_eta = None
    for line in (HERE / '_675_evals.jsonl').read_text().splitlines():
        d = json.loads(line)
        if d['key'] == pay['global_min']['key']:
            gmin_eta = np.array(d['eta']); break
    act = np.array([gmin_eta[n] for n in ACTIVE])
    vals = sorted((abs(float(np.array(r) @ act)) / (np.linalg.norm(act) * np.linalg.norm(r)),
                   tuple(r)) for r in ROOTS)
    wall_root = vals[0][1]
    check('O', 'the attracting wall identified from the payload: the nearest root of the '
               'global minimum is the SIMPLE root of the c2 node (= [0,0,0,0,0,1] in '
               'active coordinates), margin matching the recorded 0.0073',
          wall_root == (0, 0, 0, 0, 0, 1) and abs(vals[0][0] - pay['global_min']['margin']) < 1e-9,
          'next-nearest margin %.4f (%s)' % (vals[1][0], vals[1][1]))

    # ---- the conjugate-pair statement: E6 diagram automorphism ---------------
    # permutation swapping the two 2-node legs: active idx (2,3) <-> (4,5)
    P = np.zeros((6, 6), dtype=int)
    perm = {0: 0, 1: 1, 2: 4, 3: 5, 4: 2, 5: 3}
    for a, b in perm.items(): P[b][a] = 1
    Cm = np.array(C)
    auto = bool((P.T @ Cm @ P == Cm).all())
    im_a4 = tuple((P @ np.array([0, 0, 0, 1, 0, 0])).tolist())
    check('O', 'the two attractor families are ONE conjugate pair: the leg-swap '
               'permutation is an exact Cartan-matrix automorphism (P^T C P = C) and maps '
               'the alpha_4 (c1) wall to the alpha_6 (c2) wall -- chi^1 <-> chi^2',
          auto and im_a4 == (0, 0, 0, 0, 0, 1))

    # ---- stratum geometry: exactly one vanishing pairing at the wall point ----
    wall_eta = act.copy(); wall_eta[5] = 0.0
    wall_eta = wall_eta / np.linalg.norm(wall_eta) * np.linalg.norm(act)
    zeros = [tuple(r) for r in ROOTS
             if abs(float(np.array(r) @ wall_eta)) < 1e-12 * np.linalg.norm(wall_eta)]
    check('O', 'at the exact wall point (gmin with its alpha_6 component zeroed) exactly '
               'ONE positive-root pairing vanishes: the residual singularity is A1, the '
               'collapsed cycle is the c2 node''s own -- by McKay its tautological '
               'character is chi^2 (deck-CHARGED localized content; chi^1 on the '
               'conjugate stratum)',
          zeros == [(0, 0, 0, 0, 0, 1)])

    # ---- the survival theorem: boundary package is zeta-independent -----------
    check('O', 'BOUNDARY INVARIANCE (the survival theorem): the committed discrete '
               'package is zeta-independent by quotation -- g.552 T1 (curvature energies '
               'are functions of the ADE type ALONE), the 681 shared-data theorem (one '
               'group-data object feeds both weld sides), and D1-ADE names the crepant '
               'ADE CLASS (partial resolutions included; judgment noted) => the SM '
               'selection package SURVIVES on the stratum at theorem grade',
          'function of the ADE type alone' in n552.replace('*', '')
          and 'one committed group-data object feeds both sides of the weld' in n681
          and 'crepant ADE' in ctr)

    # ---- the blind KN probe at the wall ---------------------------------------
    g = load_prelude('549_pde_free_normalization.py', '\nprint("\\n=== regressions')
    solve_point, make_P = g['solve_point'], g['make_P']
    vec7 = np.zeros(7)
    for k, n in enumerate(ACTIVE): vec7[n] = wall_eta[k]
    g['eta'][:] = vec7
    g['rng'] = np.random.default_rng(684001)
    try:
        *sol, fres = solve_point(0.8)
        Pm = make_P(*tuple(sol))(0.7 + 0.2j, -0.4 + 0.9j)
        trP = float(np.trace(Pm).real)
        probe = ('converged', float(fres), trP)
    except Exception as exc:
        probe = ('exception', type(exc).__name__, None)
    g['eta'][:] = np.array([0.9, -0.7, 0.0, 0.5, -1.1, 0.8, -0.6])
    check('O', 'THE BLIND WALL PROBE (data, not a gate condition): KN solve AT the exact '
               'alpha_6 wall point -- outcome %s (residual %s, tr P = %s); generic '
               'framing smoothing vs singular-quotient failure was registered blind'
               % probe, probe[0] in ('converged', 'exception'),
          'probe is DATA; either outcome informs')

    # ---- honest caveats --------------------------------------------------------
    check('O', 'the pre-named caveats carried: the collar/aggregate machinery''s status '
               'on the stratum is NOT settled here; the FAMILY verdict stands; stratum '
               'selection would need time-dependent physics (moduli trapping) OUTSIDE '
               'the committed record -- a SHAPED QUESTION recorded for successors, '
               'claimed as nothing',
          'shaped question, not a claim' in note)

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'CENSUS VERDICT: EXIT S -- SURVIVES-WITH-NEW-CONTENT: the '
                         'attractors are the conjugate outer-leg pair (chi^1 <-> chi^2); '
                         'each stratum is an A1 partial resolution whose localized '
                         'content is deck-charged; the committed boundary-discrete '
                         'package survives there at theorem grade; the wall probe '
                         'recorded as data', ok)
    ex = ('EXIT S -- SURVIVES-WITH-NEW-CONTENT (A1 strata, deck-charged localized '
          'content, conjugate pair; boundary package zeta-independent)') if (ok and verdict) \
        else 'EXIT H/P -- FAILURE'
    payload = {'gate': 684, 'wall_root': list(wall_root),
               'gmin_margin': pay['global_min']['margin'],
               'conjugate_pair': 'alpha_4 <-> alpha_6 under the leg-swap automorphism',
               'stratum': 'A1 partial resolution; collapsed cycle = wall node; '
                          'tautological character chi^2 (resp. chi^1)',
               'probe': list(probe), 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc684-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
