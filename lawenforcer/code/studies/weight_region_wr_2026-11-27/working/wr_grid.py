"""Test WR: the point lists (PROTOCOL_WR.txt s.4). Writes grid_phase1.json (named points first, then the coarse grid
ordered from the centre out) and grid_phase2.json (the fixed refinement). Run once before the freeze; the lists'
sha256 go into the protocol. Phase 3 (adaptive) is written after phase 2 by wr_phase3.py under the frozen rule."""
import json, pathlib, hashlib
HERE = pathlib.Path(__file__).resolve().parent


def nm(pF, pS):
    return 'f%04d_s%04d' % (round(pF * 1000), round(pS * 1000))


NAMED = [((0.3, 1.0), 'tie pS=1 (Check ST)'),
         ((0.2, 0.7), 'flag-band corner'), ((0.2, 1.4), 'flag-band corner'),
         ((0.42, 0.7), 'flag-band corner'), ((0.42, 1.4), 'flag-band corner'),
         ((0.169, 0.9), "GL-SQ's square (b86 free there; here b84 factor re-solved, mixing held)"),
         ((0.23, 0.85), 'Casimir point, Scoping SQ (PS: w = 0.48, 0.92)'),
         ((0.3, 0.3), 'diagonal pF = pS'), ((0.5, 0.5), 'diagonal pF = pS'), ((0.7, 0.7), 'diagonal pF = pS'),
         ((1.0, 1.0), 'diagonal pF = pS (RF-b\', expected to fail)')]
PF1 = (0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.55)
PS1 = (0.5, 0.7, 0.8, 0.9, 1.0, 1.1, 1.25, 1.4, 1.6)
PF2 = (0.27, 0.29, 0.31, 0.33)
PS2 = (0.8, 0.9, 1.0, 1.1, 1.25, 1.4)

p1 = []; seen = {nm(0.3, 0.9)}          # H_b itself is the control (CTRL_C1), not a grid point
for (pF, pS), t in NAMED:
    p1.append([nm(pF, pS), pF, pS, ['named', t]]); seen.add(nm(pF, pS))
grid = [(pF, pS) for pF in PF1 for pS in PS1]
grid.sort(key=lambda q: ((q[0] - 0.3) / 0.1) ** 2 + ((q[1] - 0.95) / 0.35) ** 2)
for pF, pS in grid:
    if nm(pF, pS) not in seen:
        p1.append([nm(pF, pS), pF, pS, ['phase1']]); seen.add(nm(pF, pS))
p2 = []
for pF in PF2:
    for pS in PS2:
        if nm(pF, pS) not in seen:
            p2.append([nm(pF, pS), pF, pS, ['phase2']]); seen.add(nm(pF, pS))
for fn, L in (('grid_phase1.json', p1), ('grid_phase2.json', p2)):
    (HERE / fn).write_text(json.dumps(L, indent=0), encoding='utf-8', newline='\n')
    print(fn, len(L), hashlib.sha256((HERE / fn).read_bytes()).hexdigest())
