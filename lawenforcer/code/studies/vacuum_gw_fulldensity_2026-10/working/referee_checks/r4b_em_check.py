"""Referee r4b: is electric charge broken at the H-only tree minimum (TV part B)? A gauge-invariant test.

r4 run 1 used a fixed Q = T3L + T3R + (B-L)/2 and a 1e-9 singular-value tolerance; both are too naive (a vacuum on an
SU(2)_L orbit breaks a fixed Q but keeps a conjugate; residual 1e-7 components spoil the massless count). Here:
  - the unbroken algebra at x: the null space of the 80 x 21 matrix [g_X theta_X x] (relative tolerance 1e-6, with the
    singular-value gap printed);
  - its centre (the elements commuting with the whole unbroken algebra, in the fermion representation tauF);
  - the centre's charges on the 16 Weyl fermions, block by block (chirality x colour), normalised on the lepton block,
    against the Standard Model's {2/3, -1/3; 0, -1} (left) and {-2/3, 1/3; 0, 1} (right conjugates), up to sign.
Points: r4's deepest points (H-only at kappa = 1.07 and 1.10, FD at 1.07), the SM-like D5 + Re Phi_00, and a
charge-breaking control (D5 + the C4 decuplet direction plus Phi_00).
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402
import numpy as np  # noqa: E402
from scipy.linalg import null_space  # noqa: E402
TAU = np.array(R.MODEL.tauF)                     # (21, 16, 16), anti-Hermitian (-i T)
RHO = (1.479e14/9.766e14)*np.sqrt(R.B)
J4 = json.loads((HERE/'r4_tree_multistart_run1_PARTLY_SPOILED_EM_diagnostic.json').read_text(encoding='utf-8'))
OUT = {}


def log(s):
    print(s, flush=True)


def analyse(name, x, tol=1e-6):
    w = np.full(21, R.G)
    Mv = np.array([w[X]*(R.THETA[X] @ x) for X in range(21)]).T          # (80, 21)
    s = np.linalg.svd(Mv, compute_uv=False)
    rel = s/s.max()
    nmass = int(np.sum(rel < tol))
    Nn = null_space(Mv, rcond=tol)                                         # (21, n): coefficients c (times g)
    gens = [np.tensordot(w*Nn[:, i], TAU, axes=(0, 0)) for i in range(Nn.shape[1])]
    # the centre: a = Nn y with [Z(a), Z(n_i)] = 0 for all i
    A = []
    for gi in gens:
        cols = [(gj @ gi - gi @ gj).reshape(-1) for gj in gens]
        A.append(np.array(cols).T)
    A = np.vstack(A) if A else np.zeros((1, 0))
    A = np.vstack([A.real, A.imag])
    Y = null_space(A, rcond=1e-9) if A.shape[1] else np.zeros((0, 0))
    out = dict(name=name, massless=nmass, sv_rel_sorted=np.sort(rel)[:12].tolist(), centre_dim=int(Y.shape[1]))
    log(f'{name}: massless vectors {nmass} (relative singular values, lowest 12: '
        f'{np.round(np.sort(rel)[:12], 9).tolist()}); centre of the unbroken algebra: dim {Y.shape[1]}')
    if Y.shape[1] == 1:
        Z = sum(Y[i, 0]*gens[i] for i in range(len(gens)))
        Qh = 1j*Z                                                          # Hermitian charge operator
        blocks = {}
        for chir, off in (('L', 0), ('Rc', 8)):
            for I in range(4):
                idx = [off + 2*I, off + 2*I + 1]
                blocks[(chir, I)] = np.sort(np.linalg.eigvalsh(Qh[np.ix_(idx, idx)]))
        leak = float(np.max(np.abs(Qh - sum(np.pad(Qh[np.ix_([o + 2*I, o + 2*I + 1], [o + 2*I, o + 2*I + 1])],
                                                    ((o + 2*I, 14 - o - 2*I), (o + 2*I, 14 - o - 2*I)))
                                             for o in (0, 8) for I in range(4)))))
        lep = blocks[('L', 3)]
        nrm = float(np.max(np.abs(lep - lep.mean()))*2) if np.max(np.abs(lep)) > 0 else 1.0
        # normalise: the left lepton doublet's charges differ by 1 in the SM
        ch = {f'{c}{"q" if I < 3 else "l"}{I}': (blocks[(c, I)]/nrm).round(6).tolist() for (c, I) in blocks}
        sm = {'L_q': [-1/3, 2/3], 'L_l': [-1.0, 0.0], 'Rc_q': [-2/3, 1/3], 'Rc_l': [0.0, 1.0]}
        got = {'L_q': blocks[('L', 0)]/nrm, 'L_l': blocks[('L', 3)]/nrm, 'Rc_q': blocks[('Rc', 0)]/nrm,
               'Rc_l': blocks[('Rc', 3)]/nrm}
        dev = min(max(float(np.max(np.abs(np.sort(sg*got[k]) - np.array(sm[k])))) for k in sm) for sg in (1, -1))
        same_colour = max(float(np.max(np.abs(blocks[(c, I)] - blocks[(c, 0)]))) for c in ('L', 'Rc') for I in (1, 2))
        log(f'   centre charges (normalised so the left lepton pair differs by 1): {ch}; block leak {leak:.1e}; '
            f'colour blocks equal to {same_colour:.1e}; max deviation from the SM pattern (up to sign) {dev:.2e}')
        out.update(charges=ch, dev_from_SM=dev, block_leak=leak)
        # run 2: the gauge-invariant test. PS keeps chirality, so the spectra of the centre generator on the 8 left
        # fields and on the 8 right conjugates are conjugation invariants. SM: L {-1, -1/3 x3, 0, 2/3 x3},
        # Rc {-2/3 x3, 0, 1/3 x3, 1}; compared after scaling the left spectrum's range to 5/3, up to overall sign.
        eL = np.linalg.eigvalsh(Qh[:8, :8])
        eR = np.linalg.eigvalsh(Qh[8:, 8:])
        off = float(np.max(np.abs(Qh[:8, 8:])))
        sc = (5/3)/float(eL.max() - eL.min())
        smL = np.sort([-1, -1/3, -1/3, -1/3, 0, 2/3, 2/3, 2/3])
        smR = np.sort([-2/3, -2/3, -2/3, 0, 1/3, 1/3, 1/3, 1])
        devi = min(max(float(np.max(np.abs(np.sort(sg*sc*eL) - smL))), float(np.max(np.abs(np.sort(sg*sc*eR) - smR))))
                   for sg in (1, -1))
        log(f'   gauge-invariant spectra (scaled): L {np.round(np.sort(sc*eL), 6).tolist()}, Rc '
            f'{np.round(np.sort(sc*eR), 6).tolist()}; L-Rc mixing {off:.1e}; deviation from the SM spectra (up to '
            f'sign) {devi:.2e}')
        out.update(spec_L=np.sort(sc*eL).tolist(), spec_Rc=np.sort(sc*eR).tolist(), dev_spectra_from_SM=devi)
    return out


rows = J4['B']
for r in rows:
    if (r['model'], r['kappa']) in (('Honly', 1.07), ('Honly', 1.1), ('FD', 1.07)):
        x = np.array(r['best_x'])
        OUT[f'{r["model"]}_{r["kappa"]}'] = analyse(f'r4 deepest point, {r["model"]} kappa {r["kappa"]} '
                                                    f'(V {r["best_V"]:.6e})', x)
xs = RHO*R.XD5 + 0.2*R.E_U
OUT['SM_like'] = analyse('control: D5 + Re Phi_00 (the intended SM-like vacuum)', xs)
x_rot = RHO*R.XD5R + 0.2*R.E_U
OUT['R_down_H_plus_phi00'] = analyse('the R-down D5 + Re Phi_00 (the H-only structure, by hand)', x_rot)
e = R.e8
C4 = np.zeros((8, 8), complex)
for c in range(4):
    C4 += np.outer(e(2*c), e(2*c))                                   # colour-lepton decuplet direction, R up
x_c4 = np.concatenate([R.q_of_H(RHO*C4/2), np.zeros(8)]) + 0.2*R.E_U
OUT['C4_plus_phi00'] = analyse('control: C4 (I4 x uu^T) + Re Phi_00 (charge and colour breaking expected)', x_c4)
(HERE/'r4b_em_check.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
