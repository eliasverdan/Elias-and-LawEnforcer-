"""Joint-package scoping (15 Oct 2026): structural checks for the cone carrier under strict K2, and the X-parity
labels of Tests S-nu and S-nu-T read from their records.

Read-only on the repo. Output: working/jp_structure_output.txt (this folder only).

(A) The doublet type-II operator O = X_L^dag Phi X_R (Test LR D7; BAU-L sec. 1.3) against the two strict-K2 forms of
    the cone (the c-even composites only):
    T-sep   fields S_L = X_L X_L^T, S_R = X_R X_R^T (each rank one; Z2^L and Z2^R both redundancies);
    T-joint field (X_L, X_R) modulo the simultaneous sign c (the gauged centre element; Z2^L alone is not a redundancy).
    Checks on random configurations:
      A1 O is odd under Z2^L (X_L -> -X_L) and even under c (X_L, X_R -> -X_L, -X_R);
      A2 S_L, S_R are invariant under both, so two configurations with equal (S_L, S_R, Phi) have opposite O:
         O is not a function of (S_L, S_R, Phi) (T-sep has no such operator), while it is c-invariant (T-joint has it);
      A3 O^2 equals the beta-type quartic sum S_L^*{(ai)(bk)} Phi_{ij} Phi_{kl} S_R{(aj)(bl)}: the beta-type term,
         which is a polynomial in the S's, is the square of the doublet trilinear;
      A4 near the one-sided vacuum (X_L = 0, X_R != 0): Z2^L fixes X_L = 0 (an orbifold point of T-sep's left cone),
         while c moves (0, X_R) to (0, -X_R) != (0, X_R): T-joint is smooth there (c acts freely where X_R != 0).
(B) On K = L(3,1), pi_1 = Z3: a nowhere-vanishing section of the X-target lifts to C^8 x C^8 on the cover S^3 with a
    monodromy eps W_B, eps = +-1 (c-ambiguity); gamma^3 = 1 forces eps^3 = 1, so eps = +1: the c-identification adds no
    twisted sector, and Test S's twisted spectrum is unchanged.  (Arithmetic check of eps^3.)
Run note: run 1 used a 1e-12 tolerance on A3 and printed "(A) FAIL" at 1.51e-12 (double-precision round-off
    of a 256-term contraction); the tolerance is 1e-10 from run 2 on. Nothing else changed.
(C) Records: X-parity subsets of Test S-nu (z_tail 3) and Test S-nu-T (z_tail 2 and 1): labels, n, sigma max.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
RES = os.path.join(SR, 'results')
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
import numpy as np  # noqa: E402

LINES = []


def out(s=''):
    LINES.append(s)
    print(s)


def rand_c(rng, *shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def op_O(XL, XR, Phi):
    # XL[a, i] (SU(4) a, SU(2)_L i), XR[a, j] (SU(4) a, SU(2)_R j), Phi[i, j] bidoublet
    return np.einsum('ai,ij,aj->', XL.conj(), Phi, XR)


def S_of(X):
    v = X.reshape(-1)              # 8-vector (a, i)
    return np.outer(v, v)          # S = X X^T in the 8-index space


def beta_quartic(SL, SR, Phi):
    SL4 = SL.reshape(4, 2, 4, 2)   # (a i)(b k)
    SR4 = SR.reshape(4, 2, 4, 2)   # (a j)(b l)
    return np.einsum('aibk,ij,kl,ajbl->', SL4.conj(), Phi, Phi, SR4)


def main():
    rng = np.random.default_rng(20261015)
    out('jp_structure.py: strict-K2 forms of the cone and the doublet type-II operator; X-parity labels from records')
    out('numpy %s from %s' % (np.__version__, os.path.dirname(np.__file__)))
    worst = {'A1_odd': 0.0, 'A1_even': 0.0, 'A2_S': 0.0, 'A3': 0.0}
    for t in range(2000):
        XL, XR, Phi = rand_c(rng, 4, 2), rand_c(rng, 4, 2), rand_c(rng, 2, 2)
        O = op_O(XL, XR, Phi)
        O_L = op_O(-XL, XR, Phi)
        O_c = op_O(-XL, -XR, Phi)
        worst['A1_odd'] = max(worst['A1_odd'], abs(O_L + O) / abs(O))
        worst['A1_even'] = max(worst['A1_even'], abs(O_c - O) / abs(O))
        SL, SR = S_of(XL), S_of(XR)
        worst['A2_S'] = max(worst['A2_S'], np.abs(S_of(-XL) - SL).max() / np.abs(SL).max(),
                            np.abs(S_of(-XR) - SR).max() / np.abs(SR).max())
        worst['A3'] = max(worst['A3'], abs(beta_quartic(SL, SR, Phi) - O ** 2) / abs(O) ** 2)
    out('A1: O odd under Z2^L (max |O(-X_L) + O|/|O|) %.2e ; even under c (max |O(-X_L,-X_R) - O|/|O|) %.2e'
        % (worst['A1_odd'], worst['A1_even']))
    out('A2: S_L, S_R invariant under X -> -X: max rel. dev. %.2e  =>  (X_L, X_R) and (-X_L, X_R) share (S_L, S_R, Phi)'
        ' but have opposite O: O is not a function of the T-sep fields' % worst['A2_S'])
    out('A3: beta-type quartic S_L^* Phi Phi S_R equals O^2: max rel. dev. %.2e' % worst['A3'])
    # A4: fixed points
    XR = rand_c(rng, 4, 2)
    XL0 = np.zeros((4, 2), complex)
    fixed_L = np.allclose(-XL0, XL0)
    moved_c = not np.allclose(-XR, XR)
    out('A4: at X_L = 0, Z2^L fixes the point: %s ; c moves (0, X_R) to (0, -X_R) != (0, X_R): %s' % (fixed_L, moved_c))
    passA = worst['A1_odd'] < 1e-12 and worst['A1_even'] < 1e-12 and worst['A2_S'] == 0.0 and worst['A3'] < 1e-10 \
        and fixed_L and moved_c
    out('(A) %s' % ('PASS' if passA else 'FAIL'))
    # B
    out('(B) eps^3 for eps = +1, -1: %d, %d ; gamma^3 = 1 requires eps^3 = +1, so only eps = +1 (W_B itself) lifts'
        % (1 ** 3, (-1) ** 3))

    # C: X-parity labels from the records
    tsn = json.load(open(os.path.join(RES, 'tsn_run_run1.json')))
    tst = json.load(open(os.path.join(RES, 'tst_run_run1.json')))
    out('')
    out('(C) X-parity subsets (records)')
    par = tsn['decisive']['decisive']['labels'].get('parity') or {}
    for key, lab in par.items():
        if isinstance(lab, dict):
            out('  Test S-nu z_tail 3, %-3s: %s n %s sigma max %s' % (key, lab.get('label'), lab.get('n'),
                                                                     lab.get('sigma_max')))
    fpu = tsn['fixed_point']['decisive'].get('parity_union') or {}
    for key, lab in fpu.items():
        if isinstance(lab, dict):
            out('  Test S-nu z_tail 3 (fixed points + cells union), %-3s: %s n %s sigma max %s'
                % (key, lab.get('label'), lab.get('n'), lab.get('sigma_max')))
    for zt in ['z2', 'z1']:
        for key, lab in tst['decisive'][zt]['parity'].items():
            if isinstance(lab, dict):
                out('  Test S-nu-T %s, %-3s: %s n %s sigma max %s' % (zt, key, lab.get('label'), lab.get('n'),
                                                                     lab.get('sigma_max')))
    # strict fixed points under P o Z2^L in S-nu (sigma and M*)
    rows = tsn['fixed_point']['decisive']['rows']
    pz = [r for r in rows if r.get('status') == 'converged' and r.get('strict_star') and 'PZ' in r.get('parities', [])]
    if pz:
        out('  Test S-nu strict fixed points under P o Z2^L: %d, M* %.3e - %.3e GeV, sigma max %.3f'
            % (len(pz), min(r['M_star'] for r in pz), max(r['M_star'] for r in pz), max(r['sigma_star'] for r in pz)))
    with open(os.path.join(HERE, 'jp_structure_output.txt'), 'wb') as f:
        f.write(('\n'.join(LINES) + '\n').encode('utf-8'))


if __name__ == '__main__':
    main()
