"""Check VC: debugging of controls run 2's crash at x = 2 (LinAlgError in eigh during the re-tuning). No label
quantity: finiteness of the mass matrices at y_fv +- 1e-4 e_a in both conventions, before and during the re-tuning.

Usage: py -3.11 vc_x2_debug.py    Output: stdout.
"""
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np   # noqa: E402

t0 = time.time()
import vc_common as VC   # noqa: E402

P = VC.Sub(2.0)
m_bv = P.mt2; y_bv = P.y_fv.copy()
for conv in ('H', 'F'):
    P.mt2 = m_bv; P.y_fv = y_bv.copy()
    print(conv, 'set_fv', P.set_fv(conv), flush=True)
    for it in range(5):
        bad = []
        for a in range(2, VC.DIM):
            for sgn in (1, -1):
                y = P.y_fv.copy(); y[a] += sgn * 1e-4
                M = P.Ms(y)
                if not np.all(np.isfinite(M)):
                    bad.append((a, sgn, 'Ms'))
                    continue
                try:
                    np.linalg.eigh(0.5 * (M + M.T))
                except np.linalg.LinAlgError:
                    bad.append((a, sgn, 'eigh Ms'))
                U = P.Uv(y); Mv = U.T @ U
                try:
                    np.linalg.eigh(0.5 * (Mv + Mv.T))
                except np.linalg.LinAlgError:
                    bad.append((a, sgn, 'eigh Mv'))
                if conv == 'H':
                    Mp = P.Qs.T @ M @ P.Qs
                    try:
                        np.linalg.eigh(0.5 * (Mp + Mp.T))
                    except np.linalg.LinAlgError:
                        bad.append((a, sgn, 'eigh Qs'))
        print(f'{conv} iteration {it}: m_t^2 {P.mt2:+.10f}; failures {bad[:6]} ({len(bad)})', flush=True)
        if bad:
            a, sgn, what = bad[0]
            y = P.y_fv.copy(); y[a] += sgn * 1e-4
            M = P.Ms(y); M = 0.5 * (M + M.T)
            print('   max |M|', float(np.abs(M).max()), 'finite', bool(np.all(np.isfinite(M))), flush=True)
            try:
                w = np.linalg.eigvalsh(M)
                print('   eigvalsh ok:', w[:3], w[-3:], flush=True)
            except np.linalg.LinAlgError as e:
                print('   eigvalsh also fails', e, flush=True)
            import scipy.linalg as sl
            try:
                w2 = sl.eigh(M, eigvals_only=True, driver='evr')
                print('   scipy evr ok:', w2[:3], flush=True)
            except Exception as e:
                print('   scipy evr fails', e, flush=True)
            break
        w, U = np.linalg.eigh(P.doublet_hessian(conv))
        P.mt2 -= w[0]
VC.EN.restore_setting()
print(f'done {time.time() - t0:.0f} s', flush=True)
