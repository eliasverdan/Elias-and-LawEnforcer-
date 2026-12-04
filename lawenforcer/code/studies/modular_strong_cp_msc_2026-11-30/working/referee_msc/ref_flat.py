"""Referee MSC, item 2 (continued): the light-neutrino matrix of the P-and-CP texture depends on only FIVE real
combinations of the six Majorana-sector parameters (a_F, b_F, g_F, |X_F|, psi_F, v_t).
By hand: F^-1 = -(1/a^2 b) [[bX - g^2, ga, -ab], [ga, -a^2, 0], [-ab, 0, 0]], M_D = [[0,0,al],[0,be,ga'],[al,ga',xi]]
(al, be, ga' real, xi complex), so m_nu = s v_t F - M_D F^-1 M_D^T again has zeros at 11, 12, real 13, 22, 23 and one
complex entry 33: five real numbers. One direction in (F, v_t) leaves the WHOLE matrix m_nu unchanged.
Also: singular values of the author's msc_rank Jacobian (13 observables, 12 raw parameters).
Run: py -3.11 -B ref_flat.py > ref_flat_out.txt"""
import sys, math, cmath, pathlib
sys.dont_write_bytecode = True
import numpy as np
rng = np.random.default_rng(8)
KQ = 1 / math.sqrt(12); HB = np.array([0.87130, 0.000535, 0.013644, -0.490564])


def M0(c):
    a, b, g, x, psi = c
    return np.array([[0, 0, a], [0, b, g], [a, g, x * cmath.exp(1j * psi)]], complex)


def mnu(yd, ys, m):
    Y, S, F = M0(yd), M0(ys), M0(m[:5])
    MD = HB[0] * Y - 3 * KQ * HB[1] * S
    return m[5] * F - MD @ np.linalg.inv(F) @ MD.T


def vec(M):
    return np.concatenate([M.real.ravel(), M.imag.ravel()])


def loop_inv(yd, ys, m):
    Y, S, F = M0(yd), M0(ys), M0(m[:5])
    return np.trace(F.conj().T @ F @ Y.conj().T @ S).imag


def rnd5():
    return np.concatenate([rng.uniform(0.5, 1.5, 4) * np.array([*rng.choice([-1, 1], 3), 1]), [rng.uniform(0.5, 2.5)]])


for t in range(5):
    yd, ys = rnd5(), rnd5(); m = np.concatenate([rnd5(), [rng.uniform(0.3, 1.0)]])
    mn = mnu(yd, ys, m)
    J = np.array([(vec(mnu(yd, ys, m + 1e-6 * e)) - vec(mnu(yd, ys, m - 1e-6 * e))) / 2e-6 for e in np.eye(6)]).T
    U, s, Vt = np.linalg.svd(J)
    null = Vt[-1]
    gi = np.array([(loop_inv(yd, ys, m + 1e-6 * e) - loop_inv(yd, ys, m - 1e-6 * e)) / 2e-6 for e in np.eye(6)])
    print(f'point {t}: |m_nu(11)|, |m_nu(12)|, |Im 13|, |Im 22|, |Im 23| = {abs(mn[0, 0]):.0e} {abs(mn[0, 1]):.0e} {abs(mn[0, 2].imag):.0e} '
          f'{abs(mn[1, 1].imag):.0e} {abs(mn[1, 2].imag):.0e};  singular values of d m_nu / d(6 Majorana parameters) / s1: '
          + ' '.join(f'{v / s[0]:.1e}' for v in s) + f';  d(loop invariant) along the null direction = {gi @ null:+.3f}')
    # finite move along the null curve (re-solved), m_nu held, invariant recorded
    m2 = m.copy(); i0 = loop_inv(yd, ys, m); lo = hi = i0; ok = 0
    for step in range(300):
        J = np.array([(vec(mnu(yd, ys, m2 + 1e-6 * e)) - vec(mnu(yd, ys, m2 - 1e-6 * e))) / 2e-6 for e in np.eye(6)]).T
        nv = np.linalg.svd(J)[2][-1]
        if step and nv @ prev < 0:
            nv = -nv
        prev = nv; m2 = m2 + 0.01 * nv
        for _ in range(3):
            r = vec(mnu(yd, ys, m2)) - vec(mn)
            J = np.array([(vec(mnu(yd, ys, m2 + 1e-6 * e)) - vec(mnu(yd, ys, m2 - 1e-6 * e))) / 2e-6 for e in np.eye(6)]).T
            m2 = m2 - np.linalg.lstsq(J, r, rcond=1e-9)[0]
        if not np.all(np.isfinite(m2)) or np.abs(mnu(yd, ys, m2) - mn).max() > 1e-8:
            break
        ok += 1; v = loop_inv(yd, ys, m2); lo, hi = min(lo, v), max(hi, v)
    print(f'         {ok} steps of 0.01 along the curve with m_nu unchanged (to 1e-8): loop invariant from {i0:+.3f}, range {lo:+.3f} .. {hi:+.3f}'
          f'{"  (changes sign)" if lo * hi < 0 else ""};  v_t from {m[5]:.3f} to {m2[5]:.3f}')

# the author's msc_rank Jacobian: singular values (read-only import of msc_lib)
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import msc_lib as L
r5 = np.random.default_rng(5)


def obs(x):
    tau = complex(x[10], x[11])
    Yp, Ys = L.tex(x[0:5], tau), L.tex(x[5:10], tau)
    Mu, Md, Me = L.quark_masses(Yp, Ys, L.H_B)
    mu, md, s12, s23, s13, J = L.ckm(Mu, Md)
    return np.array(list(np.log(mu)) + list(np.log(md)) + [s12, s23, s13, J * 1e3] + list(np.log(np.linalg.svd(Me, compute_uv=False))))


print('author\'s msc_rank map (13 observables, 10 couplings + tau): singular values 9..12 / s1 at 6 of its points, two step sizes')
for _ in range(6):
    x = np.concatenate([r5.normal(size=10), [r5.uniform(-0.45, 0.45), r5.uniform(0.7, 2.0)]])
    for h in (1e-6, 1e-4):
        J = np.array([(obs(x + h * e) - obs(x - h * e)) / (2 * h) for e in np.eye(12)]).T
        s = np.linalg.svd(J, compute_uv=False)
        print(f'   h = {h:.0e}: ' + ' '.join(f'{v / s[0]:.1e}' for v in s[8:]) + f'   rank at 1e-6: {int((s > 1e-6 * s[0]).sum())}')
