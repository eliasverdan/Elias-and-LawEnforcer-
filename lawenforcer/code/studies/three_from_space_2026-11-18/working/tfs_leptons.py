# 19 Nov 2026, main session. Lepton-mixing test of the ring texture of NOTE.md section 8B (author: "we can run the
# lepton-mixing test"). Run: py -3.11 tfs_leptons.py > tfs_leptons_output.txt
#
# Premise (declared, as in section 8B): in the family basis 1, p, p^2 every Yukawa-type matrix is
#     T(a) = [[a2, a1, a0], [a1, a0, 0], [a0, 0, 0]],   a = a0 + a1 p + a2 p^2.
# Charged leptons: M_e = T(a). Neutrinos: the light Majorana matrix m_nu = T(c).
# Lemma used (checked below): T(a) = P L(a), P the pairing, L(a) multiplication by a; the L's commute, so the seesaw
# T(d) T(R)^-1 T(d)^T = T(d^2 / R) is again a ring texture. So "m_nu = T(c)" covers type I with ring Dirac and
# Majorana matrices, and a direct (type II) ring term.
#
# Observables (scale-free): m_e/m_mu, m_mu/m_tau, r = dm21/|dm3x|, sin^2 th12, sin^2 th13, sin^2 th23.   (6)
# REAL case: 2 + 2 ratios = 4 parameters -> two predictions.  COMPLEX case: more parameters than observables.
#
# PREDICTION, written before the first run: the REAL texture FAILS (chi^2 > 10) in both orderings; the COMPLEX texture
# fits (chi^2 < 5) and is then not a test. Reason expected: with real parameters the charged-lepton rotation is small
# and fixed by the masses, and one free neutrino parameter cannot give two large angles and a small one.
#
# Inputs, FROM MEMORY, not re-read: charged-lepton running masses at M_Z 0.4866, 102.72, 1746.2 MeV; oscillation
# values of the size of NuFIT 5: dm21 7.42e-5, |dm31| 2.51e-3 (normal), |dm32| 2.49e-3 (inverted), s12^2 0.304 +- 0.012,
# s13^2 0.0222 +- 0.0007, s23^2 0.50 +- 0.07 (wide, both octants). Tolerances on mass ratios 1%, on r 3%. Mine.
# No running of the neutrino parameters.
import numpy as np
from scipy.optimize import least_squares
rng = np.random.default_rng(20261119)
def T(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0], [a[0], 0, 0]], dtype=complex)
# lemma check
P = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]], complex)
def L(a): return a[0] * np.eye(3) + a[1] * np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]]) + a[2] * np.array([[0, 0, 0], [0, 0, 0], [1, 0, 0]])
def ringmul(a, b): return np.array([a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[1] * b[1] + a[2] * b[0]])
def ringinv(a):
    b0 = 1 / a[0]; b1 = -a[1] * b0 * b0; b2 = -(a[1] * b1 + a[2] * b0) * b0
    return np.array([b0, b1, b2])
ok = True
for _ in range(20):
    d = rng.normal(size=3) + 1j * rng.normal(size=3); R = rng.normal(size=3) + 1j * rng.normal(size=3)
    lhs = T(d) @ np.linalg.inv(T(R)) @ T(d).T
    ok &= np.allclose(lhs, T(ringmul(ringmul(d, d), ringinv(R))))
    ok &= np.allclose(T(d), (P @ L(d)).T) or np.allclose(T(d), P @ L(d))
print('lemma: seesaw of ring textures is the ring texture of d^2/R:', bool(ok))

ME = np.array([0.4866, 102.72, 1746.2])
OBS = {'NO': dict(r=7.42e-5 / 2.51e-3), 'IO': dict(r=7.42e-5 / 2.49e-3)}
S12, S13, S23 = (0.304, 0.012), (0.0222, 0.0007), (0.50, 0.07)
def observables(a, c, order):
    Me, Mn = T(a), T(c)
    we, We = np.linalg.eigh(Me @ Me.conj().T); wn, Wn = np.linalg.eigh(Mn @ Mn.conj().T)
    me = np.sqrt(np.abs(we)); mn = np.sqrt(np.abs(wn))          # ascending
    if order == 'NO':
        idx = [0, 1, 2]; r = (mn[1]**2 - mn[0]**2) / (mn[2]**2 - mn[0]**2)
    else:
        idx = [1, 2, 0]; r = (mn[2]**2 - mn[1]**2) / (mn[2]**2 - mn[0]**2)
    U = (We.conj().T @ Wn)[:, idx]
    A = np.abs(U)**2
    s13 = A[0, 2]; s12 = A[0, 1] / (1 - s13); s23 = A[1, 2] / (1 - s13)
    return me, mn, r, s12, s13, s23, U, Me, Mn, We, idx
def resid(a, c, order):
    me, mn, r, s12, s13, s23 = observables(a, c, order)[:6]
    tiny = 1e-300
    return np.array([np.log((me[0] + tiny) / (me[1] + tiny) / (ME[0] / ME[1])) / 0.01,
                     np.log((me[1] + tiny) / (me[2] + tiny) / (ME[1] / ME[2])) / 0.01,
                     np.log((abs(r) + tiny) / OBS[order]['r']) / 0.03,
                     (s12 - S12[0]) / S12[1], (s13 - S13[0]) / S13[1], (s23 - S23[0]) / S23[1]])
def unpack_real(x): return x[:3], x[3:6]
def unpack_cplx(x): return x[:3] * np.exp(1j * x[6:9]), x[3:6] * np.exp(1j * x[9:12])
def run(kind, order, nstart):
    best = None
    for _ in range(nstart):
        mags = 10 ** rng.uniform(-4, 0, size=6) * rng.choice([-1, 1], size=6)
        x0 = mags if kind == 'real' else np.concatenate([mags, rng.uniform(0, 2 * np.pi, size=6)])
        f = (lambda x: resid(*unpack_real(x), order)) if kind == 'real' else (lambda x: resid(*unpack_cplx(x), order))
        try:
            s = least_squares(f, x0, method='trf', x_scale='jac', max_nfev=600)
        except Exception:
            continue
        chi = float(np.sum(s.fun**2))
        if best is None or chi < best[0]: best = (chi, s.x)
    return best
for kind, nstart in (('real', 1500), ('complex', 400)):
    for order in ('NO', 'IO'):
        chi, x = run(kind, order, nstart)
        a, c = unpack_real(x) if kind == 'real' else unpack_cplx(x)
        me, mn, r, s12, s13, s23, U, Me, Mn, We, idx = observables(a, c, order)
        print(f'\n{kind} texture, {order}: best chi^2 = {chi:.2f}  ({nstart} starts)')
        print(f'    m_e/m_mu {me[0]/me[1]:.5f} (obs {ME[0]/ME[1]:.5f}),  m_mu/m_tau {me[1]/me[2]:.5f} (obs {ME[1]/ME[2]:.5f})')
        print(f'    r {r:.5f} (obs {OBS[order]["r"]:.5f}),  s12^2 {s12:.4f} (0.304),  s13^2 {s13:.5f} (0.0222),  s23^2 {s23:.4f} (0.50)')
        print('    pulls:', np.round(resid(a, c, order), 2))
        # absolute scale from the large splitting
        big = 2.51e-3 if order == 'NO' else 2.49e-3
        span = (mn[2]**2 - mn[0]**2)
        sc = np.sqrt(big / span) if span > 0 else np.nan
        m = mn * sc
        mflav = We.conj().T @ (Mn * sc) @ We.conj()
        Uo = U
        J = np.imag(Uo[0, 0] * Uo[1, 1] * np.conj(Uo[0, 1]) * np.conj(Uo[1, 0]))
        print(f'    at this point: lightest mass {m[0]*1e3:.2f} meV, sum {m.sum()*1e3:.1f} meV, m_bb {abs(mflav[0,0])*1e3:.2f} meV, |J| {abs(J):.4f}')
        print('    |a| =', np.round(np.abs(a) / np.abs(a).max(), 6), ' |c| =', np.round(np.abs(c) / np.abs(c).max(), 6))
