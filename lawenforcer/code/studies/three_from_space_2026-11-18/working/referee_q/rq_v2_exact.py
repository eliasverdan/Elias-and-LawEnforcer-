# Referee Q: an EXPLICIT exact fit of the ten quark observables at 2e16 GeV by the complex extended texture (V2,
# 12 parameters), against REPORT_Q3's statement that chi^2 = 3.22 is its minimum there. Prints the matrices.
import numpy as np
from rq_core import *
rng = np.random.default_rng(5)
T = tgt('2e16')
def mats(x):
    z = np.exp(x[0::2] + 1j * x[1::2]); return V2(*z[0:4]), V2(*z[4:8])
def fun(x):
    Mu, Md = mats(x); return np.concatenate([res13(obs13(Mu, Md, np.eye(3)), T, QIDX), np.zeros(6)])
vals = []
shown = False
for k in range(40):
    while True:
        a = real_v2_exact(T[0:3], rng.choice([-1, 1], 3), rng.random()); b = real_v2_exact(T[3:6], rng.choice([-1, 1], 3), rng.random())
        if a is not None and b is not None: break
    z = np.concatenate([a, b]).astype(complex) * np.exp(1j * rng.normal(scale=1.0, size=8))
    s = least_squares(fun, np.ravel(np.column_stack([np.log(np.abs(z)), np.angle(z)])), method='lm', x_scale='jac', max_nfev=4000)
    vals.append(2 * s.cost)
    if 2 * s.cost < 1e-10 and not shown:
        shown = True
        Mu, Md = mats(s.x); o = obs13(Mu, Md, np.eye(3))
        print('explicit exact solution, chi2 = %.3e' % (2 * s.cost))
        np.set_printoptions(precision=8, linewidth=115)
        print('M_u (a0, a1, a2, c) =', np.array([Mu[1,1], Mu[0,1], Mu[0,0], Mu[0,2]]))
        print('M_d (a0, a1, a2, c) =', np.array([Md[1,1], Md[0,1], Md[0,0], Md[0,2]]))
        for i in QIDX: print(f'   {N13[i]:5s} fit {abs(o[i]):.6e}  target {T[i]:.6e}')
        # second, independent evaluation of the observables by SVD instead of the Hermitian eigenproblem
        Uu, su, _ = np.linalg.svd(Mu); Ud, sd, _ = np.linalg.svd(Md); V = Uu[:, ::-1].conj().T @ Ud[:, ::-1]
        print('   by SVD: masses', su[::-1], sd[::-1]); print('   by SVD: |Vus|,|Vcb|,|Vub| =', abs(V[0,1]), abs(V[1,2]), abs(V[0,2]),
              ' J =', np.imag(V[0,1]*V[1,2]*np.conj(V[0,2])*np.conj(V[1,1])))
v = np.sort(vals)
print('40 starts, chi2 values sorted:', np.array2string(v, precision=3, max_line_width=115))
print('number below 1e-6:', int(np.sum(v < 1e-6)), ' number in [3.2, 3.3]:', int(np.sum((v > 3.2) & (v < 3.3))))
