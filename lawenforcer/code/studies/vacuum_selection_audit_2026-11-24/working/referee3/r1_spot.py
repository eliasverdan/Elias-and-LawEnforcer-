"""r1_spot.py -- referee 3: independent spot checks of table entries (F(hw), best F, ratio), T1/T2 identities, Hessian counts."""
import sys, time
import numpy as np
from ref_lib import *

np.set_printoptions(linewidth=200, precision=6, suppress=True)


def lam2_from_C(CV, CA, Fhw):
    return None


def report(name, T, CA, lam2, claim, nstart=24, real_too=False, hess=False, f=None):
    t0 = time.time()
    d = T.shape[1]
    if f is not None:
        check_rep(T, f)
    CV = np.trace(casimir(T)).real / d
    v = hw_vector(T)
    Fh = F(v, T)
    Fh_formula = lam2 ** 2 + CA / 4 * lam2
    mu_h = mu2(v, T)
    rng = np.random.default_rng(5)
    res = max(abs(t1_residual(rng.normal(size=d) + 1j * rng.normal(size=d), T, CA)) for _ in range(5))
    fb, Hb, vals = multistart(T, nstart=nstart, seed=3, extra=[v + 0.05 * (rng.normal(size=d) + 1j * rng.normal(size=d))])
    nu, w = unbroken(Hb, T)
    nuh, wh = unbroken(v, T)
    line = (f'{name:14s} dim {d:4d} C_V={CV:.5f} |mu(hw)|^2={mu_h:.5f} (|lam|^2={lam2:.5f})  F(hw)={Fh:.6f} (T2: {Fh_formula:.6f})  '
            f'best={fb:.6f}  ratio={fb / Fh:.6f}  claim={claim}  T1 resid={res:.1e}\n'
            f'{"":14s} hw: unbroken {nuh}, masses {spectrum_str(wh)};  max: unbroken {nu}, |mu|^2/|lam|^2={mu2(Hb, T) / lam2:.4f}, masses {spectrum_str(w)}; '
            f'{np.sum(vals > fb - 1e-6 * fb)}/{len(vals)} starts at best')
    if real_too:
        fr, Hr, valsr = multistart(T, nstart=nstart, seed=4, real=True)
        line += f'\n{"":14s} real-coefficient starts: best={fr:.6f} ratio={fr / Fh:.6f}'
    if hess:
        Q = hessian_Q(T, v, CA)
        e = np.linalg.eigvalsh(Q)
        # v itself is a null vector of the projected Q: remove one zero
        npos = int(np.sum(e > 1e-7)); nneg = int(np.sum(e < -1e-7)); nz = len(e) - npos - nneg - 1
        line += f'\n{"":14s} Hessian Q at hw: max eig {e[-1]:+.5f}; {npos} positive, {nz} zero, {nneg} negative'
    line += f'   [{time.time() - t0:.1f}s]'
    print(line, flush=True)
    return fb / Fh


which = sys.argv[1:] or ['all']


def want(k):
    return 'all' in which or k in which


# ---------------- SU(5)
if want('su5'):
    f5 = su_fund(5); fs = struct_consts(f5)
    t10 = sub(tensor(f5, f5), C2=36 / 5, dim=10)
    report('SU5 5', f5, 10, 4 / 5, '1 (single orbit)', f=fs)
    report('SU5 10', t10, 10, 6 / 5, '1.247748', hess=True, f=fs)
    t24 = sub(tensor(f5, dual(f5)), C2=10, dim=24)
    report('SU5 24', t24, 10, 2, '25/18=1.388889', hess=True, f=fs)
    t15 = top(f5, f5, 15)
    report('SU5 15', t15, 10, 16 / 5, '1', hess=True, f=fs)
    t45 = top(t10, dual(f5), 45)
    report('SU5 45', t45, 10, 14 / 5, '1 (numerical)', nstart=60, hess=True, f=fs)
    t50 = top(t10, t10, 50)
    report('SU5 50', t50, 10, 24 / 5, '1 (numerical)', nstart=60, hess=True, f=fs)
    t75 = top(t10, dual(t10), 75)
    report('SU5 75', t75, 10, 4, '1.184615', nstart=30, hess=True, f=fs)

# ---------------- SU(4), SU(3), SU(6), SU(7), SU(2)
if want('su4'):
    f4 = su_fund(4); fs = struct_consts(f4)
    t6 = sub(tensor(f4, f4), C2=5, dim=6)
    report('SU4 6', t6, 8, 1, '5/3=1.666667', hess=True, f=fs)
    t20 = top(f4, t6, 20)
    report('SU4 20 (110)', t20, 8, 11 / 4, '1.006380', nstart=60, hess=True, f=fs)
    t15 = sub(tensor(f4, dual(f4)), C2=8, dim=15)
    report('SU4 15', t15, 8, 2, '4/3', hess=True, f=fs)
    t20p = top(t6, t6, 20)
    report('SU4 20p (020)', t20p, 8, 4, '6/5', hess=True, f=fs)
if want('su3'):
    f3 = su_fund(3); fs = struct_consts(f3)
    t8 = sub(tensor(f3, dual(f3)), C2=6, dim=8)
    report('SU3 8', t8, 6, 2, '9/7=1.285714', hess=True, f=fs)
    t6 = top(f3, f3, 6)
    t15 = top(t6, dual(f3), 15)
    report('SU3 15 (21)', t15, 6, 14 / 3, '1 (numerical)', nstart=60, hess=True, f=fs)
if want('su67'):
    f6 = su_fund(6); fs = struct_consts(f6)
    t15 = sub(tensor(f6, f6), C2=28 / 3, dim=15)
    report('SU6 15', t15, 12, 4 / 3, '14/13=1.076923', hess=True, f=fs)
    t20 = sub(tensor(t15, f6), C2=21 / 2, dim=20)
    report('SU6 20', t20, 12, 3 / 2, '1 (F constant)', hess=True, f=fs)
    f7 = su_fund(7); fs = struct_consts(f7)
    t21 = sub(tensor(f7, f7), C2=80 / 7, dim=21)
    report('SU7 21', t21, 14, 10 / 7, '1 (proved)', hess=True, f=fs)
if want('su2'):
    for j, cl in ((1, '4/3'), (1.5, '1 const'), (2, '1 tie'), (3, '1 tie'), (4, '1 tie')):
        T = su2_spin(j)
        report(f'SU2 j={j}', T, 4, 2 * j * j, cl, nstart=40, hess=True)
        # cat family check of T6a / T6b
        d = T.shape[1]
        vp = np.zeros(d, complex); vp[0] = 1; vm = np.zeros(d, complex); vm[-1] = 1
        Fc = [F(np.cos(a) * vp + np.sin(a) * np.exp(1j * ph) * vm, T) for a in (0.3, 0.7, np.pi / 4) for ph in (0, 1.1)]
        print(f'{"":14s} cat family a v+ + b v-: F = {np.round(Fc, 6)}  (F(hw) = {F(vp, T):.6f})')

# ---------------- G2
if want('g2'):
    T = g2_seven(); fs = struct_consts(T)
    report('G2 7', T, 8, 2 / 3, '3/2', hess=True, f=fs)
    t14 = sub(tensor(T, T), C2=8, dim=14)
    report('G2 14', t14, 8, 2, '5/4', hess=True, f=fs)
    t27 = top(T, T, 27)
    report('G2 27', t27, 8, 8 / 3, '7/6', hess=True, f=fs)

# ---------------- SO(10)
if want('so10'):
    V = so_vec(10); fs = struct_consts(V)
    S = so_spinor(10)
    report('SO10 10', V, 16, 1, '9/5', hess=True, f=fs)
    report('SO10 16', S, 16, 5 / 4, '1.228571', hess=True, f=fs)
    t54 = top(V, V, 54)
    report('SO10 54', t54, 16, 4, '25/18=1.388889', hess=True, f=fs)
    t45 = sub(tensor(V, V), C2=16, dim=45)
    report('SO10 45', t45, 16, 2, '4/3', hess=True, f=fs)
    np.save('so10_45.npy', t45)
if want('so10big'):
    V = so_vec(10); fs = struct_consts(V)
    S = so_spinor(10)
    t144 = top(V, S, 144)
    report('SO10 144', t144, 16, 9 / 4, '1.089500', nstart=16, hess=True, f=fs)
    t126 = top(S, S, 126)
    report('SO10 126', t126, 16, 5, '1 (numerical)', nstart=16, hess=True, f=fs)
    t45 = sub(tensor(V, V), C2=16, dim=45)
    t120 = sub(tensor(t45, V), C2=21, dim=120)
    report('SO10 120', t120, 16, 3, '1.163265', nstart=16, real_too=True, hess=True, f=fs)
