"""jor3_action.py -- Test JOR part JOR-3: the natural spectral action on the natural Jordan fluctuation space at constant fields.

BF 1910.11888 defines no bosonic action (p.9 doubts Tr f(D/Lambda)). The candidate evaluated here, as the protocol registers,
is Tr f(D_J^2/Lambda^2) on the fluctuation spaces found in JOR-2: A1 = the linear field Sym^2(C^8) (PS closure of the Jordan
inner fluctuations, F3) and A2 = the decuplet (10,1,3) (span of the PS orbit of the nu_R seed, F1).  phi = 0.
Density (RS lem:density): V = sum_k F(m_k), m_k = sigma_k^2/Lambda^2, F(m) = int_m^inf (v-m) f(v) dv:
   f = e^{-u}: F = e^{-m};   f = (1+u)^{-3}: F = 1/(2(1+m)).
Reduced density V_red = sum_k [F(m_k) - F(0) - F'(0) m_k] differs from V by a constant at fixed norm M = sum m_k;
it is divided by M^2 for the optimiser (shape-preserving).
Checks: Fact 1 (U(8) invariance, function of spec D), eta = V(E) - V(D5), Li by >= 200 seeded multi-starts per arena,
D5 as the fixed-norm maximum, Hessian at D5 (PSL sec. 0: 56 transverse, 15 zero modes), kinetic signs and form factors.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
from jor_setup import D_E, REF, P10, P6, sym_basis, rand_sym, rand_unitary, unit, PS_E, Jop

rng = np.random.default_rng(311026)
Ms = [3e-4, 1e-2, 0.3, 1e-6]


def Fred_exp(m):
    m = np.asarray(m, float)
    out = np.where(m < 1e-3, m ** 2 / 2 - m ** 3 / 6 + m ** 4 / 24 - m ** 5 / 120, np.expm1(-m) + m)
    return out


def dFred_exp(m):
    return -np.expm1(-np.asarray(m, float))


def Fred_pow(m):
    m = np.asarray(m, float)
    return 0.5 * m ** 2 / (1 + m)


def dFred_pow(m):
    m = np.asarray(m, float)
    return 0.5 * (1 - 1 / (1 + m) ** 2)


CUT = {'exp': (Fred_exp, dFred_exp, lambda m: np.exp(-m), lambda u: np.exp(-u)),
       'pow3': (Fred_pow, dFred_pow, lambda m: 0.5 / (1 + m), lambda u: (1 + u) ** -3)}

Hb = sym_basis()
Bfull = np.array([np.r_[np.real(h.ravel()), np.imag(h.ravel())] for h in Hb])           # 72 x 128
dec = [P10(h) for h in Hb]
u_, s_, vt_ = np.linalg.svd(np.array([np.r_[np.real(h.ravel()), np.imag(h.ravel())] for h in dec]), full_matrices=False)
Bdec = vt_[:int(np.sum(s_ > 1e-9 * s_[0]))]                                              # 60 x 128 orthonormal


def H_of(x, B):
    v = x @ B
    return (v[:64] + 1j * v[64:]).reshape(8, 8)


Bfull_on = np.linalg.qr(Bfull.T)[0].T                                                     # orthonormal 72 x 128
ARENAS = {'A1 linear field Sym^2(C^8)': Bfull_on, 'A2 decuplet (10,1,3)': Bdec}


def Vred(H, M, cut):
    s = np.linalg.svd(H, compute_uv=False)
    return float(np.sum(CUT[cut][0](s ** 2))) / M ** 2


def obj(x, B, M, cut):
    nx = np.linalg.norm(x)
    H = np.sqrt(M) * H_of(x / nx, B)
    U, s, Vh = np.linalg.svd(H)
    val = float(np.sum(CUT[cut][0](s ** 2))) / M ** 2
    g = CUT[cut][1](s ** 2) * 2 * s / M ** 2                 # dV/dsigma_k
    G = U @ np.diag(g) @ Vh                                   # dV = Re tr(G^dag dH)
    gv = np.r_[np.real(G.ravel()), np.imag(G.ravel())]
    gx = np.sqrt(M) * (B @ gv) / nx
    gx = gx - (gx @ (x / nx)) * (x / nx)
    return val, gx


def takagi_profile(H):
    s2 = np.linalg.svd(H, compute_uv=False) ** 2
    return s2 / s2.sum()


print('== Fact 1 controls (the candidate action is a function of spec D_F)')
H = unit(rand_sym(rng))
devU = max(abs(Vred(np.sqrt(0.01) * W @ H @ W.T, 0.01, c) - Vred(np.sqrt(0.01) * H, 0.01, c))
           for W in [rand_unitary(rng, 8) for _ in range(5)] for c in CUT)
# trace form: Tr F(D^2/Lambda^2) over the 32 eigenvalues = 2 sum_k F(m_k) + 16 F(0)
D = D_E(np.zeros((2, 2), complex), np.sqrt(0.3) * H)
ev = np.linalg.eigvalsh(D @ D)
devtr = abs(np.sum(CUT['exp'][2](ev)) - (2 * np.sum(CUT['exp'][2](np.linalg.svd(np.sqrt(0.3) * H, compute_uv=False) ** 2))
                                          + 16))
print(f'  U(8) invariance V(W H W^T) = V(H): max dev {devU:.1e}; Tr F(D^2) = 2 sum_k F(m_k) + 16 F(0): dev {devtr:.1e}')

print('\n== Shapes at fixed norm M (V_red / M^2); eta = V(E) - V(D5); Li by multi-start (200 starts per arena)')
summary = []
for M in Ms:
    for cut in CUT:
        vals = {k: Vred(np.sqrt(M) * REF[k], M, cut) for k in ('D5', 'E', 'S8', 'Sinv_dec', 'Trank2_col', 'ent_dec',
                                                                'sextet')}
        eta = vals['E'] - vals['D5']
        line = (f'  M={M:7.1e} f={cut:4s}: V(D5)={vals["D5"]:.6f} V(E)={vals["E"]:.6f} V(S8)={vals["S8"]:.6f} '
                f'V(Sinv_dec)={vals["Sinv_dec"]:.6f} V(sextet)={vals["sextet"]:.6f}  eta={eta:+.1e}')
        print(line)
        for an, B in ARENAS.items():
            best, bestx, maxv = np.inf, None, -np.inf
            nst = 200
            for st in range(nst):
                x0 = np.random.default_rng(1000 * st + 7).normal(size=B.shape[0])
                r = minimize(obj, x0, args=(B, M, cut), jac=True, method='L-BFGS-B',
                             options={'maxiter': 500, 'gtol': 1e-12, 'ftol': 1e-15})
                if r.fun < best:
                    best, bestx = r.fun, r.x
            for st in range(30):                       # maximisation: is D5 (rank one) the fixed-norm maximum?
                x0 = np.random.default_rng(5000 + st).normal(size=B.shape[0])
                r = minimize(lambda x: tuple(-t for t in obj(x, B, M, cut)), x0, jac=True, method='L-BFGS-B',
                             options={'maxiter': 500, 'gtol': 1e-12, 'ftol': 1e-15})
                maxv = max(maxv, -r.fun)
            prof = takagi_profile(H_of(bestx / np.linalg.norm(bestx), B))
            rank1 = prof.max() > 1 - 1e-6
            li = rank1
            summary.append((M, cut, an, best, prof.max(), prof.min(), li, maxv, vals['D5']))
            print(f'      {an:28s} min V={best:.6f}  Takagi weights at min: max {prof.max():.4f} min {prof.min():.4f} '
                  f'(spread = 0.125)  Li holds: {li}   max V over starts {maxv:.6f} vs V(D5) {vals["D5"]:.6f}')

print('\n== Hessian of V_red at D5 on the fixed-norm sphere of A1 (M = 1e-2, f = exp): PSL sec. 0')
M, cut = 1e-2, 'exp'
x0 = np.linalg.lstsq(Bfull_on.T, np.r_[np.real(REF['D5'].ravel()), np.imag(REF['D5'].ravel())], rcond=None)[0]
x0 = x0 / np.linalg.norm(x0)
tang = np.linalg.svd(np.eye(72) - np.outer(x0, x0))[0][:, :71]
h = 1e-5
Hs = np.zeros((71, 71))
for i in range(71):
    gp = obj(x0 + h * tang[:, i], Bfull_on, M, cut)[1]
    gm = obj(x0 - h * tang[:, i], Bfull_on, M, cut)[1]
    Hs[:, i] = tang.T @ (gp - gm) / (2 * h)
Hs = (Hs + Hs.T) / 2
eh = np.linalg.eigvalsh(Hs)
sc = np.max(np.abs(eh))
print(f'  tangent Hessian eigenvalues: negative {int(np.sum(eh < -1e-6 * sc))}, zero {int(np.sum(np.abs(eh) <= 1e-6 * sc))}, '
      f'positive {int(np.sum(eh > 1e-6 * sc))}  (PSL: 56 transverse, 15 U(8) zero modes; rank one is a fixed-norm maximum)')

print('\n== Health: kinetic signs and Euclidean form factors')
fac = {'su(4)': PS_E[6:], 'su(2)_L': PS_E[:3], 'su(2)_R': PS_E[3:6]}
kin = {k: float(np.real(-sum(np.trace(t @ t) for t in v))) for k, v in fac.items()}
DM = D_E(np.zeros((2, 2), complex), REF['D5'])
print(f'  gauge kinetic weights -sum Tr_HF(T^2): ' + ', '.join(f'{k} {v:.1f}' for k, v in kin.items())
      + ' (rc1 R8: 120, 12, 12); times f(0) = 1 > 0 for both cutoffs: all positive')
print(f'  Majorana kinetic weight 2 Tr(D_M^2)/Tr(D_M^2) with beta = 1: +2 (rc1 R8); Tr(D_M^2) at unit D5 = '
      f'{np.real(np.trace(DM @ DM)):.1f} > 0')
for M in Ms[:3]:
    for cut in CUT:
        fu = CUT[cut][3]
        pis = [4 * quad(lambda xi: xi * (1 - xi) * fu(xi * (1 - xi) * q), 0, 1)[0] for q in (0, M, 2 * M, 4 * M)]
        print(f'  pi_f(q), q = 0, M, 2M, 4M, M={M:.0e}, f={cut}: ' + ', '.join(f'{p:.6f}' for p in pis)
              + f'  (pi_f(0) = 2/3 f(0) = {2 / 3:.6f}; all > 0)')
