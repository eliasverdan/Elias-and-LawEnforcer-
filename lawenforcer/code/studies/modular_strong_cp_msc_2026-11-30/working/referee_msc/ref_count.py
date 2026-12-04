"""Referee MSC, item 2: is tau redundant, and how many physical parameters are there?
(A) Count by the rank of the Jacobian of basis-independent invariants of (Y_Phi, Y_Sigma, F, F_L) under family
    rotations F -> U_L F, F^c -> U_R F^c (Y -> U_L^T Y U_R, F -> U_R^T F U_R, F_L -> U_L^T F_L U_L), with respect to
    the RAW parameters (couplings and tau). Rank = number of physical parameters (a lower bound if the list of
    invariants were incomplete; the analytic argument M = D M0 D gives the matching upper bound).
(B) The 18 observables of Test Y (6 quark masses, 3 CKM angles, delta_CKM (here J); 3 charged-lepton masses;
    dm21, dm31, 3 PMNS angles) as functions of the 16 physical parameters: rank of the Jacobian, the flat direction,
    and whether the loop invariant Im Tr(F^dag F Y^dag S) changes along it.
Run: py -3.11 ref_count.py > ref_count_out.txt"""
import math, cmath, itertools
import numpy as np

rng = np.random.default_rng(90210)
KQ = 1 / math.sqrt(12)
HB = np.array([0.87130, 0.000535, 0.013644, -0.490564])


def eis(tau, nmax=300):
    q = cmath.exp(2j * math.pi * tau); e4 = e6 = 1.0 + 0j; qn = 1.0 + 0j
    for n in range(1, nmax + 1):
        qn *= q
        if abs(qn) < 1e-40:
            break
        e4 += 240 * n ** 3 * qn / (1 - qn); e6 -= 504 * n ** 5 * qn / (1 - qn)
    return e4, e6


def tex(c, tau, herm):
    a, b, g, d, e = c; e4, e6 = eis(tau)
    M = np.array([[0, 0, a], [0, b, g * e6], [a, g * e6, d * e4 ** 3 + e * e6 ** 2]], complex)
    if herm:
        M[2, 0] = np.conj(a); M[2, 1] = np.conj(g) * e6
    return M


dg = lambda A: A.conj().T


def invariants(Y, S, F, FL, with_maj=True):
    """traces of words in matrices transforming as X -> U_R^dag X U_R."""
    W = [dg(Y) @ Y, dg(S) @ S, dg(Y) @ S]
    if with_maj:
        HL = FL @ dg(FL)
        W += [dg(F) @ F, dg(F) @ Y.T @ Y.conj() @ F, dg(F) @ Y.T @ S.conj() @ F, dg(F) @ S.T @ S.conj() @ F,
              dg(Y) @ HL @ Y, dg(Y) @ HL @ S, dg(S) @ HL @ S]
    W = W + [dg(W[2])]
    out = []
    for A in W:
        t = np.trace(A); out += [t.real, t.imag]
    for A, B in itertools.combinations_with_replacement(W, 2):
        t = np.trace(A @ B); out += [t.real, t.imag]
    for A, B, C in itertools.product(W[:5] if with_maj else W, repeat=3):
        t = np.trace(A @ B @ C); out += [t.real, t.imag]
    return np.array(out)


def jac(f, x, h=1e-5):
    return np.array([(f(x + h * e) - f(x - h * e)) / (2 * h) for e in np.eye(len(x))]).T


def svals(J):
    s = np.linalg.svd(J, compute_uv=False)
    return s / s[0]


print('(A) rank of the Jacobian of family-rotation invariants with respect to the raw parameters')
# --- P and CP: real couplings; F_L = F
def f_pcp(x, with_maj=True, with_tau=True):
    tau = complex(x[15], x[16])
    Y, S, F = tex(x[0:5], tau, False), tex(x[5:10], tau, False), tex(x[10:15], tau, False)
    return invariants(Y, S, F, F, with_maj)

for trial in range(3):
    x = np.concatenate([rng.uniform(0.5, 1.5, 15) * rng.choice([-1, 1], 15), [rng.uniform(0.15, 0.35), rng.uniform(1.1, 1.5)]])
    s = svals(jac(f_pcp, x))
    sd = svals(jac(lambda z: f_pcp(z, with_maj=False), x))
    print(f'  P and CP, 17 raw (Y 5, S 5, F 5, tau 2): singular values 13..17 / s1: '
          + ' '.join(f'{v:.1e}' for v in s[12:17]) + f'  -> rank {int((s > 1e-7).sum())}')
    print(f'     Dirac only (F dropped):             singular values  9..13 / s1: '
          + ' '.join(f'{v:.1e}' for v in sd[8:13]) + f'  -> rank {int((sd > 1e-7).sum())}')

# --- P only: Hermitian Dirac couplings (a, g complex), complex Majorana couplings, F_L(tau) = tex(conj c, tau)
def f_p(x):
    tau = complex(x[24], x[25])
    cy = [x[0] + 1j * x[1], x[2], x[3] + 1j * x[4], x[5], x[6]]
    cs = [x[7] + 1j * x[8], x[9], x[10] + 1j * x[11], x[12], x[13]]
    cf = [x[14 + 2 * i] + 1j * x[15 + 2 * i] for i in range(5)]
    Y, S = tex(cy, tau, True), tex(cs, tau, True)
    F, FL = tex(cf, tau, False), tex([np.conj(v) for v in cf], tau, False)
    return invariants(Y, S, F, FL)

for trial in range(2):
    x = np.concatenate([rng.uniform(0.5, 1.5, 24) * rng.choice([-1, 1], 24), [rng.uniform(0.15, 0.35), rng.uniform(1.1, 1.5)]])
    s = svals(jac(f_p, x))
    print(f'  P only, 26 raw (Y 7, S 7, F 10, tau 2): singular values 19..26 / s1: '
          + ' '.join(f'{v:.1e}' for v in s[18:26]) + f'  -> rank {int((s > 1e-7).sum())}')

# ---------------------------------------------------------------------------------------------------------- (B)
print('(B) the 18 observables against the 16 physical parameters (P and CP), in the basis M = M0')


def M0(c):
    a, b, g, x, psi = c
    return np.array([[0, 0, a], [0, b, g], [a, g, x * cmath.exp(1j * psi)]], complex)


def obs18(x, sII=1.0):
    Y, S, F = M0(x[0:5]), M0(x[5:10]), M0(x[10:15]); vt = x[15]
    h0, h1, h2, h3 = HB
    Mu, Md, Me = h0 * Y + KQ * h1 * S, h2 * Y + KQ * h3 * S, h2 * Y - 3 * KQ * h3 * S
    MD = h0 * Y - 3 * KQ * h1 * S
    mnu = sII * vt * F - MD @ np.linalg.inv(F) @ MD.T            # units: v^2 / w absorbed
    wu, Uu = np.linalg.eigh(Mu @ dg(Mu)); wd, Ud = np.linalg.eigh(Md @ dg(Md))
    V = dg(Uu) @ Ud
    s13 = abs(V[0, 2]); c13 = math.sqrt(1 - s13 ** 2)
    Jq = (V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1])).imag
    we, Ue = np.linalg.eigh(Me @ dg(Me)); wn, Un = np.linalg.eigh(mnu @ dg(mnu))
    P = dg(Ue) @ Un
    t13 = abs(P[0, 2]); k13 = math.sqrt(1 - t13 ** 2)
    o = list(0.5 * np.log(wu)) + list(0.5 * np.log(wd)) + [abs(V[0, 1]) / c13, abs(V[1, 2]) / c13, s13, 1e2 * Jq]
    o += list(0.5 * np.log(we))
    o += [math.log(wn[1] - wn[0]), math.log(wn[2] - wn[0]), abs(P[0, 1]) / k13, abs(P[1, 2]) / k13, t13]
    Jl = (P[0, 1] * P[1, 2] * np.conj(P[0, 2]) * np.conj(P[1, 1])).imag
    return np.array(o), Jl


def inv_loop(x):
    Y, S, F = M0(x[0:5]), M0(x[5:10]), M0(x[10:15])
    return np.trace(dg(F) @ F @ dg(Y) @ S).imag


for trial in range(4):
    x = np.concatenate([rng.uniform(0.5, 1.5, 4) * rng.choice([-1, 1], 4), [rng.uniform(0.5, 2.5)],
                        rng.uniform(0.5, 1.5, 4) * rng.choice([-1, 1], 4), [rng.uniform(0.5, 2.5)],
                        rng.uniform(0.5, 1.5, 4) * rng.choice([-1, 1], 4), [rng.uniform(0.5, 2.5)], [rng.uniform(0.3, 1.0)]])
    J = jac(lambda z: obs18(z)[0], x, 1e-6)
    U, s, Vt = np.linalg.svd(J)
    null = Vt[-1]
    Jc = J[:13]; sc = np.linalg.svd(Jc, compute_uv=False)
    g_inv = np.array([(inv_loop(x + 1e-6 * e) - inv_loop(x - 1e-6 * e)) / 2e-6 for e in np.eye(16)])
    g_Jl = np.array([(obs18(x + 1e-6 * e)[1] - obs18(x - 1e-6 * e)[1]) / 2e-6 for e in np.eye(16)])
    print(f'  point {trial}: singular values 14, 15, 16 of the 18 x 16 Jacobian / s1: {s[13] / s[0]:.1e} {s[14] / s[0]:.1e} '
          f'{s[15] / s[0]:.1e};  13 charged observables: rank {int((sc > 1e-7 * sc[0]).sum())} (10 Dirac parameters), '
          f'max |d/dMajorana| = {np.abs(Jc[:, 10:]).max():.1e}')
    print(f'      flat direction: weight on the Dirac parameters {np.linalg.norm(null[:10]):.1e}, on (a_F, b_F, g_F, |X_F|, psi_F, v_t) '
          + np.array2string(null[10:], precision=2) + f';  along it: d(loop invariant)/dt = {g_inv @ null:+.3f} '
          f'(invariant {inv_loop(x):+.3f}), d(J_PMNS)/dt = {g_Jl @ null:+.2e}')

# follow the flat direction and look for a zero of the invariant at fixed 18 observables
print('  following the flat direction by predictor-corrector (18 observables held to 1e-9), tracking the invariant:')
for trial in range(4):
    x = np.concatenate([rng.uniform(0.5, 1.5, 4) * rng.choice([-1, 1], 4), [rng.uniform(0.5, 2.5)],
                        rng.uniform(0.5, 1.5, 4) * rng.choice([-1, 1], 4), [rng.uniform(0.5, 2.5)],
                        rng.uniform(0.5, 1.5, 4) * rng.choice([-1, 1], 4), [rng.uniform(0.5, 2.5)], [rng.uniform(0.3, 1.0)]])
    o0 = obs18(x)[0]
    best = None
    for direction in (1, -1):
        y = x.copy(); prev = None; vals = [inv_loop(y)]
        for step in range(400):
            J = jac(lambda z: obs18(z)[0], y, 1e-6)
            null = np.linalg.svd(J)[2][-1]
            if prev is None:
                null *= direction
            elif null @ prev < 0:
                null = -null
            prev = null
            y = y + 0.01 * null
            for _ in range(4):                                   # Newton correction back to the level set
                r = obs18(y)[0] - o0
                y = y - np.linalg.lstsq(jac(lambda z: obs18(z)[0], y, 1e-6), r, rcond=1e-9)[0]
            if not np.all(np.isfinite(y)) or np.abs(obs18(y)[0] - o0).max() > 1e-6:
                break
            vals.append(inv_loop(y))
            if vals[-1] * vals[0] < 0:
                best = (direction, step + 1, np.abs(obs18(y)[0] - o0).max()); break
        if best:
            break
    print(f'    start {trial}: invariant at start {inv_loop(x):+.4f}; '
          + (f'changes sign after {best[1]} steps of 0.01 (direction {best[0]:+d}), observables still within {best[2]:.1e}'
             if best else f'no sign change within 400 steps each way (range {min(vals):+.4f} .. {max(vals):+.4f} on the last branch)'))
