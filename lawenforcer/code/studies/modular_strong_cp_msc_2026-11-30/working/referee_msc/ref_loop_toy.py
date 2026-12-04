"""Referee MSC, item 3: independent toy check of the loop identity. Does not use the 48 x 48 construction or the
191-invariant basis. Neutral-lepton Majorana matrix  N = [[0, M_D], [M_D^T, v F]],  M_D = p Y + s S,
Y, S general complex 3 x 3, F complex symmetric, p, s, v complex numbers (the neutral components of Phi, Sigma and
the Delta_R vev). Q(p, s, v) = tr[(N^dag N)^2] is a polynomial; its part proportional to |v|^2 is a Hermitian form
in (p, s):  Q2 = alpha |p|^2 + beta |s|^2 + 2 Re(gamma conj(p) s) = ... + 2 Re(gamma) Re(p* s) - 2 Im(gamma) Im(p* s).
The coefficient of Im(conj(p) s) is c_odd = -2 Im(gamma). It is extracted numerically from evaluations of Q and
regressed on a list of candidate traces.
By hand: N^dag N = [[M_D* M_D^T, v M_D* F], [v* F^dag M_D^T, M_D^dag M_D + |v|^2 F^dag F]], so the |v|^2 part of the
trace of the square is 2 tr(M_D* F F^dag M_D^T) + 2 tr(M_D^dag M_D F^dag F) = 4 tr(F^dag F M_D^dag M_D) (F symmetric),
and tr(H M_D^dag M_D) contains 2 Re(conj(p) s Tr(H Y^dag S)): c_odd = -8 Im Tr(H Y^dag S), H = F^dag F.
Run: py -3.11 ref_loop_toy.py > ref_loop_toy_out.txt"""
import math, cmath
import numpy as np

rng = np.random.default_rng(31337)


def Q(Y, S, F, p, s, v):
    MD = p * Y + s * S
    N = np.block([[np.zeros((3, 3)), MD], [MD.T, v * F]])
    A = N.conj().T @ N
    return np.trace(A @ A).real


def c_odd(Y, S, F):
    """coefficient of |v|^2 Im(conj(p) s) in Q, from evaluations only."""
    def Q2(p, s):                                   # |v|^2 part: Q = Q0 + |v|^2 Q2 + |v|^4 Q4, three values of |v|^2
        x = np.array([0.0, 1.0, 4.0])
        q = np.array([Q(Y, S, F, p, s, math.sqrt(t)) for t in x])
        return np.linalg.solve(np.vander(x, 3, increasing=True), q)[1]
    # Hermitian form: Q2(1, i) - Q2(1, -i) = -4 Im(gamma) ... with conj(p) s = i: Im = 1; = -i: Im = -1
    return (Q2(1.0, 1j) - Q2(1.0, -1j)) / 2.0


def gen():
    return rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))


def csym():
    A = gen(); return (A + A.T) / 2


def herm():
    A = gen(); return (A + A.conj().T) / 2


def cands(Y, S, F):
    H = F.conj().T @ F
    d = lambda A: A.conj().T
    return {'ImTr(H Yd S)': np.trace(H @ d(Y) @ S).imag,
            'ImTr(H^T Yd S)': np.trace(H.T @ d(Y) @ S).imag,
            'ImTr(H Y Sd)': np.trace(H @ Y @ d(S)).imag,
            'ImTr(H^T Y Sd)': np.trace(H.T @ Y @ d(S)).imag,
            'ImTr(H Y^T S*)': np.trace(H @ Y.T @ S.conj()).imag,
            'ImTr(H)ImTr(Yd S)': np.trace(H).real * np.trace(d(Y) @ S).imag,
            'ImTr(F Yd S F*)': np.trace(F @ d(Y) @ S @ F.conj()).imag,
            'ImTr(Yd S)': np.trace(d(Y) @ S).imag}


# ---- general complex matrices: regression
X, c = [], []
for _ in range(60):
    Y, S, F = gen(), gen(), csym()
    cd = cands(Y, S, F); X.append(list(cd.values())); c.append(c_odd(Y, S, F))
X, c = np.array(X), np.array(c); lab = list(cd.keys())
a, *_ = np.linalg.lstsq(X, c, rcond=None)
print('general complex Y, S, complex symmetric F, 60 samples; regression of c_odd on', len(lab), 'candidate traces')
print('  (ImTr(F Yd S F*) is the same number as ImTr(H Yd S), since F* F = F^dag F for symmetric F, and ImTr(H Y^T S*) = '
      f'-ImTr(H^T Yd S): rank of the candidate matrix = {np.linalg.matrix_rank(X)}; lstsq splits -8 as -4 -4 over the two equal columns)')
for l, v in zip(lab, a):
    print(f'  {l:20s} {v:+.6f}')
print(f'  residual {np.linalg.norm(X @ a - c) / np.linalg.norm(c):.1e}')
r1 = c / X[:, 0]
print(f'  direct ratio c_odd / ImTr(H Yd S): min {r1.min():+.10f}, max {r1.max():+.10f}')
# single-candidate fits: only the first has zero residual
for j, l in enumerate(lab):
    aj = (X[:, j] @ c) / (X[:, j] @ X[:, j])
    print(f'  one-term fit on {l:20s}: coefficient {aj:+.4f}, residual {np.linalg.norm(aj * X[:, j] - c) / np.linalg.norm(c):.2e}')

# ---- limits
Y, S, F = herm(), herm(), csym(); H = F.conj().T @ F
print(f'(a) Hermitian Y, S: c_odd = {c_odd(Y, S, F):+.8f};  -8 ImTr(H Y S) = {-8 * np.trace(H @ Y @ S).imag:+.8f};  '
      f'= -4i... check 4 Im-free form: -(8/2i) Tr(H [Y, S]) = {(-8 / 2j * np.trace(H @ (Y @ S - S @ Y))).real:+.8f}')
Y, S, F = gen().real, gen().real, csym().real
print(f'(b) all real: c_odd = {c_odd(Y, S, F):+.2e}')
Y, S, F = gen(), gen(), csym().real
print(f'    real F only, complex Y, S: c_odd = {c_odd(Y, S, F):+.4f} (non-zero: a real Majorana matrix is not enough)')
Y, S, F = gen().real, gen().real, csym()
print(f'    real Y, S, complex F: c_odd = {c_odd(Y, S, F):+.4f} (non-zero in general: Im of H = F^dag F against [Y^T S]_antisym)')
Y, S = gen(), gen(); F = np.eye(3) * 0.7
print(f'    F proportional to 1: c_odd = {c_odd(Y, S, F):+.4f} = -8 |f|^2 ImTr(Yd S) = {-8 * 0.49 * np.trace(Y.conj().T @ S).imag:+.4f}')


# ---- (c) on the texture, own Eisenstein series
def eis(tau, nmax=300):
    q = cmath.exp(2j * math.pi * tau); e4 = e6 = 1.0 + 0j; qn = 1.0 + 0j
    for n in range(1, nmax + 1):
        qn *= q
        if abs(qn) < 1e-40:
            break
        e4 += 240 * n ** 3 * qn / (1 - qn); e6 -= 504 * n ** 5 * qn / (1 - qn)
    return e4, e6


def tex(c, tau):
    a, b, g, d, e = c; e4, e6 = eis(tau)
    return np.array([[0, 0, a], [0, b, g * e6], [a, g * e6, d * e4 ** 3 + e * e6 ** 2]], complex)


for lab_, taus in (('Re tau = 0', lambda: complex(0, rng.uniform(0.7, 2))),
                   ('Re tau = 1/2', lambda: complex(0.5, rng.uniform(0.9, 2))),
                   ('|tau| = 1', lambda: cmath.exp(1j * rng.uniform(math.pi / 3, 2 * math.pi / 3))),
                   ('generic tau', lambda: complex(rng.uniform(-0.45, 0.45), rng.uniform(1.05, 2)))):
    v, vn = [], []
    for _ in range(200):
        tau = taus()
        Y, S, F = tex(rng.normal(size=5), tau), tex(rng.normal(size=5), tau), tex(rng.normal(size=5), tau)
        co = c_odd(Y, S, F)
        v.append(abs(co)); vn.append(abs(co) / (8 * np.linalg.norm(F) ** 2 * np.linalg.norm(Y) * np.linalg.norm(S)))
        assert abs(co + 8 * np.trace(F.conj().T @ F @ Y.conj().T @ S).imag) < 1e-6 * (1 + abs(co)) + 1e-7 * np.linalg.norm(F) ** 2 * np.linalg.norm(Y) * np.linalg.norm(S) * 8
    print(f'(c) texture, real couplings, {lab_:12s}: |c_odd| / (8 |F|^2 |Y| |S|): median {np.median(vn):.2e}, max {max(vn):.2e}')

# ---- leading entry on the texture: Im (Yd S)_33 = (d_Y e_S - e_Y d_S) Im(conj(B) C)
tau = 0.23 + 1.2j; cy, cs = rng.normal(size=5), rng.normal(size=5)
e4, e6 = eis(tau); B, C = e4 ** 3, e6 ** 2
Y, S = tex(cy, tau), tex(cs, tau)
print(f'Im(Yd S)_33 = {(Y.conj().T @ S)[2, 2].imag:+.8f};  (d_Y e_S - e_Y d_S) Im(conj(B) C) = '
      f'{(cy[3] * cs[4] - cy[4] * cs[3]) * (np.conj(B) * C).imag:+.8f};  Im(Yd S)_11, _22 = '
      f'{(Y.conj().T @ S)[0, 0].imag:+.1e}, {(Y.conj().T @ S)[1, 1].imag:+.1e}')
