"""Referee MSC, item 1 and part of item 2: tree level, written independently of msc_lib.py.
Own Eisenstein series by Lambert series: E4 = 1 + 240 sum n^3 q^n/(1-q^n), E6 = 1 - 504 sum n^5 q^n/(1-q^n).
Run: py -3.11 ref_tree.py > ref_tree_out.txt"""
import math, cmath, itertools
import numpy as np

rng = np.random.default_rng(424242)
KQ = 1 / math.sqrt(12)
HB = np.array([0.87130, 0.000535, 0.013644, -0.490564])


def eis(tau, nmax=200):
    q = cmath.exp(2j * math.pi * tau)
    e4, e6 = 1.0 + 0j, 1.0 + 0j
    qn = 1.0 + 0j
    for n in range(1, nmax + 1):
        qn *= q
        if abs(qn) < 1e-40:
            break
        e4 += 240 * n ** 3 * qn / (1 - qn)
        e6 -= 504 * n ** 5 * qn / (1 - qn)
    return e4, e6


def tex(c, tau, k=6, herm=True):
    """c = (a, b, g, d, e). herm: a' = conj a, g' = conj g (Dirac under P). Otherwise symmetric (Majorana)."""
    a, b, g, d, e = c
    e4, e6 = eis(tau)
    if k == 6:
        A, X = e6, d * e4 ** 3 + e * e6 ** 2
    elif k == 4:
        A, X = e4, d * e4 ** 2
    M = np.zeros((3, 3), complex)
    M[0, 2] = a; M[1, 1] = b; M[1, 2] = g * A; M[2, 2] = X
    M[2, 0] = np.conj(a) if herm else a
    M[2, 1] = (np.conj(g) if herm else g) * A
    return M


def rtau(fd=False):
    while True:
        t = complex(rng.uniform(-0.5, 0.5), math.exp(rng.uniform(math.log(0.55), math.log(2.5))))
        if not fd or abs(t) > 1.0:
            return t


def rc(cplx):
    c = [complex(v) for v in rng.normal(size=5)]
    if cplx:
        c[0] *= cmath.exp(1j * rng.uniform(0, 2 * math.pi)); c[2] *= cmath.exp(1j * rng.uniform(0, 2 * math.pi))
    return c


def masses(Yp, Ys, h):
    h0, h1, h2, h3 = h
    return (np.conj(h0) * Yp + KQ * np.conj(h1) * Ys, h2 * Yp + KQ * h3 * Ys, h2 * Yp - 3 * KQ * h3 * Ys)


def thbar(Yp, Ys, h):
    Mu, Md, _ = masses(Yp, Ys, h)
    return cmath.phase(np.linalg.det(Mu) * np.linalg.det(Md))


def jinv(Mu, Md):
    Hu, Hd = Mu @ Mu.conj().T, Md @ Md.conj().T
    C = Hu @ Hd - Hd @ Hu
    return np.linalg.det(C).imag / (np.linalg.norm(Hu) * np.linalg.norm(Hd)) ** 3


# ---- E4, E6 sanity: modular transformation and known values
t = 0.31 + 0.9j
e4, e6 = eis(t); e4s, e6s = eis(-1 / t)
print(f'E4(-1/t)/t^4 E4(t) - 1 = {abs(e4s / (t ** 4 * e4) - 1):.1e};  E6(-1/t)/t^6 E6(t) - 1 = {abs(e6s / (t ** 6 * e6) - 1):.1e}')
print(f'E6(i) = {abs(eis(1j)[1]):.1e} (should vanish);  E4(omega) = {abs(eis(cmath.exp(2j * math.pi / 3))[0]):.1e} (should vanish)')

# ---- T1 covariance under S, T, ST, and a longer word
kw = np.array([-6.0, 0.0, 6.0])
w = 0
for _ in range(100):
    tau, c = rtau(), rc(True)
    for (A_, B_, C_, D_) in ((0, -1, 1, 0), (1, 1, 0, 1), (2, 1, 1, 1), (3, -1, 1, 0), (5, 2, 2, 1)):
        g = (A_ * tau + B_) / (C_ * tau + D_)
        D = np.diag((C_ * tau + D_) ** kw)
        M1, M2 = tex(c, g), D @ tex(c, tau) @ D
        w = max(w, np.abs(M1 - M2).max() / np.abs(M1).max())
print(f'T1 covariance, 5 group elements x 100 points: max rel. dev. {w:.1e}')

# ---- T2 determinant; and with a', g' NOT tied to a, g (general): det = -a a' b
w = 0
for _ in range(300):
    tau, c = rtau(), rc(True)
    w = max(w, abs(np.linalg.det(tex(c, tau)) + abs(c[0]) ** 2 * c[1].real) / (abs(c[0]) ** 2 * abs(c[1])))
print(f'T2 det M + |a|^2 b: max rel. dev. {w:.1e}   (by hand: expansion along row 1 gives a (0 - b a\') = -a a\' b)')

# ---- T3 P covariance
w = wn = 0; nh = []
for _ in range(300):
    tau, c = rtau(), rc(True)
    M = tex(c, tau); Mp = tex(c, -np.conj(tau)).conj().T
    w = max(w, np.abs(M - Mp).max() / np.abs(M).max())
    nh.append(np.abs(M - M.conj().T).max() / np.abs(M).max())
print(f'T3 M(tau) - M(-tau*)^dag: max rel. dev. {w:.1e}; non-Hermiticity at Re tau != 0: median {np.median(nh):.2f}')
# P covariance FAILS for non-Hermitian couplings (control: a real b replaced by complex b)
c = rc(True); c[1] = 1 + 0.5j; tau = rtau()
print(f'   control, complex b: |M(tau) - M(-tau*)^dag| / |M| = '
      f'{np.abs(tex(c, tau) - tex(c, -np.conj(tau)).conj().T).max() / np.abs(tex(c, tau)).max():.2f}')

# ---- T4
for lab, cplx in (('P and CP', False), ('P only', True)):
    dist, npi, sgn_ok = 0, 0, 0
    n = 2000
    for _ in range(n):
        tau = rtau(); cp, cs = rc(cplx), rc(cplx)
        Yp, Ys = tex(cp, tau), tex(cs, tau)
        th = thbar(Yp, Ys, HB)
        dist = max(dist, min(abs(th), abs(abs(th) - math.pi)))
        npi += abs(th) > 1
        bu = HB[0] * cp[1].real + KQ * HB[1] * cs[1].real
        bd = HB[2] * cp[1].real + KQ * HB[3] * cs[1].real
        sgn_ok += ((abs(th) > 1) == (bu * bd < 0))
    print(f'T4 {lab}: max dist of theta-bar from {{0, pi}} = {dist:.1e}; fraction at pi = {npi / n:.3f}; '
          f'theta-bar = pi iff b_u b_d < 0 holds at {sgn_ok}/{n} points')
# control: complex h breaks it
tau = rtau(); Yp, Ys = tex(rc(False), tau), tex(rc(False), tau)
h = HB.astype(complex); h[3] *= cmath.exp(0.1j)
print(f'   control, phase 0.1 on h3: theta-bar shifts by {thbar(Yp, Ys, h) - thbar(Yp, Ys, HB):+.3f}')

# ---- T5
def jstat(k, cplx, line):
    out = []
    for _ in range(400):
        tau = rtau()
        if line == 're0':
            tau = complex(0, tau.imag)
        elif line == 'half':
            tau = complex(0.5, tau.imag)
        elif line == 'arc':
            ph = rng.uniform(math.pi / 3, 2 * math.pi / 3); tau = cmath.exp(1j * ph)
        Mu, Md, _ = masses(tex(rc(cplx), tau, k), tex(rc(cplx), tau, k), HB)
        out.append(abs(jinv(Mu, Md)))
    return np.median(out), max(out)

for lab, k, cplx, line in (('k=6 real couplings, generic tau', 6, False, ''), ('k=6 real, Re tau = 0', 6, False, 're0'),
                           ('k=6 real, Re tau = 1/2', 6, False, 'half'), ('k=6 real, |tau| = 1', 6, False, 'arc'),
                           ('k=6 Hermitian complex, Re tau = 0', 6, True, 're0'),
                           ('k=4 real, generic tau', 4, False, ''), ('k=4 Hermitian complex, generic tau', 4, True, '')):
    m, x = jstat(k, cplx, line)
    print(f'T5 {lab:38s}: |Im det[Hu,Hd]| normalised: median {m:.2e}, max {x:.2e}')

# ---- T6
resp = []
for _ in range(400):
    tau = rtau(); Yp, Ys = tex(rc(False), tau), tex(rc(False), tau)
    t0 = thbar(Yp, Ys, HB); row = []
    for j in range(4):
        h = HB.astype(complex); h[j] *= cmath.exp(1e-6j)
        d = thbar(Yp, Ys, h) - t0
        d = (d + math.pi) % (2 * math.pi) - math.pi
        row.append(d / 1e-6)
    resp.append(row)
resp = np.array(resp)
print('T6 d theta-bar/d phase(h_j): median |.| =', np.round(np.median(np.abs(resp), axis=0), 3),
      '; up pair sum (should be -3):', np.round(np.median(resp[:, 0] + resp[:, 1]), 4),
      '; down pair sum (should be +3):', np.round(np.median(resp[:, 2] + resp[:, 3]), 4))

# ---- weight argument, brute force: integer weights k_i in [-12, 12] (same for F and F^c, Higgs weight 0),
# level 1: a non-zero form exists at weight w iff w = 0 or w >= 4 even. det has weight 2 sum k_i.
def has_form(w):
    return w == 0 or (w >= 4 and w % 2 == 0)

sols = set()
for ks in itertools.combinations_with_replacement(range(-12, 13), 3):
    if sum(ks) != 0:
        continue
    for s in itertools.permutations(range(3)):
        if all(has_form(ks[i] + ks[s[i]]) for i in range(3)):
            sols.add(ks); break
print('weight-zero non-vanishing det, equal weights for F and F^c, |k| <= 12: solutions', sorted(sols))
dimM = lambda w: 0 if (w < 0 or w % 2 or w == 2) else (w // 12 + (0 if w % 12 == 2 else 1))
print('dim M_w(SL2Z), w = 0..24 even:', [dimM(w) for w in range(0, 26, 2)],
      ' -> first weight with dimension 2 is', min(w for w in range(0, 40, 2) if dimM(w) >= 2))
print('(-k,0,k): entries have weights 0, k, 2k. Two forms in one entry first when dim M_2k >= 2: k =',
      min(k for k in range(1, 20) if dimM(2 * k) >= 2 and dimM(k) >= 1))

# ---- redundancy of tau, exact form: M(tau) = D M0 D, D = diag(e^{-i al}, 1, e^{i al}), al = arg A
w = 0
for _ in range(200):
    tau, c = rtau(), [v.real for v in rc(False)]
    e4, e6 = eis(tau); al = cmath.phase(e6); X = c[3] * e4 ** 3 + c[4] * e6 ** 2
    M0 = np.array([[0, 0, c[0]], [0, c[1], c[2] * abs(e6)], [c[0], c[2] * abs(e6), X * cmath.exp(-2j * al)]])
    D = np.diag([cmath.exp(-1j * al), 1, cmath.exp(1j * al)])
    w = max(w, np.abs(tex(c, tau) - D @ M0 @ D).max())
print(f'redundancy: M(tau) = D M0(a, b, g|A|, |X|, psi) D exactly: max abs dev. {w:.1e}; det D = 1 (no anomaly)')
# Im(conj(B) C) vanishes on the CP lines: the (d, e) -> X map is onto C iff it is non-zero
for lab, tau in (('generic 0.2+1.1i', 0.2 + 1.1j), ('Re tau = 0', 1.3j), ('Re tau = 1/2', 0.5 + 1.2j),
                 ('|tau| = 1', cmath.exp(1.3j))):
    e4, e6 = eis(tau)
    print(f'   Im(conj(E4^3) E6^2)/|E4^3 E6^2| at {lab:18s}: {(np.conj(e4 ** 3) * e6 ** 2).imag / abs(e4 ** 3 * e6 ** 2):+.2e}')
