# Check NMIN, attacks A2-A4: (i) explicit X = 8 quartics R^4, R^2 L^2, L^4 and one X = 4 quartic of type R^2 S^2;
# invariance checks; their Taylor expansion about the D5 direction (value, gradient, Hessian);
# (ii) instanton weights exp(-2 pi/alpha) from the record's couplings.
# Own code, numpy only. Delta_R = R_i^{ab} (i = 1..3 an SO(3)_R vector, ab symmetric), Delta_L likewise for SU(2)_L,
# Sigma = S^a_b[al, be] (traceless in a,b; al, be doublet indices of SU(2)_L, SU(2)_R).
import numpy as np, itertools, math
rng = np.random.default_rng(20261113)

eps = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]: s = -s
    eps[p] = s
e2 = np.array([[0., 1.], [-1., 0.]])

def D(M1, M2, M3, M4):   # mixed discriminant; D(M,M,M,M) = 24 det M
    return np.einsum('abcd,efgh,ae,bf,cg,dh->', eps, eps, M1, M2, M3, M4, optimize=True)
def I_R4(R):
    return sum(D(R[i], R[i], R[j], R[j]) for i in range(3) for j in range(3))
def I_R2L2(R, L):
    return sum(D(R[i], R[i], L[j], L[j]) for i in range(3) for j in range(3))
def I_R2S2(R, S):        # X = +4, type R^2 S^2 : eps_abcd R_i^{ae} R_i^{bf} S^c_e S^d_f, doublets contracted with eps eps
    return np.einsum('abcd,iae,ibf,cexy,dfzw,xz,yw->', eps, R, R, S, S, e2, e2, optimize=True)

def rsym():
    M = rng.normal(size=(3, 4, 4)) + 1j * rng.normal(size=(3, 4, 4))
    return (M + M.transpose(0, 2, 1)) / 2
def rsig():
    S = rng.normal(size=(4, 4, 2, 2)) + 1j * rng.normal(size=(4, 4, 2, 2))
    tr = np.einsum('aaxy->xy', S)
    return S - np.einsum('ab,xy->abxy', np.eye(4), tr) / 4
def rsu(n):
    H = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); H = H + H.conj().T
    H -= np.trace(H) / n * np.eye(n)
    w, v = np.linalg.eigh(H)
    return (v * np.exp(1j * w)) @ v.conj().T
def rso3():
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return Q * np.sign(np.linalg.det(Q))
def so3_of(u):           # SO(3) image of an SU(2) element, on the vector index
    sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
    return np.array([[0.5 * np.trace(sig[i] @ u @ sig[j] @ u.conj().T).real for j in range(3)] for i in range(3)])

R, L, S = rsym(), rsym(), rsig()
U = rsu(4); uL = rsu(2); uR = rsu(2); OL = so3_of(uL); OR = so3_of(uR)
ph = np.exp(0.37j)
def actR(R, U, O, phase=1): return phase * np.einsum('ij,ab,jbc,dc->iad', O, U, R, U)
def actS(S, U, uL, uR): return np.einsum('ab,bcxy,dc,px,qy->adpq', U, S, U.conj(), uL, uR)
print('INVARIANCE (random field point, random group element; relative change):')
v0 = I_R4(R); v1 = I_R4(actR(R, U, OR))
print('  R^4     value %.6f%+.6fi   SU(4)xSO(3)_R change %.1e ; under Delta_R -> e^{i c} Delta_R it picks up e^{4ic}: %.1e'
      % (v0.real, v0.imag, abs(v1 - v0) / abs(v0), abs(I_R4(ph * R) - ph ** 4 * v0) / abs(v0)))
v0 = I_R2L2(R, L); v1 = I_R2L2(actR(R, U, OR), actR(L, U, OL))
print('  R^2L^2  value %.6f%+.6fi   change %.1e' % (v0.real, v0.imag, abs(v1 - v0) / abs(v0)))
v0 = I_R2S2(R, S); v1 = I_R2S2(actR(R, U, OR), actS(S, U, uL, uR))
print('  R^2S^2  value %.6f%+.6fi   change %.1e   (one of the 6; non-zero, so a genuine X = +4 quartic)'
      % (v0.real, v0.imag, abs(v1 - v0) / abs(v0)))
print()

# D5 direction: Delta_R = e_4 e_4^T (x) t, t the T_3R = -1 (null) vector (1, i, 0)/sqrt2; everything else zero.
n = np.zeros((3, 4, 4), complex); n[0, 3, 3] = 1 / math.sqrt(2); n[1, 3, 3] = 1j / math.sqrt(2)
print('D5 direction: norm^2 = %.3f, rank of each R_i = 1, t.t = %.1e' % (np.sum(abs(n) ** 2).real, abs(n[0, 3, 3] ** 2 + n[1, 3, 3] ** 2)))
def taylor(f, npts=9):
    # f(t) is a polynomial of degree <= 4 in t; least-squares fit, return coefficients c0..c4
    ts = np.linspace(-1, 1, npts)
    vals = np.array([f(t) for t in ts])
    A = np.vander(ts, 5, increasing=True)
    c, *_ = np.linalg.lstsq(A.astype(complex), vals, rcond=None)
    return c
print('TAYLOR COEFFICIENTS about D5 along random fluctuations (c0 value, c1 gradient, c2 Hessian, c3, c4), max |.| over 20')
print('random complex fluctuation directions of unit norm in ALL fields:')
mx = {k: np.zeros(5) for k in ('R^4', 'R^2L^2', 'L^4', 'R^2S^2')}
for trial in range(20):
    XR, XL, XS = rsym(), rsym(), rsig()
    nrm = math.sqrt(np.sum(abs(XR) ** 2) + np.sum(abs(XL) ** 2) + np.sum(abs(XS) ** 2))
    XR, XL, XS = XR / nrm, XL / nrm, XS / nrm
    for k, f in (('R^4', lambda t: I_R4(n + t * XR)), ('R^2L^2', lambda t: I_R2L2(n + t * XR, t * XL)),
                 ('L^4', lambda t: I_R4(t * XL)), ('R^2S^2', lambda t: I_R2S2(n + t * XR, t * XS))):
        mx[k] = np.maximum(mx[k], abs(taylor(f)))
for k, v in mx.items():
    print('   %-7s c0 %.1e  c1 %.1e  c2 %.1e  c3 %.1e  c4 %.1e' % (k, *v))
print('   -> each vanishes at D5 together with its gradient and its Hessian (c0 = c1 = c2 = 0 to rounding).')
print('   Reason: two factors e_4 e_4^T cannot both enter eps_abcd; a bilinear in Sigma cannot absorb four 4-indices.')
print()
print('SIZE ON OTHER DIRECTIONS (unit total norm): R = (1/2) 1_4 (x) (1,0,0):')
Rr = np.zeros((3, 4, 4), complex); Rr[0] = np.eye(4) / 2
print('   norm^2 %.3f ; I_R4 = %.4f  (the norm quartic (Tr R^dag R)^2 is 1 there)' % (np.sum(abs(Rr) ** 2).real, I_R4(Rr).real))
best = 0
for trial in range(4000):
    X = rsym(); X /= math.sqrt(np.sum(abs(X) ** 2))
    best = max(best, abs(I_R4(X)))
print('   max |I_R4| over 4000 random unit directions: %.3f' % best)
print()

print('INSTANTON WEIGHTS exp(-2 pi/alpha) = exp(-8 pi^2/g^2). 1/alpha_L (= 1/alpha_R above m_R), one loop, from the record:')
print('family_number_scan REPORT.txt Table 1, l.112-117 (columns: N, 1/a_L at m_R = 4.518e13, 1/a_L at 1.5e15 GeV)')
tab = {1: (54.40, 51.06), 2: (48.69, 44.60), 3: (42.97, 38.14), 4: (37.26, 31.69)}
for N, (amR, aLb) in tab.items():
    for nm, ia in (('m_R', amR), ('Lambda_b = 1.5e15', aLb)):
        ex = -2 * math.pi * ia / math.log(10)
        print('   N = %d  at %-18s 1/alpha_L = %.2f   2 pi/alpha = %.1f   exp(-2 pi/alpha) = 10^%.1f ; two instantons 10^%.1f'
              % (N, nm, ia, 2 * math.pi * ia, ex, 2 * ex))
print('   (prefactors: powers of 2 pi/alpha, Yukawa insertions f^(2N) to close the 4N zero modes, loop factors: not computed;')
print('    they change the exponent by a few units out of 100-140.)')
