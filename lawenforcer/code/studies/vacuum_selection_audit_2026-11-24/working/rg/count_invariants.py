# Character (Weyl-integration) count of quartic invariants of
# R=(10,1,3), L=(10,3,1), F=(1,2,2) under SU(4)xSU(2)_LxSU(2)_R,
# resolved by multidegree (nR, nR*, nL, nL*, nF, nF*).
import numpy as np, itertools, json

N4 = 24   # grid per SU(4) angle (max freq 22)
N2 = 16   # grid per SU(2) angle

th = 2*np.pi*np.arange(N4)/N4
t1, t2, t3 = np.meshgrid(th, th, th, indexing='ij')
z = [np.exp(1j*t1), np.exp(1j*t2), np.exp(1j*t3), np.exp(-1j*(t1+t2+t3))]

def chi4(k):
    return sum(zz**k for zz in z)
def chi10(k):
    return (chi4(k)**2 + chi4(2*k))/2
# Weyl measure SU(4)
D = np.ones_like(z[0])
for i in range(4):
    for j in range(i+1, 4):
        D = D*(z[i]-z[j])
mu4 = (np.abs(D)**2/24.0)/N4**3
assert abs(mu4.sum()-1) < 1e-10

ph = 2*np.pi*np.arange(N2)/N2
w = np.exp(1j*ph)
mu2 = (np.abs(w-1/w)**2/2.0)/N2
assert abs(mu2.sum()-1) < 1e-10
def chi2(k): return w**k + w**(-k)
def chi3(k): return w**(2*k) + 1 + w**(-2*k)

# full grid: axes (c1,c2,c3, wL, wR)
def full4(a): return a[:, :, :, None, None]
def fullL(a): return a[None, None, None, :, None]
def fullR(a): return a[None, None, None, None, :]
MU = full4(mu4)*fullL(mu2)*fullR(mu2)

def pk(field, k):
    if field == 'R':  return full4(chi10(k))*fullR(chi3(k))
    if field == 'Rc': return np.conj(full4(chi10(k)))*fullR(chi3(k))
    if field == 'L':  return full4(chi10(k))*fullL(chi3(k))
    if field == 'Lc': return np.conj(full4(chi10(k)))*fullL(chi3(k))
    if field in ('F', 'Fc'): return fullL(chi2(k))*fullR(chi2(k)) + 0*full4(chi10(1))
def hsym(field, n):
    if n == 0: return 1.0
    p1 = pk(field, 1)
    if n == 1: return p1
    p2 = pk(field, 2)
    if n == 2: return (p1**2+p2)/2
    p3 = pk(field, 3)
    if n == 3: return (p1**3+3*p1*p2+2*p3)/6
    p4 = pk(field, 4)
    return (p1**4+6*p1**2*p2+3*p2**2+8*p1*p3+6*p4)/24

fields = ['R', 'Rc', 'L', 'Lc', 'F', 'Fc']
H = {(f, n): hsym(f, n) for f in fields for n in range(5)}

res = {}
tot = 0
for degs in itertools.product(range(5), repeat=6):
    if sum(degs) != 4: continue
    integrand = MU
    for f, n in zip(fields, degs):
        if n: integrand = integrand*H[(f, n)]
    val = integrand.sum()
    assert abs(val.imag) < 1e-8, val
    c = int(round(val.real))
    assert abs(val.real-c) < 1e-6, val
    if c:
        res[degs] = c
        tot += c

print("multidegree (nR,nR*,nL,nL*,nF,nF*) : #complex-monomial-type invariants")
for k, v in sorted(res.items()):
    nR, nRc, nL, nLc, nF, nFc = k
    X = 2*(nR-nRc) + 2*(nL-nLc)                 # fermion number U(1)_X: R,L charge +2, Phi 0
    PQ = -2*(nR-nRc) + 2*(nL-nLc) + 2*(nF-nFc)   # PQ: R -2, L +2, Phi +2
    print(k, v, " X=%d PQ=%d" % (X, PQ))
print("TOTAL real quartic invariants, gauge group alone:", tot)
def cnt(pred):
    return sum(v for k, v in res.items() if pred(k))
X = lambda k: 2*(k[0]-k[1]) + 2*(k[2]-k[3])
PQ = lambda k: -2*(k[0]-k[1]) + 2*(k[2]-k[3]) + 2*(k[4]-k[5])
print("X-neutral:", cnt(lambda k: X(k) == 0))
print("PQ-neutral:", cnt(lambda k: PQ(k) == 0))
print("X- and PQ-neutral:", cnt(lambda k: X(k) == 0 and PQ(k) == 0))
print("neutral under all three phases:", cnt(lambda k: k[0] == k[1] and k[2] == k[3] and k[4] == k[5]))
json.dump({str(k): v for k, v in res.items()}, open('count_invariants.json', 'w'), indent=1)
