# Character (Weyl-integration) count of quartic invariants per monomial type, for B2, S2, S1.
# Adapted from vacuum_selection_audit_2026-11-24/working/rg/count_invariants.py.
import numpy as np
N4 = 24; N2 = 16
th = 2*np.pi*np.arange(N4)/N4
t1, t2, t3 = np.meshgrid(th, th, th, indexing='ij')
z = [np.exp(1j*t1), np.exp(1j*t2), np.exp(1j*t3), np.exp(-1j*(t1+t2+t3))]
def chi4(k): return sum(zz**k for zz in z)
def chi10(k): return (chi4(k)**2+chi4(2*k))/2
def chi6(k): return (chi4(k)**2-chi4(2*k))/2
D = np.ones_like(z[0])
for i in range(4):
    for j in range(i+1, 4): D = D*(z[i]-z[j])
mu4 = (np.abs(D)**2/24.0)/N4**3
ph = 2*np.pi*np.arange(N2)/N2; w = np.exp(1j*ph)
mu2 = (np.abs(w-1/w)**2/2.0)/N2
def chi2(k): return w**k+w**(-k)
def chi3(k): return w**(2*k)+1+w**(-2*k)
def f4(a): return a[:, :, :, None, None]
def fL(a): return a[None, None, None, :, None]
def fR(a): return a[None, None, None, None, :]
MU = f4(mu4)*fL(mu2)*fR(mu2)
ONE = f4(np.ones_like(mu4))
def pk(content, field, k):
    six = (content == 'S2')
    if field in ('R', 'Rc'):
        c = f4(chi10(k))*fR(chi3(k)) + (f4(chi6(k))*fR(np.ones(N2)) if six else 0)
    elif field in ('L', 'Lc'):
        c = f4(chi10(k))*fL(chi3(k)) + (f4(chi6(k))*fL(np.ones(N2)) if six else 0)
    elif field in ('F', 'Fc'):
        c = fL(chi2(k))*fR(chi2(k))*ONE
    elif field in ('S', 'Sc'):
        c = f4(chi6(k))*fL(np.ones(N2))*fR(np.ones(N2))
    return np.conj(c) if field.endswith('c') else c
def hsym(content, field, n):
    p = [None]+[pk(content, field, k) for k in range(1, n+1)]
    if n == 1: return p[1]
    if n == 2: return (p[1]**2+p[2])/2
    if n == 3: return (p[1]**3+3*p[1]*p[2]+2*p[3])/6
    return (p[1]**4+6*p[1]**2*p[2]+3*p[2]**2+8*p[1]*p[3]+6*p[4])/24
TYPES = [('R', 'Rc', 'R', 'Rc'), ('L', 'Lc', 'L', 'Lc'), ('F', 'Fc', 'F', 'Fc'), ('R', 'Rc', 'L', 'Lc'),
         ('R', 'Rc', 'F', 'Fc'), ('L', 'Lc', 'F', 'Fc'), ('R', 'Lc', 'F', 'F')]
STYPES = [('S', 'Sc', 'S', 'Sc'), ('S', 'Sc', 'R', 'Rc'), ('S', 'Sc', 'L', 'Lc'), ('S', 'Sc', 'F', 'Fc')]
for content in ['B2', 'S2', 'S1']:
    tot = 0
    for ty in TYPES+(STYPES if content == 'S1' else []):
        from collections import Counter
        cnt = Counter(ty)
        integ = MU
        for f, n in cnt.items(): integ = integ*hsym(content, f, n)
        val = integ.sum()
        nc = val.real
        # complex-monomial-type count; a type and its conjugate type give Re and Im.  Self-conjugate types
        # (e.g. R Rc R Rc) are counted once as real invariants; non-self-conjugate (R Lc F F) need x2 (conjugate type).
        selfconj = Counter(ty) == Counter([l[:-1] if l.endswith('c') else l+'c' for l in ty])
        real = int(round(nc))*(1 if selfconj else 2)
        tot += real
        print("%s  type %-14s  complex count %.6f  -> real invariants %d" % (content, ' '.join(ty), nc, real))
    print("%s TOTAL (gauge + X + PQ%s neutral real quartic invariants): %d" % (content, ' + U(1)_S' if content == 'S1' else '', tot), flush=True)
