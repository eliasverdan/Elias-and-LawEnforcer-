"""r2_cert.py -- referee 3: exact checks of the dual certificates.
Part 1 (all 25): parse cen_certificates.txt; check in exact rationals
     k_R = w_R^2 + C_A w_R/4;  L - k_R = alpha_R + sum_S beta_S X[S][R];  alpha, beta >= 0;
     three exact sum rules every true crossing matrix must satisfy (derived in the referee report):
        sum_S X[S][R] = 1,   sum_S e_S X[S][R] = w_R,   sum_S e_S^2 X[S][R] = w_R^2 + (C_A/2) w_R
     (e_S = minus the eigenvalue of Omega on V (x) Vbar).  When there are at most 3 t-channel values these determine X.
Part 2 (SO(10) 54, SO(10) 45, SU(5) 24): X recomputed in EXACT integer arithmetic from explicit tensors
     (Gaussian-integer H, Omega as index permutations/contractions, weights from exact moments), compared with theirs.
"""
import ast, os, random, re, sys
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CERT = os.path.join(HERE, '..', 'census', 'cen_certificates.txt')
CA = {'E6': 24, 'F4': 18, 'G2': 8, 'SO10': 16, 'SO7': 10, 'SO8': 12, 'SO9': 14, 'SU2': 4, 'SU4': 8, 'SU5': 10, 'SU6': 12, 'Sp4': 6, 'Sp6': 8}


def frl(s):
    return [Fr(x) for x in ast.literal_eval(s)]


def parse():
    out = {}
    cur = None
    for line in open(CERT):
        m = re.match(r'^(\S+ \S+) \(.*F <= L = (\S+) =', line)
        if m:
            cur = m.group(1); out[cur] = {'L': Fr(m.group(2))}
            continue
        m = re.match(r'^\s+(w_R|k_R|t-channel eigenvalues|beta|alpha)\s*= (\[.*?\])', line)
        if m:
            out[cur][m.group(1)] = frl(m.group(2))
            continue
        m = re.match(r'^\s+X\s*= (\[\[.*\]\])', line)
        if m:
            out[cur]['X'] = [[Fr(x) for x in row] for row in ast.literal_eval(m.group(1))]
    return out


certs = parse()
print(f'PART 1: {len(certs)} certificates parsed')
nbad = 0
for name, c in certs.items():
    ca = CA[name.split()[0]]
    w, k, e, X, be, al, L = c['w_R'], c['k_R'], c['t-channel eigenvalues'], c['X'], c['beta'], c['alpha'], c['L']
    ns, nt = len(w), len(e)
    ok_k = all(k[R] == w[R] ** 2 + Fr(ca, 4) * w[R] for R in range(ns))
    ok_id = all(L - k[R] == al[R] + sum(be[S] * X[S][R] for S in range(nt)) for R in range(ns))
    ok_pos = all(a >= 0 for a in al) and all(b >= 0 for b in be)
    s0 = all(sum(X[S][R] for S in range(nt)) == 1 for R in range(ns))
    s1 = all(sum(e[S] * X[S][R] for S in range(nt)) == w[R] for R in range(ns))
    s2 = all(sum(e[S] ** 2 * X[S][R] for S in range(nt)) == w[R] ** 2 + Fr(ca, 2) * w[R] for R in range(ns))
    # complementary slackness sanity: the bound is attained only if some p has alpha.p = 0 -- not checked here
    det = 'X fixed by the 3 sum rules' if nt <= 3 else f'nt={nt}: sum rules necessary only'
    good = ok_k and ok_id and ok_pos and s0 and s1 and s2
    nbad += not good
    print(f'  {name:10s} L={str(L):7s} k:{ok_k} identity:{ok_id} nonneg:{ok_pos} sumrules(0,1,2):{s0},{s1},{s2}  [{det}]')
print(f'  failures: {nbad}')


# ------------------------------------------------------------------------------------------------ exact tensors
def zeros(shape):
    a = np.empty(shape, dtype=object); a.fill(0); return a


def Pswap(T, p, q):
    return np.swapaxes(T, p, q)


def Kcon(T, p, q):
    tr = np.trace(T, axis1=p, axis2=q)
    out = zeros(T.shape)
    for i in range(T.shape[p]):
        idx = [slice(None)] * T.ndim; idx[p] = i; idx[q] = i
        out[tuple(idx)] = tr
    return out


def omega_so(T):       # slots (0,1) = first matrix, (2,3) = second; sum_a T_a (x) T_a = P - K on vector (x) vector
    out = zeros(T.shape)
    for p in (0, 1):
        for q in (2, 3):
            out = out + Pswap(T, p, q) - Kcon(T, p, q)
    return out


def omega_su(T):       # slots (up0, down1, up2, down3): P_02 + P_13 - K_03 - K_12  (the 1/N terms cancel)
    return Pswap(T, 0, 2) + Pswap(T, 1, 3) - Kcon(T, 0, 3) - Kcon(T, 1, 2)


def outer(A, B):
    return np.multiply.outer(A, B)


def ip(a, b):          # Re <a|b> for pairs (re, im)
    return int((a[0] * b[0]).sum() + (a[1] * b[1]).sum())


def solve(A, b):
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                M[r] = [x - M[r][c] * y for x, y in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def weights(psi, omega, eig):
    """exact weights of psi on the eigenspaces of omega with eigenvalues eig; also checks prod(omega - e) psi = 0 exactly."""
    r = len(eig)
    seq = [psi]
    for _ in range((r + 1) // 2 + 1):
        seq.append((omega(seq[-1][0]), omega(seq[-1][1])))
    mom = []
    for n in range(r):
        a = n // 2; b = n - a
        mom.append(Fr(ip(seq[a], seq[b])))
    nrm = mom[0]
    p = solve([[Fr(e) ** n for e in eig] for n in range(r)], [m / nrm for m in mom])
    # annihilation by the minimal polynomial (needs integer eigenvalues here)
    cur = psi
    for e in eig:
        cur = (omega(cur[0]) - int(e) * cur[0], omega(cur[1]) - int(e) * cur[1])
    zero = all(x == 0 for x in cur[0].ravel()) and all(x == 0 for x in cur[1].ravel())
    return p, zero


def rand_gauss(n, rnd):
    a = np.empty((n, n), dtype=object); b = np.empty((n, n), dtype=object)
    for i in range(n):
        for j in range(n):
            a[i, j] = rnd.randint(-2, 2); b[i, j] = rnd.randint(-2, 2)
    return a, b


def exact_case(name, kind, n, nsamp=9, seed=11):
    c = certs[name]
    w, e, X = c['w_R'], c['t-channel eigenvalues'], c['X']
    assert all(x.denominator == 1 for x in w + e)
    rnd = random.Random(seed)
    omega = omega_so if kind.startswith('so') else omega_su
    Ps, Qs = [], []
    allzero = True
    for s in range(nsamp):
        a, b = rand_gauss(n, rnd)
        if kind == 'so_sym':
            a = a + a.T; b = b + b.T
            a[n - 1, n - 1] -= np.trace(a); b[n - 1, n - 1] -= np.trace(b)
        elif kind == 'so_asym':
            a = a - a.T; b = b - b.T
        else:
            a[n - 1, n - 1] -= np.trace(a); b[n - 1, n - 1] -= np.trace(b)
        # s channel H (x) H
        psi_s = (outer(a, a) - outer(b, b), outer(a, b) + outer(b, a))
        # t channel H (x) Hbar; for su: Hbar as an (up, down) tensor is H^dagger
        if kind == 'su':
            ca_, cb_ = a.T, -b.T
        else:
            ca_, cb_ = a, -b
        psi_t = (outer(a, ca_) - outer(b, cb_), outer(a, cb_) + outer(b, ca_))
        p, z1 = weights(psi_s, omega, w)
        q, z2 = weights(psi_t, omega, [-x for x in e])
        allzero = allzero and z1 and z2
        Ps.append(p); Qs.append(q)
    ns, nt = len(w), len(e)
    # their X on all samples
    ok_theirs = all(Qs[m][S] == sum(X[S][R] * Ps[m][R] for R in range(ns)) for m in range(nsamp) for S in range(nt))
    # my X from the first ns samples (exact solve), checked on the rest
    A = [[Ps[m][R] for R in range(ns)] for m in range(ns)]
    Xmine = [solve(A, [Qs[m][S] for m in range(ns)]) for S in range(nt)]
    same = all(Xmine[S][R] == X[S][R] for S in range(nt) for R in range(ns))
    okpos = all(x >= 0 for p in Ps for x in p) and all(x >= 0 for q in Qs for x in q)
    print(f'  {name}: {nsamp} Gaussian-integer H; minimal polynomials annihilate exactly: {allzero}; all p, q >= 0: {okpos}; '
          f'their X reproduces q = X p EXACTLY on all samples: {ok_theirs}; my exactly solved X == their X: {same}')
    if not same:
        print('     mine :', [[str(x) for x in row] for row in Xmine])
        print('     their:', [[str(x) for x in row] for row in X])
    print(f'     sample p = {[str(x) for x in Ps[0]]}   q = {[str(x) for x in Qs[0]]}', flush=True)


print('PART 2: exact crossing matrices from explicit tensors')
exact_case('SU5 24', 'su', 5)
exact_case('SO10 45', 'so_asym', 10, nsamp=7)
exact_case('SO10 54', 'so_sym', 10, nsamp=7)
