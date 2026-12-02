# Referee scratch (Test S, round 1): independent zeta data and t_K on L(3,1) = S^3/Z3.  UNIT-FREE; no heavy spectrum,
# no mu_* at any physical m_WR.  Written from scratch (does not import or copy tss_common).
#  (1) scalar towers (Laplacian, eigenvalue nu^2 - 1, nu >= 2) per W_B character by TWO new routes:
#      (a) hand-derived quasi-polynomial multiplicities + binomial series + Hurwitz zeta (own implementation);
#      (b) the exact S^3 heat kernel with the Z3 images (Clifford translation, theta = 2 pi/3), Mellin split at t = 1.
#  (2) co-exact 1-form towers (eigenvalue nu^2) from hand-derived quasi-polynomials, exact Hurwitz derivative.
#  (3) t_K = exp(sum db zeta'/(2 db0))/sqrt3 with the protocol's content table, rebuilt from explicit generators.
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / 'scripts' / '_deps'))
import mpmath as mp
mp.mp.dps = 40

w3 = mp.exp(2j * mp.pi / 3)

# ---- multiplicities (hand derivation; N_c(n) = number of m in {-(n-1),...,n-1} step 2 with m = c mod 3) ------------
def Nc(n, c):
    return sum(1 for m in range(-(n - 1), n, 2) if m % 3 == c)

def d_scalar(nu, c):          # scalar harmonic l = nu - 1: (l+1) * N_c(l+1)
    return nu * Nc(nu, c)

def d_coex(nu, c):            # co-exact k = nu - 1: (k+2) N_c(k) + k N_c(k+2)
    k = nu - 1
    return (k + 2) * Nc(k, c) + k * Nc(k + 2, c)

# closed forms derived by hand (checked against the brute force counts below)
E0 = {0: mp.mpf(0), 1: mp.mpf(2) / 3, 2: -mp.mpf(2) / 3}
E1 = {0: mp.mpf(0), 1: -mp.mpf(1) / 3, 2: mp.mpf(1) / 3}
def d_scalar_qp(nu, c):
    e = E0 if c == 0 else E1
    return nu * (mp.mpf(nu) / 3 + e[nu % 3])
def d_coex_qp(nu, c):
    e = E0 if c == 0 else E1
    return 2 * (mp.mpf(nu) ** 2 - 1) / 3 + (nu + 1) * e[(nu - 1) % 3] + (nu - 1) * e[(nu + 1) % 3]
bad = [(nu, c) for nu in range(2, 300) for c in range(3)
       if abs(d_scalar(nu, c) - d_scalar_qp(nu, c)) > 1e-20 or abs(d_coex(nu, c) - d_coex_qp(nu, c)) > 1e-20]
print('hand quasi-polynomials vs brute-force counts (nu < 300):', 'OK' if not bad else bad[:5])
print('lowest eigenvalues per character: scalars',
      [next(nu * nu - 1 for nu in range(2, 20) if d_scalar(nu, c) > 0) for c in range(3)],
      '; co-exact', [next(nu * nu for nu in range(2, 20) if d_coex(nu, c) > 0) for c in range(3)])

# ---- Dirichlet series F(w) = sum_{nu>=2} d(nu) nu^-w, d = a2 nu^2 + a1(r) nu + a0(r) (r = nu mod 3) ---------------------
def coeffs_scalar(c):
    e = E0 if c == 0 else E1
    return {r: (mp.mpf(0), e[r], mp.mpf(1) / 3) for r in range(3)}           # (a0, a1, a2)
def coeffs_coex(c):
    e = E0 if c == 0 else E1
    out = {}
    for r in range(3):
        em, ep = e[(r - 1) % 3], e[(r + 1) % 3]
        # (nu+1) em + (nu-1) ep = nu (em + ep) + (em - ep)
        out[r] = (-mp.mpf(2) / 3 + (em - ep), em + ep, mp.mpf(2) / 3)
    return out

def F(w, co):
    t = mp.mpf(0)
    for r in range(3):
        b = mp.mpf(r if r else 3) / 3
        for k, a in enumerate(co[r]):
            if a != 0:
                t += a * mp.power(3, k - w) * mp.zeta(w - k, b)
    a0, a1, a2 = co[1]                                                         # remove nu = 1
    t -= a0 + a1 + a2
    return t

def zeta_series(co, c0, nterms=160):
    """zeta(s) = sum_j (s)_j/j! c0^j F(2s + 2j); returns (zeta(0), zeta'(0)) using mp.diff on the finite-part-safe
    representation: for j >= 1 the factor (s)_j/j! = s/j (1 + s H_{j-1} + ...); F(2j + 2s) regular at even integers
    except possible poles, handled by evaluating the product at small +-h and symmetrising."""
    def Z(s):
        tot = F(2 * s, co)
        for j in range(1, nterms):
            tot += mp.rf(s, j) / mp.factorial(j) * mp.power(c0, j) * F(2 * s + 2 * j, co)
        return tot
    h = mp.mpf('1e-12')
    z0 = (Z(h) + Z(-h)) / 2
    zp = (Z(h) - Z(-h)) / (2 * h)
    return z0, zp

# ---- route (b): heat kernel with images on S^3 (unit radius), Laplacian eigenvalues nu^2 - 1 --------------------------
def K_s3(t, th, nmax=30):
    """heat kernel of the Laplacian on the unit S^3 at geodesic distance th (0 < th < pi) or th = 0."""
    pref = mp.e ** t * (4 * mp.pi * t) ** (-mp.mpf(3) / 2)
    if th == 0:
        s = mp.mpf(1)
        for n in range(1, nmax):
            x = 2 * mp.pi * n
            # limit th -> 0 of [(th + x) e^{-(th+x)^2/4t} + (th - x) e^{-(th-x)^2/4t}]/sin th
            s += mp.e ** (-x * x / (4 * t)) * (2 - x * x / t)
        return pref * s
    s = mp.mpf(0)
    for n in range(-nmax, nmax + 1):
        x = th + 2 * mp.pi * n
        s += x * mp.e ** (-x * x / (4 * t))
    return pref * s / mp.sin(th)

def K_char(t, c):
    vol = 2 * mp.pi ** 2
    k0 = K_s3(t, 0)
    k1 = K_s3(t, 2 * mp.pi / 3)
    return vol / 3 * (k0 + (w3 ** (-c) + w3 ** (-2 * c)).real * k1)

def zeta_heat(c):
    N0 = 1 if c == 0 else 0
    # small-t expansion of K_char: (vol/3)(4 pi t)^{-3/2} e^t  (exactly, up to exponentially small terms)
    A = 2 * mp.pi ** 2 / 3 * (4 * mp.pi) ** (-mp.mpf(3) / 2)
    R0 = mp.mpf(0)
    for m in range(0, 80):
        R0 += A / mp.factorial(m) / (m - mp.mpf(3) / 2)
    def Eexp(t):   # exponentially small remainder for t <= 1
        return K_char(t, c) - A * t ** (-mp.mpf(3) / 2) * mp.e ** t
    R0 += mp.quad(lambda t: Eexp(t) / t, [mp.mpf('1e-6'), 0.05, 0.2, 1])
    def Kspec(t):
        return sum(d_scalar(nu, c) * mp.e ** (-t * (nu * nu - 1)) for nu in range(2, 60))
    print('    [c=%d image sum vs spectral sum at t = 1: %s vs %s]' % (c, mp.nstr(K_char(1, c) - N0, 20), mp.nstr(Kspec(1), 20)))
    R0 += mp.quad(lambda t: Kspec(t) / t, [1, 3, 10, mp.inf])
    return -N0, R0 - mp.euler * N0

print('\nzeta data (zeta(0), zeta\'(0)):')
Zs, Zc = {}, {}
for c in range(3):
    zA = zeta_series(coeffs_scalar(c), 1)
    zB = zeta_heat(c)
    Zs[c] = zA
    print('  scalar c=%d  series: %s %s ; heat kernel: %s %s ; |diff| %.1e' % (
        c, mp.nstr(zA[0], 12), mp.nstr(zA[1], 18), mp.nstr(zB[0], 6), mp.nstr(zB[1], 18), abs(zA[1] - zB[1])))
for c in range(3):
    co = coeffs_coex(c)
    z0 = F(0, co)
    zp = 2 * mp.diff(lambda w: F(w, co), 0)
    Zc[c] = (z0, zp)
    print('  co-exact c=%d zeta(0) %s zeta\'(0) %s' % (c, mp.nstr(z0, 12), mp.nstr(zp, 18)))
full = Zs[0][1] + Zs[1][1] + Zs[2][1]
print('  sum of scalar characters (full S^3): %s ; -zeta(3)/(2 pi^2) - ln pi = %s' % (
    mp.nstr(full, 18), mp.nstr(-mp.zeta(3) / (2 * mp.pi ** 2) - mp.log(mp.pi), 18)))

# ---- content table from explicit generators (own construction) ---------------------------------------------------------
import itertools
T15 = [mp.mpf(1), mp.mpf(1), mp.mpf(1), mp.mpf(-3)]
T15 = [x / (2 * mp.sqrt(6)) for x in T15]
n = [1, 1, 1, 0]
# adjoint of su(4): states E_ij (i != j) + 3 Cartan; SU(3) index of E_ij: 1/2 if exactly one of i,j is colour... compute:
# T3 of a state = (1/8) sum_a |[L_a, E]|^2 with Gell-Mann/2 on the colour block (Frobenius, E normalised to 1).
def gellmann():
    L = []
    for i in range(3):
        for j in range(i + 1, 3):
            m = mp.zeros(4); m[i, j] = m[j, i] = mp.mpf(1) / 2; L.append(m)
            m = mp.zeros(4); m[i, j] = -1j / mp.mpf(2); m[j, i] = 1j / mp.mpf(2); L.append(m)
    m = mp.zeros(4); m[0, 0] = mp.mpf(1) / 2; m[1, 1] = -mp.mpf(1) / 2; L.append(m)
    m = mp.zeros(4); m[0, 0] = m[1, 1] = 1 / (2 * mp.sqrt(3)); m[2, 2] = -1 / mp.sqrt(3); L.append(m)
    return L
L8 = gellmann()
def fro2(M):
    return sum(abs(M[i, j]) ** 2 for i in range(4) for j in range(4))
dT_adj = [mp.mpf(0)] * 3
for i, j in itertools.permutations(range(4), 2):
    E = mp.zeros(4); E[i, j] = 1
    t3 = sum(fro2(Lm * E - E * Lm) for Lm in L8) / 8
    q = T15[i] - T15[j]
    dT_adj[(n[i] - n[j]) % 3] += t3 - q * q
for dvec in ([1, -1, 0, 0], [1, 1, -2, 0], [1, 1, 1, -3]):
    nrm = mp.sqrt(sum(x * x for x in dvec))
    E = mp.zeros(4)
    for k in range(4):
        E[k, k] = dvec[k] / nrm
    t3 = sum(fro2(Lm * E - E * Lm) for Lm in L8) / 8
    dT_adj[0] += t3
dT_f = [mp.mpf(0)] * 3
for i in range(4):
    t3 = sum(sum(abs(Lm[k, i]) ** 2 for k in range(4)) for Lm in L8) / 8
    dT_f[n[i] % 3] += t3 - T15[i] ** 2
print('\n(T3 - T~) adjoint per character', [mp.nstr(x, 12) for x in dT_adj], '; fundamental', [mp.nstr(x, 12) for x in dT_f])
db0 = mp.mpf(-22) / 6 * dT_adj[0] + mp.mpf(2) / 6 * 4 * dT_f[0]
print('db0 =', mp.nstr(db0, 15))
# towers: massive vectors on scalar spectrum (-21), co-exact A_y (+1), X_L (4,2,1) + X_R (4bar,1,2) complex (+2 per complex comp.)
dX = [4 * dT_f[0], 2 * dT_f[1], 2 * dT_f[1]]
S = mp.mpf(0)
for c in range(3):
    S += mp.mpf(-21) / 6 * dT_adj[c] * Zs[c][1] + mp.mpf(1) / 6 * dT_adj[c] * Zc[c][1] + mp.mpf(2) / 6 * dX[c] * Zs[c][1]
# Lambda cancellation per character: sum_t w_t dT_{t,c} (zeta_{t,c}(0) + N0_{t,c})
for c in range(3):
    lam = (mp.mpf(-21) * dT_adj[c] * Zs[c][0] + mp.mpf(1) * dT_adj[c] * Zc[c][0] + 2 * dX[c] * Zs[c][0]
           + (mp.mpf(-22) * dT_adj[c] + 2 * dX[c] if c == 0 else 0))
    print('  Lambda coefficient character %d: %s' % (c, mp.nstr(lam, 6)))
lnmuR = S / (2 * db0)
tK = mp.e ** lnmuR / mp.sqrt(3)
print('sum db zeta\' = %s ; ln(mu_* R) = %s ; t_K = %s (protocol 0.632944031532)' % (mp.nstr(S, 18), mp.nstr(lnmuR, 18), mp.nstr(tK, 15)))
tks = mp.e ** ((Zs[0][1] - Zs[1][1]) / 2) / mp.sqrt(3)
print('t_K scalar towers = %s (protocol 0.631760542951)' % mp.nstr(tks, 15))
# pure gauge (no precursors)
Sg = sum(mp.mpf(-21) / 6 * dT_adj[c] * Zs[c][1] + mp.mpf(1) / 6 * dT_adj[c] * Zc[c][1] for c in range(3))
print('t_K pure gauge = %s (protocol 0.632997879114)' % mp.nstr(mp.e ** (Sg / (2 * (mp.mpf(-22) / 6 * 3))) / mp.sqrt(3), 15))
# sensitivity: t_K if the co-exact towers were omitted, or if zero modes had weight -21 (a common slip)
S_noco = S - sum(mp.mpf(1) / 6 * dT_adj[c] * Zc[c][1] for c in range(3))
print('diagnostic: without co-exact towers t_K = %s' % mp.nstr(mp.e ** (S_noco / (2 * db0)) / mp.sqrt(3), 12))
