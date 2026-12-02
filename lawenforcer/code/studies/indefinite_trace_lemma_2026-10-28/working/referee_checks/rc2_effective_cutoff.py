"""rc2_effective_cutoff.py -- referee check of part (d) of the indefinite-trace lemma, end to end (28 Oct 2026).

The note's C9 checks only thm:lock's kernel identity and its implication for real cutoffs of the form
sum_j rho_j f(. + w_j); it never builds an extra factor.  Here:
  E1  an actual extra factor B (4-dim, eigenvalues of both signs) with operator-valued COMPLEX, non-Hermitian sector
      weights K_s on it, a sign-changing admissible cutoff f(u) = sum_i a_i exp(-tau_i u), and the full weighted trace
      per unit 4D volume  T(H) = int_0^inf u du Tr[K f(u + B (x) 1 + 1 (x) D(H)^2)]  computed EXACTLY on the 128-dim
      space (int u e^{-tau u} du = 1/tau^2).  Compare with c0 + sum_k F_rho(sigma_k^2).
  E2  f_rho two ways: sum_i a_i c(tau_i) e^{-tau_i v} and sum_j rho_j f(v + w_j) with rho_j = Tr_V[(K_R + K_Rb) P_j].
  E3  the SU(2)_R zero-momentum coefficient of the SAME weighted trace, -sum_a Tr[K (f(B) (x) T_a^2)], equals
      6 f_rho(0) with the same rho; SU(2)_L's equals 6 f_{rho_L}(0) with rho_L from K_L + K_Lb (decoupled).
  E4  momentum dependence: the sum over extra modes of the massive proper-time kernel
      rho_j * 4 int xi(1-xi) f(xi(1-xi) q + w_j) dxi  equals pi_{f_rho}(q) (scipy quad vs Gauss-Legendre).
  E5  thm:lock in its mu/pi form with an INDEPENDENT Abel weight: for spectra m' of norm M,
      T(rank one) - T(m') [from the 128-dim trace]  =  int_0^M mu(s) pi_{f_rho}(4s) ds,  mu >= 0,
      for Re and Im parts separately (complex weights).
  E6  real-part rule: with complex rho the preference needs Re T; Re T(rank one) - Re T(m') = int mu pi_{Re f_rho}; a
      rank-one preference of Re T forces pi_{Re f_rho} < 0 on [0, 4M] (scan of 300 random complex weightings).
Run:  python rc2_effective_cutoff.py
"""
import numpy as np
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss

rng = np.random.default_rng(4242)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def mx(a):
    return float(np.max(np.abs(a)))


def rand_unitary(n):
    Zm = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Zm)
    return Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))


res = []


def rep(tag, ok, msg):
    res.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {msg}")


# ---------------------------------------------------------------- the finite space (independent construction, as rc1)
JW = []
for k in range(5):
    JW.append(kron(*([Z] * k + [X] + [I2] * (4 - k))))
    JW.append(kron(*([Z] * k + [Y] + [I2] * (4 - k))))
U0 = rand_unitary(32)
G = [U0 @ JW[j] @ U0.conj().T for j in range(4, 10)] + [U0 @ (1j * JW[j]) @ U0.conj().T for j in range(4)]
N = 32
Id = np.eye(N)
chi_p = 1j * G[0] @ G[1] @ G[2] @ G[3] @ G[4] @ G[5]
chi_m = G[6] @ G[7] @ G[8] @ G[9]
rows = [np.kron(np.conj(Ga).T, Id) - np.kron(Id, Ga) for Ga in G]
ev, evec = np.linalg.eigh(sum(r.conj().T @ r for r in rows))
C = evec[:, 0].reshape(N, N, order='F')
C = C / np.sqrt(np.real(np.trace(C.conj().T @ C)) / N)


def Jv(v):
    return C @ np.conj(v)


P = {'L': (Id + chi_p) @ (Id + chi_m) / 4, 'R': (Id + chi_p) @ (Id - chi_m) / 4,
     'Lb': (Id - chi_p) @ (Id + chi_m) / 4, 'Rb': (Id - chi_p) @ (Id - chi_m) / 4}
PLw, PRw = (Id + chi_m) / 2, (Id - chi_m) / 2
suL = [0.5 * G[6] @ G[b] @ PLw for b in range(7, 10)]
suR = [0.5 * G[6] @ G[b] @ PRw for b in range(7, 10)]
Zm = rng.normal(size=(N, 8)) + 1j * rng.normal(size=(N, 8))
Q, _ = np.linalg.qr(P['R'] @ Zm)
rb = [Q[:, i] for i in range(8)]


def Dmaj(H):
    M = sum(H[a, b] * np.outer(Jv(rb[a]), rb[b].conj()) for a in range(8) for b in range(8))
    return M + M.conj().T


# ---------------------------------------------------------------- the extra factor, weights and cutoff
nV = 4
wB = np.array([-0.7, -0.2, 0.5, 1.3])                        # extra spectrum of both signs
UB = rand_unitary(nV)
B = UB @ np.diag(wB) @ UB.conj().T
Pj = [np.outer(UB[:, j], UB[:, j].conj()) for j in range(nV)]
Ks = {s: rng.normal(size=(nV, nV)) + 1j * rng.normal(size=(nV, nV)) for s in P}   # complex, non-Hermitian
Kfull = sum(np.kron(Ks[s], P[s]) for s in P)
tau = np.array([0.8, 1.5, 3.0])
acoef = np.array([1.0, -2.5, 2.0])                            # f(0) = 0.5, f(0.5) < 0: sign-changing, admissible


def f(u):
    u = np.asarray(u, dtype=complex)
    return sum(a * np.exp(-t * u) for a, t in zip(acoef, tau))


def expmh(Hm, t):
    w, V = np.linalg.eigh(Hm)
    return (V * np.exp(-t * w)) @ V.conj().T


def T_full(H):
    """int_0^inf u du Tr[K f(u + B x 1 + 1 x D^2)] = sum_i a_i/tau_i^2 Tr[K exp(-tau_i (B x 1 + 1 x D^2))]."""
    D = Dmaj(H)
    Big = np.kron(B, Id) + np.kron(np.eye(nV), D @ D)
    return sum(a / t ** 2 * np.trace(Kfull @ expmh(Big, t)) for a, t in zip(acoef, tau))


kRR = Ks['R'] + Ks['Rb']
kLL = Ks['L'] + Ks['Lb']
c_tau = np.array([np.trace(kRR @ expmh(B, t)) for t in tau])          # weighted heat trace of the extra factor
cL_tau = np.array([np.trace(kLL @ expmh(B, t)) for t in tau])
rho = np.array([np.trace(kRR @ Pj[j]) for j in range(nV)])            # complex atoms at w_j
rhoL = np.array([np.trace(kLL @ Pj[j]) for j in range(nV)])


def f_rho(v):
    v = np.asarray(v, dtype=complex)
    return sum(a * c * np.exp(-t * v) for a, c, t in zip(acoef, c_tau, tau))


def f_rho_atoms(v):
    return sum(r * f(np.asarray(v) + w) for r, w in zip(rho, wB))


def F_rho(m):
    return sum(a * c / t ** 2 * np.exp(-t * m) for a, c, t in zip(acoef, c_tau, tau))


# ---------------------------------------------------------------- E1 the full trace against the reduction
worst1 = 0.0
for _ in range(5):
    Xh = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    H = rng.uniform(0.3, 1.2) * (Xh + Xh.T) / 2
    sg = np.linalg.svd(H, compute_uv=False)
    c0 = 8 * sum(a / t ** 2 * cl for a, t, cl in zip(acoef, tau, cL_tau))
    pred = c0 + sum(F_rho(x) for x in sg ** 2)
    worst1 = max(worst1, abs(T_full(H) - pred) / max(1, abs(pred)))
rep('E1 density with an extra factor', worst1 < 1e-11,
    f'128-dim weighted trace vs c0 + sum_k F_rho(sigma_k^2): rel. dev {worst1:.1e} (complex non-Hermitian K_s, '
    f'B spectrum {wB.tolist()})')

# ---------------------------------------------------------------- E2 f_rho two ways
vs = np.linspace(0, 6, 61)
dev2 = mx(f_rho(vs) - f_rho_atoms(vs))
rep('E2 effective cutoff', dev2 < 1e-12, f'sum_i a_i c(tau_i) e^(-tau_i v) = sum_j rho_j f(v + w_j): dev {dev2:.1e}; '
    f'rho_j = {np.round(rho, 3).tolist()}')

# ---------------------------------------------------------------- E3 the SU(2)_R and SU(2)_L zero-momentum coefficients
fB = sum(a * expmh(B, t) for a, t in zip(acoef, tau))               # f(B)
coefR = -sum(np.trace(Kfull @ np.kron(fB, t @ t)) for t in suR)
coefL = -sum(np.trace(Kfull @ np.kron(fB, t @ t)) for t in suL)
predR = 6 * f_rho(0.0)
predL = 6 * sum(r * f(w) for r, w in zip(rhoL, wB))
cas = {s: float(np.real(-sum(np.trace(P[s] @ t @ t) for t in suR))) for s in P}
rep('E3 same-trace SU(2) coefficients', abs(coefR - predR) < 1e-10 and abs(coefL - predL) < 1e-10,
    f'-sum_a Tr[K (f(B) x T_a^2)] = 6 f_rho(0) for SU(2)_R (dev {abs(coefR - predR):.1e}); SU(2)_L uses rho_L '
    f'(dev {abs(coefL - predL):.1e}); SU(2)_R Casimir weight by sector {cas}')

# ---------------------------------------------------------------- E4 momentum dependence through massive modes
xg, wg = leggauss(200)
xi = 0.5 * (xg + 1)
wxi = 0.5 * wg


def pi_of(fun, q):
    return 4 * np.sum(wxi * xi * (1 - xi) * fun(xi * (1 - xi) * q))


worst4 = 0.0
for q in (0.0, 0.3, 1.7, 4.0, 9.0):
    massive = 0j
    for r, w in zip(rho, wB):
        re = quad(lambda x: np.real(4 * x * (1 - x) * f(x * (1 - x) * q + w)), 0, 1, epsabs=1e-13)[0]
        im = quad(lambda x: np.imag(4 * x * (1 - x) * f(x * (1 - x) * q + w)), 0, 1, epsabs=1e-13)[0]
        massive += r * (re + 1j * im)
    worst4 = max(worst4, abs(massive - pi_of(f_rho, q)))
rep('E4 form factor through massive modes', worst4 < 1e-10,
    f'sum_j rho_j pi_(f(.+w_j))(q) = pi_(f_rho)(q) at q in {{0, .3, 1.7, 4, 9}}: dev {worst4:.1e} '
    f'(includes modes with w_j < 0: tachyonic in Lorentzian terms)')

# ---------------------------------------------------------------- E5 thm:lock, mu/pi form, independent Abel weight


def abel_mu(M, mp):
    mp = np.asarray(mp, float)

    def A(u):
        return M - np.sum(mp[mp > u])

    bps = sorted(set([x for x in mp if 0 < x < M]))

    def g(s):
        # g(s) = (2/pi) int_s^M A(u) u^-2 (u - s)^-1/2 du, split at the breakpoints
        knots = [s] + [b for b in bps if b > s] + [M]
        tot = 0.0
        for lo, hi in zip(knots[:-1], knots[1:]):
            if hi - lo < 1e-15:
                continue
            if lo == s:
                val = quad(lambda u: A(u) / u ** 2, lo, hi, weight='alg', wvar=(-0.5, 0.0), epsabs=1e-13,
                           limit=200)[0]
            else:
                val = quad(lambda u: A(u) / u ** 2 * (u - s) ** -0.5, lo, hi, epsabs=1e-13, limit=200)[0]
            tot += val
        return 2 / np.pi * tot

    return lambda s: s ** 1.5 * g(s)


def K_of(u, M, mp):
    return (M - u) - sum(max(m - u, 0.0) for m in mp)


def H_with_spectrum(m):
    return np.diag(np.sqrt(np.asarray(m, float))).astype(complex)   # Takagi values sqrt(m_k)


worst5, minmu, ncase = 0.0, np.inf, 0
for M in (0.05, 0.4, 1.5):
    sp_list = [[M / 8] * 8, [M / 2, M / 2] + [0] * 6, list(rng.dirichlet(np.ones(8)) * M)]
    x, yv = 1.0, 0.6
    cone = np.array([x ** 2, yv ** 2, x * yv, x * yv]) ** 2           # m = Takagi values squared, normalised below
    sp_list.append(list(cone / cone.sum() * M) + [0] * 4)
    T1 = T_full(H_with_spectrum([M] + [0] * 7))
    for mp in sp_list:
        mu = abel_mu(M, mp)
        ss = np.linspace(1e-6, M * (1 - 1e-9), 25)
        minmu = min(minmu, min(mu(s) for s in ss))
        dT = T1 - T_full(H_with_spectrum(mp))
        # the 128-dim trace counts each sigma_k^2 once on R and once on Rb: the density is sum_k F_rho(m_k)
        re = quad(lambda s: mu(s) * np.real(pi_of(f_rho, 4 * s)), 0, M, epsabs=1e-12, limit=200)[0]
        im = quad(lambda s: mu(s) * np.imag(pi_of(f_rho, 4 * s)), 0, M, epsabs=1e-12, limit=200)[0]
        kern = quad(lambda u: K_of(u, M, mp) * np.real(f_rho(u)), 0, M, epsabs=1e-13, limit=200)[0]
        worst5 = max(worst5, abs(dT - (re + 1j * im)) / max(1e-3, abs(dT)), abs(dT.real - kern) / max(1e-3, abs(dT)))
        ncase += 1
rep('E5 lock identity with an extra factor', worst5 < 1e-6 and minmu > -1e-9,
    f'{ncase} cases (M = .05, .4, 1.5; spread, two-equal, random, cone): T(rank one) - T(m\') from the 128-dim trace = '
    f'int mu pi_(f_rho)(4s) ds (Re and Im) to {worst5:.1e}; min mu = {minmu:.2e} >= 0')

# ---------------------------------------------------------------- E6 the real-part rule and a scan
n_pref, n_viol = 0, 0
for trial in range(300):
    kr_ = rng.normal(size=(nV, nV)) + 1j * rng.normal(size=(nV, nV))
    rho_t = np.array([np.trace(kr_ @ Pj[j]) for j in range(nV)])
    th = rng.uniform(0, 2 * np.pi)
    M = float(rng.choice([3e-4, 0.01, 0.3, 1.0]))

    def g_re(v, rho_t=rho_t, th=th):
        return np.real(np.exp(1j * th) * sum(r * f(np.asarray(v) + w) for r, w in zip(rho_t, wB)))

    spreads = [[M / 8] * 8, [M / 2, M / 2] + [0] * 6, [M / 4] * 4 + [0] * 4]
    uu = np.linspace(0, M, 4001)
    gv = g_re(uu)
    dV = [np.trapezoid(gv * np.array([K_of(u, M, sp) for u in uu]), uu) for sp in spreads]
    if min(dV) < -1e-12 * max(1, np.max(np.abs(gv))):
        n_pref += 1
        pis = [pi_of(g_re, q) for q in np.linspace(0, 4 * M, 401)]
        if min(pis) >= 0:
            n_viol += 1
rep('E6 real-part rule', n_pref > 0 and n_viol == 0,
    f'Re(e^(i theta) T) with random complex weights: {n_pref}/300 prefer rank one; all have pi_(Re e^(i theta) f_rho) < 0 '
    f'on [0, 4M] (violations {n_viol}). The lock ties the real part of the shape to the real part of the same trace\'s '
    f'form factor; "admissible" (real f) applies to Re(e^(i theta) f_rho), not to f_rho')

print(f'\nSUMMARY rc2: {sum(res)}/{len(res)} pass')
