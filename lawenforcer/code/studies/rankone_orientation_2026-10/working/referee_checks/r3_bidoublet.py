"""Referee check r3: the bidoublet box.
 (a) From the record's D_E (own ordering, r0_ps.D_E): the phi kinetic factor Tr D_E(phi,0)^2 = 16 tr phi^dag phi, so
     Z = 2 f0/pi^2; the phi-quadratic part of (f0/8pi^2) Tr D_E^4 (exact polynomial extraction, not the test's formula);
     canonical phi mass^2 operator; on rank-one H its eigenvalues are sigma x^2, sigma y^2 (x4 real each), sigma = w^2/2.
 (b) On random H of rank 1-8: (1/2) tr M_phi^4 = t^2/4 + 2 |G_(1,3)|^2, with |G_(1,3)|^2 = ||P_(1,1,3) G||^2 from an
     own projector (PS-covariant decomposition of G); so 16pi^2 d eta_phi/dt = -1 on the orbit.
 (c) eta_phi (B0, MS-bar) for the 12 frozen cases; intercepts; heat-kernel sigma variant; comparison with the test JSON.
 (d) Robustness in the declared base mass a, and the full 12-case total with the referee's eta_vec (r2 formulas).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, json, pathlib
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from r0_ps import *

def say(*a): print(*a, flush=True)
rng = np.random.default_rng(31415)
f0 = 1.0
Z = None

# ---------------- (a) kinetic factor ----------------
devK = 0.0
for k in range(5):
    phi = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
    D = D_E(phi, np.zeros((8, 8), complex))
    devK = max(devK, abs(np.real(np.trace(D@D)) - 16*np.real(np.trace(phi.conj().T@phi)))/np.real(np.trace(phi.conj().T@phi)))
Z = (f0/(8*PI2))*16          # (f0/8pi^2) Tr_F (d D)^2 = Z tr|d phi|^2
say(f'(a) Tr D_E(phi,0)^2 / tr(phi^dag phi) = 16 (max rel dev {devK:.1e}); Z = 2 f0/pi^2 = {Z:.10f} ({2*f0/PI2:.10f})')

# phi-quadratic part of (f0/8pi^2) Tr D_E^4 at fixed H, extracted exactly: Tr D^4 is a polynomial in phi; use
# Q(phi) = [F(phi) + F(-phi) - 2 F(0)]/2 restricted to the quadratic part via scaling: F(s phi) = F0 + s^2 Q + s^4 R
def quad_part(H, phi):
    F = lambda s: (f0/(8*PI2))*float(np.real(np.trace(np.linalg.matrix_power(D_E(s*phi, H), 4))))
    F0, F1, F2 = F(0.0), F(1.0), F(2.0)
    # F(s) = F0 + s^2 Q + s^4 R  ->  F1 - F0 = Q + R, F2 - F0 = 4Q + 16R
    R = ((F2 - F0) - 4*(F1 - F0))/12
    return (F1 - F0) - R
# real basis of M_2(C), orthonormal for tr(phi^dag phi) (own ordering: column index = R slot)
PB = []
for i in range(2):
    for j in range(2):
        for ph in (1.0, 1j):
            P = np.zeros((2, 2), complex); P[i, j] = ph; PB.append(P)
def phi_mass_matrix(H):
    """canonical mass^2 matrix (8x8 real) of phi: V_quad = Z tr(...) -> m^2 = Hessian/(2 Z) in the tr-orthonormal basis"""
    n = len(PB); Qm = np.zeros((n, n))
    for A in range(n):
        Qm[A, A] = quad_part(H, PB[A])
    for A in range(n):
        for B in range(A+1, n):
            Qm[A, B] = Qm[B, A] = 0.5*(quad_part(H, PB[A] + PB[B]) - Qm[A, A] - Qm[B, B])
    # V_quad(phi) = sum_AB Qm_AB p_A p_B with kinetic Z sum (dp_A)^2  -> canonical mass^2 = Qm / Z
    return Qm/Z
okA = True
for k in range(4):
    Hh, hh = random_rank_one(rng, w=0.7)
    w = 0.7; d = schmidt_delta(hh); y2 = (1 - np.sqrt(1 - 4*d))/2; x2 = 1 - y2
    ev = np.sort(np.linalg.eigvalsh(phi_mass_matrix(Hh)))
    pred = np.sort(np.array([w*w/2*x2]*4 + [w*w/2*y2]*4))
    dev = float(np.max(np.abs(ev - pred)))/(w*w)
    okA &= dev < 1e-9
    say(f'(a) random rank-one H, w = 0.7, delta = {d:.4f}: phi mass^2/w^2 = {np.round(ev/(w*w), 10).tolist()}; B0 sigma=w^2/2 dev {dev:.1e}')
evD = np.sort(np.linalg.eigvalsh(phi_mass_matrix(rank_one(0.0)))); evE = np.sort(np.linalg.eigvalsh(phi_mass_matrix(rank_one(0.25))))
say('(a) D5:', np.round(evD, 12).tolist(), ' E:', np.round(evE, 12).tolist())

# ---------------- (b) one-step identity on random H ----------------
def P113_norm2(G):
    """||P_(1,1,3) G||^2: the (1,1,3) part of G under G -> (U4 x U2) G (U4 x U2)^dag is 1_4/4 (x) (Tr_colour G)_0"""
    Gr = G.reshape(2, 4, 2, 4)                 # (a I),(b J)
    TrC = np.einsum('aibi->ab', Gr)            # trace over colour
    T0 = TrC - np.trace(TrC)/2*np.eye(2)
    part = np.kron(T0, np.eye(4)/4)            # back on C^2 (x) C^4
    return float(np.real(np.trace(part.conj().T@part)))
# check that P_(1,1,3) is the PS-invariant projection: it commutes with the adjoint action, and the remainder has no
# component of that form (orthogonality)
Gtest = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Gtest = Gtest@Gtest.conj().T
Gr = Gtest.reshape(2, 4, 2, 4); TrC = np.einsum('aibi->ab', Gr); T0 = TrC - np.trace(TrC)/2*np.eye(2)
part = np.kron(T0, np.eye(4)/4); rest = Gtest - part
orth = abs(np.trace(part.conj().T@rest))/np.linalg.norm(part)/np.linalg.norm(rest)
say(f'(b) projector check: <P113 G, G - P113 G> relative = {orth:.1e} (the rest contains the singlet and colour parts)')
okB = True; worst = 0.0
for rank in range(1, 9):
    V = rng.normal(size=(8, rank)) + 1j*rng.normal(size=(8, rank)); H = 0.3*(V@V.T)
    M2 = phi_mass_matrix(H); lhs = 0.5*float(np.trace(M2@M2))
    G = H@H.conj().T; t = float(np.real(np.trace(G)))
    rhs = t*t/4 + 2*P113_norm2(G)
    worst = max(worst, abs(lhs - rhs)/abs(rhs))
say(f'(b) (1/2) tr M_phi^4 = t^2/4 + 2|G_(1,3)|^2 on random H of rank 1-8: max rel dev {worst:.2e}')
okB &= worst < 1e-9
# the rate on the orbit: 16pi^2 dV/dt = (1/2) tr M^4 ; 16pi^2 d eta/dt = 4[(E) - (D5)]/w^4 with t -> mu running down
rD = 0.5*float(np.sum(evD**2)); rE = 0.5*float(np.sum(evE**2))
say(f'(b) 16pi^2 dV/dt on the orbit (w = 1): D5 {rD:.6f}, E {rE:.6f}; 16pi^2 d eta_phi/dt = {4*(rE - rD):.12f} (test Q1c: -1)')
okB &= abs(4*(rE - rD) + 1) < 1e-9

# ---------------- (c) eta_phi for the 12 cases ----------------
def g_ms(m2, mu02):
    return 0.0 if m2 <= 0 else m2*m2*(np.log(m2/mu02) - 1.5)/(64*PI2)
def eta_phi(w, sigma, a, mu0):
    VE = 4*(2*g_ms(a + sigma/2, mu0**2)); VD = 4*(g_ms(a + sigma, mu0**2) + g_ms(a, mu0**2))
    return 4*(VE - VD)/w**4
Lam, MN, mR = 9.766e14, 1.479e14, 4.431e13
WR = {'M_N': MN/Lam, 'm_R': mR/Lam}; MU0 = {'Lambda/2': 0.5, 'Lambda': 1.0, '2 Lambda': 2.0}
T = json.loads((HERE.parent/'ro_q2_fixed_order_run1.json').read_text(encoding='utf-8'))
rows = T['Q2 cases (mass units; b = 1/(8 g^2))']
g = 0.53513; b = 1/(8*g*g)
# vector tilt with the referee's own spectra (r2): A ln(mu0^2/w^2) + B
A = 27/(512*PI2); B = 3*((np.sum(np.array([1/16]*8 + [1/8] + [1/4]*3)**2*np.log(np.array([1/16]*8 + [1/8] + [1/4]*3)))
                        - np.sum(np.array([1/8]*8 + [5/8])**2*np.log(np.array([1/8]*8 + [5/8])))) - (5/6)*(15/64 - 33/64))/(16*PI2)
maxdev = 0.0; tot = []
for wl, w in WR.items():
    for ml, mu0 in MU0.items():
        for aos in (0.0, 1.0):
            s = w*w/2; ep = eta_phi(w, s, aos*s, mu0)
            ev_ = A*np.log(mu0**2/w**2) + B
            shk = 0.5*(1 - np.exp(-w*w)); ephk = eta_phi(w, shk, aos*shk, mu0)
            trow = [r for r in rows if r['w'] == wl and r['mu0'] == ml and r['a_over_sigma'] == aos][0]
            maxdev = max(maxdev, abs(ep - float(trow['eta_phi'])), abs(ev_ - float(trow['eta_vec'])),
                         abs(ephk - float(trow['eta_phi_heatkernel'])))
            icpt = 32*PI2*ep - np.log(mu0**2/s)
            tot.append(ev_ + ep)
            say(f'(c) w={wl:4s} mu0={ml:9s} a/sigma={aos:.0f}: eta_phi = {ep:.6f} (intercept {icpt:+.4f}; heat-kernel {ephk:.6f}, '
                f'{100*(ephk/ep - 1):+.2f}%); eta_vec = {ev_:.6f}; total = {ev_ + ep:.6f} = {(ev_ + ep)/b:.4f} b')
say(f'(c) max |referee - test| over eta_phi, eta_vec, eta_phi(heat kernel): {maxdev:.2e}; min total {min(tot):.6f}, max {max(tot):.6f}')
okC = maxdev < 1e-12 and min(tot) > 0

# ---------------- (d) robustness in the declared base mass a ----------------
say('(d) eta_phi as a function of a/sigma at w = M_N (MS-bar):')
for mu0 in (0.5, 1.0, 2.0):
    w = WR['M_N']; s = w*w/2
    vals = []
    for aos in (0, 0.1, 1, 3, 10, 30, 100, 1e3):
        a = aos*s; mmax = np.sqrt(a + s)
        vals.append((aos, eta_phi(w, s, a, mu0), mmax/mu0))
    txt = '; '.join(f'a/s={v[0]:g}: {v[1]:+.5f} (m_max/mu0={v[2]:.2f})' for v in vals)
    say(f'    mu0 = {mu0} Lambda: {txt}')
    # largest a for which eta_phi stays positive
    lo, hi = 0.0, 1e6
    for _ in range(200):
        mid = 0.5*(lo + hi)
        if eta_phi(w, s, mid*s, mu0) > 0: lo = mid
        else: hi = mid
    ev_ = A*np.log(mu0**2/w**2) + B
    say(f'    eta_phi > 0 for a/sigma < {lo:.2f}, i.e. m_max/mu0 < {np.sqrt((lo + 1)*s)/mu0:.3f}; '
        f'total eta_vec + eta_phi at a/sigma = 1e3: {ev_ + eta_phi(w, s, 1e3*s, mu0):+.5f} (non-decoupled MS-bar, bidoublet far above mu0)')
say('SUMMARY r3:', 'a', 'PASS' if okA else 'FAIL', '| b', 'PASS' if okB else 'FAIL', '| c', 'PASS' if okC else 'FAIL')
print('DONE')
