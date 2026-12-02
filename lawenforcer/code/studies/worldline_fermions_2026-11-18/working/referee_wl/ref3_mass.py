# Referee WL, script 3: the only place where the relative sign of eta and G is visible to the worldline: a term linear in psi_A in the
# supercharge, Q(k) = theta^mu k_mu + c * psi_A phi^A  (phi a constant vector of V, c = 1 or i).
# For each sign convention, each block (phi in V_+ or V_-) and each c, test
#   (i)  Q self-adjoint (or anti-self-adjoint, whichever the kinetic term theta.k is) for the form (Dirac form on the base) x (positive internal form);
#   (ii) the sign of the four-dimensional mass squared from Q^2 = 0;
#   (iii) existence of an antilinear J, J^2 = +1, commuting with the total parity, with J Q(k) J^-1 = +-Q(-k)   (position space: k -> -k)
#         (a Majorana condition compatible with the wave equation).
# Run: py -3.11 ref3_mass.py > ref3_mass_output.txt
import numpy as np
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
JW = []
for j in range(7):
    JW.append(kron(*([sz] * j + [sx] + [s0] * (6 - j)))); JW.append(kron(*([sz] * j + [sy] + [s0] * (6 - j))))
I = np.eye(128)
rng = np.random.default_rng(3)
for eta_sign, lab in ((+1, 'eta = (+,-,-,-), total (7,7)'), (-1, 'eta = (-,+,+,+), total (9,5)')):
    sgT = eta_sign * np.array([1.0, -1, -1, -1]); sgV = np.array([1.0] * 6 + [-1.0] * 4); sg = np.concatenate([sgT, sgV])
    g = [JW[a] if sg[a] > 0 else 1j * JW[a] for a in range(14)]
    th = [x / np.sqrt(2) for x in g[:4]]; ps = [x / np.sqrt(2) for x in g[4:]]      # theta^mu with {,} = eta^{mu nu}; psi_a with {,} = G_ab
    def chir(gs):
        M = I.astype(complex)
        for x in gs: M = M @ x
        return M / np.sqrt((M @ M)[0, 0])
    cT, cV, cA = chir(g[:4]), chir(g[4:]), chir(g)
    B = g[0] if eta_sign > 0 else 1j * g[0]            # Hermitian; (B theta^mu)^dagger = B theta^mu : the Dirac form on the base, positive on the internal index
    sB = 1 if np.allclose((B @ th[0]).conj().T, B @ th[0]) else -1          # theta.k is B-self-adjoint (sB=+1) or B-anti-self-adjoint (sB=-1), uniformly:
    assert np.allclose(B, B.conj().T) and all(np.allclose((B @ t).conj().T, sB * B @ t) for t in th)
    Js = []
    for which in ('imag', 'real'):
        U = I.astype(complex)
        for x in g:
            isreal = np.allclose(x.imag, 0)
            if (which == 'imag' and not isreal) or (which == 'real' and isreal): U = U @ x
        for pn, pre in (('1', I), ('chiT', cT), ('chiV', cV)):
            W = pre @ U
            if np.allclose(W @ cA.conj(), cA @ W): Js.append((f'{pn}*U_{which}', W, (W @ W.conj())[0, 0].real))
    print(lab)
    for blk, rngA in (('V_+ (the sextet (6,1,1): five traceless spatial modes and the lapse-like mode)', range(0, 6)), ('V_- (the bidoublet (1,2,2): shifts and conformal mode)', range(6, 10))):
        phi = np.zeros(10); phi[list(rngA)] = rng.normal(size=len(rngA))
        Gphi = float(sum(sgV[a] * phi[a] ** 2 for a in range(10)))
        for c in (1, 1j):
            M = c * sum(phi[a] * sgV[a] * ps[a] for a in range(10))       # psi_A phi^A with phi^A = G^{AB} phi_B; (psi.phi)^2 = G(phi,phi)/2
            def Q(k): return sum(k[m] * th[m] for m in range(4)) + M       # k_mu lower, theta^mu upper
            k = rng.normal(size=4)
            sa = np.allclose((B @ Q(k)).conj().T, sB * B @ Q(k))   # the mass term has the same adjointness as the kinetic term
            # mass shell: Q(k)^2 = (1/2)(eta^{mu nu} k_mu k_nu + c^2 G(phi,phi)) ; check and read m^2 = E^2 - p^2
            Q2 = Q(k) @ Q(k); k2 = float(sum(sgT[m] * k[m] ** 2 for m in range(4)))
            assert np.allclose(Q2, 0.5 * (k2 + (c * c).real * Gphi) * I)
            m2 = -eta_sign * (c * c).real * Gphi                             # eta_sign * (E^2 - p^2) + c^2 G = 0
            okJ = []
            for nm, W, J2 in Js:
                for eps in (1, -1):
                    if np.allclose(W @ Q(k).conj(), eps * Q(-k) @ W): okJ.append((nm, int(round(J2)), eps))
            plus = [x for x in okJ if x[1] == 1]
            print(f'   phi in {blk[:3]}, c = {"1" if c == 1 else "i"}: Q self-adjoint (Dirac x positive form): {str(sa):5s}; m^2 = {"+" if m2 > 0 else "-"}|G(phi,phi)| ({"real mass" if m2 > 0 else "TACHYON"});'
                  f' Majorana J with J^2=+1: {"yes" if plus else "no "}; with J^2=-1 only: {"yes" if (okJ and not plus) else "no"}')
    print('   blocks:', 'V_+ = sextet (6,1,1), V_- = bidoublet (1,2,2)')
    # ---- B. the real structure of the compact form: J' = (product of the four V_- generators) * J. It commutes with the 21 compact bivectors
    # and anticommutes with the 24 non-compact ones; it is the real structure of Cl(1,3) x Cl(10,0), i.e. of the majorant.
    PV = I.astype(complex)
    for a in range(10, 14): PV = PV @ g[a]
    phi = rng.normal(size=10); k = rng.normal(size=4)
    def Qsa(k):                                         # self-adjoint choice in each block (from part A)
        cp, cm = ((1j, 1) if eta_sign > 0 else (1, 1j))
        return sum(k[m] * th[m] for m in range(4)) + cp * sum(phi[a] * ps[a] for a in range(6)) + cm * sum(-phi[a] * ps[a] for a in range(6, 10))
    sa = np.allclose((B @ Qsa(k)).conj().T, sB * B @ Qsa(k))
    found = []
    for nm, W, J2 in Js:
        for tag, W2 in ((nm, W), ('P_- * ' + nm, PV @ W)):
            if not np.allclose(W2 @ cA.conj(), cA @ W2): continue
            J22 = (W2 @ W2.conj())[0, 0].real
            for eps in (1, -1):
                if np.allclose(W2 @ Qsa(k).conj(), eps * Qsa(-k) @ W2):
                    nk = sum(1 for a in range(4, 14) for b in range(a + 1, 14) if sg[a] == sg[b] and np.allclose(W2 @ (g[a] @ g[b]).conj(), g[a] @ g[b] @ W2))
                    nm_ = sum(1 for a in range(4, 14) for b in range(a + 1, 14) if sg[a] != sg[b] and np.allclose(W2 @ (g[a] @ g[b]).conj(), g[a] @ g[b] @ W2))
                    found.append((tag, int(round(J22)), nk, nm_))
    print(f'   B. Q = theta.k + (self-adjoint mass terms from BOTH blocks), self-adjoint: {sa}. Antilinear J commuting with total parity and compatible with it:')
    for tag, J22, nk, nm_ in found:
        print(f'        J = {tag}: J^2 = {J22:+d}; commutes with {nk} of the 21 compact and {nm_} of the 24 non-compact internal bivectors')
    if not found: print('        none')
