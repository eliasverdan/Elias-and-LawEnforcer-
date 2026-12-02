"""theory_symmetry.py -- agent "theory", 28 Sep 2026 (declared-input predictions scoping; not a frozen test).

Global and discrete symmetries of the one-family finite geometry (H_F = C^32, KO-6, CC Pati-Salam bimodule),
in an explicit abstract basis (sector s in {p, a} x chirality {L, R} x colour 4 x weak 2):
 (1) U(alpha_L, alpha_R) = phases (e^{i aL}, e^{i aR}, e^{-i aL}, e^{-i aR}) on (pL, pR, aL, aR) commutes with J,
     gamma_F and pi(A_F); it maps the J-real odd Hermitian menu onto itself, rephasing the blocks
     Dirac (pR<-pL): e^{i(aR-aL)}, Majorana-R (aR<-pR): e^{-2i aR}, Majorana-L (aL<-pL): e^{-2i aL}.
     alpha_L = alpha_R is Ad(u) for u = (e^{-i beta} 1_4, 1, 1) in U(A_F): the U(1) removed by unimodularity
     (fermion number F). alpha_L = -alpha_R is the Peccei-Quinn phase of restatement Prop. prop:doublet.
 (2) The nu_R nu_R vacuum block has charges F = -2, B-L = +2: F + (B-L) is unbroken and acts on fermions as 4B.
 (3) Parity P (pL <-> pR, aL <-> aR, colour and weak labels kept): commutes with J, anticommutes with gamma_F,
     swaps q_L <-> q_R in pi(A_F). P-invariance of the Dirac block forces K = K^dag (Hermitian Yukawas) and of the
     Majorana blocks M_L = M_R. theta-bar = arg det(M_u M_d) in {0, pi} for Hermitian Yukawas and real vevs.
     The PQ-breaking bidoublet mass term Tr(phi~^dag phi) is mapped by P (phi -> phi^dag) to its conjugate.
 (4) The element z = (i 1_4, 1, diag(i,-i)) of SU(4) x SU(2)_L x SU(2)_R fixes the (10,1,3) vev, moves the (4,1,2)
     vev, and is not in SU(3) x SU(2)_L x U(1)_Y: the (10,1,3) vacuum leaves an extra Z_2 (Z_2 strings).
"""
import sys, math, pathlib, itertools
import numpy as np

rng = np.random.default_rng(280928)
np.set_printoptions(precision=4, suppress=True, linewidth=150)

SECT = [('p', 'L'), ('p', 'R'), ('a', 'L'), ('a', 'R')]


def idx(s, chi, c, al):
    return SECT.index((s, chi)) * 8 + 2 * c + al


N = 32
# J: antiunitary, J psi = Jm conj(psi), swaps p <-> a keeping (chi, c, al)
Jm = np.zeros((N, N))
for (s, chi) in SECT:
    s2 = 'a' if s == 'p' else 'p'
    for c in range(4):
        for al in range(2):
            Jm[idx(s2, chi, c, al), idx(s, chi, c, al)] = 1.0
def Jop(A):          # J A J^{-1} for a linear operator A
    return Jm @ A.conj() @ Jm.T
gam = np.diag([{('p', 'L'): 1, ('p', 'R'): -1, ('a', 'L'): -1, ('a', 'R'): 1}[SECT[k // 8]] for k in range(N)]).astype(complex)


def quat(v):
    a, b, c, d = v
    return np.array([[a + 1j * b, c + 1j * d], [-c + 1j * d, a - 1j * b]])


def pi_rep(m, qL, qR):
    """CC PS bimodule: particles carry q_L / q_R on the weak index, antiparticles carry m on the colour index."""
    P = np.zeros((N, N), complex)
    I4 = np.eye(4); I2 = np.eye(2)
    blocks = {('p', 'L'): np.kron(I4, qL), ('p', 'R'): np.kron(I4, qR),
              ('a', 'L'): np.kron(m, I2), ('a', 'R'): np.kron(m, I2)}
    for k, (s, chi) in enumerate(SECT):
        P[8 * k:8 * k + 8, 8 * k:8 * k + 8] = blocks[(s, chi)]
    return P


def rand_alg():
    m = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    return pi_rep(m, quat(rng.normal(size=4)), quat(rng.normal(size=4)))


def rand_menu():
    X = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
    X = 0.5 * (X - gam @ X @ gam)          # odd part
    X = 0.5 * (X + X.conj().T)             # Hermitian
    X = 0.5 * (X + Jop(X))                 # J-commuting
    return X


def block(D, t, s):
    i, j = SECT.index(t), SECT.index(s)
    return D[8 * i:8 * i + 8, 8 * j:8 * j + 8]


def Uphase(aL, aR):
    ph = {('p', 'L'): aL, ('p', 'R'): aR, ('a', 'L'): -aL, ('a', 'R'): -aR}
    return np.diag([np.exp(1j * ph[SECT[k // 8]]) for k in range(N)])


def main():
    print('theory_symmetry.py  (agent theory, 28 Sep 2026)')
    # sanity: KO-6 signs and order zero
    print('J^2 = 1:', np.allclose(Jm @ Jm, np.eye(N)), ' J gamma = -gamma J:', np.allclose(Jop(gam), -gam))
    a, b = rand_alg(), rand_alg()
    print('order zero [pi(a), J pi(b) J^-1] = 0:', np.allclose(a @ Jop(b) - Jop(b) @ a, 0))
    # menu dimension (real) by sampling
    samp = np.array([np.concatenate([rand_menu().real.ravel(), rand_menu().imag.ravel()]) for _ in range(400)])
    print('real dimension of the one-family menu (odd, Hermitian, J-real):', np.linalg.matrix_rank(samp, tol=1e-8), '(expect 272)')

    # (1) U(alpha_L, alpha_R)
    aL, aR = 0.713, -0.291
    U = Uphase(aL, aR)
    print('\n(1) U(aL,aR): commutes with J:', np.allclose(U @ Jm, Jm @ U.conj()), ' with gamma_F:', np.allclose(U @ gam, gam @ U),
          ' with pi(A_F):', np.allclose(U @ a, a @ U))
    D = rand_menu()
    D2 = U @ D @ U.conj().T
    odd = np.allclose(D2, -gam @ D2 @ gam); herm = np.allclose(D2, D2.conj().T); jr = np.allclose(D2, Jop(D2))
    print('    U D U^dag stays in the menu (odd, Hermitian, J-real):', odd, herm, jr)
    for (t, s, nm, ph) in ((('p', 'R'), ('p', 'L'), 'Dirac pR<-pL', aR - aL), (('a', 'R'), ('p', 'R'), 'Majorana-R aR<-pR', -2 * aR),
                           (('a', 'L'), ('p', 'L'), 'Majorana-L aL<-pL', -2 * aL)):
        B0, B1 = block(D, t, s), block(D2, t, s)
        r = np.vdot(B0, B1) / np.vdot(B0, B0)
        print('    %-18s phase = %+.4f (expected %+.4f), |ratio| = %.6f' % (nm, np.angle(r), (ph + math.pi) % (2 * math.pi) - math.pi, abs(r)))
    for k in (2, 4, 6):
        print('    Tr D^%d invariant: %s' % (k, np.isclose(np.trace(np.linalg.matrix_power(D, k)), np.trace(np.linalg.matrix_power(D2, k)))))
    # fermion number = Ad(u), u = (e^{-i beta} 1_4, 1, 1)
    beta = 0.47
    u = pi_rep(np.exp(-1j * beta) * np.eye(4), np.eye(2), np.eye(2))
    Adu = u @ Jop(u)
    print('    Ad(u) = u J u J^-1 for u = (e^{-i b}1_4,1,1) equals U(b,b):', np.allclose(Adu, Uphase(beta, beta)),
          '; det_4 u = e^{-4ib} != 1 (removed by unimodularity)')
    # Is the PQ phase U(g,-g) of the form Ad(u) for unitary u in A_F?  Ad(u) on pL is qL (x) conj(m)-part ...
    # Test: U(g,-g) restricted to particles is e^{ig} on L and e^{-ig} on R: needs q_L = e^{ig} 1_2, not a unit quaternion.
    print('    PQ phase U(g,-g) acts as e^{ig} 1_2 on the L weak index: a unit quaternion only for g in {0, pi}: not in U(A_F)')

    # (2) charges of the Majorana vacuum
    BL = np.diag([1 / 3, 1 / 3, 1 / 3, -1.0])
    def charge_op(Qp4, sgnF):
        # generator on H_F: particles +Q, antiparticles -Q (Q acting on colour), F: particles +1, antiparticles -1
        diag = []
        for k in range(N):
            s, chi = SECT[k // 8]; c = (k % 8) // 2
            diag.append(Qp4[c, c] if s == 'p' else -Qp4[c, c])
        return np.diag(diag)
    QBL = charge_op(BL, 1)
    QF = np.diag([1.0 if SECT[k // 8][0] == 'p' else -1.0 for k in range(N)])
    nu_p = idx('p', 'R', 3, 0); nu_a = idx('a', 'R', 3, 0)
    ch = lambda Q: Q[nu_a, nu_a] - Q[nu_p, nu_p]
    print('\n(2) nu_R nu_R vacuum block (aR<-pR): F charge %+.0f, B-L charge %+.0f -> unbroken F + (B-L)' % (ch(QF), ch(QBL)))
    comb = QF + QBL
    for (nm, c) in (('quark', 0), ('lepton', 3)):
        print('    F + (B-L) on a %s particle: %+.4f  (4B = %+.4f)' % (nm, comb[idx('p', 'L', c, 0), idx('p', 'L', c, 0)], 4 / 3 if c < 3 else 0.0))

    # (3) parity
    Pm = np.zeros((N, N))
    for s in ('p', 'a'):
        for c in range(4):
            for al in range(2):
                Pm[idx(s, 'R', c, al), idx(s, 'L', c, al)] = 1
                Pm[idx(s, 'L', c, al), idx(s, 'R', c, al)] = 1
    qL, qR = quat(rng.normal(size=4)), quat(rng.normal(size=4)); m = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    print('\n(3) parity P: [P,J] = 0:', np.allclose(Pm @ Jm, Jm @ Pm), ' P gamma P = -gamma:', np.allclose(Pm @ gam @ Pm, -gam),
          ' P pi(m,qL,qR) P = pi(m,qR,qL):', np.allclose(Pm @ pi_rep(m, qL, qR) @ Pm, pi_rep(m, qR, qL)))
    D = rand_menu()
    DP = Pm @ D @ Pm
    print('    P maps the menu onto itself (odd, Hermitian, J-real):', np.allclose(DP, -gam @ DP @ gam), np.allclose(DP, DP.conj().T), np.allclose(DP, Jop(DP)))
    K = block(D, ('p', 'R'), ('p', 'L'))
    KP = block(DP, ('p', 'R'), ('p', 'L'))
    print('    Dirac block after P equals K^dag:', np.allclose(KP, K.conj().T), '-> P-invariant D_F needs K = K^dag (Hermitian Yukawas)')
    MR, ML = block(D, ('a', 'R'), ('p', 'R')), block(D, ('a', 'L'), ('p', 'L'))
    print('    Majorana blocks swapped (M_R <-> M_L):', np.allclose(block(DP, ('a', 'R'), ('p', 'R')), ML), np.allclose(block(DP, ('a', 'L'), ('p', 'L')), MR))
    # theta-bar with Hermitian Yukawas and real vevs (three families)
    thetas = []
    for _ in range(2000):
        Yu = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Yu = Yu + Yu.conj().T
        Yd = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Yd = Yd + Yd.conj().T
        ku, kd = 174.0 * rng.choice([1, -1]), 3.0 * rng.choice([1, -1])
        thetas.append(np.angle(np.linalg.det(Yu * ku) * np.linalg.det(Yd * kd)))
    th = np.abs(np.array(thetas))
    print('    Hermitian Y_u, Y_d, real vevs: theta-bar = arg det(M_u M_d) in {0, pi}: max min(|th|, |pi-|th||) = %.1e;'
          ' fraction at pi: %.3f (the sign of det is a discrete choice)' % (np.max(np.minimum(th, np.abs(math.pi - th))), np.mean(th > 1.0)))
    # with a relative vev phase alpha: theta-bar = 3 alpha (mod pi) for the up/down sectors (3 families)
    alpha = 1e-3
    Yu = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Yu = Yu + Yu.conj().T
    Yd = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Yd = Yd + Yd.conj().T
    t0 = np.angle(np.linalg.det(Yu * 174) * np.linalg.det(Yd * 3))
    t1 = np.angle(np.linalg.det(Yu * 174) * np.linalg.det(Yd * 3 * np.exp(1j * alpha)))
    print('    a relative vev phase alpha = 1e-3 shifts theta-bar by %.4e (= 3 alpha): a spontaneous phase must be < ~3e-11'
          % ((t1 - t0 + math.pi) % (2 * math.pi) - math.pi))
    # PQ-breaking bidoublet mass term under P: phi -> phi^dag
    s2 = np.array([[0, -1j], [1j, 0]])
    tl = lambda ph: s2 @ ph.conj() @ s2
    ph = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    T1 = np.trace(tl(ph).conj().T @ ph)
    phP = ph.conj().T
    T2 = np.trace(tl(phP).conj().T @ phP)
    print('    Tr(phi~^dag phi) -> under phi -> phi^dag: %s ; equals conj(Tr(phi~^dag phi)): %s -> P forces m12^2 real'
          % (np.round(T2, 6), np.isclose(T2, np.conj(T1))))

    # (4) the extra Z_2 of the (10,1,3) vacuum
    z4 = 1j * np.eye(4); zR = np.diag([1j, -1j])
    enu = np.zeros(8, complex); enu[6] = 1.0
    g8 = np.kron(z4, zR)
    v412 = g8 @ enu
    H = np.outer(enu, enu); Hz = g8 @ H @ g8.T
    print('\n(4) z = (i 1_4, 1, diag(i,-i)): on the (4,1,2) vev: factor %s ; on the (10,1,3) vev: factor %s'
          % (np.round(v412[6], 6), np.round(Hz[6, 6], 6)))
    # action of z on the 16 (left-handed Weyl): (4,2,1): i on colour 4 ; (4bar,1,2): conj(i) x conj(diag(i,-i))
    phases16 = {}
    for c in range(4):
        for al in range(2):
            phases16[('F', c, al)] = 1j                                    # (4,2,1)
            phases16[('Fc', c, al)] = np.conj(1j) * np.conj(np.diag([1j, -1j])[al, al])   # (4bar,1,2)
    # SM charges of the 16: Y and colour
    def Ysm(kind, c, al):
        if kind == 'F':
            return (1 / 6 if c < 3 else -1 / 2)
        t3 = 0.5 if al == 0 else -0.5      # right-handed particle T3R; F^c carries -T3R, -(B-L)/2
        bl = 1 / 3 if c < 3 else -1.0
        return -(t3 + bl / 2)
    best = 1e9
    omega = np.exp(2j * math.pi / 3)
    ths = np.linspace(0, 12 * math.pi, 240001)
    for cc in (1, omega, omega ** 2):
        for sL in (1, -1):
            err = np.zeros_like(ths)
            for (kind, c, al), ph0 in phases16.items():
                col = (cc if c < 3 else 1) if kind == 'F' else (np.conj(cc) if c < 3 else 1)
                sl = sL if kind == 'F' else 1
                err = np.maximum(err, np.abs(col * sl * np.exp(1j * ths * Ysm(kind, c, al)) - ph0))
            best = min(best, float(err.min()))
    # control: the SM element (omega, 1, theta = 2 pi) must be matched exactly by itself
    ctrl = {}
    for (kind, c, al) in phases16:
        col = (omega if c < 3 else 1) if kind == 'F' else (np.conj(omega) if c < 3 else 1)
        ctrl[(kind, c, al)] = col * np.exp(1j * 2 * math.pi * Ysm(kind, c, al))
    cbest = 1e9
    for cc in (1, omega, omega ** 2):
        for sL in (1, -1):
            err = np.zeros_like(ths)
            for (kind, c, al), ph0 in ctrl.items():
                col = (cc if c < 3 else 1) if kind == 'F' else (np.conj(cc) if c < 3 else 1)
                sl = sL if kind == 'F' else 1
                err = np.maximum(err, np.abs(col * sl * np.exp(1j * ths * Ysm(kind, c, al)) - ph0))
            cbest = min(cbest, float(err.min()))
    print('    control: an SM element is recovered by the same search with mismatch %.1e' % cbest)
    print('    min over (Z_3 centre, SU(2)_L centre, e^{i theta Y}) of max |phase mismatch| on the 16: %.3f'
          ' (> 0: z is not in the SM group -> pi_0(H) contains Z_2)' % best)
    print('\ndone')


if __name__ == '__main__':
    main()
