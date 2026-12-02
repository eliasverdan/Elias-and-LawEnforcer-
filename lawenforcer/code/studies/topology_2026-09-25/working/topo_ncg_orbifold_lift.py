"""topo_ncg_orbifold_lift.py -- orbifold parities in the spectral-triple setting (exploratory, not pre-registered).

In a field-theory orbifold every bulk field carries a free intrinsic parity. In an almost-commutative spectral triple
the parity is an algebra automorphism Ad(u), u = (u_R, u_L, u_4) in H_R + H_L + M_4(C) with Ad(u)^2 = id, implemented
on H_F by the canonical lift U = u J u J^{-1}. The only freedom left is a central element of A_F, i.e. the global
fermion-number phase e^{i phi} (from the centre U(1) of M_4(C)) and signs on H_R, H_L. The scalar zero modes are the
components of D_F that U leaves invariant: phase(target) * conj(phase(source)) = 1.

Basis (CCvS Pati-Salam bimodule, one family): particles psi_(alpha,a), alpha in {R+, R-, L+, L-}, a in {1,2,3,l};
antiparticles J psi_(alpha,a). U acts on a particle by u_LR(alpha) * conj(u_4(a)) and on an antiparticle by the
complex conjugate. Components tested: the Dirac (1,2,2) Higgs block (L -> R, same a), the (15,2,2) leptoquark block
(L -> R, a colour, b lepton), and the Majorana block (R particle -> R antiparticle).
"""
import itertools, cmath

I = 1j
ALPHA = ['R+', 'R-', 'L+', 'L-']
A4 = ['q1', 'q2', 'q3', 'l']


def lift(uR, uL, u4):
    """eigenvalue of U on particle (alpha, a)"""
    def lam(alpha, a):
        ua = {'R+': uR[0], 'R-': uR[1], 'L+': uL[0], 'L-': uL[1]}[alpha]
        return ua * u4[A4.index(a)].conjugate()
    return lam


def close(z, w=1.0):
    return abs(z - w) < 1e-12


def analyse(name, uR, uL, u4):
    lam = lift(uR, uL, u4)
    higgs = [(b, a) for b in ('R+', 'R-') for a in ('L+', 'L-')
             if close(lam(b, 'l') * lam(a, 'l').conjugate())]            # same colour index: colour factor cancels
    lq = [(b, a) for b in ('R+', 'R-') for a in ('L+', 'L-')
          if close(lam(b, 'l') * lam(a, 'q1').conjugate())]
    maj = {}
    for (b, x), (a, y) in itertools.combinations_with_replacement([(r, c) for r in ('R+', 'R-') for c in A4], 2):
        ph = lam(b, x).conjugate() * lam(a, y).conjugate()   # antiparticle target (conj) times conj(particle source)
        maj[(b, x, a, y)] = close(ph)
    nn = maj[('R+', 'l', 'R+', 'l')]
    ne = maj[('R+', 'l', 'R-', 'l')]
    ee = maj[('R-', 'l', 'R-', 'l')]
    qq = any(v for k, v in maj.items() if k[1] != 'l' and k[3] != 'l')
    ql = any(v for k, v in maj.items() if (k[1] == 'l') != (k[3] == 'l'))
    print('%-46s Higgs zero modes %-28s LQ %-8s | Majorana: nuRnuR %-5s nuReR %-5s eReR %-5s qq %-5s ql %-5s' % (
        name, higgs if higgs else 'NONE', 'kept' if lq else 'removed', nn, ne, ee, qq, ql))


def main():
    print(__doc__.split('\n')[0])
    one = (1 + 0j, 1 + 0j)
    iR = (I, -I)                                     # unit imaginary quaternion on C^2: Ad is an involution
    CL = [1 + 0j, 1 + 0j, 1 + 0j, -1 + 0j]
    for phi_name, phi in (('phi=0', 0.0), ('phi=pi/2', cmath.pi / 2), ('phi=pi/4', cmath.pi / 4)):
        f = cmath.exp(I * phi)
        print('--- fermion-number phase %s (centre of M_4(C)); sign choices on H_R, H_L included below' % phi_name)
        analyse('CL only (u4=diag(1,1,1,-1))', one, one, [f * c for c in CL])
        for sR in (1, -1):
            for sL in (1, -1):
                analyse('R parity (u_R=i), signs sR=%+d sL=%+d' % (sR, sL), (sR * iR[0], sR * iR[1]),
                        (sL * one[0], sL * one[1]), [f * 1 for _ in CL])
                analyse('CL + R parity, signs sR=%+d sL=%+d' % (sR, sL), (sR * iR[0], sR * iR[1]),
                        (sL * one[0], sL * one[1]), [f * c for c in CL])
        analyse('R and L parities (u_R=u_L=i: breaks SU(2)_L)', iR, iR, [f * c for c in CL])
    print('\nReading: with SU(2)_L unbroken (u_L = +-1) every SU(2)_R-breaking parity gives the Higgs phases +-i, so no')
    print('Higgs zero mode survives; keeping the Higgs forces u_R = +-1, and then nuRnuR, nuReR, eReR share one parity.')
    print('The free intrinsic parities of a field-theory orbifold are exactly what the canonical lift does not supply.')


if __name__ == '__main__':
    main()
