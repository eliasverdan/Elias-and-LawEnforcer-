"""Referee: is the cone-inclusive second-order action Q invariant under the logarithmic gauge directions?

Q is derived here from I = -pi rho(r_h)^2 - (P/4) int N H dr - P [N rho rho'/h]_R (alpha_ref_lib.second_order_density).
Q1  first-order part of I vanishes on fields with a free cone angle and on gauge directions
Q2  York's tangent satisfies the constraint: Q(lapse, York) = 0
Q3  Q(polynomial gauge, anything) = 0
Q4  Q(logarithmic / power gauge, anything) = 0 ?   (xi ~ x ln^j x, xi ~ x^(1+sigma))
Q5  negative index of Q on E0 (= on the slice if Q4 holds), stable and unstable saddles
All entries are quoted relative to sqrt(G0(u) G0(v)) (L2 norms), next to the typical size of Q on E0 in the same units.
"""
import sys
import numpy as np
import alpha_ref_lib as L

(_, Ksym), (L1f, Kf) = L.second_order_density()
import sympy as sp
names = L.JET
print('second-order density N*H, nonzero K_ij (jet a, b, c, bp, cp, cpp):')
for i in range(6):
    for j in range(i, 6):
        if Ksym[i, j] != 0:
            print('   K[%s,%s] = %s' % (names[i], names[j], sp.factor(Ksym[i, j])))
print('   (no a*a entry: %s)' % (Ksym[0, 0] == 0))


def rel(geo, Qm, U, V):
    nu = np.sqrt(np.diag(geo.gram01(U, U)[0])); nv = np.sqrt(np.diag(geo.gram01(V, V)[0]))
    return np.abs(Qm / np.outer(nu, nv)).max()


geoms = [(0, 1.0, 1.2), (0, 1.0, 1.45), (0, 1.0, 2.0), (1, 1.0, 4.0), (1, 0.3, 0.45), (1, 0.3, 1.0)]
n = 6
for g in geoms:
    for (nq, power) in ((700, 5), (1100, 7)):
        geo = L.Geo(*g, nq=nq, power=power)
        E0, theta = geo.low(n)
        Wp = geo.gauges(M=8)
        Wl1 = geo.gauges(logs=[(1, 4)])
        Wl2 = geo.gauges(logs=[(2, 4), (3, 3)])
        Wpw = geo.gauges(pows=[(0.5, 3), (0.25, 3), (-0.25, 3), (-0.4, 2)])
        allW = Wp + Wl1 + Wl2 + Wpw
        f1 = geo.first_order(E0 + allW, L1f)
        nrm = np.sqrt(np.diag(geo.gram01(E0 + allW, E0 + allW)[0]))
        Qee = geo.Qform(E0, E0, Kf)
        typ = rel(geo, Qee, E0, E0)
        lap = E0[:n + 1]
        york = [E0[-1]]
        q2 = rel(geo, geo.Qform(lap, york, Kf), lap, york)
        out = []
        for nm, Wx in (('poly', Wp), ('ln', Wl1), ('ln^2,ln^3', Wl2), ('x^sigma', Wpw)):
            qe = rel(geo, geo.Qform(Wx, E0, Kf), Wx, E0)
            qw = rel(geo, geo.Qform(Wx, allW, Kf), Wx, allW)
            out.append('%s: with E0 %.1e, with gauge %.1e' % (nm, qe, qw))
        ne, nz, npos, w = L.inertia(Qee)
        asym = np.abs(Qee - Qee.T).max() / np.abs(Qee).max()
        print('%s nq=%d p=%d:' % (L.tag(g), nq, power))
        print('   Q1 first order, max |I_1|/L2 norm: E0 %.1e, gauge %.1e' % (np.abs(f1[:len(E0)] / nrm[:len(E0)]).max(), np.abs(f1[len(E0):] / nrm[len(E0):]).max()))
        print('   Q2 Q(lapse, York) %.1e   [typical Q on E0: %.2e; asymmetry of the computed Q: %.1e]' % (q2, typ, asym))
        print('   Q3/Q4 max |Q(gauge, .)|:  ' + ';  '.join(out))
        print('   Q5 inertia of Q on E0 (neg, zero, pos) = (%d, %d, %d); n + 1 = %d' % (ne, nz, npos, n + 1))
        sys.stdout.flush()
