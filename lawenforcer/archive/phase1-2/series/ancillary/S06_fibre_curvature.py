#!/usr/bin/env python3
"""S06 -- Curvature for the printed DeWitt metric on actual variations.

G_q(h,k)=tr(q^-1 h q^-1 k)+lambda tr(q^-1 h)tr(q^-1 k).
The congruence map has h=2qS; generator coordinates pull this metric back
as 4[tr(ST)+lambda tr(S)tr(T)]. The old -36 used the unscaled generator
metric and is not the curvature of the printed variation metric.

This check derives curvature from the affine-coordinate Levi-Civita
connection, independently of the symmetric-pair commutator formula.
The sibling 515 check uses the correctly pulled-back generator metric.
See audits/GEOMETRY_REPAIR_REGISTRATION_2026-09-07.md.
"""
import numpy as np


def coordinate_curvature(n=4):
    # At q=I; actual variations, orthonormal for tr(hk).
    basis = []
    for i in range(n):
        h = np.zeros((n, n)); h[i, i] = 1
        basis.append(h)
    for i in range(n):
        for j in range(i + 1, n):
            h = np.zeros((n, n)); h[i, j] = h[j, i] = 1 / np.sqrt(2)
            basis.append(h)
    tr = np.trace
    d = len(basis)

    def connection(h, k):
        return -(h @ k + k @ h) / 2

    def derivative_connection(h, k, ell):
        # d(q^-1)[h]=-q^-1 h q^-1, evaluated at q=I.
        return (k @ h @ ell + ell @ h @ k) / 2

    def curvature(h, k, ell):
        return (derivative_connection(h, k, ell)
                - derivative_connection(k, h, ell)
                + connection(h, connection(k, ell))
                - connection(k, connection(h, ell)))

    ric = np.array([[sum(tr(h @ curvature(h, k, ell)) for h in basis)
                     for ell in basis] for k in basis])
    expected = np.array([[(tr(h)*tr(k)-n*tr(h@k))/4
                          for k in basis] for h in basis])
    assert np.allclose(ric, expected), 'coordinate Ricci identity'
    assert np.allclose(np.sort(np.linalg.eigvalsh(ric)), [-n/4]*(d-1)+[0])
    for lam in (0.0, -0.5, 1.0):
        if np.isclose(1+n*lam, 0):
            continue
        gram = np.array([[tr(h@k)+lam*tr(h)*tr(k) for k in basis] for h in basis])
        scalar = float(np.trace(np.linalg.solve(gram, ric)))
        assert np.isclose(scalar, -n*(n-1)*(n+2)/8)
        print(f'n={n}, lambda={lam:g}: R={scalar:g}')
    if n == 4:
        riemann2 = sum(tr(curvature(h,k,ell)@v)**2
                       for h in basis for k in basis for ell in basis for v in basis)
        ricci2 = float(np.trace(ric @ ric))
        assert np.isclose(ricci2, 9) and np.isclose(riemann2, 13.5)
        print(f'Ricci squared={ricci2:g}; Riemann squared={riemann2:g}; '
              f'quadratic Gauss-Bonnet density={81-4*ricci2+riemann2:g}')
    return ric


if __name__ == '__main__':
    for n in (2, 3, 4, 5):
        coordinate_curvature(n)
    print('PASS: printed variation metric; R_F=-9 at n=4.')
