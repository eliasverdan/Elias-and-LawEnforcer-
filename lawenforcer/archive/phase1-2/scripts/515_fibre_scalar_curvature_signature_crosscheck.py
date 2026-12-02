#!/usr/bin/env python3
"""515 -- DeWitt curvature in correctly normalized generator coordinates.

For actual variations h=2qS, the printed metric pulls back as
4[tr(ST)+lambda tr(S)tr(T)]. With R(S,T)U=-[[S,T],U], its scalar
curvature is -n(n-1)(n+2)/8, independent of signature and nondegenerate
lambda. This repairs the earlier missing factor four. No conclusion
about another programme's physical localization width follows here.
Historical inputs/results are preserved in the repair snapshot, not
reclassified as successful original preregistrations.
"""
import numpy as np


def scalar_curvature(eta, lam):
    n = len(eta)
    if np.isclose(1+n*lam, 0, atol=1e-14, rtol=0):
        raise ValueError('degenerate DeWitt metric at lambda=-1/n')
    basis = []
    for i in range(n):
        for j in range(i,n):
            h = np.zeros((n,n)); h[i,j] = h[j,i] = 1
            basis.append(eta @ h / 2)  # S=(1/2) q^-1 h, eta^-1=eta.
    def metric(s,t):
        return 4*(np.trace(s@t)+lam*np.trace(s)*np.trace(t))
    gram = np.array([[metric(s,t) for t in basis] for s in basis])
    w,u = np.linalg.eigh(gram)
    assert np.min(np.abs(w)) > 1e-12, 'nondegenerate metric required'
    transform = u @ np.diag(1/np.sqrt(np.abs(w)))
    eps = np.sign(w)
    d = len(basis)
    e = [sum(transform[a,i]*basis[a] for a in range(d)) for i in range(d)]
    assert np.allclose([[metric(s,t) for t in e] for s in e], np.diag(eps))
    def comm(s,t):
        return s@t-t@s
    ric = np.array([[sum(eps[i]*metric(-comm(comm(e[i],e[j]),e[k]),e[i])
                        for i in range(d)) for k in range(d)] for j in range(d)])
    return float(np.trace(np.diag(eps)@ric)), eps


if __name__ == '__main__':
    count = 0
    for n in (2,3,4,5):
        expected = -n*(n-1)*(n+2)/8
        for eta in (np.eye(n), np.diag([1.0]+[-1.0]*(n-1))):
            for lam in (0.0,-0.5,-1.0,2.0):
                if np.isclose(1+n*lam,0):
                    continue
                scalar, eps = scalar_curvature(eta,lam)
                assert np.isclose(scalar,expected), (n,lam,scalar,expected)
                count += 1
                if n == 4:
                    print(f'n=4, signature={(int((eps>0).sum()),int((eps<0).sum()))}, '
                          f'lambda={lam:g}: R={scalar:g}')
            try:
                scalar_curvature(eta,-1/n)
            except ValueError:
                count += 1
            else:
                raise AssertionError('degenerate metric was accepted')
    print(f'PASS: {count} scalar/degeneracy cases; n=2..5; '
          'R_F=-9 for the printed variation metric at n=4.')
