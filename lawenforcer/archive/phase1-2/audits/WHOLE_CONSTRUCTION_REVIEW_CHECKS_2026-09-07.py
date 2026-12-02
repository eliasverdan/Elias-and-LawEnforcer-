"""Independent coordinate checks. See sibling registration. Exact arithmetic."""
import json
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import numpy as np

HALF = F(1, 2)

def inverse(a):
    n = len(a)
    a = np.concatenate((a.copy(), np.eye(n, dtype=object)), axis=1)
    for col in range(n):
        pivot = next(row for row in range(col,n) if a[row,col])
        a[[col,pivot]] = a[[pivot,col]]
        a[col] = a[col] * (F(1)/a[col,col])
        for row in range(n):
            if row != col:
                a[row] = a[row] - a[row,col]*a[col]
    return a[:,n:]

def check_geometry(signs):
    n = len(signs)
    Q = np.diag(np.array(signs,dtype=object))  # Q equals its inverse here
    positions = [(i, j) for i in range(n) for j in range(i, n)]
    basis = []
    for i, j in positions:
        B = np.zeros((n,n),dtype=object)
        B[i, j] = B[j, i] = 1
        basis.append(B)
    d = len(basis)
    def connection(H, K):
        return -HALF * (H @ Q @ K + K @ Q @ H)
    def derivative_connection(H, K, L):
        # d(Q^-1)[H] = -Q^-1 H Q^-1
        return HALF * (K @ Q @ H @ Q @ L + L @ Q @ H @ Q @ K)
    def curvature(H, K, L):
        return (derivative_connection(H, K, L)
                - derivative_connection(K, H, L)
                + connection(H, connection(K, L))
                - connection(K, connection(H, L)))
    R = [[[curvature(H, K, L) for L in basis] for K in basis] for H in basis]
    # Ric(K,L) = trace(H -> R(H,K)L), in the affine coordinate basis.
    ric = np.array([[sum(R[i][j][k][a,b]
                       for i, (a,b) in enumerate(positions))
                       for k in range(d)] for j in range(d)],dtype=object)
    out = []
    for lam in [F(0), -HALF, F(1)]:
        if 1+n*lam == 0:
            continue
        def metric(H,K):
            return np.trace(Q@H@Q@K) + lam*np.trace(Q@H)*np.trace(Q@K)
        def derivative_metric(H,K,L):
            return (-np.trace(Q@H@Q@K@Q@L + Q@K@Q@H@Q@L)
                    -lam*(np.trace(Q@H@Q@K)*np.trace(Q@L)
                           +np.trace(Q@K)*np.trace(Q@H@Q@L)))
        # Constant coordinate fields commute; this is the full Koszul identity.
        koszul = all(2*metric(connection(H,K),L)
                     == derivative_metric(H,K,L)+derivative_metric(K,H,L)
                        -derivative_metric(L,H,K)
                     for H in basis for K in basis for L in basis)
        gram = np.array([[metric(H,K) for K in basis] for H in basis],dtype=object)
        inv = inverse(gram)
        scalar = np.trace(inv@ric)
        formula = np.array([[(np.trace(Q@H)*np.trace(Q@K)
             -n*np.trace(Q@H@Q@K))*F(1,4) for K in basis] for H in basis],dtype=object)
        assert koszul and np.array_equal(ric,formula)
        assert scalar == -F(n*(n-1)*(n+2),8)
        row = dict(n=n, signs=signs, lam=str(lam), scalar=str(scalar),
                   koszul=True, coordinate_ricci_identity=True)
        if lam == 0:
            assert np.array_equal(gram,np.diag(np.diag(gram)))
            riemann2 = sum(metric(R[i][j][k],basis[l])**2
                / (gram[i,i]*gram[j,j]*gram[k,k]*gram[l,l])
                for i in range(d) for j in range(d)
                for k in range(d) for l in range(d))
            ricci2 = np.trace(inv@ric@inv@ric)
            row.update(ricci_squared=str(ricci2),riemann_squared=str(riemann2),
                       gauss_bonnet_density=str(scalar**2-4*ricci2+riemann2))
        out.append(row)
    return out

if __name__ == '__main__':
    output = {'geometry': []}
    for signs in [[1,1],[1,-1],[1,1,1,1],[1,-1,-1,-1]]:
        rows = check_geometry(signs)
        output['geometry'].extend(rows)
        print(json.dumps(rows), flush=True)
    Yu, Yd = np.diag([-1,2,3]), np.diag([4,5,6])
    assert np.array_equal(Yu,Yu.T.conj()) and np.array_equal(Yd,Yd.T.conj())
    det = int(np.prod(np.diag(Yu))*np.prod(np.diag(Yd)))
    assert det < 0
    output['strong_cp_counterexample'] = dict(Yu=[-1,2,3],Yd=[4,5,6],
        determinant_product=str(det),positive_singular_masses=[1,2,3,4,5,6],
        theta_gauge='0',arg_determinant='pi',theta_bar='pi mod 2pi')
    output['exponential_cutoff_check'] = [dict(k=k,
        mellin_moment=str(factorial(k-1)),correct_heat_weight='1',
        printed_unrescaled_weight=str(factorial(k-1))) for k in [5,6,7]]
    X = np.zeros((4,4),dtype=object)
    X[1,2], X[2,1] = 1,-1
    norms = []
    for diag in [[1,-1,-1,-1],[1,-2,-1,-1]]:
        q = np.diag(np.array(diag,dtype=object))
        qi = inverse(q)
        xi = X.T@q+q@X
        norms.append(np.trace(qi@xi@qi@xi)-HALF*np.trace(qi@xi)**2)
    assert norms == [0,1]
    output['fixed_killing_field_norms'] = [str(x) for x in norms]
    q = np.diag(np.array([1,-1,-1,-1],dtype=object))
    h = np.zeros((4,4),dtype=object)
    h[0,1]=h[1,0]=h[0,2]=h[2,0]=1
    pairs = []
    for v in [q,h]:
        g0 = np.trace(q@v@q@v)
        tr = np.trace(q@v)
        pairs.append([g0-HALF*tr**2,F(1,4)*tr**2-g0])
    assert pairs == [[-4,0],[-4,4]]
    output['tangent_metric_and_ricci_on_trace_and_mixed'] = [[str(x) for x in pair] for pair in pairs]
    dest = Path(__file__).with_suffix('.json')
    dest.write_text(json.dumps(output,indent=2)+'\n',encoding='utf-8')
    print('Exact checks completed; output:',dest)
