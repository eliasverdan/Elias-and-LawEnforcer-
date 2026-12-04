import numpy as np, itertools as it
rng=np.random.default_rng(0); eps=np.array([[0,1],[-1,0]])
pairs=list(it.combinations(range(4),2))
def B(i,j):  # bracket matrix on 8 odd generators D_(k a): eps_ab*(delta_ki delta_lj - delta_kj delta_li)
  M=np.zeros((8,8))
  for k,l in [(i,j),(j,i)]:
    s=1 if (k,l)==(i,j) else -1
    for a in range(2):
      for b in range(2): M[2*k+a,2*l+b]+=s*eps[a,b]
  return M
print("n quadrics:",len(pairs)," all bracket matrices symmetric:",all(np.allclose(B(*p),B(*p).T) for p in pairs))
z=rng.normal(size=8); print("bosonic z: Q^2 coeffs q=z^T B z nonzero generic:",np.round([z@B(*p)@z for p in pairs],3))
u=rng.normal(size=4);v=rng.normal(size=2); zd=np.kron(u,v)
print("decomposable z (cone): q =",np.round([zd@B(*p)@zd for p in pairs],12))
# Jacobian rank at cone point -> codim
J=np.array([2*B(*p)@zd for p in pairs]); print("Jacobian rank on cone (codim):",np.linalg.matrix_rank(J),"-> cone dim",8-np.linalg.matrix_rank(J))
print("Grassmann z: sum z^A z^B B_AB with antisym zz and sym B vanishes identically -> no quadrics, no selection")
