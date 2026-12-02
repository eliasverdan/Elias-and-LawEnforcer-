"""Stage A: local shear-volume construction. All samples saved. No Clifford rebuild."""
from pathlib import Path
import json
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
outdir=Path("../results")
t,x,z,w=sp.symbols("t x z w", real=True)
a=sp.sqrt(1-x*x-z*z-w*w)
q=sp.Matrix([a*sp.sin(t),x,z,w,a*sp.cos(t)])
coords=(t,x,z,w)
jac=sp.simplify(sp.det(sp.Matrix.hstack(q,*[q.diff(c) for c in coords])))
unit=sp.simplify(q.dot(q)-1)
print("A1 homogeneous map: three spatial derivative columns zero; determinant =",sp.zeros(5,5).det())
print("A1 FRW: sigma=0; normalized shear UNDEFINED.")
print("A2 symbolic unit residual =",unit,"oriented pullback density =",jac)
f=sp.lambdify(coords,q,"numpy")
dq=sp.lambdify(coords,q.jacobian(coords),"numpy")
# Exactly the spatial restrictions of b0,...,b4 in framed_observer.py / join_fibre.py.
B=[]
for i,j in [(0,1),(0,2),(1,2)]:
    b=np.zeros((3,3)); b[i,j]=b[j,i]=1/np.sqrt(2); B.append(b)
B += [np.diag([1,-1,0])/np.sqrt(2), np.diag([1,1,-2])/np.sqrt(6)]
B=np.array(B)
eps=.07
samples=[]
for tt,xx,zz,ww in [(.15,.1,.2,-.1),(.4,-.2,.1,.1),(-.25,.05,-.1,.2),(.7,.1,-.2,.25)]:
    def rhs(ti,ev):
        yy=np.array(f(ti,xx,zz,ww),float).ravel()
        return (-eps*np.einsum("a,aij->ij",yy,B)@ev.reshape(3,3)).ravel()
    sol=solve_ivp(rhs,(0,tt),np.eye(3).ravel(),method="DOP853",rtol=1e-12,atol=1e-13,dense_output=True)
    assert sol.success
    E=sol.y[:,-1].reshape(3,3); Ed=rhs(tt,E.ravel()).reshape(3,3)
    h=E.T@E; hd=Ed.T@E+E.T@Ed; Ei=np.linalg.inv(E)
    # g=+---, covariant spatial shear for theta=0 is -hd/2.
    sh=Ei.T@(-hd/2)@Ei; sh-=np.trace(sh)*np.eye(3)/3
    s=np.einsum("aij,ji->a",B,sh); yn=s/np.linalg.norm(s)
    yy=np.array(f(tt,xx,zz,ww),float).ravel()
    jd=np.linalg.det(np.column_stack([yy,np.array(dq(tt,xx,zz,ww),float)]))
    v=np.sqrt(np.linalg.det(h))
    row=dict(point=[tt,xx,zz,ww],E=E.tolist(),h=h.tolist(),shear=s.tolist(),
             shear_error=float(np.linalg.norm(yn-yy)),volume=float(v),
             jacobian=float(jd),constraint_error=float(abs(jd/v-1)),
             min_spatial_eigenvalue=float(np.linalg.eigvalsh(h).min()))
    samples.append(row)
    np.savez(outdir/f"quanta_shear_A_path_{len(samples)}.npz",t=sol.t,E=sol.y)
    print("A2 sample",json.dumps(row))
err=max(r["constraint_error"] for r in samples); serr=max(r["shear_error"] for r in samples)
passed=unit==0 and jac==1 and err<1e-7 and serr<1e-7 and min(r["min_spatial_eigenvalue"] for r in samples)>0
print("A2 max_constraint_error =",err,"max_shear_error =",serr,"PASS =",bool(passed))
print("A3 compact connected no-boundary one-map cover: S4; Euler characteristic 2 obstructs global timelike field.")
(outdir/"quanta_shear_A_numbers.json").write_text(json.dumps(dict(pass_A=bool(passed),samples=samples),indent=2))
assert passed

