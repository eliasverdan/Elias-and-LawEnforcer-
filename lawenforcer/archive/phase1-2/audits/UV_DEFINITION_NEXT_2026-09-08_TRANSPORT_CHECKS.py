"""Finite occupation projection of two-component WDW transport; state test, not UV limit."""
import json,hashlib
from pathlib import Path
import mpmath as mp
mp.mp.dps=35
base=Path(__file__).parent
prior=json.loads((base/'UV_DEFINITION_NEXT_2026-09-08_RESULT.json').read_text(encoding='utf-8'))
omega=mp.mpf(prior['WDW_failure']['physical_light_omega']); c=mp.mpf(2)/3
d=4
H0=mp.diag([mp.sqrt(c*omega*(2*n+1)) for n in range(d)])
def theta(tau):
    v2=mp.exp(2*tau); z=mp.zeros(d)
    for n in range(d):
        z[n,n]=c*omega*(1+v2)*(2*n+1)/2
        if n+2<d:z[n,n+2]=z[n+2,n]=c*omega*(v2-1)*mp.sqrt((n+1)*(n+2))/2
    return z
def maxabs(z):return max(abs(z[i,j]) for i in range(z.rows) for j in range(z.cols))
def run(steps):
    h=mp.mpf('0.4')/steps
    Y=mp.matrix(2*d,d)
    for i in range(d):Y[i,i]=1;Y[i+d,i]=-1j*H0[i,i]
    for k in range(steps):
        T=theta((mp.mpf(k)+mp.mpf('.5'))*h); B=mp.zeros(2*d)
        for i in range(d):
            B[i,i+d]=1
            for j in range(d):B[i+d,j]=-T[i,j]
        Y=(mp.eye(2*d)-h*B/2)**-1*(mp.eye(2*d)+h*B/2)*Y
    U=Y[:d,:]; Up=Y[d:,:]; inv=U**-1
    W=1j*(U.H*Up-Up.H*U)
    G=inv.H*(2*H0)*inv
    H=1j*Up*inv
    vals=mp.eighe(G,eigvals_only=True)
    row={'steps':steps,'KG_matrix_error':mp.nstr(maxabs(W-2*H0),8),'positive_metric_min_eigenvalue':mp.nstr(vals[0],18),'det_U_abs':mp.nstr(abs(mp.det(U)),18),'fixed_L2_generator_nonhermiticity':mp.nstr(maxabs(H-H.H),18),'instantaneous_square_root_equation_defect':mp.nstr(maxabs(H*H-theta(mp.mpf('.4'))),18)}
    return row,U
rows=[];us=[]
for steps in (40,80,160):
    row,U=run(steps); rows.append(row);us.append(U)
e1=maxabs(us[1]-us[0]);e2=maxabs(us[2]-us[1])
checks={'KG_conserved_all':all(mp.mpf(x['KG_matrix_error'])<mp.mpf('1e-30') for x in rows),'transported_metric_positive':all(mp.mpf(x['positive_metric_min_eigenvalue'])>0 for x in rows),'state_projection_invertible':all(mp.mpf(x['det_U_abs'])>0 for x in rows),'not_instantaneous_sqrt':all(mp.mpf(x['instantaneous_square_root_equation_defect'])>mp.mpf('1e-3') for x in rows),'second_order_step_convergence':mp.mpf('3.8')<e1/e2<mp.mpf('4.2')}
out={'scope':'Positive initial-subspace transport, 4 fixed oscillator occupation states of physical light mode; raw zero-point retained; not a physical flat-vacuum or full-tower result','tau_interval':[0,.4],'occupation_dimension':d,'physical_omega':mp.nstr(omega,18),'integrator':'implicit midpoint/Cayley, exact discrete KG conservation, endpoint convergence tested','runs':rows,'U_step_difference_40_80':mp.nstr(e1,18),'U_step_difference_80_160':mp.nstr(e2,18),'convergence_ratio':mp.nstr(e1/e2,18),'checks':checks,'all_checks_pass':all(checks.values()),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
assert out['all_checks_pass']
(base/'UV_DEFINITION_NEXT_2026-09-08_TRANSPORT_RESULT.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2))
