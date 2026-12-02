import json, platform, hashlib
from pathlib import Path
import sympy as sp
import mpmath as mp
mp.mp.dps=45
out={"scope":"finite form-Galerkin necessary tests for UV-volume-clock candidate; not UV completion", "runtime":{"python":platform.python_version(),"sympy":sp.__version__,"mpmath":mp.__version__}}
M,V,N,pv,pf,dv,df,om,f=sp.symbols('M V N p_v p_f dot_v dot_f omega f',positive=True,real=True)
Lag=-M**2*V*dv**2/(3*N)+V*df**2/(2*N)-N*V*om**2*f**2/2
vel={dv:-3*N*pv/(2*M**2*V),df:N*pf/V}
C=-3*pv**2/(4*M**2*V)+pf**2/(2*V)+V*om**2*f**2/2
Theta=2*M**2*(pf**2+V**2*om**2*f**2)/3
checks={"ADM_Legendre":sp.simplify((pv*dv+pf*df-Lag).subs(vel)-N*C)==0,"densitized_constraint":sp.simplify(4*M**2*V*C/3+pv**2-Theta)==0,"clock_bracket":sp.simplify(sp.diff(C,pv)+3*pv/(2*M**2*V))==0,"flat_clock_zero":sp.diff(C,pv).subs(pv,0)==0}
# Formal scalar commuting example already disproves instantaneous square-root factorization.
u=sp.symbols('u',real=True)
h=sp.Function('h')(u); psi=sp.Function('psi')(u)
res=sp.diff(-sp.I*h*psi,u).subs(sp.diff(psi,u),-sp.I*h*psi)+h*h*psi
checks['square_root_WDW_residual']=sp.simplify(res+sp.I*sp.diff(h,u)*psi)==0
checks['oscillator_ground_energy_changes']=sp.diff(sp.sqrt(2*M*M*V*om/3),V)!=0
# Full graph profile is retained in the beta direction; only homogeneous Neumann z is truncated.
LL=mp.mpf(1); MM=mp.mpf(1); mass=mp.mpf(2); A=mp.mpf(3)/2; t=mp.mpf(9)/25; J0=J1=mp.mpf(1); a=mass*mass
R=lambda s: LL/mp.sqrt(a-s)*((J0*J0+J1*J1)*mp.coth(LL*mp.sqrt(a-s))+2*J0*J1*mp.csch(LL*mp.sqrt(a-s)))
R0=R(0); R1=mp.diff(R,0,1); R2=mp.diff(R,0,2); R3=mp.diff(R,0,3)
w_norm2=2/LL**2*(R1-2*a*R2+mp.mpf(2)/3*a*a*R3)
E=2/LL**2*(R0-4*a*R1+2*a*a*R2)
def data(n):
    nu=mass**2+(n*mp.pi/LL)**2
    j=(J0+J1) if n==0 else mp.sqrt(2)*(J0+(-1)**n*J1)
    return nu,mp.sqrt(2)/LL*j*(nu-2*a)/nu**2
def S(P):
    W=2/LL**2*((1+2*a/P)**2*R(-P)+(-4*a/P-4*a*a/P**2)*R0+4*a*a/P*R1)
    return P+t+LL/A*(E-W)
light=mp.findroot(lambda s:S(-s),(.1,.3))
# Residue from the derivative with respect to P of S at -light.
Z=1/mp.diff(S,-light)
profile=lambda b,r:mp.sqrt(2)/mass*(J0*mp.cosh(mass*LL*b*(1-r))+J1*mp.cosh(mass*LL*b*r))/mp.sinh(mass*LL*b)
w=lambda r:mp.diff(lambda b:profile(b,r),1)
checks['full_profile_norm']=abs(mp.quad(lambda r:w(r)**2,[0,1])-w_norm2)<mp.mpf('1e-38')
checks['source_row_left']=abs(mp.diff(w,0)+mp.sqrt(2)*LL*J0)<mp.mpf('1e-38')
checks['source_row_right']=abs(mp.diff(w,1)-mp.sqrt(2)*LL*J1)<mp.mpf('1e-38')
rows=[]
for cutoff in (0,4,12,32):
    d=cutoff+2; massmat=mp.eye(d); stiff=mp.zeros(d)
    massmat[0,0]=A+LL*w_norm2; stiff[0,0]=A*t
    for n in range(cutoff+1):
        nu,wn=data(n); massmat[n+1,n+1]=LL; massmat[0,n+1]=massmat[n+1,0]=LL*wn; stiff[n+1,n+1]=LL*nu
    ch=mp.cholesky(massmat); inv=ch**-1
    vals,vecs=mp.eigsy(inv*stiff*inv.T)
    physical=inv.T*vecs
    z0=A*physical[0,0]**2
    response=A*((massmat+stiff)**-1)[0,0]
    residual=max(abs((physical.T*massmat*physical-mp.eye(d))[i,j]) for i in range(d) for j in range(d))
    rows.append({'z_cutoff':cutoff,'positive_eigenvalues':all(vals[i]>0 for i in range(d)),'light_s':mp.nstr(vals[0],18),'light_Z':mp.nstr(z0,18),'light_s_error':mp.nstr(vals[0]-light,8),'response_P1':mp.nstr(response,18),'response_error':mp.nstr(response-1/S(1),8),'mass_orthogonality_error':mp.nstr(residual,5),'weight_sum':mp.nstr(sum(A*physical[0,i]**2 for i in range(d)),18)})
checks['all_finite_spectra_positive']=all(r['positive_eigenvalues'] for r in rows)
checks['Ritz_light_decreases']=all(mp.mpf(rows[i]['light_s'])>mp.mpf(rows[i+1]['light_s']) for i in range(len(rows)-1))
checks['light_recovery_32']=abs(mp.mpf(rows[-1]['light_s'])-light)<mp.mpf('1e-10')
# Matrix derivative in the fixed oscillator basis at V=1 for one light physical graph mode.
# theta eigenvalues=(2M^2/3)*omega*(2n+1); x^2 matrix elements exact in oscillator basis.
omega=mp.sqrt(light); c=mp.mpf(2)/3
lambdas=[c*omega*(2*n+1) for n in range(3)]
theta00prime=c*omega
theta02prime=c*omega*mp.sqrt(2)
hp00=theta00prime/(2*mp.sqrt(lambdas[0]))
hp02=theta02prime/(mp.sqrt(lambdas[0])+mp.sqrt(lambdas[2]))
# Normal ordering subtracts c*V*omega*I for this mode; its rotating vacuum yields nonzero off-diagonal derivative.
hpn02=theta02prime/mp.sqrt(4*c*omega)
out['checks']=checks
out['graph_benchmark']={'parameters':'L=M=J0=J1=1,m=2,t=9/25; V*=1 in L0^3 units for illustrative homogeneous gravity','w_norm_squared':mp.nstr(w_norm2,18),'full_light_s':mp.nstr(light,18),'full_light_Z':mp.nstr(Z,18),'full_response_P1':mp.nstr(1/S(1),18),'finite_forms':rows}
out['WDW_failure']={'raw_Hprime_00':mp.nstr(hp00,18),'raw_Hprime_02':mp.nstr(hp02,18),'normal_ordered_Hprime_02':mp.nstr(hpn02,18),'physical_light_omega':mp.nstr(omega,18),'classical_FP_at_reference':0,'fixed_gravity_positive_energy_constraint':'H_m=0 implies all classical oscillator amplitudes and momenta vanish','negative_control_massless_free':'Theta independent of volume if omega=0, so square-root derivative defect vanishes; flat clock still degenerates at all momenta zero'}
out['all_checks_pass']=all(checks.values())
assert out['all_checks_pass'],out
out['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
path=Path(__file__).with_name('UV_DEFINITION_NEXT_2026-09-08_RESULT.json')
path.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2))
