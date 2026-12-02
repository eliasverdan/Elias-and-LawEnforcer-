"""Exact algebra and numerical diagnostics for RESEARCH_QUANTUM_2026-09-08.md.
No finite result certifies full EFT, global measure, or UV completion.
"""
from pathlib import Path
import json
import sympy as s
import mpmath as mp
mp.mp.dps=60
v,P,a=s.symbols('v P a', positive=True)
partial=(1+2*a/P)**2/(v+P)+(-4*a/P-4*a*a/P**2)/v+4*a*a/(P*v*v)
assert s.cancel((v-2*a)**2/(v*v*(v+P))-partial)==0
x,t,A,L,u,z=s.symbols('x t A L u z', positive=True)
nu0,nu1=s.symbols('nu0 nu1',positive=True)
mat=s.Matrix([[A*(x+t)+L*(nu0*u*u+nu1*z*z),-L*nu0*u,-L*nu1*z],[-L*nu0*u,L*(x+nu0),0],[-L*nu1*z,0,L*(x+nu1)]])
expected=A*L**2*(x+nu0)*(x+nu1)*(x+t+L*x/A*(nu0*u*u/(x+nu0)+nu1*z*z/(x+nu1)))
assert s.factor(mat.det()-expected)==0
c,d,e,y=s.symbols('c d e y')
series=s.series(s.log(1+(c*y*y-d*y**3+e*y**4)/(1+t*y*y)),y,0,5).removeO()
assert s.expand(series-(c*y*y-d*y**3+(e-c*t-c*c/2)*y**4))==0
L=mp.mpf(1); m=mp.mpf(2); A=mp.mpf('1.5'); t=mp.mpf('.36'); J=mp.mpf(1)
def R(s0):
    k=mp.sqrt(m*m-s0)
    return 2*J*J*L*mp.coth(k*L/2)/k
r0=R(0); r1=mp.diff(R,0,1); r2=mp.diff(R,0,2)
E=2/L**2*(r0-4*m*m*r1+2*m**4*r2)
c=L*E/A; d=4*J*J/A; e=8*m*m/(A*L)*(r0-m*m*r1)
def schur(p):
    P=p*p
    W=2/L**2*((1+2*m*m/P)**2*R(-P)+(-4*m*m/P-4*m**4/P**2)*r0+4*m**4/P*r1)
    return P+t+c-L/A*W
rows=[]
for p in map(mp.mpf,[1,3,10,100,1000]):
    S=schur(p)
    tsum=mp.mpf(0)
    K=3000
    for k in range(K+1):
        n=2*k
        wn=-2*mp.sqrt(2)*J/(m*m*L) if n==0 else 4*L*J*((n*mp.pi)**2-(m*L)**2)/((n*mp.pi)**2+(m*L)**2)**2
        nu=m*m+(n*mp.pi/L)**2
        tsum += wn*wn*nu/(nu+p*p)
    tail=L**2*J**2/(3*mp.pi**4*K**3)
    SN=p*p+t+L*p*p/A*tsum
    assert SN <= S <= SN+L*p*p/A*tail
    rows.append({'p':str(p),'S':str(S),'tower_error':str(S-SN),'proved_tail':str(L*p*p/A*tail),'p5_asymptotic_remainder':str(p**5*(mp.log(S/(p*p+t))-c/p**2+d/p**3-(e-c*t-c*c/2)/p**4))})
# A quantitative analytic enclosure for d_t^2 Delta V on T3 periods 2pi L.
V=(2*mp.pi*L)**3
lo=mp.mpf('.5'); hi=mp.mpf(1)
w0=-2*mp.sqrt(2)*J/(m*m*L)
dmin=L/A*lo**2*w0*w0*m*m/(lo**2+m*m)
lower=(hi-lo)/(2*mp.pi*V)*(1/(hi*hi+t)**2-1/(hi*hi+t+dmin)**2)
N=25
upper_sum=mp.mpf(0)
for i in range(-N,N+1):
    for j in range(-N,N+1):
        for k in range(-N,N+1):
            q=mp.mpf(i*i+j*j+k*k)+t
            upper_sum+=q**(-mp.mpf('1.5'))-(q+c)**(-mp.mpf('1.5'))
tail=mp.mpf('1.5')*c*(mp.mpf(12)/N**2+mp.mpf('.5')/N**4)
upper=(upper_sum+tail)/(8*V)
chi=mp.mpf('.075')**4; eps=mp.mpf('1e-10'); force=3*chi*mp.sin(eps)
result={'scope':'exact identities plus high precision diagnostics; written bounds are analytic; no interval arithmetic claim','exact_checks':3,'benchmark':{'L':1,'m':2,'M':1,'mr':'3/5','J0':1,'J1':1,'torus_periods':'2*pi*L in every spatial direction'},'UV':{'c':str(c),'d':str(d),'e':str(e),'log_coefficient':str(e-c*t-c*c/2)},'resolvent_checks':rows,'compact_loop_second_parameter_derivative':{'analytic_lower_evaluated':str(lower),'analytic_upper_evaluated':str(upper),'upper_sum_shell_N':N,'upper_sum_tail':str(tail/(8*V))},'conditional_PQ':{'chi_GeV4_input':str(chi),'theta_goal_input':str(eps),'max_total_theta_derivative_GeV4':str(force),'single_harmonic_scale_GeV':str(force**mp.mpf('.25'))}}
Path(__file__).with_name('RESEARCH_QUANTUM_2026-09-08_RESULT.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps({k:val for k,val in result.items() if k!='resolvent_checks'},indent=2))
