"""Complete finite Casimir part of the conditional complex-Q determinant."""
from pathlib import Path
import hashlib,itertools,json
import sympy as sp
import mpmath as mp
HERE=Path(__file__).resolve().parent
mp.mp.dps=35

def shell_counts(N):
    counts={}
    for j in itertools.product(range(-N,N+1),repeat=3):
        n=sum(x*x for x in j);counts[n]=counts.get(n,0)+1
    return counts

# Bessel kernels I_nu = integral s^(-nu-1) exp(-mu²s-d²/s) ds.
def Ihalf(mu,d):
    return mp.sqrt(mp.pi)*mp.exp(-2*mu*d)*(mu**2/d**3+mp.mpf('1.5')*mu/d**4+mp.mpf('.75')/d**5)
def Iendpoint(mu,d):return 2*mu**2/d**2*mp.besselk(2,2*mu*d)
def Iendpoint_d(mu,d):return -4*mu**3/d**2*mp.besselk(3,2*mu*d)
def Iendpoint_mu(mu,d):return -4*mu**2/d*mp.besselk(1,2*mu*d)

muS,dS=sp.symbols('mu d',positive=True)
iph=sp.sqrt(sp.pi)*sp.exp(-2*muS*dS)*(muS**2/dS**3+sp.Rational(3,2)*muS/dS**4+sp.Rational(3,4)/dS**5)
iph_d=sp.lambdify((muS,dS),sp.diff(iph,dS),'mpmath')
iph_mu=sp.lambdify((muS,dS),sp.diff(iph,muS),'mpmath')

def evaluate(N,b=mp.mpf(1),period=2*mp.pi):
    ell=b**mp.mpf('1.5');mu=2/mp.sqrt(b)
    bp=-ell/(32*mp.pi**mp.mpf('2.5'));ep=-1/(32*mp.pi**2)
    values={k:mp.mpf(0) for k in ['graph_winding','bulk_graph_zero_base_images','endpoint_base_images','V','db','P_dP']}
    counts=shell_counts(N)
    for kk in range(N+1):
        kmult=1 if kk==0 else 2
        for n,jmult in counts.items():
            if kk==0 and n==0:continue
            d=mp.sqrt(ell**2*kk**2+period**2*n/4)
            coeff=bp*kmult*jmult
            iv=Ihalf(mu,d);dd=iph_d(mu,d);dm=iph_mu(mu,d)
            term=coeff*iv
            slot='graph_winding' if kk else 'bulk_graph_zero_base_images'
            values[slot]+=term;values['V']+=term
            values['db']+=coeff*(mp.mpf('1.5')*iv/b-mu*dm/(2*b)+dd*3*ell**2*kk**2/(2*b*d))
            values['P_dP']+=coeff*dd*period**2*n/(4*d)
    for n,jmult in counts.items():
        if n==0:continue
        d=period*mp.sqrt(n)/2;iv=Iendpoint(mu,d);coeff=ep*jmult
        term=coeff*iv;values['endpoint_base_images']+=term;values['V']+=term
        values['db']+=coeff*Iendpoint_mu(mu,d)*(-mu/(2*b))
        values['P_dP']+=coeff*Iendpoint_d(mu,d)*d
    values['P_i_dPi']=values['P_dP']/3
    values['pressure_each_before_energy_matching']=-values['V']-values['P_i_dPi']
    values['pressure_each_after_energy_only_matching']=-values['P_i_dPi']
    dm=min(ell,period/2)
    cb=mp.mpf('2.5')*ell/mp.pi**2*(mu**2/dm**3+mp.mpf('1.5')*mu/dm**4+mp.mpf('.75')/dm**5)
    tb=cb*mp.exp(-2*mu*dm*(N+1))/(1-mp.exp(-2*mu*dm))
    de=period/2
    ce=26*mu**2/(16*mp.pi**2*de**2)*mp.sqrt(mp.pi/(mu*de))*mp.exp(1/(mu*de))
    te=ce*mp.exp(-2*mu*de*(N+1))/(1-mp.exp(-2*mu*de))
    return values,{'bulk_image_tail':tb,'endpoint_image_tail':te,'energy_total_tail':tb+te}

def main():
    checks={}
    def check(n,v):checks[n]=bool(v);assert v,n
    z=sp.symbols('z',positive=True)
    # Derivative identities follow from d[z^nu K_nu(z)]/dz=-z^nu K_(nu-1)(z).
    endpoint=2*muS**2/dS**2*sp.besselk(2,2*muS*dS)
    for point in [(2,1),(mp.mpf('1.3'),mp.mpf('2.1'))]:
        u,d=point
        check('endpoint_mu_derivative_'+str(u),abs(mp.diff(lambda x:Iendpoint(x,d),u)-Iendpoint_mu(u,d))<mp.mpf('1e-30'))
        check('endpoint_d_derivative_'+str(u),abs(mp.diff(lambda x:Iendpoint(u,x),d)-Iendpoint_d(u,d))<mp.mpf('1e-30'))
    q=mp.quad(lambda s:s**(-3)*mp.exp(-4*s-1/s),[0,mp.mpf('.2'),1,mp.inf])
    check('endpoint_proper_time_integral',abs(q-Iendpoint(2,1))<mp.mpf('1e-30'))
    vals8,tail8=evaluate(8);vals10,tail10=evaluate(10)
    check('nested_full_energy_within_analytic_tail',abs(vals8['V']-vals10['V'])<tail8['energy_total_tail'])
    prior=json.loads((HERE/'PHOTON_VACUUM_MATCHING_2026-09-08_RESULT.json').read_text())
    check('old_graph_winding_recovered',abs(vals10['graph_winding']-mp.mpf(prior['finite_torus']['L4_partial_V']))<mp.mpf('1e-30'))
    check('all_finite_energy_components_negative',all(vals10[k]<0 for k in ['graph_winding','bulk_graph_zero_base_images','endpoint_base_images']))
    check('period_derivative_strictly_positive',vals10['P_i_dPi']>0)
    check('uncancelled_pressure_after_energy_matching',vals10['pressure_each_after_energy_only_matching']<0)
    check('full_Q_radion_tadpole_nonzero',vals10['db']!=0)
    # Shell bounds used in the continuum note.
    n=sp.symbols('n',integer=True,positive=True)
    check('four_dimensional_shell_count',sp.expand((2*n+1)**4-(2*n-1)**4)==64*n**3+16*n)
    check('three_dimensional_shell_count',sp.expand((2*n+1)**3-(2*n-1)**3)==24*n**2+2)
    out={'status':'PASS','scope':'Complete nonlocal Casimir part of conditional complex-Q factor, local bulk/endpoint vacuum counterterms subtracted; not full coupled determinant.',
         'inputs':{'mL0':2,'b':1,'P_i_over_L0':'2*pi','units':'L0=1','physical_parameters_fixed':True,'new_empirical_fit':False},
         'checks':checks,'count':len(checks),
         'cube_N10':{k:str(v) for k,v in vals10.items()},'analytic_energy_tails_N10':{k:str(v) for k,v in tail10.items()},
         'nested_N8_N10_derivative_changes':{k:str(abs(vals8[k]-vals10[k])) for k in ['db','P_dP']},
         'arithmetic':'35-digit ordinary mpmath, no directed enclosure; energy tail bounds exclude rounding; derivative convergence diagnostic only',
         'historical_input_sha256':hashlib.sha256((HERE/'PHOTON_VACUUM_MATCHING_2026-09-08_RESULT.json').read_bytes()).hexdigest(),
         'checker_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE/'NEUTRAL_VACUUM_COMPLETION_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
