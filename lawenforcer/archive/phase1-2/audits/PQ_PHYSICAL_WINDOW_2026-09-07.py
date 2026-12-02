"""Physical-input RG/quality analysis. New conditional EFT, not frozen-graph certification."""
from pathlib import Path
import math,json,hashlib
import numpy as np
P=Path(__file__).resolve().parent
PREFIX='PQ_PHYSICAL_WINDOW_2026-09-07'
PI=math.pi; LOOP=16*PI**2
MZ=91.1876; MT=172.5; ALPHAS=.1180; GY_MT=.3583
CHI4=.0756; CHI=CHI4**4; CHI_MIN=.070**4; EPS=1e-10
SOURCES={
 'alpha_s':'https://pdg.lbl.gov/2025/reviews/rpp2025-rev-qcd.pdf',
 'SM_matching':'https://arxiv.org/pdf/1307.3536',
 'susceptibility':'https://arxiv.org/pdf/1606.07494',
 'axion_couplings':'https://arxiv.org/pdf/1511.02867',
 'general_RGE':'https://arxiv.org/abs/hep-ph/0211440'}
SOURCES.update({'5D_CS_axion':'https://arxiv.org/abs/hep-ph/0308024',
 '5D_UV_caveat':'https://arxiv.org/abs/2606.02728',
 'KK_gauge_running':'https://arxiv.org/abs/hep-ph/0202136'})

def run_qcd(g2,lo,hi,nf,steps=3000):
    b0=11-2*nf/3; b1=102-38*nf/3
    h=math.log(hi/lo)/steps; u=1/g2
    def fun(x):return b0/(8*PI**2)+b1/(128*PI**4*x)
    for _ in range(steps):
        k1=fun(u);k2=fun(u+h*k1/2);k3=fun(u+h*k2/2);k4=fun(u+h*k3)
        u+=h*(k1+2*k2+2*k3+k4)/6
        if u<=0:raise ValueError('nonperturbative QCD path')
    return 1/u

def gs_sm(mu,alpha=ALPHAS):
    x=run_qcd(4*PI*alpha,MZ,MT,5)
    return run_qcd(x,MT,mu,6)

def original_obstruction():
    rows=[]
    for N in range(6,21,2):
        worst=None
        for f in (1e9,1e12):
            # deliberately optimistic inverse bound: low alpha_s, +.15 residual
            upper=1/(4*PI*(ALPHAS-3*.0009))+(23/3)*math.log(MT/MZ)/(8*PI**2)+7*math.log(f/MT)/(8*PI**2)+.15
            quality=(math.log((1/3)*f**4/(3*EPS*.085**4))-(N-1)*math.log(2)/2)/(N-3)
            # Discard mirror entirely and delay all ordinary triplets to f.
            landau=8*PI**2*upper/(2*N-7)
            row={'N':N,'f_GeV':f,'optimistic_required_L':quality,'optimistic_Landau_L':landau,'gap':quality-landau}
            if worst is None or row['gap']<worst['gap']:worst=row
        rows.append(worst)
    return rows

def original_loop_obstruction():
    rows=[]
    for N in range(6,101,2):
        worst=None
        for f in (1e9,1e12):
            upper=1/(4*PI*(ALPHAS-3*.0009))+(23/3)*math.log(MT/MZ)/(8*PI**2)+7*math.log(f/MT)/(8*PI**2)+.15
            quality=(math.log((1/3)*f**4/(3*EPS*.085**4))-(N-1)*math.log(2)/2)/(N-3)
            inverse_cap=3*N/(LOOP*.25) # discard mirror again
            allowed=8*PI**2*(upper-inverse_cap)/(2*N-7)
            row={'N':N,'f_GeV':f,'required_L':quality,'controlled_L_upper':allowed,'gap':quality-allowed}
            if worst is None or row['gap']<worst['gap']:worst=row
        rows.append(worst)
    assert all(r['gap']>0 for r in rows)
    return rows

def candidate(N=14,K=20,fa=3e9,cutoff=4e16,y=.5,completion_ratio=1.,alpha=ALPHAS,beta_enlargement=1.):
    f=3*math.sqrt(N*N+1)*fa; F=f; MG=f*completion_ratio;mD=y*f/math.sqrt(2)
    gsD=gs_sm(mD,alpha);gsG=run_qcd(gsD,mD,MG,6+3*(N+1))
    # Equal inverse split, both parent groups genuinely coupled.
    gK2=g32=2*gsG
    uY=1/GY_MT**2-(41/6)*math.log(mD/MT)/(8*PI**2)
    uY-=(41/6+8*(N+1)/3)*math.log(MG/mD)/(8*PI**2)
    B=np.zeros((4,4));C,Y,V,X=range(4)
    B[C,C]=4*(N+1)*(3*K+K*K)/3+K*K/3
    B[Y,Y]=41/6+K/9
    B[C,Y]=B[Y,C]=K/3
    B[C,V]=B[V,C]=8*K*(N+1)/3
    B[V,V]=8*K*(N+1)
    B[X,X]=8*K*N*(N+1)+4*(1+N*N)/3
    e=np.array([-1/K,1.,0.,0.]);be=float(e@B@e)
    suY=2*(1/3-1/K)/gK2
    ell=math.log(cutoff/MG)/(8*PI**2)
    # UV matrix with tiny V and X couplings; C/Y block proportional to beta.
    # Solve exact measured low-Y Schur matching, including V kinetic mixing.
    uv=np.zeros((4,4));uv[V,V]=1e10;uv[X,X]=1e8
    kvv=uv[V,V]+ell*B[V,V]
    kyv=ell*float(e@B[:,V])
    correction=kyv*kyv/kvv
    t=(uY+correction-suY)/be-ell
    uv[:2,:2]=t*B[:2,:2]
    lower=uv+ell*B
    assert abs(float(e@lower@e)+suY-kyv*kyv/kvv-uY)<1e-12
    # All-scale matrix proof: K(mu)=K(M)+B log(M/mu)/(8pi²), B>=0.
    # Stress test a uniformly enlarged beta with the same matched lower matrix.
    stressed=lower-beta_enlargement*ell*B
    eig=np.linalg.eigvalsh(stressed)
    if min(eig)>0:
        inv=np.linalg.inv(stressed)
        root=np.linalg.cholesky(inv)
        loops=np.linalg.eigvalsh(root.T@B@root)/LOOP
        max_loop=float(max(loops))
    else:max_loop=None
    b0K=11*K/3-2*(N+1)-K/6
    b03=7-K/6
    cf=(K*K-1)/(2*K);nf=3*(N+1);ns=K
    b1K=34*K*K/3-(20*K/3+4*cf)*nf/2-(4*cf+2*K/3)*ns/2
    b13=26-(4*(4/3)+2)*K/2
    AK=1/gK2+b0K*math.log(cutoff/MG)/(8*PI**2)
    A3=1/g32+b03*math.log(cutoff/MG)/(8*PI**2)
    amplitude=math.exp(4*math.log(f)-(N-1)*math.log(2)/2-(N-3)*math.log(cutoff/f))
    quality=amplitude/(3*CHI_MIN)
    return {'N':N,'K':K,'physical_fa_GeV':fa,'f_and_F_GeV':f,'cutoff_GeV':cutoff,
      'completion_matching_scale_GeV':MG,'Yukawa':y,'heavy_Dirac_mass_GeV':mD,
      'g_s_squared_at_D_threshold':gsD,'g_s_squared_at_completion':gsG,
      'g_UK_SU_squared_at_completion':gK2,'g_SM_SU3_squared_at_completion':g32,
      'hypercharge_inverse_squared_at_completion':uY,'hypercharge_SU_K_contribution':suY,
      'Abelian_basis':['central_UK_charge_fundamental_1','SM_hypercharge','V','X'],
      'B_Abelian':B.tolist(),'K_at_cutoff':uv.tolist(),'K_at_completion':lower.tolist(),
      'Abelian_log_window':ell*8*PI**2,'beta_CY_proportional_UV_coefficient':t,
      'beta_enlargement_stress':beta_enlargement,'stressed_K_eigenvalues':eig.tolist(),
      'stressed_max_Abelian_multiplicity_loop':max_loop,
      'kinetic_status':'POSITIVE' if min(eig)>0 else 'FAIL_NOT_POSITIVE',
      'ordinary_scalar_Yukawa_trace_loop':6*K*N*y*y/LOOP,
      'SU_K_b0':b0K,'SM_SU3_b0':b03,'SU_K_b1_gauge_only':b1K,'SM_SU3_b1_gauge_only':b13,
      'SU_K_two_loop_ratio_at_matching':abs(b1K/b0K)*gK2/LOOP,
      'SM_SU3_two_loop_ratio_at_matching':abs(b13/b03)*g32/LOOP,
      'SU_K_Cadj_loop_at_matching':K*gK2/LOOP,
      'SU_K_fundamental_multiplicity_loop_at_matching':nf*gK2/LOOP,
      'SU_K_squared_at_cutoff_one_loop':1/AK,'SM_SU3_squared_at_cutoff_one_loop':1/A3,
      'leading_breaking_amplitude_GeV4_abs_c_1':amplitude,
      'strong_angle_bound_chi_lower':quality,'quality_margin_to_1e_minus10':EPS/quality,
      'axion_mass_eV':math.sqrt(CHI)/fa*1e9,
      'g_agamma_GeV_inverse_E_over_N_zero':1.92/(137.036*2*PI*fa)}

def wilson_replacement(alpha=ALPHAS,kk_beta_multiplier=1.):
    invL=1e5; L=1/invL; fa=1e11; ftheta=3*fa
    cutoff=200*invL;m=160*invL;eta=.1;gap_stress=.8
    kk=PI*invL;gskk=gs_sm(kk,alpha);g5c2=L*gskk;g5p2=1/(L*ftheta*ftheta)
    nmax=int(cutoff/kk)
    def effective_gs2(E,kk_beta=10.5):
        n=int(E/kk+1e-12)
        logs=sum(math.log(E/(j*kk)) for j in range(1,n+1))
        return 1/(1/gskk+7*math.log(E/kk)/(8*PI**2)+kk_beta_multiplier*kk_beta*logs/(8*PI**2))
    endpoints=[j*kk for j in range(1,nmax+1)]+[cutoff]
    # On each fixed-n interval u=a+b logE, E/u has no interior maximum.
    improved=max(3*effective_gs2(E)*E*L/(24*PI**3) for E in endpoints)
    tower=max(3*effective_gs2(E)*(int(E/kk+1e-12)+1)/LOOP for E in endpoints)
    conservative=3*g5c2*cutoff/(24*PI**3)
    J=eta*cutoff**2.5
    amplitude=2*J*J/(m*math.sinh(m*L))
    stress_amp=2*J*J/(m*gap_stress*math.sinh(m*gap_stress*L))
    # Declared bound on the total derivative of all unmatched UV harmonics.
    uv_weighted=1e6*cutoff**4*math.exp(-gap_stress*m*L)
    bound=(stress_amp+uv_weighted)/(3*CHI_MIN)
    # Equal absolute endpoint sources: the maximum of the sum of their
    # positive Neumann kernels is coth(m L/2), including both endpoints.
    profile=eta*cutoff/m/math.tanh(m*L/2)
    kinetic_relative_upper=4*J*J/(m**5*L**2*ftheta**2)
    local_vector_mass2_bound=2*g5p2*profile**2*cutoff**3
    short_time_log10=(math.log(8*J*J/(math.sqrt(PI)*cutoff))-(cutoff*L)**2/4)/math.log(10)
    source_threshold=2*J*J/m/math.tanh(m*L)
    cs_vertex=3*math.sqrt(g5p2)*g5c2*cutoff**1.5/(8*PI**2)
    Mp=2.435e18;M5=(Mp*Mp/L)**(1/3)
    species=3*13*(nmax+1)+2*(nmax+1)+100 # conservative gauge/scalar/SM count
    gravloop=species*cutoff**2/(LOOP*Mp*Mp)
    gykk=1/(1/GY_MT**2-(41/6)*math.log(kk/MT)/(8*PI**2))
    gyuv=1/(1/gykk-(41/6)*math.log(cutoff/kk)/(8*PI**2))
    assert conservative<1 and improved<.2 and tower<.2
    assert profile<.13 and cs_vertex<1e-3 and gravloop<1e-15
    assert bound<1e-15 # at least 10^5 margin after the declared stress/UV bound
    return {'status':'CONDITIONAL_5D_LOCAL_EFT_WINDOW_NOT_FROZEN_GRAPH_OR_QG_COMPLETION',
      'inverse_interval_length_GeV':invL,'length_GeV_inverse':L,'physical_fa_GeV':fa,
      'ftheta_GeV':ftheta,'cutoff_GeV':cutoff,'charged_scalar_mass_GeV':m,
      'mass_times_length':m*L,'cutoff_times_length':cutoff*L,'source_eta':eta,
      'source_J_GeV_5_over_2':J,'charged_scalar_profile_over_cutoff_3_over_2_bound':profile,
      'first_gauge_KK_mass_GeV':kk,'g_s_squared_at_first_KK':gskk,'g_s_squared_at_cutoff_KK_one_loop':effective_gs2(cutoff),
      'alpha_s_MZ_used':alpha,'KK_beta_multiplier_used':kk_beta_multiplier,
      'gY_squared_first_KK':gykk,'gY_squared_cutoff_no_charged_bulk_matter':gyuv,
      'g5_colour_squared_GeV_inverse':g5c2,'g5_PQ_squared_GeV_inverse':g5p2,
      'conservative_colour_NDA_with_IR_coupling':conservative,
      'KK_RG_improved_colour_NDA_all_scale_max':improved,
      'KK_4D_multiplicity_loop_all_scale_max':tower,
      'PQ_NDA_parameter':g5p2*cutoff/(24*PI**3),'mixed_CS_vertex_estimate':cs_vertex,
      'KK_levels_below_cutoff':nmax,'standalone_5D_Planck_mass_GeV':M5,
      'gravity_species_loop_count':species,'gravity_species_loop_parameter':gravloop,
      'exact_Gaussian_boundary_breaking_amplitude_GeV4':amplitude,
      'local_proper_time_cutoff_omitted_amplitude_log10_upper':short_time_log10,
      'source_profile_axion_kinetic_relative_upper':kinetic_relative_upper,
      'source_profile_local_vector_mass_squared_upper_GeV2':local_vector_mass2_bound,
      'vector_profile_mass_squared_over_first_KK_squared':local_vector_mass2_bound/kk**2,
      'negative_source_threshold_magnitude_GeV4':source_threshold,
      'radion_fractional_shift_estimate_mradion_1e4':source_threshold/(1e8*Mp*Mp),
      'unit_Higgs_portal_mass_squared_shift_GeV2':profile**2*cutoff**2,
      'twenty_percent_gap_reduction_amplitude_GeV4':stress_amp,
      'UV_hypothesis':'sum_n |n A_n| <=10^6 cutoff^4 exp(-128), for unmatched end-spanning harmonics; smooth QCD character kept separately',
      'UV_weighted_derivative_bound_GeV4':uv_weighted,
      'total_stressed_strong_angle_bound':bound,'quality_margin_to_1e_minus10':EPS/bound,
      'axion_mass_eV':math.sqrt(CHI)/fa*1e9,
      'g_agamma_E_over_N_zero_GeV_inverse':1.92/(137.036*2*PI*fa),
      'cosmology_inputs':{'PQ_before_inflation':True,'H_inflation_GeV':1e-10,
          'reheat_GeV':100,'maximum_temperature_GeV':2000,'inflaton_mass_GeV':1e4,
          'initial_misalignment_angle':.1,'nonadiabatic_preheating_to_new_sector':'absent by supplied coupling/initial-state assumptions'},
      'minimum_KK_over_Tmax':kk/2000,'massive_scalar_over_Tmax':m/2000,
      'radion':'positive stabilized mass is additional input; e.g 1e4 GeV',
      'not_proved':['weighted UV nonlocal bound from quantum gravity','full scalar/gauge two-loop threshold matching',
                    'embedding into frozen metric-bundle graph','inflation potential/CMB fit','all cosmological and experimental constraints']}

def main():
    original=original_obstruction()
    assert all(r['gap']>0 for r in original)
    loop_obstruction=original_loop_obstruction()
    point=candidate()
    stress=candidate(beta_enlargement=1.10)
    wilson=wilson_replacement()
    wilson_stress=wilson_replacement(alpha=ALPHAS+3*.0009,kk_beta_multiplier=.8)
    print(json.dumps({'original':original,'point':point,'stress_loop':stress['stressed_max_Abelian_multiplicity_loop'],
                      'stress_eigenvalues':stress['stressed_K_eigenvalues']},indent=2))
    result={'status':'ORIGINAL_CLASS_EXCLUDED_PRODUCT_REPAIR_FAILED_CONDITIONAL_WILSON_WINDOW',
            'unconditional_physical_window':'NOT_ESTABLISHED; explicit UV transfer/matching and cosmology hypotheses remain',
            'sources':SOURCES,'original':original,'original_multiplicity_control':loop_obstruction,
            'point':point,'stress':stress,'wilson_replacement':wilson,'wilson_running_stress':wilson_stress}
    # Actual numerical integrator convergence, distinct from all-scale analytic
    # endpoint reductions and the exact Gaussian Green identity.
    a=run_qcd(4*PI*ALPHAS,MZ,MT,5,steps=1500)
    b=run_qcd(4*PI*ALPHAS,MZ,MT,5,steps=6000)
    assert abs(a-b)<1e-11
    result['RK4_steps_1500_vs_6000_difference']=abs(a-b)
    result['provenance']={name:hashlib.sha256((P/name).read_bytes()).hexdigest() for name in
       [PREFIX+'.md',PREFIX+'_REGISTRATION.md',Path(__file__).name,
        'PQ_QUALITY_FLAVOUR_SELECTION_2026-09-07.md']}
    print(json.dumps({'wilson_replacement':wilson},indent=2))
    (P/(PREFIX+'_RESULT.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
