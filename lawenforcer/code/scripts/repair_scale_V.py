"""Restricted flavour-family versus gauge-hierarchy tradeoff; no full RG fit."""
from repair_model_V import *
from scipy.optimize import brentq
F=np.load(O/'benchmark_IV_flavour.npz');B4=json.loads((O/'benchmark_IV_tree.json').read_text(encoding='utf-8'));S5=json.loads((O/'repair_V_scalar.json').read_text(encoding='utf-8'))
f=I['vEW']/np.sqrt(2);u=f/np.sqrt(1+I['ratio']**2);v=I['ratio']*u;den=u*u-v*v
lim=np.sqrt(4*np.pi);MN0=max(B4['heavy_neutrino_masses_GeV']);ref=I['mh']**2/2
Mu,Md,Me=F['Mu'],F['Md'],F['Me'];Yq1=(u*Mu-v*Md)/den;Yq2=(u*Md-v*Mu)/den

def coeff(k,eps):
 MD=k*Mu;Yl1=(u*MD-v*Me)/den;Yl2=(u*Me-v*MD)/den
 Y1=(3*Yq1+Yl1)/4;Y2=(3*Yq2+Yl2)/4;Z1=(Yl1-Yq1)/eps;Z2=(Yl2-Yq2)/eps
 matrices=dict(Y1=Y1,Y2=Y2,Z1=Z1,Z2=Z2)
 return {a:float(np.linalg.norm(b,2)) for a,b in matrices.items()},matrices

threshold=S5['four_heavy_bidoublet_masses_GeV'][0]
g0=np.array([I['gY'],I['g2'],I['g3']]);bSM=np.array([41/6,-19/6,-7]);b2H=np.array([7,-3,-7])
def gauge(w):
 inv=1/g0**2-(bSM*np.log(threshold/I['mu0'])+b2H*np.log(w/threshold))/(8*np.pi**2)
 assert np.min(inv)>0
 gY,gL,g4=1/np.sqrt(inv);invR=1/gY**2-2/(3*g4**2);assert invR>0;gR=1/np.sqrt(invR)
 D=3*g4*g4+2*gR*gR
 correction=3*gR**4*w*w/(32*np.pi**2)*(np.log(gR*gR)+np.log(D)-2/3)
 slope=-3*gR**4*w*w/(8*np.pi**2)
 return {'w_GeV':w,'gY':gY,'gL':gL,'g4':g4,'gR':gR,'delta_mass2_GeV2':correction,'log_scale_slope_GeV2':slope,'threshold_ratio':abs(correction)/ref,'slope_ratio':abs(slope)/ref}
def diag(w):
 d=gauge(w);return max(d['threshold_ratio'],d['slope_ratio'])
wlo=3*S5['M_input_GeV'];wcap=brentq(lambda logw:diag(np.exp(logw))-10,np.log(wlo),np.log(1e6));wcap=np.exp(wcap)
rows=[];matrix_records={}
for eps in [.1,.2,.3]:
 def violation(k):return max(coeff(k,eps)[0].values())-lim
 kmin=0. if violation(0)<=0 else brentq(violation,0,1,xtol=1e-14)
 norms,mats=coeff(kmin,eps);matrix_records[str(eps)]=mats
 MRmax=kmin*kmin*MN0;wmin=max(MRmax/lim,np.sqrt(eps)*MRmax)
 row={'epsilon':eps,'k_infimum':kmin,'Yukawa_Wilson_norms_at_infimum':norms,
      'heaviest_MR_GeV_at_infimum':MRmax,'w_infimum_GeV':wmin,'gauge_only_natural_window_overlap':bool(wmin<=wcap),
      'k0_is_only_limit_not_a_seesaw_point':bool(kmin==0),'cutoff_equality_not_EFT_separation':True}
 if wmin>=wlo:row['gauge_at_flavour_w_infimum']=gauge(wmin)
 rows.append(row)
# Save a deterministic curve, rather than just an optimiser endpoint.
curve=[]
for k in np.linspace(0,1,1001):
 norms,_=coeff(float(k),.1);mn=k*k*MN0;curve.append([float(k),max(norms.values()),max(mn/lim,np.sqrt(.1)*mn)])
np.savez(O/'repair_V_scale_scan.npz',columns=np.array(['k','largest_Yukawa_Wilson_norm_eps01','minimum_w_GeV_eps01']),curve=np.array(curve))
dump('repair_V_scale_boundary_matrices.json',matrix_records)
out={'coupling_norm_limit':lim,'extra_doublet_matching_threshold_GeV':threshold,
 'gauge_naturalness_diagnostic_limit':10,'gauge_only_window_GeV':[wlo,wcap],
 'gauge_at_window_lower':gauge(wlo),'gauge_at_window_upper':gauge(wcap),'epsilon_probes':rows,
 'main_eps01_simultaneous_screen_pass':rows[0]['gauge_only_natural_window_overlap'],
 'gauge_at_original_w_with_step_thresholds':gauge(I['w']),
 'scope':'Mnu_D=k Mu with fixed light-neutrino matrix at one scale; no flavour RG or global seesaw bound'}
dump('repair_V_scale.json',out);print(json.dumps(out,default=encode,indent=2));print('MAIN_EPS01_HIERARCHY_REPAIR','PASS' if out['main_eps01_simultaneous_screen_pass'] else 'FAIL');print('SCALE_TEST_V_COMPLETED')
