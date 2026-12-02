"""Frozen stage-F boundary refinement and research figure; reads E results."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'_deps'))
import math,json
import numpy as np
from scipy.optimize import least_squares,brentq
import canonical_higgs_running as C
import canonical_higgs_majorana as M
OUT=Path('../results')
R={'trials':[]}
def save():OUT.joinpath('canonical_higgs_followup.json').write_text(json.dumps(C.clean(R),indent=2,allow_nan=False),encoding='utf-8')
def say(tag,obj):print(tag,json.dumps(C.clean(obj),sort_keys=True),flush=True)
target=125.20**2/(2*C.V*C.V)
def equations(x):
    n,logM=map(float,x)
    r=M.evolve(n,math.exp(logM))
    values=[(r['lower']['lambda_effective']-target)/target,r['matching_lambda_SM']/target]
    R['trials'].append(dict(n=n,logM=logM,residuals=values));return values
fit=least_squares(equations,[1.65,math.log(1e7)],bounds=([.1,math.log(1e3)],[5.,math.log(.8*C.MZ*math.exp(30))]),xtol=1e-11,ftol=1e-11,gtol=1e-11)
boundary=M.evolve(float(fit.x[0]),math.exp(float(fit.x[1])))
boundary['optimizer_success']=bool(fit.success);boundary['residuals']=list(fit.fun)
R['boundary']=boundary;say('F1_BOUNDARY',boundary);save()
R['crossing_neighbors']=[]
for factor in [.5,2.]:
    scale=boundary['scalar_mass_GeV']*factor
    n=brentq(lambda x:M.evolve(x,scale)['lower']['lambda_effective']-target,1.,2.3,xtol=1e-12)
    r=M.evolve(n,scale);R['crossing_neighbors'].append(r);say('F1_NEIGHBOR',r);save()
E=json.loads(OUT.joinpath('canonical_higgs_majorana.json').read_text(encoding='utf-8'))
joint=E['joint_fit'];ms=joint['scalar_mass_GeV']
z=np.array(joint['matching_couplings'][:8]);z[5]=joint['matching_lambda_SM'];z[4]=0;z[6:8]=0
lower=C.integrate(z,ms,C.LOW)
times=np.linspace(math.log(C.LOW),math.log(ms),1000);vals=lower.sol(times)[5]
roots=[math.exp(brentq(lambda t:lower.sol(t)[5],a,b)) for a,b,fa,fb in zip(times[:-1],times[1:],vals[:-1],vals[1:]) if fa*fb<0]
R['F2_quartic_zeroes_GeV']=roots;say('F2_QUARTIC_ZEROES_GeV',roots);save()

lines=['# Canonical Higgs route: numerical tables (2026-09-21)','',
'All masses below are running/tree or leading-QCD proxies in the declared one-loop truncations. No PS evolution or precision pole matching. Source scripts and full logs: `canonical_higgs_running.py` / `canonical_higgs_running_run4_output.txt`, `canonical_higgs_majorana.py` / `canonical_higgs_majorana_output.txt`, `canonical_higgs_followup.py` / `canonical_higgs_followup_output.txt`.','',
'## CC2012 control, no particle decoupling','',
'| log(Lambda/MZ) | Lambda (GeV) | fitted n | Higgs proxy (GeV) | top running proxy at MZ (GeV) | low-scale mass reduction |','|---:|---:|---:|---:|---:|---:|']
cc=json.loads(OUT.joinpath('canonical_higgs_running.json').read_text(encoding='utf-8'))
for r in cc['controls']:lines.append(f"| {r['u']:.0f} | {r['cutoff_GeV']:.6g} | {r['n']:.9f} | {r['higgs_running_tree_proxy_GeV']:.6f} | {r['top_running_proxy_GeV']:.6f} | {r['mass_reduction_factor']:.6f} |")
lines+=['','## Dynamical Majorana coupling and common-scale tree matching','',
'| scalar mass (GeV) | fitted n | Higgs proxy (GeV) | top leading-QCD proxy at 172.6 GeV (GeV) | seesaw proxy (eV) | matched lambda_SM | positive-quartic diagnostics |','|---:|---:|---:|---:|---:|---:|:---|']
for r in E['fits']+[joint]:lines.append(f"| {r['scalar_mass_GeV']:.9g} | {r['n']:.9f} | {r['lower']['higgs_running_tree_proxy_GeV']:.6f} | {r['lower']['top_leading_QCD_pole_proxy_GeV']:.6f} | {r['seesaw_matching_proxy_eV']:.9g} | {r['matching_lambda_SM']:+.9f} | {'pass necessary tests only' if r['necessary_stability_diagnostics_pass'] else 'fail'} |")
lines+=['','The last row fits the selected Higgs and neutrino proxies simultaneously. Its negative quartic prevents a claim of absolute stability in this approximation. No tunnelling lifetime was calculated.','',
'## Refined boundary on this fitted branch','',f"At scalar mass {boundary['scalar_mass_GeV']:.9g} GeV and n={boundary['n']:.9f}, lambda_SM at matching is {boundary['matching_lambda_SM']:.9g}; the seesaw proxy is {boundary['seesaw_matching_proxy_eV']:.9g} eV. This is one located boundary, not an exhaustive theorem about the parameter space.",'',f"The joint-fit SM quartic first crosses zero upward at {roots[0]:.9g} GeV (if roots are present).",'',
'Gauge-coupling non-unification is retained in these SM controls. The chosen boundary g is g2(Lambda). Quartic checks above the heavy threshold test copositivity; the formal Schur complement alone is not the high-field boundedness criterion. The mass parameters and heavy scale are inputs.']
Path('../CANONICAL_HIGGS_TABLES_2026-09-21.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')

sys.path.insert(0,str(Path(__file__).resolve().parent/'_plotdeps'))
import matplotlib
matplotlib.use('Agg')
sys.path.insert(0,str(Path(__file__).resolve().parent/'_plotdeps'))
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold'})
fig,axs=plt.subplots(1,2,figsize=(12,4.8),layout='constrained')
control=np.load(OUT/'canonical_higgs_control_u30.npz');mu=np.exp(control['log_mu']);z=control['states']
for values,label,col in [(z[5],r'$\lambda_h$','#215b8f'),(z[6],r'$\lambda_{hs}$','#a65c2e'),(z[7],r'$\lambda_s$','#367f5a')]:axs[0].plot(mu,values,label=label,color=col,lw=2)
axs[0].set(xscale='log',xlabel='Energy scale (GeV)',ylabel='Quartic coupling',title='Canonical control: couplings run together')
axs[0].legend(frameon=False);axs[0].grid(alpha=.17)
axs[0].text(.04,.72,'125.5 GeV mass proxy\nNo heavy-particle decoupling',transform=axs[0].transAxes,fontsize=10)
tr=np.load(OUT/'canonical_higgs_majorana_joint_trajectory.npz');below_mu=np.exp(tr['below_log_mu']);bl=tr['below_states'][5]
axs[1].plot(below_mu,bl,lw=2,color='#215b8f',label=r'Below threshold: $\lambda_{SM}$')
axs[1].fill_between(below_mu,bl,0,where=bl<0,color='#ba4a44',alpha=.18)
axs[1].axhline(0,color='#666666',lw=.8);axs[1].axvline(ms,color='#a65c2e',ls='--',lw=1.3,label='Heavy scalar matching scale')
if roots:axs[1].axvline(roots[0],color='#666666',ls=':',lw=1);axs[1].annotate(f'Zero at {roots[0]:.2g} GeV',xy=(roots[0],0),xytext=(.28,.6),textcoords='axes fraction',arrowprops={'arrowstyle':'->','color':'#555555'},fontsize=9)
axs[1].set(xscale='log',xlabel='Energy scale (GeV)',ylabel='Effective Higgs quartic',title='Higgs + neutrino fit: negative quartic remains')
axs[1].legend(frameon=False,loc='upper right',fontsize=8);axs[1].grid(alpha=.17)
fig.suptitle('Canonical singlet remedy: reproduced, then tested with Majorana running',fontsize=14)
fig.supxlabel('Conditional SM + singlet calculation. One-loop running and tree matching; not Pati-Salam evolution or a pole-mass prediction.',fontsize=8)
fig.savefig(OUT/'canonical_higgs_route.png',dpi=180)
print('FIGURE results/canonical_higgs_route.png; TABLE CANONICAL_HIGGS_TABLES_2026-09-21.md',flush=True)

