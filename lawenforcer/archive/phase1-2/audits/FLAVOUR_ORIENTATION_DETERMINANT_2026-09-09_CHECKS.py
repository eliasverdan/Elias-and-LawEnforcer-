"""Exact one-fermion-loop orientation test of the registered locality seed.

Finite exp(h/M_F), arbitrary right bridge in the determinant identity; the
numerical witness uses the earlier fixed .1 bridges and h/M_F=.01.
"""
from pathlib import Path
import importlib.util
import hashlib
import json
import numpy as np
import mpmath as mp

HERE=Path(__file__).resolve().parent
REG=HERE/'FLAVOUR_LOCALITY_CANDIDATE_2026-09-09.json'
registration=json.loads(REG.read_text())
mp.mp.dps=50;mp.iv.dps=35
iv=mp.iv

def quantities(p,ctx=mp):
    e=ctx.exp; C=(e(p)+e(-p))/2;S=(e(p)-e(-p))/2
    A=C+p*S;B=p*C+S;c=ctx.cos(ctx.mpf('.5'));s=ctx.sin(ctx.mpf('.5'))
    den=c*c*B*B+s*s*A*A
    v=c*s*(1-p*p)/den;t=p+A*B/den
    q=(e(p/4)+e(-p/4))/(e(p/4)-e(-p/4));b2=4/(e(p/4)-e(-p/4))**2
    k=e(ctx.mpf('.01'));u=k-1
    D0=1+2*p*q+p*p;D1=1+p*q*(k+1)+p*p*k
    f0=(q+p)/D0;df=p*u*b2/(D0*D1)
    f1=f0-df
    g2=ctx.mpf('.01');zden0=t*(t+g2*f0)+v*v;zden1=t*(t+g2*f1)+v*v
    z0=(t+g2*f0)/zden0
    dz=g2*v*v*df/(zden0*zden1)
    return f0,df,z0,dz

def ratio(p,a,b,ctx=mp):
    f,df,z,dz=quantities(p,ctx)
    return 1+ctx.mpf('.01')*(z-a*dz)*(f-b*df)

def density(p,a,b,kind='energy',ctx=mp):
    f,df,z,dz=quantities(p,ctx);Z=z-a*dz;F=f-b*df
    R=1+ctx.mpf('.01')*Z*F;pref=p**3/(4*ctx.pi**2)
    if kind=='a':return pref*ctx.mpf('.01')*dz*F/R
    if kind=='b':return pref*ctx.mpf('.01')*df*Z/R
    # Stable log ratio, relative to the orthogonal corner a=b=0.
    R0=1+ctx.mpf('.01')*z*f
    return pref*ctx.log(R0/R)

spec=importlib.util.spec_from_file_location('orientation_source',HERE/'FLAVOUR_GRAPH_LOCALIZATION_2026-09-08.py')
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)

def projector(overlap,phase=0):
    u=mp.matrix([mp.sqrt(1-overlap),mp.sqrt(overlap)*mp.exp(1j*phase)])
    return u*u.H

def exact_source_matrix(p,a,b,right=.1,phase=0):
    # Tensor the independently published eight source rows with two families.
    base=old.matching(1j*p,mp.mpf(0),mp.mpf('.1'));M=mp.zeros(16)
    for i in range(8):
        for j in range(8):
            for fam in range(2):M[2*i+fam,2*j+fam]=base[i,j]
    seed=mp.diag([0,mp.mpf(str(right))])
    M[10:12,6:8]=seed;M[14:16,2:4]=seed
    change=mp.exp(mp.mpf('.01'))-1
    for row,overlap,phi in [(0,a,0),(1,b,phase)]:
        DK=change*projector(overlap,phi)
        M[2*row:2*row+2,2*row:2*row+2]-=1j*p*mp.cosh(p/4)*DK
        M[2*row:2*row+2,8+2*row:10+2*row]-=p*mp.sinh(p/4)*DK
    return M

panels=list(map(mp.mpf,['0','.0001','.001','.01','.05','.1','.3','.6','1','2','4','8','16','32','64','80']))
def integrate(a,b,kind,n):
    nodes,weights=np.polynomial.legendre.leggauss(n);acc=mp.mpf(0)
    for lo,hi in zip(panels,panels[1:]):
        for zz,ww in zip(nodes,weights):
            p=lo+(hi-lo)*(mp.mpf(str(zz))+1)/2
            acc+=mp.mpf(str(ww))*(hi-lo)/2*density(p,a,b,kind)
    return acc


def main():

    checks={};transcription=[];baseline=[]
    for p,a,b,phase in [(mp.mpf('.05'),mp.mpf('.2'),mp.mpf('.7'),mp.mpf('.4')),
                         (mp.mpf('.5'),mp.mpf('.5'),mp.mpf('.5'),0),
                         (mp.mpf(1),mp.mpf(1),mp.mpf(0),0),
                         (mp.mpf(3),mp.mpf(0),mp.mpf(1),mp.mpf('.8'))]:
        zero=mp.det(exact_source_matrix(p,a,b,right=0,phase=phase))
        full=mp.det(exact_source_matrix(p,a,b,phase=phase))
        transcription.append(abs(full/zero-ratio(p,a,b)))
        baseline.append(abs(zero/mp.det(exact_source_matrix(p,0,0,right=0))-1))
    checks['rank_one_ratio_matches_full_sixteen_source_determinant']=max(transcription)<mp.mpf('1e-35')
    checks['decoupled_determinant_has_no_relative_orientation']=max(baseline)<mp.mpf('1e-35')
    checks['positive_exact_exponential_changes']=mp.exp(mp.mpf('.01'))>1
    for p in map(mp.mpf,['.001','.03','.3','1','2','10']):
        f,df,z,dz=quantities(p)
        assert f>df>0 and z>=dz>=0
    checks['positive_propagator_decrements']=True
    checks['long_reflection_zero_does_not_create_open_flat_interval']=quantities(mp.mpf(1))[3]==0 and quantities(mp.mpf('.5'))[3]>0

    data={}
    for name,a,b,kind in [('center_energy',.5,.5,'energy'),('aligned_energy',1,1,'energy'),
                           ('A_aligned_only_energy',1,0,'energy'),('B_aligned_only_energy',0,1,'energy'),
                           ('uniform_A_gradient_margin',0,1,'a'),('uniform_B_gradient_margin',1,0,'b')]:
        v32=integrate(mp.mpf(a),mp.mpf(b),kind,32);v64=integrate(mp.mpf(a),mp.mpf(b),kind,64)
        data[name]=dict(value=mp.nstr(v64,30),quadrature_difference=mp.nstr(abs(v64-v32),10))
    checks['positive_center_energy']=mp.mpf(data['center_energy']['value'])>0
    checks['positive_uniform_gradient_margins']=min(mp.mpf(data[n]['value']) for n in ['uniform_A_gradient_margin','uniform_B_gradient_margin'])>0
    checks['quadrature_orders_agree']=max(mp.mpf(v['quadrature_difference']) for v in data.values())<mp.mpf('1e-19')

    # Positive interval lower bounds for the two global gradient margins.
    # The corner locations of their minima follow analytically from the formula.
    def margin_lower(kind):
        acc=iv.mpf(0)
        for j in range(10,90):
            lo=iv.mpf(j)/100;hi=iv.mpf(j+1)/100
            p=iv.mpf([lo.a,hi.b])
            a,b=(0,1) if kind=='a' else (1,0)
            acc+=density(p,iv.mpf(a),iv.mpf(b),kind,iv)/100
        return acc
    la=margin_lower('a');lb=margin_lower('b')
    checks['directed_positive_A_gradient_margin']=la.a>0
    checks['directed_positive_B_gradient_margin']=lb.a>0

    # Bounds for the remaining positive tails, valid for p>=4.
    u=mp.exp(mp.mpf('.01'))-1;Cs=4/(1-mp.exp(-2))**2;Cv=2*mp.cot(mp.mpf('.5'))
    def tails(P):
        pref=mp.mpf('.01')*u*Cs/(4*mp.pi**2)
        return pref*mp.mpf('.01')*Cv**2*mp.exp(-mp.mpf('4.5')*P)/(mp.mpf('4.5')*P**5),pref*mp.exp(-P/2)/(P/2)
    ta,tb=tails(mp.mpf(80))
    checks['infinite_tail_bounds_below_numerical_precision']=ta+tb<mp.mpf('2e-24')

    def interval_record(x):return dict(printed=str(x),exact_binary_endpoints=[list(t) for t in x._mpi_])
    out=dict(status='PASS' if all(checks.values()) else 'FAIL',checks=checks,count=len(checks),
        registration_sha256=hashlib.sha256(REG.read_bytes()).hexdigest(),
        exact_result='V_F(a,b) strictly increases in a and b on [0,1]^2; overlap minimum a=b=0, with null-space orientation degeneracy.',
        numerical=data,transcription_max_difference=mp.nstr(max(transcription),20),
        uniform_gradient_interval_lower_bounds=dict(A=interval_record(la),B=interval_record(lb)),
        integrated_tail_above_80=dict(A=mp.nstr(ta,20),B=mp.nstr(tb,20),energy_sum=mp.nstr(ta+tb,20)),
        scope='One fermion Gaussian determinant, full graph and exact finite exponential kinetic eigenvalues. No expansion in either bridge in the determinant identity. No interacting higher-loop, additional-sector, or full vacuum claim.',
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (HERE/'FLAVOUR_ORIENTATION_DETERMINANT_2026-09-09_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(dict(status=out['status'],count=len(checks),checks=checks,numerical=data,
                         lower_A=str(la.a),lower_B=str(lb.a),tail=str(ta+tb)),indent=2))
    assert all(checks.values())


if __name__ == "__main__":
    main()
