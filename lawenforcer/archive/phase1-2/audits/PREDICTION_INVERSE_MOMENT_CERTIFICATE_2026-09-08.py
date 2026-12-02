"""Directed interval full-tower lepton inverse-moment certificate from exact Card text."""
from pathlib import Path
import json,hashlib
import mpmath as mp
HERE=Path(__file__).resolve().parent
CARD=HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json'
iv=mp.iv
iv.dps=65
J=iv.mpc(0,1)

def block(rows):
    out=iv.matrix(sum(row[0].rows for row in rows),sum(m.cols for m in rows[0]))
    rr=0
    for row in rows:
        cc=0
        for m in row:out[rr:rr+m.rows,cc:cc+m.cols]=m;cc+=m.cols
        rr+=row[0].rows
    return out
def diag(*args):
    return block([[args[i] if i==j else iv.matrix(args[i].rows,args[j].cols)
                   for j in range(len(args))] for i in range(len(args))])
def adj(a):
    return iv.matrix([[iv.mpc(a[j,i].real,-a[j,i].imag) for j in range(a.rows)] for i in range(a.cols)])
def encoded(obj):
    return iv.matrix([[iv.mpc(str(a),str(b)) for a,b in zip(ar,br)]
                      for ar,br in zip(obj['real'],obj['imag'])])
def exact_config():
    card=json.loads(CARD.read_text(),parse_float=str)
    ell=iv.mpf(str(card['geometry']['long_length']));short=iv.mpf(str(card['geometry']['short_length']))
    b=card['boundary_fermion_kinetics'];jf=card['junction_masses']['charged']
    c={'long_length':ell,'short_length':short}
    for dest,species,length in [('M_Psi_L','Psi_L',short),('M_Psi_R','Psi_R',short),('M_Lm','L_m',ell)]:
        c[dest]=[iv.mpf(str(x))/length for x in card['bulk_fermions'][species]['mass_eigenvalues']]
    for dest,obj in [('Z_short_PsiL',b['short_far']['Psi_L']),('Z_short_PsiR',b['short_far']['Psi_R']),
       ('Z_long_Lm_2_1',b['long_far']['L_m_2_1']),('Z_long_Lm_1_2',b['long_far']['L_m_1_2']),
       ('Z_junction_high_ell',b['junction']['high_nonneutral']['ell']),('Z_junction_high_e',b['junction']['high_nonneutral']['e']),
       ('Z_junction_long_ell',b['junction']['long_nonneutral']['ell']),('Z_junction_long_e',b['junction']['long_nonneutral']['e'])]:
        c[dest]=ell*encoded(obj)
    c['lambda_ell']=encoded(jf['lambda_ell']);c['lambda_e']=encoded(jf['lambda_e'])
    return c
def pol(chir,epsilon):
    I=iv.eye(3);Z=iv.matrix(3)
    return block([[I,Z],[Z,epsilon*I]]) if chir=='L' else block([[Z,I],[-epsilon*I,Z]])
def long_pols():
    I=iv.eye(3);Z=iv.matrix(3)
    pj=block([[Z,Z,I,Z],[Z,I,Z,Z],[I,Z,Z,Z],[Z,Z,Z,-I]])
    pf0=block([[I,Z,Z,Z],[Z,Z,Z,I],[Z,Z,I,Z],[Z,-I,Z,Z]])
    co=iv.cos(iv.mpf(1)/2);si=iv.sin(iv.mpf(1)/2)
    rot=block([[co*I,si*I],[-si*I,co*I]])
    return pj,pf0*diag(rot,rot)
def transfer_jets(masses,length):
    cp=[];cm=[];sp=[];c2p=[];c2m=[]
    for w in masses:
        zero=(w.a==0 and w.b==0)
        ep=iv.exp(w*length);em=iv.exp(-w*length)
        C0=(ep+em)/2
        S0=length if zero else (ep-em)/(2*w)
        C2=length*S0/2
        S2=length**3/6 if zero else (length*C0-S0)/(2*w*w)
        cp.append(C0+w*S0);cm.append(C0-w*S0);sp.append(S0)
        c2p.append(C2+w*S2);c2m.append(C2-w*S2)
    D=lambda x:iv.diag(x)
    Z=iv.matrix(3)
    return [block([[D(cp),Z],[Z,D(cm)]]),block([[Z,J*D(sp)],[-J*D(sp),Z]]),block([[D(c2p),Z],[Z,D(c2m)]])]
def nd_jets(ts,K):
    n=ts[0].rows//2
    ns=[];ds=[]
    for k,t in enumerate(ts):
        nn=t[n:,:n];dd=t[n:,n:]
        if k:nn-=J*K*ts[k-1][:n,:n];dd-=J*K*ts[k-1][:n,n:]
        ns.append(nn);ds.append(dd)
    return ns,ds
def matrix_jets(c):
    ns=[];ds=[]
    for species,chir,K in [('Psi_L','L',c['Z_short_PsiL']),('Psi_R','R',c['Z_short_PsiR'])]:
        ts=[pol(chir,1)*x*adj(pol(chir,-1)) for x in transfer_jets(c['M_'+species],c['short_length'])]
        nn,dd=nd_jets(ts,K);ns.append(nn);ds.append(dd)
    nh=[diag(ns[0][k],ns[1][k]) for k in range(3)];dh=[diag(ds[0][k],ds[1][k]) for k in range(3)]
    pj,pf=long_pols();lt=[];Z3=iv.matrix(3)
    for tt in transfer_jets(c['M_Lm'],c['long_length']):
        a,b,cc,d=tt[:3,:3],tt[:3,3:],tt[3:,:3],tt[3:,3:]
        raw=block([[a,Z3,b,Z3],[Z3,a,Z3,b],[cc,Z3,d,Z3],[Z3,cc,Z3,d]])
        lt.append(pf*raw*adj(pj))
    nl,dl=nd_jets(lt,diag(c['Z_long_Lm_2_1'],c['Z_long_Lm_1_2']))
    kh=diag(c['Z_junction_high_ell'],c['Z_junction_high_e']);kl=diag(c['Z_junction_long_ell'],c['Z_junction_long_e'])
    B=diag(c['lambda_ell'],c['lambda_e']);Z=iv.matrix(6);I=iv.eye(6)
    out=[]
    for k in range(3):
        out.append(block([[nh[k],Z,dh[k],Z],[Z,nl[k],Z,dl[k]],
                          [-J*kh if k==1 else Z,B if k==0 else Z,I if k==0 else Z,Z],
                          [adj(B) if k==0 else Z,-J*kl if k==1 else Z,Z,I if k==0 else Z]]))
    return out
def endpoint_string(x):
    # Interval endpoints are exact dyadic mpf tuples; decimal output is merely display.
    lo=mp.mpf(x._mpi_[0]);hi=mp.mpf(x._mpi_[1])
    return {'lower':mp.nstr(lo,45),'upper':mp.nstr(hi,45)}
def main():
    mp.mp.dps=75
    c=exact_config();M0,M1,M2=matrix_jets(c)
    inv=M0**-1
    B1=inv*M1;B2=inv*M2
    ss=sum((B2-B1*B1/2)[i,i] for i in range(24))
    certified_lo='55219.78896916825284754594138859'
    certified_hi='55219.78896916825284754594138860'
    checks={'real_sum_positive':bool(ss.real.a>0),'inverse_sum_below_55230':bool(ss.real.b<55230),
            'outward_decimal_lower_verified':bool(ss.real.a>=iv.mpf(certified_lo).b),
            'outward_decimal_upper_verified':bool(ss.real.b<=iv.mpf(certified_hi).a),
            'imaginary_interval_contains_zero':bool(ss.imag.a<=0 and ss.imag.b>=0)}
    result={'status':'PASS' if all(checks.values()) else 'FAIL','checks':checks,
       'scope':'Directed mpmath interval Taylor coefficient of exact physical Card characteristic; total inverse squared lepton masses in L0 units.',
       'exact_input_decode':'JSON numeric tokens parsed as strings; exact 0/±1 polarizations and interval sin/cos(theta/2) at theta=1.',
       'precision_decimal_digits':iv.dps,'sum_inverse_mass_squared':{'lower':certified_lo,'upper':certified_hi,'meaning':'Explicit outward decimal enclosure, verified by directed interval comparisons.'},
       'sum_inverse_mass_squared_rounded_diagnostic':endpoint_string(ss.real),
       'imaginary_part_rounded_diagnostic':endpoint_string(ss.imag),
       'exact_dyadic_endpoints':{'real':ss.real._mpi_,'imaginary':ss.imag._mpi_},
       'formula':'tr(M0^-1 M2 - (M0^-1 M1)^2/2), for M=M0+p M1+p² M2+...',
       'card_sha256':hashlib.sha256(CARD.read_bytes()).hexdigest()}
    (HERE/'PREDICTION_INVERSE_MOMENT_CERTIFICATE_2026-09-08_RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2));assert all(checks.values()),checks
if __name__=='__main__':main()
