"""Directed interval sign brackets for exact-JSON physical lepton roots."""
from pathlib import Path
import hashlib,json
import mpmath as mp
HERE=Path(__file__).resolve().parent
iv=mp.iv
iv.dps=70
mp.mp.dps=85

def block(rows):
    out=iv.matrix(sum(row[0].rows for row in rows),sum(x.cols for x in rows[0]));r=0
    for row in rows:
        c=0
        for x in row:out[r:r+x.rows,c:c+x.cols]=x;c+=x.cols
        r+=row[0].rows
    return out
def diag(a,b):return block([[a,iv.zeros(a.rows,b.cols)],[iv.zeros(b.rows,a.cols),b]])
def adjoint(a):return iv.matrix([[iv.mpc(a[j,i].real,-a[j,i].imag) for j in range(a.rows)] for i in range(a.cols)])
def matrix(raw):
    return iv.matrix([[iv.mpc(iv.mpf(str(a)),iv.mpf(str(b))) for a,b in zip(rr,ii)] for rr,ii in zip(raw['real'],raw['imag'])])

CARD=json.loads((HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json').read_text(),parse_float=str)
def config():
    L=iv.mpf(CARD['geometry']['long_length']);ell=iv.mpf(CARD['geometry']['short_length'])
    bulk=CARD['bulk_fermions'];bound=CARD['boundary_fermion_kinetics'];j=bound['junction']
    cs={'L':L,'ell':ell}
    for n,edge in [('Psi_L',ell),('Psi_R',ell),('L_m',L)]:
        cs[n]=[iv.mpf(str(v))/edge for v in bulk[n]['mass_eigenvalues']]
    cs['Khf']=diag(L*matrix(bound['short_far']['Psi_L']),L*matrix(bound['short_far']['Psi_R']))
    cs['Klf']=diag(L*matrix(bound['long_far']['L_m_2_1']),L*matrix(bound['long_far']['L_m_1_2']))
    cs['Khj']=diag(L*matrix(j['high_nonneutral']['ell']),L*matrix(j['high_nonneutral']['e']))
    cs['Klj']=diag(L*matrix(j['long_nonneutral']['ell']),L*matrix(j['long_nonneutral']['e']))
    charged=CARD['junction_masses']['charged'];cs['B']=diag(matrix(charged['lambda_ell']),matrix(charged['lambda_e']))
    return cs

def transfer(lam,masses,ell):
    ss=[];cc=[]
    for m in masses:
        delta=m*m-lam*lam
        if delta>0:
            k=iv.sqrt(delta);e=iv.exp(ell*k);ei=iv.exp(-ell*k)
            ss.append((e-ei)/(2*k));cc.append((e+ei)/2)
        elif delta<0:
            k=iv.sqrt(-delta);ss.append(iv.sin(ell*k)/k);cc.append(iv.cos(ell*k))
        else:raise ValueError('This root certificate requires brackets away from bulk branch points.')
    return block([[iv.diag([cc[i]+masses[i]*ss[i] for i in range(3)]),iv.diag([lam*s for s in ss])],
                  [iv.diag([-lam*s for s in ss]),iv.diag([cc[i]-masses[i]*ss[i] for i in range(3)])]])

def determinant(lam,cs):
    I=iv.eye(3);Z=iv.zeros(3)
    PLj=block([[I,Z],[Z,-I]]);PLf=iv.eye(6)
    PRj=block([[Z,I],[I,Z]]);PRf=block([[Z,I],[-I,Z]])
    Th=diag(PLf*transfer(lam,cs['Psi_L'],cs['ell'])*PLj.T,
            PRf*transfer(lam,cs['Psi_R'],cs['ell'])*PRj.T)
    # High source order is (x_L,y_L,x_R,y_R); reorder into (x_L,x_R,y_L,y_R).
    permutation=list(range(3))+list(range(6,9))+list(range(3,6))+list(range(9,12))
    Th=iv.matrix([[Th[i,j] for j in permutation] for i in permutation])
    tl=transfer(lam,cs['L_m'],cs['L']);aa,bb,cc,dd=tl[:3,:3],tl[:3,3:],tl[3:,:3],tl[3:,3:]
    raw=block([[aa,Z,bb,Z],[Z,aa,Z,bb],[cc,Z,dd,Z],[Z,cc,Z,dd]])
    PJ=block([[Z,Z,I,Z],[Z,I,Z,Z],[I,Z,Z,Z],[Z,Z,Z,-I]])
    PF0=block([[I,Z,Z,Z],[Z,Z,Z,I],[Z,Z,I,Z],[Z,-I,Z,Z]])
    c,s=iv.cos(iv.mpf('.5')),iv.sin(iv.mpf('.5'))
    rot=block([[c*I,s*I],[-s*I,c*I]])
    Tl=PF0*diag(rot,rot)*raw*PJ.T
    def nd(t,K):return t[6:,:6]-lam*K*t[:6,:6],t[6:,6:]-lam*K*t[:6,6:]
    nh,dh=nd(Th,cs['Khf']);nl,dl=nd(Tl,cs['Klf'])
    Z6=iv.zeros(6);I6=iv.eye(6)
    mat=block([[nh,Z6,dh,Z6],[Z6,nl,Z6,dl],[-lam*cs['Khj'],cs['B'],I6,Z6],[adjoint(cs['B']),-lam*cs['Klj'],Z6,I6]])
    return iv.det(mat)

BRACKETS=[('0.005757447708','0.005757447710'),('0.008284624390','0.008284624393'),('0.009770543460','0.009770543463')]
def interval_text(x):
    # Exact binary endpoint tuples accompany ordinary decimal renderings.
    return {'lower':str(mp.mpf(x._mpi_[0])),'upper':str(mp.mpf(x._mpi_[1])),
            'binary_endpoints':[list(x._mpi_[0]),list(x._mpi_[1])]}
def main():
    cs=config();rows=[];checks={}
    for idx,(lo,hi) in enumerate(BRACKETS,1):
        dl,dh=determinant(iv.mpf(lo),cs),determinant(iv.mpf(hi),cs)
        low_sign=1 if dl.real>0 else -1 if dl.real<0 else 0
        high_sign=1 if dh.real>0 else -1 if dh.real<0 else 0
        checks['strict_opposite_real_signs_'+str(idx)]=low_sign*high_sign==-1
        checks['imaginary_interval_contains_zero_'+str(idx)]=bool(dl.imag.a<=0<=dl.imag.b and dh.imag.a<=0<=dh.imag.b)
        rows.append({'lambda_interval':[lo,hi],'left_real_determinant':interval_text(dl.real),'right_real_determinant':interval_text(dh.real),
                     'left_imaginary':interval_text(dl.imag),'right_imaginary':interval_text(dh.imag)})
    moment_path=HERE/'PREDICTION_INVERSE_MOMENT_CERTIFICATE_2026-09-08_RESULT.json'
    moment=json.loads(moment_path.read_text())
    checks['independent_inverse_moment_certificate_passes']=moment['status']=='PASS' and moment['checks']['inverse_sum_below_55230']
    checks['independent_certificate_uses_same_Card']=moment['card_sha256']==hashlib.sha256((HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json').read_bytes()).hexdigest()
    guaranteed=sum(1/iv.mpf(hi)**2 for _,hi in BRACKETS)
    remainder=iv.mpf(55230)-guaranteed
    checks['guaranteed_inverse_moment_above_55212p57']=bool(guaranteed>iv.mpf('55212.57'))
    checks['remaining_inverse_moment_below_17p43']=bool(remainder<iv.mpf('17.43'))
    checks['any_additional_mode_above_0p239']=bool(iv.mpf('.239')**2*iv.mpf('17.43')<1)
    checks['all_other_inverse_moment_less_than18']=bool(remainder<18)
    checks['any_additional_mode_above_0p23']=bool(iv.mpf(18)<1/iv.mpf('.23')**2)
    checks['three_brackets_are_below_0p23']=all(iv.mpf(hi)<iv.mpf('.23') for _,hi in BRACKETS)
    ratio=iv.mpf(BRACKETS[1])/iv.mpf(BRACKETS[0])
    eta=(iv.mpf('206.7682827')-ratio)/(iv.mpf('206.7682827')+ratio)
    checks['certified_ratio_less_than1p44']=bool(ratio<iv.mpf('1.44'))
    checks['central_empirical_repair_requires_epsilon_above0p986']=bool(eta>iv.mpf('.986'))
    out={'status':'PASS' if all(checks.values()) else 'FAIL','checks':checks,'count':len(checks),'precision_decimal_digits':iv.dps,
         'scope':'Exact JSON decimals, exact rational polarizations, directed transcendental/complex determinant signs. Three root existence brackets plus independent full inverse-moment upper bound certify that these are the first three positive simple poles and every additional pole is above .239/L0. Quantum mass shifts and empirical error are separate.',
         'brackets':rows,'guaranteed_first_three_inverse_moment':interval_text(guaranteed),
         'upper_remainder_inverse_moment':interval_text(remainder),
         'certified_second_over_first':interval_text(ratio),
         'uniform_mass_correction_minimum_for_registered_empirical_central_ratio':interval_text(eta),
         'independent_moment_result_sha256':hashlib.sha256(moment_path.read_bytes()).hexdigest(),
         'card_sha256':hashlib.sha256((HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json').read_bytes()).hexdigest(),
         'checker_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE/'PREDICTION_ROOT_CERTIFICATE_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2));assert all(checks.values())
if __name__=='__main__':main()
