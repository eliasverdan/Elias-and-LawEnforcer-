"""VIII operator convention and leading-QCD helpers; no computation runs on import."""
from flavour_model_VII import ROOT,O,MARK,I,np,s,mp,json,pathlib,hashlib,encode,sha,dump,Mu,Md,V,De,MDphys,MR,fEW,u,v,den,CHANNELS,MESONS,LEPTONS,lim
from conversion_model_VII import NUCLEONS, HBAR, AU_LIMIT


def baseline():
    paths={}
    for filename,key in [('flavour_VII_delivery_manifest.json','files'),('flavour_VII_baseline.json','historical_files')]:
        data=json.loads((O/filename).read_text(encoding='utf-8-sig'))
        for name,digest in data[key].items():
            assert sha(name)==digest,name
            paths[name]=digest
        paths[str(O/filename)]=sha(O/filename)
    p=O/'flavour_delivery_VII_run1_output.txt';paths[str(p)]=sha(p)
    note=ROOT/'RESULTS_2026-09-18_matching_VIII.md'
    prefix=note.read_text(encoding='utf-8-sig').split(MARK)[0]+MARK
    out={'frozen_prefix_sha256':hashlib.sha256(prefix.encode()).hexdigest(),'historical_files':paths}
    dump('matching_VIII_baseline.json',out)
    print('BASELINE_FILES',len(paths),'FROZEN_PREFIX_SHA256',out['frozen_prefix_sha256'])


def nf(mu):
    return 6 if mu>172.5 else 5 if mu>4.18 else 4


def segments(start,end):
    cuts=[start]+sorted([x for x in [4.18,172.5] if min(start,end)<x<max(start,end)],reverse=end<start)+[end]
    return [(a,b,nf(np.sqrt(a*b))) for a,b in zip(cuts[:-1],cuts[1:]) if a!=b]


def alpha_s(mu):
    inverse=4*np.pi/I['g3']**2
    for a,b,n in segments(I['mu0'],mu):
        inverse+=(11-2*n/3)*np.log(b/a)/(2*np.pi)
    assert inverse>0
    return 1/inverse


def scalar_run(low,high):
    value=1.
    for a,b,n in segments(high,low):
        value*=(alpha_s(b)/alpha_s(a))**(4/(11-2*n/3))
    return value


def matching_scale(w=8000.):
    return np.sqrt(4*np.pi*alpha_s(w))*w


def products(L,R,a,b,i,j):
    return dict(LL=L[a,j]*L[b,i].conjugate()/2,RR=R[a,j]*R[b,i].conjugate()/2,
                LR=L[a,j]*R[b,i].conjugate()/2,RL=R[a,j]*L[b,i].conjugate()/2)


def sp_coefficients(c,mi,mj,H,r=1.):
    sv=(mi-mj)*(c['RR']-c['LL']);ss=2*r*H*(c['LR']-c['RL'])
    pv=(mi+mj)*(c['LL']+c['RR']);ps=-2*r*H*(c['LR']+c['RL'])
    return np.array([sv+ss,pv+ps]),dict(s_vector=sv,s_scalar=ss,p_vector=pv,p_scalar=ps,**c)


def oriented(L,R,a,b,i,j,mass,mq,r=1.):
    return sp_coefficients(products(L,R,a,b,i,j),LEPTONS[i],LEPTONS[j],mass*mass/mq,r)


def width(sp,mass,f,mi,mj,w=8000.):
    fp=1-(mi+mj)**2/mass**2;fm=1-(mi-mj)**2/mass**2
    if fp<=0 or fm<=0:return 0.
    return float(f*f*mass*np.sqrt(fp*fm)/(128*np.pi*w**4)*(fp*abs(sp[0])**2+fm*abs(sp[1])**2))


def meson_rates(L,R,qcd=True,w=8000.,epsilonK=0j):
    mx=matching_scale(w);norm=np.sqrt(2*(1+abs(epsilonK)**2));pk=(1+epsilonK)/norm;qk=(1-epsilonK)/norm
    light_to_b=scalar_run(4.18,2.)
    mqs={'K':.0047+.093,'Bd':4.18+.0047*light_to_b,'Bs':4.18+.093*light_to_b}
    rows=[]
    for name,meson,ii,jj,cap in CHANNELS:
        mass,f,tau,unused,a,b=MESONS[meson];mu=2. if meson=='K' else 4.18
        r=scalar_run(mu,mx) if qcd else 1.;terms=[];rate=0.
        for i,j in [(ii,jj),(jj,ii)] if ii!=jj else [(ii,jj)]:
            ab,pieces_ab=oriented(L,R,a,b,i,j,mass,mqs[meson],r)
            ba,pieces_ba=oriented(L,R,b,a,i,j,mass,mqs[meson],r)
            if meson=='K':
                sp=pk*ab+qk*ba;br=tau*width(sp,mass,f,LEPTONS[i],LEPTONS[j],w)
            else:
                sp=None;br=tau*(width(ab,mass,f,LEPTONS[i],LEPTONS[j],w)+width(ba,mass,f,LEPTONS[i],LEPTONS[j],w))/2
            rate+=br;terms.append(dict(i=i,j=j,oriented_ab=ab,oriented_ba=ba,coherent_K=sp,ab=pieces_ab,ba=pieces_ba,BR=br))
        rows.append(dict(channel=name,BR=rate,screen=cap,ratio=rate/cap,scale_GeV=mu,quark_mass_sum_GeV=mqs[meson],scalar_QCD_factor=r,terms=terms))
    return rows


def conversion(L,R,qcd=True,w=8000.):
    mx=matching_scale(w);masses=np.array([.0047,.093,4.18]);mu=np.array([2.,2.,4.18])
    run=np.array([scalar_run(z,mx) for z in mu]) if qcd else np.ones(3)
    gl=L/np.sqrt(2);gr=R/np.sqrt(2)
    CVL=gl[:,0].conj()*gl[:,1]/(2*w*w);CVR=gr[:,0].conj()*gr[:,1]/(2*w*w)
    CSL=-gl[:,0].conj()*gr[:,1]*run/(w*w*masses);CSR=-gr[:,0].conj()*gl[:,1]*run/(w*w*masses)
    al=0j;ar=0j;pieces=[]
    for n in NUCLEONS:
        fu,fd,fs=n['fS'];fg=1-fu-fd-fs
        sl=fd*CSL[0]+fs*CSL[1]+2*fg*CSL[2]/27;sr=fd*CSR[0]+fs*CSR[1]+2*fg*CSR[2]/27
        vl=n['fVd']*CVL[0];vr=n['fVd']*CVR[0]
        zl=vl*n['V']+n['mass']*sl*n['S'];zr=vr*n['V']+n['mass']*sr*n['S'];al+=zl;ar+=zr
        pieces.append(dict(nucleon=n['name'],VL=vl,VR=vr,SL=sl,SR=sr,amplitudeL=zl,amplitudeR=zr))
    rate=4*LEPTONS[1]**5*(abs(al)**2+abs(ar)**2)/(13.07e6*HBAR)
    return dict(conversion_to_capture=float(rate),ratio=float(rate/AU_LIMIT),scalar_QCD_factors=run,CVL=CVL,CVR=CVR,CSL=CSL,CSR=CSR,amplitudeL=al,amplitudeR=ar,nucleons=pieces)
