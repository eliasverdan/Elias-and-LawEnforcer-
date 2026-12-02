"""Additional, explicitly frozen coherent mu-e conversion screen."""
from flavour_model_VII import *
AU_LIMIT=7e-13
QUARK_MASSES=np.array([.0047,.093,4.18])
HBAR=6.582119569e-25
NUCLEONS=[dict(name='p',mass=.938272,S=.0614,V=.0974,fVd=1.,fS=np.array([.0191,.0363,.043])),dict(name='n',mass=.939565,S=.0918,V=.146,fVd=2.,fS=np.array([.0171,.0404,.043]))]

def conversion(L,R,w=8000.):
 # g4=1 is again exact for these tree-level coefficients when MX=g4*w.
 gL=L/np.sqrt(2);gR=R/np.sqrt(2)
 CVL=gL[:,0].conj()*gL[:,1]/(2*w*w);CVR=gR[:,0].conj()*gR[:,1]/(2*w*w)
 CSL=-gL[:,0].conj()*gR[:,1]/(w*w*QUARK_MASSES);CSR=-gR[:,0].conj()*gL[:,1]/(w*w*QUARK_MASSES)
 pieces=[];ampL=0j;ampR=0j
 for n in NUCLEONS:
  fu,fd,fs=n['fS'];fg=1-fu-fd-fs
  VL=n['fVd']*CVL[0];VR=n['fVd']*CVR[0]
  SL=fd*CSL[0]+fs*CSL[1]+2/27*fg*CSL[2];SR=fd*CSR[0]+fs*CSR[1]+2/27*fg*CSR[2]
  al=VL*n['V']+n['mass']*SL*n['S'];ar=VR*n['V']+n['mass']*SR*n['S'];ampL+=al;ampR+=ar
  pieces.append(dict(nucleon=n['name'],VL=VL,VR=VR,SL=SL,SR=SR,amplitudeL=al,amplitudeR=ar))
 factor=4*LEPTONS[1]**5/(13.07e6*HBAR);rate=factor*(abs(ampL)**2+abs(ampR)**2)
 zs=np.sqrt(factor/AU_LIMIT)*np.array([ampL,ampR])
 return zs,dict(conversion_to_capture=float(rate),limit=AU_LIMIT,ratio=float(rate/AU_LIMIT),CVL=CVL,CVR=CVR,CSL=CSL,CSR=CSR,nucleons=pieces,amplitudeL=ampL,amplitudeR=ampR,capture_width_GeV=13.07e6*HBAR)

HB=[]
for i in range(3):
 B=np.zeros((3,3),complex);B[i,i]=1;HB.append(B)
for i in range(3):
 for k in range(i+1,3):
  B=np.zeros((3,3),complex);B[i,k]=B[k,i]=1/np.sqrt(2);HB.append(B)
  B=np.zeros((3,3),complex);B[i,k]=1j/np.sqrt(2);B[k,i]=-1j/np.sqrt(2);HB.append(B)
HB=np.array(HB)
def unitary(x):
 vals,vec=np.linalg.eigh(np.einsum('i,ijk->jk',x,HB));return (vec*np.exp(1j*vals))@vec.conj().T
