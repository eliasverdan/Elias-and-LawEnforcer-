"""F6 re-check: sin^2 th13 = (1/2) sin^2 th_l, th_l = th_d^R (M_l = M_d^T), zero-(1,1) down block,
maximal nu23 block with no nu13 rotation.  Inputs (external, my recollection; flagged in the report):
  lattice m_s/m_d = 27.23(10)*(1+0.465(24))/2 = 19.95 +- 0.33  (FLAG 2+1+1 m_s/m_ud and m_u/m_d)
  sin^2 th13: NuFIT 6.0 NO ~ 0.02195 (+0.00054/-0.00058) [with SK]; ~0.02215 without SK; Daya Bay final sin^2 2th13 = 0.0851(24)
  |V_us| = 0.2250(7).  The monolith used 0.0220 +- 0.0007 and m_s/m_d = 20 or 21.738 (= 20 e^{1/12})."""
import math
def sig(x,mu,s): return (x-mu)/s
rsd=19.95; drsd=0.33
s13_dyb=(1-math.sqrt(1-0.0851))/2; ds13_dyb=0.0024/(4*math.sqrt(1-0.0851))
obs={'NuFIT6 (w SK)':(0.02195,0.00056),'NuFIT6 (no SK)':(0.02215,0.00057),'Daya Bay final':(s13_dyb,ds13_dyb),'monolith (NuFIT5.3)':(0.0220,0.0007)}
def gst(r): return 1/(2*(1+r))
def rightconv(r,sC=0.2250):
    tC=sC/math.sqrt(1-sC**2); tR=(1/r)/tC; s2=tR**2/(1+tR**2); return 0.5*s2
def leftconv(sC=0.2250): return 0.5*sC**2
def gj(r):
    # symmetric zero-(1,1) GJ: M_l = [[0,a],[a,-3c]] => tan^2 th_l ~ m_e/m_mu ~ (1/9)(m_d/m_s)
    t2=(1/9)/r; return 0.5*t2/(1+t2)
print('Daya Bay final sin^2 th13 = %.5f +- %.5f'%(s13_dyb,ds13_dyb))
for name,f,dfdr in (('GST-exact (convention-free)',gst,lambda r:(gst(r+1e-4)-gst(r-1e-4))/2e-4),
                    ('right conv, th_d^L = th_C',rightconv,lambda r:(rightconv(r+1e-4)-rightconv(r-1e-4))/2e-4)):
    for r,dr,lab in ((rsd,drsd,'lattice 19.95(33)'),(20.0,0.0,'monolith 20'),(20*math.exp(1/12),0.0,'monolith 20e^{1/12}=21.738')):
        v=f(r); dv=abs(dfdr(r))*dr
        line='  '.join('%s %+.1fsig'%(k,(v-m)/math.sqrt(s**2+dv**2)) for k,(m,s) in obs.items())
        print('%-28s m_s/m_d=%-26s -> %.5f +- %.5f | %s'%(name,lab,v,dv,line))
print('left conv (1/2)|V_us|^2 = %.5f'%leftconv(), '  | '.join('%s %+.1fsig'%(k,(leftconv()-m)/s) for k,(m,s) in obs.items()))
print('GJ-consistent lepton block (m_mu/m_e = 9 m_s/m_d): sin^2 th13 = %.5f (th13 = %.2f deg)'%(gj(rsd),math.degrees(math.asin(math.sqrt(gj(rsd))))))
print('M_l = M_d^T in the 12 block also forces m_e/m_mu = m_d/m_s: %.4f vs observed 1/206.77 = %.5f (factor %.1f)'%(1/rsd,1/206.77,206.77/rsd))
print('lattice tension of the "derived" 21.738: %.1f sigma'%((21.738-rsd)/drsd))
print('m_s/m_d that the GST-exact form needs for each sin^2 th13:', {k:round(1/(2*m)-1,2) for k,(m,s) in obs.items()})
