import math
mR=4.4e13; MbPl=2.435e18; MPl=1.221e19
g={'4':0.57,'L':0.54}
inv={k:1/v**2 for k,v in g.items()}
C={'4':4,'L':2}
full={'LRT':{'4':-10,'L':-2},'LD':{'4':-14/3,'L':4}}
matter={c:{k:full[c][k]+11/3*C[k] for k in C} for c in full}
print('1/g^2',inv,'ratio 4/L',inv['4']/inv['L'])
print('matter-only b',matter)
for name,L in [('10^16.12',10**16.12),('KK 5e17',5e17),('10^17.77',10**17.77),('MbarPl',MbPl),('MPl',MPl)]:
    ln=math.log(L/mR)
    need={k:8*math.pi**2*inv[k]/ln for k in C}
    print(f'Lc={name:9s} ln={ln:6.2f} need b4={need["4"]:.1f} bL={need["L"]:.1f}',
          ' deficit(bubble LD)=',{k:round(need[k]-matter['LD'][k],1) for k in C},
          ' deficit(full LD)=',{k:round(need[k]-full['LD'][k],1) for k in C},
          ' deficit(full LRT)=',{k:round(need[k]-full['LRT'][k],1) for k in C})
    for c in matter:
        gg={k:(matter[c][k]*ln/(8*math.pi**2))**-0.5 for k in C}
        print('    bubble',c,'g at mR:',{k:round(v,3) for k,v in gg.items()})
for c in ['LD','LRT']:
    for k in C:
        for lab,b in [('bubble',matter[c][k]),('full',full[c][k])]:
            if b>0:
                print(c,k,lab,'Lambda_c = 10^%.1f GeV'%math.log10(mR*math.exp(8*math.pi**2*inv[k]/b)))
# per-unit contributions
print('fermion family 4/3 each; vectorlike 16+16bar 8/3; Goldstones (6,2,2) real: SU4',(1/6)*4,'SU2',(1/6)*6)
print('frame constituents 10x[(6,1,1)+(1,2,2)] real: SU4',10*(1/6)*1,'SU2',10*(1/6)*1)
print('needed vectorlike 16+16bar pairs (bubble,LD, MbarPl):',[ (8*math.pi**2*inv[k]/math.log(MbPl/mR)-matter['LD'][k])/(8/3) for k in C])
print('needed vectorlike pairs (full,LD,MbarPl):',[ (8*math.pi**2*inv[k]/math.log(MbPl/mR)-full['LD'][k])/(8/3) for k in C])
print('SM fermions only b=4: g at mR, Lc=MbarPl:',(4*math.log(MbPl/mR)/(8*math.pi**2))**-0.5)
