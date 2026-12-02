"""Referee check r2: vector masses at D5 and E from the referee's own PS generators and the a4 kinetic term
b tr|DH|^2 (mass-valued H), the vector CW tilt eta_vec for the 6 (mu0, w) cases, the flip scales, the DR-bar variant,
monotonicity of V_vec on a dense delta grid, and the cutoff-reading Lambda^2 and log terms.
Compares with the test's ro_q2_fixed_order_run1.json and ro_q2b_flip_run1.json (read as data)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, json, pathlib
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import mpmath as mp
from r0_ps import *

def say(*a): print(*a, flush=True)
g = 0.53513; g2 = g*g; b = 1/(8*g2)
Lam, MN, mR = 9.766e14, 1.479e14, 4.431e13
WR = {'M_N': MN/Lam, 'm_R': mR/Lam}
MU0 = {'Lambda/2': 0.5, 'Lambda': 1.0, '2 Lambda': 2.0}

def spectrum(delta, gvec=(g, g, g), bb=b):
    ev = np.linalg.eigvalsh(vector_mass2(rank_one(delta), bb, gvec))
    return np.sort(ev)
sD = spectrum(0.0); sE = spectrum(0.25)
mD = sD[sD > 1e-12]; mE = sE[sE > 1e-12]
say('D5 massive m^2/w^2:', np.round(mD, 12).tolist())
say('E  massive m^2/w^2:', np.round(mE, 12).tolist())
say(f'D5: n = {len(mD)}, tr = {mD.sum():.15f} (13/8 = {13/8}), tr m^4 = {(mD**2).sum():.15f} (33/64 = {33/64})')
say(f'E : n = {len(mE)}, tr = {mE.sum():.15f} (11/8 = {11/8}), tr m^4 = {(mE**2).sum():.15f} (15/64 = {15/64})')
ok = (len(mD) == 9 and len(mE) == 12 and abs(mD.sum() - 13/8) < 1e-13 and abs(mE.sum() - 11/8) < 1e-13
      and abs((mD**2).sum() - 33/64) < 1e-13 and abs((mE**2).sum() - 15/64) < 1e-13)
# g-independence of the mass-unit spectrum at unified couplings (b = 1/(8 g^2)), and non-unified sanity
s2 = spectrum(0.25, (0.7, 0.7, 0.7), 1/(8*0.49))
say('g-independence at unified couplings (g = 0.7): max dev', f'{np.max(np.abs(s2 - sE)):.2e}')
ok &= np.max(np.abs(s2 - sE)) < 1e-13

# dense delta grid: tr m^4, number of massive vectors, monotonicity
dg = np.linspace(0, 0.25, 201)
tr4 = []; nmass = []
for d in dg:
    s = spectrum(d); s = s[s > 1e-12]; tr4.append((s**2).sum()); nmass.append(len(s))
tr4 = np.array(tr4)
fitdev = float(np.max(np.abs(tr4 - (33/64 - 11*dg/8 + dg**2))))
say(f'tr m^4(delta) vs 33/64 - 11 delta/8 + delta^2 on 201 points: max dev {fitdev:.2e}; massive-vector counts {sorted(set(nmass))}')
ok &= fitdev < 1e-13

def Vvec(d, w, mu0, c=5/6):
    s = spectrum(d); s = s[s > 1e-12]; return 3*cw(s*w*w, mu0*mu0, c)/(64*PI2)
def eta_vec(w, mu0, c=5/6):
    s0 = mD; s1 = mE
    return 4*(3*cw(s1*w*w, mu0*mu0, c) - 3*cw(s0*w*w, mu0*mu0, c))/(64*PI2)/w**4

T = json.loads((HERE.parent/'ro_q2_fixed_order_run1.json').read_text(encoding='utf-8'))
rows = T['Q2 cases (mass units; b = 1/(8 g^2))']
maxdev = 0.0
for wl, w in WR.items():
    for ml, mu0 in MU0.items():
        e = eta_vec(w, mu0); LL = 27*np.log(mu0**2/w**2)/(512*PI2); fin = e - LL
        eDR = eta_vec(w, mu0, 1.5)
        trow = [r for r in rows if r['w'] == wl and r['mu0'] == ml][0]
        dv = abs(e - float(trow['eta_vec'])); maxdev = max(maxdev, dv, abs(eDR - float(trow['eta_vec_DRbar'])))
        say(f'w={wl:4s} mu0={ml:9s}: eta_vec = {e:.6f} (LL {LL:.6f} + finite {fin:.6f}); DR-bar {eDR:.6f} (+{eDR-e:.6f}); test {float(trow["eta_vec"]):.6f}')
say(f'max |referee - test| over eta_vec and eta_vec(DR-bar): {maxdev:.2e}')
ok &= maxdev < 1e-12
# monotonicity of V_vec(delta) on the dense grid for all 6 cases
mono = True
for w in WR.values():
    for mu0 in MU0.values():
        V = np.array([Vvec(d, w, mu0) for d in dg[::4]])
        mono &= bool(np.all(np.diff(V) > 0))
say('V_vec(delta) strictly increasing on a 51-point grid in all 6 (w, mu0) cases:', mono)

# flip scales: eta_vec(x) = A ln x^2 + B (x = mu0/w)
A = 27/(512*PI2); B = eta_vec(1.0, 1.0)
xflip = np.exp(-B/(2*A)); BDR = eta_vec(1.0, 1.0, 1.5); xflipDR = np.exp(-BDR/(2*A))
say(f'A = {A:.10f}, B (finite part, MS-bar) = {B:.10f}; flip mu0/w = {xflip:.6f}; DR-bar flip = {xflipDR:.6f}')
F = json.loads((HERE.parent/'ro_q2b_flip_run1.json').read_text(encoding='utf-8'))
say('test A1:', F['eta_vec = 0 at mu0/w (MS-bar)'], F['eta_vec = 0 at mu0/w (DR-bar constant)'])
ok &= abs(xflip - F['eta_vec = 0 at mu0/w (MS-bar)']) < 1e-9 and abs(xflipDR - F['eta_vec = 0 at mu0/w (DR-bar constant)']) < 1e-9
# scheme constant at which the finite part vanishes, and constant needed for a flip at mu0 = Lambda (w = M_N)
S1 = float(np.sum(mE**2*np.log(mE)) - np.sum(mD**2*np.log(mD))); dT4 = float((mE**2).sum() - (mD**2).sum())
c0 = -S1/(-dT4)      # finite part (3/16pi^2)[S1 - c dT4] = 0
say(f'finite part vanishes for a vector constant c = {c0:.4f} (MS-bar 5/6, DR-bar 3/2); '
    f'a flip at mu0 = Lambda, w = M_N needs c < {5/6 - 2*np.log(1/WR["M_N"]/xflip):.3f}')
# heaviest vector
say(f'heaviest vector mass/w: D5 {np.sqrt(mD.max()):.6f}, E {np.sqrt(mE.max()):.6f}')
# sensitivity to the kinetic normalisation (b -> kappa/(8 g^2)): flip scale scales as sqrt(kappa)
for kap in (1/3, 3.0):
    sDk = spectrum(0.0, (g, g, g), kap*b); sEk = spectrum(0.25, (g, g, g), kap*b)
    sDk = sDk[sDk > 1e-12]; sEk = sEk[sEk > 1e-12]
    f = lambda x: 3*(cw(sEk, x*x, 5/6) - cw(sDk, x*x, 5/6))/(16*PI2)
    xk = float(mp.findroot(lambda z: f(float(z)), (0.05, 5.0), solver='bisect'))
    say(f'kinetic normalisation kappa = {kap:.3f}: vector masses x kappa, flip mu0/w = {xk:.4f} (= sqrt(kappa) x {xflip:.4f}: {np.sqrt(kap)*xflip:.4f}); '
        f'eta_vec(Lambda, M_N) = {4*3*(cw(sEk*WR["M_N"]**2, 1.0, 5/6) - cw(sDk*WR["M_N"]**2, 1.0, 5/6))/(64*PI2)/WR["M_N"]**4:.5f}')

# cutoff reading: Lambda^2 term and the hard-cutoff vector log term (not included in the test's cutoff 'total')
for wl, w in WR.items():
    e2 = 4*3*(mE.sum() - mD.sum())*w*w/(32*PI2)/w**4      # (3/32pi^2) Lambda^2 tr M^2, Lambda = 1
    # exact hard-4D-cutoff one-loop function per d.o.f.: (1/32pi^2) int_0^1 u ln(u + m^2) du, m^2-dependent part
    def gP1(m2):
        """m^2-dependent part g(m^2) - g(0) (the massless modes then contribute 0; 18 vectors at both points)"""
        m2 = mp.mpf(m2); F_ = lambda v: v*v*mp.log(v)/2 - v*v/4 - m2*(v*mp.log(v) - v)
        return (F_(1 + m2) - F_(m2) + mp.mpf(1)/4)/(32*mp.pi**2) if m2 > 0 else mp.mpf(0)
    mp.mp.dps = 40
    VE = 3*sum(gP1(x*w*w) for x in mE); VD = 3*sum(gP1(x*w*w) for x in mD)
    etot = float(4*(VE - VD)/mp.mpf(w)**4)
    say(f'cutoff reading, w = {wl}: Lambda^2 term {e2:+.5f} (test {-3/(32*PI2*w*w):+.5f}); full hard-cutoff vector term {etot:+.5f}, '
        f'so its log part = {etot - e2:+.5f}')
say('SUMMARY r2:', 'PASS' if (ok and mono) else 'FAIL')
print('DONE')
