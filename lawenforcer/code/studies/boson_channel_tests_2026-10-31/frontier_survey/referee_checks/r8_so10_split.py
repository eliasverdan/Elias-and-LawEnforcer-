"""Referee check (31 Oct 2026): so(10)-membership patterns with the EXACT split of the (6,2,2) channel.
so(10) contains one PS-invariant real form V of the 48-dim X6 channel; its complement is iV. A membership pattern
puts c_in on V and c_out on iV. The depth model has one X6 coupling and uses the average (c_in + c_out)/2, which
drops the PS-invariant term -(c_in - c_out)/2 (|Pi_V P|^2 - |Pi_iV P|^2).
 1. size of D(P) = |Pi_V P|^2 - |Pi_iV P|^2 relative to |Pi_X6 P|^2 on random arena points (is it identically 0?);
 2. B (80-sphere min) and G (tuned global min) with the exact split, for the cited G4 chain passer
    (ps<so10<su16<u16 decreasing; X6: V at the so10 stratum weight, iV at the su16 stratum weight) and for a G3
    h = so10 passer (c_in = 1.16, c_out = 1.0175), against the averaged model.
Any PS-invariant real form gives the same global minima (they are related by the chi_minus phase rotation, which maps
the arena to itself by Y -> e^{-2i theta} Y and leaves every other channel norm invariant).
Output: r8_so10_split_output.txt
"""
import os, sys, time, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ref_model as R
import r6_BG as B6

OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)

# real form V of X6 from the commutant (as in r3_closure.py)
E6 = B6.EB['X6']
A = [E6 @ R.superop(lambda X, g=g: 1j*(g @ X - X @ g)) @ E6.T for g in R.PS]
n = 48
Kc = np.vstack([np.kron(Ag, np.eye(n)) - np.kron(np.eye(n), Ag.T) for Ag in A])
w, Vv = np.linalg.eigh(Kc.T @ Kc)
comm = [Vv[:, i].reshape(n, n) for i in range(len(w)) if w[i] < 1e-9]
rs = np.random.default_rng(1)
Cs = sum(rs.standard_normal()*c for c in comm); Cs = (Cs + Cs.T)/2
ev, U = np.linalg.eigh(Cs)
EV = U[:, :24].T @ E6; EiV = U[:, 24:].T @ E6
PV, PiV = EV.T @ EV, EiV.T @ EiV
assert np.allclose(PV + PiV, R.PROJ['X6'], atol=1e-10)

rng = np.random.default_rng(4242)
t0 = time.time()
pr('R8 REFEREE: exact so(10) split of the (6,2,2) channel')
mx = 0.0; mean = []
for _ in range(300):
    Y = rng.standard_normal((8, 8)) + 1j*rng.standard_normal((8, 8)); Y = (Y + Y.T)/2
    F = rng.standard_normal((2, 2)) + 1j*rng.standard_normal((2, 2))
    v = R.vec(R.M_from(Y, F).conj().T @ R.M_from(Y, F))
    x6 = v @ R.PROJ['X6'] @ v
    d = v @ PV @ v - v @ PiV @ v
    if x6 > 1e-12:
        mx = max(mx, abs(d)/x6); mean.append(d/x6)
pr(f'  D/|Pi_X6 P|^2 on 300 random arena points: max |.| = {mx:.3f}, mean {np.mean(mean):+.3f} (identically 0 would be 0)')

def run(nm, c, cV, ciV, nsph=80, nglob=160):
    cc = dict(c); cc['X6'] = 0.5*(cV + ciV)
    Kavg = B6.Kmat(cc)
    Kex = Kavg - (cV - ciV)/2*(PV - PiV)
    res = {}
    Q, Ku, Kd, du, dun = B6.closed(cc)
    for lab, K in (('averaged', Kavg), ('exact', Kex)):
        def V(x, K=K):
            M = np.tensordot(x, B6.AB, 1); P = M.conj().T @ M
            vv = R.vec(P); Kv = K @ vv
            val = float(vv @ Kv); W = R.unvec(Kv); G = M @ W
            return val, 4*np.real(B6.ABf.conj() @ G.reshape(-1))
        seedsH = [B6.coords(R.Y_state(k), np.zeros((2, 2))) for k in ('D5', 'E', 'S', 'T')]
        seedsP = [B6.coords(np.zeros((8, 8), complex), R.F_state(k)) for k in ('u', 'd', 'unit')]
        mixed = [s1 + s2*ph for s1 in seedsH for s2 in seedsP for ph in (1.0, -1.0)]
        vB, xB = B6.sphere_min(V, np.arange(80), nsph, rng, seeds=seedsH + seedsP + mixed)
        xd5 = B6.coords(R.Y_state('D5'), np.zeros((2, 2)))
        seedsG = [xd5] + [xd5 + 0.3*s for s in seedsP] + [np.sqrt(Ku/(2*du))*s for s in seedsP] + mixed
        vG, xG = B6.tuned_min(V, Q, Ku, nglob, rng, seeds=seedsG)
        res[lab] = dict(V4min_80sphere=round(vB, 6), B=bool(vB > 0), tuned_global_over_minusQ=round(-vG/Q, 9),
                        G=bool(vG > -Q*(1 + 1e-7)))
    pr(f'  {nm}: c_V = {cV}, c_iV = {ciV}; ' + json.dumps(res) + f'  [{time.time()-t0:.0f} s]')

g4 = dict(L15=1.0981, L3=1.1664, L153=1.0297, R15=1.0981, R3=1.1664, R153=1.0297, X10=1.0297, Sm=0.0, Sp=0.0)
run('G4 chain ps<so10<su16<u16 decreasing passer (w = 1.1664, 1.1421, 1.0297, 0.6928)', g4, 1.1421, 1.0297)
g3 = dict(L15=1.08875, L3=1.16, L153=1.0175, R15=1.08875, R3=1.16, R153=1.0175, X10=1.0175, Sm=0.0, Sp=0.0)
run('G3 h = so10 passer (c_in = 1.16, c_out = 1.0175)', g3, 1.16, 1.0175)
# a stress case: the largest so10 c_in among G3 passers (c_in up to 1.38, c_out ~ 0.875-1.103)
g3b = dict(L15=1.1275, L3=1.38, L153=0.875, R15=1.1275, R3=1.38, R153=0.875, X10=0.875, Sm=0.0, Sp=0.0)
Q, Ku, Kd, du, dun = B6.closed(dict(g3b, X6=1.1275))
pr(f'  stress point fast check: Q {Q:.4f} Ku {Ku:.4f} Kd {Kd:.4f} ratio {Ku**2/(4*Q*min(du, dun)):.4f} '
   f'W(i,ii,iii) {(2*1.1275 + 1.38 - 3*0.875) > 0, (1.38 + 3*0.875) > 4, (1.1275 + 0.875) > 2}')
if (1.1275 + 0.875) > 2 and (1.38 + 3*0.875) > 4 and Q > 0 and Ku**2 < 4*Q*min(du, dun):
    run('G3 h = so10 stress point (c_in = 1.38, c_out = 0.875)', g3b, 1.38, 0.875)
with open(os.path.join(HERE, 'r8_so10_split_output.txt'), 'w', newline='\n') as fh:
    fh.write('\n'.join(OUT) + '\n')
