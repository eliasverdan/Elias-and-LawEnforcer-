"""RO Q2: fixed-order one-loop total of eta_eff on the rank-one orbit in the mass-independent reading
(RO_FROZEN.txt Q2, decision rule (a)), with the Q4 diagnostics.

Usage: python ro_q2_fixed_order.py <run_id>
Writes ro_q2_fixed_order_run<id>.json (stdout captured to ro_q2_fixed_order_run<id>_output.txt).
"""
import sys, json, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ro_common import *
import mpmath as mp

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
OUT = {'checks': []}
JS = HERE/f'ro_q2_fixed_order_run{RUN}.json'
def dump(): JS.write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
def show(k, v):
    OUT[k] = v; print(k, '=', v, flush=True); dump()
def check(name, ok, detail=''):
    OUT['checks'].append(dict(name=name, ok=bool(ok), detail=str(detail)))
    print(('PASS ' if ok else 'FAIL ') + name + ' | ' + str(detail), flush=True); dump()
T0 = time.time()

gM = 0.53513; GSQ = gM**2; bM = 1/(8*GSQ); yM = np.sqrt(8)*gM
Lam_GeV, MN_GeV, mR_GeV = 9.766e14, 1.479e14, 4.431e13
WREAD = {'M_N': MN_GeV/Lam_GeV, 'm_R': mR_GeV/Lam_GeV}
MU0 = {'Lambda/2': 0.5, 'Lambda': 1.0, '2 Lambda': 2.0}
DGRID = [k/40 for k in range(11)]
show('inputs', dict(g=gM, g2=GSQ, b=bM, w_over_Lambda=WREAD, mu0=MU0))
m80 = PSModel('complex')

# ---------------- vector masses in mass units, two independent constructions ----------------
def mhat2_engine(delta):
    """engine theta, canonical unit q-norm (w^2 = y_M^2 w_c^2 = 4 g^2): m^2/w^2."""
    q = m80.rank_one_q(s2_of_delta(delta))
    ev = np.linalg.eigvalsh(vector_mass2(m80, [gM]*3, q))
    return np.clip(ev, 0, None)/(4*GSQ)
GENS = [anti(np.kron(T, I2)) for T in T4] + [anti(np.kron(I4, T)) for T in T2]   # su(4) + su(2)_R on C^8
def mhat2_direct(delta):
    """a4 kinetic term b tr|D H|^2 with mass-valued H = h h^T (w = 1): M^2_ab = 2 b g^2 Re tr[(d_a H)^dag d_b H]."""
    s2 = s2_of_delta(delta); h = np.zeros(8, complex); h[2*3+0] = np.sqrt(1 - s2**2); h[2*0+1] = s2
    H = np.outer(h, h); dH = [t@H + H@t.T for t in GENS]
    M = np.array([[2*bM*GSQ*np.real(np.trace(a.conj().T@c)) for c in dH] for a in dH])
    return np.clip(np.linalg.eigvalsh(M), 0, None)
spec = {}
dev = 0.0
for d in DGRID:
    a_ = np.sort(mhat2_engine(d)); b_ = np.sort(np.concatenate([mhat2_direct(d), np.zeros(len(a_) - 18)]))
    dev = max(dev, float(np.max(np.abs(a_ - b_))))
    spec[d] = b_[b_ > 1e-12]
check('Q2 vector masses: engine theta (P2 MV2) and the direct a4 formula agree on the delta grid (1e-13)', dev < 1e-13, f'{dev:.2e}')
D5s, Es = spec[0.0], spec[0.25]
show('Q2 vector m^2/w^2 at D5 and at E', dict(D5=D5s.round(12).tolist(), E=Es.round(12).tolist()))
check('Q2 D5: 9 massive vectors, tr = 13/8, tr m^4 = 33/64 (P2 l.169-174)', len(D5s) == 9 and abs(D5s.sum() - 13/8) < 1e-12
      and abs((D5s**2).sum() - 33/64) < 1e-12, [len(D5s), D5s.sum(), (D5s**2).sum()])
check('Q2 E: 12 massive vectors, tr = 11/8, tr m^4 = 15/64', len(Es) == 12 and abs(Es.sum() - 11/8) < 1e-12
      and abs((Es**2).sum() - 15/64) < 1e-12, [len(Es), Es.sum(), (Es**2).sum()])
trm4 = {d: float((spec[d]**2).sum()) for d in DGRID}
fitc = np.polyfit(DGRID, [trm4[d] for d in DGRID], 2)
show('Q2 tr m^4 on the orbit (fit c2 delta^2 + c1 delta + c0)', dict(values=trm4, fit=fitc.tolist()))

def Vvec(d, w, mu0, cV=5/6):
    m2 = spec[d]*w**2; return 3*cw_sum(m2, mu0**2, cV)/(64*np.pi**2)
def eta_vec(w, mu0, cV=5/6):
    return 4*(Vvec(0.25, w, mu0, cV) - Vvec(0.0, w, mu0, cV))/w**4
def sigma_of(w, kind): return w**2/2 if kind == 'a4' else heat_kernel_s(w)
def eta_phi(w, mu0, aos, kind='a4'):
    s = sigma_of(w, kind); return eta_phi_ms(w, s, aos*s, mu0)

# ---------------- Q2: the 12 cases ----------------
rows = []
for wl, w in WREAD.items():
    for ml, mu0 in MU0.items():
        for aos in (0.0, 1.0):
            ev = eta_vec(w, mu0); ep = eta_phi(w, mu0, aos)
            Lw = np.log(mu0**2/w**2)
            ev_LL = 3*((Es**2).sum() - (D5s**2).sum())*np.log(w**2/mu0**2)/(16*np.pi**2)
            rows.append(dict(w=wl, mu0=ml, a_over_sigma=aos, eta_vec=ev, eta_phi=ep, eta_total=ev + ep,
                             eta_total_over_b=(ev + ep)/bM, eta_vec_LL=ev_LL, eta_vec_finite=ev - ev_LL,
                             L_w=Lw, phi_intercept_32pi2=32*np.pi**2*ep - np.log(mu0**2/sigma_of(w, 'a4')),
                             eta_vec_DRbar=eta_vec(w, mu0, 1.5), eta_phi_heatkernel=eta_phi(w, mu0, aos, 'hk'),
                             LL_total_43=43*Lw/(512*np.pi**2)))
            print('Q2 case', rows[-1], flush=True)
show('Q2 cases (mass units; b = 1/(8 g^2))', rows)
crit_a = all(r['eta_total'] > 0 for r in rows)
check('Q2 decision criterion (a): eta_total > 0 in all 12 cases (MS-bar)', crit_a,
      f"min {min(r['eta_total'] for r in rows):.6e}")
show('Q2 variant signs: DR-bar vector constant, heat-kernel sigma (all cases)',
     dict(DRbar_all_positive=all(r['eta_vec_DRbar'] + r['eta_phi'] > 0 for r in rows),
          heat_kernel_all_positive=all(r['eta_vec'] + r['eta_phi_heatkernel'] > 0 for r in rows)))

# ---------------- profiles V(delta) and monotonicity ----------------
prof = {}; mono = True
for wl, w in WREAD.items():
    for ml, mu0 in MU0.items():
        for aos in (0.0, 1.0):
            s = sigma_of(w, 'a4')
            vals = [4*((Vvec(d, w, mu0) + V_phi_ms(w, s, aos*s, mu0, d)) - (Vvec(0.0, w, mu0) + V_phi_ms(w, s, aos*s, mu0, 0.0)))/w**4
                    for d in DGRID]
            inc = all(vals[i+1] > vals[i] for i in range(len(vals) - 1))
            mono &= inc
            prof[f'{wl} | {ml} | a/sigma={aos}'] = dict(profile=vals, increasing=inc)
show('Q2 profiles 4[V(delta) - V(0)]/w^4 (vec + phi)', prof)
check('Q2 V_total(delta) strictly increasing on the delta grid in all 12 cases (D5 is the orbit minimum)', mono)

# ---------------- the pieces at mu0 = Lambda, w = M_N, a = 0 ----------------
w = WREAD['M_N']; mu0 = 1.0; tabs = np.log(mu0/w)
eta_legs_LL = -48*GSQ*bM*tabs/PI16          # renormalised, fixed norm, spectral Q = b (O2-O3), at mu = w
Qwin = (1 - 7*1.07/8)*bM
pieces = dict(vec=eta_vec(w, mu0), phi=eta_phi(w, mu0, 0.0), split_LL_Qb=-eta_legs_LL, legs_LL_Qb=eta_legs_LL,
              split_plus_legs=0.0, F=0.0, H=0.0)
show('Q2 pieces at mu0 = Lambda, w = M_N, a = 0 (vacuum bookkeeping; split and legs as leading log at mu = w, Q = b)',
     dict(pieces=pieces, over_b={k: v/bM for k, v in pieces.items()}, t_abs=tabs,
          ranking=sorted(pieces, key=lambda k: -abs(pieces[k]))))

# ---------------- Q4 diagnostics ----------------
diag = {}
for wl, w in WREAD.items():
    tabs = np.log(1.0/w)
    ev = eta_vec(w, 1.0); ep0 = eta_phi(w, 1.0, 0.0); ep1 = eta_phi(w, 1.0, 1.0)
    for Qlab, Q in (('Q = b (spectral)', bM), ('Q = window (c = 1.07 b)', Qwin)):
        legs = -48*GSQ*Q*tabs/PI16
        diag[f'{wl} | {Qlab}'] = dict(eta_legs_LL=legs, eta_split_LL=-legs,
                                      renormalised_fixed_norm_total_a0=ev + ep0 + legs, renormalised_fixed_norm_total_a1=ev + ep1 + legs,
                                      bare_total_a0=ev + ep0, vacuum_total_a0=ev + ep0 + legs - legs)
# cutoff reading: eta_gauge,cutoff + eta_phi(P1 hard cutoff)
mp.mp.dps = 40
def gP1(m2):
    m2 = mp.mpf(m2); U = mp.mpf(1)
    def F(v): return v*v*mp.log(v)/2 - v*v/4 - m2*(v*mp.log(v) - v) if v > 0 else mp.mpf(0)
    return (F(U + m2) - F(m2))/(32*mp.pi**2)
def eta_phi_P1(w, aos):
    s = mp.mpf(w)**2/2; a = aos*s
    VE = 4*(2*gP1(a + s/2)); VD = 4*(gP1(a + s) + gP1(a))
    return float(4*(VE - VD)/mp.mpf(w)**4)
for wl, w in WREAD.items():
    eg = -3/(32*np.pi**2*w**2)
    diag[f'{wl} | cutoff reading'] = dict(eta_gauge_cutoff=eg, eta_phi_P1_a0=eta_phi_P1(w, 0.0), eta_phi_P1_a1=eta_phi_P1(w, 1.0),
                                          total_a0=eg + eta_phi_P1(w, 0.0), eta_gauge_over_b=eg/bM)
show('Q4 diagnostics (reported, not deciding)', diag)
check('Q4 cross-check: P1 eta_phi at Test M, a = 0, equals the bidoublet NOTE value 0.0133 (3 digits; s_a4 here, s_hk there)',
      abs(eta_phi_P1(WREAD['M_N'], 0.0) - 0.0133) < 6e-4, eta_phi_P1(WREAD['M_N'], 0.0))
check('Q4 cross-check: eta_phi(S1b, a = 0, heat-kernel s) at Test M equals the bidoublet NOTE 0.0164 (3 digits)',
      abs(eta_phi(WREAD['M_N'], 1.0, 0.0, 'hk') - 0.0164) < 6e-5, eta_phi(WREAD['M_N'], 1.0, 0.0, 'hk'))

npass = sum(c['ok'] for c in OUT['checks']); ntot = len(OUT['checks'])
show('SUMMARY', f'{npass}/{ntot} checks pass; elapsed {round(time.time()-T0, 1)} s')
print('DONE', flush=True)
