"""Referee 2, check A: the chi2 5.93 point, evaluated with independent code; gradient, rank, edges, Yukawas."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import r2_own as O
import pta2_models as A
import numpy as np
T = O.T
np.set_printoptions(linewidth=200, precision=5)
ph = [json.loads(l) for l in open(HERE.parent / 'pta2_posthoc.jsonl')]
ref = json.loads(open(HERE.parent / 'referee' / 'ref8_polish_jobs.jsonl').readline())
vals, sig, d60 = O.data('NO')
names = T.OBS_NAMES


def J_of(fun, p, hrel=1e-6):
    J = np.zeros((18, len(p)))
    for k in range(len(p)):
        hk = hrel * max(1.0, abs(p[k])); pp = p.copy(); pm = p.copy(); pp[k] += hk; pm[k] -= hk
        J[:, k] = (fun(pp)[:18] - fun(pm)[:18]) / (2 * hk)
    return J


def show(tag, x, vals, sig, d, scales='programme'):
    p = O.from_engine(x)
    b = O.build(p, scales=scales)
    R = O.resid(p, vals, sig, scales=scales)
    c2 = float(np.sum(R[:18] ** 2))
    model = A.SignModel(premise='HA', form='V2', signs=(1, 1, -1), sII=-1.0, scales=scales)
    dd = dict(d); dd['vals'], dd['sig'] = vals, sig
    Re = T.residuals_batch(model, np.asarray(x)[None, :], dd)[0]
    print(f'\n=== {tag}')
    print(f'  own chi2 {c2:.6f}   engine chi2 {float(np.sum(Re[:18]**2)):.6f}   max |pull diff| '
          f'{np.max(np.abs(R[:18]-Re[:18])):.2e}  viol own {b["viol"]:.1e} engine {Re[18]/1000:.1e}')
    print('  H diag', b['h'], '\n  F diag', b['f'], "\n  G' (01,02,12)", b['g'])
    print(f"  r {b['r']:.5g} s {b['s']:.5g} t_u {b['tu']:.5g} t_e {b['te']:.5g} t_D {b['tD']:.5g}")
    print(f"  v126 {b['v126']:.6g} window {b['win']}  v_t {b['vt']:.12g} band {O.VT_BAND}  z_v {p[14]:.4f} z_t {p[15]:.4f}")
    print(f"  cI {b['cI']:.4g} cII {b['cII']:.4g}; v_t/band_lo - 1 = {b['vt']/O.VT_BAND[0]-1:.2e}; "
          f"|cII|/CII_FREE_lo - 1 = {abs(b['cII'])/O.CII_FREE[0]-1:.2e}")
    print('  pulls:', ', '.join(f'{n} {v:+.3f}' for n, v in sorted(zip(names, R[:18]), key=lambda t: -abs(t[1]))[:8]))
    obs, ext = O.observables(b)
    RK = d['run']['R_kappa']
    print(f"  delta_PMNS {math.degrees(ext['dpmns']):.2f} deg; m_nu (eV, low) {(ext['mnu']/RK*1e9)}")
    span = O.UB - O.LB
    nb = [(k, round(float((p[k]-O.LB[k])/span[k]), 5)) for k in range(16)
          if min(p[k]-O.LB[k], O.UB[k]-p[k]) < 0.02*span[k]]
    print('  coordinates within 2 % of a box bound (index, fractional position):', nb)
    f16 = lambda q: O.resid(q, vals, sig, scales=scales)
    J = J_of(f16, p)
    grad = 2 * J.T @ R[:18]
    sv = np.linalg.svd(J, compute_uv=False)
    print('  gradient of chi2 in the 16 coordinates:', grad)
    print('  singular values of the 18x16 Jacobian:', sv)
    print(f"  column norm of z_t: {np.linalg.norm(J[:,15]):.3e}; of z_v: {np.linalg.norm(J[:,14]):.3e}")
    if scales == 'programme':
        def f2(q):
            return O.resid(np.append(q[:15], 0.0), vals, sig, scales=scales, vt_direct=math.exp(q[15]))
        q = np.append(p[:15], math.log(b['vt']))
        J2 = J_of(f2, q)
        g2 = 2 * J2.T @ R[:18]
        print(f"  with ln v_t as the coordinate: d chi2 / d ln v_t = {g2[15]:+.4f} "
              f"(positive: chi2 would fall if v_t went BELOW the band)")
        print('  singular values, 16 coordinates with ln v_t:', np.linalg.svd(J2, compute_uv=False))
        print('  singular values, 15 coordinates (v_t fixed at the edge):', np.linalg.svd(J2[:, :15], compute_uv=False))
        print(f"  |grad chi2| in the 15 free coordinates {np.linalg.norm(g2[:15]):.2e}")
        def chi(qq):
            return float(np.sum(f2(qq)[:18] ** 2))
        n = 15; Hf = np.zeros((n, n)); st = 2e-4
        for i in range(n):
            for j in range(i, n):
                ei = np.zeros(16); ej = np.zeros(16); ei[i] = st; ej[j] = st
                Hf[i, j] = Hf[j, i] = (chi(q+ei+ej) - chi(q+ei-ej) - chi(q-ei+ej) + chi(q-ei-ej)) / (4*st*st)
        evf = np.linalg.eigvalsh(Hf)
        print('  eigenvalues of the finite-difference Hessian of chi2 (15 coords):', evf)
        print('  eigenvalues of the Gauss-Newton Hessian 2 J^T J (15 coords):', np.linalg.eigvalsh(2*J2[:, :15].T@J2[:, :15]))
        print(f"  all positive: {bool(np.all(evf > 0))}; condition number {evf[-1]/abs(evf[0]):.3e}")
    Md, Me, Mu, MD = b['Md'], b['Me'], b['Mu'], b['MD']
    r, s, v126 = b['r'], b['s'], b['v126']
    Ad, Bd = (3*Md+Me)/4, (Md-Me)/4
    Au, Bu = (3*Mu+MD)/4, (Mu-MD)/4
    room = T.VH**2 - v126**2*(1+(r*s)**2)
    s1 = lambda M: float(np.linalg.svd(M, compute_uv=False)[0])
    if room > 0:
        kd = math.sqrt(room/(1+r*r))
        Y = (r*Au-Ad)/(kd*(r*r-1)); Yt = (r*Ad-Au)/(kd*(r*r-1)); rs = r*s
        S = (rs*Bu-Bd)/(v126*(rs*rs-1)); St = (rs*Bd-Bu)/(v126*(rs*rs-1))
        print(f"  Yukawas (largest s.v.): Y {s1(Y):.3f} Yt {s1(Yt):.3f} S {s1(S):.3f} St {s1(St):.3f} Majorana F/v126 "
              f"{s1(b['F'])/v126:.3f}; k_d {kd:.3f}; bound {T.YUK_PERT:.3f}")
    else:
        print('  no VEV completion: room', room)
    print(f"  Hermiticity: max|M-M^dag| {max(np.abs(M-M.conj().T).max() for M in (Md,Mu,Me,MD)):.1e}; "
          f"arg det(Mu) det(Md) = {np.angle(np.linalg.det(Mu)*np.linalg.det(Md)):.6f}")
    Mh = np.sort(np.abs(b['f'])) / b['cI']
    nII = np.linalg.norm(b['cII']*b['F']); nI = np.linalg.norm(b['ml']-b['cII']*b['F'])
    print('  heavy masses GeV', Mh, '; type-II norm share', nII/(nII+nI))
    return p


show('referee-1 stored point (ref8 record 1), record windows, NuFIT 6.0', ref['x'], vals, sig, d60)
show('P1 record windows 6.0 (posthoc rec 0)', ph[0]['x'], vals, sig, d60)
v61, s61, _ = O.data('NO', (0.3088, 0.0067))
show('P1 record windows theta12 6.1 (posthoc rec 2)', ph[2]['x'], v61, s61, d60)
show('P1 free scales 6.0 (posthoc rec 1)', ph[1]['x'], vals, sig, d60, scales='free')
show('P1 free scales 6.1 (posthoc rec 3)', ph[3]['x'], v61, s61, d60, scales='free')
R = O.resid(O.from_engine(ph[0]['x']), v61, s61)
print('\n6.0 point against the 6.1 theta12 datum, no refit: chi2 %.4f, s12sq pull %.3f' % (np.sum(R[:18]**2), R[13]))
k = names.index('s12sq')
print('datum 6.0:', vals[k], sig[k], ' datum 6.1:', v61[k], s61[k], ' others identical:',
      bool(np.all(np.delete(vals, k) == np.delete(v61, k)) and np.all(np.delete(sig, k) == np.delete(s61, k))))
R = O.resid(O.from_engine(ref['x']), vals, sig, sII=+1.0); print('same coordinates, sII=+1: chi2 %.1f' % np.sum(R[:18]**2))
p = O.from_engine(ref['x']); q = p.copy()
q[[0, 2]] = p[[2, 0]]; q[[3, 5]] = p[[5, 3]]
q[6], q[7], q[8] = -p[8], -p[7], -p[6]
R = O.resid(q, vals, sig, signs=(-1, 1, 1)); print('families 0<->2 relabelled, signs (-,+,+): chi2 %.6f' % np.sum(R[:18]**2))
q = p.copy(); q[3:9] = -p[3:9]
R = O.resid(q, vals, sig, signs=(-1, -1, 1)); print('overall sign flipped, signs (-,-,+): chi2 %.6f' % np.sum(R[:18]**2))
q = p.copy(); q[12:14] = -p[12:14]
b = O.build(q); obs, ext = O.observables(b); R = O.resid(q, vals, sig)
print('lepton mirror (t_e,t_D -> -t_e,-t_D): chi2 %.6f, delta_PMNS %.2f' % (np.sum(R[:18]**2), math.degrees(ext['dpmns'])))
# frozen best of class (++-,-1): which sector is it in?
fr = [json.loads(l) for l in open(HERE.parent / 'pta2_jobs.jsonl')]
for q in fr:
    if q['stage'] == 2 and q['ordering'] == 'NO' and q['cls'] == 1:
        pp = O.from_engine(q['x']); bb = O.build(pp); RR = O.resid(pp, vals, sig)
        print(f"frozen {q['tag']}: engine chi2 {q['chi2']:.4f} own {np.sum(RR[:18]**2):.4f}; H {bb['h']}; F {bb['f']}; G' {bb['g']}; "
              f"r {bb['r']:.4g} s {bb['s']:.4g} tu {bb['tu']:.4g} te {bb['te']:.4g} tD {bb['tD']:.4g} vt/lo {bb['vt']/O.VT_BAND[0]:.4f}")
