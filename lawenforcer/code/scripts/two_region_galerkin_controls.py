"""two_region_galerkin_controls.py -- engine validation (protocol sec. 3: C1, C2, C3, internal C4) and exact-symmetry
demonstrations for the frozen two-region protocol.  Agent tag: galerkin.  Run with python -B.
Log: results/two_region_galerkin_controls_runN_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import time
import numpy as np
from two_region_galerkin_engine import *

TS = (0.3, 1.0, 3.0)
tau_x = np.array([[0, 1], [1, 0]], complex)

def rel(a, b, floor=1e-12):
    return abs(a - b)/max(abs(b), floor)

def fmt(d):
    return ' '.join(f'{v: .10f}' for v in d)

def section(s):
    print('\n' + '='*110 + '\n' + s + '\n' + '='*110, flush=True)

if __name__ == '__main__':
    T0 = time.time()
    verdict = {}
    # ------------------------------------------------------------------------------------------------------
    section('S0. finite-space conventions: equality with notes/.../stage3/b_common.py; legitimacy of the outside units')
    sys.path.insert(0, str(_REPO / "code/studies/missing_ingredients_2026-09-22/working/stage3"))
    import b_common as bc
    rng = np.random.default_rng(7)
    Xr = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))
    Hr = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hr = Hr + Hr.T
    phr = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
    print('composite equal:', np.abs(bc.composite(Xr) - composite(Xr)).max(),
          ' DE equal:', np.abs(bc.DE(phr, Hr) - DE(phr, Hr)).max(),
          ' GAMMA_F equal:', np.abs(bc.GAMMA_F - GAMMA_F).max(), ' JF equal:', np.abs(bc.JF_conj(DE(phr, Hr)) - JF_conj(DE(phr, Hr))).max())
    U = haar_unitary(8, rng)
    for name, P in (('P_a', P_a()), ('P_a(U)', P_aU(U)), ('P_b', P_b()), ('P_c', P_c()), ('P_even (control)', P_even())):
        h, g, j = legit(P)
        print(f'  {name:18s} herm err {h:.1e}  gamma_F-odd err {g:.1e}  [J_F,P] err {j:.1e}   spectrum |P|: {np.unique(np.round(np.abs(np.linalg.eigvalsh(P)), 6))}')
    print('  (P_even = 1_32 is gamma_F-EVEN: the doubled-space chiral-bag parent, a control only)')

    # ------------------------------------------------------------------------------------------------------
    section('C1. chiral-bag half-line boundary trace, chi_F = 1: per active pair 1 - e^{-t lam^2} (heat); F3(0) - F3(t lam^2) (smooth step)')
    ok1 = True
    L = 12.0
    for lam in (0.7, 1.5):
        DF = lam*tau_x
        for fine in (1.0, 1.3):
            mesh = make_mesh(L, lam, fine=fine)
            for chi_name, chiF in (('active chi_F=1', np.eye(2, dtype=complex)), ('inert chi_F=diag(1,-1)', np.diag([1, -1]).astype(complex))):
                lev = galerkin_dirac(mesh, [DF]*mesh.ne, bc='bag', chiF=chiF)
                out_h, out_s = [], []
                for t in TS:
                    for cut, store in ((HEAT, out_h), (SSTEP, out_s)):
                        tr = trace_from_levels(lev, t, cut)
                        # bulk density per unit length (2 components x 2 finite eigenvalues): 1D weight F3 integrated over k
                        # int dk/2pi F3(t(k^2+lam^2)) computed by quadrature
                        from scipy.integrate import quad
                        rho = 2*sum(quad(lambda k: cut.F3(t*(k*k + lam*lam))/np.pi, 0, np.inf)[0] for _ in (0, 1))
                        store.append(0.5*(tr - 2*L*rho))
                exh = [1 - np.exp(-t*lam*lam) for t in TS] if chi_name.startswith('active') else [0, 0, 0]
                exs = [SSTEP.F3(0) - SSTEP.F3(t*lam*lam) for t in TS] if chi_name.startswith('active') else [0, 0, 0]
                eh = max(abs(a - b) for a, b in zip(out_h, exh)); es = max(abs(a - b) for a, b in zip(out_s[:2], exs[:2]))
                ok1 &= eh < 1e-6
                print(f'  lam={lam} fine={fine} {chi_name:24s} heat b = {fmt(out_h)}  exact {fmt(exh)}  |err| {eh:.1e};  smooth(t<=1) err {es:.1e}')
    print('  referee r1 (lam=0.7): 0.136706 0.387374 0.770075 ; (lam=1.5): 0.490844 0.894601 0.998829')
    # Gamma-even outside through the SAME step pipeline, M -> infinity (this is the doubled-space chiral bag):
    print('\n  Gamma-even outside (P = 1) through the step pipeline, O2, 2x2 D_in = 0.7 tau_x; expected limit 1 - e^{-t lam^2}:')
    lam = 0.7
    Din = lam*tau_x
    for M in (10.0, 30.0, 100.0, 300.0):
        r = jost_trace(Din, M*np.eye(2, dtype=complex), TS, cutoffs=(HEAT,), N=48)
        print(f'    M={M:6.0f}: I = {fmt([r[(HEAT.name, t)] for t in TS])}')
    rinf = jost_trace(Din, None, TS, cutoffs=(HEAT, SSTEP), N=48, Minf_sign=np.eye(2, dtype=complex))
    e_inf = max(abs(rinf[(HEAT.name, t)] - (1 - np.exp(-t*lam*lam))) for t in TS)
    e_inf_s = max(abs(rinf[(SSTEP.name, t)] - (SSTEP.F3(0) - SSTEP.F3(t*lam*lam))) for t in TS)
    print(f'    M=inf (induced-BC formula): {fmt([rinf[(HEAT.name, t)] for t in TS])}  |err vs 1-e^(-t lam^2)| {e_inf:.1e}; smooth |err| {e_inf_s:.1e}')
    rg = galerkin_interface(Din, 30*np.eye(2, dtype=complex), 8.0, TS, cutoffs=(HEAT,))
    rj = jost_trace(Din, 30*np.eye(2, dtype=complex), TS, cutoffs=(HEAT,), N=48)
    print(f'    Galerkin M=30: {fmt([rg[(HEAT.name, t)] for t in TS])}   Jost M=30: {fmt([rj[(HEAT.name, t)] for t in TS])}')
    ok1 &= e_inf < 1e-9
    verdict['C1'] = ok1
    print('  C1:', 'PASS' if ok1 else 'FAIL', flush=True)

    # ------------------------------------------------------------------------------------------------------
    section('C2. commuting 2x2 steps m1 -> m2 (incl. m1 m2 < 0, Jackiw-Rebbi): Galerkin vs exact scattering + bound states')
    print('  exact: I = 2 [I_s(g = m2 - m1) + I_s(g = m1 - m2)],  I_s = sum_b w(E_b) - (w(m1^2)+w(m2^2))/4 + (1/pi) w(a)Th(a) + (1/pi) int w\'(E) Th(E) dE')
    ok2 = True
    worst = 0.0
    cases = [(0.7, 1.9), (0.7, -1.9), (1.0, -1.0), (0.0, 3.0), (-0.5, 3.0), (1.0, 10.0), (1.0, -10.0), (1.0, 30.0), (1.0, -30.0), (0.3, 0.31)]
    for (m1, m2) in cases:
        Lh = 8.0
        rg = galerkin_interface(m1*tau_x, m2*tau_x, Lh, TS, cutoffs=(HEAT, SSTEP))
        rg16 = galerkin_interface(m1*tau_x, m2*tau_x, 16.0, (3.0,), cutoffs=(SSTEP,))
        rj = jost_trace(m1*tau_x, m2*tau_x, TS, cutoffs=(HEAT, SSTEP), N=48)
        for cut in (HEAT, SSTEP):
            ex = []; nb = None
            for t in TS:
                v, b = dirac2x2_exact(m1, m2, t, cut); ex.append(v); nb = b
            g = [rg[(cut.name, t)] for t in TS]
            if cut is SSTEP:
                g[2] = rg16[(cut.name, 3.0)]
            j = [rj[(cut.name, t)] for t in TS]
            er = max(rel(a, b) for a, b in zip(g, ex)); ej = max(rel(a, b) for a, b in zip(j, ex))
            worst = max(worst, er)
            ok2 &= er < 1e-4
            print(f'  ({m1:+.2f} -> {m2:+.2f}) {cut.name[:11]:11s} exact {fmt(ex)}  Galerkin rel.err {er:.1e}  Jost rel.err {ej:.1e}  bound states E^2 = {np.round(nb, 12)}')
    print(f'  worst Galerkin relative error {worst:.1e} (smooth step t=3 evaluated at L = 16; see C3 for L-dependence)')
    print('  analytic M->inf limit per pair (inside m, outside +-M): same sign erfc(m sqrt t) - e^{-t m^2};  opposite 2 - erfc(m sqrt t) - e^{-t m^2}')
    for sgnM in (1, -1):
        for t in TS:
            vals = [dirac2x2_exact(1.0, sgnM*M, t)[0] for M in (10.0, 30.0, 100.0, 1000.0)]
            lim = (erfc(np.sqrt(t)) - np.exp(-t)) if sgnM > 0 else (2 - erfc(np.sqrt(t)) - np.exp(-t))
            print(f'    m=1, sign {sgnM:+d}, t={t}: M=10,30,100,1000 -> {fmt(vals)}   limit {lim: .10f}')
    verdict['C2'] = ok2
    print('  C2:', 'PASS' if ok2 else 'FAIL', flush=True)

    # ------------------------------------------------------------------------------------------------------
    section('C3. no step (M = 0 in O1) gives I = 0; L-independence (L = 8, 12, 16); outer-BC independence')
    ok3 = True
    rng = np.random.default_rng(11)
    H1 = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); H1 = normH(H1 + H1.T)
    Din = DE(np.zeros((2, 2)), H1)
    t0 = time.time()
    r0 = galerkin_interface(Din, Din + 0.0*P_a(), 8.0, TS, cutoffs=(HEAT, SSTEP), both_sectors=False)
    rj0 = jost_trace(Din, Din + 0.0*P_a(), TS, cutoffs=(HEAT, SSTEP), N=48)
    m0 = max(abs(v) for v in r0.values()); mj0 = max(abs(v) for v in rj0.values())
    print(f'  full 32-channel Galerkin, random H_in, O1 with M = 0: max |I| = {m0:.1e}   (Jost: {mj0:.1e})   [{time.time()-t0:.0f}s]')
    # run1 used mj0 < 1e-12, which the Talbot round-off floor (~1e-11, amplification e^{0.17 N} at N = 48) does not meet;
    # 'zero to numerical precision' is tested against that floor from run2 on
    ok3 &= m0 < 1e-8 and mj0 < 1e-10
    # L-independence
    print('  L-dependence, 2x2 step 0.7 -> -1.9 (Jackiw-Rebbi), heat and smooth step:')
    for Lx in (8.0, 12.0, 16.0):
        r = galerkin_interface(0.7*tau_x, -1.9*tau_x, Lx, TS, cutoffs=(HEAT, SSTEP))
        print(f'    L={Lx:4.0f}: heat {fmt([r[(HEAT.name, t)] for t in TS])}   smooth {fmt([r[(SSTEP.name, t)] for t in TS])}')
    rj = jost_trace(0.7*tau_x, -1.9*tau_x, TS, cutoffs=(HEAT, SSTEP), N=48)
    print(f'    L=inf (Jost): heat {fmt([rj[(HEAT.name, t)] for t in TS])}   smooth {fmt([rj[(SSTEP.name, t)] for t in TS])}')
    U = haar_unitary(8, np.random.default_rng(3))
    Hnu = composite(cone_X(1.0, 0.0))
    Din = DE(np.zeros((2, 2)), Hnu); Dout = Din + 10*P_aU(U)
    print('  L-dependence, non-commuting: H_in = nu_R nu_R, outside P_a(U) random U, O1, M = 10:')
    Ls = {}
    for Lx in (8.0, 12.0, 16.0):
        t0 = time.time()
        r, info = galerkin_interface_blocked(Din, Dout, Lx, TS, cutoffs=(HEAT, SSTEP), verbose=True)
        Ls[Lx] = r
        print(f'    L={Lx:4.0f}: heat {fmt([r[(HEAT.name, t)] for t in TS])}   smooth {fmt([r[(SSTEP.name, t)] for t in TS])}  blocks run {[b for b in info if b[1]=="run"]} [{time.time()-t0:.0f}s]', flush=True)
    rj = jost_trace(Din, Dout, TS, cutoffs=(HEAT, SSTEP), N=48)
    print(f'    L=inf (Jost): heat {fmt([rj[(HEAT.name, t)] for t in TS])}   smooth {fmt([rj[(SSTEP.name, t)] for t in TS])}')
    dL = max(abs(Ls[a][(HEAT.name, t)] - Ls[16.0][(HEAT.name, t)]) for a in (8.0, 12.0) for t in TS)
    dLs = max(abs(Ls[a][(SSTEP.name, t)] - Ls[16.0][(SSTEP.name, t)]) for a in (12.0,) for t in TS)
    print(f'    max |I(L) - I(16)|: heat (L=8,12) {dL:.1e};  smooth step (L=12) {dLs:.1e}  (smooth t=3 at L=8 has e^(-L^2/(4t)) leakage)')
    ok3 &= dL < 1e-6 and dLs < 1e-4
    # outer BC independence (chiral bag chi_F = 1 at both ends vs Dirichlet), full Dirac form, 2x2 step
    print('  outer-BC independence, full 4-component Dirac form, 2x2 step 0.7 -> -1.9, L = 8, heat:')
    for bcn in ('dirichlet', 'bag'):
        vals = []
        mesh = make_mesh(8.0, 1.9)
        Dl = [0.7*tau_x if mesh.x[e + 1] <= 0 else -1.9*tau_x for e in range(mesh.ne)]
        l_step = galerkin_dirac(mesh, Dl, bc=bcn)
        l_in = galerkin_dirac(mesh, [0.7*tau_x]*mesh.ne, bc=bcn)
        l_out = galerkin_dirac(mesh, [-1.9*tau_x]*mesh.ne, bc=bcn)
        for t in TS:
            vals.append(trace_from_levels(l_step, t) - 0.5*trace_from_levels(l_in, t) - 0.5*trace_from_levels(l_out, t))
        print(f'    outer BC {bcn:9s}: I = {fmt(vals)}')
    verdict['C3'] = ok3
    print('  C3:', 'PASS' if ok3 else 'FAIL', flush=True)

    # ------------------------------------------------------------------------------------------------------
    section('C4 (internal). two independent engines (Galerkin eigenvalues vs Jost determinant/Talbot) on non-commuting configurations')
    ok4 = True
    rng = np.random.default_rng(21)
    Hrand = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hrand = normH(Hrand + Hrand.T)
    w = np.zeros(8, complex); w[0] = 1; w[3] = 1j; w = w/np.linalg.norm(w)      # (e_(0,0) + i e_(1,1))/sqrt2: entangled
    Hent = np.outer(w, w)
    Hcone = cone_point(0.5, phi=0.7, beta=0.3)
    U = haar_unitary(8, np.random.default_rng(5))
    configs = [
        ('P_a   O2 M=10  random H', DE(0*np.eye(2), Hrand), 10*P_a()),
        ('P_a(U) O1 M=30 nu_R nu_R', DE(0*np.eye(2), composite(cone_X(1, 0))), DE(0*np.eye(2), composite(cone_X(1, 0))) + 30*P_aU(U)),
        ('P_b   O2 M=10  entangled', DE(0*np.eye(2), Hent), 10*P_b()),
        ('P_c   O1 M=3   cone(0.5,.7,.3)', DE(0*np.eye(2), Hcone), DE(0*np.eye(2), Hcone) + 3*P_c()),
        ('P_c   O2 M=30  random H', DE(0*np.eye(2), Hrand), 30*P_c()),
    ]
    for name, Din, Dout in configs:
        t0 = time.time()
        rg, info = galerkin_interface_blocked(Din, Dout, 8.0, TS, cutoffs=(HEAT, SSTEP), verbose=True)
        rg2 = galerkin_interface_blocked(Din, Dout, 8.0, TS, cutoffs=(HEAT, SSTEP), fine=1.25)
        rj = jost_trace(Din, Dout, TS, cutoffs=(HEAT, SSTEP), N=48)
        rj2 = jost_trace(Din, Dout, TS, cutoffs=(HEAT, SSTEP), N=40)
        comm = np.abs(Din @ Dout - Dout @ Din).max()
        eh = max(rel(rg[(HEAT.name, t)], rj[(HEAT.name, t)]) for t in TS)
        es = max(rel(rg[(SSTEP.name, t)], rj[(SSTEP.name, t)]) for t in TS[:2])
        eg = max(abs(rg[k] - rg2[k]) for k in rg if not (k[0] == SSTEP.name and k[1] == 3.0))
        ejj = max(abs(rj[k] - rj2[k]) for k in rj)
        ok4 &= eh < 1e-3 and es < 1e-3
        print(f'  {name:32s} ||[Din,Dout]|| = {comm:.2f}  blocks {sorted([b[0] for b in info if b[1]=="run"])}')
        print(f'      Jost  heat {fmt([rj[(HEAT.name, t)] for t in TS])}  smooth {fmt([rj[(SSTEP.name, t)] for t in TS])}')
        print(f'      Galk  heat {fmt([rg[(HEAT.name, t)] for t in TS])}  smooth {fmt([rg[(SSTEP.name, t)] for t in TS])}')
        print(f'      rel.diff heat {eh:.1e}, smooth(t<=1) {es:.1e};  Galerkin p-refinement |diff| {eg:.1e};  Jost N=40 vs 48 |diff| {ejj:.1e}  [{time.time()-t0:.0f}s]', flush=True)
    verdict['C4int'] = ok4
    print('  C4 (internal, two engines of this agent):', 'PASS' if ok4 else 'FAIL', flush=True)

    # ------------------------------------------------------------------------------------------------------
    section('S. exact symmetries of W (proved in the report; numerical demonstration, Jost engine, t = 1, M = 10, O2 unless stated)')
    rng = np.random.default_rng(99)
    def Wj(Hin, Dout_fn, t=1.0, variant='O2', M=10.0, cut=HEAT):
        Din = DE(0*np.eye(2), Hin)
        Dout = M*Dout_fn() if variant == 'O2' else Din + M*Dout_fn()
        return jost_trace(Din, Dout, (t,), cutoffs=(cut,), N=48)[(cut.name, t)]
    Hprod = composite(cone_X(1, 0))
    wr = np.zeros(8); wr[0] = 1; wr[3] = 1; wr /= np.sqrt(2)
    Hent_real = np.outer(wr, wr).astype(complex)
    wc = np.zeros(8, complex); wc[0] = 1; wc[3] = 1j; wc /= np.sqrt(2)
    Hent_cplx = np.outer(wc, wc)
    g = haar_unitary(8, rng)
    O = np.linalg.qr(rng.normal(size=(8, 8)))[0].astype(complex)
    for variant in ('O2', 'O1'):
        print(f'  variant {variant}:')
        print(f'   S1 P_b, U(8)_diag:   W(prod) = {Wj(Hprod, P_b, variant=variant): .12f}  W(entangled real) = {Wj(Hent_real, P_b, variant=variant): .12f}'
              f'  W(entangled cplx) = {Wj(Hent_cplx, P_b, variant=variant): .12f}  W(g H_rand g^T) - W(H_rand) = {Wj(g@Hrand@g.T, P_b, variant=variant) - Wj(Hrand, P_b, variant=variant): .1e}')
        print(f'   S2 P_a, O(8):        W(prod) = {Wj(Hprod, P_a, variant=variant): .12f}  W(entangled real) = {Wj(Hent_real, P_a, variant=variant): .12f}'
              f'  W(entangled cplx) = {Wj(Hent_cplx, P_a, variant=variant): .12f}  W(O H O^T) - W(H) = {Wj(O@Hrand@O.T, P_a, variant=variant) - Wj(Hrand, P_a, variant=variant): .1e}')
        print(f'   S2 P_c, O(8):        W(prod) = {Wj(Hprod, P_c, variant=variant): .12f}  W(entangled real) = {Wj(Hent_real, P_c, variant=variant): .12f}'
              f'  W(entangled cplx) = {Wj(Hent_cplx, P_c, variant=variant): .12f}  W(O H O^T) - W(H) = {Wj(O@Hrand@O.T, P_c, variant=variant) - Wj(Hrand, P_c, variant=variant): .1e}')
        Uu = haar_unitary(8, rng)
        lhs = Wj(Hprod, lambda: P_aU(Uu), variant=variant)
        Ui = np.linalg.inv(Uu)
        rhs = Wj(Ui@Hprod@Ui.T, P_a, variant=variant)
        print(f'   S3 P_a(U) covariance: W_(P_a(U))(H) - W_(P_a)(U^-1 H U^-T) = {lhs - rhs: .1e}')
    # gamma_F sector equality
    Din = DE(0*np.eye(2), Hrand); Dout = Din + 3*P_c()
    s, wg = talbot_nodes(1.0, 48)
    Rp = jost_resolvent(Din, Dout, s, sectors=(1,)); Rm = jost_resolvent(Din, Dout, s, sectors=(-1,))
    print(f'   S4 gamma_F: max |R_+(s) - R_-(s)| on the contour = {np.abs(Rp - Rm).max():.1e} (P_c, O1, M=3, random H)')
    Rp = jost_resolvent(Din, Din + 3*P_even(), s, sectors=(1,)); Rm = jost_resolvent(Din, Din + 3*P_even(), s, sectors=(-1,))
    print(f'      (Gamma-even control P = 1: max |R_+ - R_-| = {np.abs(Rp - Rm).max():.2e}: sectors differ, both computed)')
    # Galerkin demonstration of S1 (product vs entangled for P_b) and S2 (P_a)
    for nm, Pf in (('P_b', P_b), ('P_a', P_a)):
        vals = []
        for Hh in (Hprod, Hent_real):
            r = galerkin_interface_blocked(DE(0*np.eye(2), Hh), 10*Pf(), 8.0, TS, cutoffs=(HEAT,))
            vals.append([r[(HEAT.name, t)] for t in TS])
        print(f'   Galerkin {nm} O2 M=10: I(prod) = {fmt(vals[0])}   I(entangled real) = {fmt(vals[1])}   max|diff| = {np.max(np.abs(np.array(vals[0]) - np.array(vals[1]))):.1e}')
    print('\nSUMMARY:', verdict, f'  total time {time.time()-T0:.0f}s')
