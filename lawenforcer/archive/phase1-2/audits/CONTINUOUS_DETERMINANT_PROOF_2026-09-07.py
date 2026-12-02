#!/usr/bin/env python3
"""Exact Card checks for the continuous v2 lepton determinant theorem.

The proof is in the accompanying markdown note. Its constants come from
exact rational matrix-entry bounds and elementary inequalities, never from
sampled determinant maxima. Optional high-precision point checks validate
the algebraic transcription only. The principal theorem is uniform on the
exact declared large-W family, and concerns determinant magnitudes. A weaker
independent fixed-Card Jensen proof is retained as a cross-check.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, localcontext, ROUND_CEILING
from fractions import Fraction as F
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DIAGNOSTIC_PATH = HERE / "GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_CERTIFICATE.py"
OUTPUT_PATH = HERE / "CONTINUOUS_DETERMINANT_PROOF_2026-09-07_RESULT.json"
FAMILY_PINS = {
    'GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json': '23FC9EC3EFDFFB0E4B4C2197DFC5A1E497FC40E7515DFC9F0EA9846B27D7A1DC',
    'GATE761B_NOFIT_LARGE_W_SCALING_FAMILY_CERTIFICATE.py': '45130490F2A3FC5958B90FEE9FE6B1EB6CE9635081A560741C1236AA0FB7FF1A',
}


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest().upper()


def exact_parts(matrix):
    return [[(F.from_float(float(z.real)), F.from_float(float(z.imag)))
             for z in row] for row in matrix]


def matrix_bounds(matrix, hermitian=False):
    a = exact_parts(matrix)
    n, m = len(a), len(a[0])
    ab = [[abs(x) + abs(y) for x, y in row] for row in a]
    rows = [sum(row, F(0)) for row in ab]
    cols = [sum((ab[i][j] for i in range(n)), F(0)) for j in range(m)]
    result = {"operator_norm_upper": max(max(rows), max(cols))}
    if hermitian:
        assert n == m
        assert all(a[i][j] == (a[j][i][0], -a[j][i][1])
                   for i in range(n) for j in range(n)), "exact Hermiticity failed"
        result["eigenvalue_lower"] = min(a[i][i][0] - sum(
            (ab[i][j] for j in range(n) if j != i), F(0)) for i in range(n))
    return result


def exp_lower(x, terms):
    """Positive Taylor partial sum, a rigorous lower bound for exp(x), x>=0."""
    x = F(x)
    assert x >= 0
    term = total = F(1)
    for k in range(1, terms + 1):
        term *= x / k
        total += term
    return total


def decimal_upper(x, precision=45):
    with localcontext() as context:
        context.prec = precision
        context.rounding = ROUND_CEILING
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def serial(bounds):
    return {k: str(v) for k, v in bounds.items()}


def identity_checks(u, core, convention, cfg):
    """Checks do not set any theorem constant or enlarge its domain."""
    import numpy as np
    mp = u.mp
    mp.dps = 100
    signed = convention.wentzell_signed(cfg)
    K0, M0 = core.local_kinetic_base(cfg), core.local_mass(cfg)
    i3, z3 = mp.eye(3), mp.zeros(3)
    p_np = np.zeros((12, 12))
    p_np[3:9, 3:9] = np.eye(6)
    p, qq = u.mpm(p_np), u.mpm(np.eye(12)-p_np)
    s1 = u.block([[qq, p], [p, qq]])
    s2 = u.block([[qq, -p], [-p, qq]])
    t24 = u.block([[mp.zeros(12),mp.eye(12)],[-mp.eye(12),mp.zeros(12)]])
    chi_j_long = u.bdiag(-i3, i3)
    chi_f_long = u.bdiag(i3, -i3)
    pj = u.block([[z3,z3,i3,z3], [z3,i3,z3,z3], [-i3,z3,z3,z3], [z3,z3,z3,-i3]])
    pf = u.block([[i3,z3,z3,z3], [z3,z3,z3,i3], [z3,z3,i3,z3], [z3,i3,z3,z3]])
    ex, ey = u.block([[mp.eye(6)],[mp.zeros(6)]]), u.block([[mp.zeros(6)],[mp.eye(6)]])
    rows = []
    for q, theta in ((mp.mpf('0.00001'),mp.mpf('0.3')),
                     (mp.mpf('0.5'),mp.mpf('0.71')),
                     (mp.mpf(24),mp.pi/2), (mp.mpf(31),mp.pi),
                     (mp.mpc(1,2),mp.mpf('0.9'))):
        a,b,eplus,eminus = (mp.zeros(3) for _ in range(4))
        for i,m0 in enumerate(np.diag(cfg['M_Lm']).real):
            m = mp.mpf(float(m0))
            k = mp.sqrt(q*q+m*m)
            a[i,i] = mp.sqrt((k+m)/(2*k))
            b[i,i] = mp.sqrt((k-m)/(2*k))
            # Select the analytic continuation satisfying 2ab=q/k.
            if abs(2*a[i,i]*b[i,i]-q/k) > abs(-2*a[i,i]*b[i,i]-q/k):
                b[i,i] = -b[i,i]
            eplus[i,i], eminus[i,i] = mp.exp(k), mp.exp(-k)
        vp = u.block([[a,z3],[z3,a],[b,z3],[z3,b]])
        vm = u.block([[-b,z3],[z3,-b],[a,z3],[z3,a]])
        rot = u.block([[mp.cos(theta/2)*i3,mp.sin(theta/2)*i3],[-mp.sin(theta/2)*i3,mp.cos(theta/2)*i3]])
        far = u.bdiag(u.mpm(cfg['Z_long_Lm_2_1']),u.mpm(cfg['Z_long_Lm_1_2']))
        af = u.block([[q*far,mp.eye(6)]])*pf
        bp,bm = af*vp,af*vm
        cpx,cpy = vp.T*pj.T*ex,vp.T*pj.T*ey
        cmx,cmy = vm.T*pj.T*ex,vm.T*pj.T*ey
        ep,em = u.bdiag(eplus,eplus),u.bdiag(eminus,eminus)
        n_formula = bp*ep*rot*cpx+bm*em*rot*cmx
        d_formula = bp*ep*rot*cpy+bm*em*rot*cmy
        nl,dl = u.long_nd(q,theta,cfg,True)
        nh,dh = u.high_nd(q,cfg,True)
        nc,dc = u.long_nd(q,theta,signed,False)
        def rel(a0,b0):
            return float(mp.norm(a0-b0,'inf') / max(1,mp.norm(b0,'inf')))
        factor_error = max(rel(n_formula,nl),rel(d_formula,dl))
        frame_error = max(rel(nc,chi_f_long*nl),rel(dc,chi_f_long*dl*chi_j_long))
        d = u.bdiag(dh,dl)
        w = -(d**-1)*u.bdiag(nh,nl)
        xj = u.block([[u.mpm(M0),-(q*u.mpm(K0)).T],[q*u.mpm(K0),u.conj(u.mpm(M0))]])
        j = s1*xj*s2 + u.block([[mp.zeros(12),-w.T],[w,mp.zeros(12)]])
        f_neutral = t24*s1*j*s2
        f_formula = u.block([[q*u.mpm(K0),u.conj(u.mpm(M0))],
                             [-u.mpm(M0),q*u.mpm(K0).T]]) + s2*u.bdiag(w,w.T)*s2
        accretive_frame_error = rel(f_neutral,f_formula)
        x = u.x24_v2(q,theta,cfg,K0,M0)
        neutral_det_error = float(abs(mp.det(x)/(mp.det(d)**2*mp.det(j))-1))
        nch,dch = u.high_nd(q,signed,False)
        dc_all = u.bdiag(dch,dc)
        nc_all = u.bdiag(nch,nc)
        bh = q*u.bdiag(u.mpm(signed['Z_junction_high_ell']),u.mpm(signed['Z_junction_high_e']))
        bl = q*u.bdiag(u.mpm(signed['Z_junction_long_ell']),u.mpm(signed['Z_junction_long_e']))
        bridge = u.bdiag(u.mpm(signed['lambda_ell']),u.mpm(signed['lambda_e']))
        kc = u.block([[bh,bridge],[u.conj(bridge).T,bl]])-(dc_all**-1)*nc_all
        charged_det_error = float(abs(mp.det(u.charged_matching(q,theta,signed))/(mp.det(dc_all)*mp.det(kc))-1))
        errors = {"transfer_factorization_relative_error":factor_error,
                  "charged_frame_identity_relative_error":frame_error,
                  "neutral_accretive_frame_identity_relative_error":accretive_frame_error,
                  "neutral_determinant_factorization_relative_error":neutral_det_error,
                  "charged_determinant_factorization_relative_error":charged_det_error}
        if mp.im(q)==0:
            # Exact identities (6)--(8), checked independently of V_+/V_-.
            zd,zs=u.mpm(cfg['Z_long_Lm_2_1']),u.mpm(cfg['Z_long_Lm_1_2'])
            h=u.conj(rot).T*u.bdiag(q*zd,(q*zs)**-1)*rot
            aa,bb,dd=mp.zeros(6),mp.zeros(6),mp.zeros(6)
            for index,m0 in enumerate(list(np.diag(cfg['M_Lm']).real)*2):
                mass=mp.mpf(float(m0)); kap=mp.sqrt(q*q+mass*mass)
                cc,ss=mp.cosh(kap),mp.sinh(kap)/kap
                aa[index,index],bb[index,index],dd[index,index]=cc+mass*ss,q*ss,cc-mass*ss
            v=(dd+h*bb)**-1*(h*aa+bb)
            v_positive=bb*dd**-1+dd**-1*(h**-1+bb*dd**-1)**-1*dd**-1
            vdd,vds,vsd,vss=v[:3,:3],v[:3,3:],v[3:,:3],v[3:,3:]
            w_formula=u.block([[vdd**-1,vdd**-1*vds],
                               [-vsd*vdd**-1,vss-vsd*vdd**-1*vds]])
            d_formula=-u.bdiag(i3,q*zs)*rot*(dd+h*bb)*u.block([[vdd,z3],[vsd,i3]])
            errors.update({
                'positive_common_cap_identity_relative_error':rel(v,v_positive),
                'long_partial_Legendre_identity_relative_error':rel(-(dl**-1)*nl,w_formula),
                'long_denominator_positive_factorization_relative_error':rel(dl,d_formula),
            })
        assert max(errors.values()) < 1e-55, errors
        rows.append({"q":str(q),"theta":str(theta),**errors})
    return {"role":"algebraic transcription diagnostics only; no proof constant comes from these points", "mpmath_dps":100,"rows":rows}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,default=OUTPUT_PATH)
    parser.add_argument('--skip-identity-checks',action='store_true')
    args = parser.parse_args()
    u = load('continuous_lepton_uv_source',DIAGNOSTIC_PATH)
    pinned = {}
    for name in (u.CORE_PATH.name,u.NEUTRAL_PATH.name,u.PARENT_PATH.name,u.CARD_PATH.name,u.CONVENTION_PATH.name):
        pinned[name] = sha(HERE/name)
        assert pinned[name] == u.EXPECTED_HASHES[name], f'pinned input changed: {name}'
    for name,expected in FAMILY_PINS.items():
        pinned[name]=sha(HERE/name)
        assert pinned[name]==expected, f'pinned family source changed: {name}'
    core = u.load_module('continuous_lepton_core',u.CORE_PATH)
    neutral = u.load_module('continuous_lepton_neutral',u.NEUTRAL_PATH)
    parent = u.load_module('continuous_lepton_parent',u.PARENT_PATH)
    convention = u.load_module('continuous_lepton_convention',u.CONVENTION_PATH)
    cfg = neutral.load_configuration(json.loads(u.CARD_PATH.read_text(encoding='utf-8')),parent)
    assert F.from_float(float(cfg['long_length'])) == 1
    assert F.from_float(float(cfg['short_length'])) == F(1,4)
    far_keys = ('Z_short_PsiL','Z_short_PsiR','Z_long_Lm_2_1','Z_long_Lm_1_2')
    junction_keys = ('Z_junction_high_ell','Z_junction_high_e','Z_junction_long_ell','Z_junction_long_e')
    bounds = {}
    for key in far_keys+junction_keys:
        v = matrix_bounds(cfg[key],hermitian=True)
        threshold = F(1,12) if key in far_keys else F(1,8)
        assert v['eigenvalue_lower'] >= threshold
        assert v['operator_norm_upper'] <= F(1,4)
        bounds[key] = {**serial(v),'required_lower':str(threshold),'required_upper':'1/4'}
    K0,M0 = core.local_kinetic_base(cfg),core.local_mass(cfg)
    k = matrix_bounds(K0,hermitian=True)
    assert k['eigenvalue_lower'] >= F(1,8)
    assert k['operator_norm_upper'] <= F(1,4)
    bounds['neutral_K0'] = {**serial(k),'required_lower':'1/8','required_upper':'1/4'}
    m = matrix_bounds(M0)
    assert exact_parts(M0)==[list(row) for row in zip(*exact_parts(M0))], 'exact complex symmetry failed'
    assert m['operator_norm_upper'] <= 1
    bounds['neutral_M0'] = {**serial(m),'required_upper':'1','exact_complex_symmetric':True}
    for key in ('lambda_ell','lambda_e'):
        v = matrix_bounds(cfg[key])
        assert v['operator_norm_upper'] <= F(1,8)
        bounds[key] = {**serial(v),'required_upper':'1/8'}
    import numpy as np
    bridge6=np.block([[cfg['lambda_ell'],np.zeros((3,3))],
                     [np.zeros((3,3)),cfg['lambda_e']]])
    bridge12=np.block([[np.zeros((6,6)),bridge6],[bridge6.conj().T,np.zeros((6,6))]])
    chi=np.diag([1]*3+[-1]*6+[1]*3)
    assert np.array_equal(chi@bridge12+bridge12@chi,np.zeros((12,12)))
    assert np.array_equal(chi@bridge12+(chi@bridge12).conj().T,np.zeros((12,12)))
    bounds['charged_bridge_structure']={'exact_chi_anticommutation':True,'chi_bridge_exact_skew_Hermitian':True}
    for key in ('M_Psi_L','M_Psi_R','M_Lm'):
        mass = np.asarray(cfg[key])
        assert np.array_equal(mass,np.diag(np.diag(mass)))
        assert np.all(mass.imag==0)
        assert max(abs(F.from_float(float(x))) for x in np.diag(mass).real) <= F(3,2)
    assert max(abs(F.from_float(float(x))) for x in np.diag(cfg['M_Lm']).real) <= F(1,2)

    # All estimates below are rational consequences of the displayed proof.
    Q,zmin,zmax,kmin,B = F(24),F(1,12),F(1,4),F(1,8),F(7)
    assert Q*zmin >= 2
    assert 1+F(1,16)+F(1,512) <= F(9,8)
    assert 2*zmax/zmin+1 == B
    assert exp_lower(12,3) > 2*B*18  # epsilon<=1/18 at the shortest edge
    assert (1+F(9,8))*F(1,18)/(1-F(1,18)) == F(1,8)
    assert Q*kmin-F(5,4)-1 >= Q*kmin/4  # full neutral inverse bound
    assert Q*kmin-F(5,4)-F(1,8) >= Q*kmin/2  # charged inverse bound
    assert exp_lower(48,2) > 2*64*B/(Q*kmin) # determinant perturbation <=1/2
    Cn = 64*B+3072*B/(Q*kmin)
    Ce = 32*B+768*B/(Q*kmin)
    Cxi = 2*Ce+Cn
    assert (Cn,Ce,Cxi)==(7616,2016,11648)
    polynomial_tail = Q**3/2+3*Q**2/4+3*Q/4+F(3,8)
    # pi>3, exp(48)>positive partial sum: strict rational upper bound.
    uv_upper = Cxi*polynomial_tail/(72*exp_lower(48,256))
    # Uniform-family accretivity replaces the fixed-Card triangle estimates.
    Cn_uniform=64*B+768*B/(Q*kmin)
    Ce_uniform=32*B+384*B/(Q*kmin)
    Cxi_uniform=2*Ce_uniform+Cn_uniform
    assert (Cn_uniform,Ce_uniform,Cxi_uniform)==(2240,1120,4480)
    uv_uniform_upper=Cxi_uniform*polynomial_tail/(72*exp_lower(48,256))
    assert exp_lower(7,24)>1008  # also >641; used in both IR logarithms.
    assert 21*2*12==504
    assert 6*9==54 and 6*3==18
    assert 2*54+24*7==276 and 54+12*7==138
    assert 2*18+24*3==108 and 18+12*3==54
    assert F(552,4)+F(216,16)==F(303,2) and F(216,4)==54
    ir_uniform_rows=[]
    for delta in (F(1,100),F(1,1000),F(1,10000),F(1,100000)):
        log_upper=next(i for i in range(1,50) if exp_lower(i,128)>1/delta)
        upper=delta**4*(F(303,2)+54*log_upper)/72
        ir_uniform_rows.append({'delta':str(delta),'log_1_over_delta_integer_upper':log_upper,
                               'normalized_absolute_lepton_IR_integral_upper':decimal_upper(upper),
                               'upper_bound_is_exact_rational_before_outward_decimal_rounding':True})

    # Complex disk and Jensen/Blaschke constants; see analytic proof note.
    # |q-24|<=96 implies |q|<=120. X24 norm<=30752 e^244<=e^259.
    assert 32*31**2 < 2**15
    assert 34*31 < 2**11
    assert 24*259 < 7000 and 24*133 < 7000
    assert F(17,36)*exp_lower(6,1) > 1 # min singular(D) at centre exceeds 1
    logM,H,N,A = 7000,7008,14016,98104
    assert H==logM+24*F(1,3) and N==2*H and A==logM+3*H+5*N
    assert F(8,3)**5 > 72 # log72<5; exp1>8/3
    ir_rows = []
    for delta in (F(1,100),F(1,1000),F(1,10000),F(1,100000)):
        log_upper = next(i for i in range(1,50) if exp_lower(i,128) > 2/delta)
        upper = 6*delta**4*(F(A,4)+N*(1+log_upper))/72
        ir_rows.append({'delta':str(delta),'log_2_over_delta_integer_upper':log_upper,
                        'normalized_absolute_lepton_IR_integral_upper':decimal_upper(upper),
                        'upper_bound_is_exact_rational_before_outward_decimal_rounding':True})
    checks = None if args.skip_identity_checks else identity_checks(u,core,convention,cfg)
    result = {
        'result':'PROVED_EXACT_SCALING_FAMILY_UNIFORM_CONTINUOUS_LEPTON_MAGNITUDE_BOUNDS_AND_UV_IR_TAILS',
        'proof_note':'CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md',
        'scope':{'card':'GATE761A_SYNTHETIC_VALIDATION_CARD.json','convention':'v2',
                 'theta':'every real theta','UV_q':'every real q>=24',
                 'IR':'uniform integrated absolute-log bound on 0<q<delta<=1',
                 'uniform_in_large_W':True,'family_domain':'every exact s=W0/W in (0,1]',
                 'family_interpretation':'exact scaling of the pinned loaded base matrices; independently rounded floating-point instantiations are numerical approximations',
                 'family_kinetic_structure':'K(s)=Ds K0 Ds, Ds=diag(sqrt(s) I6,I6); verified from pinned instantiate source and declared trajectory',
                 'phases_certified':False,
                 'finite_band_quadrature_error_certified':False,
                 'zero_freeness_outside_UV_proved_here':True,
                 'absolute_radial_integrability':'proved with an integrable majorant uniform in every real theta and exact 0<s<=1; actual large-W limiting operator is a separate proof'},
        'exact_loaded_card_checks':bounds,
        'UV_theorem':{'Q':24,'charged_C':int(Ce_uniform),'neutral_C':int(Cn_uniform),'lepton_C':int(Cxi_uniform),
                      'bounds':'|R_e|<=1120 exp(-2q), |R_N|<=2240 exp(-2q), |-2R_e-R_N|<=4480 exp(-2q)',
                      'normalized_tail_formula':'4480/(8 pi^2) exp(-2Q) [Q^3/2+3Q^2/4+3Q/4+3/8], Q>=24',
                      'normalized_tail_Q24_rigorous_upper':decimal_upper(uv_uniform_upper),
                      'decimal_method':'outward-rounded exact rational upper, using pi>3 and exp(48)>sum_{j=0}^{256}48^j/j!'},
        'IR_theorem':{'bounds':'|R_e|<=138+54 log(1/q), |R_N|<=276+108 log(1/q), |Xi|<=552+216 log(1/q), 0<q<=1',
                      'normalized_bound':'delta^4/(8 pi^2) [303/2+54 log(1/delta)], 0<delta<=1',
                      'examples':ir_uniform_rows},
        'accretivity_theorem':{'normalized_full_inverse_bound':'8/q, both sectors, every q>0, every real theta and exact 0<s<=1',
                               'neutral_frame':'J=S1 Xj S2+B(W); F=T S1 J S2=Xkinetic+S2 diag(W,W^T) S2',
                               'charged_frame':'F=chi Kc; bridge is skew-Hermitian and all-left W is accretive',
                               'denominator_invertibility':'proved by positive common cap plus invertible partial-Legendre coordinate change',
                               'nonzero_determinants':'both full determinants are nonzero for every q>0 on the declared domain'},
        'independent_fixed_card_UV_check':{'Q':24,'charged_C':int(Ce),'neutral_C':int(Cn),'lepton_C':int(Cxi),
                      'bounds':'|R_e|<=2016 exp(-2q), |R_N|<=7616 exp(-2q), |-2R_e-R_N|<=11648 exp(-2q)',
                      'normalized_tail_formula':'11648/(8 pi^2) exp(-2Q) [Q^3/2+3Q^2/4+3Q/4+3/8], Q>=24',
                      'normalized_tail_Q24_rigorous_upper':decimal_upper(uv_upper),
                      'decimal_method':'outward-rounded exact rational upper, using pi>3 and exp(48)>sum_{j=0}^{256}48^j/j!'},
        'independent_fixed_card_Jensen_IR_check':{'complex_disk':'|q-24|<=96','determinant_modulus_upper':'exp(7000)',
                      'uniform_centre_lower':'(3/4)^24','inner_disk_radius':48,
                      'zero_count_upper':N,'log_constant_A':A,
                      'normalized_bound':'6 delta^4/(8 pi^2) [98104/4+14016(1+log(2/delta))], 0<delta<=1',
                      'examples':ir_rows},
        'identity_crosschecks':checks,
        'provenance':{**pinned,DIAGNOSTIC_PATH.name:sha(DIAGNOSTIC_PATH),Path(__file__).name:sha(Path(__file__)),
                      'CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md':sha(HERE/'CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md')},
    }
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps({'result':result['result'],'UV':result['UV_theorem'],'IR_examples':ir_uniform_rows,'identity_checks':checks},indent=2))


if __name__=='__main__':
    main()
