"""Check IH, Parts B-D (PROTOCOL_IH s.2.2-s.2.6) and controls IH-C3, IH-C4, IH-C6. Reads out/ih_xi.json (Part A).

 - IH-C3: the profiles for lambda(m_R) = -0.009984 and Check BV's x = 1 quartics against Check VC's out/vc_h.json.
 - IH-C4, IH-C6: ih_sm_lib.c4_checks, c6_check.
 - The central case and V1-V14 (s.2.5): H_max, H_cl, B(H_K1) with h_min and h_bar, B at H_max, Lambda_eff, Lambda_I,
   xi at 1e10 GeV.
 - Part D at the central inputs: xi_req (with the xi_d and xi_D5 conversions), m_phi / H_max, M_t,req, the declared
   class's safe part.

EXPECTED OUTCOME (written before the first run; PROTOCOL_IH s.5): the controls pass; xi(1e10 GeV) within 0.005 of
xi(m_R); Lambda_eff at least 3 Lambda_I; the central H_max in 1e9-1e10 GeV, above 1e9 but below H_K1 = 6.747e9 GeV;
some variation (M_t = 172.28 or the matching at x = 0.5) near or above H_K1; needed m_phi / H in 2-15; xi_req in
[-0.03, 0.03]; V12 within 20 % of the central H_max.

Usage: py -3.11 ih_sm.py    Output: out/ih_sm.json; stdout to ih_sm_run<N>_output.txt. Results go to NOTE.md, not into
this file.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
t0 = time.time()
import ih_common as IC   # noqa: E402
import ih_sm_lib as SL   # noqa: E402
from scipy.optimize import brentq   # noqa: E402

fn = IC.OUT / 'ih_sm.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def fmt(v):
    return 'None' if v is None else f'{v:.4e}'


XI = IC.load(IC.OUT / 'ih_xi.json')
XE = XI['xi_eff']
out = dict(setup_sec=round(time.time() - t0, 1), inputs=dict(xi_eff=XE, H_K1=IC.H_K1, M_PHI=IC.M_PHI),
           ih_xi_sha256=IC.file_sha(IC.OUT / 'ih_xi.json'))

# ---------------------------------------------------------------- IH-C3
vcL = IC.vc_lambda_I()
c3 = {}
for k, ent in vcL.items():
    p = SL.Profile(1.0, 0.0, 'i', lam_x=ent['lam_mR'])
    LI = p.lambda_I()
    c3[k] = dict(lam_mR=ent['lam_mR'], lam_Mt=p.lam_Mt, lam_Mt_vc=ent['lam_Mt'], Lambda_I=LI,
                 Lambda_I_vc=ent['Lambda_I_GeV'], rel_Lambda=abs(LI / ent['Lambda_I_GeV'] - 1),
                 rel_lam_Mt=abs(p.lam_Mt / ent['lam_Mt'] - 1))
    log(f'IH-C3 {k}: lambda(M_t) {p.lam_Mt:.12f} (VC {ent["lam_Mt"]:.12f}); Lambda_I {LI:.6e} (VC '
        f'{ent["Lambda_I_GeV"]:.6e}); rel {c3[k]["rel_Lambda"]:.1e}')
c3['PASS'] = bool(all(v['rel_Lambda'] <= 1e-8 and v['rel_lam_Mt'] <= 1e-8 for v in c3.values()))
c3['MR_glh'] = SL.MR
out['C3'] = c3
out['C4'] = SL.c4_checks()
out['C6'] = SL.c6_check()
log(f'IH-C3 PASS {c3["PASS"]}; IH-C4 max rel (a) {out["C4"]["max_rel_a"]:.1e}, (b) {out["C4"]["max_rel_b"]:.1e}: PASS '
    f'{out["C4"]["PASS"]}; IH-C6 {out["C6"]["st"]["h_min"]}, {out["C6"]["st"]["h_bar"]}, {out["C6"]["st"]["dV"]}: PASS '
    f'{out["C6"]["PASS"]}')
IC.save(fn, out)

# ---------------------------------------------------------------- the cases (s.2.5)
C0 = dict(match='two_x1', way='i', Mt=IC.MT0, als=IC.ALS0, thr=True, kmu2=1.0, curved=True, N=IC.N_E)
CASES = dict(
    central=dict(C0, desc='central'),
    V1=dict(C0, way='ii', Mt=172.28, desc='M_t 172.28, way (ii)'),
    V2=dict(C0, way='ii', Mt=172.86, desc='M_t 172.86, way (ii)'),
    V3=dict(C0, way='ii', als=0.1171, desc='alpha_s 0.1171, way (ii)'),
    V4=dict(C0, way='ii', als=0.1189, desc='alpha_s 0.1189, way (ii)'),
    V5=dict(C0, way='ii', desc='way (ii) at central M_t, alpha_s'),
    V6=dict(C0, match='one_x1', desc='one-loop matching at x = 1'),
    V7=dict(C0, match='b_x0.5', desc='treatment (b) at x = 0.5'),
    V8=dict(C0, match='b_x2', desc='treatment (b) at x = 2'),
    V9=dict(C0, thr=False, desc='delta_thr = 0'),
    V10=dict(C0, kmu2=0.25, desc='mu^2 = (h^2 + R)/4'),
    V11=dict(C0, kmu2=4.0, desc='mu^2 = 4 (h^2 + R)'),
    V12=dict(C0, curved=False, desc='flat-space loops'),
    V13=dict(C0, N=50, desc='N = 50'),
    V14=dict(C0, N=70, desc='N = 70'),
)


def profile_of(spec, xi_override=None, Mt=None):
    m = XE[spec['match']]
    xi_x = xi_override if xi_override is not None else (m['xi_eff'] if spec['thr'] else m['xi_tree'])
    return SL.Profile(m['x'], xi_x, spec['way'], lam_x=m['lam'], Mt=Mt or spec['Mt'], als=spec['als'], Mh=IC.MH_OBS)


out['cases'] = {}
for name, spec in CASES.items():
    prof = profile_of(spec)
    sc = SL.H_scan(prof, spec['kmu2'], spec['curved'], 3 * spec['N'])
    k1 = SL.B_of(IC.H_K1, prof, spec['kmu2'], spec['curved'])
    hm = SL.B_of(sc['H_max'], prof, spec['kmu2'], spec['curved']) if sc['H_max'] else None
    ent = dict(spec=spec, lam_Mt=prof.lam_Mt, lam_x=prof.lam_x, Mh=prof.Mh, xi_x=prof.xi_x,
               xi_1e10=float(prof.at(math.log(1e10))['xi']), Lambda_I=prof.lambda_I(),
               Lambda_eff=SL.lambda_eff_turnover(prof), H_max=sc['H_max'], H_cl=sc['H_cl'], flags=sc['flags'],
               monotonic=sc['monotonic'], at_H_K1=k1, at_H_max=hm, scan=dict(H=sc['grid_H'], B=sc['grid_B']),
               pass_K1=(sc['H_max'] is not None and sc['H_max'] >= IC.H_K1) or ('H_max above grid' in sc['flags']))
    out['cases'][name] = ent
    log(f'{name:8s} ({spec["desc"]}): M_h {prof.Mh:.3f}, xi(x m_R) {prof.xi_x:+.6f}, xi(1e10) {ent["xi_1e10"]:+.6f}; '
        f'Lambda_I {fmt(ent["Lambda_I"])}, Lambda_eff {fmt(ent["Lambda_eff"])}; H_max {fmt(sc["H_max"])}, H_cl '
        f'{fmt(sc["H_cl"])}; B(H_K1) {fmt(k1["B"])} ({k1["kind"]}); H_max >= H_K1: {ent["pass_K1"]} {sc["flags"]}')
    IC.save(fn, out)

# ---------------------------------------------------------------- Part D (central inputs)
cen = out['cases']['central']
spec = CASES['central']
mc = XE['two_x1']
D = dict(H_K1=IC.H_K1, ratio_K1_over_Hmax=IC.H_K1 / cen['H_max'] if cen['H_max'] else None,
         m_phi_over_Hmax=IC.M_PHI / cen['H_max'] if cen['H_max'] else None)


def B_K1_xi(xi):
    st = SL.B_of(IC.H_K1, profile_of(spec, xi_override=xi), spec['kmu2'], spec['curved'])
    return min(st['B'], 1e6)


g_lo = B_K1_xi(mc['xi_eff']) - IC.B_CRIT
g_hi = B_K1_xi(IC.XI_REQ_BRACKET[1]) - IC.B_CRIT
if g_lo >= 0:
    D['xi_req'] = None; D['xi_req_note'] = 'not needed: B(H_K1) >= 180 at xi_eff'
elif g_hi < 0:
    D['xi_req'] = None; D['xi_req_note'] = 'not found below 0.3'
else:
    xr = brentq(lambda xi: B_K1_xi(xi) - IC.B_CRIT, mc['xi_eff'], IC.XI_REQ_BRACKET[1], xtol=1e-7)
    D['xi_req'] = xr
    D['xi_d_req'] = xr + mc['K2B'] / 6.0 - mc['delta_thr']
    D['xi_D5_req'] = (1.0 / 6.0 + mc['delta_thr'] - xr) / mc['K2B']
log(f'Part D: H_K1/H_max {D["ratio_K1_over_Hmax"]}; m_phi/H_max {D["m_phi_over_Hmax"]}; xi_req {D.get("xi_req")} '
    f'(xi_d {D.get("xi_d_req")}, xi_D5 {D.get("xi_D5_req")}) {D.get("xi_req_note", "")}')
IC.save(fn, dict(out, D=D))


def Hmax_Mt(Mt):
    sp = dict(spec, way='ii')
    sc = SL.H_scan(profile_of(sp, Mt=Mt), sp['kmu2'], sp['curved'], 3 * sp['N'])
    return sc['H_max'] if sc['H_max'] else (1e12 if 'H_max above grid' in sc['flags'] else 1e7)


f_hi = Hmax_Mt(IC.MT_REQ_BRACKET[1]) - IC.H_K1
f_lo = Hmax_Mt(IC.MT_REQ_BRACKET[0]) - IC.H_K1
if f_hi >= 0:
    D['Mt_req'] = None; D['Mt_req_note'] = 'not needed at 172.57 (way ii)'
elif f_lo < 0:
    D['Mt_req'] = None; D['Mt_req_note'] = 'not found above 168'
else:
    D['Mt_req'] = brentq(lambda Mt: math.log(Hmax_Mt(Mt) / IC.H_K1), IC.MT_REQ_BRACKET[0], IC.MT_REQ_BRACKET[1],
                         xtol=1e-3)
hm = cen['H_max']
D['declared_safe'] = [IC.H_K1, min(hm, IC.H_CLASS_TOP)] if hm and hm >= IC.H_K1 else None
log(f'Part D: M_t,req {D.get("Mt_req")} {D.get("Mt_req_note", "")}; declared class safe part {D["declared_safe"]}')
out['D'] = D
out['provenance'] = IC.provenance(__file__, HERE / 'ih_common.py', HERE / 'ih_sm_lib.py', IC.GLH / 'glh_lib.py')
mods = {}
for nm, m in list(sys.modules.items()):
    f = getattr(m, '__file__', None)
    if f and str(IC.NOTES) in str(pathlib.Path(f).resolve()) and f.endswith('.py'):
        mods[str(pathlib.Path(f).resolve().relative_to(IC.NOTES)).replace('\\', '/')] = IC.file_sha(f)
out['provenance_modules'] = dict(sorted(mods.items()))
out['sec'] = round(time.time() - t0, 1)
IC.save(fn, out)
log('done')
