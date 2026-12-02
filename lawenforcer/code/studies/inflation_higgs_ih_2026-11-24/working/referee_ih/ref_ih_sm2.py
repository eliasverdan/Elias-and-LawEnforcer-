"""Referee IH: follow-up sizing runs on the SM side (none is a label input). Uses ref_ih_lib (a verbatim copy of
ref_ih_sm.py's functions) and writes only out_ref/ref_ih_sm2.json and stdout.
 1. Check VC's estimate against the computation at VC's own inputs (lambda(m_R) of the record, of BV's one and two loops;
    xi = VC's -0.0368 (m^2 = -0.44 H^2) and the one-loop xi with the threshold).
 2. What the label's passing direction needs, at central inputs: alpha_s,req and M_h,req (way (ii)); with the
    benchmark's own matched quartic held fixed (way (i)): M_t,req, alpha_s,req, and lambda(m_R),req.
 3. The record's RG-improved matched M_h values (Check LD's Part R: 125.30, 125.89, 126.18 GeV) in the M_h channel.
Usage: py -3.11 ref_ih_sm2.py > out_ref/ref_ih_sm2_output.txt
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_ih_lib as L   # noqa: E402
from scipy.optimize import brentq   # noqa: E402

OUT = HERE / 'out_ref' / 'ref_ih_sm2.json'
R2 = {}
t0 = time.time()


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save2():
    def cl(v):
        if isinstance(v, dict):
            return {str(k): cl(w) for k, w in v.items()}
        if isinstance(v, (list, tuple)):
            return [cl(w) for w in v]
        if isinstance(v, float) and math.isinf(v):
            return 'inf'
        if hasattr(v, 'item'):
            return v.item()
        return v
    OUT.write_text(json.dumps(cl(R2), indent=1), encoding='utf-8')


def hmax(P):
    return L.Hscan(P, lo=1e8, hi=3e11, n=61)['H_max']


fe = lambda v, f: 'None' if v is None else format(v, f)
Pc = L.prof_case()
hc = hmax(Pc)
R2['central_check'] = dict(H_max=hc, ih=L.SMJ['cases']['central']['H_max'])
log(f'central H_max {hc:.7e} (IH {L.SMJ["cases"]["central"]["H_max"]:.7e})')

# 1. VC's inputs
R2['vc_inputs'] = []
xi_vc = (1 - 1.2210) / 6
for lam, tag in ((-0.009984, 'record lambda(m_R) -0.009984'), (-0.010600866715145976, 'BV one loop'),
                 (-0.009457849729680381, 'BV two loops')):
    for xi, xtag in ((xi_vc, 'VC xi -0.0368 (m^2 = -0.44 H^2)'), (L.XE['one_x1']['xi_eff'], 'one loop + threshold')):
        P = L.Prof(1.0, xi, lam_x=lam)
        H = hmax(P)
        R2['vc_inputs'].append(dict(lam=lam, tag=tag, xi=xi, xtag=xtag, Mh=P.Mh, Lambda_I=P.lambda_I(), H_max=H))
        log(f'  {tag:30s} M_h {P.Mh:.3f}, Lambda_I {P.lambda_I():.4e}; {xtag:34s}: H_max {fe(H, ".4e")} '
            f'(H_max / Lambda_I {H / P.lambda_I():.4f})')
        save2()


# 2. requirements
def ratio_way2(**kw):
    return math.log(hmax(L.prof_case(way='ii', **kw)) / L.H_K1)


als_req = brentq(lambda a: ratio_way2(als=a), 0.1180, 0.1189, xtol=1e-6)
mh_req = brentq(lambda m: ratio_way2(Mh=m), 125.5, 125.9, xtol=1e-5)
Pm = L.prof_case(way='ii', Mh=mh_req)
R2['way_ii'] = dict(als_req=als_req, Mh_req=mh_req, lam_mR_at_Mh_req=Pm.lam_x)
log(f'way (ii), central M_t: alpha_s,req {als_req:.5f}; M_h,req {mh_req:.4f} GeV (lambda(m_R) there {Pm.lam_x:+.6f})')
save2()


def ratio_way1(**kw):
    H = hmax(L.prof_case(**kw))
    return math.log(H / L.H_K1) if H else 10.0


w1 = {}
for Mt in (173.5, 174.5, 175.5):
    w1[f'Mt {Mt}'] = ratio_way1(Mt=Mt)
    log(f'  way (i) M_t {Mt}: ln(H_max/H_K1) {w1[f"Mt {Mt}"]:+.4f}')
for als in (0.1150, 0.1130, 0.1110):
    w1[f'als {als}'] = ratio_way1(als=als)
    log(f'  way (i) alpha_s {als}: ln(H_max/H_K1) {w1[f"als {als}"]:+.4f}')
R2['way_i_scan'] = w1
mt_req1 = None
for a, b in ((172.57, 173.5), (173.5, 174.5), (174.5, 175.5)):
    fa = ratio_way1(Mt=a); fb = ratio_way1(Mt=b)
    if fa < 0 <= fb:
        mt_req1 = brentq(lambda m: ratio_way1(Mt=m), a, b, xtol=1e-4)
        break
als_req1 = None
for a, b in ((0.1150, 0.1180), (0.1130, 0.1150), (0.1110, 0.1130)):
    fa = ratio_way1(als=b); fb = ratio_way1(als=a)
    if fa < 0 <= fb:
        als_req1 = brentq(lambda s: ratio_way1(als=s), a, b, xtol=1e-6)
        break
Pmt = L.prof_case(Mt=mt_req1) if mt_req1 else None
Pal = L.prof_case(als=als_req1) if als_req1 else None
R2['way_i'] = dict(Mt_req=mt_req1, Mh_pred_at_Mt_req=(Pmt.Mh if Pmt else None), als_req=als_req1,
                   Mh_pred_at_als_req=(Pal.Mh if Pal else None))
log(f'way (i), benchmark lambda(m_R) fixed: M_t,req {fe(mt_req1, ".3f")} (its predicted M_h '
    f'{fe(Pmt.Mh if Pmt else None, ".3f")}); alpha_s,req {fe(als_req1, ".5f")} (its predicted M_h '
    f'{fe(Pal.Mh if Pal else None, ".3f")})')
lam_req = brentq(lambda l: math.log(hmax(L.Prof(1.0, L.XE['two_x1']['xi_eff'], lam_x=l)) / L.H_K1), -0.0086458,
                 -0.0040, xtol=1e-7)
Pl = L.Prof(1.0, L.XE['two_x1']['xi_eff'], lam_x=lam_req)
R2['way_i']['lam_mR_req'] = lam_req
R2['way_i']['Mh_at_lam_req'] = Pl.Mh
log(f'way (i): lambda(m_R),req {lam_req:+.6f} at central M_t, alpha_s (central -0.008646); M_h there {Pl.Mh:.4f} GeV')
save2()

# 3. RI's RG-improved matched M_h values in the M_h channel (way (ii) profile at central M_t, xi_eff central)
R2['ri_mh'] = {}
for mh in (125.30, 125.89, 126.18):
    H = hmax(L.prof_case(way='ii', Mh=mh))
    R2['ri_mh'][f'{mh}'] = H
    log(f'  M_h {mh}: H_max {fe(H, ".4e")} (/H_K1 {fe(H / L.H_K1 if H else None, ".3f")})')
save2()
log('done')
