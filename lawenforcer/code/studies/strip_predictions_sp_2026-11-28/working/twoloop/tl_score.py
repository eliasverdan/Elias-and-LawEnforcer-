"""Test TL: collect the outputs and apply the frozen labels (PROTOCOL_TL s.3; the originals' label rules unchanged).
Usage: py -3.11 tl_score.py   Output: stdout and out/tl_score.json."""
import json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
W = (122.2, 128.2)
inw = lambda m: m is not None and W[0] <= m <= W[1]


def ld(n):
    f = OUT / n
    return json.loads(f.read_text(encoding='utf-8')) if f.exists() else None


res = {}
for P in ('H_b', 'H_a2'):
    r = {}
    b1 = ld(f'bv_run_{P}_x1.json')
    one1 = b1['scales'][0]['one']['Mh'] if b1 else None
    two1 = (b1['scales'][0].get('two') or {}).get('Mh') if b1 else None
    vac1 = (b1['scales'][0].get('two') or {}).get('vacuum') if b1 else None
    bb = {x: ld(f'bv_btreat_{P}_x{x:g}.json') for x in (0.5, 2.0, 4.0)}
    mb = {x: (v['row']['Mh_b'] if v else None) for x, v in bb.items()}
    one_x = {x: (v['row']['one_loop']['Mh'] if v else None) for x, v in bb.items()}
    rec = {1.0: b1['scales'][0]['record']['Mh_B_held'] if b1 else None}
    for x, v in bb.items():
        if v:
            rec[x] = v['row']['record']['Mh_B_held']
    s1 = ld(f'bv_btreat_{P}_stage1.json')
    if one1 is None or two1 is None:
        lab = 'NOT COMPLETE (x = 1 missing)'
    elif not (inw(one1) and inw(two1) and vac1):
        lab = 'BV-FAILS'
    elif mb[0.5] is None and bb[0.5] is None or mb[2.0] is None and bb[2.0] is None:
        lab = 'x = 1 in the window; (b) at 0.5 / 2 not complete'
    elif inw(mb[0.5]) and inw(mb[2.0]):
        lab = 'BV-HOLDS'
    else:
        lab = 'BV-SHIFTS'
    r['BV'] = dict(label=lab, x1_one=one1, x1_two_a=two1, b=mb, one_loop=one_x, record_B_held=rec,
                   beta2=(s1 or {}).get('stage1', {}).get('beta2_plane'), c6=(s1 or {}).get('stage1', {}).get('c6'))
    # LD
    l1 = ld(f'ld_bv_{P}_x1.json')
    lone = l1['scales'][0]['one']['Mh'] if l1 else None
    ltwo = (l1['scales'][0].get('two') or {}).get('Mh') if l1 else None
    lb = {x: ld(f'ld_btreat_{P}_x{x:g}.json') for x in (0.5, 2.0)}
    lmb = {x: (v['row']['Mh_b'] if v else None) for x, v in lb.items()}
    if lone is None or ltwo is None:
        llab = 'NOT COMPLETE'
    elif not (inw(lone) and inw(ltwo)):
        llab = 'LD-FAILS'
    elif None in lmb.values():
        llab = 'x = 1 in the window; (b) along r1 not run'
    elif all(inw(m) for m in lmb.values()):
        llab = 'LD-HOLDS'
    else:
        llab = 'LD-SHIFTS'
    dirs = {}
    for x in (0.5, 1.0, 2.0):
        d = ld(f'ld_dir_{P}_bv{x:g}.json')
        if d:
            dirs[x] = d['bv']['direction']['angle_tree']
    r['LD'] = dict(label=llab, x1_one=lone, x1_two_a=ltwo, b=lmb, angle_r1_rdir=dirs)
    lr = {k: ld(f'ld_ri_{P}_k{k:g}.json') for k in (0.5, 1.0, 2.0)}
    lrm = {k: ((v.get('F') or {}).get('Mh') if v else None) for k, v in lr.items()}
    if None in lrm.values():
        r['LD_RI'] = dict(label='NOT RUN / incomplete', Mh=lrm)
    else:
        r['LD_RI'] = dict(label='LD-RI-HOLDS' if all(inw(m) for m in lrm.values()) else
                          ('LD-RI-MARGINAL' if inw(lrm[1.0]) else 'LD-RI-FAILS'), Mh=lrm)
    # RI
    ri = {k: ld(f'ri_run_{P}_k{k:g}.json') for k in (0.5, 1.0, 2.0, 4.0)}
    rone = {k: ((v.get('one') or {}).get('Mh') if v else None) for k, v in ri.items()}
    rtwo = {k: ((v.get('two') or {}).get('Mh') if v else None) for k, v in ri.items()}
    rtau = {k: ((v.get('two') or {}).get('tau_vac') if v else None) for k, v in ri.items()}
    rB = {k: ((v.get('two') or {}).get('B_eff') if v else None) for k, v in ri.items()}
    if any(ri[k] is None or 'two' not in ri[k] for k in (0.5, 1.0, 2.0)):
        rlab = 'NOT COMPLETE'
    elif not inw(rtwo[1.0]):
        rlab = 'RI-FAILS'
    elif inw(rtwo[0.5]) and inw(rtwo[2.0]):
        rlab = 'RI-HOLDS'
    else:
        rlab = 'RI-MARGINAL'
    al = {k: ld(f'ri_dir_{P}_k{k:g}.json') for k in (0.5, 1.0, 2.0)}
    alm = {k: ((v.get('F') or {}).get('Mh') if v else None) for k, v in al.items()}
    r['RI'] = dict(label=rlab, one=rone, two=rtwo, tau_vac_two=rtau, B_two=rB, aligned=alm,
                   C3=(ri[1.0] or {}).get('C3', {}).get('verdict') if ri[1.0] else None)
    res[P] = r
print(json.dumps(res, indent=1))
(OUT / 'tl_score.json').write_text(json.dumps(res, indent=1), encoding='utf-8')
