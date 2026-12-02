"""Referee check Q1/Q2/Q12 (standard library only): the admitted fits extracted from the four raw S1 outputs of GL-JN2
and from GL-JN's two raw S1 outputs (not from either test's stored pool), the 1 % merging, the rule of protocol s.3.4,
and reasonable variants of the rule. Also the seeds actually used, and the times of the outputs.
Usage: python rg2_pool.py RUN   (writes out/rg2_pool_run<RUN>.json and prints)"""
import sys, json, math, pathlib, time, os
HERE = pathlib.Path(__file__).resolve().parent
J2 = HERE.parents[1]; NOTES = J2.parent; J1 = NOTES / 'gl_joint_nt_2026-11-10'
BOUT = J2 / 'gljn2' / 'out'
RUN = int(sys.argv[1])
outp = HERE / 'out' / ('rg2_pool_run%d.json' % RUN)
assert not outp.exists()
T = 0.40; LO, HI = 0.20, 0.5682
fa = json.loads((J1 / 'working' / 'GLJN_FRAME_A.json').read_text())
vA = fa['v']
print('frame A:', fa)


def admitted_of(path, origin):
    o = json.loads(pathlib.Path(path).read_text(encoding='utf-8'))
    ent = []
    k0 = o.get('k0', {}); h3 = o.get('h3', {})
    seeds = sorted(set((s.get('seed_key'), s.get('seed'), s.get('cls')) for s in k0.get('stats', [])))
    info = dict(file=pathlib.Path(path).name, frame_MWR=o['frame']['M_WR'], frame_w=o['frame']['w'],
                frame_MD=o['frame']['M_DELTA'], frame_Lb=o['frame']['Lambda_beta'], failed=o.get('failed'),
                prefix=o.get('frozen_prefix_sha256'), seeds_cfg=o.get('seeds'),
                k0_seeds=[s for s in seeds if s[2] == 8], n_exact=k0.get('n_exact'), n_fits=k0.get('n_fits'),
                F_max=k0.get('F_exact_max'), sizes_k0=k0.get('sizes'), sizes_h3=h3.get('sizes'),
                n_cand=len(h3.get('candidates', [])), classes=sorted(set(s.get('cls') for s in k0.get('stats', []))))
    for i, c in enumerate(h3.get('candidates', [])):
        hh = c['h3']
        rows = hh.get('rows') or []
        adm = [r for r in rows if r.get('admitted')]
        if not hh.get('prepared') or not adm:
            continue
        br = min(adm, key=lambda r: r['BR_adm'])
        M = [float(x) for x in hh['M']]
        ent.append(dict(origin=origin, idx=i, src=c.get('src'), cls=c.get('cls'), M=M,
                        f=[math.sqrt(2) * m / vA for m in M], BR=br['BR_adm'], p=br['p'], z_p=br['z_p'],
                        T_RH=br['T_RH'], m_phi=br['m_phi'], vt=c['k0']['vt'], F=c['k0']['F'], k0_fit=c['k0'].get('fit'),
                        n_adm=len(adm), n_rows=len(rows), u=c['u']))
    info['admitted'] = len(ent)
    return ent, info


pool = []; infos = []
for ang in ('BF', 'FREE'):
    e, i = admitted_of(J1 / 'gljn' / 'out' / ('S1_%s_run1.json' % ang), 'GL-JN %s' % ang)
    pool += e; infos.append(i)
for sset in ('P', 'Q'):
    for ang in ('BF', 'FREE'):
        e, i = admitted_of(BOUT / ('S1_%s_%s_run1.json' % (ang, sset)), 'new %s %s' % (ang, sset))
        pool += e; infos.append(i)
for i in infos:
    print(json.dumps(i))
print('admitted: GL-JN %d, new %d, total %d' % (sum(1 for q in pool if q['origin'].startswith('GL-JN')),
                                               sum(1 for q in pool if q['origin'].startswith('new')), len(pool)))
print('all admitted are K0 fits:', all(q['k0_fit'] for q in pool), '; producers p:', sorted(set(q['p'] for q in pool)),
      '; classes:', sorted(set(q['cls'] for q in pool)))


def same(a, b, tol=0.01):
    return all(abs(x / y - 1) <= tol for x, y in zip(a, b))


def distinct_of(pool, tol=0.01, key=lambda q: q['BR']):
    d = []
    for q in sorted(pool, key=key):
        if not any(same(q['M'], x['M'], tol) for x in d):
            d.append(q)
    return d


def rule(pool, T=T, lo=LO, hi=HI, tol=0.01, fkey=lambda q: q['f'][2], brmax=1e-2):
    d = distinct_of(pool, tol)
    rank = sorted(d, key=lambda q: (abs(fkey(q) - T), q['BR']))
    c = []

    def add(q, role, need):
        if q is None or len(c) >= 4 or any(q is x[1] for x in c):
            return
        if need and not (lo <= fkey(q) <= hi):
            return
        c.append((role, q))
    if rank:
        add(rank[0], 'K1', False)
    if len(rank) > 1:
        add(rank[1], 'K2', False)
    nw = [q for q in rank if q['origin'].startswith('new')]
    if nw:
        add(nw[0], 'K3', True)
    lb = [q for q in rank if q['BR'] < brmax]
    if lb:
        add(lb[0], 'K4', True)
    return d, rank, c


d, rank, c = rule(pool)
print('distinct %d (GL-JN %d, new %d); with f_3 in [%.2f, %.4f]: %d' % (
    len(d), sum(1 for q in d if q['origin'].startswith('GL-JN')), sum(1 for q in d if q['origin'].startswith('new')),
    LO, HI, sum(1 for q in d if LO <= q['f'][2] <= HI)))
print('ranked by |f_3 - 0.40| (first 16):')
for q in rank[:16]:
    print('  %-12s f_3 %.6f dist %.4f M (%.4e, %.4e, %.5e) BR %.4e p %d z_p %g T_RH %.4e vt %.3e F %.4f n_adm %d/%d'
          % (q['origin'], q['f'][2], abs(q['f'][2] - T), *q['M'], q['BR'], q['p'], q['z_p'], q['T_RH'], q['vt'], q['F'],
             q['n_adm'], q['n_rows']))
print('candidates by the frozen rule:', [(r, q['origin'], round(q['f'][2], 6), q['BR']) for r, q in c])
lowbr = sorted([q for q in d if q['BR'] < 1e-2], key=lambda q: abs(q['f'][2] - T))
print('points with BR < 1e-2, nearest first:', [(q['origin'], round(q['f'][2], 5), '%.3e' % q['BR']) for q in lowbr[:6]])
# merged pairs (which fits were dropped by the 1 % rule, and against which)
merged = []
for q in pool:
    if not any(q is x for x in d):
        k = [x for x in d if same(q['M'], x['M'])][0]
        merged.append((q['origin'], round(q['f'][2], 6), q['BR'], '->', k['origin'], round(k['f'][2], 6), k['BR'],
                       max(abs(a / b - 1) for a, b in zip(q['M'], k['M']))))
print('merged by the 1 % rule:')
for m in merged:
    print('  ', m)
# comparison with the builder's stored selection
st = json.loads((BOUT / 'S1_candidates_run1.json').read_text(encoding='utf-8'))
print('builder: admitted %d distinct %d in range %d ; candidates %s' % (
    len(st['admitted']), len(st['distinct']), st['n_in_range'],
    [(q['role'], q['origin'], round(q['f'][2], 6), q['BR']) for q in st['candidates']]))
mine = sorted((round(q['M'][2], 3), q['BR']) for q in d); theirs = sorted((round(q['M'][2], 3), q['BR']) for q in st['distinct'])
print('distinct lists identical (M_3, BR):', mine == theirs)
minep = sorted((round(q['M'][2], 3), q['BR']) for q in pool); theirp = sorted((round(q['M'][2], 3), q['BR']) for q in st['admitted'])
print('admitted lists identical (M_3, BR):', minep == theirp)
# GL-JN's stored pool against my extraction from its raw outputs
s1 = json.loads((J1 / 'gljn' / 'out' / 'S1_candidates_run1.json').read_text(encoding='utf-8'))
a = sorted((round(q['M'][2], 3), q['BR']) for q in s1['admitted'])
b = sorted((round(q['M'][2], 3), q['BR']) for q in pool if q['origin'].startswith('GL-JN'))
print('GL-JN stored pool (17) identical to my extraction from its raw S1 outputs:', a == b, len(a), len(b))

# ---- variants of the design (Q12): what would another reasonable rule, fixed in advance, have picked?
var = {}


def show(name, res):
    dd, rk, cc = res
    var[name] = [(r, q['origin'], q['f'][2], q['M'][2], q['BR']) for r, q in cc]
    print('  %-58s %s' % (name, [(r, q['origin'], round(q['f'][2], 4), '%.2e' % q['BR']) for r, q in cc]))


print('variants of the rule:')
show('frozen rule', rule(pool))
show('merging 0.5 %', rule(pool, tol=0.005))
show('merging 2 %', rule(pool, tol=0.02))
show('merging 5 %', rule(pool, tol=0.05))
show('K4 range lower end 0.19', rule(pool, lo=0.19))
show('K4 range lower end 0.15', rule(pool, lo=0.15))
show('K4 threshold BR < 2e-2', rule(pool, brmax=2e-2))
show('target 0.35', rule(pool, T=0.35))
show('target 0.45', rule(pool, T=0.45))
show('target 0.30', rule(pool, T=0.30))
show('target 0.50', rule(pool, T=0.50))
show('new-seed fits only', rule([q for q in pool if q['origin'].startswith('new')]))
show('stored (GL-JN) fits only', rule([q for q in pool if q['origin'].startswith('GL-JN')]))
show('set P + stored only (no set Q)', rule([q for q in pool if not q['origin'].endswith('Q')]))
show('set Q + stored only (no set P)', rule([q for q in pool if not q['origin'].endswith('P')]))
show('FREE-angle fits only', rule([q for q in pool if 'FREE' in q['origin']]))
show('K0 margin F >= 0.01 only', rule([q for q in pool if q['F'] >= 0.01]))
show('K0 margin F >= 0.05 only', rule([q for q in pool if q['F'] >= 0.05]))
# the family near 0.4
fam = [q for q in d if 0.38 <= q['f'][2] <= 0.50]
print('distinct points with f_3 in [0.38, 0.50]: %d' % len(fam))
for q in sorted(fam, key=lambda q: q['f'][2]):
    print('   %-12s f_3 %.6f M1 %.4e M2 %.4e M3 %.5e BR %.5e T_RH %.4e m_phi %.5e vt %.4e F %.4f z_p %g'
          % (q['origin'], q['f'][2], *q['M'], q['BR'], q['T_RH'], q['m_phi'], q['vt'], q['F'], q['z_p']))
# every admitted fit near 0.4, before merging (how many independent hits)
print('admitted fits (before merging) with f_3 in [0.38, 0.50]: %d' % sum(1 for q in pool if 0.38 <= q['f'][2] <= 0.50))
for q in sorted([q for q in pool if 0.38 <= q['f'][2] <= 0.50], key=lambda q: q['f'][2]):
    print('   %-12s idx %2d %-22s f_3 %.6f M3 %.5e BR %.5e vt %.4e F %.4f' % (q['origin'], q['idx'], q['src'], q['f'][2],
                                                                           q['M'][2], q['BR'], q['vt'], q['F']))
print('distribution of f_3 over the 50 distinct points:', sorted(round(q['f'][2], 4) for q in d))
print('distribution of the K0 margin F over the admitted fits (sorted):', sorted(round(q['F'], 4) for q in pool))
# times
tm = {}
for p in sorted(BOUT.iterdir()):
    tm[p.name] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(os.stat(p).st_mtime))
pre = {k: v for k, v in tm.items() if v < '2026-11-11T06:38:37Z'}
print('outputs older than the freeze (06:38:37Z):')
for k, v in sorted(pre.items(), key=lambda kv: kv[1]):
    print('   ', v, k)
print('first outputs after the freeze:', sorted((v, k) for k, v in tm.items() if v >= '2026-11-11T06:38:37Z')[:4])
outp.write_text(json.dumps(dict(infos=infos, n_pool=len(pool), n_distinct=len(d), ranked=[
    dict(origin=q['origin'], f3=q['f'][2], M=q['M'], BR=q['BR'], vt=q['vt'], F=q['F']) for q in rank],
    candidates=[(r, q['origin'], q['f'][2], q['M'], q['BR']) for r, q in c], merged=merged, variants=var, times=tm),
    indent=1), encoding='utf-8', newline='\n')
