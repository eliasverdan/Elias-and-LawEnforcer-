"""Main session's check of Test GL-JN4 (11 Nov 2026): the freeze and the carrying numbers, re-derived from the
stored records only. Standard library. Reads; writes nothing but its own output (never overwritten).
Usage: python -I check.py <run number>"""
import sys, json, hashlib, pathlib, re, subprocess, datetime

RUN = int(sys.argv[1])
HERE = pathlib.Path(__file__).resolve().parent
NOTE = HERE.parent.parent
NOTES = NOTE.parent
OUT = NOTE / 'gljn4' / 'out'
WORK = NOTE / 'working'
DEST = HERE / ('check_run%d_output.txt' % RUN)
assert not DEST.exists(), 'output exists: use a new run number'
LINES = []
BAD = []


def say(s=''):
    LINES.append(s)
    print(s)


def chk(name, ok, detail=''):
    say('  [%s] %s%s' % ('ok' if ok else 'FAIL', name, (' -- ' + detail) if detail else ''))
    if not ok:
        BAD.append(name)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def t(s):
    return datetime.datetime.strptime(s, '%Y-%m-%dT%H:%M:%SZ')


def solve(Am, bv):
    """Gauss elimination with partial pivoting (n x n)."""
    n = len(bv)
    M = [list(map(float, Am[i])) + [float(bv[i])] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            for k in range(c, n + 1):
                M[r][k] -= f * M[c][k]
    x = [0.0] * n
    for c in range(n - 1, -1, -1):
        x[c] = (M[c][n] - sum(M[c][k] * x[k] for k in range(c + 1, n))) / M[c][c]
    return x


MARKER = b'----- marker: everything above this line is frozen -----'
say('MAIN-SESSION CHECK OF TEST GL-JN4, run %d' % RUN)
say()
say('A. THE FREEZE')
wit = (WORK / 'GLJN4_FREEZE_WITNESS.txt').read_text(encoding='utf-8').split('\n')
wsha = wit[2].split()[1]; wbytes = int(wit[3].split()[2]); wutc = wit[4].split()[1]
data = (WORK / 'GLJN4_PROTOCOL.txt').read_bytes()
chk('one marker in the protocol', data.count(MARKER) == 1)
i = data.index(MARKER) + len(MARKER)
h = hashlib.sha256(data[:i]).hexdigest()
chk('prefix hash equals the witness', h == wsha and i == wbytes, '%s, %d bytes' % (h, i))
chk('no carriage return in the protocol', b'\r' not in data)
chk('text below the marker is ASCII', all(c < 128 for c in data))
long = [k + 1 for k, ln in enumerate(data.decode('ascii').split('\n')) if len(ln) > 118]
chk('no line over 118 characters in the protocol', not long, str(long[:8]))
rel = 'code/studies/gl_joint_nt4_2026-11-11/working/GLJN4_PROTOCOL.txt'
try:
    blob = subprocess.run(['git', '-C', str(NOTE), 'show', 'ffc152a:' + rel], capture_output=True, check=True).stdout
    hc = hashlib.sha256(blob[:wbytes]).hexdigest()
    chk('the copy committed by another session at 20:26:18Z has the same prefix', hc == wsha,
        'committed copy %d bytes, final %d bytes' % (len(blob), len(data)))
    chk('the committed copy is a prefix of the final protocol up to its own results', data[:wbytes] == blob[:wbytes])
except Exception as e:
    chk('git copy readable', False, repr(e))
FREEZE = t(wutc)
say('  freeze UTC %s' % wutc)
sec = None; npin = 0; badpin = []
for ln in wit[5:]:
    if ln.startswith('pins'):
        sec = NOTE; continue
    if ln.startswith('controls'):
        sec = 'ctl'; continue
    if ln.startswith('read-only sources') or ln.startswith('sources copied'):
        sec = NOTES; continue
    if not ln.strip():
        continue
    if sec == 'ctl':
        nm, fn, hh, utc = ln.split()
        npin += 1
        d = load(OUT / fn)
        if sha(OUT / fn) != hh or d.get('ok') is not True or not t(utc) < FREEZE:
            badpin.append(fn)
    else:
        hh, pth = ln.split('  ')
        npin += 1
        if sha(sec / pth) != hh:
            badpin.append(pth)
chk('every pinned file, control output and source still has its witness hash (%d files)' % npin, not badpin,
    str(badpin))
chk('the brief is pinned with the hash the main session gave',
    any(l.startswith('5433c81a50232b9374fee497d2e2a783830cca08c78d5e80d6833d6e84224902  working/BRIEF') for l in wit))
pins = {}
for ln in wit[6:16]:
    hh, pth = ln.split('  ')
    pins[pth] = hh
dec = sorted([f for pat in ('RULE_*.json', 'S2_c*.json', 'S3_c*.json', 'O_c*_run1.json', 'M_c*.json', 'F_c*.json',
                            'CMP_c*.json', 'OTHER_*.json') for f in OUT.glob(pat)])
early = []; wrongpre = []; wrongcode = []; first = None
for f in dec:
    d = load(f)
    if d.get('frozen_prefix_sha256') != wsha:
        wrongpre.append(f.name)
    code = d.get('code') or {}
    if any(code.get(k) != v for k, v in pins.items()):
        wrongcode.append(f.name)
    u = d.get('utc')
    if u:
        if not t(u) > FREEZE:
            early.append(f.name)
        if first is None or t(u) < first[0]:
            first = (t(u), f.name)
    mt = datetime.datetime.utcfromtimestamp(f.stat().st_mtime)
    if not mt > FREEZE:
        early.append(f.name + ' (mtime)')
chk('%d decisive records: all carry the frozen prefix hash' % len(dec), not wrongpre, str(wrongpre))
chk('all carry the pinned code hashes', not wrongcode, str(wrongcode))
chk('none is dated or modified before the freeze', not early, str(early))
say('  first decisive record: %s at %s' % (first[1], first[0].isoformat()))
codem = max(datetime.datetime.utcfromtimestamp((NOTE / p).stat().st_mtime) for p in pins)
c_first = min(t(l.split()[3]) for l in wit if re.match(r'^C\d  ', l))
chk('the pinned code files were last modified before the first control started', codem < c_first,
    'last code mtime %s, first control %s' % (codem.isoformat(timespec='seconds'), c_first.isoformat()))
pre_logs = ['a01_ctl_c3_w0_run1_output.txt', 'a02_ctl_c4_w0_run1_output.txt', 'a03_ctl_c5_w0_run1_output.txt',
            'a04_ctl_c2_w0_run1_output.txt', 'a05_ctl_c1_w0_run1_output.txt', 'a06_ctl_c8_w0_run1_output.txt',
            'a07_ctl_c2b_w0_run1_output.txt', 'b01_ctl_c6_w1_run1_output.txt']
hits = []
for fn in pre_logs:
    for ln in (OUT / fn).read_text(encoding='utf-8', errors='replace').split('\n'):
        if 'tied True' in ln and ln.lstrip().startswith(('rule', '[')) and 'rule (sign' in ln:
            hits.append(fn)
chk('no log of a pre-freeze control shows the rule evaluated on tied columns', not hits, str(hits))
c3 = load(OUT / 'C3_run1.json')
say('  C3 keys: %s' % ', '.join(sorted(c3.keys()))[:110])

say()
say('B. THE RULE (out/RULE_tied.json, GL/glhe/out/A.json)')
R = load(OUT / 'RULE_tied.json')
A = load(NOTES / 'gl_mechanisms_2026-11-06' / 'glhe' / 'out' / 'A.json')
J = R['J']; E = [x for row in R['E_R6'] for x in row]
b = solve(J, E)
dev = max(abs(b[k] - R['b'][k]) / abs(R['b'][k]) for k in range(4))
chk("own solve of J' b = E_R6 returns the stored b'", dev < 1e-9, 'max relative deviation %.1e' % dev)
EA = [x for row in A['ER6'] for x in row] if isinstance(A['ER6'][0], list) else list(A['ER6'])
dE = max(abs(E[k] - EA[k]) / abs(EA[k]) for k in range(4))
chk("the target equals A's stored E_R6 to 1e-8 relative (the brief's tolerance for C3)", dE < 1e-8,
    'max relative deviation %.1e (runs 1, 2 asked 1e-12 of the largest entry: my own tolerance, too tight)' % dE)
NN = 191 - len(A['b_R6'])
bA = [A['b_R6'][j - NN] for j in (84, 85, 86, 93)]
ratio = [b[k] / bA[k] for k in range(4)]
say("  b' = %s" % ', '.join('%.7e' % x for x in b))
say('  b_A = %s' % ', '.join('%.7e' % x for x in bA))
say('  ratio = %s' % ', '.join('%.6f' % x for x in ratio))
chk('ratios 1.499975, 3.404231, 0.995606, 1.492009',
    max(abs(ratio[k] - v) for k, v in enumerate((1.499975, 3.404231, 0.995606, 1.492009))) < 2e-6)
bf = R['b_full']
part = {125: 0.5 * b[0], 127: b[1] + b[2], 128: -b[1], 136: b[3]}
src = dict(zip((84, 85, 86, 93), b))
nz = {k: v for k, v in enumerate(bf) if abs(v) > 0}
off = len(bf)
say('  non-zero entries of the direction (index in the stored vector): %s' % sorted(nz))
want = {}
want.update(src); want.update(part)
got = R['b_full_nonzero']
devp = max(abs(float(got[str(k)]) - v) for k, v in want.items())
chk('the direction is the tied completion of b\' (0.5 b84 on 125, b85 + b86 on 127, -b85 on 128, b93 on 136)',
    devp < 1e-15 and set(got) == set(map(str, want)), 'max deviation %.1e' % devp)
chk('rank 4, residual below 1e-6, rule ok', R['J_rank'] == 4 and R['residual'] < 1e-6 and R['ok'] is True,
    'residual %.1e, cond %.3f, linearity %.2e' % (R['residual'], R['J_cond'], R['lin']))
Ro = load(OUT / 'RULE_opp.json')
bo = solve(Ro['J'], [x for row in Ro['E_R6'] for x in row])
say('  other sign: ratio to A = %s' % ', '.join('%.6f' % (bo[k] / bA[k]) for k in range(4)))
JU = c3['J']          # untied, 4 x 7, columns 84, 85, 86, 90, 93, 94, 96
m00 = (R['J'][0][0] + Ro['J'][0][0]) / 2; m33 = (R['J'][3][3] + Ro['J'][3][3]) / 2
chk('the responses of the two signs average to the untied response (E_00 to 84, E_11 to 93), to 1e-4',
    abs(m00 / JU[0][0] - 1) < 1e-4 and abs(m33 / JU[3][4] - 1) < 1e-4,
    'means %.6f, %.6f; untied %.6f, %.6f; tied/untied %.5f, %.5f' % (m00, m33, JU[0][0], JU[3][4],
                                                                    R['J'][0][0] / JU[0][0], R['J'][3][3] / JU[3][4]))

say()
say('C. THE CHAIN AND THE WORD (out/S2_*, S3_*, O_*, summary_run1.json)')
WIN = (122.2, 128.2)
S = load(OUT / 'summary_run1.json')
verd = {}
for c in (1, 2):
    its = sorted(int(re.search(r'_it(\d+)', f.name).group(1)) for f in OUT.glob('S2_c%d_it*.json' % c))
    last = its[-1]
    s2 = load(OUT / ('S2_c%d_it%d.json' % (c, last))); s3 = load(OUT / ('S3_c%d_it%d.json' % (c, last)))
    fin = s2['final']; fb = s2['final_boundary']
    say('  K%d, iteration %d: a %.10f, tan beta %s, k %.10f, M_h %.6f / %.6f, (iv) %+.7f' % (
        c, last, fb['a'], ('%.6f' % fin['yuk'].get('tb')) if 'tb' in fin['yuk'] else '-', fin['MWR_over_mR'],
        fin['Mh'], fin['Mh_dK1'], fin['iv_full']['CW']))
    chk('K%d: the boundary is a x the rule\'s direction, sAF 1, t84 1, re-tuned set {a}' % c,
        fb['direction'] == 'rule' and fb['t84'] == 1.0 and fb['sign'] == 1.0 and fb['p']['sAF'] == 1.0 and
        s2['retuned'] == ['a'] and
        max(abs(float(fb['b_nonzero'][k]) - fb['a'] * float(got[k])) for k in got) < 1e-15)
    chk('K%d: the solved point is the final point (S2c not entered)' % c,
        s2['solved']['Mh_dK1'] == fin['Mh_dK1'] and s2['solved_boundary']['a'] == fb['a'])
    n1 = fin['N1'] is True and fin['gw_ok'] is True
    hess = fin['hess']['nzero'] == 10 and fin['hess']['n_neg'] == 0 and fin['hess']['lowest_nonzero'] > 0
    n3 = WIN[0] <= fin['Mh_dK1'] <= WIN[1] and fin['dk1']['long_lived'] is True and fin['N3_selfcons'] is True
    n4 = fin['iv_full']['CW'] > 0
    par = fin['parity']['ok'] is True
    chk('K%d: N1, Hessian (10 zero modes, none negative, lowest %.7f), N3, N4, parity control' % (
        c, fin['hess']['lowest_nonzero']), n1 and hess and n3 and n4 and par)
    chk('K%d: the Newton root is the engine\'s fixed point (RG %.1e)' % (c, s2['solve']['RG']),
        abs(s2['solve']['RG']) < 1e-9 and max(abs(x) for x in s2['solve']['newton_minus_fp']) < 1e-8)
    res = [s3['f_used'][k] / s3['f_need'][k] - 1 for k in range(3)]
    n6 = all(abs(x) < 0.02 for x in res)
    chk('K%d: N5 admitted (BR %.7e, T_RH %.5e), N6 residuals %s %%' % (
        c, s3['best']['BR_adm'], s3['best']['T_RH'], ', '.join('%+.4f' % (100 * x) for x in res)),
        s3['N5'] is True and s3['best']['admitted'] is True and n6 and s3['N6'] is True)
    chk('K%d: S3 was evaluated on this S2 record' % c, s3['engine_record'] == 'S2_c%d_it%d.json' % (c, last) and
        s3['engine_record_sha256'] == sha(OUT / s3['engine_record']))
    rows = []
    heads = []
    for prt in (0, 1):
        o = load(OUT / ('O_c%d_it%d_part%dof2_run1.json' % (c, last, prt)))
        heads.append(o)
        rows += [json.loads(l) for l in (OUT / ('O_c%d_it%d_part%dof2_run1.jsonl' % (c, last, prt))).read_text(
            encoding='utf-8').split('\n') if l.strip()]
    idx = sorted(r['i'] for r in rows)
    vals = [r['value'] for r in rows]
    nd5 = sum(1 for r in rows if r['isD5'] and r['side'] == 'R')
    nmi = sum(1 for r in rows if r['isD5'] and r['side'] == 'L')
    els = [r for r in rows if not r['isD5']]
    grp = {}
    for r in rows:
        g = grp.setdefault(r['group'], [0, 0, 0])
        g[0 if (r['isD5'] and r['side'] == 'R') else 1 if r['isD5'] else 2] += 1
    say('  K%d ORDER: %d starts, %d at D5, %d at the mirror, %d elsewhere (lowest %+.4e); lowest of all %+.3e' % (
        c, len(rows), nd5, nmi, len(els), min(r['value'] for r in els), min(vals)))
    say('     by group (D5, mirror, elsewhere): %s' % ', '.join('%s %s' % (k, tuple(v)) for k, v in sorted(grp.items())))
    both = [r for r in els if r['normR'] > 1e-3 and r['normL'] > 1e-3]   # runs 1, 2 used 1e-6: a Phi-only end
    say('     ends with both triplets non-zero: %s' % ', '.join('%+.4e (%s)' % (r['value'], r['name']) for r in both))
    n2 = idx == list(range(heads[0]['n_starts'])) and min(vals) > -1e-9 and all(
        r['value'] > 1e-9 for r in els) and all(o['s2'] == 'S2_c%d_it%d.json' % (c, last) for o in heads)
    chk('K%d: N2 -- every start present once, nothing below -1e-9, every other end above D5' % c, n2)
    verd[c] = n1 and hess and n3 and n4 and par and n6 and n2 and s3['N5'] is True and s2['retuned'] == ['a']
chk('both candidates JOINT with {a} re-tuned; the stored word is GLJN4-JOINT (re-tuned 1), deciding K1',
    verd[1] and verd[2] and S['verdict'] == 'GLJN4-JOINT (re-tuned 1)' and S['deciding'] == 1)
chk('the summary was run after the last decisive record', t(S['utc']) > max(
    t(load(f)['utc']) for f in dec if load(f).get('utc')))

say()
say('D. READ-OUTS')
for c in (1, 2):
    F = load(OUT / ('F_c%d_it1.json' % c))
    pts = sorted(F['points'] + ([dict(t84=1.0, Mh_dK1=F['base']['Mh_dK1'])] if not any(
        abs(p['t84'] - 1) < 1e-12 for p in F['points']) else []), key=lambda p: p['t84'])
    say('  K%d factor table: %s' % (c, ', '.join('%.2f: %.3f' % (p['t84'], p['Mh_dK1']) for p in pts)))
    lo = [p for p in pts if p['Mh_dK1'] < WIN[0]]; hi = [p for p in pts if p['Mh_dK1'] > WIN[1]]
    say('     points below the window: %d, above: %d (an edge with no point beyond it is an extrapolation)' % (
        len(lo), len(hi)))
    d = {round(p['t84'], 2): p['Mh_dK1'] for p in pts}
    say('     slope (1.05, 0.95): %.2f GeV per unit; linear lower edge %.4f' % (
        (d[1.05] - d[0.95]) / 0.1, 0.90 + 0.05 * (WIN[0] - d[0.9]) / (d[0.95] - d[0.9])))
    M = load(OUT / ('M_c%d_it1.json' % c))
    sc = M['scale']
    keys = [k for k in sc[0] if k.lower().startswith('mh')]
    say('     scale row keys %s' % keys)
    for k in keys:
        say('     %s: %s' % (k, ', '.join('%.3f' % r[k] for r in sc)))
O = load(OUT / 'OTHER_c1_it0.json')
say('  other sign (K1, iteration 0): keys %s' % ', '.join(sorted(O['solve'].keys())))
say('  other sign flags: %s' % O['flags'])
C2a = load(OUT / 'C2_run1.json'); C2b = load(OUT / 'C2_run2.json')
say('  C2 run 1: ok %s; deviations against the brief %s; against the stored record %s' % (
    C2a['ok'], C2a['dev_vs_brief'], C2a['dev_vs_stored']))
say('  C2 run 2: ok %s; at the stored point %s' % (C2b['ok'], C2b['dev_stored_point']))
chk("C2 run 1 reproduces every number the brief's C2 names (a, M_h, M_h with dK1, k) to 1e-6",
    all(abs(v) < 1e-6 for v in C2a['dev_vs_brief'].values()))
say()
say('RESULT: %s' % ('ALL CHECKS PASS' if not BAD else 'FAILED: ' + '; '.join(BAD)))
DEST.write_bytes(('\n'.join(LINES) + '\n').encode('ascii', 'replace'))
