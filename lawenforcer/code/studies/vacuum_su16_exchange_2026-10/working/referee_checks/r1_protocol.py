"""Referee r1: protocol. Prefix hash and its pins, the witness, the freeze hash file, the code at the freeze, file times,
prefix hygiene, the upstream modules' hashes against their own freeze files, and N1's statements against run 1's json.
Standard library only (no numpy). Usage: python r1_protocol.py > r1_protocol_run<k>_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import re
import json
import hashlib
import pathlib
import datetime
import filecmp

HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
F = W.parent
NOTES = F.parent
SCR = pathlib.Path(str(_REPO / "scratch"))
MARKER = b'\n=== END OF FROZEN PREFIX ===\n'


def sha(b):
    return hashlib.sha256(b).hexdigest()


def fsha(p):
    return sha(pathlib.Path(p).read_bytes())


def mt(p):
    return datetime.datetime.fromtimestamp(pathlib.Path(p).stat().st_mtime).strftime('%Y-%m-%d %H:%M:%S.%f')


ok_all = True


def check(name, cond, detail=''):
    global ok_all
    ok_all &= bool(cond)
    print(f"{'PASS' if cond else 'FAIL'}  {name}{(': ' + detail) if detail else ''}", flush=True)


# ---------------------------------------------------------------- 1. the prefix and its pins
fz = (W/'SU16_FROZEN.txt').read_bytes()
j = fz.index(MARKER) + len(MARKER)
pre, post = fz[:j], fz[j:]
psha = sha(pre)
print(f'prefix: {len(pre)} bytes (last index {len(pre) - 1}); sha256 {psha}')
print(f'whole file now: {len(fz)} bytes, sha256 {sha(fz)}; post-prefix part {len(post)} bytes')
src = (W/'su16_check.py').read_text(encoding='utf-8')
pin = re.search(r"SU16_SHA = '([0-9a-f]{64})'", src).group(1)
check('prefix sha256 = pin in su16_check.py', psha == pin, pin)
wit = (SCR/'vacuum_su16_exchange_FREEZE_WITNESS.txt')
wtxt = wit.read_text(encoding='utf-8')
print('witness file:', wit, 'mtime', mt(wit))
print('  ' + wtxt.replace('\n', '\n  '))
check('witness carries the prefix sha256', psha in wtxt)
m = re.search(r'bytes 0\.\.(\d+)', wtxt)
nb = int(m.group(1))
check('witness byte count = prefix length (exclusive end, as the predecessor freeze files use)', nb == len(pre),
      f'witness says 0..{nb}, prefix length {len(pre)}')
ffh = (W/'dev'/'freeze_file_hashes_SU16.txt').read_text(encoding='utf-8')
check('dev/freeze_file_hashes_SU16.txt identical to the witness', ffh == wtxt)
check('NOTE abbreviation 5d2854b6...59bc matches', psha.startswith('5d2854b6') and psha.endswith('59bc'))
# the freeze file says "SU16_FROZEN.txt: sha256 <prefix sha>": at the freeze the file was the prefix alone
check('at the freeze the file was the prefix alone (whole-file hash line = prefix hash)',
      f'SU16_FROZEN.txt: sha256 {psha}' in ffh)

# ---------------------------------------------------------------- 2. code at the freeze
c_now = fsha(W/'su16_check.py')
c_frz = fsha(W/'dev'/'su16_check_at_freeze.py')
u_now = fsha(W/'dev'/'su16_unit.py')
check('su16_check.py byte-identical to dev/su16_check_at_freeze.py',
      filecmp.cmp(W/'su16_check.py', W/'dev'/'su16_check_at_freeze.py', shallow=False), c_now)
check('su16_check.py sha256 = freeze file line', f'su16_check.py: sha256 {c_now}' in ffh)
check('N1 abbreviation 27b6b707... matches', c_now.startswith('27b6b707'))
check('dev/su16_unit.py sha256 = freeze file line', f'dev/su16_unit.py: sha256 {u_now}' in ffh, u_now)

# ---------------------------------------------------------------- 3. file times
print('file times (local):')
files = sorted([p for p in F.rglob('*') if p.is_file() and 'referee_checks' not in p.parts],
               key=lambda p: p.stat().st_mtime)
for p in files:
    print(f'  {mt(p)}  {p.relative_to(F)}')
print(f'  {mt(wit)}  (scratchpad) {wit.name}')
t_w = wit.stat().st_mtime
check('pre-freeze test output predates the witness',
      (W/'dev'/'su16_unit_run1_output.txt').stat().st_mtime < t_w)
check('run-1 json and log postdate the witness',
      (W/'su16_check_run1.json').stat().st_mtime > t_w and (W/'su16_check_run1_output.txt').stat().st_mtime > t_w)
check('SU16_FROZEN.txt last written after run 1 (N1 appended after the run)',
      (W/'SU16_FROZEN.txt').stat().st_mtime > (W/'su16_check_run1_output.txt').stat().st_mtime)
check('su16_check.py not modified after the witness', (W/'su16_check.py').stat().st_mtime <= t_w)
o = json.loads((W/'su16_check_run1.json').read_bytes())
t_run_end = (W/'su16_check_run1.json').stat().st_mtime
print(f"  run 1 wall time from json: {o['seconds']} s; implied start {datetime.datetime.fromtimestamp(t_run_end - o['seconds'])}")
check('run start (json mtime - seconds) after the witness', t_run_end - o['seconds'] > t_w)

# ---------------------------------------------------------------- 4. prefix hygiene
for nm, part in (('prefix', pre), ('post-prefix notes', post)):
    txt = part.decode('utf-8')
    na = sum(1 for ch in txt if ord(ch) > 127)
    long_ = [i + 1 for i, ln in enumerate(txt.split('\n')) if len(ln) > 120]
    check(f'{nm}: ASCII only, LF only, no line over 120', na == 0 and b'\r' not in part and not long_,
          f'non-ASCII {na}, CR {part.count(chr(13).encode())}, long lines {long_}')
check('prefix pin of su16_check.py is the one that guards the run (SU16_FROZEN != PLACEHOLDER)', pin != 'PLACEHOLDER')

# ---------------------------------------------------------------- 5. upstream modules against their own freeze files
FDW = NOTES/'vacuum_gw_fulldensity_2026-10'/'working'
pairs = [(FDW/'tv_check.py', FDW/'dev'/'freeze_file_hashes_TV.txt', 'tv_check.py'),
         (FDW/'fd_common.py', FDW/'dev'/'freeze_file_hashes_S1.txt', 'fd_common.py'),
         (FDW/'fd23_common.py', FDW/'dev'/'freeze_file_hashes_S23.txt', 'fd23_common.py')]
for f_, h_, key in pairs:
    hs = fsha(f_)
    check(f'{key} sha256 = its freeze file', f'{key}: sha256 {hs}' in h_.read_text(encoding='utf-8'), hs[:16])
bdw = NOTES/'vacuum_gw_bidoublet_2026-10'/'working'
hs = fsha(bdw/'bd_common.py')
check('bd_common.py = its dev/bd_common_at_freeze.py', hs == fsha(bdw/'dev'/'bd_common_at_freeze.py'), hs[:16])
check('bd_common.py listed in its freeze file', hs in (bdw/'dev'/'freeze_file_hashes.txt').read_text(encoding='utf-8'))
for f_ in (NOTES/'vacuum_gw_2026-10'/'working'/'gw_common.py', NOTES/'vacuum_gw_2026-10'/'working'/'gw_deps.py',
           NOTES/'vacuum_e2e_2026-10'/'working'/'e2e_common.py',
           NOTES/'rankone_orientation_2026-10'/'working'/'ro_common.py'):
    print(f'  {f_.name}: mtime {mt(f_)} sha256 {fsha(f_)[:16]}')

# ---------------------------------------------------------------- 6. N1 and the NOTE against run 1's json
B = o['b']
print('run-1 checks:', o['checks'], o['checks_pass'])
check('KS1, KS3, KS4, KS5 as N1 states (6.5e-16, 5.4e-16, 3.8e-15, 0)',
      abs(o['checks']['KS1'] - 6.547e-16) < 1e-18 and abs(o['checks']['KS3'] - 5.403e-16) < 1e-18
      and abs(o['checks']['KS4'] - 3.787e-15) < 1e-17 and o['checks']['KS5_odd_phi'] == 0.0)
lab = {round(w['kappa'], 4): w['label'] for w in o['window']}
print('window labels:', lab)
mx_eta = max(abs(w['eta_eff_tree']) for w in o['window'])
mx_cf = max(max(abs(w['R_D5'] - w['closed_rank_one']), abs(w['R_spread'] - w['closed_spread'])) for w in o['window'])
print(f'max |eta_eff| {mx_eta:.2e}; max |R - closed| {mx_cf:.2e} (absolute)')
check('|eta_eff| < 8e-17 and R within 7e-17 of the closed forms', mx_eta < 8e-17 and mx_cf < 7e-17)
print('grid (deviation from the closed forms):')
worst = {}
for r in o['grid']:
    c = r['closed']
    dv = dict(k_u_8b=abs(r['k_u_8b'] - c['k_u_8b']), k_d_8b=abs(r['k_d_8b'] - c['k_d_8b']),
              d_one=abs(r['d_u'] - c['d_one'])/c['d_one'], d_dn=abs(r['d_d'] - c['d_one'])/c['d_one'],
              d_unitary=abs(r['d_unitary'] - c['d_unitary'])/c['d_unitary'], d_min=abs(r['d_min'] - c['d_one'])/c['d_one'],
              ratio=abs(r['ratio'] - c['ratio'])/c['ratio'], Q=abs(r['Q'] - (16 - 15*r['kappa'])/(16*B))/r['Q'])
    for k_, v_ in dv.items():
        worst[k_] = max(worst.get(k_, 0.0), v_)
    pl = r['plane_light']['points']
    print(f"  kappa {r['kappa']:.3f}: light {r['light']}, ratio {r['ratio']:.9f}, radial {r['radial']}, d_eff {r['d_eff']:+.4e},"
          f" mixing {r['mixing']:.1e}, Phi sv at min {[round(s, 6) for s in r['Phi_sv_at_min']]}, orbit {r['orbit_stable']},"
          f" plane points {sorted(pl)}; mixed {pl.get('mixed')}")
    print(f"      phi masses at D5: {[float('%.3e' % e) for e in r['phi_mass_at_D5']]}; orbit dV "
          f"{[o_['dV_rel'] for o_ in r['orbit']]}, eig_min {[o_['phi_mass_eig_min'] for o_ in r['orbit']]}")
print('  worst deviations:', {k: f'{v:.1e}' for k, v in worst.items()})
check('every closed form reproduced to 2e-13 or better (NOTE sec. 0)', max(worst.values()) <= 2e-13,
      f"max {max(worst.values()):.1e}")
g1 = [r for r in o['grid'] if abs(r['kappa'] - 1.0) < 1e-12][0]
ed = g1['phi_mass_at_D5']
print(f"kappa = 1.000: phi masses at D5 {min(ed):.2e} .. {max(ed):.2e}; tolerance 1e-9 x max|eig| = {1e-9*max(abs(e) for e in ed):.1e};"
      f" rotated eig_min {[o_['phi_mass_eig_min'] for o_ in g1['orbit']]}; dV {[o_['dV_rel'] for o_ in g1['orbit']]}")
tol_in = [1e-9*max(abs(e) for e in r['phi_mass_at_D5']) for r in o['grid'] if r['kappa'] > 1.001]
print(f"orbit tolerances at 1.01-1.06: {min(tol_in):.1e} .. {max(tol_in):.1e}")
print('multi-start:')
for mrow in o['multistart']:
    pol = [p_['V'] for p_ in mrow['polished']]
    sc = abs(mrow['doublet_V'])
    print(f"  kappa {mrow['kappa']}: n {mrow['n_starts']}, best {mrow['best_V']:.10e} ({mrow['best_start']}), doublet "
          f"{mrow['doublet_V']:.10e}, D5 {mrow['D5_V']:.10e}; polished rel. to doublet: "
          f"{[float('%.1e' % ((v - mrow['doublet_V'])/sc)) for v in pol]}; H share {mrow['best_cls']['H_share']:.1e}; "
          f"phi sv {mrow['phi_sv']}; |x| {mrow['best_cls']['norm']:.6f} = {mrow['best_cls']['norm']/(2**0.5*o['rho_tree']):.4f}"
          f" sqrt2 rho*; label {mrow['label']}; deeper {mrow['deeper_than_planes']}")
check('all 12 polished endpoints at the doublet-only depth (1e-9 relative)',
      all(abs(p_['V'] - m_['doublet_V']) <= 1e-9*abs(m_['doublet_V']) for m_ in o['multistart'] for p_ in m_['polished']))
check('H share below 2e-15 at every global minimum', all(m_['best_cls']['H_share'] < 2e-15 for m_ in o['multistart']))
print('labels:', o['labels'])
print(f"rho_tree {o['rho_tree']!r}, b {o['b']!r}, g {o['g']!r}")
print(f"ALL {'PASS' if ok_all else 'NOT ALL PASS'}")
