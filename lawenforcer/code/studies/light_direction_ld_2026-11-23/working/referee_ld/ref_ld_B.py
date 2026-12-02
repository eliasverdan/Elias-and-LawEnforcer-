"""Referee LD, step 3d: re-run two label numbers through the referee's own driver (ri_common imported read-only; nothing
outside referee_ld/ is written).
 R2  Part R at k = 2 along LD's r1 (out/ld_dir.json ri '2'), RI's referee part-F procedure: FastPlane + RGIPotential(k=2),
     stored two-loop m_t^2, V2 attached at the stored one-loop tau_vac and s0, vacuum_and_tuning_2 from the stored
     two-loop s0, formula (b), dl_mf along r1 at the new tau. LD: M_h 126.1833, lambda -0.00569917.
 B2  Part B at x = 2 along LD's r1(2) (out/ld_dir.json bv '2'), Check BV's bv_run procedure rebuilt from ri_common's
     objects (the same engine run K1; own_matching at mu = 2 m_R for c, g, fam, lam_h; CB's PlanePotential; BV's
     one_loop; vacuum_and_tuning_2; formula (b)). LD: one loop 127.5290 (lambda -0.00129572), two loops (a) 126.2822
     (lambda -0.00547853).
 B2b Treatment (b) at x = 2 along r1(2) with LD's stage-1 coefficients (out/ld_btreat.json): LD 124.8320
     (lambda -0.01018258). Only if time allows (argument 'b').
Usage: py -3.11 ref_ld_B.py [R2] [B2] [b]
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
NOTES = W.parents[1]
RIW = NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working'
sys.path.insert(0, str(RIW))
t0 = time.time()
import numpy as np   # noqa: E402
import ri_common as RC   # noqa: E402  (read-only)

BL = RC.BL; RF = RC.RF; CBL = RC.CBL
OUTD = HERE / 'out_ref'; OUTD.mkdir(exist_ok=True)
args = sys.argv[1:] or ['R2', 'B2']
fn = OUTD / ('ref_ld_B_' + '_'.join(args) + '.json')
res = dict(args=args, setup_sec=RC.SETUP_SEC)


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    fn.write_text(json.dumps(RC.clean(res), indent=1), encoding='utf-8')


Dd = json.loads((W / 'out' / 'ld_dir.json').read_text(encoding='utf-8'))
log(f'ri_common imported ({RC.SETUP_SEC} s)')
Z = np.zeros((RC.C.n, RC.C.n))

if 'R2' in args:
    k = 2.0
    st = json.loads((RIW / 'out' / 'ri_run_k2.json').read_text(encoding='utf-8'))
    one, two = st['one'], st['two']
    r1 = np.asarray(Dd['ri']['2']['r1'], float)
    fp = RC.FastPlane(r=r1)
    V = RC.RGIPotential(fp, k=k, mode='rgi')
    V.mt2 = two['mt2']
    V.attach_two_loop(one['tau_vac'], one['s0'])
    try:
        s2, d2, hist = BL.vacuum_and_tuning_2(V, two['s0'])
        fb = BL.formula_b(V, s2, True)
        tv2 = V.tau_of(s2, 0.0)
        om2 = RF.own_matching(RC.R, RC.RUN, t=math.log(RC.MR) + tv2, below=RC.BELOW if tv2 < 0 else None,
                              modes=('proj',), do_dk1=False)
        c2 = np.asarray(om2['_c'], float)
        dl = float(RC.G.tree_multifield_E(RC.hs, c2, r1, om2['lam_h'], Z)[0])
        dl0 = float(RC.G.tree_multifield_E(RC.hs, c2, r1, 0.0, Z)[0])
        lam = fb['two_field_b'] + dl
        Mh = RF.mh_of(lam, math.exp(math.log(RC.MR) + tv2))[0]
        res['R2'] = dict(s0=s2, tau=tv2, mt2=V.mt2, d2=d2, B=fb['B_eff'], K=fb['K_eff'], Lam=fb['Lam_eff'],
                         two_field_b=fb['two_field_b'], dl_mf=dl, dl_mf_lam0=dl0, lam=lam, Mh=Mh, clamped=V.n_clamped)
        log(f'R2 (k = 2 along r1): s0 {s2:.6f} tau {tv2:+.6f} B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} Lam {fb["Lam_eff"]:.6f} '
            f'two_field_b {fb["two_field_b"]:+.8f} dl_mf {dl:+.6e} (lam_h = 0: {dl0:+.6e}) -> lambda {lam:+.8f}, M_h {Mh:.4f} '
            f'(LD 126.1833, -0.00569917); clamped {V.n_clamped}')
    except BL.NoVacuum as exc:
        res['R2'] = dict(vacuum=False, reason=str(exc)[:500])
        log(f'R2: NO VACUUM {str(exc)[:200]}')
    save()

if 'B2' in args or 'b' in args:
    x = 2.0
    r1 = np.asarray(Dd['bv']['2']['r1'], float)
    t = math.log(x * RC.MR)
    om = RF.own_matching(RC.R, RC.RUN, t=t, modes=('proj',), do_dk1=False)
    c = np.asarray(om['_c'], float); g = om['_g']; fam = om['_fam']; mu = om['mu']
    rd = np.asarray(om['_rdir'], float)
    ab = RF.own_AB(RC.R, c, g, fam)
    vext = math.exp(-(ab['lam'] + ab['A']) / (2 * ab['B']) - 0.25)
    dl = float(RC.G.tree_multifield_E(RC.hs, c, r1, om['lam_h'], Z)[0])
    dl0 = float(RC.G.tree_multifield_E(RC.hs, c, r1, 0.0, Z)[0])
    dl_big = float(RC.G.tree_multifield_E(RC.hs, c, r1, 0.3, Z)[0])
    log(f'x = 2: mu {mu:.6e}; angle r1-rdir {math.acos(min(1.0, abs(float(r1 @ rd)))):.6f}; lam_h {om["lam_h"]:+.6e}; dl_mf '
        f'{dl:+.6e} (lam_h 0: {dl0:+.6e}; lam_h 0.3: {dl_big:+.6e}); v_ext/mu {vext:.6f}')
    res['B2_setup'] = dict(mu=mu, lam_h=om['lam_h'], dl_mf=dl, dl_mf_lam0=dl0, dl_mf_lam03=dl_big, vext=vext)
    P = CBL.PlanePotential(RC.cp, c, g, fam, r1, np.zeros((2, 2), complex), 0.0, two_loop=True)
    P.state = 0
    log('plane built')
    one = BL.one_loop(P, vext, mu, dl, RF.mh_of)
    res['B2_one'] = one
    log(f'B2 one loop: s0 {one["s0"]:.8f} m_t^2 {one["mt2"]:+.10f} B {one["B_eff"]:.6f} K {one["K_eff"]:.6f} Lam {one["Lam_eff"]:.6f} '
        f'-> lambda {one["lam"]:+.8f}, M_h {one["Mh"]:.4f} (LD 127.5290, -0.00129572)')
    save()
    mt2_one = P.mt2
    if 'B2' in args:
        try:
            s2, d2, hist = BL.vacuum_and_tuning_2(P, one['s0'])
            fb = BL.formula_b(P, s2, True)
            lam2 = fb['two_field_b'] + dl
            Mh2 = RF.mh_of(lam2, mu)[0]
            res['B2_two'] = dict(s0=s2, s0_over_s1=s2 / one['s0'], mt2=P.mt2, d2=d2, lam=lam2, Mh=Mh2, **fb)
            log(f'B2 two loops (a): s0 {s2:.8f} (x{s2 / one["s0"]:.4f}) B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} Lam '
                f'{fb["Lam_eff"]:.6f} -> lambda {lam2:+.8f}, M_h {Mh2:.4f} (LD 126.2822, -0.00547853)')
        except BL.NoVacuum as exc:
            res['B2_two'] = dict(vacuum=False, reason=str(exc)[:500])
            log(f'B2 two loops: NO VACUUM {str(exc)[:200]}')
        save()
        BL._CACHE.clear()
    if 'b' in args:
        st1 = json.loads((W / 'out' / 'ld_btreat.json').read_text(encoding='utf-8'))['stage1']['beta2_plane']
        P2 = P                    # the same plane object: one_loop re-initialises the vacuum and m_t^2; v4 not yet shifted
        BL._CACHE.clear()
        one2 = BL.one_loop(P2, vext, mu, dl, RF.mh_of)
        log(f'(b): one loop redone on the same plane: lambda {one2["lam"]:+.8f} (first pass {one["lam"]:+.8f})')
        Lg = math.log(x)
        P2.v4 = np.array(P2.v4, float)
        P2.v4[0] += st1['s4'] * Lg; P2.v4[2] += st1['s2h2'] * Lg; P2.v4[4] += st1['h4'] * Lg
        P2.state += 1
        BL._CACHE.clear()
        try:
            s2, d2, hist = BL.vacuum_and_tuning_2(P2, one2['s0'])
            fb = BL.formula_b(P2, s2, True)
            lamb = fb['two_field_b'] + dl
            Mhb = RF.mh_of(lamb, mu)[0]
            res['B2_b'] = dict(s0=s2, lam=lamb, Mh=Mhb, **fb)
            log(f'B2 treatment (b): s0 {s2:.6f} -> lambda {lamb:+.8f}, M_h {Mhb:.4f} (LD 124.8320, -0.01018258)')
        except BL.NoVacuum as exc:
            res['B2_b'] = dict(vacuum=False, reason=str(exc)[:500])
            log(f'B2 (b): NO VACUUM {str(exc)[:200]}')
        save()
RC.EN.restore_setting()
res['sec'] = round(time.time() - t0, 1)
save()
log('done')
