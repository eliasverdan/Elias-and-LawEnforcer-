"""Referee of Audit AA-R: is there a root of the third-family fit near K1 with K1's four source couplings held and the
partners completed with the opposite sign? RG(a) with my own fixed point in (y, s), a / a_K1 from 0.3 to 14.
Post hoc. Usage: py -3.11 ref_sign_scan.py"""
import json, sys, time
sys.dont_write_bytecode = True
import ref_aar as RA

RA.HE.LN = 777.0
RA.set_k1()
spec = (1.0, 0.3, 0.9); d = RA.direction(None, 1.0, -1.0)
rows = []; ys = (RA.Y_K1, RA.S_K1); t0 = time.time()
for g in (1.0, 0.85, 0.7, 0.5, 0.3, 1.2, 1.5, 2.0, 3.0, 5.0, 8.0, 11.0, 12.6, 14.0):
    if g == 1.2:
        ys = (RA.Y_K1, RA.S_K1)
    fp = RA.own_fp(spec, g * RA.A_K1, d, *ys)
    if fp is None:
        fp = RA.own_fp(spec, g * RA.A_K1, d, RA.Y_K1, RA.S_K1, damp=0.5)
    if fp is None:
        rows.append(dict(g=g, fail=True))
        RA.log(f'a = {g} a_K1: fixed point FAILED (inadmissible or no convergence)')
        continue
    ys = (fp['y'], fp['s'])
    rows.append(dict(g=g, a=g * RA.A_K1, y=fp['y'], s=fp['s'], RG=fp['RG'], tb=fp['tb'], E_ud=float(fp['E'][0, 1]),
                     E_00=float(fp['E'][0, 0])))
    RA.log(f"a = {g:5.2f} a_K1: y {fp['y']:.6f} s {fp['s']:.6f} RG {fp['RG']:+.5e} tb {fp['tb']:.4f} E_ud "
           f"{fp['E'][0, 1]:.5f} E_00 {fp['E'][0, 0]:+.3e} [{time.time() - t0:.0f} s]")
ok = sorted([q for q in rows if not q.get('fail')], key=lambda q: q['g'])
ch = [(a['g'], b['g']) for a, b in zip(ok[:-1], ok[1:]) if a['RG'] * b['RG'] < 0]
RA.log(f'sign changes of RG between: {ch}')
(RA.OUT / 'REFAAR_sign_scan.json').write_text(json.dumps(dict(rows=rows, sign_changes=ch), indent=1),
                                              encoding='utf-8')
RA.EN.restore_setting()
