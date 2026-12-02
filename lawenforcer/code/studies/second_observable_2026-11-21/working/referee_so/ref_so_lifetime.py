"""Referee SO: the record's vacuum-lifetime rule (GL-H, glh_lib.lam_crit/stability: lambda_SM(mu) > -2 pi^2/(3 ln(tau_U
mu)) on [M_t, matching scale], Isidori-Ridolfi-Strumia tree level) applied to the scan's formal electroweak vacua and to
the record-form ones. SM side: GL-O's glo_sm (the scan's), imported read-only. Reads ../so_higgs_{0,1,2}.json only.
EXPECTED OUTCOME (written before the first run): the scan's formal vacua with lam_match below about -0.0515 at mu_m are
short-lived, which removes the fits' own doublets' formal vacua at t0 >= 0.2 and the ~88 GeV values at t0*.
"""
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'gl_mechanisms_2026-11-06' / 'scope'))
import glo_sm as GS  # noqa: E402  (read-only)

TAU_U = 13.8e9 * 3.156e7 / 6.582e-25          # glh_lib.py l.31


def lam_crit(mu):
    return -2 * math.pi ** 2 / (3 * math.log(TAU_U * mu))   # glh_lib.py l.276-279


def long_lived(lam_Mt, mu1):
    y0 = GS.sm_state_at_Mt(lam=lam_Mt)
    s = GS.run_sm(y0, GS.INPUTS['Mt'], mu1, dense=True)
    ts = np.linspace(math.log(GS.INPUTS['Mt']), math.log(mu1), 600)
    lam = s.sol(ts)[4]
    margin = lam - np.array([lam_crit(math.exp(t)) for t in ts])
    return bool(margin.min() >= 0), float(margin.min()), float(lam.min())


print('lam_crit at 4.45e13 GeV:', round(lam_crit(4.45e13), 5))
cnt = dict(formal_ok=0, formal_long=0, rec_ok=0, rec_long=0)
fit_long_by_t0 = {}
lines = []
for i in range(3):
    d = json.loads((HERE.parent / f'so_higgs_{i}.json').read_text(encoding='utf-8'))
    for r in d['rows']:
        for light in ('fit', 'lowest'):
            x = r['light_' + light]
            sm = x['SM']
            f_ok = sm.get('status') == 'ok'
            f_ll = None
            if f_ok:
                cnt['formal_ok'] += 1
                f_ll, f_marg, _ = long_lived(sm['lam_Mt'], r['mu_m'])
                cnt['formal_long'] += f_ll
                if light == 'fit':
                    fit_long_by_t0.setdefault(r['t0'], []).append(f_ll)
            rr = GS.Mh_from_lambda_match(r['mu_m'], 4 * x['lam_local'])
            r_ll = None
            if rr['status'] == 'ok':
                cnt['rec_ok'] += 1
                r_ll, r_marg, _ = long_lived(rr['lam_Mt'], r['mu_m'])
                cnt['rec_long'] += r_ll
            mh_f = sm.get('Mh'); mh_r = rr.get('Mh')
            if (isinstance(mh_f, float) and 110 <= mh_f <= 135) or (isinstance(mh_r, float) and 110 <= mh_r <= 135):
                lines.append(f"  {tuple(d['case'])} {r['fit_label']:7s} t0 {r['t0']} {light:6s}: formal M_h "
                             f"{mh_f if mh_f is None else round(mh_f, 1)} long-lived {f_ll}; record form M_h "
                             f"{mh_r if mh_r is None else round(mh_r, 1)} long-lived {r_ll}")
print('formal (scan) vacua: %d rows with an EW vacuum, %d long-lived' % (cnt['formal_ok'], cnt['formal_long']))
print('record-form vacua: %d rows with an EW vacuum, %d long-lived' % (cnt['rec_ok'], cnt['rec_long']))
print("fit's doublet, formal vacua long-lived by t0:", {k: f'{sum(v)}/{len(v)}' for k, v in sorted(fit_long_by_t0.items())})
print('rows with a formal or record-form M_h in 110-135 GeV:')
print('\n'.join(lines))
