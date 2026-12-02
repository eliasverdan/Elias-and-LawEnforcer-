"""Referee r3e: one-step LL edges for every configuration in the two field normalisations (r0_indep only).
Renormalised fields (the record's A4): Q_X = Q_tree + t[(1/2)STr4 + 4 gamma_10 Q_tree]/16pi^2.
mu0-normalised fields:                  Q_X = Q_tree + t(1/2)STr4/16pi^2   (the legs are the O(t) part of a field rescaling).
Upper edge Q_D5 = 0; lower edge Q_D5 = Q_C4 (both pure 10).  Also the legs term at kappa_ref and the edge spread."""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import r0_indep as I  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

g2 = I.GSQ
GAM10 = I.YM2/2 - 3*g2*6.5
OUT = {}


def Q(X, kap, t, legs):
    sp = I.ray_spectrum(X, kap)
    s4, _ = I.str4(sp)
    return sp['Qtree'] + t*(0.5*s4 + (4*GAM10*sp['Qtree'] if legs else 0.0))/I.P16


for name in ('M1', 'R', 'M2', 'W'):
    t = I.cfg(name)['t']
    row = {}
    for legs in (True, False):
        up = brentq(lambda k: Q(I.D5, k, t, legs), 0.9, 1.2, xtol=1e-12)
        lo = brentq(lambda k: Q(I.D5, k, t, legs) - Q(I.C4, k, t, legs), 0.9, 1.2, xtol=1e-12)
        row['renormalised' if legs else 'mu0_normalised'] = [lo, up]
    legs107 = t*4*GAM10*I.ray_spectrum(I.D5, 1.07)['Qtree']/I.P16
    row['legs_term_Q_D5_1.07'] = legs107
    row['Q_D5_1.07'] = [Q(I.D5, 1.07, t, True), Q(I.D5, 1.07, t, False)]
    OUT[name] = row
    print(f"{name} (t = {t:+.4f}): renormalised [{row['renormalised'][0]:.5f}, {row['renormalised'][1]:.5f}] "
          f"(width {row['renormalised'][1] - row['renormalised'][0]:.4f}); mu0-normalised [{row['mu0_normalised'][0]:.5f}, "
          f"{row['mu0_normalised'][1]:.5f}] (width {row['mu0_normalised'][1] - row['mu0_normalised'][0]:.4f}); "
          f"Q_D5(1.07) {row['Q_D5_1.07'][0]:+.4f} vs {row['Q_D5_1.07'][1]:+.4f} (legs term {legs107:+.4f}); "
          f"kappa_ref inside: {row['renormalised'][0] <= 1.07 <= row['renormalised'][1]} vs "
          f"{row['mu0_normalised'][0] <= 1.07 <= row['mu0_normalised'][1]}", flush=True)
(HERE/'r3e_field_normalisation_edges_run1.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
