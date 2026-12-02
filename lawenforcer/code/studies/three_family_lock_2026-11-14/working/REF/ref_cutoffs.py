"""ref_cutoffs.py -- REFEREE, Test L3F: the referee's cutoff set (own choice; a few coincide with BIG / audit examples)."""
import numpy as np
import ref_lib as R


def named():
    E, P, S, B, C = R.Exp, R.Pow, R.Step3, R.Bump, R.Cut
    return [
        C([E(1, 1)], "C01 e^-u [cm]"),
        C([P(1, 1, 3)], "C02 (1+u)^-3 [cm]"),
        C([S(1, 2.0)], "C03 (1-u/2)^3_+ [c2-pos]"),
        C([E(1, complex(1, -2))], "C04 e^-u cos2u [sc]"),
        C([E(1, complex(1, -3))], "C05 e^-u cos3u [sc]"),
        C([E(1, complex(1, -6))], "C06 e^-u cos6u [sc]"),
        C([E(2, 2), E(-1, 1)], "C07 2e^-2u-e^-u [sc]"),
        C([B(20, 0.10, 0.14), B(-1, 0.425, 0.17)], "C08 20bump(.1,.14)-bump(.425,.17) [sc]"),
        C([S(1, 1.5), B(-0.6, 0.9, 0.3)], "C09 (1-u/1.5)^3_+-.6bump(.9,.3) [sc]"),
        C([E(1, 3), E(-0.5, 1)], "C10 e^-3u-.5e^-u [sc]"),
        C([E(1, complex(1, -30))], "C11 e^-u cos30u [sc]"),
        C([S(1, 0.3618), B(-0.6514, 1.373, 0.2196)], "C12 (1-u/.3618)^3_+-.6514bump(1.373,.2196) [sc] (A's R108)"),
        C([E(1, complex(0.3, -2))], "C13 e^-.3u cos2u [sc]"),
        C([S(1, 3.0), B(-0.35, 1.0, 0.6)], "C14 (1-u/3)^3_+-.35bump(1,.6) [sc]"),
    ]


def random_set(n=60, seed=271828):
    """own random admissible cutoffs: exp sums of either sign, damped oscillations (+exp), C^2 step - bump, bump sums."""
    rng = np.random.default_rng(seed)
    E, S, B, C = R.Exp, R.Step3, R.Bump, R.Cut
    out = []
    kinds = ["exp", "damped", "step-bump", "bumps"]
    for k in range(n):
        kind = kinds[k % 4]
        if kind == "exp":
            atoms = [E(rng.normal(), 10 ** rng.uniform(-0.7, 1.3)) for _ in range(rng.integers(2, 5))]
        elif kind == "damped":
            a = 10 ** rng.uniform(-0.5, 0.6)
            om = rng.uniform(0.5, 15)
            ph = rng.uniform(0, 2 * np.pi)
            atoms = [E(np.exp(1j * ph), complex(a, -om))]
            if rng.random() < 0.5:
                atoms.append(E(abs(rng.normal()), 10 ** rng.uniform(-0.3, 1)))
        elif kind == "step-bump":
            atoms = [S(1.0, 10 ** rng.uniform(-0.4, 0.5)),
                     B(-rng.uniform(0.1, 1.5), rng.uniform(0.2, 2.0), 10 ** rng.uniform(-1.0, -0.15))]
        else:
            atoms = [B(rng.normal() + 0.5, rng.uniform(0.0, 1.5), 10 ** rng.uniform(-1.3, -0.2)) for _ in range(rng.integers(2, 4))]
            atoms.append(E(0.3 * rng.normal(), 1.0))
        out.append(C(atoms, "X%02d %s" % (k + 1, kind)))
    return out
