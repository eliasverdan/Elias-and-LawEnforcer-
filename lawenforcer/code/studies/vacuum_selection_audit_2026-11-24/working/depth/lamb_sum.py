# Summarise the lambda_N boundaries from lamb_*.pkl (library scan on a fine log grid; brackets = adjacent grid values).
import sys, pickle, glob, numpy as np
SCH = ['0.5', '1', '2', 'auto']
def bracket(lams, flags):
    """flags[i] True = D5 property holds; returns (last False, first True) if monotone, else string."""
    f = np.array(flags, bool)
    if f.all(): return "< %.4f" % lams[0]
    if not f.any(): return "> %.4f" % lams[-1]
    i = int(np.argmax(f))
    mono = (not f[:i].any()) and f[i:].all()
    return "[%.4f, %.4f]%s" % (lams[i-1], lams[i], '' if mono else ' (non-monotone!)')
for fn in sorted(glob.glob('lamb_L*.pkl')):
    res = pickle.load(open(fn, 'rb'))
    for combo, rows in res.items():
        lams = [r['lam'] for r in rows]
        print("%-26s first-flat D5 at all %d lam: %s" % (combo, len(rows), all(r['first_D5'] for r in rows)))
        print("     fixed order mu*: D5 deepest (phi unrestricted) for lam >= %s ; D5 minimum inside Lambda_b for lam >= %s" % (bracket(lams, [r['fo_D5'] for r in rows]), bracket(lams, [r['fo_lnphi'] <= 0 for r in rows])))
        for s in SCH:
            print("     c=%-4s: D5 deepest interior minimum (phi<=3Lb, library) for lam >= %s ; D5 minimum inside Lambda_b for lam >= %s" % (
                s, bracket(lams, [r[s]['win_D5'] for r in rows]), bracket(lams, [bool(np.isfinite(r[s]['V_D5']) and r[s]['lnphi_D5'] <= 0) for r in rows])))
for fn in sorted(glob.glob('lamb_T*.pkl')):
    res = pickle.load(open(fn, 'rb'))
    for (combo, c), r in res.items():
        print("%-26s c=%-4g lam_tach (D5 radial minimum is a saddle below): %s" % (combo, c, "[%.5f, %.5f]" % r['bracket'] if r['bracket'] else 'not bracketed'))
        if r['bracket']:
            lo, hi = r['bracket']; p = r['pts']
            print("        at upper end lam=%.5f: phi_D5/Lb=%.4f, smallest positive tangent eigenvalue %.3e ; at lower end lam=%.5f: phi_D5/Lb=%.4f, min eigenvalue %.3e (#neg %d)" % (hi, np.exp(p[hi][0]), p[hi][3], lo, np.exp(p[lo][0]), p[lo][1], p[lo][2]))
