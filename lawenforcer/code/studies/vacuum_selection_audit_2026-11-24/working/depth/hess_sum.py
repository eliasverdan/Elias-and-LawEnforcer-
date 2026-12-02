# Compact summary of hess_*.pkl: D5 stationary point and the stationary points reached by descent, with Hessian signature.
import glob, pickle, re, numpy as np
def cl(t): return re.sub(r'np\.float64\(([^)]*)\)', r'\1', t)
for fn in sorted(glob.glob('hess_H*.pkl')):
    for o in pickle.load(open(fn, 'rb')):
        if 'D5' not in o: print(fn, o['job'], 'no interior D5 minimum'); continue
        d = o['D5']; h = d['hess']
        print("%s %s: D5 radial minimum phi/Lb=%.4f V=%.4e Lb^4 ; full Hessian/phi^2: %d negative, %d zero, smallest positive %.3e (tree-level tangent Hessian of V4 there: min %.2e)" % (
            fn[5:7], o['job'], np.exp(d['s']), d['V'], h['n_neg'], h['n_zero'], h['small_pos'], d['tree_hess'][0]))
        for it in o.get('found', []):
            hs = it.get('hess')
            print("      from %-42s -> phi/Lb=%.4f V/V_D5=%.4f %s | %s" % (it['from'][:42], it['r'], it['V']/d['V'],
                  ("Hessian: %d negative, %d zero, smallest positive %.2e" % (hs['n_neg'], hs['n_zero'], hs['small_pos'])) if hs else "Hessian not computed (not an interior stationary point of the window, or not converged: |grad|/phi^3=%.1e)" % it['gn'], cl(it['cls'])[:150]))
