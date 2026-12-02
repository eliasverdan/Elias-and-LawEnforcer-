"""Auditor P: compare the record's engine (scripts/pt_engine.py, imported read-only, no bytecode written)
with the auditor's independent engines (P_sm_rge.py, P_ps_engine.py)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os, sys, math
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import P_sm_rge as SM
import P_ps_engine as PE
REC = str(_REPO / "code/scripts")
sys.path.append(REC)
import pt_engine as R          # record engine (module-level code computes coefficient tables only)

out = []
def log(s):
    print(s, flush=True); out.append(s)

rng = np.random.default_rng(1)
# 1. SM beta functions at random points, 1/2/3 loops
mx = {1: 0, 2: 0, 3: 0}
for _ in range(200):
    y = np.array([rng.uniform(0.3, 0.7), rng.uniform(0.4, 0.7), rng.uniform(0.4, 1.3), rng.uniform(0.2, 1.1),
                  rng.uniform(-0.1, 0.4)])
    for L in (1, 2, 3):
        a = np.array(R.sm_rhs(0.0, y, loops=L, qcd4=(L == 3)))
        b = SM.beta_sm(0.0, y, loops=L)
        mx[L] = max(mx[L], np.max(np.abs(a - b)) / np.max(np.abs(b)))
log('SM beta: max relative difference record vs auditor, loops 1/2/3: %.2e %.2e %.2e '
    '(3-loop: record adds 4-loop QCD only with qcd4=True; auditor always includes it at loops=3)' %
    (mx[1], mx[2], mx[3]))

# 2. SM running Mt -> M_Pl with the record's sm_rhs, from Buttazzo's inputs
y0 = SM.couplings_at_mt()
for L in (2, 3):
    s = R.integrate(R.sm_rhs, math.log(173.34), math.log(1.2209e19), list(y0), args=(L, L == 3))
    yR = s.y[:, -1]
    yA = SM.run(y0, 173.34, 1.2209e19, L)
    log('loops=%d at M_Pl: record %s  auditor %s  Buttazzo(61) g1 .6154 g2 .5055 g3 .4873 yt .3825 lam -.0143' %
        (L, np.round(yR, 5), np.round(yA, 5)))

# 3. PS gauge coefficients
for k in ('composite', 'general'):
    b, B = R.CONTENTS[k]['b'], R.CONTENTS[k]['bab']
    log('record content %-9s b=%s B=%s' % (k, np.round(b, 6), np.round(B, 6).tolist()))
b, B = R.ps_gauge_coeffs(R.FERMIONS_PS, R.CONTENTS['composite']['scalars'])
bA, BA = PE.COEF['composite']
log('composite: |b_rec - b_aud| = %.1e, |B_rec - B_aud| = %.1e' % (np.max(np.abs(b - bA)), np.max(np.abs(B - BA))))

# 4. PS reduced-set betas at random points (composite content, all fields present)
P = dict(gl=2, content=R.CONTENTS['composite'], has_s=True, has_N=True, yuk2_f=False, scalar_loops='reduced')
m = 0
for _ in range(200):
    y = list(np.concatenate([rng.uniform(0.4, 0.7, 3), rng.uniform(0.2, 1.0, 3), rng.uniform(-0.2, 2.5, 3)]))
    a = np.array(R.ps_rhs(0.0, y, P))
    b = np.array(PE.ps_beta(0.0, y, PE.COEF['composite'], 2))
    m = max(m, np.max(np.abs(a - b)) / np.max(np.abs(b)))
log('PS beta (composite, 2-loop gauge + 1-loop Yukawa/quartic): max relative difference %.2e' % m)

# 5. control: a deliberately wrong record-style input must be detected by the comparison
y = [0.55, 0.55, 0.55, 0.5, 0.6, 1.0, 0.3, 0.8, 2.2]
a = np.array(R.ps_rhs(0.0, y, P)); a_bad = a.copy(); a_bad[8] *= 1.01
b = np.array(PE.ps_beta(0.0, y, PE.COEF['composite'], 2))
log('CONTROL: 1%% error in beta_ls is detected: rel diff %.2e (> 1e-6: %s)' %
    (np.max(np.abs(a_bad - b)) / np.max(np.abs(b)), np.max(np.abs(a_bad - b)) / np.max(np.abs(b)) > 1e-6))

with open(os.path.join(HERE, 'P_compare_engine_output.txt'), 'w') as fh:
    fh.write('\n'.join(out) + '\n')
