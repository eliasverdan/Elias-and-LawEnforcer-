"""Registered fixed-point gauge matrix/cap controls; no vacuum scan."""
from pathlib import Path
import argparse, hashlib, importlib.util, json, math, sys
sys.dont_write_bytecode = True
parser = argparse.ArgumentParser()
parser.add_argument('--deps')
args = parser.parse_args()
if args.deps:
    sys.path.insert(0, args.deps)
import numpy as np

HERE = Path(__file__).resolve().parent
PFX = 'BRANCHED_FAR_CAP_2026-09-09'
old_path = HERE / 'PROTECTED_PARENT_VACUUM_2026-09-09_MODEL.py'
spec = importlib.util.spec_from_file_location('branched_gauge_basis', old_path)
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
watched = [old_path, HERE/(PFX+'_REGISTRATION.md'), HERE/(PFX+'_VALIDATION_REGISTRATION.md'), HERE/(PFX+'_MODEL.py')]
before = {p.name:sha(p) for p in watched}

def matrices(p, theta, n, delta, T=1.25, rho=1.):
    h, js, gg, rotgen = old.gauge_basis()
    rot = np.eye(16)*math.cos(theta/2)+rotgen*math.sin(theta/2)
    jl = np.array([[.5*np.trace(a@(rot@b@rot.conj().T)).real
                    for b in gg] for a in h])
    O = js.T@jl
    A = rho*p/math.tanh(p*T)
    B = rho*p/math.sinh(p*T)
    a = rho*p/math.tanh(p*delta)
    b = rho*p/math.sinh(p*delta)
    size = 33+12*n
    mat = np.zeros((size,size))
    mat[:21,:21] = A*np.eye(21)
    mat[21:33,21:33] = (A+n*a)*np.eye(12)
    mat[:21,21:33] = -B*O
    mat[21:33,:21] = -B*O.T
    for i in range(n):
        leaf = slice(33+12*i,45+12*i)
        mat[leaf,leaf] = a*np.eye(12)
        mat[21:33,leaf] = -b*np.eye(12)
        mat[leaf,21:33] = -b*np.eye(12)
    D = A+n*rho*p*math.tanh(p*delta)
    reduced = np.block([[A*np.eye(21),-B*O],[-B*O.T,D*np.eye(12)]])
    fw = 1/(2*math.sinh(p*T)**2*(1+n/math.tanh(p*T)*math.tanh(p*delta)))
    return mat, reduced, a, fw

rows = []
for n,delta in [(n,delta) for n in [1,2,4] for delta in [.08,.4]]:
    for p in [.03,.4,1.7]:
        base, red0, _, _ = matrices(p,0,n,delta)
        s0, l0 = np.linalg.slogdet(base)
        rs0, rl0 = np.linalg.slogdet(red0)
        for theta in [.7,math.pi/2,math.pi]:
            full, red, a, fw = matrices(p,theta,n,delta)
            sign, ld = np.linalg.slogdet(full)
            rsign, rld = np.linalg.slogdet(red)
            analytic = 2*np.log1p(fw*math.sin(theta)**2)+np.log1p(1.6*fw*math.sin(theta)**2)
            minimum = float(np.linalg.eigvalsh(full)[0])
            rows.append(dict(n=n,delta=delta,p=p,theta=theta,
                dimension=int(full.shape[0]),minimum_eigenvalue=minimum,
                full_ratio_error=float(ld-l0-analytic),
                reduced_ratio_error=float(rld-rl0-analytic),
                leaf_cap_error=float(ld-rld-12*n*math.log(a)),
                signs_positive=bool(min(sign,rsign,s0,rs0)>0)))

maximum = {key:max(abs(row[key]) for row in rows) for key in
    ['full_ratio_error','reduced_ratio_error','leaf_cap_error']}
assert max(maximum.values())<2e-9
assert all(row['signs_positive'] and row['minimum_eigenvalue']>0 for row in rows)
assert all(sha(p)==before[p.name] for p in watched)
result = dict(status='PASS',scope='Fixed-point full gauge matrix, reduced determinant and exact leaf-cap checks; no vacuum scan.',
    comparisons=len(rows),maximum_errors=maximum,rows=rows,
    input_sha256=before,source_sha256=sha(Path(__file__)))
(HERE/(PFX+'_GAUGE_CHECKS.json')).write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps({k:result[k] for k in ['status','comparisons','maximum_errors']},indent=2))
