"""Referee check: Part B scales from race_run2.json, and the kappa that gives the record's masses (read-only)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json, math, pathlib
import numpy as np
R = pathlib.Path(str(_REPO / "code/studies/vacuum_su16_gw_race_2026-10/working"))
r2 = json.loads((R/'race_run2.json').read_text(encoding='utf-8'))
LAM = 9.766e14
rows = []
for k in sorted(r2['T2'], key=float):
    r = r2['T2'][k]
    if r['label'] != 'D5-GW':
        continue
    a = r['a']
    sc = a['vacuum']['scales']
    vm = np.array(sc['vector_masses'])
    vmax = sc['vector_max_GeV']
    # vector masses in mu0 units? check
    ve = a['vacuum_extras']
    rows.append((float(k), a['t1'], math.exp(a['t1']), ve['mu1'], ve['s'], sc['fermion_max_GeV'], vmax, sorted(vm.tolist(), reverse=True)[:10]))
for row in rows:
    k, t1, mu1, mu1s, s, fGeV, vGeV, vm = row
    print(f"{k:.6f} t1={t1:+.5f} mu1={mu1:.4e} (stored {mu1s:.4e}) GeV {mu1*LAM:.3e} s={s:.4e} s/mu1={s/mu1:.3f} fmax={fGeV:.3e} vmax={vGeV:.3e}")
    print('     vector masses (top 10):', [f'{v:.4e}' for v in vm])
# masses for mapping: find the 2-fold vector
print()
print('scale keys:', list(r2['T2']['1.040000']['a']['vacuum']['scales'].keys()))
ks = [row[0] for row in rows]
lf = [math.log(row[5]) for row in rows]
# W_R: the 2-fold vector masses -- identify degeneracy groups
def groups(vm, tol=1e-6):
    vm = sorted(vm, reverse=True)
    out = []
    for v in vm:
        if v <= 1e-8*vm[0]:
            continue
        if out and abs(v - out[-1][0]) <= tol*abs(v):
            out[-1][1] += 1
        else:
            out.append([v, 1])
    return out
wr = []
for k in sorted(r2['T2'], key=float):
    r = r2['T2'][k]
    if r['label'] != 'D5-GW':
        continue
    vm = r['a']['vacuum']['scales']['vector_masses']
    g = groups(vm)
    print(f"{float(k):.6f} vector groups (mass in vector_masses units, multiplicity): {[(f'{a:.4e}', n) for a, n in g]}")
    w2 = [a for a, n in g if n == 2]
    wr.append(w2[0] if w2 else None)
# interpolation
def kap_at(target, ks, vals):
    lv = [math.log(v) for v in vals]
    for i in range(len(ks) - 1):
        if (lv[i] - math.log(target))*(lv[i + 1] - math.log(target)) <= 0:
            return ks[i] + (ks[i + 1] - ks[i])*(math.log(target) - lv[i])/(lv[i + 1] - lv[i])
fm = [row[5] for row in rows]
print()
for nm, tgt in (('BIG m_R 4.518e13', 4.518e13), ('Test M m_R 4.431e13', 4.431e13), ('BIG unif 3.8e13', 3.8e13), ('M_N 1.479e14', 1.479e14)):
    print(f"largest fermion = {nm}: kappa {kap_at(tgt, ks, fm):.5f}")
# W_R in GeV: vector_masses units?
v104 = r2['T2']['1.040000']['a']['vacuum']['scales']
print('1.04 vector_max_GeV', v104['vector_max_GeV'], 'max vector_masses', max(v104['vector_masses']))
